#!/usr/bin/env python3
"""Pack analysis engines into md_analysis_suite_win.py and build the standalone binary.

Usage (run from the repo folder; no PowerShell quoting needed):
    python build.py pack     # embed current engine files into EMBEDDED_ENGINES (verified)
    python build.py reset    # restore EMBEDDED_ENGINES = {} (keeps git diffs small)
    python build.py check    # report whether embedded engines match the files on disk
    python build.py exe      # pack -> PyInstaller -> reset   (local build)

The list of engines is read from PIPELINE_STEPS and SUPPORT_FILES in
md_analysis_suite_win.py, so registering a new step there is all that is needed.
That stays true now the Qt front end is what gets built: it imports the same module.

Replaces the old regex one-liner, which never matched after the first pack and
silently left stale modules inside every .exe.
"""
import ast
import base64
import os
import subprocess
import sys
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
# Two different files, on purpose: the Qt app is what ships, but the engine list and the
# blobs still live in md_analysis_suite_win.py, which the Qt side imports as its single
# source of truth. Packing writes there; PyInstaller starts from the Qt entry point.
GUI = os.path.join(HERE, "md_analysis_suite_win.py")
ENTRY = "md_analysis_suite_qt.py"
VAR = "EMBEDDED_ENGINES"

# Engines are materialized to a temp folder and run through runpy at runtime, so
# PyInstaller's static analysis never sees a single one of their imports. Anything an
# engine imports has to be named here or it is simply absent from the frozen app, and the
# failure only shows when a user ticks that step. Derived from the engine sources; keep in
# step when an engine gains a dependency.
ENGINE_IMPORTS = [
    "docx",
    "matplotlib.backends.backend_agg",
    "matplotlib.backends.backend_pdf",
    "pandas",
    "scipy.ndimage",              # fel.py and mdviz.py smoothing
    "scipy.cluster.hierarchy",    # clustering.py linkage
    "scipy.spatial.distance",     # clustering.py squareform
]
# MDAnalysis is deliberately absent: membrane_analysis.py and chap_pore.py re-execute
# themselves inside their own micromamba environment rather than importing it here.

# Imported inside a function by plot_editor, and a matplotlib backend besides, which is the
# combination PyInstaller is most likely to miss.
QT_IMPORTS = ["matplotlib.backends.backend_qtagg"]


def _read_gui():
    with open(GUI, "r", encoding="utf-8") as f:
        return f.read()


def _top_level_assign(tree, name):
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == name for t in node.targets):
            return node
    sys.exit(f"[FAIL] '{name} = ...' not found at top level of {os.path.basename(GUI)}")


def engine_names(src):
    tree = ast.parse(src)
    steps = ast.literal_eval(_top_level_assign(tree, "PIPELINE_STEPS").value)
    support = ast.literal_eval(_top_level_assign(tree, "SUPPORT_FILES").value)
    return [s for _, s, _ in steps] + list(support)


def read_engine(fname):
    path = os.path.join(HERE, fname)
    with open(path, "rb") as f:
        data = f.read()
    if fname.endswith(".sh"):
        data = data.replace(b"\r\n", b"\n")  # bash inside WSL rejects CRLF
    return data


def embedded_blobs(src):
    node = _top_level_assign(ast.parse(src), VAR)
    return ast.literal_eval(node.value)


def write_blobs(src, blobs):
    """Replace the EMBEDDED_ENGINES assignment by line range (from the AST)."""
    node = _top_level_assign(ast.parse(src), VAR)
    lines = src.splitlines(keepends=True)
    new_line = f"{VAR} = {blobs!r}\n"
    out = "".join(lines[: node.lineno - 1]) + new_line + "".join(lines[node.end_lineno:])
    with open(GUI, "w", encoding="utf-8", newline="\n") as f:
        f.write(out)
    return out


def pack():
    src = _read_gui()
    names = engine_names(src)
    blobs, missing, empty = {}, [], []
    for fn in names:
        if not os.path.isfile(os.path.join(HERE, fn)):
            missing.append(fn)
            continue
        data = read_engine(fn)
        if not data.strip():
            empty.append(fn)
            continue
        blobs[fn] = base64.b64encode(zlib.compress(data, 9)).decode("ascii")
    if missing or empty:
        sys.exit(f"[FAIL] Refusing to pack. Missing: {missing or 'none'} | Empty: {empty or 'none'}")
    out = write_blobs(src, blobs)
    # Verify by decoding what was actually written
    written = embedded_blobs(out)
    bad = [fn for fn in names if zlib.decompress(base64.b64decode(written.get(fn, ""))) != read_engine(fn)]
    if bad or set(written) != set(names):
        sys.exit(f"[FAIL] Verification failed for: {bad or sorted(set(names) ^ set(written))}")
    print(f"[OK] Packed and verified {len(written)} engines: {', '.join(names)}")


def reset():
    write_blobs(_read_gui(), {})
    print(f"[OK] {VAR} reset to {{}}")


def check():
    src = _read_gui()
    blobs = embedded_blobs(src)
    if not blobs:
        print(f"[INFO] {VAR} is empty (source mode: the GUI reads engines from disk).")
        return 0
    stale = 0
    for fn in engine_names(src):
        if fn not in blobs:
            print(f"  MISSING  {fn}")
            stale += 1
        elif zlib.decompress(base64.b64decode(blobs[fn])) != read_engine(fn):
            print(f"  STALE    {fn}")
            stale += 1
        else:
            print(f"  ok       {fn}")
    print("[OK] Embedded engines match disk." if not stale else f"[WARN] {stale} engine(s) differ from disk.")
    return 1 if stale else 0


def build_exe():
    pack()
    sep = ";" if os.name == "nt" else ":"
    # the .ico goes in on every platform: the Qt window reads app_logo.ico for its
    # window icon regardless of where it runs. --icon is Windows and macOS only.
    data = [a for f in ("app_logo.ico", "app_logo.png", "splash.png")
            for a in ("--add-data", f"{f}{sep}.")]
    icon_args = (["--icon=app_logo.ico"] if os.name == "nt" else []) + data
    hidden = ["--hidden-import=" + m for m in ENGINE_IMPORTS + QT_IMPORTS]
    cmd = [
        # A folder, not one file. A onefile exe unpacks the whole bundle to a temp
        # directory before Python starts, which is seconds in which nothing of ours
        # can draw -- the splash would appear after the wait it exists to cover, and
        # the only thing that can draw first is PyInstaller's own bootloader splash,
        # a second window that is not DPI-aware.
        sys.executable, "-m", "PyInstaller", "--onedir", "--windowed", "--noconfirm",
        # the name is a contract: a calling program finds this app by an
        # "MD_Analysis_Suite" prefix, and the release assets are named from it
        "--name", "MD_Analysis_Suite", *icon_args,
        *hidden,
        "--collect-all=mdtraj",
        ENTRY,
    ]
    try:
        rc = subprocess.call(cmd, cwd=HERE)
    finally:
        reset()
    if rc != 0:
        sys.exit(f"[FAIL] PyInstaller exited with code {rc}")
    print("[OK] Built dist/MD_Analysis_Suite/MD_Analysis_Suite"
          + (".exe" if os.name == "nt" else "") + " (ship the whole folder)")


if __name__ == "__main__":
    action = sys.argv[1] if len(sys.argv) > 1 else ""
    actions = {"pack": pack, "reset": reset, "check": check, "exe": build_exe}
    if action not in actions:
        sys.exit(__doc__)
    sys.exit(actions[action]() or 0)
