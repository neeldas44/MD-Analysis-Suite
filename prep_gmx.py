"""Stage 0: run run_analysis_universal.sh (GROMACS PBC fix, protein_clean.*, index, .xvg).

Runs inside WSL2 on Windows, or with native bash on Linux/macOS. GROMACS output is
streamed line by line so it shows in the GUI console (subprocess output would
otherwise go nowhere in a windowed .exe).
"""
import glob
import os
import shutil
import subprocess
import sys

if glob.glob("*.xvg") and os.path.exists("protein_clean.pdb") and os.path.exists("protein_clean.tpr"):
    print("[SKIP] Pre-processed PDB/TPR and .xvg metrics already exist.")
    sys.exit(0)
# Use the files the GUI resolved (e.g. md_200ns_full.xtc), falling back to md.*.
tpr = os.environ.get("MD_TPR") or "md.tpr"
xtc = os.environ.get("MD_XTC") or "md.xtc"
gro = os.environ.get("MD_GRO") or "md.gro"
if "nopbc" in xtc.lower():
    print(f"[SKIP] '{xtc}' is already PBC-processed; Stage 0 needs the raw production trajectory.")
    sys.exit(0)
missing = [f for f in (tpr, xtc, gro) if not os.path.exists(f)]
if missing:
    print(f"[WARN] Missing {', '.join(missing)}; skipping GROMACS prep.")
    sys.exit(0)
print(f"[STAGE 0] Inputs: TPR={tpr}  XTC={xtc}  GRO={gro}")
file_env = [f"MD_TPR={tpr}", f"MD_XTC={xtc}", f"MD_GRO={gro}"]

# stdin=DEVNULL avoids invalid-handle errors in a windowed PyInstaller build;
# CREATE_NO_WINDOW stops a wsl.exe console from popping up.
popen_kw = {"stdin": subprocess.DEVNULL}
if sys.platform == "win32":
    popen_kw["creationflags"] = getattr(subprocess, "CREATE_NO_WINDOW", 0)

sh_win = os.path.join(os.path.dirname(os.path.abspath(__file__)), "run_analysis_universal.sh")
if sys.platform == "win32":
    # "-e" passes arguments verbatim; without it wsl.exe re-parses them through a
    # Linux shell, which strips the backslashes from Windows paths.
    wsl = shutil.which("wsl") or "wsl.exe"
    sh_wsl = subprocess.check_output([wsl, "-e", "wslpath", "-a", sh_win], text=True, **popen_kw).strip()
    dir_wsl = subprocess.check_output([wsl, "-e", "wslpath", "-a", os.getcwd()], text=True, **popen_kw).strip()
    cmd = [wsl, "-e", "env", *file_env, "bash", sh_wsl, dir_wsl]
else:
    cmd = ["env", *file_env, "bash", sh_win, os.getcwd()]

print(f"[STAGE 0] Running GROMACS preprocessing: {' '.join(cmd)}", flush=True)
proc = subprocess.Popen(
    cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
    text=True, encoding="utf-8", errors="replace", bufsize=1, **popen_kw,
)
for line in proc.stdout:
    print(line, end="", flush=True)
rc = proc.wait()
print(f"[STAGE 0] Finished with exit code {rc}.")
sys.exit(rc)
