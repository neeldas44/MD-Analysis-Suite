"""Running the analysis engines, with no GUI toolkit attached.

Lifted out of the Tk app's worker so a second front end does not have to reimplement it.
Every engine is an ordinary script executed in this process with runpy, so the harness
around it is the whole contract: the working directory it finds, the environment variables
it reads, where its print() goes, what input() does, and the matplotlib state it starts from.

Nothing here imports tkinter or Qt. The host passes a Callbacks with the four things only a
UI can answer.

shortcut: engines run in this process, so the host carries their dependencies and a crash in
one takes the host down; move to a subprocess once the Qt front end is the only caller.
"""

import builtins
import io
import json
import os
import runpy
import sys
import traceback


class Callbacks(object):
    """What the harness needs from whatever is driving it.

    log and set_status are called from the worker thread, so a GUI must marshal them onto
    its own thread; ask_input blocks that thread until the user answers.
    """

    def __init__(self, log, set_status=None, ask_input=None, should_stop=None):
        self.log = log
        self.set_status = set_status or (lambda folder, status: None)
        self.ask_input = ask_input or (lambda script, folder, prompt: "")
        self.should_stop = should_stop or (lambda: False)


class _Stream(io.TextIOBase):
    """Sends an engine's stdout/stderr to the host as it is written."""

    def __init__(self, log):
        self.log = log

    def write(self, s):
        if s:
            self.log(s)
        return len(s)

    def flush(self):
        pass


def folder_environment(resolved, fig_font_mult=1.0, plot_style="Modern", mmpbsa_cfg=None,
                       mmpbsa_in_path=""):
    """The environment contract the engines read. Returned rather than set, so it can be tested."""
    env = {
        "MPLBACKEND": "Agg",
        "MD_FIG_FONT_SCALE": str(fig_font_mult),
        "MD_PLOT_STYLE": "classic" if plot_style == "Classic" else "modern",
        "MD_XTC": resolved.get("xtc", ""),
        "MD_TPR": resolved.get("tpr", ""),
        "MD_GRO": resolved.get("gro", ""),
        "MD_NDX": resolved.get("ndx", ""),
    }
    if mmpbsa_in_path:
        env["MD_MMPBSA_IN"] = mmpbsa_in_path
        env["MD_MMPBSA_PARAMS_JSON"] = json.dumps(mmpbsa_cfg or {})
        for k, v in (mmpbsa_cfg or {}).items():
            env["MMPBSA_{}".format(k.upper())] = str(v)
    return env


def _reset_matplotlib(runtime_dir, plot_style, fig_font_mult, log=None):
    """Every engine shares this process, so one engine's rcParams would otherwise carry
    into the next, and the font multiplier would compound each time."""
    import matplotlib as mpl
    mpl.rcdefaults()
    mpl.use("Agg")
    if plot_style != "Classic":
        if runtime_dir not in sys.path:
            sys.path.insert(0, runtime_dir)
        try:
            import mdviz
            mdviz.apply()
        except Exception as exc:
            # a missing house style must not stop the analysis, but silently falling back
            # to Classic looked like the style setting was being ignored
            if log:
                log("[WARN] Modern plot style unavailable ({}); using matplotlib "
                    "defaults.\n".format(exc))
    keys = ("font.size", "axes.labelsize", "axes.titlesize", "xtick.labelsize",
            "ytick.labelsize", "legend.fontsize", "figure.titlesize")
    if abs(fig_font_mult - 1.0) > 1e-3:
        for k in keys:
            v = mpl.rcParams.get(k)
            if isinstance(v, (int, float)):
                mpl.rcParams[k] = round(v * fig_font_mult, 1)


def run_script(script, folder, runtime_dir, cb, plot_style="Modern", fig_font_mult=1.0):
    """One engine. Returns True if it finished without error.

    Restores the working directory, the streams and input() whatever happens: leaving the
    process chdir-ed into a run folder would send the next engine's output to the wrong place.
    """
    path = os.path.join(runtime_dir, script)
    orig_cwd, orig_out, orig_err, orig_in = os.getcwd(), sys.stdout, sys.stderr, builtins.input
    ok = True
    try:
        os.chdir(folder)
        sys.stdout = sys.stderr = _Stream(cb.log)

        def hooked_input(prompt=""):
            if prompt:
                cb.log(str(prompt) + "\n")
            return cb.ask_input(script, os.path.basename(folder), str(prompt))

        builtins.input = hooked_input
        _reset_matplotlib(runtime_dir, plot_style, fig_font_mult, cb.log)
        # keep the live figure behind each PNG so it can be restyled afterwards; a written
        # PNG is pixels and cannot be
        import fig_cache
        with fig_cache.capture():
            runpy.run_path(path, run_name="__main__")
    except SystemExit as se:
        if se.code not in (0, None):
            cb.log("[ERROR] {} exited with code {}\n".format(script, se.code))
            ok = False
    except Exception:
        cb.log("[EXCEPTION] Error in {}:\n{}\n".format(script, traceback.format_exc()))
        ok = False
    finally:
        builtins.input = orig_in
        sys.stdout, sys.stderr = orig_out, orig_err
        os.chdir(orig_cwd)
    return ok


def run_batch(items, scripts, runtime_dir, cb, fig_font_mult=1.0, mmpbsa_cfg=None,
              plot_style="Modern", prepare_folder=None):
    """Every selected engine over every run folder. Returns {folder: True/False}.

    `prepare_folder(folder, resolved, scripts)` is the app's own per-folder setup (staging
    canonical file names, writing the MM-PBSA input). It may return a path to the MM-PBSA
    input file, which goes into the environment.
    """
    import matplotlib as mpl
    mpl.use("Agg")
    mmpbsa_cfg = mmpbsa_cfg or {}
    results = {}

    for folder, resolved in items:
        if cb.should_stop():
            break
        cb.set_status(folder, "Running...")
        cb.log("\n" + "=" * 80 + "\n[FOLDER] {}\n".format(folder))
        cb.log("  XTC: {xtc} | TPR: {tpr} | GRO: {gro} | NDX: {ndx}\n".format(**{
            k: resolved.get(k, "") for k in ("xtc", "tpr", "gro", "ndx")}))
        cb.log("=" * 80 + "\n")

        try:
            in_path = prepare_folder(folder, resolved, scripts) if prepare_folder else ""
            os.environ.update(folder_environment(resolved, fig_font_mult, plot_style,
                                                 mmpbsa_cfg, in_path or ""))
        except Exception:
            cb.log("[EXCEPTION] Pre-module setup failed:\n{}\n".format(traceback.format_exc()))
            cb.set_status(folder, "Error")
            results[folder] = False
            continue

        folder_ok = True
        for script in scripts:
            if cb.should_stop():
                folder_ok = False
                break
            cb.log("\n>>> Executing Module: {}\n".format(script))
            if not run_script(script, folder, runtime_dir, cb, plot_style, fig_font_mult):
                folder_ok = False
                # everything after MM-PBSA reads its output; running them on missing or stale
                # files produces empty or simply wrong figures
                if script == "run_mmpbsa.py":
                    cb.log("[SKIP] MM-PBSA failed - skipping the MM-dependent steps for this folder.\n")
                    break
            elif script == "run_mmpbsa.py" and str(
                    mmpbsa_cfg.get("dry_run", "no")).strip().lower().startswith("y"):
                cb.log("[SKIP] MM-PBSA dry run - skipping the MM-dependent steps for this folder.\n")
                break

        cb.set_status(folder, "Done" if folder_ok else "Error")
        results[folder] = folder_ok

    cb.log("\n" + "=" * 80 + "\n[COMPLETE] Batch pipeline execution finished.\n" + "=" * 80 + "\n")
    return results
