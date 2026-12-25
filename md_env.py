"""Run a program, or this app's own scripts, inside one of the micromamba envs the
Setup buttons create (`~/.md_analysis_suite/mamba/envs/<name>`).

On Windows those envs live inside WSL2, so a command is sent through `wsl -e` and
Windows paths are converted with `wslpath`. On Linux/macOS they are used directly.
Shared by membrane_analysis.py (env "memb") and chap_pore.py (env "chap").
"""

import os
import shutil
import subprocess
import sys

ENVS_POSIX = "$HOME/.md_analysis_suite/mamba/envs"
ENVS_LOCAL = os.path.expanduser("~/.md_analysis_suite/mamba/envs")

# CREATE_NO_WINDOW stops a wsl.exe console from popping up behind the GUI.
POPEN_KW = {"creationflags": 0x08000000} if sys.platform == "win32" else {}

USE_WSL = sys.platform == "win32"


def _wsl():
    return shutil.which("wsl") or "wsl.exe"


def to_posix(win_path):
    """A path this process can see -> the path the env sees (identical off Windows)."""
    if not USE_WSL:
        return win_path
    return subprocess.check_output(
        [_wsl(), "-e", "wslpath", "-a", win_path], text=True, **POPEN_KW
    ).strip()


def find(env, prog):
    """Path to `prog` inside env `env`, as the env sees it, or None if not installed."""
    if USE_WSL:
        probe = f'p="{ENVS_POSIX}/{env}/bin/{prog}"; [ -x "$p" ] && echo "$p"'
        try:
            out = subprocess.check_output(
                [_wsl(), "-e", "bash", "-lc", probe],
                text=True, stderr=subprocess.DEVNULL, **POPEN_KW,
            ).strip()
        except (subprocess.CalledProcessError, FileNotFoundError, OSError):
            return None
        return out or None
    p = os.path.join(ENVS_LOCAL, env, "bin", prog)
    return p if os.access(p, os.X_OK) else None


def command(env, argv, cwd=None):
    """argv (first item already resolved by find()) as a command list for subprocess.

    `cwd` is a path of this process; the command runs there. The env's bin directory
    is put on PATH, which CHAP needs to find the GROMACS libraries beside it.
    """
    bin_dir = os.path.dirname(argv[0])
    quoted = " ".join("'" + str(a).replace("'", "'\\''") + "'" for a in argv)
    line = f'export PATH="{bin_dir}:$PATH"; {quoted}' if bin_dir else quoted
    if USE_WSL:
        if cwd:
            line = f"cd '{to_posix(cwd)}' && " + line
        return [_wsl(), "-e", "bash", "-lc", line]
    return ["bash", "-lc", line]


def stream(cmd, log_path=None):
    """Run cmd, echoing its output line by line (the GUI shows it live).

    CREATE_NO_WINDOW hides the console but also detaches the child's handles, so
    the output has to be piped back rather than inherited. Returns (rc, text).
    """
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         text=True, bufsize=1, **POPEN_KW)
    out = []
    for line in p.stdout:
        out.append(line)
        sys.stdout.write(line)
        sys.stdout.flush()
    p.wait()
    text = "".join(out)
    if log_path:
        with open(log_path, "w") as fh:
            fh.write(text)
    return p.returncode, text


def run_self_in_env(env, flag="--inside"):
    """Re-run this script with `flag` inside `env`, in the current folder, and exit.

    Returns None when already inside (the env's python is running us), so the caller
    can carry on with the real work.
    """
    if flag in sys.argv:
        return None
    py = find(env, "python")
    if not py:
        print(
            f"Error: the '{env}' environment is missing. Click [Setup MM-PBSA Engine] in the app,"
            f" or install it yourself:\n"
            f"  micromamba create -n {env} ... (see the README)"
        )
        sys.exit(1)
    script = to_posix(os.path.abspath(sys.argv[0]))
    cmd = command(env, [py, script, flag, *sys.argv[1:]], cwd=os.getcwd())
    sys.exit(subprocess.call(cmd, **POPEN_KW))

GMX_ENV = "mmpbsa"      # the env the suite already installs GROMACS into


def gmx(argv, cwd=None, groups=None, log_path=None):
    """Run one gmx subcommand in the suite's GROMACS env. Returns (rc, text).

    `argv` starts with the subcommand ("rdf", "msd", ...), not with gmx itself.
    `groups` are the interactive group names piped to stdin, one per line -- the
    same thing run_analysis_universal.sh does with printf.

    rc is 127 when GROMACS is not installed, so a caller can say so plainly instead
    of reporting a tool failure it did not have.
    """
    exe = find(GMX_ENV, "gmx")
    if not exe:
        return 127, ("GROMACS is not installed in the '%s' environment, so this analysis "
                     "cannot run. Install it from the suite's engine setup." % GMX_ENV)
    quoted = " ".join("'" + str(a).replace("'", "'\\''") + "'" for a in argv)
    line = "'%s' %s" % (exe, quoted)
    if groups:
        line = "printf '%s' | " % "".join(g + "\\n" for g in groups) + line
    return stream(command(GMX_ENV, ["bash", "-c", line], cwd=cwd or os.getcwd()), log_path)
