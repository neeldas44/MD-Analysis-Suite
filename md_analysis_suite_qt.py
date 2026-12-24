"""MD Analysis Suite, Qt front end.

Deliberately thin: everything is in AnalysisWidget so a host application can embed the same UI
instead of a second copy of it. A folder given on the command line is queued at startup,
the way the Tk app accepts one from a calling program.
"""

import os
import subprocess
import sys

from PySide6.QtGui import QIcon
from PySide6.QtWidgets import QApplication, QMainWindow

from analysis_widget import AnalysisWidget

CLASSIC_FLAG = "--classic"


def launch_classic():
    """Start the classic Tk window as a separate process, from whatever we are.

    Frozen, sys.executable is this application, so it relaunches itself behind the flag;
    from source it is the interpreter and the script has to be named. Only the standalone
    window may call this: embedded in another program, sys.executable is that program.
    """
    cmd = [sys.executable, CLASSIC_FLAG]
    if not getattr(sys, "frozen", False):
        cmd.insert(1, os.path.abspath(__file__))
    env = dict(os.environ)
    # the child unpacks its own bundle; inheriting this one's paths makes it load the
    # parent's half-torn-down temp directory
    for var in ("_MEIPASS2", "LD_LIBRARY_PATH", "DYLD_LIBRARY_PATH"):
        env.pop(var, None)
    subprocess.Popen(cmd, env=env, cwd=os.getcwd())


class Window(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("MD Post-Processing & MM-PBSA/GBSA Batch Suite")
        self.resize(1400, 900)
        self.view = AnalysisWidget(self)
        # only the standalone window offers this: see launch_classic
        self.view.classic_launcher = launch_classic
        self.setCentralWidget(self.view)
        base = getattr(sys, "_MEIPASS", os.path.dirname(os.path.abspath(__file__)))
        ico = os.path.join(base, "app_logo.ico")
        if os.path.isfile(ico):
            self.setWindowIcon(QIcon(ico))

    def closeEvent(self, event):
        self.view.cleanup()
        super().closeEvent(event)


def selftest(folder, names):
    """Run engines headlessly and write what happened to selftest_result.txt.

    The frozen app is windowed and has no console, and opening the window proves only
    that Qt starts. Engines are unpacked at runtime and executed through runpy, so
    PyInstaller never sees their imports: a missing one shows up here and nowhere else
    until a user ticks that step. Exits non-zero if any engine failed.
    """
    import md_analysis_suite_win as SUITE
    import engine_runner as ER

    report = os.path.join(folder, "selftest_result.txt")
    lines = []
    runtime = SUITE.tempfile.mkdtemp(prefix="selftest_")
    try:
        SUITE.materialize_engines(runtime)
        resolved = SUITE.resolve_md_files(folder)
        cb = ER.Callbacks(log=lambda t: lines.append(t.rstrip("\n")))
        results = ER.run_batch([(folder, resolved)], list(names), runtime, cb)
        ok = all(results.values())
    except Exception as exc:
        import traceback
        lines.append(traceback.format_exc())
        results, ok = {}, False
    finally:
        SUITE.shutil.rmtree(runtime, ignore_errors=True)

    with open(report, "w", encoding="utf-8") as fh:
        fh.write("engines: {}\n".format(", ".join(names)))
        fh.write("result: {}\n".format("PASS" if ok else "FAIL"))
        fh.write("per folder: {}\n\n".format(results))
        fh.write("\n".join(lines))
    return 0 if ok else 1


def main():
    if "--selftest" in sys.argv:
        i = sys.argv.index("--selftest")
        rest = sys.argv[i + 1:]
        return sys.exit(selftest(rest[0], rest[1:]))
    if CLASSIC_FLAG in sys.argv:
        # the parts not yet rebuilt in Qt: MM-PBSA engine setup and its parameter editor
        import md_analysis_suite_win as classic
        classic.run_classic([a for a in sys.argv[1:] if not a.startswith("-")])
        return
    app = QApplication(sys.argv)
    w = Window()
    w.show()
    for arg in sys.argv[1:]:
        if os.path.isdir(arg):
            w.view.add_folder_path(os.path.abspath(arg), quiet=True)
    if "--smoke" in sys.argv:          # build check: open the window, then quit
        from PySide6.QtCore import QTimer
        QTimer.singleShot(3000, app.quit)
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
