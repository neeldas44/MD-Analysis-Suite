"""MD Analysis Suite, Qt front end.

Deliberately thin: everything is in AnalysisWidget so a host application can embed the same UI
instead of a second copy of it. A folder given on the command line is queued at startup,
the way the Tk app accepts one from a calling program.
"""

import os
import sys

from PySide6.QtGui import QIcon
from PySide6.QtWidgets import QApplication, QMainWindow

from analysis_widget import AnalysisWidget


class Window(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("MD Post-Processing & MM-PBSA/GBSA Batch Suite")
        self.resize(1400, 900)
        self.view = AnalysisWidget(self)
        self.setCentralWidget(self.view)
        base = getattr(sys, "_MEIPASS", os.path.dirname(os.path.abspath(__file__)))
        ico = os.path.join(base, "app_logo.ico")
        if os.path.isfile(ico):
            self.setWindowIcon(QIcon(ico))

    def closeEvent(self, event):
        self.view.cleanup()
        super().closeEvent(event)


def main():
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
