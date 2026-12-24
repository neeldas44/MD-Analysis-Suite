"""The analysis UI as one Qt widget, so both products can show the same thing.

The suite wraps this in a window; a host application embeds it as a page. Keeping it a
QWidget rather than a QMainWindow is the whole point: a window cannot be embedded.

The engines themselves come from engine_runner, which knows nothing about Qt. The step
list, file discovery and engine materialisation are read from the existing Tk module, which
stays the single source of truth -- build.py reads PIPELINE_STEPS out of that file, so
moving it would break the build. Importing it does not create a Tk window.

shortcut: this covers the pipeline itself -- folders, modules, run, console, plots. The
MM-PBSA parameter editor, per-module code editing and the font/style controls are still
only in the Tk app; port them when the Qt app replaces it rather than before.
"""

import os
import sys

from PySide6.QtCore import Qt, QObject, QThread, Signal, QSize
from PySide6.QtGui import QPixmap, QIcon, QTextCursor
from PySide6.QtWidgets import (
    QAbstractItemView, QCheckBox, QComboBox, QDialog, QDoubleSpinBox, QFileDialog, QFrame,
    QGridLayout, QHBoxLayout, QHeaderView, QInputDialog, QLabel, QLineEdit, QMessageBox,
    QPlainTextEdit, QPushButton, QScrollArea, QSplitter, QTableWidget, QTableWidgetItem,
    QVBoxLayout, QWidget)

import engine_runner as ER
import fig_cache

# the Tk module is the single source of truth for the steps and the file discovery; importing
# it only defines things, it does not build a window
import md_analysis_suite_win as SUITE


class _Worker(QObject):
    """Runs the batch off the GUI thread.

    Everything the harness reports arrives as a signal, because touching a widget from the
    worker thread crashes Qt. input() is the awkward one: the engine blocks waiting for an
    answer that only the GUI thread can ask for, so the request goes over a signal and the
    worker waits on it.
    """

    logged = Signal(str)
    status = Signal(str, str)
    asked = Signal(str, str, str)
    finished = Signal(dict)

    def __init__(self, items, scripts, runtime_dir, prepare, plot_style="Modern",
                 fig_font_mult=1.0, mmpbsa_cfg=None):
        super().__init__()
        self.items, self.scripts = items, scripts
        self.runtime_dir, self.prepare = runtime_dir, prepare
        self.plot_style, self.fig_font_mult = plot_style, fig_font_mult
        self.mmpbsa_cfg = mmpbsa_cfg or {}
        self._stop = False
        self._answer = None
        self._waiting = False

    def stop(self):
        self._stop = True

    def provide(self, text):
        self._answer = text
        self._waiting = False

    def _ask(self, script, folder, prompt):
        self._waiting, self._answer = True, None
        self.asked.emit(script, folder, prompt)
        while self._waiting and not self._stop:
            QThread.msleep(60)
        return self._answer or ""

    def run(self):
        cb = ER.Callbacks(log=self.logged.emit,
                          set_status=lambda f, s: self.status.emit(f, s),
                          ask_input=self._ask,
                          should_stop=lambda: self._stop)
        try:
            res = ER.run_batch(self.items, self.scripts, self.runtime_dir, cb,
                               fig_font_mult=self.fig_font_mult, mmpbsa_cfg=self.mmpbsa_cfg,
                               plot_style=self.plot_style, prepare_folder=self.prepare)
        except Exception as exc:                 # a crash here must still release the UI
            self.logged.emit("[EXCEPTION] {}\n".format(exc))
            res = {}
        self.finished.emit(res)


class PlotGallery(QDialog):
    """The figures a run produced, as thumbnails; click one to see it full size."""

    THUMB = 250

    def __init__(self, paths, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Plots ({})".format(len(paths)))
        self._thumbs = {}
        self.resize(1100, 760)
        outer = QVBoxLayout(self)
        area = QScrollArea()
        area.setWidgetResizable(True)
        inner = QWidget()
        grid = QGridLayout(inner)
        for i, p in enumerate(paths):
            pix = QPixmap(p)
            if pix.isNull():
                continue
            cell = QVBoxLayout()
            lbl = QLabel()
            lbl.setPixmap(pix.scaled(self.THUMB, self.THUMB, Qt.KeepAspectRatio,
                                     Qt.SmoothTransformation))
            lbl.setCursor(Qt.PointingHandCursor)
            lbl.mousePressEvent = (lambda e, path=p: self._full(path))
            self._thumbs[p] = lbl
            cap = QLabel(os.path.basename(p))
            cap.setWordWrap(True)
            cap.setMaximumWidth(self.THUMB)
            cell.addWidget(lbl)
            cell.addWidget(cap)
            # only a figure captured while its engine ran can be restyled; one drawn in
            # another process (the membrane and pore modules) never passed through here
            if fig_cache.editable(p):
                edit = QPushButton("Edit colours && fonts")
                edit.clicked.connect(lambda _=False, path=p: self._edit(path))
                cell.addWidget(edit)
            else:
                why = QLabel("not editable")
                why.setToolTip("No live figure was captured for this image. Re-run the "
                               "module to make it editable; modules that draw inside "
                               "their own environment cannot be captured.")
                why.setStyleSheet("color:#777")
                cell.addWidget(why)
            box = QWidget()
            box.setLayout(cell)
            grid.addWidget(box, i // 4, i % 4, Qt.AlignTop)
        area.setWidget(inner)
        outer.addWidget(area)
        close = QPushButton("Close")
        close.clicked.connect(self.accept)
        row = QHBoxLayout()
        row.addStretch()
        row.addWidget(close)
        outer.addLayout(row)

    def _edit(self, path):
        from plot_editor import PlotEditor
        ed = PlotEditor(path, self)
        if ed.exec() == QDialog.Accepted:
            self.refresh(path)

    def refresh(self, path):
        """Redraw one thumbnail after its figure was restyled."""
        lbl = self._thumbs.get(path)
        if lbl is None:
            return
        pix = QPixmap(path)
        if not pix.isNull():
            lbl.setPixmap(pix.scaled(self.THUMB, self.THUMB, Qt.KeepAspectRatio,
                                     Qt.SmoothTransformation))

    def _full(self, path):
        d = QDialog(self)
        d.setWindowTitle(os.path.basename(path))
        pix = QPixmap(path)
        screen = self.screen().availableGeometry()
        if pix.width() > screen.width() * 0.9 or pix.height() > screen.height() * 0.85:
            pix = pix.scaled(int(screen.width() * 0.9), int(screen.height() * 0.85),
                             Qt.KeepAspectRatio, Qt.SmoothTransformation)
        v = QVBoxLayout(d)
        img = QLabel()
        img.setPixmap(pix)
        v.addWidget(img)
        v.addWidget(QLabel(path))
        d.exec()


class AnalysisWidget(QWidget):
    """Folders, modules, run, console and plots."""

    COLS = ("Status", "Simulation folder", "Trajectory", "Topology", "Structure", "Index")

    def __init__(self, parent=None):
        super().__init__(parent)
        self.targets = {}
        self.thread = None
        self.worker = None
        self.ui_scale = 100
        self._base_pt = self.font().pointSizeF() or 9.0
        self.mmpbsa_cfg = {}
        self.classic_launcher = None     # a host that can open the Tk window sets this
        self.runtime_dir = SUITE.tempfile.mkdtemp(prefix="md_suite_engines_qt_")
        SUITE.materialize_engines(self.runtime_dir)
        self._build()

    # ------------------------------------------------------------------ layout
    GUIDE = (
        "1. Click '+ Add Folder' on a single run or a parent folder of several.\n"
        "2. Wildcards (*.xtc, *.tpr, *) pick production files and skip equilibration and EM.\n"
        "3. Change a mapping with 'Edit Selected Files', or the code with 'Edit Module Code...'.\n\n"
        "Full docs and updates: https://github.com/neeldas44/MD-Analysis-Suite")

    def _build(self):
        v = QVBoxLayout(self)

        hdr = QHBoxLayout()
        guide = QPushButton("README && Guide")
        guide.setFlat(True)
        guide.setStyleSheet("color:#4ea1ff; font-weight:bold; border:none")
        guide.setCursor(Qt.PointingHandCursor)
        guide.clicked.connect(
            lambda: QMessageBox.information(self, "Quick Guide && Documentation", self.GUIDE))
        hdr.addWidget(guide)
        setup = QPushButton("Setup MM-PBSA Engine")
        setup.setFlat(True)
        setup.setStyleSheet("color:#3ec47a; font-weight:bold; border:none")
        setup.setCursor(Qt.PointingHandCursor)
        setup.clicked.connect(self.setup_engine)
        hdr.addWidget(setup)
        hdr.addStretch()

        hdr.addWidget(QLabel("UI font scale:"))
        smaller = QPushButton("A-")
        smaller.setMaximumWidth(34)
        smaller.clicked.connect(lambda: self.step_ui_scale(-10))
        self.scale_lbl = QLabel("100%")
        bigger = QPushButton("A+")
        bigger.setMaximumWidth(34)
        bigger.clicked.connect(lambda: self.step_ui_scale(+10))
        for wdg in (smaller, self.scale_lbl, bigger):
            hdr.addWidget(wdg)

        hdr.addWidget(QLabel("Plot style:"))
        self.style_box = QComboBox()
        self.style_box.addItems(["Modern", "Classic"])
        hdr.addWidget(self.style_box)
        hdr.addWidget(QLabel("Figure font multiplier:"))
        self.font_mult = QDoubleSpinBox()
        self.font_mult.setRange(0.5, 3.0)
        self.font_mult.setSingleStep(0.1)
        self.font_mult.setValue(1.0)
        self.font_mult.setMaximumWidth(70)
        hdr.addWidget(self.font_mult)
        v.addLayout(hdr)

        pat = QHBoxLayout()
        self.pat = {}
        for key, label, default in (("xtc", "Trajectory (.xtc)", "*.xtc"),
                                    ("tpr", "Run input (.tpr)", "*.tpr"),
                                    ("gro", "Structure (.gro/.pdb)", "*"),
                                    ("ndx", "Index (.ndx)", "*.ndx")):
            pat.addWidget(QLabel(label))
            e = QLineEdit(default)
            e.setMaximumWidth(110)
            self.pat[key] = e
            pat.addWidget(e)
        rescan = QPushButton("Re-Scan Queued Folders")
        rescan.clicked.connect(self.rescan_all)
        pat.addWidget(rescan)
        pat.addStretch()
        v.addLayout(pat)
        hint = QLabel("Leave wildcards as-is to auto-rank production files (md_noPBC, prod, step5, "
                      "protein_clean) and skip em/nvt/npt. Filter only if needed (prod_*.xtc).")
        hint.setStyleSheet("color:#888")
        hint.setWordWrap(True)
        v.addWidget(hint)

        split = QSplitter(Qt.Horizontal)

        left = QWidget()
        lv = QVBoxLayout(left)
        bar = QHBoxLayout()
        for text, slot in (("Add folder...", self.add_folder),
                           ("Edit selected files", self.edit_selected_mapping),
                           ("Remove selected", self.remove_selected),
                           ("Clear all", self.clear_all), ("View plots", self.view_plots)):
            b = QPushButton(text)
            b.clicked.connect(slot)
            bar.addWidget(b)
        bar.addStretch()
        lv.addLayout(bar)

        self.table = QTableWidget(0, len(self.COLS))
        self.table.setHorizontalHeaderLabels(self.COLS)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        lv.addWidget(self.table)
        split.addWidget(left)

        right = QWidget()
        rv = QVBoxLayout(right)
        rv.addWidget(QLabel("<b>Analysis modules</b>"))
        pick = QHBoxLayout()
        post = QPushButton("Post-MMPBSA")
        post.setToolTip("Everything except the MM-PBSA run itself, for a folder that has "
                        "already produced MM-PBSA output.")
        post.clicked.connect(self.select_post_mmpbsa)
        pick.addWidget(post)
        for text, on in (("All", True), ("None", False)):
            b = QPushButton(text)
            b.clicked.connect(lambda _=False, state=on: self._set_all(state))
            pick.addWidget(b)
        edit = QPushButton("Edit module code...")
        edit.clicked.connect(self.edit_module_code)
        pick.addWidget(edit)
        pick.addStretch()
        rv.addLayout(pick)
        mods = QScrollArea()
        mods.setWidgetResizable(True)
        holder = QWidget()
        hv = QVBoxLayout(holder)
        self.mods = {}
        for label, script, default_on in SUITE.PIPELINE_STEPS:
            # Qt takes a lone & as the mnemonic marker and swallows it, so the bundled
            # "GROMACS PBC & XVG Prep" drew as "PBC  XVG Prep"
            c = QCheckBox(label.replace("&", "&&"))
            c.setChecked(bool(default_on))
            self.mods[script] = c
            hv.addWidget(c)
        hv.addStretch()
        mods.setWidget(holder)
        rv.addWidget(mods)
        split.addWidget(right)
        split.setSizes([780, 420])
        v.addWidget(split, 1)

        run = QHBoxLayout()
        self.btn_run = QPushButton("Run Batch Pipeline")
        self.btn_run.setStyleSheet("font-weight:bold; padding:6px 18px")
        self.btn_run.clicked.connect(self.start)
        self.btn_stop = QPushButton("Stop")
        self.btn_stop.setEnabled(False)
        self.btn_stop.clicked.connect(self.stop)
        run.addWidget(self.btn_run)
        run.addWidget(self.btn_stop)
        run.addStretch()
        v.addLayout(run)

        v.addWidget(QLabel("<b>Live execution console</b>"))
        self.console = QPlainTextEdit()
        self.console.setReadOnly(True)
        self.console.setMaximumBlockCount(5000)   # a long batch would otherwise grow forever
        self.console.setStyleSheet("background:#111; color:#ddd; font-family:Consolas,monospace")
        v.addWidget(self.console, 1)

    # ------------------------------------------------------------------ folders
    def log(self, text):
        # PySide6 scopes its enums, so QTextCursor.End does not exist on the cursor object
        self.console.moveCursor(QTextCursor.MoveOperation.End)
        self.console.insertPlainText(text)
        self.console.ensureCursorVisible()

    def add_folder_path(self, chosen, quiet=False):
        found = SUITE.discover_simulation_folders(
            chosen, *(self.pat[k].text().strip() or d for k, d in
                      (("xtc", "*.xtc"), ("tpr", "*.tpr"), ("gro", "*"), ("ndx", "*.ndx"))))
        if not found:
            if not quiet:
                QMessageBox.warning(self, "No runs detected",
                                    "No folder under this path holds both a trajectory and a "
                                    "topology:\n{}".format(chosen))
            else:
                self.log("[DISCOVER] No run with both .xtc and .tpr under '{}' yet.\n".format(chosen))
            return 0
        added = 0
        for folder, resolved in found:
            if folder in self.targets:
                continue
            self.targets[folder] = resolved
            r = self.table.rowCount()
            self.table.insertRow(r)
            for c, val in enumerate(("Queued", folder, resolved["xtc"], resolved["tpr"],
                                     resolved["gro"] or "(none)", resolved["ndx"] or "(none)")):
                self.table.setItem(r, c, QTableWidgetItem(val))
            added += 1
        self.log("[DISCOVER] Added {} simulation folder(s) from '{}'.\n".format(added, chosen))
        return added

    def add_folder(self):
        d = QFileDialog.getExistingDirectory(self, "Select a run folder or a parent of several")
        if d:
            self.add_folder_path(os.path.normpath(d))

    def _rows_for(self, folder):
        return [r for r in range(self.table.rowCount())
                if self.table.item(r, 1) and self.table.item(r, 1).text() == folder]

    def remove_selected(self):
        for r in sorted({i.row() for i in self.table.selectedIndexes()}, reverse=True):
            item = self.table.item(r, 1)
            if item:
                self.targets.pop(item.text(), None)
            self.table.removeRow(r)

    def clear_all(self):
        self.targets.clear()
        self.table.setRowCount(0)

    def set_status(self, folder, status):
        for r in self._rows_for(folder):
            self.table.setItem(r, 0, QTableWidgetItem(status))

    # ------------------------------------------------------------------ plots
    def view_plots(self):
        chosen = [self.table.item(r, 1).text()
                  for r in sorted({i.row() for i in self.table.selectedIndexes()})
                  if self.table.item(r, 1)] or list(self.targets)
        if not chosen:
            QMessageBox.information(self, "No runs", "Add a run folder first.")
            return
        paths = []
        for folder in chosen:
            if os.path.isdir(folder):
                paths += [os.path.join(folder, n) for n in sorted(os.listdir(folder))
                          if n.lower().endswith(".png")]
        if not paths:
            QMessageBox.information(self, "No plots yet",
                                    "No .png figures in the selected run(s). Run an analysis "
                                    "first; every module writes its figures into the run folder.")
            return
        PlotGallery(paths, self).exec()

    # ------------------------------------------------------------------ running
    def _set_all(self, state):
        for c in self.mods.values():
            c.setChecked(state)

    def selected_scripts(self):
        return [s for _, s, _ in SUITE.PIPELINE_STEPS if self.mods[s].isChecked()]

    def start(self):
        if not self.targets:
            QMessageBox.warning(self, "No runs", "Add at least one run folder.")
            return
        scripts = self.selected_scripts()
        if not scripts:
            QMessageBox.warning(self, "No modules", "Select at least one analysis module.")
            return
        SUITE.materialize_engines(self.runtime_dir)   # pick up any edited engine
        self.btn_run.setEnabled(False)
        self.btn_stop.setEnabled(True)

        def prepare(folder, resolved, chosen):
            SUITE.stage_canonical_aliases(folder, resolved,
                                          stage0_selected="prep_gmx.py" in chosen)
            return ""

        self.worker = _Worker(list(self.targets.items()), scripts, self.runtime_dir, prepare,
                              plot_style=self.style_box.currentText(),
                              fig_font_mult=self.font_mult.value(),
                              mmpbsa_cfg=dict(self.mmpbsa_cfg))
        self.thread = QThread(self)
        self.worker.moveToThread(self.thread)
        self.worker.logged.connect(self.log)
        self.worker.status.connect(self.set_status)
        self.worker.asked.connect(self._answer)
        self.worker.finished.connect(self._done)
        self.thread.started.connect(self.worker.run)
        self.thread.start()

    def _answer(self, script, folder, prompt):
        text, ok = QInputDialog.getText(self, "{} needs an answer".format(script),
                                        "{}\n\n{}".format(folder, prompt or "Input:"))
        self.worker.provide(text if ok else "")

    def _done(self, results):
        self.btn_run.setEnabled(True)
        self.btn_stop.setEnabled(False)
        if self.thread:
            self.thread.quit()
            self.thread.wait(4000)
        self.thread = self.worker = None

    def stop(self):
        if self.worker:
            self.worker.stop()
            self.log("\n[STOP] Stop requested - halting after the active module...\n")

    # ------------------------------------------------------------------ parity
    def step_ui_scale(self, delta):
        """Resize this view's own text.

        Deliberately not QApplication: this widget can be embedded in another program,
        and scaling the application would resize that program's UI too.
        """
        self.ui_scale = max(70, min(200, self.ui_scale + delta))
        f = self.font()
        f.setPointSizeF(self._base_pt * self.ui_scale / 100.0)
        self.setFont(f)
        for child in self.findChildren(QWidget):
            child.setFont(f)
        self.scale_lbl.setText("{}%".format(self.ui_scale))

    def rescan_all(self):
        """Re-apply the discovery patterns to the folders already queued."""
        pats = [self.pat[k].text().strip() or d for k, d in
                (("xtc", "*.xtc"), ("tpr", "*.tpr"), ("gro", "*.gro"), ("ndx", "*.ndx"))]
        for folder in list(self.targets):
            resolved = SUITE.resolve_md_files(folder, *pats)
            if not resolved:
                continue
            self.targets[folder] = resolved
            for r in self._rows_for(folder):
                for c, val in enumerate(("Queued", folder, resolved["xtc"], resolved["tpr"],
                                         resolved["gro"] or "(none)", resolved["ndx"] or "(none)")):
                    self.table.setItem(r, c, QTableWidgetItem(val))
        self.log("[RESCAN] Re-evaluated file mappings across queued folders.\n")

    def select_post_mmpbsa(self):
        """Everything but the MM-PBSA run, for a folder that already has its output."""
        for script, box in self.mods.items():
            box.setChecked(script != "run_mmpbsa.py")

    def _selected_folder(self):
        rows = sorted({i.row() for i in self.table.selectedIndexes()})
        if not rows:
            QMessageBox.information(self, "Select a folder", "Select a row in the table first.")
            return ""
        item = self.table.item(rows[0], 1)
        return item.text() if item else ""

    def edit_selected_mapping(self):
        """Point one run at different files when the patterns picked the wrong ones."""
        folder = self._selected_folder()
        if not folder:
            return
        resolved = dict(self.targets.get(folder, {}))
        for key, label in (("xtc", "Trajectory"), ("tpr", "Run input"),
                           ("gro", "Structure"), ("ndx", "Index")):
            path, ok = QFileDialog.getOpenFileName(
                self, "{} for {}".format(label, os.path.basename(folder)),
                resolved.get(key) or folder)
            if ok and path:
                resolved[key] = path
        self.targets[folder] = resolved
        for r in self._rows_for(folder):
            for c, val in enumerate(("Queued", folder, resolved.get("xtc", ""),
                                     resolved.get("tpr", ""), resolved.get("gro") or "(none)",
                                     resolved.get("ndx") or "(none)")):
                self.table.setItem(r, c, QTableWidgetItem(val))
        self.log("[EDIT] Updated the file mapping for '{}'.\n".format(folder))

    def edit_module_code(self):
        """Edit an engine. The edit is saved as a user override and used from then on."""
        names = [s for _l, s, _o in SUITE.PIPELINE_STEPS]
        script, ok = QInputDialog.getItem(self, "Edit module code", "Module:", names, 0, False)
        if not ok or not script:
            return
        src = os.path.join(self.runtime_dir, script)
        if not os.path.isfile(src):
            QMessageBox.warning(self, "Not found", "{} is not in this build.".format(script))
            return
        with open(src, "r", encoding="utf-8", errors="replace") as fh:
            text = fh.read()
        dlg = QDialog(self)
        dlg.setWindowTitle("Edit {} - saved as your own override".format(script))
        dlg.resize(1000, 720)
        lay = QVBoxLayout(dlg)
        ed = QPlainTextEdit(text)
        ed.setStyleSheet("font-family:Consolas,monospace")
        lay.addWidget(ed)
        row = QHBoxLayout()
        row.addWidget(QLabel("Saved to your override folder; 'Revert' deletes it."))
        row.addStretch()
        for label, slot in (("Revert to bundled", lambda: dlg.done(2)),
                            ("Cancel", dlg.reject), ("Save", dlg.accept)):
            b = QPushButton(label)
            b.clicked.connect(slot)
            row.addWidget(b)
        lay.addLayout(row)
        res = dlg.exec()
        override = os.path.join(SUITE.USER_OVERRIDE_DIR, script)
        if res == 2:
            if os.path.isfile(override):
                os.remove(override)
            SUITE.materialize_engines(self.runtime_dir)
            self.log("[EDIT] Reverted {} to the bundled version.\n".format(script))
        elif res == QDialog.Accepted:
            os.makedirs(SUITE.USER_OVERRIDE_DIR, exist_ok=True)
            with open(override, "w", encoding="utf-8") as fh:
                fh.write(ed.toPlainText())
            SUITE.materialize_engines(self.runtime_dir)
            self.log("[EDIT] Saved your version of {}.\n".format(script))

    def setup_engine(self):
        # Set by a host that can open the classic window (the standalone Qt app can; an
        # embedding program cannot, because sys.executable is then the host's own binary).
        if self.classic_launcher is not None:
            if QMessageBox.question(
                    self, "Setup MM-PBSA Engine",
                    "Engine setup and the MM-PBSA parameter editor are in the classic "
                    "window, which has not been rebuilt in this interface yet.\n\n"
                    "Open it now? This app stays open.") != QMessageBox.StandardButton.Yes:
                return
            try:
                self.classic_launcher()
            except Exception as exc:
                QMessageBox.warning(self, "Setup MM-PBSA Engine",
                                    "Could not open the classic window:\n{}".format(exc))
            return
        QMessageBox.information(
            self, "Setup MM-PBSA Engine",
            "The MM-PBSA engine is installed from the classic front end's "
            "'Setup MM-PBSA Engine' for now.\n\nIt creates a micromamba environment with "
            "gmx_MMPBSA and AmberTools, which can take a while and needs the network.")

    def cleanup(self):
        SUITE.shutil.rmtree(self.runtime_dir, ignore_errors=True)
