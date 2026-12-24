"""Restyle a figure an analysis produced, without re-running the analysis.

Works on the live figure fig_cache kept at savefig time, so colours, fonts and labels are
real matplotlib changes rather than image editing. The data is never touched: this changes
how a result looks, never what it says.
"""

import os

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QColorDialog, QComboBox, QDialog, QDoubleSpinBox, QFormLayout, QGroupBox, QHBoxLayout,
    QLabel, QLineEdit, QMessageBox, QPushButton, QScrollArea, QVBoxLayout, QWidget)

import fig_cache

COLORMAPS = ["viridis", "plasma", "inferno", "magma", "cividis", "Blues", "Reds",
             "YlGnBu", "coolwarm", "RdBu_r", "Spectral_r", "jet", "turbo"]

FONT_KEYS = (("Title", "title"), ("Axis labels", "labels"), ("Tick labels", "ticks"),
             ("Legend", "legend"))


def series_of(ax):
    """The artists worth offering a colour for, newest style first.

    Lines are the common case; bars and scatter points are collections. A contour set is a
    collection too but is coloured by a colormap, so it is handled separately.
    """
    out = []
    for i, ln in enumerate(ax.get_lines()):
        label = ln.get_label()
        if label.startswith("_"):
            label = "Line {}".format(i + 1)
        out.append((label, ln))
    for i, patch in enumerate(getattr(ax, "patches", [])[:40]):
        out.append(("Bar {}".format(i + 1), patch))
    return out


def title_artist(ax):
    """The title Text actually in use, and where it sits.

    An Axes carries three titles, one per location. The Modern style sets
    axes.titlelocation to 'left', so set_title puts the text in the left one while
    get_title() reads the centre one and comes back empty. Reading the wrong slot would
    show an empty title box and then write a second title beside the real one.
    """
    import matplotlib
    slots = (("center", ax.title),
             ("left", getattr(ax, "_left_title", ax.title)),
             ("right", getattr(ax, "_right_title", ax.title)))
    for loc, art in slots:
        if art.get_text():
            return loc, art
    loc = matplotlib.rcParams.get("axes.titlelocation", "center")
    return loc, dict(slots).get(loc, ax.title)


def mappables_of(fig):
    """Things coloured by a colormap: images, contour sets, scatter collections."""
    found = []
    for ax in fig.axes:
        for im in getattr(ax, "images", []):
            found.append(im)
        for col in getattr(ax, "collections", []):
            if hasattr(col, "set_cmap") and getattr(col, "get_array", lambda: None)() is not None:
                found.append(col)
    return found


def artist_color(a):
    for getter in ("get_color", "get_facecolor"):
        if hasattr(a, getter):
            try:
                c = getattr(a, getter)()
                if isinstance(c, (list, tuple)) and c and isinstance(c[0], (list, tuple)):
                    c = c[0]
                from matplotlib.colors import to_hex
                return to_hex(c)
            except Exception:
                continue
    return "#000000"


def set_artist_color(a, hexcolor):
    for setter in ("set_color", "set_facecolor"):
        if hasattr(a, setter):
            try:
                getattr(a, setter)(hexcolor)
                return True
            except Exception:
                continue
    return False


def sync_legend(ax):
    """Make the legend follow the series it describes.

    A legend holds its own copies of the handles, so recolouring a line leaves the swatch
    on the old colour. Rebuilding with ax.legend() would fix the colour but drop any proxy
    handle an engine added by hand, so the existing handles are recoloured in place,
    matched to their series by the label the legend shows.
    """
    leg = ax.get_legend()
    if leg is None:
        return
    by_label = {}
    for label, artist in series_of(ax):
        by_label.setdefault(label, artist)
    handles = list(getattr(leg, "legend_handles", []) or [])
    texts = list(leg.get_texts())
    for handle, text in zip(handles, texts):
        artist = by_label.get(text.get_text())
        if artist is not None and handle is not None:
            set_artist_color(handle, artist_color(artist))


class PlotEditor(QDialog):
    """Colours, colormap, fonts and labels for one figure."""

    def __init__(self, image_path, parent=None):
        super().__init__(parent)
        self.image_path = image_path
        self.fig = fig_cache.load(image_path)
        self.setWindowTitle("Edit {}".format(os.path.basename(image_path)))
        self.resize(1320, 840)

        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        self.canvas = FigureCanvasQTAgg(self.fig)

        outer = QHBoxLayout(self)
        outer.addWidget(self.canvas, 3)

        side = QScrollArea()
        side.setWidgetResizable(True)
        side.setMinimumWidth(330)
        panel = QWidget()
        self.form = QVBoxLayout(panel)
        self._build_controls()
        self.form.addStretch()
        side.setWidget(panel)
        outer.addWidget(side, 1)

    # ------------------------------------------------------------------ build
    def _build_controls(self):
        ax = self.fig.axes[0] if self.fig.axes else None
        if ax is None:
            self.form.addWidget(QLabel("This figure has no axes to edit."))
            return

        colours = QGroupBox("Series colours")
        cv = QVBoxLayout(colours)
        self._series = series_of(ax)
        if not self._series:
            cv.addWidget(QLabel("No line or bar series in this figure."))
        for label, artist in self._series:
            row = QHBoxLayout()
            name = QLabel(label)
            name.setWordWrap(True)
            swatch = QPushButton()
            swatch.setFixedWidth(64)
            self._paint(swatch, artist_color(artist))
            swatch.clicked.connect(
                lambda _=False, a=artist, b=swatch: self._pick_colour(a, b))
            row.addWidget(name, 1)
            row.addWidget(swatch)
            cv.addLayout(row)
        self.form.addWidget(colours)

        self._mappables = mappables_of(self.fig)
        if self._mappables:
            box = QGroupBox("Colormap")
            bv = QFormLayout(box)
            self.cmap_box = QComboBox()
            self.cmap_box.addItems(COLORMAPS)
            current = getattr(self._mappables[0].get_cmap(), "name", "viridis")
            if current not in COLORMAPS:
                self.cmap_box.insertItem(0, current)
            self.cmap_box.setCurrentText(current)
            self.cmap_box.currentTextChanged.connect(self._set_cmap)
            bv.addRow("Scale", self.cmap_box)
            self.form.addWidget(box)

        fonts = QGroupBox("Font sizes")
        fv = QFormLayout(fonts)
        self.font_spins = {}
        self._title_loc, self._title_art = title_artist(ax)
        start = {"title": self._title_art.get_fontsize(),
                 "labels": ax.xaxis.label.get_fontsize(),
                 "ticks": (ax.get_xticklabels() or [ax.title])[0].get_fontsize(),
                 "legend": (ax.get_legend().get_texts()[0].get_fontsize()
                            if ax.get_legend() and ax.get_legend().get_texts()
                            else ax.xaxis.label.get_fontsize())}
        for label, key in FONT_KEYS:
            sp = QDoubleSpinBox()
            sp.setRange(4.0, 48.0)
            sp.setSingleStep(1.0)
            sp.setValue(float(start[key]))
            sp.valueChanged.connect(lambda v, k=key: self._set_font(k, v))
            self.font_spins[key] = sp
            fv.addRow(label, sp)
        self.form.addWidget(fonts)

        text = QGroupBox("Text")
        tv = QFormLayout(text)
        self.title_edit = QLineEdit(self._title_art.get_text())
        self.title_edit.textChanged.connect(
            lambda t: (ax.set_title(t, loc=self._title_loc), self._draw()))
        self.xlabel_edit = QLineEdit(ax.get_xlabel())
        self.xlabel_edit.textChanged.connect(lambda t: (ax.set_xlabel(t), self._draw()))
        self.ylabel_edit = QLineEdit(ax.get_ylabel())
        self.ylabel_edit.textChanged.connect(lambda t: (ax.set_ylabel(t), self._draw()))
        tv.addRow("Title", self.title_edit)
        tv.addRow("X label", self.xlabel_edit)
        tv.addRow("Y label", self.ylabel_edit)
        self.form.addWidget(text)

        if ax.get_legend() is not None:
            leg = QGroupBox("Legend text")
            lv = QFormLayout(leg)
            for i, t in enumerate(ax.get_legend().get_texts()):
                e = QLineEdit(t.get_text())
                e.textChanged.connect(lambda s, tt=t: (tt.set_text(s), self._draw()))
                lv.addRow("Entry {}".format(i + 1), e)
            self.form.addWidget(leg)

        row = QHBoxLayout()
        for label, slot in (("Revert", self._revert), ("Close", self.reject),
                            ("Save to the run folder", self._save)):
            b = QPushButton(label)
            b.clicked.connect(slot)
            row.addWidget(b)
        holder = QWidget()
        holder.setLayout(row)
        self.form.addWidget(holder)
        note = QLabel("Saving rewrites the PNG and the PDF beside it. Only the styling "
                      "changes; the numbers behind the figure are untouched.")
        note.setWordWrap(True)
        note.setStyleSheet("color:#888")
        self.form.addWidget(note)

    # ------------------------------------------------------------------ acts
    def _paint(self, button, hexcolor):
        button.setStyleSheet("background:{}; border:1px solid #666".format(hexcolor))
        button.setToolTip(hexcolor)

    def _draw(self):
        self.canvas.draw_idle()

    def _pick_colour(self, artist, swatch):
        c = QColorDialog.getColor(QColor(artist_color(artist)), self, "Series colour")
        if not c.isValid():
            return
        set_artist_color(artist, c.name())
        for ax in self.fig.axes:
            sync_legend(ax)
        self._paint(swatch, c.name())
        self._draw()

    def _set_cmap(self, name):
        for m in self._mappables:
            try:
                m.set_cmap(name)
            except Exception:
                pass
        self._draw()

    def _set_font(self, key, size):
        for ax in self.fig.axes:
            if key == "title":
                title_artist(ax)[1].set_fontsize(size)
            elif key == "labels":
                ax.xaxis.label.set_fontsize(size)
                ax.yaxis.label.set_fontsize(size)
            elif key == "ticks":
                for t in ax.get_xticklabels() + ax.get_yticklabels():
                    t.set_fontsize(size)
            elif key == "legend" and ax.get_legend() is not None:
                for t in ax.get_legend().get_texts():
                    t.set_fontsize(size)
        self._draw()

    def _revert(self):
        fresh = fig_cache.load(self.image_path)
        if fresh is None:
            return
        QMessageBox.information(self, "Reverted",
                                "Reopen the editor to start again from the saved figure.")
        self.reject()

    def _save(self):
        try:
            fig_cache.write(self.fig, self.image_path)
        except Exception as exc:
            QMessageBox.warning(self, "Could not save", str(exc))
            return
        QMessageBox.information(self, "Saved",
                                "Wrote {} and the PDF beside it.".format(
                                    os.path.basename(self.image_path)))
        self.accept()
