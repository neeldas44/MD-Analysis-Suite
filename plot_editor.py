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
    named, plain = [], []
    for ln in ax.get_lines():
        (plain if ln.get_label().startswith("_") else named).append(ln)
    out += [(ln.get_label(), ln) for ln in named]
    # the house style draws a pale wide halo under each curve, so in draw order the first
    # unnamed line is the halo and recolouring "Line 1" would look like nothing happened;
    # number them by how prominent they are instead
    plain.sort(key=lambda l: l.get_linewidth(), reverse=True)
    out += [("Line {}".format(i + 1), ln) for i, ln in enumerate(plain)]
    for i, patch in enumerate(getattr(ax, "patches", [])[:40]):
        out.append(("Bar {}".format(i + 1), patch))
    return out


def data_axes(fig):
    """The panels, without the colorbar.

    A colorbar is an Axes like any other, so offering its title and labels as editable
    would just confuse; its tick font still follows the figure-wide font setting.
    """
    return [a for a in fig.axes if a.get_label() != "<colorbar>"] or list(fig.axes)


def figure_titles(fig):
    """The heading above the panels.

    The house style draws it with fig.text rather than suptitle, so it is neither a
    suptitle nor any Axes' title, and looking only at the Axes missed the one piece of
    text people most want to change.
    """
    return [t for t in fig.texts if t.get_text().strip()]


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
        axes = data_axes(self.fig)
        if not axes:
            self.form.addWidget(QLabel("This figure has no axes to edit."))
            return
        multi = len(axes) > 1

        colours = QGroupBox("Series colours")
        cv = QVBoxLayout(colours)
        any_series = False
        for n, ax in enumerate(axes, 1):
            items = series_of(ax)
            if not items:
                continue
            any_series = True
            if multi:
                head = QLabel("<b>Panel {}</b>".format(n))
                cv.addWidget(head)
            for label, artist in items:
                row = QHBoxLayout()
                name = QLabel(label)
                name.setWordWrap(True)
                swatch = QPushButton()
                swatch.setFixedWidth(64)
                self._paint(swatch, artist_color(artist))
                swatch.clicked.connect(
                    lambda _=False, a=artist, b=swatch, x=ax: self._pick_colour(a, b, x))
                row.addWidget(name, 1)
                row.addWidget(swatch)
                cv.addLayout(row)
        if not any_series:
            cv.addWidget(QLabel("No line or bar series; this figure is coloured by a scale."))
        self.form.addWidget(colours)

        self._mappables = mappables_of(self.fig)
        if self._mappables:
            box = QGroupBox("Colour scale")
            bv = QFormLayout(box)
            self.cmap_box = QComboBox()
            self.cmap_box.addItems(COLORMAPS)
            current = getattr(self._mappables[0].get_cmap(), "name", "viridis")
            if current not in COLORMAPS:
                self.cmap_box.insertItem(0, current)
            self.cmap_box.setCurrentText(current)
            self.cmap_box.currentTextChanged.connect(self._set_cmap)
            bv.addRow("Colormap", self.cmap_box)
            self.form.addWidget(box)

        first = axes[0]
        fonts = QGroupBox("Font sizes")
        fv = QFormLayout(fonts)
        self.font_spins = {}
        heads = figure_titles(self.fig)
        start = {"figtitle": heads[0].get_fontsize() if heads else 16.0,
                 "title": title_artist(first)[1].get_fontsize(),
                 "labels": first.xaxis.label.get_fontsize(),
                 "ticks": (first.get_xticklabels() or [first.title])[0].get_fontsize(),
                 "legend": (first.get_legend().get_texts()[0].get_fontsize()
                            if first.get_legend() and first.get_legend().get_texts()
                            else first.xaxis.label.get_fontsize())}
        rows = ((("Figure heading", "figtitle"),) if heads else ()) + FONT_KEYS
        for label, key in rows:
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
        for i, t in enumerate(heads):
            e = QLineEdit(t.get_text())
            e.textChanged.connect(lambda v, tt=t: (tt.set_text(v), self._draw()))
            tv.addRow("Heading" if len(heads) == 1 else "Heading {}".format(i + 1), e)
        self._title_slots = {}
        for n, ax in enumerate(axes, 1):
            loc, art = title_artist(ax)
            self._title_slots[ax] = loc
            pre = "Panel {} ".format(n) if multi else ""
            te = QLineEdit(art.get_text())
            te.textChanged.connect(
                lambda v, a=ax, l=loc: (a.set_title(v, loc=l), self._draw()))
            xe = QLineEdit(ax.get_xlabel())
            xe.textChanged.connect(lambda v, a=ax: (a.set_xlabel(v), self._draw()))
            ye = QLineEdit(ax.get_ylabel())
            ye.textChanged.connect(lambda v, a=ax: (a.set_ylabel(v), self._draw()))
            tv.addRow(pre + "title", te)
            tv.addRow(pre + "x label", xe)
            tv.addRow(pre + "y label", ye)
        self.form.addWidget(text)

        legs = [(n, ax) for n, ax in enumerate(axes, 1) if ax.get_legend() is not None]
        if legs:
            leg = QGroupBox("Legend text")
            lv = QFormLayout(leg)
            for n, ax in legs:
                pre = "Panel {} ".format(n) if multi else ""
                for i, t in enumerate(ax.get_legend().get_texts()):
                    e = QLineEdit(t.get_text())
                    e.textChanged.connect(lambda v, tt=t: (tt.set_text(v), self._draw()))
                    lv.addRow("{}entry {}".format(pre, i + 1), e)
            self.form.addWidget(leg)

        row = QHBoxLayout()
        for label, slot in (("Close without saving", self.reject),
                            ("Save to the run folder", self._save)):
            b = QPushButton(label)
            b.clicked.connect(slot)
            row.addWidget(b)
        holder = QWidget()
        holder.setLayout(row)
        self.form.addWidget(holder)
        note = QLabel("Nothing is written until you save. Saving rewrites the PNG and the "
                      "PDF beside it; only the styling changes, never the numbers.")
        note.setWordWrap(True)
        note.setStyleSheet("color:#888")
        self.form.addWidget(note)

    # ------------------------------------------------------------------ acts
    def _paint(self, button, hexcolor):
        button.setStyleSheet("background:{}; border:1px solid #666".format(hexcolor))
        button.setToolTip(hexcolor)

    def _draw(self):
        self.canvas.draw_idle()

    def _pick_colour(self, artist, swatch, ax=None):
        c = QColorDialog.getColor(QColor(artist_color(artist)), self, "Series colour")
        if not c.isValid():
            return
        set_artist_color(artist, c.name())
        for a in ([ax] if ax is not None else data_axes(self.fig)):
            sync_legend(a)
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
        if key == "figtitle":
            for t in figure_titles(self.fig):
                t.set_fontsize(size)
            self._draw()
            return
        for ax in data_axes(self.fig):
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
