"""The window that covers the wait while the main window is built.

Starting the app imports numpy, matplotlib and the whole step registry before a single
widget exists: about four and a half seconds measured with -X importtime, almost none of
it ours. A splash turns that into something to read, and the bar tracks the imports
themselves, so it reaches the end exactly as the window appears.

It cannot animate on its own. Everything here runs on the GUI thread, and that thread is
busy importing, so no timer fires and no repaint happens. Progress is pushed in instead
and each push repaints synchronously, which works with the event loop blocked.
"""

import os
import random

from PySide6.QtCore import Qt, QRectF, QThread, QTimer
from PySide6.QtGui import QColor, QFont, QPainter, QPainterPath, QPixmap
from PySide6.QtWidgets import QApplication, QWidget

# Sampled from the artwork so the painted parts match it exactly.
INK = QColor(18, 32, 52)
BLUE = QColor(44, 110, 154)
TRACK = QColor(215, 223, 229)
MUTED = QColor(104, 122, 142)

ART = os.path.join(os.path.dirname(os.path.abspath(__file__)), "splash.png")

# Where the drawn bar sits in the artwork, as fractions of the image. Measured off the
# pixels, not estimated: the live bar is painted over the drawn one and has to land on it.
BAR = (0.0560, 0.5707, 0.4430, 0.6053)      # left, top, right, bottom

# Named outright rather than taken from the widget: the splash is built before anything
# sets an application font, and whatever Qt falls back to is not always one with glyphs.
FAMILIES = ["Segoe UI", "Inter", "Helvetica Neue", "DejaVu Sans", "Arial", "sans-serif"]

CREDIT = "created by SUHOTRA"

MESSAGES = [
    # Trajectory wrangling
    "Unwrapping the trajectory (again)...",
    "Asking the protein politely to stop leaving the box...",
    "Fitting to the first frame and hoping it was a good one...",
    "Looking for md_noPBC.xtc in all the usual places...",
    "Counting frames you will never actually look at...",
    # Analysis
    "Waiting for the RMSD to plateau...",
    "Deciding whether that drift is real or just the tumbling...",
    "Diagonalising a covariance matrix you did not ask about...",
    "Checking whether PC1 is a motion or an artefact...",
    "Assigning secondary structure, Kabsch and Sander style...",
    "Clustering frames into the three shapes that mattered...",
    "Binning a free-energy landscape at kT per contour...",
    "Measuring solvent-accessible surface, one probe at a time...",
    # MM-PBSA
    "Explaining to gmx_MMPBSA that the index file is fine...",
    "Subtracting two large numbers to get a small one...",
    "Rounding off the entropy term and looking away...",
    # Figures
    "Choosing a colormap that survives greyscale printing...",
    "Nudging the legend out of the data...",
    "Rendering at 300 dpi because a reviewer will ask...",
    # Short and snappy
    "Reticulating backbones...",
    "Herding hydrogen bonds...",
    "Persuading matplotlib to behave...",
]

GLIDE_MS = 90            # how long the bar takes to slide to a newly reported value
GLIDE_STEPS = 7          # repaints within that slide, so it travels rather than jumping
MESSAGE_MS = 1800        # how long each line stays up when the event loop is free


def _font(px, bold=False):
    f = QFont()
    f.setFamilies(FAMILIES)
    f.setPixelSize(max(9, int(px)))
    f.setBold(bold)
    return f


class Splash(QWidget):
    """Frameless, centred, always on top. Call finish() when the real window is ready."""

    def __init__(self, version="", width=900):
        super().__init__(None, Qt.WindowType.FramelessWindowHint |
                         Qt.WindowType.WindowStaysOnTopHint | Qt.WindowType.SplashScreen)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.version = version
        self.art = QPixmap(ART) if os.path.isfile(ART) else QPixmap()
        ratio = (self.art.height() / self.art.width()) if not self.art.isNull() else 9 / 16
        self.setFixedSize(width, int(round(width * ratio)))

        # shuffle rather than pick at random each time: a short list picked at random
        # repeats a line within a few seconds surprisingly often
        self._queue = random.sample(MESSAGES, len(MESSAGES))
        self._message = self._queue.pop()

        self._target = 0.0        # where the bar has been told to go
        self._shown = 0.0         # where it is drawn right now
        self._tick = QTimer(self)
        self._tick.timeout.connect(self._glide)
        self._tick.start(16)                       # only fires while the loop is free
        self._next = QTimer(self)
        self._next.timeout.connect(self._rotate)
        self._next.start(MESSAGE_MS)
        self._centre()

    def _centre(self):
        screen = QApplication.primaryScreen()
        if screen:
            self.move(screen.availableGeometry().center() - self.rect().center())

    def _rotate(self):
        if not self._queue:
            self._queue = random.sample(MESSAGES, len(MESSAGES))
        self._message = self._queue.pop()
        self.update()

    def _glide(self):
        """Ease what is drawn toward what was reported. Runs only when the loop is free."""
        if abs(self._shown - self._target) < 0.002:
            self._shown = self._target
            return
        self._shown += (self._target - self._shown) * 0.25
        self.update()

    def set_progress(self, fraction, message=None):
        """Report real progress, even from a blocked GUI thread.

        repaint() paints there and then rather than posting an event, which is the only
        way to show anything while the imports are running.
        """
        # never backwards: a bar that retreats looks broken
        self._target = max(self._target, max(0.0, min(1.0, float(fraction))))
        if message:
            self._message = message
        start = self._shown
        for i in range(1, GLIDE_STEPS + 1):
            self._shown = start + (self._target - start) * self._ease(i / float(GLIDE_STEPS))
            self.repaint()
            QApplication.processEvents()
            if i < GLIDE_STEPS:
                QThread.msleep(int(GLIDE_MS / GLIDE_STEPS))
        self._shown = self._target

    def finish(self, window=None):
        # to the end first: a bar that disappears part-way looks like it broke
        if self._target < 1.0:
            self.set_progress(1.0, "Ready.")
        self._tick.stop()
        self._next.stop()
        self.close()
        if window is not None:
            window.activateWindow()
            window.raise_()

    # ------------------------------------------------------------------ painting
    def paintEvent(self, _event):
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform)
        w, h = self.width(), self.height()

        if self.art.isNull():
            p.fillRect(self.rect(), QColor(255, 255, 255))
        else:
            p.drawPixmap(self.rect(), self.art)

        x0, y0 = BAR[0] * w, BAR[1] * h
        x1, y1 = BAR[2] * w, BAR[3] * h
        bar = QRectF(x0, y0, x1 - x0, y1 - y0)
        radius = bar.height() / 2.0

        # the artwork has a bar painted into it; cover it before drawing the live one
        p.fillRect(QRectF(x0 - 2, y0 - 2, bar.width() + 4, bar.height() + 4),
                   QColor(255, 255, 255))

        track = QPainterPath()
        track.addRoundedRect(bar, radius, radius)
        p.fillPath(track, TRACK)

        # Filled from the left to however far startup has actually got.
        if self._shown > 0.0:
            p.save()
            p.setClipPath(track)                    # keeps the end square inside the cap
            filled = QPainterPath()
            width = max(bar.height(), bar.width() * self._shown)
            filled.addRoundedRect(QRectF(bar.left(), bar.top(), width, bar.height()),
                                  radius, radius)
            p.fillPath(filled, BLUE)
            p.restore()

        # version, sitting on the line above the bar
        if self.version:
            p.setPen(MUTED)
            p.setFont(_font(h * 0.030))
            p.drawText(QRectF(x0, y0 - h * 0.068, bar.width(), h * 0.052),
                       int(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter),
                       self.version)

        # the rotating line, under the bar
        p.setPen(INK)
        p.setFont(_font(h * 0.036))
        p.drawText(QRectF(x0, y1 + h * 0.055, w * 0.40, h * 0.150),
                   int(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop |
                       Qt.TextFlag.TextWordWrap), self._message)

        p.setPen(MUTED)
        p.setFont(_font(h * 0.027))
        p.drawText(QRectF(x0, h - h * 0.098, w * 0.5, h * 0.052),
                   int(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter), CREDIT)
        p.end()

    @staticmethod
    def _ease(t):
        """Slow at both ends, quick through the middle, so the sweep does not look mechanical."""
        return t * t * (3.0 - 2.0 * t)
