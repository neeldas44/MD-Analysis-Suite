"""The loading screen: its bar, its messages, and that it always goes away.

A splash that fails to close leaves an always-on-top window over the app, so these care
more about it stopping, and about the bar landing on the bar drawn into the artwork,
than about how it looks.
"""
import importlib.util
import os
import sys
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# PySide6 absent is a real environment: the Tk app must still test. Installed but
# unimportable is a broken install, and skipping would report green on a broken Qt.
HAVE_QT = importlib.util.find_spec("PySide6") is not None
if HAVE_QT:
    from PySide6.QtGui import QPixmap
    from PySide6.QtWidgets import QApplication
    import splash as S
    app = QApplication.instance() or QApplication([])


@unittest.skipUnless(HAVE_QT, "PySide6 not installed")
class Artwork(unittest.TestCase):
    def test_the_bar_sits_inside_the_picture(self):
        left, top, right, bottom = S.BAR
        self.assertTrue(0.0 < left < right < 1.0, S.BAR)
        self.assertTrue(0.0 < top < bottom < 1.0, S.BAR)

    def test_the_live_bar_lands_on_the_drawn_one(self):
        """The artwork has a bar painted into it; BAR must name that bar, not a guess."""
        art = QPixmap(S.ART)
        self.assertFalse(art.isNull(), "splash.png is missing")
        img = art.toImage()
        w, h = img.width(), img.height()
        mid_y = int((S.BAR[1] + S.BAR[3]) / 2 * h)
        # just inside each end of where we intend to paint, the picture must already be bar
        for frac in (S.BAR[0] + 0.004, S.BAR[2] - 0.004):
            c = img.pixelColor(int(frac * w), mid_y)
            self.assertNotEqual((c.red(), c.green(), c.blue()), (255, 255, 255),
                                "BAR reaches past the drawn bar at x=%.3f" % frac)
        # and just outside it, white page
        c = img.pixelColor(int((S.BAR[2] + 0.02) * w), mid_y)
        self.assertEqual((c.red(), c.green(), c.blue()), (255, 255, 255),
                         "BAR stops short of the drawn bar")

    def test_it_keeps_the_pictures_shape(self):
        w = S.Splash(version="v0", width=600)
        try:
            art = QPixmap(S.ART)
            self.assertAlmostEqual(w.height() / w.width(), art.height() / art.width(), places=2)
        finally:
            w.finish()


@unittest.skipUnless(HAVE_QT, "PySide6 not installed")
class Messages(unittest.TestCase):
    def test_there_are_plenty_and_none_repeat(self):
        self.assertGreater(len(S.MESSAGES), 15)
        self.assertEqual(len(S.MESSAGES), len(set(S.MESSAGES)))

    def test_a_full_cycle_shows_every_one_before_repeating(self):
        # a shuffled queue, not independent draws: a short list drawn at random repeats
        # a line within a few seconds surprisingly often
        w = S.Splash(version="v0")
        try:
            seen = {w._message}
            for _ in range(len(S.MESSAGES) - 1):
                w._rotate()
                seen.add(w._message)
            self.assertEqual(seen, set(S.MESSAGES))
            w._rotate()                      # past the end: refills rather than raising
        finally:
            w.finish()


@unittest.skipUnless(HAVE_QT, "PySide6 not installed")
class Progress(unittest.TestCase):
    def setUp(self):
        self.w = S.Splash(version="v1.0.0")

    def tearDown(self):
        self.w.finish()

    def test_it_starts_empty_and_only_moves_forward(self):
        self.assertEqual(self.w._target, 0.0)
        self.w.set_progress(0.5)
        self.w.set_progress(0.2)             # a bar that retreats looks broken
        self.assertEqual(self.w._target, 0.5)

    def test_out_of_range_values_are_clamped(self):
        self.w.set_progress(-1.0)
        self.assertEqual(self.w._target, 0.0)
        self.w.set_progress(9.0)
        self.assertEqual(self.w._target, 1.0)

    def test_finishing_early_still_completes_the_bar(self):
        self.w.set_progress(0.4)
        self.w.finish()                      # tearDown's second finish must also be safe
        self.assertEqual(self.w._target, 1.0)

    def test_finish_stops_both_timers(self):
        self.w.finish()
        self.assertFalse(self.w._tick.isActive())
        self.assertFalse(self.w._next.isActive())

    def test_it_paints_at_every_stage(self):
        for f in (0.0, 0.5, 1.0):
            self.w.set_progress(f)
            self.assertFalse(self.w.grab().isNull())


@unittest.skipUnless(HAVE_QT, "PySide6 not installed")
class Stages(unittest.TestCase):
    """The import table the bar is driven by, in md_analysis_suite_qt."""

    def setUp(self):
        import md_analysis_suite_qt as Q
        self.Q = Q

    def test_they_only_go_forward_and_stay_in_range(self):
        marks = [m for _, m in self.Q.STAGES]
        self.assertEqual(marks, sorted(marks))
        self.assertTrue(all(0.0 < m < 1.0 for m in marks), marks)

    def test_they_stop_short_of_where_the_window_takes_over(self):
        self.assertLess(self.Q.STAGES[-1][1], 0.97)

    def test_they_name_the_slow_imports(self):
        named = [n for n, _ in self.Q.STAGES]
        for heavy in ("numpy", "matplotlib", "analysis_widget"):
            self.assertIn(heavy, named)

    def test_every_one_can_actually_be_imported(self):
        import importlib
        for name, _ in self.Q.STAGES:
            importlib.import_module(name)    # a typo here would silently flatten the bar


if __name__ == "__main__":
    unittest.main()
