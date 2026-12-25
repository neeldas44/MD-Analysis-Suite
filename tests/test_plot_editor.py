"""Restyling a figure: which title slot is in use, and keeping the legend in step."""
import os
import sys
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import importlib.util

# PySide6 absent is a real environment: the Tk app must still test. Installed but
# unimportable is a broken install, and these are a third of the suite, so skipping
# them would report green on a broken Qt. Let that raise.
if importlib.util.find_spec("PySide6") is None:
    HAVE_QT = False
else:
    from PySide6.QtWidgets import QApplication
    import plot_editor as PE
    HAVE_QT = True


@unittest.skipUnless(HAVE_QT, "PySide6 not installed")
class TitleSlot(unittest.TestCase):
    def tearDown(self):
        plt.close("all")
        matplotlib.rcdefaults()

    def test_a_centred_title_is_found(self):
        matplotlib.rcdefaults()
        fig, ax = plt.subplots()
        ax.set_title("RMSD")
        loc, art = PE.title_artist(ax)
        self.assertEqual((loc, art.get_text()), ("center", "RMSD"))

    def test_a_left_title_is_found_where_get_title_reads_empty(self):
        # what the Modern style does, and what get_title() misses
        matplotlib.rcParams["axes.titlelocation"] = "left"
        fig, ax = plt.subplots()
        ax.set_title("RMSD")
        self.assertEqual(ax.get_title(), "")
        loc, art = PE.title_artist(ax)
        self.assertEqual((loc, art.get_text()), ("left", "RMSD"))

    def test_an_untitled_axes_reports_where_a_title_would_go(self):
        matplotlib.rcParams["axes.titlelocation"] = "left"
        fig, ax = plt.subplots()
        loc, art = PE.title_artist(ax)
        self.assertEqual(loc, "left")
        self.assertEqual(art.get_text(), "")

    def test_editing_writes_back_into_the_slot_in_use(self):
        matplotlib.rcParams["axes.titlelocation"] = "left"
        fig, ax = plt.subplots()
        ax.set_title("RMSD")
        loc, _ = PE.title_artist(ax)
        ax.set_title("Edited", loc=loc)
        self.assertEqual(PE.title_artist(ax)[1].get_text(), "Edited")
        self.assertEqual(ax.get_title(), "", "a second, centred title was created")


@unittest.skipUnless(HAVE_QT, "PySide6 not installed")
class Colours(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def _fig(self):
        fig, ax = plt.subplots()
        ax.plot([0, 1], [0, 1], color="#1f77b4", label="Backbone")
        ax.plot([0, 1], [1, 0], color="#ff7f0e", label="Ligand")
        ax.legend()
        return fig, ax

    def test_series_are_listed_by_their_legend_label(self):
        fig, ax = self._fig()
        self.assertEqual([n for n, _ in PE.series_of(ax)], ["Backbone", "Ligand"])

    def test_an_unlabelled_line_still_gets_a_name(self):
        fig, ax = plt.subplots()
        ax.plot([0, 1], [0, 1])
        self.assertEqual(PE.series_of(ax)[0][0], "Line 1")

    def test_colour_round_trips(self):
        fig, ax = self._fig()
        line = ax.get_lines()[0]
        PE.set_artist_color(line, "#d62728")
        self.assertEqual(PE.artist_color(line), "#d62728")

    def test_the_legend_swatch_follows_the_series(self):
        fig, ax = self._fig()
        line = ax.get_lines()[0]
        PE.set_artist_color(line, "#d62728")
        handle_before = PE.artist_color(ax.get_legend().legend_handles[0])
        self.assertNotEqual(handle_before, "#d62728", "nothing to prove if it already matched")
        PE.sync_legend(ax)
        self.assertEqual(PE.artist_color(ax.get_legend().legend_handles[0]), "#d62728")

    def test_syncing_only_moves_the_series_that_changed(self):
        fig, ax = self._fig()
        PE.set_artist_color(ax.get_lines()[0], "#d62728")
        PE.sync_legend(ax)
        self.assertEqual(PE.artist_color(ax.get_legend().legend_handles[1]), "#ff7f0e")

    def test_syncing_an_axes_with_no_legend_is_harmless(self):
        fig, ax = plt.subplots()
        ax.plot([0, 1], [0, 1])
        PE.sync_legend(ax)

    def test_a_contour_set_is_offered_a_colormap(self):
        fig, ax = plt.subplots()
        ax.contourf([[1, 2], [3, 4]])
        self.assertTrue(PE.mappables_of(fig))

    def test_a_line_plot_is_not_offered_one(self):
        fig, ax = self._fig()
        self.assertEqual(PE.mappables_of(fig), [])

    def test_the_colormap_actually_changes(self):
        fig, ax = plt.subplots()
        ax.contourf([[1, 2], [3, 4]])
        m = PE.mappables_of(fig)[0]
        m.set_cmap("plasma")
        self.assertEqual(m.get_cmap().name, "plasma")


if __name__ == "__main__":
    unittest.main()


@unittest.skipUnless(HAVE_QT, "PySide6 not installed")
class SeriesOrder(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def test_the_prominent_line_is_listed_first_not_the_halo(self):
        # the house style draws a pale wide halo first, then the curve on top
        fig, ax = plt.subplots()
        halo, = ax.plot([0, 1], [0, 1], linewidth=0.6, color="#cce")
        curve, = ax.plot([0, 1], [0, 1], linewidth=2.0, color="#257de0")
        names = PE.series_of(ax)
        self.assertIs(names[0][1], curve, "the halo was offered as Line 1")
        self.assertEqual(names[0][0], "Line 1")

    def test_named_series_keep_their_own_order(self):
        fig, ax = plt.subplots()
        ax.plot([0, 1], [0, 1], label="Backbone", linewidth=0.5)
        ax.plot([0, 1], [1, 0], label="Ligand", linewidth=3.0)
        self.assertEqual([n for n, _ in PE.series_of(ax)], ["Backbone", "Ligand"])
