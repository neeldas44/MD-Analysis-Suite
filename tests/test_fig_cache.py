"""Capturing the live figure behind a written image, and restyling it later."""
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import fig_cache


class CacheTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.old = os.environ.get(fig_cache.CACHE_ENV)
        os.environ[fig_cache.CACHE_ENV] = os.path.join(self.tmp.name, "cache")
        self.png = os.path.join(self.tmp.name, "plot_rmsd.png")

    def tearDown(self):
        if self.old is None:
            os.environ.pop(fig_cache.CACHE_ENV, None)
        else:
            os.environ[fig_cache.CACHE_ENV] = self.old
        plt.close("all")
        self.tmp.cleanup()

    def _fig(self):
        fig, ax = plt.subplots()
        ax.plot([0, 1, 2], [3, 4, 5], color="#1f77b4", label="Backbone")
        ax.set_title("RMSD")
        ax.legend()
        return fig

    def test_nothing_is_captured_without_the_hook(self):
        self._fig().savefig(self.png)
        self.assertFalse(fig_cache.editable(self.png))

    def test_the_hook_captures_what_savefig_writes(self):
        with fig_cache.capture():
            self._fig().savefig(self.png)
        self.assertTrue(os.path.isfile(self.png))
        self.assertTrue(fig_cache.editable(self.png))

    def test_the_hook_is_removed_again(self):
        from matplotlib.figure import Figure
        before = Figure.savefig
        with fig_cache.capture():
            pass
        self.assertIs(Figure.savefig, before)

    def test_the_hook_is_removed_even_when_the_engine_raises(self):
        from matplotlib.figure import Figure
        before = Figure.savefig
        try:
            with fig_cache.capture():
                raise ValueError("engine blew up")
        except ValueError:
            pass
        self.assertIs(Figure.savefig, before)

    def test_the_restored_figure_keeps_its_data_and_colours(self):
        with fig_cache.capture():
            self._fig().savefig(self.png)
        fig = fig_cache.load(self.png)
        self.assertIsNotNone(fig)
        line = fig.axes[0].get_lines()[0]
        self.assertEqual(list(line.get_ydata()), [3, 4, 5])
        self.assertEqual(line.get_label(), "Backbone")
        # the Modern style puts the title in the left slot, so read whichever is set
        titles = [fig.axes[0].get_title(loc=l) for l in ("center", "left", "right")]
        self.assertIn("RMSD", titles)

    def test_a_plain_savefig_leaves_the_pickle_as_it_was(self):
        # why the editor must go through write(): the hook only runs during an engine
        with fig_cache.capture():
            self._fig().savefig(self.png)
        fig = fig_cache.load(self.png)
        fig.axes[0].get_lines()[0].set_color("#d62728")
        fig.savefig(self.png)
        self.assertEqual(fig_cache.load(self.png).axes[0].get_lines()[0].get_color(),
                         "#1f77b4")

    def test_write_updates_the_image_and_the_pickle_together(self):
        with fig_cache.capture():
            self._fig().savefig(self.png)
        fig = fig_cache.load(self.png)
        fig.axes[0].get_lines()[0].set_color("#d62728")
        self.assertTrue(fig_cache.write(fig, self.png))
        again = fig_cache.load(self.png)
        self.assertEqual(again.axes[0].get_lines()[0].get_color(), "#d62728")

    def test_write_keeps_the_pdf_beside_the_png_in_step(self):
        pdf = os.path.splitext(self.png)[0] + ".pdf"
        with fig_cache.capture():
            f = self._fig()
            f.savefig(self.png)
            f.savefig(pdf)
        before = os.path.getsize(pdf)
        fig = fig_cache.load(self.png)
        fig.axes[0].set_title("Edited")
        fig_cache.write(fig, self.png)
        self.assertTrue(os.path.isfile(pdf))
        self.assertNotEqual(os.path.getsize(pdf), before)

    def test_only_the_named_extensions_are_captured(self):
        pdf = os.path.join(self.tmp.name, "plot_rmsd.pdf")
        with fig_cache.capture(exts=(".png",)):
            self._fig().savefig(pdf)
        self.assertFalse(fig_cache.editable(pdf))

    def test_two_images_do_not_share_a_pickle(self):
        other = os.path.join(self.tmp.name, "plot_fel.png")
        self.assertNotEqual(fig_cache.key_for(self.png), fig_cache.key_for(other))

    def test_an_unpicklable_figure_is_reported_not_raised(self):
        fig, ax = plt.subplots()
        ax.plot([0, 1], [1, 0])
        fig._unpicklable = lambda x: x          # a lambda cannot be pickled
        self.assertFalse(fig_cache.save(fig, self.png))
        self.assertFalse(fig_cache.editable(self.png))

    def test_no_half_written_pickle_is_left_behind(self):
        fig, ax = plt.subplots()
        fig._unpicklable = lambda x: x
        fig_cache.save(fig, self.png)
        leftovers = [n for n in os.listdir(fig_cache.cache_dir())] if os.path.isdir(
            fig_cache.cache_dir()) else []
        self.assertEqual([n for n in leftovers if n.endswith(".part")], [])

    def test_loading_something_that_was_never_captured_gives_none(self):
        self.assertIsNone(fig_cache.load(self.png))

    def test_a_corrupt_pickle_does_not_raise(self):
        os.makedirs(fig_cache.cache_dir(), exist_ok=True)
        with open(fig_cache.path_for(self.png), "wb") as fh:
            fh.write(b"not a pickle")
        self.assertIsNone(fig_cache.load(self.png))

    def test_the_cache_is_not_in_the_run_folder(self):
        # a pickle that travelled with a shared run folder would run code on whoever opened it
        with fig_cache.capture():
            self._fig().savefig(self.png)
        run_folder = os.path.dirname(self.png)
        self.assertNotIn(fig_cache.path_for(self.png), 
                         [os.path.join(run_folder, n) for n in os.listdir(run_folder)])


if __name__ == "__main__":
    unittest.main()


class SaveOptions(unittest.TestCase):
    """The engines save with bbox_inches='tight'; rewriting without it crops the heading."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.old = os.environ.get(fig_cache.CACHE_ENV)
        os.environ[fig_cache.CACHE_ENV] = os.path.join(self.tmp.name, "cache")
        self.png = os.path.join(self.tmp.name, "p.png")

    def tearDown(self):
        if self.old is None:
            os.environ.pop(fig_cache.CACHE_ENV, None)
        else:
            os.environ[fig_cache.CACHE_ENV] = self.old
        plt.close("all")
        self.tmp.cleanup()

    def _fig(self):
        fig, ax = plt.subplots()
        ax.plot([0, 1], [0, 1])
        fig.text(0.125, 1.0, "Heading above the axes", size=16, ha="left", va="bottom")
        return fig

    def test_the_options_are_remembered(self):
        with fig_cache.capture():
            self._fig().savefig(self.png, dpi=600, bbox_inches="tight")
        kw = fig_cache.save_kwargs(self.png)
        self.assertEqual(kw.get("bbox_inches"), "tight")
        self.assertEqual(kw.get("dpi"), 600)

    def test_rewriting_keeps_the_heading_that_sits_above_the_axes(self):
        with fig_cache.capture():
            self._fig().savefig(self.png, dpi=100, bbox_inches="tight")
        tall = Image_height(self.png)
        fig = fig_cache.load(self.png)
        fig_cache.write(fig, self.png)
        self.assertEqual(Image_height(self.png), tall,
                         "the heading was cropped, so bbox_inches was not reused")

    def test_unknown_options_are_not_carried_over(self):
        with fig_cache.capture():
            self._fig().savefig(self.png, format="png")
        self.assertNotIn("format", fig_cache.save_kwargs(self.png))


def Image_height(path):
    with open(path, "rb") as fh:
        fh.seek(20)
        import struct
        return struct.unpack(">I", fh.read(4))[0]
