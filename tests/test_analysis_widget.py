"""The Qt analysis view: it builds, reads the real step list, and queues real runs.

The run folders are made here rather than pointed at a machine, so these pass on a clean
checkout and in CI.
"""
import os
import sys
import tempfile
import unittest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import importlib.util

# PySide6 absent is a real environment: the Tk app must still test. Installed but
# unimportable is a broken install, and these are a third of the suite, so skipping
# them would report green on a broken Qt. Let that raise.
if importlib.util.find_spec("PySide6") is None:
    HAVE_QT = False
else:
    from PySide6.QtWidgets import QApplication
    import analysis_widget as AW
    import md_analysis_suite_win as SUITE
    HAVE_QT = True


def make_run(parent, name="run_a", files=("md.xtc", "md.tpr", "md.gro")):
    """A folder that looks like a finished run. Discovery matches on names, not contents."""
    d = os.path.join(parent, name)
    os.makedirs(d, exist_ok=True)
    for n in files:
        open(os.path.join(d, n), "wb").close()
    return d


@unittest.skipUnless(HAVE_QT, "PySide6 not installed")
class WidgetTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.run = make_run(self.tmp.name)
        self.w = AW.AnalysisWidget()

    def tearDown(self):
        self.w.cleanup()
        self.tmp.cleanup()

    def test_every_pipeline_step_gets_a_checkbox(self):
        self.assertEqual(len(self.w.mods), len(SUITE.PIPELINE_STEPS))
        for _label, script, _on in SUITE.PIPELINE_STEPS:
            self.assertIn(script, self.w.mods)

    def test_defaults_match_the_step_list(self):
        want = [s for _l, s, on in SUITE.PIPELINE_STEPS if on]
        self.assertEqual(self.w.selected_scripts(), want)

    def test_all_and_none(self):
        self.w._set_all(False)
        self.assertEqual(self.w.selected_scripts(), [])
        self.w._set_all(True)
        self.assertEqual(len(self.w.selected_scripts()), len(SUITE.PIPELINE_STEPS))

    def test_selected_scripts_keep_pipeline_order(self):
        order = [s for _l, s, _o in SUITE.PIPELINE_STEPS]
        self.w._set_all(True)
        self.assertEqual(self.w.selected_scripts(), order)

    def test_engines_are_materialised(self):
        self.assertIn("rmsd.py", os.listdir(self.w.runtime_dir))

    def test_an_empty_folder_queues_nothing_and_stays_quiet(self):
        empty = tempfile.mkdtemp()
        self.assertEqual(self.w.add_folder_path(empty, quiet=True), 0)
        self.assertEqual(self.w.table.rowCount(), 0)

    def test_a_run_is_queued_with_its_files(self):
        self.assertEqual(self.w.add_folder_path(self.run, quiet=True), 1)
        self.assertEqual(self.w.table.rowCount(), 1)
        self.assertEqual(self.w.table.item(0, 0).text(), "Queued")
        self.assertTrue(self.w.table.item(0, 2).text().endswith("md.xtc"))
        self.assertTrue(self.w.table.item(0, 3).text().endswith("md.tpr"))

    def test_a_parent_of_several_runs_queues_them_all(self):
        make_run(self.tmp.name, "run_b")
        make_run(self.tmp.name, "run_c")
        self.assertEqual(self.w.add_folder_path(self.tmp.name, quiet=True), 3)

    def test_the_same_folder_is_not_queued_twice(self):
        self.w.add_folder_path(self.run, quiet=True)
        self.w.add_folder_path(self.run, quiet=True)
        self.assertEqual(self.w.table.rowCount(), 1)

    def test_a_run_without_a_topology_is_not_a_run(self):
        half = make_run(self.tmp.name, "half", files=("md.xtc",))
        self.assertEqual(self.w.add_folder_path(half, quiet=True), 0)

    def test_status_updates_reach_the_table(self):
        self.w.add_folder_path(self.run, quiet=True)
        self.w.set_status(self.run, "Running...")
        self.assertEqual(self.w.table.item(0, 0).text(), "Running...")

    def test_clear_all_empties_both_the_table_and_the_targets(self):
        self.w.add_folder_path(self.run, quiet=True)
        self.w.clear_all()
        self.assertEqual((self.w.table.rowCount(), self.w.targets), (0, {}))


if __name__ == "__main__":
    unittest.main()
