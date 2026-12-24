"""The harness around an engine: cwd, environment, streams, input() and matplotlib state."""
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import engine_runner as E


def engine(dirpath, name, body):
    p = os.path.join(dirpath, name)
    with open(p, "w", encoding="utf-8") as fh:
        fh.write(body)
    return p


class Harness(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.rt = os.path.join(self.tmp.name, "engines")
        self.run = os.path.join(self.tmp.name, "run1")
        os.makedirs(self.rt)
        os.makedirs(self.run)
        self.out = []
        self.cb = E.Callbacks(log=self.out.append)

    def tearDown(self):
        self.tmp.cleanup()

    def test_engine_runs_inside_the_run_folder(self):
        engine(self.rt, "a.py", "import os; open('made_here.txt','w').write('x')")
        self.assertTrue(E.run_script("a.py", self.run, self.rt, self.cb))
        self.assertTrue(os.path.isfile(os.path.join(self.run, "made_here.txt")))

    def test_working_directory_is_restored(self):
        before = os.getcwd()
        engine(self.rt, "a.py", "pass")
        E.run_script("a.py", self.run, self.rt, self.cb)
        self.assertEqual(os.getcwd(), before)

    def test_restored_even_when_the_engine_raises(self):
        before, out, err = os.getcwd(), sys.stdout, sys.stderr
        engine(self.rt, "boom.py", "raise ValueError('bang')")
        self.assertFalse(E.run_script("boom.py", self.run, self.rt, self.cb))
        self.assertEqual((os.getcwd(), sys.stdout, sys.stderr), (before, out, err))
        self.assertIn("bang", "".join(self.out))

    def test_print_reaches_the_host(self):
        engine(self.rt, "a.py", "print('hello from the engine')")
        E.run_script("a.py", self.run, self.rt, self.cb)
        self.assertIn("hello from the engine", "".join(self.out))

    def test_input_is_answered_by_the_host(self):
        engine(self.rt, "a.py", "v = input('pick: ')\nopen('answer.txt','w').write(v)")
        cb = E.Callbacks(log=self.out.append, ask_input=lambda s, f, p: "42")
        E.run_script("a.py", self.run, self.rt, cb)
        with open(os.path.join(self.run, "answer.txt")) as fh:
            self.assertEqual(fh.read(), "42")
        self.assertIn("pick:", "".join(self.out))

    def test_builtin_input_is_put_back(self):
        import builtins
        orig = builtins.input
        engine(self.rt, "a.py", "pass")
        E.run_script("a.py", self.run, self.rt, self.cb)
        self.assertIs(builtins.input, orig)

    def test_a_nonzero_exit_is_a_failure_but_zero_is_not(self):
        engine(self.rt, "bad.py", "raise SystemExit(3)")
        engine(self.rt, "good.py", "raise SystemExit(0)")
        self.assertFalse(E.run_script("bad.py", self.run, self.rt, self.cb))
        self.assertTrue(E.run_script("good.py", self.run, self.rt, self.cb))

    def test_rcparams_do_not_leak_between_engines(self):
        import matplotlib as mpl
        engine(self.rt, "greedy.py", "import matplotlib as m; m.rcParams['font.size'] = 99")
        engine(self.rt, "reader.py",
               "import matplotlib as m; open('size.txt','w').write(str(m.rcParams['font.size']))")
        E.run_script("greedy.py", self.run, self.rt, self.cb)
        E.run_script("reader.py", self.run, self.rt, self.cb)
        with open(os.path.join(self.run, "size.txt")) as fh:
            self.assertNotEqual(float(fh.read()), 99.0)

    def test_font_scale_is_applied_once_not_compounded(self):
        import matplotlib as mpl
        engine(self.rt, "r.py",
               "import matplotlib as m; open('s.txt','a').write(str(m.rcParams['font.size'])+'\\n')")
        for _ in range(3):
            E.run_script("r.py", self.run, self.rt, self.cb, fig_font_mult=2.0)
        with open(os.path.join(self.run, "s.txt")) as fh:
            sizes = [float(x) for x in fh.read().split()]
        self.assertEqual(len(set(sizes)), 1, "the multiplier compounded across engines")


class Environment(unittest.TestCase):
    def test_files_are_published_to_the_engines(self):
        env = E.folder_environment({"xtc": "a.xtc", "tpr": "b.tpr", "gro": "c.gro", "ndx": ""})
        self.assertEqual(env["MD_XTC"], "a.xtc")
        self.assertEqual(env["MD_NDX"], "")
        self.assertEqual(env["MPLBACKEND"], "Agg")

    def test_mmpbsa_values_only_appear_when_there_is_an_input_file(self):
        plain = E.folder_environment({}, mmpbsa_cfg={"igb": 5})
        self.assertNotIn("MMPBSA_IGB", plain)
        full = E.folder_environment({}, mmpbsa_cfg={"igb": 5}, mmpbsa_in_path="x.in")
        self.assertEqual(full["MMPBSA_IGB"], "5")
        self.assertEqual(full["MD_MMPBSA_IN"], "x.in")

    def test_plot_style_maps_to_the_engines_two_values(self):
        self.assertEqual(E.folder_environment({}, plot_style="Classic")["MD_PLOT_STYLE"], "classic")
        self.assertEqual(E.folder_environment({}, plot_style="Modern")["MD_PLOT_STYLE"], "modern")


class Batch(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.rt = os.path.join(self.tmp.name, "e")
        os.makedirs(self.rt)
        self.f1 = os.path.join(self.tmp.name, "r1")
        self.f2 = os.path.join(self.tmp.name, "r2")
        os.makedirs(self.f1)
        os.makedirs(self.f2)
        self.out, self.status = [], {}

    def tearDown(self):
        self.tmp.cleanup()

    def cb(self, stop=None):
        return E.Callbacks(log=self.out.append,
                           set_status=lambda f, s: self.status.__setitem__(f, s),
                           should_stop=stop or (lambda: False))

    def items(self):
        r = {"xtc": "md.xtc", "tpr": "md.tpr", "gro": "", "ndx": ""}
        return [(self.f1, r), (self.f2, r)]

    def test_every_folder_gets_every_engine(self):
        engine(self.rt, "a.py", "open('ran.txt','w').write('1')")
        res = E.run_batch(self.items(), ["a.py"], self.rt, self.cb())
        self.assertEqual(res, {self.f1: True, self.f2: True})
        self.assertEqual(self.status[self.f1], "Done")
        for f in (self.f1, self.f2):
            self.assertTrue(os.path.isfile(os.path.join(f, "ran.txt")))

    def test_a_failing_engine_marks_only_its_folder(self):
        engine(self.rt, "boom.py", "raise ValueError('x')")
        res = E.run_batch([(self.f1, {})], ["boom.py"], self.rt, self.cb())
        self.assertFalse(res[self.f1])
        self.assertEqual(self.status[self.f1], "Error")

    def test_stop_is_honoured_before_the_next_folder(self):
        engine(self.rt, "a.py", "open('ran.txt','w').write('1')")
        res = E.run_batch(self.items(), ["a.py"], self.rt, self.cb(stop=lambda: True))
        self.assertEqual(res, {})
        self.assertFalse(os.path.isfile(os.path.join(self.f1, "ran.txt")))

    def test_mmpbsa_failure_skips_the_steps_that_read_its_output(self):
        engine(self.rt, "run_mmpbsa.py", "raise ValueError('no amber')")
        engine(self.rt, "after.py", "open('after.txt','w').write('1')")
        E.run_batch([(self.f1, {})], ["run_mmpbsa.py", "after.py"], self.rt, self.cb())
        self.assertFalse(os.path.isfile(os.path.join(self.f1, "after.txt")))
        self.assertIn("skipping the MM-dependent steps", "".join(self.out))

    def test_dry_run_also_skips_them(self):
        engine(self.rt, "run_mmpbsa.py", "pass")
        engine(self.rt, "after.py", "open('after.txt','w').write('1')")
        E.run_batch([(self.f1, {})], ["run_mmpbsa.py", "after.py"], self.rt, self.cb(),
                    mmpbsa_cfg={"dry_run": "yes"})
        self.assertFalse(os.path.isfile(os.path.join(self.f1, "after.txt")))

    def test_prepare_folder_runs_and_its_path_reaches_the_environment(self):
        seen = {}
        engine(self.rt, "a.py",
               "import os; open('env.txt','w').write(os.environ.get('MD_MMPBSA_IN',''))")
        def prep(folder, resolved, scripts):
            seen["folder"] = folder
            return os.path.join(folder, "mmpbsa_gui.in")
        E.run_batch([(self.f1, {})], ["a.py"], self.rt, self.cb(), prepare_folder=prep)
        self.assertEqual(seen["folder"], self.f1)
        with open(os.path.join(self.f1, "env.txt")) as fh:
            self.assertTrue(fh.read().endswith("mmpbsa_gui.in"))

    def test_a_broken_prepare_does_not_take_down_the_batch(self):
        engine(self.rt, "a.py", "pass")
        def prep(folder, resolved, scripts):
            raise OSError("disk full")
        res = E.run_batch(self.items(), ["a.py"], self.rt, self.cb(), prepare_folder=prep)
        self.assertEqual(res, {self.f1: False, self.f2: False})
        self.assertIn("Pre-module setup failed", "".join(self.out))


if __name__ == "__main__":
    unittest.main()
