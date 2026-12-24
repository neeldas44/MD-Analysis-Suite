"""Which residues count as chain, when the topology uses non-standard names.

Constant-pH topologies rename every titratable residue, and mdtraj's "protein" selector
matches a whitelist of names. On a real constant-pH run that silently dropped 44 of 185
residues and halved the reported helix and sheet content, so this is the behaviour that
most needs pinning down.
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import mdtraj as md
import numpy as np

import dssp


def topology(resnames):
    """A backbone-only chain, one residue per name."""
    top = md.Topology()
    chain = top.add_chain()
    for name in resnames:
        res = top.add_residue(name, chain)
        for atom, element in (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O")):
            top.add_atom(atom, md.element.get_by_symbol(element), res)
    return top


class PeptideAtoms(unittest.TestCase):
    def test_standard_residues_are_all_taken(self):
        top = topology(["ALA", "GLY", "SER"])
        atoms, missed = dssp.peptide_atoms(top)
        self.assertEqual(atoms.size, 12)
        self.assertEqual(missed, [])

    def test_renamed_titratable_residues_are_kept(self):
        # the whole point: ASPT and HSPT are aspartate and histidine under another name
        top = topology(["ALA", "ASPT", "GLY", "HSPT"])
        atoms, missed = dssp.peptide_atoms(top)
        self.assertEqual(atoms.size, 16, "a renamed residue was dropped from the chain")
        self.assertEqual(missed, ["ASPT", "HSPT"])

    def test_the_standard_selector_is_what_misses_them(self):
        top = topology(["ALA", "ASPT", "GLY", "HSPT"])
        named = top.select("protein")
        self.assertLess(named.size, dssp.peptide_atoms(top)[0].size,
                        "nothing to fix if the selector already found them")

    def test_every_constant_ph_name_is_recovered(self):
        names = ["ASPT", "GLUT", "HSPT", "LYST", "ARGT"]
        top = topology(["ALA"] + names)
        atoms, missed = dssp.peptide_atoms(top)
        self.assertEqual(atoms.size, 4 * (len(names) + 1))
        self.assertEqual(missed, sorted(names))

    def test_water_and_ions_are_left_out(self):
        top = topology(["ALA", "GLY"])
        chain = top.add_chain()
        for name in ("HOH", "NA", "CL"):
            res = top.add_residue(name, chain)
            top.add_atom("O" if name == "HOH" else name,
                         md.element.get_by_symbol("O" if name == "HOH" else "Na"), res)
        atoms, _ = dssp.peptide_atoms(top)
        self.assertEqual(atoms.size, 8, "something without a C-alpha was treated as chain")

    def test_a_system_with_no_chain_reports_nothing(self):
        top = md.Topology()
        chain = top.add_chain()
        res = top.add_residue("HOH", chain)
        top.add_atom("O", md.element.oxygen, res)
        atoms, missed = dssp.peptide_atoms(top)
        self.assertEqual(atoms.size, 0)


if __name__ == "__main__":
    unittest.main()


class CalciumIons(unittest.TestCase):
    """A calcium ion is also called CA, and .gro files carry no element to tell them apart."""

    def topology_with_calcium(self):
        top = topology(["ALA", "GLY", "SER"])
        chain = top.add_chain()
        res = top.add_residue("CA", chain)              # the ion, named exactly like the atom
        top.add_atom("CA", md.element.get_by_symbol("C"), res)
        return top

    def test_dssp_does_not_treat_an_ion_as_a_residue(self):
        atoms, _ = dssp.peptide_atoms(self.topology_with_calcium())
        self.assertEqual(atoms.size, 12, "a calcium ion was counted as part of the chain")

    def test_pca_and_clustering_skip_the_ion(self):
        import clustering
        import pca
        top = self.topology_with_calcium()
        self.assertEqual(pca.backbone_ca(top).size, 3)
        self.assertEqual(clustering.backbone_ca(top).size, 3)

    def test_a_bare_ca_atom_alone_selects_nothing(self):
        import pca
        top = md.Topology()
        res = top.add_residue("CA", top.add_chain())
        top.add_atom("CA", md.element.get_by_symbol("C"), res)
        self.assertEqual(pca.backbone_ca(top).size, 0)


class TimeAxis(unittest.TestCase):
    """mdtraj reports picoseconds; the label has to match what the numbers are."""

    def traj(self, times):
        top = topology(["ALA", "GLY"])
        xyz = np.zeros((len(times), top.n_atoms, 3), dtype=np.float32)
        return md.Trajectory(xyz, top, time=np.asarray(times, dtype=float))

    def test_a_short_run_is_still_converted(self):
        import pca
        # 500 ps is half a nanosecond: the old "only divide if it looks big" rule
        # labelled this 0-500 ns, a thousand-fold error
        vals, label = pca.time_axis(self.traj([0.0, 250.0, 500.0]))
        self.assertEqual(label, "Time (ns)")
        self.assertAlmostEqual(float(vals[-1]), 0.5)

    def test_a_long_run_converts_the_same_way(self):
        import pca
        vals, label = pca.time_axis(self.traj([0.0, 5000.0, 10000.0]))
        self.assertEqual(label, "Time (ns)")
        self.assertAlmostEqual(float(vals[-1]), 10.0)

    def test_no_clock_falls_back_to_frame_numbers(self):
        import pca
        vals, label = pca.time_axis(self.traj([0.0, 0.0, 0.0]))
        self.assertEqual(label, "Frame", "frames were labelled as a time they do not carry")
        self.assertEqual(list(vals), [0.0, 1.0, 2.0])

    def test_all_three_engines_agree(self):
        import clustering
        import dssp as D
        import pca
        t = self.traj([0.0, 500.0])
        # tuples of arrays cannot be compared with ==, so check the two halves apart
        for other in (D, clustering):
            vals, label = other.time_axis(t)
            ref_vals, ref_label = pca.time_axis(t)
            self.assertEqual(label, ref_label)
            self.assertEqual(list(vals), list(ref_vals))
