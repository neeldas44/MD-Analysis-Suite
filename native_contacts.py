#!/usr/bin/env python3
"""Q(t): the fraction of a reference structure's contacts still present over time.

Q is only meaningful against a stated reference, and the reference here is always the
FIRST FRAME of the trajectory. The first production frame is not the deposited
structure: it has been minimised, heated and equilibrated, so Q = 1 at t = 0 by
construction and what the curve shows is drift away from the equilibrated state, not
from the crystal. Every output says so.

There is deliberately no option to supply an external reference structure. The atom
indices chosen from the reference are reused on the trajectory, so a reference with any
other atom ordering -- a deposited PDB being the obvious case, with its different
hydrogens, altlocs and missing loops -- would silently compare the wrong atoms and
still produce a plausible curve.

The contact definition is geometric and plain: a residue pair counts as in contact when
its closest heavy atoms are within the cutoff. No smooth switching function and no
fitted constants are used, so there is nothing here taken from a paper this app cannot
point at -- the cutoff and the sequence separation are printed with the result and are
the only choices made.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import mdtraj as md
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import md_topology_utils as mdtop   # noqa: E402
import mdviz                        # noqa: E402

CUTOFF_NM = float(os.environ.get("MD_NATIVE_CUTOFF_NM", "0.45"))
MIN_SEP = int(os.environ.get("MD_NATIVE_MIN_SEP", "3"))
CHUNK = 100
SCHEME = "closest-heavy"


def pick_files():
    for cand in ("protein_clean.pdb", "protein_clean.gro", "md.gro"):
        if os.path.exists(cand):
            return "md_noPBC.xtc", cand
    return "md_noPBC.xtc", None


def main():
    traj_file, top_file = pick_files()
    if not os.path.exists(traj_file) or top_file is None:
        print("Skipped: Q(t) needs %s and a protein structure "
              "(protein_clean.pdb/.gro or md.gro)." % traj_file)
        return 0

    print("=" * 70)
    print(" NATIVE CONTACTS Q(t)")
    print("=" * 70)

    ref_raw = md.load_frame(traj_file, 0, top=top_file)
    ref_label = "frame 0 of %s (the first production frame, not the deposited " \
                "structure)" % traj_file

    atoms, missed = mdtop.peptide_atoms(ref_raw.topology)
    if atoms.size == 0:
        print("Skipped: no residue in this system carries a full N-CA-C backbone.")
        return 0
    if missed:
        print(" Residue names mdtraj's 'protein' selector does not know, kept anyway: %s"
              % ", ".join(missed))
    ref = ref_raw.atom_slice(atoms)
    n_res = ref.topology.n_residues
    all_pairs = np.array([(i, j) for i in range(n_res) for j in range(i + MIN_SEP, n_res)])
    if not len(all_pairs):
        print("Skipped: too few residues for any pair at |i-j| >= %d." % MIN_SEP)
        return 0

    d0, _ = md.compute_contacts(ref, contacts=all_pairs, scheme=SCHEME, periodic=False)
    native = all_pairs[d0[0] < CUTOFF_NM]
    print(" Reference         : %s" % ref_label)
    print(" Residues          : %d" % n_res)
    print(" Contacts in it    : %d  (%s within %.3f nm, |i-j| >= %d)"
          % (len(native), SCHEME, CUTOFF_NM, MIN_SEP))
    if not len(native):
        print("Skipped: the reference has no contact at this cutoff, so Q(t) has no "
              "denominator. A larger MD_NATIVE_CUTOFF_NM would give it one.")
        return 0

    q, times = [], []
    for chunk in md.iterload(traj_file, top=top_file, chunk=CHUNK):
        sub = chunk.atom_slice(atoms)
        d, _ = md.compute_contacts(sub, contacts=native, scheme=SCHEME, periodic=False)
        q.append((d < CUTOFF_NM).mean(axis=1))
        times.append(sub.time)
        print("   ... %d frames" % sum(len(x) for x in q))
    q = np.concatenate(q)
    t, tlabel = mdtop.time_axis(None, np.concatenate(times))
    if q.size == 0:
        print("Skipped: the trajectory has no frames.")
        return 0

    fig, ax = mdviz.plt.subplots(figsize=(9.0, 4.4))
    ax.plot(t, q, color=mdviz.SERIES[0], linewidth=0.9, alpha=0.45)
    if q.size >= 25:
        ax.plot(t, mdviz.smooth(q, 25), color=mdviz.SERIES[0], linewidth=2.0)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel(tlabel, fontweight="bold")
    ax.set_ylabel("Q (fraction of reference contacts)", fontweight="bold")
    ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.35, color="gray")
    mdviz.title(fig, "Native contacts retained, against %.2f nm / |i-j| >= %d"
                % (CUTOFF_NM, MIN_SEP))
    for ext in ("png", "pdf"):
        fig.savefig("plot_native_contacts.%s" % ext, **mdviz.SAVE)

    with open("native_contacts.csv", "w", newline="\n") as fh:
        # the first column is the frame index, not a time; it was labelled "time"
        fh.write("frame,%s,Q\n" % tlabel.replace(" ", "_"))
        for k in range(q.size):
            fh.write("%d,%.4f,%.4f\n" % (k, t[k], q[k]))

    last = q[max(0, q.size - max(1, q.size // 10)):]
    lines = ["Native contacts Q(t) for %s" % os.path.basename(os.getcwd()),
             "  Source      : %s + %s" % (traj_file, top_file),
             "  Reference   : %s" % ref_label,
             "  Definition  : %s atoms within %.3f nm, |i-j| >= %d residues"
             % (SCHEME, CUTOFF_NM, MIN_SEP),
             "  Frames      : %d" % q.size,
             "  Contacts in the reference : %d" % len(native),
             "  Q at the start            : %.3f" % q[0],
             "  Q over the last 10 %%      : %.3f +/- %.3f"
             % (float(last.mean()), float(last.std())),
             "  Lowest Q                  : %.3f" % float(q.min()),
             "  Q = 1 at the start by construction when the reference is frame 0; the",
             "  curve is drift from the equilibrated state, not from the crystal.",
             "  The reference is always the first frame; there is no option to change it."]
    open("native_contacts_summary.txt", "w", encoding="utf-8").write("\n".join(lines) + "\n")
    print("\n".join(lines[6:9]))
    print("\n[DONE] plot_native_contacts.png / .pdf, native_contacts.csv, "
          "native_contacts_summary.txt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
