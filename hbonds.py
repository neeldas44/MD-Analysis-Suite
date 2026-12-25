#!/usr/bin/env python3
"""Hydrogen-bond occupancy across the whole protein.

ppi_contacts_nonMM.py already finds H-bonds, but it reports them split by entity for a
protein-protein or protein-ligand interface. This is the other question: over the whole
protein, which donor-acceptor pairs are bonded and for how much of the run.

mdtraj's baker_hubbard is applied FRAME BY FRAME and the occupancies counted, rather
than called once over the whole trajectory. Called on a trajectory, baker_hubbard
returns only bonds present in at least freq of the frames and gives no per-frame
record, so a bond at 40 % occupancy simply disappears and nothing says it was there.
Counting per frame keeps every bond and makes the occupancy the measured quantity.

The geometric criterion is baker_hubbard's own; the per-frame call uses its default
angle and distance cut-offs, and the summary says so.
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

CHUNK = 100
TOP_N = 25          # rows in the figure; the CSV holds every pair


def pick_files():
    for cand in ("protein_clean.pdb", "protein_clean.gro", "md.gro"):
        if os.path.exists(cand):
            return "md_noPBC.xtc", cand
    return "md_noPBC.xtc", None


def label(top, donor_h, acceptor):
    d = top.atom(donor_h).residue
    a = top.atom(acceptor).residue
    multi = top.n_chains > 1
    return ("%s %s" % (mdtop.residue_label(d, multi), top.atom(donor_h).name),
            "%s %s" % (mdtop.residue_label(a, multi), top.atom(acceptor).name))


def main():
    traj_file, top_file = pick_files()
    if not os.path.exists(traj_file) or top_file is None:
        print("Skipped: H-bond occupancy needs %s and a protein structure "
              "(protein_clean.pdb/.gro or md.gro)." % traj_file)
        return 0

    print("=" * 70)
    print(" HYDROGEN-BOND OCCUPANCY (mdtraj baker_hubbard, per frame)")
    print("=" * 70)
    first = md.load_frame(traj_file, 0, top=top_file)
    atoms, missed = mdtop.peptide_atoms(first.topology)
    if atoms.size == 0:
        print("Skipped: no residue in this system carries a full N-CA-C backbone.")
        return 0
    if missed:
        print(" Residue names mdtraj's 'protein' selector does not know, kept anyway: %s"
              % ", ".join(missed))

    counts, frames, top = {}, 0, None
    for chunk in md.iterload(traj_file, top=top_file, chunk=CHUNK):
        sub = chunk.atom_slice(atoms)
        top = sub.topology
        for k in range(sub.n_frames):
            # freq=0.0 so a single frame's bonds all come back; the occupancy is then
            # counted here rather than filtered away inside mdtraj
            for d, h, a in md.baker_hubbard(sub[k], freq=0.0, periodic=False):
                counts[(h, a)] = counts.get((h, a), 0) + 1
        frames += sub.n_frames
        print("   ... %d frames" % frames)
    if frames == 0 or top is None:
        print("Skipped: the trajectory has no frames.")
        return 0
    if not counts:
        print("No hydrogen bond was found in any frame.")
        return 0

    rows = sorted(((n / float(frames), hb) for hb, n in counts.items()), reverse=True)
    with open("hbond_occupancy.csv", "w", newline="\n") as fh:
        fh.write("donor,acceptor,occupancy_fraction,frames_present,frames_total\n")
        for occ, (h, a) in rows:
            dl, al = label(top, h, a)
            fh.write("%s,%s,%.4f,%d,%d\n" % (dl, al, occ, counts[(h, a)], frames))

    show = rows[:TOP_N][::-1]
    fig, ax = mdviz.plt.subplots(figsize=(8.6, max(3.2, 0.26 * len(show) + 1.2)))
    ax.barh(range(len(show)), [o * 100 for o, _ in show], color=mdviz.SERIES[0])
    ax.set_yticks(range(len(show)))
    ax.set_yticklabels(["%s \u2192 %s" % label(top, h, a) for _o, (h, a) in show],
                       fontsize=7.5)
    ax.set_xlabel("Occupancy (% of frames)", fontweight="bold")
    ax.set_xlim(0, 100)
    ax.grid(True, axis="x", linestyle="--", linewidth=0.5, alpha=0.35, color="gray")
    mdviz.title(fig, "Hydrogen bonds by occupancy (top %d of %d)"
                % (len(show), len(rows)))
    for ext in ("png", "pdf"):
        fig.savefig("plot_hbond_occupancy.%s" % ext, **mdviz.SAVE)

    occ = np.array([o for o, _ in rows])
    lines = ["Hydrogen-bond occupancy for %s" % os.path.basename(os.getcwd()),
             "  Source   : %s + %s" % (traj_file, top_file),
             "  Frames   : %d" % frames,
             "  Criterion: mdtraj baker_hubbard defaults, applied to each frame",
             "  Distinct donor-acceptor pairs seen : %d" % len(rows),
             "  Present in every frame             : %d" % int((occ >= 1.0).sum()),
             "  Above 50 %% of the run              : %d" % int((occ >= 0.5).sum()),
             "  Seen in a tenth of it or less      : %d" % int((occ <= 0.1).sum()),
             "  Every pair and its occupancy: hbond_occupancy.csv",
             "  Counted per frame, so a bond at 40 %% occupancy is in the table rather",
             "  than dropped, which is what a whole-trajectory baker_hubbard call does."]
    open("hbond_summary.txt", "w", encoding="utf-8").write("\n".join(lines) + "\n")
    print("\n".join(lines[4:8]))
    print("\n[DONE] plot_hbond_occupancy.png / .pdf, hbond_occupancy.csv, "
          "hbond_summary.txt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
