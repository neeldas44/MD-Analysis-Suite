#!/usr/bin/env python3
"""Residue-residue contact map: how much of the run each pair spends in contact.

The trajectory is read in chunks rather than loaded whole. All-pairs distances over all
frames is a residues^2 x frames array -- for a 500-residue protein over 10,000 frames
that is 1.2 billion numbers, which does not fit anywhere. Chunking keeps only the
running count, so the memory a run needs does not grow with its length.

The cutoff and the minimum sequence separation are printed with every number, because a
contact map means nothing without them.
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

CUTOFF_NM = float(os.environ.get("MD_CONTACT_CUTOFF_NM", "0.45"))
MIN_SEP = int(os.environ.get("MD_CONTACT_MIN_SEP", "3"))   # |i - j| in residues
CHUNK = 100         # upper bound; the real chunk is scaled by the pair count below
PAIR_FRAME_BUDGET = 20_000_000   # pairs x frames held at once
SCHEME = "closest-heavy"   # nearest heavy atoms of the two residues, hydrogens ignored


def pick_files():
    for cand in ("protein_clean.pdb", "protein_clean.gro", "md.gro"):
        if os.path.exists(cand):
            return "md_noPBC.xtc", cand
    return "md_noPBC.xtc", None


def main():
    traj_file, top_file = pick_files()
    if not os.path.exists(traj_file) or top_file is None:
        print("Skipped: the contact map needs %s and a protein structure "
              "(protein_clean.pdb/.gro or md.gro)." % traj_file)
        return 0

    print("=" * 70)
    print(" RESIDUE-RESIDUE CONTACT MAP")
    print("=" * 70)
    first = md.load_frame(traj_file, 0, top=top_file)
    atoms, missed = mdtop.peptide_atoms(first.topology)
    if atoms.size == 0:
        print("Skipped: no residue in this system carries a full N-CA-C backbone.")
        return 0
    if missed:
        print(" Residue names mdtraj's 'protein' selector does not know, kept anyway: %s"
              % ", ".join(missed))

    ref = first.atom_slice(atoms)
    n_res = ref.topology.n_residues
    pairs = np.array([(i, j) for i in range(n_res) for j in range(i + MIN_SEP, n_res)])
    if not len(pairs):
        print("Skipped: fewer than %d residues, so no pair is far enough apart in "
              "sequence to be a contact." % (MIN_SEP + 1))
        return 0
    print(" Residues          : %d" % n_res)
    print(" Pairs             : %d  (|i-j| >= %d)" % (len(pairs), MIN_SEP))
    print(" Cutoff            : %.3f nm, %s" % (CUTOFF_NM, SCHEME))

    count = np.zeros(len(pairs), dtype=np.int64)
    frames = 0
    # One chunk holds n_pairs x n_frames distances, and n_pairs grows as the square of
    # the residue count: at 100 frames a 2000-residue system would allocate two orders of
    # magnitude more than a 200-residue one. Scale the chunk so the allocation is bounded
    # whatever the system size; small systems still get the full CHUNK.
    per_read = max(5, min(CHUNK, PAIR_FRAME_BUDGET // max(len(pairs), 1)))
    if per_read < CHUNK:
        print(" %d residue pairs, so reading %d frames at a time rather than %d"
              % (len(pairs), per_read, CHUNK))
    for chunk in md.iterload(traj_file, top=top_file, chunk=per_read):
        sub = chunk.atom_slice(atoms)
        d, _ = md.compute_contacts(sub, contacts=pairs, scheme=SCHEME, periodic=False)
        count += (d < CUTOFF_NM).sum(axis=0)
        frames += sub.n_frames
        print("   ... %d frames" % frames)
    if frames == 0:
        print("Skipped: the trajectory has no frames.")
        return 0

    occ = count / float(frames)          # fraction of the run each pair is in contact
    grid = np.full((n_res, n_res), np.nan)
    grid[pairs[:, 0], pairs[:, 1]] = occ
    grid[pairs[:, 1], pairs[:, 0]] = occ

    multi = ref.topology.n_chains > 1
    resseq = [mdtop.residue_label(ref.topology.residue(i), multi) for i in range(n_res)]
    fig, ax = mdviz.plt.subplots(figsize=(7.2, 6.4))
    im = ax.imshow(grid, origin="lower", cmap="viridis", vmin=0, vmax=1,
                   extent=(resseq[0], resseq[-1], resseq[0], resseq[-1]))
    fig.colorbar(im, ax=ax, label="Fraction of the run in contact")
    ax.set_xlabel("Residue", fontweight="bold")
    ax.set_ylabel("Residue", fontweight="bold")
    mdviz.title(fig, "Contact map: %s within %.2f nm, |i-j| >= %d"
                % (SCHEME, CUTOFF_NM, MIN_SEP))
    for ext in ("png", "pdf"):
        fig.savefig("plot_contact_map.%s" % ext, **mdviz.SAVE)

    order = np.argsort(-occ)
    with open("contact_map.csv", "w", newline="\n") as fh:
        fh.write("residue_i,name_i,residue_j,name_j,fraction_of_run_in_contact\n")
        for k in order:
            if occ[k] <= 0:
                break
            i, j = pairs[k]
            # resseq holds chain-aware labels (e.g. "B:ASP12" in a dimer), so these
            # are strings, not numbers
            fh.write("%s,%s,%s,%s,%.4f\n"
                     % (resseq[i], ref.topology.residue(i).name,
                        resseq[j], ref.topology.residue(j).name, occ[k]))

    persistent = int((occ >= 0.9).sum())
    transient = int(((occ > 0.1) & (occ < 0.9)).sum())
    lines = ["Contact map for %s" % os.path.basename(os.getcwd()),
             "  Source      : %s + %s" % (traj_file, top_file),
             "  Frames      : %d" % frames,
             "  Residues    : %d, %d pairs with |i-j| >= %d" % (n_res, len(pairs), MIN_SEP),
             "  Definition  : %s atoms within %.3f nm" % (SCHEME, CUTOFF_NM),
             "  Ever in contact      : %d pairs" % int((occ > 0).sum()),
             "  Present >= 90 %% of it : %d pairs" % persistent,
             "  Between 10 and 90 %%   : %d pairs" % transient,
             "  Every pair and its occupancy: contact_map.csv",
             "  Change the cutoff with MD_CONTACT_CUTOFF_NM, the separation with",
             "  MD_CONTACT_MIN_SEP; both are printed above as they were used."]
    open("contact_map_summary.txt", "w", encoding="utf-8").write("\n".join(lines) + "\n")
    print("\n".join(lines[5:9]))
    print("\n[DONE] plot_contact_map.png / .pdf, contact_map.csv, contact_map_summary.txt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
