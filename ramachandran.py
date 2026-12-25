#!/usr/bin/env python3
"""Ramachandran plot: backbone phi/psi over the whole run.

phi and psi are matched BY RESIDUE, not by position in mdtraj's two arrays. The arrays
are not the same length and do not line up: phi is undefined for the first residue of a
chain and psi for the last, so a chain break or a second chain shifts one against the
other and every angle after it would be paired with the wrong residue's partner.

No "allowed" or "favoured" regions are drawn and no percentage of either is reported.
Those need a reference distribution from a curated structure set, which this app does
not ship; drawing a contour by eye and calling it "allowed" would be inventing the
reference. What is here is the run's own density, and glycine and proline are separated
because the topology says which residues they are.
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


def pick_files():
    for cand in ("protein_clean.pdb", "protein_clean.gro", "md.gro"):
        if os.path.exists(cand):
            return "md_noPBC.xtc", cand
    return "md_noPBC.xtc", None


def phi_psi_by_residue(traj):
    """(residue indices, phi degrees, psi degrees) with phi and psi from the SAME residue.

    mdtraj returns (quartets, angles). For phi the quartet is C(i-1)-N(i)-CA(i)-C(i),
    so the residue is the one owning atom 1; for psi it is N(i)-CA(i)-C(i)-N(i+1), so
    the residue owns atom 0. Keying on those and intersecting is what makes the pairing
    survive chain breaks.
    """
    top = traj.topology
    pi, phi = md.compute_phi(traj)
    si, psi = md.compute_psi(traj)
    phi_of = dict((top.atom(q[1]).residue.index, k) for k, q in enumerate(pi))
    psi_of = dict((top.atom(q[0]).residue.index, k) for k, q in enumerate(si))
    res = sorted(set(phi_of) & set(psi_of))
    if not res:
        return [], None, None
    p = np.degrees(phi[:, [phi_of[r] for r in res]])
    s = np.degrees(psi[:, [psi_of[r] for r in res]])
    return res, p, s


def main():
    traj_file, top_file = pick_files()
    if not os.path.exists(traj_file) or top_file is None:
        print("Skipped: Ramachandran needs %s and a protein structure "
              "(protein_clean.pdb/.gro or md.gro)." % traj_file)
        print("         Run Stage 0 first -- it writes both.")
        return 0

    print("=" * 70)
    print(" RAMACHANDRAN (backbone phi/psi)")
    print("=" * 70)
    traj = md.load(traj_file, top=top_file)
    atoms, missed = mdtop.peptide_atoms(traj.topology)
    if atoms.size == 0:
        print("Skipped: no residue in this system carries a full N-CA-C backbone.")
        return 0
    traj = traj.atom_slice(atoms)
    if missed:
        print(" Residue names mdtraj's 'protein' selector does not know, kept anyway: %s"
              % ", ".join(missed))

    res, phi, psi = phi_psi_by_residue(traj)
    if not res:
        print("Skipped: no residue has both a phi and a psi angle.")
        return 0

    top = traj.topology
    names = [top.residue(r).name for r in res]
    gly = np.array([n == "GLY" for n in names])
    pro = np.array([n in ("PRO", "HYP") for n in names])
    other = ~(gly | pro)
    print(" Frames            : %d" % traj.n_frames)
    print(" Residues with both: %d  (glycine %d, proline %d, other %d)"
          % (len(res), int(gly.sum()), int(pro.sum()), int(other.sum())))

    fig, ax = mdviz.plt.subplots(figsize=(6.6, 6.2))
    if other.any():
        ax.hexbin(phi[:, other].ravel(), psi[:, other].ravel(), gridsize=70,
                  extent=(-180, 180, -180, 180), cmap="Blues", mincnt=1,
                  linewidths=0, bins="log")
    if gly.any():
        ax.plot(phi[:, gly].ravel(), psi[:, gly].ravel(), ".", markersize=2.0,
                color=mdviz.SERIES[1], label="Glycine", alpha=0.55)
    if pro.any():
        ax.plot(phi[:, pro].ravel(), psi[:, pro].ravel(), ".", markersize=2.0,
                color=mdviz.SERIES[2], label="Proline", alpha=0.55)
    ax.set_xlim(-180, 180)
    ax.set_ylim(-180, 180)
    ax.set_xticks(range(-180, 181, 60))
    ax.set_yticks(range(-180, 181, 60))
    ax.axhline(0, color=mdviz.GRID, linewidth=0.8)
    ax.axvline(0, color=mdviz.GRID, linewidth=0.8)
    ax.set_xlabel(r"$\phi$ (degrees)", fontweight="bold")
    ax.set_ylabel(r"$\psi$ (degrees)", fontweight="bold")
    if gly.any() or pro.any():
        ax.legend(frameon=True, edgecolor="black", fancybox=False, markerscale=5)
    mdviz.title(fig, "Ramachandran: density over %d frames" % traj.n_frames)
    for ext in ("png", "pdf"):
        fig.savefig("plot_ramachandran.%s" % ext, **mdviz.SAVE)

    with open("ramachandran_per_residue.csv", "w", newline="\n") as fh:
        fh.write("residue_index,residue,mean_phi_deg,mean_psi_deg,circular_sd_phi_deg,"
                 "circular_sd_psi_deg\n")
        for k, r in enumerate(res):
            # circular statistics: a residue sitting near +-180 has a plain standard
            # deviation of about 180 degrees while never actually moving
            # residue_label adds the chain letter only in a multi-chain system, where
            # resSeq alone repeats and would merge two residues into one row
            fh.write("%d,%s,%.1f,%.1f,%.1f,%.1f\n"
                     % (top.residue(r).resSeq,
                        mdtop.residue_label(top.residue(r)),
                        np.degrees(np.angle(np.mean(np.exp(1j * np.radians(phi[:, k]))))),
                        np.degrees(np.angle(np.mean(np.exp(1j * np.radians(psi[:, k]))))),
                        np.degrees(np.sqrt(-2 * np.log(
                            max(abs(np.mean(np.exp(1j * np.radians(phi[:, k])))), 1e-12)))),
                        np.degrees(np.sqrt(-2 * np.log(
                            max(abs(np.mean(np.exp(1j * np.radians(psi[:, k])))), 1e-12))))))

    lines = ["Ramachandran for %s" % os.path.basename(os.getcwd()),
             "  Source    : %s + %s" % (traj_file, top_file),
             "  Frames    : %d" % traj.n_frames,
             "  Residues  : %d with both phi and psi (glycine %d, proline %d, other %d)"
             % (len(res), int(gly.sum()), int(pro.sum()), int(other.sum())),
             "  phi and psi are paired by residue, so chain breaks do not shift them.",
             "  Per-residue circular means and spreads: ramachandran_per_residue.csv",
             "  No allowed/favoured regions are drawn and no percentage in them is given:",
             "  that needs a curated reference distribution, which this app does not ship."]
    open("ramachandran_summary.txt", "w", encoding="utf-8").write("\n".join(lines) + "\n")
    print("\n".join(lines[3:]))
    print("\n[DONE] plot_ramachandran.png / .pdf, ramachandran_per_residue.csv, "
          "ramachandran_summary.txt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
