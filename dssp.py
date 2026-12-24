"""Secondary structure over time, from DSSP.

Answers the question RMSD cannot: a protein can hold a steady RMSD while a helix quietly
unwinds. The assignment is mdtraj's implementation of the Kabsch-Sander algorithm, which
needs no external DSSP binary, so this runs wherever the suite does.

Reads md_noPBC.xtc with protein_clean.pdb/.gro (Stage 0 output). Writes a per-frame
timeline, the composition over time, and how much of the run each residue spent helical
or in a sheet.
"""

import os
import sys

import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mdviz

# simplified DSSP: helix, sheet, coil. The full eight-state code is kept in the CSV.
CODES = [("H", "Helix", mdviz.SERIES[0]),
         ("E", "Sheet", mdviz.SERIES[2]),
         ("C", "Coil", mdviz.GRID)]

MAX_COLS = 1800          # columns in the timeline image; beyond this nothing is visible


def time_axis(traj, times=None):
    """Frame times in ns, and the label to use, or frame numbers when there is no clock.

    mdtraj reports time in ps, always. Dividing only when the numbers look large
    mislabels any run of a nanosecond or less, where the picosecond values are already
    small: a 500 ps run came out as 0-500 marked "ns".
    """
    t = np.asarray(traj.time if times is None else times, dtype=float)
    n = t.size
    if n == 0 or not np.any(np.isfinite(t)) or np.allclose(t, 0):
        return np.arange(n, dtype=float), "Frame"
    return t / 1000.0, "Time (ns)"


def peptide_atoms(topology):
    """Every atom of every residue that has a C-alpha, and the names that selector misses.

    mdtraj's "protein" selector matches a whitelist of residue names, so a renamed residue
    is simply not protein to it. Constant-pH topologies rename every titratable residue
    (ASPT, GLUT, HSPT, LYST, ARGT), and on such a system the whitelist silently drops a
    quarter of the chain: the percentages would then be over the wrong denominator, which
    is worse than refusing to run. Carrying a full N-CA-C backbone is the property that
    actually matters here, so that is what is used.
    """
    named = set(topology.select("protein").tolist())
    # N, CA and C together, not CA alone: a lone CA atom is a calcium ion, and DSSP
    # cannot assign a residue without the rest of its backbone anyway
    ca_res = set()
    for res in topology.residues:
        if {"N", "CA", "C"} <= {a.name for a in res.atoms}:
            ca_res.add(res.index)
    atoms = [a.index for a in topology.atoms if a.residue.index in ca_res]
    missed = sorted({topology.residue(i).name for i in ca_res
                     if not any(a.index in named for a in topology.residue(i).atoms)})
    return np.array(atoms, dtype=int), missed


def pick_files():
    traj_file = "md_noPBC.xtc"
    for cand in ("protein_clean.pdb", "protein_clean.gro", "md.gro"):
        if os.path.exists(cand):
            return traj_file, cand
    return traj_file, None


def main():
    traj_file, top_file = pick_files()
    if not os.path.exists(traj_file) or top_file is None:
        print("Error: need {} and a topology (protein_clean.pdb/.gro or md.gro). "
              "Run Stage 0 first.".format(traj_file))
        sys.exit(1)

    print("Loading '{}' with '{}'...".format(traj_file, top_file))
    traj = md.load(traj_file, top=top_file)
    protein, missed = peptide_atoms(traj.topology)
    if protein.size == 0:
        print("Error: no residue with a C-alpha in this system; nothing to assign.")
        sys.exit(1)
    if missed:
        print("Note: including residues the standard protein selector does not know: "
              "{}. They carry a full N-CA-C backbone, so they are part of the "
              "chain.".format(", ".join(missed)))
    traj = traj.atom_slice(protein)

    print("Assigning secondary structure over {} frames...".format(traj.n_frames))
    simple = md.compute_dssp(traj, simplified=True)       # (frames, residues)
    full = md.compute_dssp(traj, simplified=False)
    residues = [r for r in traj.topology.residues]
    # DSSP marks what it cannot assign as NA; counting those as coil without saying so
    # would quietly inflate the coil share
    unassigned = int((simple == "NA").all(axis=0).sum())
    labels = ["{}{}".format(r.name, r.resSeq) for r in residues]

    time_ns, tlabel = time_axis(traj)

    # ---------------------------------------------------------- composition
    fractions = {}
    for code, name, _ in CODES:
        fractions[name] = (simple == code).sum(axis=1) / float(simple.shape[1]) * 100.0

    # --------------------------------------------------------- per residue
    per_res = pd.DataFrame({
        "residue": labels,
        "helix_percent": (simple == "H").mean(axis=0) * 100.0,
        "sheet_percent": (simple == "E").mean(axis=0) * 100.0,
        "coil_percent": (simple == "C").mean(axis=0) * 100.0,
    })
    per_res.to_csv("dssp_per_residue.csv", index=False)
    pd.DataFrame(full, index=np.round(time_ns, 4), columns=labels).to_csv(
        "dssp_timeline.csv", index_label="time_ns")

    # ------------------------------------------------------------- figure
    from matplotlib.colors import ListedColormap, BoundaryNorm
    order = {code: i for i, (code, _, _) in enumerate(CODES)}
    grid = np.vectorize(lambda c: order.get(c, 2))(simple).T      # residues x frames
    step = max(1, grid.shape[1] // MAX_COLS)
    grid_small, t_small = grid[:, ::step], time_ns[::step]

    fig, (ax_map, ax_comp) = plt.subplots(
        2, 1, figsize=(11, 7.6), gridspec_kw={"height_ratios": [2.3, 1], "hspace": .32})

    cmap = ListedColormap([c for _, _, c in CODES])
    ax_map.imshow(grid_small, aspect="auto", interpolation="nearest", cmap=cmap,
                  norm=BoundaryNorm([-.5, .5, 1.5, 2.5], cmap.N),
                  extent=[float(t_small[0]), float(t_small[-1]), len(labels), 0])
    ax_map.set(xlabel=tlabel, ylabel="Residue index", title="Per-residue assignment")
    ax_map.grid(False)
    # no legend here: the panel below uses the same three colours and carries one, and two
    # legends an inch apart collided

    for (_, name, colour) in CODES:
        ax_comp.plot(time_ns, fractions[name], color=colour, linewidth=2, label=name)
    ax_comp.set(xlabel=tlabel, ylabel="Share of residues (%)",
                title="Composition over time", ylim=(0, 100))
    ax_comp.legend(ncol=3, loc="upper center", bbox_to_anchor=(.5, 1.26))

    mdviz.title(fig, "Secondary structure")
    for ext in ("png", "pdf"):
        fig.savefig("plot_dssp.{}".format(ext), **mdviz.SAVE)

    # ------------------------------------------------------------ summary
    helix_mean, sheet_mean = fractions["Helix"].mean(), fractions["Sheet"].mean()
    lost = per_res[(per_res.helix_percent + per_res.sheet_percent) < 25.0]
    with open("dssp_summary.txt", "w") as fh:
        fh.write("Secondary structure (mdtraj / Kabsch-Sander, simplified three-state)\n")
        fh.write("  Frames            : {}\n".format(traj.n_frames))
        fh.write("  Residues          : {}\n".format(len(labels)))
        if missed:
            fh.write("  Non-standard names included: {}\n".format(", ".join(missed)))
        if unassigned:
            fh.write("  Residues DSSP could not assign: {} (reported as coil)\n".format(
                unassigned))
        fh.write("  Mean helix        : {:.1f} %\n".format(helix_mean))
        fh.write("  Mean sheet        : {:.1f} %\n".format(sheet_mean))
        fh.write("  Mean coil         : {:.1f} %\n".format(fractions["Coil"].mean()))
        fh.write("  Structured start  : {:.1f} %\n".format(
            fractions["Helix"][0] + fractions["Sheet"][0]))
        fh.write("  Structured end    : {:.1f} %\n".format(
            fractions["Helix"][-1] + fractions["Sheet"][-1]))
        fh.write("  Mostly unstructured residues (<25% helix or sheet): {}\n".format(len(lost)))
        fh.write("\nA drop from start to end means structure was lost during the run;\n"
                 "per-residue values are in dssp_per_residue.csv.\n")
    print(open("dssp_summary.txt").read())
    print("[DONE] plot_dssp.png / .pdf, dssp_per_residue.csv, dssp_timeline.csv, "
          "dssp_summary.txt")


if __name__ == "__main__":
    main()
