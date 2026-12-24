"""Conformational clustering: the handful of shapes the run actually visited.

A trajectory is thousands of frames; a paper shows two or three structures. This groups
frames by pairwise C-alpha RMSD and writes the representative of each group as a PDB, so
the structure shown is the centre of a populated cluster rather than whichever frame
happened to be last.

RMSD comes from mdtraj and the linkage from scipy. The representative is the cluster
medoid: the member with the lowest mean RMSD to the rest, which is a real frame rather
than an average of several.
"""

import os
import sys

import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from matplotlib.ticker import MaxNLocator
from scipy.spatial.distance import squareform

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mdviz

# a full pairwise matrix is n^2: 2000 frames is 4M distances, which is fine, while
# 20000 would be 400M and would not fit
MAX_FRAMES = 2000
CUTOFF_NM = float(os.environ.get("MD_CLUSTER_CUTOFF", "0.2"))   # gromos-like default
MAX_WRITE = 5


def backbone_ca(topology):
    """C-alpha atoms of residues that also carry N and C.

    "name CA" on its own also matches a calcium ion, which .gro files write as CA with no
    element field to tell it apart. One diffusing ion joining the superposition can
    dominate PC1 or smear the RMSD matrix, and nothing in the output would say so.
    Requiring the rest of the backbone is what distinguishes a residue from an ion.
    """
    out = []
    for res in topology.residues:
        names = {a.name: a.index for a in res.atoms}
        if "CA" in names and "N" in names and "C" in names:
            out.append(names["CA"])
    return np.array(out, dtype=int)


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


def pick_files():
    for cand in ("protein_clean.pdb", "protein_clean.gro", "md.gro"):
        if os.path.exists(cand):
            return "md_noPBC.xtc", cand
    return "md_noPBC.xtc", None


def main():
    traj_file, top_file = pick_files()
    if not os.path.exists(traj_file) or top_file is None:
        print("Error: need {} and a topology (protein_clean.pdb/.gro or md.gro). "
              "Run Stage 0 first.".format(traj_file))
        sys.exit(1)

    print("Loading '{}' with '{}'...".format(traj_file, top_file))
    full = md.load(traj_file, top=top_file)
    sel = backbone_ca(full.topology)
    if sel.size < 3:
        print("Error: fewer than three complete residues (N, CA, C); nothing to cluster.")
        sys.exit(1)

    stride = int(np.ceil(full.n_frames / float(MAX_FRAMES))) or 1
    traj = full.atom_slice(sel)[::stride]
    frame_ids = np.arange(full.n_frames)[::stride]
    if traj.n_frames < 3:
        print("Error: {} frames is too few to cluster.".format(traj.n_frames))
        sys.exit(1)
    if stride > 1:
        print("Using every {}th frame ({} of {}) to keep the distance matrix in "
              "memory.".format(stride, traj.n_frames, full.n_frames))

    print("Pairwise RMSD over {} frames...".format(traj.n_frames))
    n = traj.n_frames
    dist = np.empty((n, n), dtype=np.float64)
    for i in range(n):
        dist[i] = md.rmsd(traj, traj, i)
    dist = (dist + dist.T) / 2.0           # mdtraj's rmsd is symmetric only to rounding
    np.fill_diagonal(dist, 0.0)

    print("Clustering at {:.3f} nm...".format(CUTOFF_NM))
    Z = linkage(squareform(dist, checks=False), method="average")
    members = fcluster(Z, t=CUTOFF_NM, criterion="distance")

    labels, counts = np.unique(members, return_counts=True)
    order = np.argsort(-counts)
    labels, counts = labels[order], counts[order]

    rows, reps = [], []
    for rank, (lab, count) in enumerate(zip(labels, counts), start=1):
        idx = np.where(members == lab)[0]
        sub = dist[np.ix_(idx, idx)]
        medoid = idx[int(np.argmin(sub.mean(axis=1)))]
        rows.append({"cluster": rank,
                     "frames": int(count),
                     "population_percent": count / float(n) * 100.0,
                     "representative_frame": int(frame_ids[medoid]),
                     "mean_rmsd_to_members_nm": float(sub.mean())})
        reps.append((rank, medoid))
    table = pd.DataFrame(rows)
    table.to_csv("cluster_summary.csv", index=False)
    pd.DataFrame({"frame": frame_ids,
                  "cluster": [int(np.where(labels == m)[0][0] + 1) for m in members]}
                 ).to_csv("cluster_assignment.csv", index=False)

    written = []
    for rank, medoid in reps[:MAX_WRITE]:
        name = "cluster_{}_representative.pdb".format(rank)
        full[frame_ids[medoid]].save_pdb(name)      # whole system, not just C-alphas
        written.append(name)

    # ------------------------------------------------------------- figure
    time_ns, tlabel = time_axis(full, full.time[frame_ids])
    if tlabel == "Frame":
        time_ns = frame_ids.astype(float)

    fig = plt.figure(figsize=(11, 4.6))
    gs = fig.add_gridspec(1, 3, wspace=.34, width_ratios=[1, 1.25, 1.1])
    ax_pop, ax_t, ax_m = (fig.add_subplot(gs[0]), fig.add_subplot(gs[1]),
                          fig.add_subplot(gs[2]))

    show = min(8, len(table))
    ax_pop.bar(table["cluster"][:show], table["population_percent"][:show],
               color=mdviz.SERIES[0])
    ax_pop.set(xlabel="Cluster", ylabel="Population (%)", title="How crowded")
    # cluster numbers are labels, not quantities: 1.5 is not a cluster
    ax_pop.xaxis.set_major_locator(MaxNLocator(integer=True))

    rank_of = {lab: i + 1 for i, lab in enumerate(labels)}
    ax_t.plot(time_ns, [rank_of[m] for m in members], ".", color=mdviz.SERIES[0],
              markersize=3)
    ax_t.set(xlabel=tlabel, ylabel="Cluster", title="When each was visited")
    ax_t.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax_t.invert_yaxis()

    # aspect="auto": a square image in a non-square panel shrinks to fit and leaves the
    # colorbar towering over it
    im = ax_m.imshow(dist, cmap=mdviz.CMAP_SEQ, origin="lower", aspect="auto",
                     extent=[float(time_ns[0]), float(time_ns[-1]),
                             float(time_ns[0]), float(time_ns[-1])])
    cb = fig.colorbar(im, ax=ax_m)
    cb.set_label("RMSD (nm)")
    ax_m.set(xlabel=tlabel, ylabel=tlabel, title="Pairwise RMSD")
    ax_m.grid(False)

    mdviz.title(fig, "Conformational clusters")
    for ext in ("png", "pdf"):
        fig.savefig("plot_clusters.{}".format(ext), **mdviz.SAVE)

    # ------------------------------------------------------------ summary
    top = table.iloc[0]
    with open("cluster_summary.txt", "w") as fh:
        fh.write("Conformational clustering (mdtraj RMSD, scipy average linkage)\n")
        fh.write("  Frames clustered  : {} of {} (stride {})\n".format(
            n, full.n_frames, stride))
        fh.write("  Cutoff            : {:.3f} nm\n".format(CUTOFF_NM))
        fh.write("  Clusters found    : {}\n".format(len(table)))
        fh.write("  Largest holds     : {:.1f} % of frames\n".format(
            top["population_percent"]))
        fh.write("  Its representative: frame {}\n".format(int(top["representative_frame"])))
        fh.write("  Top three hold    : {:.1f} %\n".format(
            table["population_percent"][:3].sum()))
        fh.write("\nRepresentatives written: {}\n".format(", ".join(written) or "none"))
        fh.write("Each is a real frame, the member closest to the middle of its cluster.\n")
        fh.write("Many small clusters mean the run did not settle; set MD_CLUSTER_CUTOFF\n"
                 "to a larger value in nm to group more loosely.\n")
    print(open("cluster_summary.txt").read())
    print("[DONE] plot_clusters.png / .pdf, cluster_summary.csv, cluster_assignment.csv, "
          "cluster_summary.txt, {} representative PDB(s)".format(len(written)))


if __name__ == "__main__":
    main()
