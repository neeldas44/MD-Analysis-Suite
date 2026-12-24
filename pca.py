"""Essential dynamics: the few collective motions that carry most of the movement.

RMSD says how much a structure moved; this says what it was doing. The trajectory is
superposed on its own average, the covariance matrix of the C-alpha coordinates is
diagonalised, and the frames are projected onto the leading eigenvectors. That is the same
construction gmx covar and anaeig use; here numpy does the eigendecomposition so it runs
without a GROMACS install.

Writes the projections so a free-energy landscape can be built on PC1 and PC2, which is
the more usual pair of axes than RMSD and radius of gyration.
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

MAX_ATOMS = 2500         # a 3N x 3N matrix: 2500 C-alphas is a 7500^2 eigenproblem already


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
    traj = md.load(traj_file, top=top_file)
    sel = traj.topology.select("name CA")
    if sel.size < 3:
        sel = traj.topology.select("protein and backbone")
    if sel.size < 3:
        print("Error: fewer than three C-alpha/backbone atoms; nothing to decompose.")
        sys.exit(1)
    if sel.size > MAX_ATOMS:
        sel = sel[:: int(np.ceil(sel.size / float(MAX_ATOMS)))]
        print("Large system: using every {}th C-alpha ({} atoms).".format(
            int(np.ceil(len(sel) / float(MAX_ATOMS))) or 1, sel.size))
    traj = traj.atom_slice(sel)
    if traj.n_frames < 3:
        print("Error: {} frames is too few for a covariance matrix.".format(traj.n_frames))
        sys.exit(1)

    # superpose on the average, iterated once: removing overall translation and rotation
    # is what leaves internal motion, and the mean structure is a better reference than
    # an arbitrary first frame
    traj.superpose(traj, 0)
    mean_xyz = traj.xyz.mean(axis=0)
    ref = md.Trajectory(mean_xyz[None, :, :], traj.topology)
    traj.superpose(ref, 0)

    print("Diagonalising the covariance matrix ({} atoms, {} frames)...".format(
        traj.n_atoms, traj.n_frames))
    X = traj.xyz.reshape(traj.n_frames, -1).astype(np.float64)
    X -= X.mean(axis=0)
    cov = np.cov(X, rowvar=False)
    vals, vecs = np.linalg.eigh(cov)              # ascending, symmetric matrix
    vals, vecs = vals[::-1], vecs[:, ::-1]
    vals = np.clip(vals, 0.0, None)
    total = vals.sum()
    explained = vals / total * 100.0 if total > 0 else np.zeros_like(vals)
    proj = X.dot(vecs[:, :10])

    time_ns = traj.time / 1000.0 if np.nanmax(traj.time) > 1000.0 else traj.time
    if time_ns.size != traj.n_frames or np.allclose(time_ns, 0):
        time_ns = np.arange(traj.n_frames, dtype=float)

    pd.DataFrame(
        {"time_ns": time_ns,
         **{"PC{}".format(i + 1): proj[:, i] for i in range(min(10, proj.shape[1]))}}
    ).to_csv("pca_projections.csv", index=False)
    pd.DataFrame({"component": np.arange(1, 21),
                  "eigenvalue_nm2": vals[:20],
                  "explained_percent": explained[:20],
                  "cumulative_percent": np.cumsum(explained)[:20]}).to_csv(
        "pca_eigenvalues.csv", index=False)

    # ------------------------------------------------------------- figure
    fig = plt.figure(figsize=(11, 4.6))
    gs = fig.add_gridspec(1, 3, wspace=.34)
    ax_s, ax_p, ax_t = (fig.add_subplot(gs[0]), fig.add_subplot(gs[1]),
                        fig.add_subplot(gs[2]))

    n_show = int(min(10, vals.size))
    ax_s.bar(np.arange(1, n_show + 1), explained[:n_show], color=mdviz.SERIES[0])
    ax_s.plot(np.arange(1, n_show + 1), np.cumsum(explained)[:n_show],
              color=mdviz.SERIES[1], marker="o", linewidth=1.8)
    ax_s.set(xlabel="Component", ylabel="Variance explained (%)", title="Scree")

    sc = ax_p.scatter(proj[:, 0], proj[:, 1], c=time_ns, cmap=mdviz.CMAP_SEQ, s=7)
    cb = fig.colorbar(sc, ax=ax_p)
    cb.set_label("Time (ns)")
    ax_p.set(xlabel="PC1 (nm)", ylabel="PC2 (nm)", title="Conformational spread")

    for i in range(min(2, proj.shape[1])):
        ax_t.plot(time_ns, proj[:, i], color=mdviz.SERIES[i], linewidth=1.5,
                  label="PC{}".format(i + 1))
    ax_t.set(xlabel="Time (ns)", ylabel="Projection (nm)", title="Along the first two")
    ax_t.legend(ncol=2)

    mdviz.title(fig, "Essential dynamics")
    for ext in ("png", "pdf"):
        fig.savefig("plot_pca.{}".format(ext), **mdviz.SAVE)

    # ------------------------------------------------------------ summary
    cum = np.cumsum(explained)
    n80 = int(np.searchsorted(cum, 80.0) + 1) if cum.size and cum[-1] >= 80.0 else -1
    with open("pca_summary.txt", "w") as fh:
        fh.write("Essential dynamics (covariance of C-alpha coordinates, numpy eigh)\n")
        fh.write("  Atoms used        : {}\n".format(traj.n_atoms))
        fh.write("  Frames            : {}\n".format(traj.n_frames))
        fh.write("  PC1 explains      : {:.1f} %\n".format(explained[0]))
        fh.write("  PC1+PC2 explain   : {:.1f} %\n".format(cum[1] if cum.size > 1 else explained[0]))
        fh.write("  Components for 80%: {}\n".format(n80 if n80 > 0 else "more than listed"))
        fh.write("  Total variance    : {:.4f} nm^2\n".format(total))
        fh.write("\nA high PC1 share means the motion is dominated by one collective\n"
                 "mode. Projections are in pca_projections.csv, which a free-energy\n"
                 "landscape can use in place of RMSD and radius of gyration.\n")
    print(open("pca_summary.txt").read())
    print("[DONE] plot_pca.png / .pdf, pca_projections.csv, pca_eigenvalues.csv, "
          "pca_summary.txt")


if __name__ == "__main__":
    main()
