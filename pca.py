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
    traj = md.load(traj_file, top=top_file)
    sel = backbone_ca(traj.topology)
    if sel.size < 3:
        print("Error: fewer than three complete residues (N, CA, C); nothing to decompose.")
        sys.exit(1)
    if sel.size > MAX_ATOMS:
        stride = int(np.ceil(sel.size / float(MAX_ATOMS)))
        sel = sel[::stride]      # report the stride before sel is replaced by the subset
        print("Large system: using every {}th C-alpha ({} atoms).".format(stride, sel.size))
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

    time_ns, tlabel = time_axis(traj)

    pd.DataFrame(
        {"time_ns": time_ns,
         **{"PC{}".format(i + 1): proj[:, i] for i in range(min(10, proj.shape[1]))}}
    ).to_csv("pca_projections.csv", index=False)
    # a short peptide has fewer than 20 modes, and a fixed arange would not line up
    n_eig = int(min(20, vals.size))
    pd.DataFrame({"component": np.arange(1, n_eig + 1),
                  "eigenvalue_nm2": vals[:n_eig],
                  "explained_percent": explained[:n_eig],
                  "cumulative_percent": np.cumsum(explained)[:n_eig]}).to_csv(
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
    cb.set_label(tlabel)
    ax_p.set(xlabel="PC1 (nm)", ylabel="PC2 (nm)", title="Conformational spread")

    for i in range(min(2, proj.shape[1])):
        ax_t.plot(time_ns, proj[:, i], color=mdviz.SERIES[i], linewidth=1.5,
                  label="PC{}".format(i + 1))
    ax_t.set(xlabel=tlabel, ylabel="Projection (nm)", title="Along the first two")
    ax_t.legend(ncol=2)

    mdviz.title(fig, "Essential dynamics")
    for ext in ("png", "pdf"):
        fig.savefig("plot_pca.{}".format(ext), **mdviz.SAVE)

    # ------------------------------------------- free energy on PC1 and PC2
    # Built here rather than in fel.py on purpose. fel.py runs BEFORE this step in
    # PIPELINE_STEPS, so on a first run the projections do not exist yet and on a later
    # one they are the previous run's; reordering the steps would make one analysis
    # depend on another's output surviving between runs. The projections are in hand
    # right here, so the landscape is drawn from them directly.
    #
    # G = -kT ln(P/Pmax), the same convention fel.py uses, so the deepest basin reads 0
    # and everything else is relative to it. MD_FEL_TEMPERATURE (K) puts it in kJ/mol;
    # without it the scale is kT, and the plot says which.
    pc_fel = None
    if proj.shape[1] >= 2 and traj.n_frames >= 20:
        temp = os.environ.get("MD_FEL_TEMPERATURE", "").strip()
        temperature = float(temp) if temp else None
        label = os.path.basename(os.getcwd())
        fig_f = mdviz.fel({label: (proj[:, 0], proj[:, 1])}, temperature=temperature,
                          xlabel="PC1 (nm)", ylabel="PC2 (nm)")
        mdviz.title(fig_f, "Free-energy landscape on PC1 and PC2")
        for ext in ("png", "pdf"):
            fig_f.savefig("plot_fel_pc.{}".format(ext), **mdviz.SAVE)
        pc_fel = "kJ/mol at {} K".format(temp) if temperature else "kT"
    elif proj.shape[1] >= 2:
        print("Free-energy landscape on PC1/PC2 skipped: {} frames is too few to bin "
              "into a surface (20 wanted).".format(traj.n_frames))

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
        if pc_fel:
            fh.write("  PC1/PC2 landscape : plot_fel_pc.png, energies in {}\n".format(pc_fel))
        fh.write("\nA high PC1 share means the motion is dominated by one collective\n"
                 "mode. Projections are in pca_projections.csv. The landscape on PC1 and\n"
                 "PC2 is drawn here from those projections; fel.py draws the one on RMSD\n"
                 "and radius of gyration, which is a different pair of coordinates and\n"
                 "not a replacement for this one.\n")
    print(open("pca_summary.txt").read())
    print("[DONE] plot_pca.png / .pdf, pca_projections.csv, pca_eigenvalues.csv, "
          "pca_summary.txt" + (", plot_fel_pc.png / .pdf" if pc_fel else ""))


if __name__ == "__main__":
    main()
