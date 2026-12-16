"""Membrane properties of a lipid-bilayer simulation: area per lipid, thickness,
acyl-chain order parameters, and how deep the protein sits.

Runs in the simulation folder on md.xtc + md.gro (the whole system, not the
protein-only files Stage 0 writes). The work happens inside the 'memb'
environment, which has MDAnalysis; on Windows that is inside WSL2.

Lipid naming is read from the structure, so CHARMM36 (one residue per lipid,
POPC/CHL1...), AMBER Lipid21 (head and tails as separate residues, PC/PA/OL)
and Martini 3 (POPC with PO4/C1A beads) all work.
"""

import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import md_env

INSIDE = "--inside"

# Phosphorus/phosphate names, one per lipid, used for leaflets and thickness.
P_NAMES = ("P", "P31", "P8", "PO4")

# Acyl-chain carbons, per naming convention. Each entry: (convention test, tail
# name patterns). Verified against CHARMM36 POPC/CHL1, AMBER Lipid21 PC/PA/OL
# and Martini 3 POPC.
CHARMM_LIPIDS = {
    "POPC", "POPE", "POPS", "POPG", "POPA", "POPI", "DOPC", "DOPE", "DOPS",
    "DPPC", "DMPC", "DLPC", "DSPC", "SOPC", "PSM", "CHL1", "DPPE", "DOPG",
}
LIPID21_HEADS = {"PC", "PE", "PS", "PG", "PA", "PH-", "PI"}
LIPID21_TAILS = {"OL", "PA", "ST", "MY", "LA", "AR", "DHA", "SA", "PO"}
MARTINI_BEADS = {"PO4", "GL1", "GL2", "NC3", "NH3", "CNO", "GLY"}


def work():
    """The real analysis. Runs inside the env, so MDAnalysis is importable."""
    import warnings
    warnings.filterwarnings("ignore")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    import MDAnalysis as mda

    plt.rcParams.update({
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.family": "sans-serif",
        "axes.linewidth": 1.1,
        "xtick.direction": "in", "ytick.direction": "in",
        "xtick.major.size": 5, "ytick.major.size": 5,
        "xtick.major.width": 1.2, "ytick.major.width": 1.2,
    })

    def die(msg):
        print(f"Error: {msg}")
        sys.exit(1)

    traj = next((f for f in ("md.xtc", "md.trr") if os.path.isfile(f)), None)
    top = next((f for f in ("md.gro", "md.pdb") if os.path.isfile(f)), None)
    if not traj or not top:
        die("md.xtc and md.gro are needed in this folder (the whole system, with "
            "the lipids: Stage 0's protein_clean files have none).")

    u = mda.Universe(top, traj)
    print(f"Loaded {top} + {traj}: {u.atoms.n_atoms} atoms, {len(u.trajectory)} frames")

    # ---------------------------------------------------------------- lipids
    resnames = set(u.residues.resnames)
    if resnames & CHARMM_LIPIDS:
        convention = "CHARMM36"
        lipid_res = resnames & CHARMM_LIPIDS
        tail_pat = r"^C[23]\d+$"          # sn-2 C22.., sn-1 C32..; choline is C11-C15
    elif resnames & LIPID21_TAILS and resnames & LIPID21_HEADS:
        convention = "AMBER Lipid21"
        lipid_res = (resnames & LIPID21_TAILS) | (resnames & LIPID21_HEADS)
        tail_pat = r"^C1\d+$"             # tails are their own residues
    elif resnames & MARTINI_BEADS or any(
            n in u.atoms.names for n in ("PO4",)):
        convention = "Martini"
        lipid_res = {r for r in resnames if r not in ("W", "WF", "NA", "CL", "ION")}
        tail_pat = r"^[CD]\d[AB]$"
    else:
        die("No lipids recognised. Residue names found: "
            + ", ".join(sorted(resnames)[:25]))

    phos = u.select_atoms("name " + " ".join(P_NAMES))
    if phos.n_atoms < 10:
        die(f"Only {phos.n_atoms} phosphate atoms found ({', '.join(P_NAMES)}); "
            "this does not look like a phospholipid membrane.")
    print(f"Convention: {convention}; {phos.n_atoms} lipids (by phosphate), "
          f"residues: {', '.join(sorted(lipid_res))}")

    protein = u.select_atoms("protein")
    has_prot = protein.n_atoms > 0

    # --------------------------------------------- per-frame geometry
    rows = []
    for ts in u.trajectory:
        z = phos.positions[:, 2]
        mid = z.mean()
        up, lo = z[z >= mid], z[z < mid]
        if len(up) < 2 or len(lo) < 2:
            continue
        lx, ly = ts.dimensions[0], ts.dimensions[1]
        row = {
            "time_ns": ts.time / 1000.0,
            "n_upper": len(up), "n_lower": len(lo),
            # shortcut: box area / lipids, so a protein's cross-section is counted
            # as lipid area; use Voronoi (lipyphilic) if you need per-lipid areas.
            "apl_upper_A2": lx * ly / len(up),
            "apl_lower_A2": lx * ly / len(lo),
            "thickness_A": up.mean() - lo.mean(),
        }
        if has_prot:
            row["protein_z_offset_A"] = protein.center_of_mass()[2] - mid
        rows.append(row)
    df = pd.DataFrame(rows)
    if df.empty:
        die("No frame had lipids on both sides of the membrane midplane.")
    df.to_csv("membrane_timeseries.csv", index=False)

    half = df.iloc[len(df) // 2:]          # average over the second half only

    def stat(col):
        return half[col].mean(), half[col].std()

    # ------------------------------------------- order parameters (S_CD)
    import re
    tails = u.select_atoms("name " + " ".join(
        sorted({n for n in set(u.atoms.names) if re.match(tail_pat, n)})) or "name NONEXIST")
    scd = {}
    if tails.n_atoms:
        if convention == "Martini":
            # No hydrogens: use the vector between consecutive beads of a chain.
            pairs = []
            for res in tails.residues:
                sel = sorted([a for a in res.atoms if re.match(tail_pat, a.name)],
                             key=lambda a: a.name)
                for a, b in zip(sel, sel[1:]):
                    if a.name[-1] == b.name[-1]:          # same chain (A or B)
                        pairs.append((a.index, b.index, f"{res.resname}:{a.name}"))
        else:
            # Pair each tail carbon with the hydrogens bonded to it, found by
            # distance in the first frame: this avoids a per-force-field table
            # of hydrogen names.
            u.trajectory[0]
            hyd = u.select_atoms("name H*")
            from MDAnalysis.lib.distances import capped_distance
            idx, _ = capped_distance(tails.positions, hyd.positions, 1.25,
                                     box=u.dimensions, return_distances=True)
            # Lipid21 keeps each tail in its own residue and reuses carbon names
            # between them, so the residue name is part of the label.
            pairs = [(tails[i].index, hyd[j].index,
                      f"{tails[i].resname}:{tails[i].name}") for i, j in idx]
        if pairs:
            ai = np.array([p[0] for p in pairs])
            bi = np.array([p[1] for p in pairs])
            labels = np.array([p[2] for p in pairs])
            acc = np.zeros(len(pairs))
            n = 0
            for ts in u.trajectory:
                v = u.atoms.positions[bi] - u.atoms.positions[ai]
                cos = v[:, 2] / np.linalg.norm(v, axis=1)
                acc += 0.5 * (3.0 * cos ** 2 - 1.0)
                n += 1
            vals = acc / n
            for lab in sorted(set(labels)):
                scd[lab] = float(np.abs(np.mean(vals[labels == lab])))
    if scd:
        pd.DataFrame({"carbon": list(scd), "order_parameter": list(scd.values())}
                     ).to_csv("membrane_order_parameters.csv", index=False)

    # ------------------------------------------------------------- figure
    panels = 3 + (1 if scd else 0)
    fig, axes = plt.subplots(panels, 1, figsize=(7.0, 2.4 * panels))
    t = df["time_ns"]

    ax = axes[0]
    ax.plot(t, df["apl_upper_A2"], lw=1.2, color="#1f77b4", label="upper leaflet")
    # Dashed: in a symmetric bilayer the two leaflets have identical areas and
    # a solid lower line would hide the upper one completely.
    ax.plot(t, df["apl_lower_A2"], lw=1.2, color="#ff7f0e", ls="--",
            label="lower leaflet")
    m, s = stat("apl_upper_A2")
    ax.set_ylabel("Area per lipid\n($\\AA^2$)")
    ax.legend(frameon=False, fontsize=8, ncol=2)
    ax.set_title("Membrane properties", fontweight="bold")

    ax = axes[1]
    ax.plot(t, df["thickness_A"], lw=1.2, color="#2ca02c")
    ax.set_ylabel("P-P thickness\n($\\AA$)")

    ax = axes[2]
    if has_prot:
        ax.plot(t, df["protein_z_offset_A"], lw=1.2, color="#9467bd")
        ax.axhline(0.0, color="grey", lw=0.8, ls="--")
        ax.set_ylabel("Protein centre\nfrom midplane ($\\AA$)")
    else:
        ax.plot(t, df["n_upper"], lw=1.2, color="#8c564b", label="upper")
        ax.plot(t, df["n_lower"], lw=1.2, color="#e377c2", label="lower")
        ax.set_ylabel("Lipids per\nleaflet")
        ax.legend(frameon=False, fontsize=8, ncol=2)
    ax.set_xlabel("Time (ns)")

    if scd:
        ax = axes[3]
        def order_key(k):
            res, _, atom = k.rpartition(":")
            return (res, atom[:2], int(re.sub(r"\D", "", atom[1:]) or 0))

        names = sorted(scd, key=order_key)
        ax.plot(range(len(names)), [scd[k] for k in names], "o-", ms=4,
                color="#d62728", lw=1.2)
        ax.set_xticks(range(len(names)))
        ax.set_xticklabels(names, rotation=90, fontsize=6)
        ax.set_ylabel("|S$_{CD}$|" if convention != "Martini" else "|S$_{CC}$|")
        ax.set_xlabel("Acyl-chain carbon")
    for a in axes[:2]:
        a.set_xlabel("")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"plot_membrane_properties.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ------------------------------------------------------------ summary
    au, asd = stat("apl_upper_A2")
    al, alsd = stat("apl_lower_A2")
    th, thsd = stat("thickness_A")
    lines = [
        f"Force-field convention : {convention}",
        f"Lipids                 : {int(half['n_upper'].mean())} upper / "
        f"{int(half['n_lower'].mean())} lower",
        f"Area per lipid (upper) : {au:7.1f} +/- {asd:.1f} A^2",
        f"Area per lipid (lower) : {al:7.1f} +/- {alsd:.1f} A^2",
        f"P-P thickness          : {th:7.1f} +/- {thsd:.1f} A",
    ]
    if has_prot:
        pz, pzsd = stat("protein_z_offset_A")
        lines.append(f"Protein centre vs midplane: {pz:6.1f} +/- {pzsd:.1f} A")
    if scd:
        lines.append(f"Mean |S| over {len(scd)} chain carbons: "
                     f"{np.mean(list(scd.values())):.3f}")
    lines.append(f"(averaged over the second half: {half['time_ns'].iloc[0]:.1f}-"
                 f"{half['time_ns'].iloc[-1]:.1f} ns)")
    body = "\n".join(lines)
    print("\n" + "=" * 70 + "\n" + body + "\n" + "=" * 70)
    with open("membrane_summary.txt", "w") as fh:
        fh.write("Membrane properties\n" + "=" * 70 + "\n" + body + "\n\n")
        fh.write("Area per lipid is the box area divided by the lipids in a leaflet,\n"
                 "so an embedded protein's cross-section is counted as lipid area.\n")
    print("Saved: plot_membrane_properties.png & .pdf, membrane_timeseries.csv,"
          + (" membrane_order_parameters.csv," if scd else "") + " membrane_summary.txt")


def main():
    if INSIDE in sys.argv:
        work()
        return
    py = md_env.find("memb", "python")
    if not py:
        print("Error: the 'memb' environment is missing. Create it with:\n"
              "  micromamba create -n memb -c conda-forge python=3.11 mdanalysis "
              "lipyphilic matplotlib pandas\n"
              "(root prefix ~/.md_analysis_suite/mamba; inside WSL2 on Windows)")
        sys.exit(1)
    cmd = md_env.command("memb", [py, md_env.to_posix(os.path.abspath(__file__)), INSIDE],
                         cwd=os.getcwd())
    rc, _ = md_env.stream(cmd)
    sys.exit(rc)


if __name__ == "__main__":
    main()
