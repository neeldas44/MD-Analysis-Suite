#!/usr/bin/env python3
"""Mass density along the membrane normal, from gmx density on the raw trajectory.

Kept out of membrane_analysis.py on purpose: that one runs inside the separate 'memb'
environment and needs MDAnalysis and lipyphilic, so a user without that environment
gets nothing from it. A density profile needs GROMACS and nothing else, so it runs
wherever the suite's GROMACS does.

Like the RDF and MSD steps this reads md.xtc/md.tpr rather than Stage 0's md_noPBC.xtc,
which is protein-only and fitted onto the backbone: a bilayer's water and lipids are not
in it at all, and fitting would have moved the membrane relative to the box axis the
profile is measured along.

Binning is gmx density's, with -center so the profile is taken around the system's own
centre in each frame. -symm is deliberately NOT used: it would mirror the two leaflets
onto each other, and an asymmetric bilayer should look asymmetric.
"""
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import md_env                       # noqa: E402
import md_topology_utils as mdtop   # noqa: E402
import mdviz                        # noqa: E402

TPR = os.environ.get("MD_TPR", "").strip() or "md.tpr"
XTC = os.environ.get("MD_XTC", "").strip() or "md.xtc"
SLICES = int(os.environ.get("MD_DENSITY_SLICES", "100"))
LIPID_P = "name P P31 P8 PO4"
NDX = "density_groups.ndx"


def default_groups(tpr):
    """{group name: atom count} for the index gmx make_ndx writes with no edits."""
    for f in glob.glob(NDX) + glob.glob("#%s*#" % NDX):
        os.remove(f)
    rc, _ = md_env.gmx(["make_ndx", "-f", tpr, "-o", NDX], groups=["q"])
    if rc != 0 or not os.path.exists(NDX):
        return None
    sizes, name, n = {}, None, 0
    for ln in open(NDX):
        if ln.strip().startswith("["):
            if name:
                sizes[name] = n
            name, n = ln.strip("[] \n").strip(), 0
        elif name is not None:
            n += len(ln.split())
    if name:
        sizes[name] = n
    return sizes


def append_phosphorus(tpr):
    """Add a headgroup-phosphorus group to NDX. Returns its name, or None."""
    if not mdtop.selection_sizes(tpr, [LIPID_P], tag="dens").get(LIPID_P):
        return None
    tmp = "density_p.ndx"
    for f in glob.glob(tmp) + glob.glob("#%s*#" % tmp):
        os.remove(f)
    rc, _ = md_env.gmx(["select", "-s", tpr, "-on", tmp, "-select", LIPID_P])
    if rc != 0 or not os.path.exists(tmp):
        return None
    body = open(tmp).read()
    i = body.index("[")
    j = body.index("]", i)
    name = "HeadgroupP"
    with open(NDX, "a") as fh:
        fh.write("\n[ %s ]\n" % name)
        fh.write(body[j + 1:])
    os.remove(tmp)
    return name


def main():
    if not os.path.exists(TPR) or not os.path.exists(XTC):
        print("Skipped: the density profile needs the raw production files.")
        print("         Looked for %s and %s in %s." % (TPR, XTC, os.getcwd()))
        return 0

    print("=" * 70)
    print(" MASS DENSITY ALONG Z (gmx density, raw trajectory)")
    print("=" * 70)
    sizes = default_groups(TPR)
    if sizes is None:
        print("Skipped: could not read the groups in %s." % TPR)
        return 0
    pname = append_phosphorus(TPR)

    # "Other" is make_ndx's name for everything that is not protein, nucleic, water or
    # ion, which on a membrane run is the lipids (plus a ligand, if there is one).
    wanted = [g for g in ("System", "Protein", "Other", "Water") if sizes.get(g)]
    if pname:
        wanted.append(pname)
    if not sizes.get(pname):
        print(" No headgroup phosphorus in this system, so it is not treated as a")
        print(" membrane: this is a density profile along z of whatever is here.")
    if len(wanted) < 2:
        print("Skipped: fewer than two groups to profile.")
        return 0
    print(" Groups     : %s" % ", ".join(
        "%s (%s atoms)" % (g, sizes[g] if g in sizes else "selected") for g in wanted))
    # -center makes gmx ask for the centering group BEFORE the -ng profile groups, so
    # one more name goes in than -ng says. Centre on the lipids where there are any:
    # centring on System lets the water, which is most of the mass, set the origin.
    # Whether this is a membrane is decided by headgroup PHOSPHORUS, not by the
    # presence of "Other": make_ndx puts ions in "Other" too, so a soluble system with a
    # few Na+ used to centre on its ions and then print bilayer wording at the end.
    membrane = bool(sizes.get(pname))
    centre = "Other" if membrane else ("Protein" if sizes.get("Protein") else "System")
    print(" Slices     : %d, along Z, centred per frame on %s" % (SLICES, centre))

    out = "density_z.xvg"
    rc, text = md_env.gmx(["density", "-s", TPR, "-f", XTC, "-n", NDX, "-o", out,
                           "-d", "Z", "-sl", str(SLICES), "-center",
                           "-ng", str(len(wanted))],
                          groups=[centre] + wanted, log_path="density_z.log")
    if rc == 127:
        print(text)
        return 0
    if rc != 0 or not os.path.exists(out):
        print("gmx density failed; see density_z.log")
        return 1

    # grid=False: the z axis is centred on zero, so every value is a half-integer
    # multiple of the step and mdviz's grid filter discards the lot
    cols = [mdviz.xvg(out, col=k + 1, convert=False, grid=False)
            for k in range(len(wanted))]
    z = cols[0][0]
    fig, ax = mdviz.plt.subplots(figsize=(8.4, 4.8))
    for i, (g, (_zz, d)) in enumerate(zip(wanted, cols)):
        ax.plot(z, d, color=mdviz.SERIES[i % len(mdviz.SERIES)], linewidth=1.8, label=g)
    ax.set_xlabel("z from the centre (nm)", fontweight="bold")
    ax.set_ylabel("Mass density (kg m$^{-3}$)", fontweight="bold")
    ax.legend(frameon=True, edgecolor="black", fancybox=False)
    ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.35, color="gray")
    mdviz.title(fig, "Mass density along the box normal")
    for ext in ("png", "pdf"):
        fig.savefig("plot_density_z.%s" % ext, **mdviz.SAVE)

    lines = ["Mass density along z for %s" % os.path.basename(os.getcwd()),
             "  Source  : %s + %s (raw, unfitted, whole system)" % (TPR, XTC),
             "  Binning : gmx density, %d slices along Z, centred per frame on %s,"
             % (SLICES, centre),
             "  Groups  : %s" % ", ".join(wanted)]
    if membrane:
        lines.insert(3, "            no -symm, so an asymmetric bilayer reads as "
                        "asymmetric.")
    else:
        lines.append("  No headgroup phosphorus here, so this is not a bilayer profile "
                     "and")
        lines.append("  nothing below is a leaflet measurement.")
    if membrane:
        zp, dp = cols[wanted.index(pname)]
        # the two headgroup maxima, read off gmx's own bins, are the leaflets
        half = len(dp) // 2
        if half > 1 and dp.max() > 0:
            lo = int(np.argmax(dp[:half]))
            hi = half + int(np.argmax(dp[half:]))
            lines.append("  Headgroup phosphorus peaks at z = %.3f and %.3f nm, "
                         "%.3f nm apart" % (zp[lo], zp[hi], abs(zp[hi] - zp[lo])))
            lines.append("  (that spacing is the P-P distance across the bilayer, read")
            lines.append("   off the two density maxima; membrane_analysis.py measures")
            lines.append("   the same thing per frame and is the better number.)")
    open("density_z_summary.txt", "w", encoding="utf-8").write("\n".join(lines) + "\n")
    print("\n".join(lines[3:]))
    print("\n[DONE] plot_density_z.png / .pdf, density_z.xvg, density_z_summary.txt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
