#!/usr/bin/env python3
"""Radial distribution function, from gmx rdf on the raw trajectory.

Two reasons this does not use md_noPBC.xtc like most of the suite: Stage 0 strips the
system down to protein (and ligand) and then fits every frame onto the backbone with
-fit rot+trans. g(r) to water cannot be computed from a file with no water in it, and
a fitted trajectory has had the very motion removed that the pair distribution is
about. So this reads md.xtc/md.tpr -- the raw production files written at the
run root -- and lets gmx rdf do the binning, with its own periodicity handling.

Writes rdf_*.xvg (gmx's own numbers), a plot, and rdf_summary.txt with the first-peak
position and height read off those numbers.
"""
import glob
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import md_env            # noqa: E402
import md_topology_utils as mdtop   # noqa: E402
import mdviz             # noqa: E402

TPR = os.environ.get("MD_TPR", "").strip() or "md.tpr"
XTC = os.environ.get("MD_XTC", "").strip() or "md.xtc"

# (label, reference selection, target selection, output file).
#
# These are gmx selection expressions, not index-group names. Naming the SOL group
# would put every water hydrogen in the set, and the O-H bond inside each molecule then
# dominates: the first run of this script reported g = 59.7 at 0.096 nm for "water O -
# water O", which is that bond and not a coordination shell at all. Water oxygens are
# OW under the GROMACS water models and OH2 under CHARMM's, so both names are given.
WATER_O = 'resname SOL TIP3 TIP3P HOH WAT SPC and name OW OH2 OW1 O'
# Ions are selected by RESIDUE name, not atom name. "name NA" also matches the four
# porphyrin nitrogens of a heme (NA NB NC ND) and "name CL" a chlorine in a ligand, and
# either would be averaged into the ion curve with no warning. A monatomic ion is its own
# residue, so resname is both narrower and sufficient. K+ gets its own row: it was
# previously folded in with sodium through the POT atom name, which reported potassium
# as sodium.
# AMBER really does name its ions Na+ and Cl-, and + and - are operators in a gmx
# selection, so those names have to be quoted inside the expression.
PAIRS = [
    ("Protein - water O", 'group "Protein"', WATER_O, "rdf_protein_water.xvg"),
    ("Water O - water O", WATER_O, WATER_O, "rdf_water_water.xvg"),
    ("Na+ - water O", 'resname NA SOD "Na+"', WATER_O, "rdf_na_water.xvg"),
    ("K+ - water O", 'resname K POT "K+"', WATER_O, "rdf_k_water.xvg"),
    ("Cl- - water O", 'resname CL CLA "Cl-"', WATER_O, "rdf_cl_water.xvg"),
]


def first_peak(r, g):
    """(r, g) at the first resolved coordination peak, or None.

    Two things make a peak real rather than read into the curve. It must be a local
    maximum, because g(r) climbing monotonically to a plateau has no peak at all and
    the largest bin of such a curve is simply its last bin -- the first version of this
    script reported that as "the first peak" for protein-water (g = 1.05 at 3.586 nm,
    the end of the range). And it must stand above 1 by more than this curve's own
    noise, which is measured from the tail, where g is 1 by construction: a short run
    wobbles by a few percent out there, and a wobble of that size anywhere else is the
    same wobble, not a hydration shell.
    """
    n = len(g)
    if n < 8:
        return None
    tail = g[int(n * 0.8):]
    if not tail.size:
        return None
    # the level this curve settles to, not a flat 1.0: with a whole-group reference the
    # protein-water average includes buried atoms no water can reach, so its g(r) stays
    # under 0.65 below 1 nm and only drifts up to 1.04 at long range. Against 1.0 that
    # drift read as a shell at 3.37 nm; against the curve's own plateau there is none.
    plateau = float(np.mean(tail))
    noise = float(np.std(tail))
    floor = plateau + max(3.0 * noise, 0.05)
    for i in range(1, n - 1):
        if g[i] > floor and g[i] >= g[i - 1] and g[i] > g[i + 1]:
            return float(r[i]), float(g[i])
    return None


def main():
    if not os.path.exists(TPR) or not os.path.exists(XTC):
        print("Skipped: radial distribution needs the raw production files.")
        print("         Looked for %s and %s in %s." % (TPR, XTC, os.getcwd()))
        print("         Stage 0's md_noPBC.xtc cannot be used: it has no solvent and is")
        print("         fitted onto the backbone, so g(r) from it would be meaningless.")
        return 0

    print("=" * 70)
    print(" RADIAL DISTRIBUTION FUNCTION (gmx rdf, raw trajectory)")
    print("=" * 70)
    print(" Structure : %s" % TPR)
    print(" Trajectory: %s" % XTC)

    wanted = []
    for _, ref, sel, _o in PAIRS:
        for x in (ref, sel):
            if x not in wanted:
                wanted.append(x)
    sizes = mdtop.selection_sizes(TPR, wanted, tag="rdf")
    if sizes is None:
        print("Skipped: could not read the atom selections in %s." % TPR)
        return 0

    done, lines, frames = [], [], "unknown"
    for label, ref, sel, out in PAIRS:
        if not sizes.get(ref) or not sizes.get(sel):
            missing = ref if not sizes.get(ref) else sel
            print(" - %-20s skipped (nothing matches %s in this system)" % (label, missing))
            continue
        rc, text = md_env.gmx(["rdf", "-s", TPR, "-f", XTC, "-o", out,
                               "-ref", ref, "-sel", sel],
                              log_path=out.replace(".xvg", ".log"))
        if rc == 127:
            print(text)
            return 0
        m = re.search(r"Analyzed (\d+) frames", text)
        if m:
            frames = m.group(1)
        if rc != 0 or not os.path.exists(out):
            print(" - %-20s gmx rdf failed; see %s" % (label, out.replace(".xvg", ".log")))
            continue
        r, g = mdviz.xvg(out)
        done.append((label, r, g))
        peak = first_peak(r, g)
        if peak is None:
            lines.append("  %-20s no resolved peak in the sampled range" % label)
        else:
            lines.append("  %-20s first peak g=%.2f at r=%.3f nm" % (label, peak[1], peak[0]))
        print(" - %-20s %d bins to %.2f nm" % (label, len(r), r[-1] if len(r) else 0.0))

    if not done:
        print("Nothing to plot: no pair in this system could be computed.")
        return 0

    fig, ax = mdviz.plt.subplots(figsize=(8.2, 4.8))
    for i, (label, r, g) in enumerate(done):
        ax.plot(r, g, color=mdviz.SERIES[i % len(mdviz.SERIES)], linewidth=1.8, label=label)
    ax.axhline(1.0, color=mdviz.GRID, linewidth=1.0, linestyle="--")
    ax.set_xlabel("r (nm)", fontweight="bold")
    ax.set_ylabel("g(r)", fontweight="bold")
    ax.legend(frameon=True, edgecolor="black", fancybox=False)
    mdviz.title(fig, "Radial distribution function")
    for ext in ("png", "pdf"):
        fig.savefig("plot_rdf.%s" % ext, **mdviz.SAVE)

    text = ["Radial distribution function for %s" % os.path.basename(os.getcwd()),
            "  Source  : %s + %s (raw, unfitted, solvent intact)" % (TPR, XTC),
            "  Binning : gmx rdf defaults",
            "  Frames  : %s" % frames,
            "  Peaks are read off gmx's own bins: the first local maximum standing above",
            "  the curve's own long-range plateau by more than three times its tail noise.",
            "  'no resolved peak' means this curve has none, not that none exists."] + lines
    open("rdf_summary.txt", "w", encoding="utf-8").write("\n".join(text) + "\n")
    print("\n".join(lines))
    print("\n[DONE] plot_rdf.png / plot_rdf.pdf / rdf_summary.txt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
