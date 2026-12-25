#!/usr/bin/env python3
"""Mean square displacement and diffusion, from gmx msd on the raw trajectory.

This one cannot use Stage 0's md_noPBC.xtc at all. That file has been through
-pbc nojump and then -fit rot+trans onto the protein backbone: fitting removes exactly
the displacement an MSD measures, so a diffusion constant from it would come out near
zero without anything reporting an error. It is also protein-only, and there is nothing
to diffuse in it. So this reads md.xtc/md.tpr, the raw production files.

The diffusion constants are gmx msd's own, with gmx's own fit window; this script does
not fit anything. Lipid diffusion is measured laterally, in the plane of the bilayer,
because a lipid's motion across the membrane is not diffusion in the same sense.
"""
import glob
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import md_env            # noqa: E402
import md_topology_utils as mdtop   # noqa: E402
import mdviz             # noqa: E402

TPR = os.environ.get("MD_TPR", "").strip() or "md.tpr"
XTC = os.environ.get("MD_XTC", "").strip() or "md.xtc"

WATER_O = 'resname SOL TIP3 TIP3P HOH WAT SPC and name OW OH2 OW1 O'
# Ions are selected by RESIDUE name, not atom name. "name NA" also matches the four
# porphyrin nitrogens of a heme (NA NB NC ND) and "name CL" a chlorine in a ligand, and
# either would be averaged into the ion curve with no warning. A monatomic ion is its own
# residue, so resname is both narrower and sufficient. K+ gets its own row: it was
# previously folded in with sodium through the POT atom name, which reported potassium
# as sodium.
# AMBER names its ions Na+ and Cl-, and + and - are operators in a gmx selection,
# so those have to be quoted.
# Every phospholipid carries a headgroup phosphorus; Martini calls its bead PO4. This
# deliberately does not try to name lipids: a resname list would be a list this script
# has to be right about, and what is actually wanted here is "the headgroups". It does
# mean cholesterol and any phosphate-free lipid are not counted, which the summary says.
LIPID_P = "name P PO4 P8 P31"

# (label, selection, lateral axis or None, output file)
RUNS = [
    ("Water O", WATER_O, None, "msd_water.xvg"),
    ("Na+", 'resname NA SOD "Na+"', None, "msd_na.xvg"),
    ("K+", 'resname K POT "K+"', None, "msd_k.xvg"),
    ("Cl-", 'resname CL CLA "Cl-"', None, "msd_cl.xvg"),
    ("Lipid headgroup P (lateral)", LIPID_P, "z", "msd_lipid_lateral.xvg"),
]


def parse_d(xvg):
    """(D, error, unit) as gmx msd itself reported them, from the .xvg it wrote.

    gmx msd 2026 prints nothing about diffusion on stdout; it puts the fitted constant
    in the curve's legend line:

        @ s0 legend "D[name P PO4] = 0.0476 (+/- 0.01) (1e-5 cm^2/s)"

    Reading stdout instead reported "no diffusion constant" for every run, including a
    2001-frame bilayer that had one. The number here is gmx's, not refitted.
    """
    try:
        head = open(xvg, encoding="utf-8", errors="ignore").read(8000)
    except OSError:
        return None, None, None
    m = re.search(r"D\[[^\]]*\]\s*=\s*([0-9.eE+-]+)\s*\(\+/-\s*([0-9.eE+-]+)\s*\)"
                  r"\s*\(([^)\"]*)\)", head)
    if not m:
        return None, None, None
    return float(m.group(1)), float(m.group(2)), m.group(3).strip()

def main():
    if not os.path.exists(TPR) or not os.path.exists(XTC):
        print("Skipped: MSD needs the raw production files.")
        print("         Looked for %s and %s in %s." % (TPR, XTC, os.getcwd()))
        print("         Stage 0's md_noPBC.xtc cannot be used: it is fitted onto the")
        print("         backbone, which removes the displacement an MSD measures.")
        return 0

    print("=" * 70)
    print(" MEAN SQUARE DISPLACEMENT / DIFFUSION (gmx msd, raw trajectory)")
    print("=" * 70)
    print(" Structure : %s" % TPR)
    print(" Trajectory: %s" % XTC)

    sizes = mdtop.selection_sizes(TPR, [sel for _l, sel, _a, _o in RUNS], tag="msd")
    if sizes is None:
        print("Skipped: could not read the atom selections in %s." % TPR)
        return 0

    done, lines = [], []
    for label, sel, lateral, out in RUNS:
        if not sizes.get(sel):
            print(" - %-28s skipped (nothing matches this selection)" % label)
            continue
        args = ["msd", "-s", TPR, "-f", XTC, "-o", out, "-sel", sel]
        if lateral:
            args += ["-lateral", lateral]
        rc, text = md_env.gmx(args, log_path=out.replace(".xvg", ".log"))
        if rc == 127:
            print(text)
            return 0
        if rc != 0 or not os.path.exists(out):
            print(" - %-28s gmx msd failed; see %s" % (label, out.replace(".xvg", ".log")))
            continue
        # convert=False: mdviz divides any x column whose last value tops 1000 by 1000,
        # so a 20 ns run's lag axis silently arrived in ns under a "ps" label
        t, m = mdviz.xvg(out, convert=False)
        done.append((label, t, m))
        d, err, unit = parse_d(out)
        if d is None:
            lines.append("  %-28s gmx msd fitted no diffusion constant (not enough lag "
                         "range to fit)" % label)
        else:
            tau = float(t[-1]) if len(t) else 0.0
            lines.append("  %-28s D = %.4g +/- %.2g %s   (gmx fitted %.0f-%.0f ps of "
                         "%.0f ps of lag)"
                         % (label, d, err, unit or "1e-5 cm^2/s",
                            0.1 * tau, 0.9 * tau, tau))
        print(" - %-28s %d atoms, %d lag points" % (label, sizes[sel], len(t)))

    if not done:
        print("Nothing to plot: no selection in this system could be measured.")
        return 0

    fig, ax = mdviz.plt.subplots(figsize=(8.2, 4.8))
    for i, (label, t, m) in enumerate(done):
        ax.plot(t, m, color=mdviz.SERIES[i % len(mdviz.SERIES)], linewidth=1.8, label=label)
    ax.set_xlabel("Lag time (ps)", fontweight="bold")
    ax.set_ylabel("MSD (nm$^2$)", fontweight="bold")
    ax.legend(frameon=True, edgecolor="black", fancybox=False)
    mdviz.title(fig, "Mean square displacement")
    for ext in ("png", "pdf"):
        fig.savefig("plot_msd.%s" % ext, **mdviz.SAVE)

    text = ["Mean square displacement for %s" % os.path.basename(os.getcwd()),
            "  Source : %s + %s (raw, unfitted)" % (TPR, XTC),
            "  D is gmx msd's own fitted value, read from the legend of its .xvg.",
            "  The window is gmx's documented default for -beginfit/-endfit = -1:",
            "  10 % to 90 % of the lag range. Nothing is refitted here.",
            "  Lipids are counted by headgroup phosphorus, measured laterally; a lipid",
            "  without a phosphate, cholesterol included, is not in that number."] + lines
    open("msd_summary.txt", "w", encoding="utf-8").write("\n".join(text) + "\n")
    print("\n".join(lines))
    print("\n[DONE] plot_msd.png / plot_msd.pdf / msd_summary.txt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
