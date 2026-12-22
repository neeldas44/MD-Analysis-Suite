#!/usr/bin/env python3
"""Free-energy landscape from the RMSD and radius-of-gyration already written by Stage 0.

G = -kT ln(P/Pmax), so the deepest basin reads 0 and everything else is relative to it.
Set MD_FEL_TEMPERATURE (K) for kJ/mol; without it the scale is kT.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mdviz  # noqa: E402  (applies the shared plot style on import)

RMSD_CANDIDATES = ["rmsd_complex.xvg", "rmsd_tetramer.xvg", "rmsd_dimer_AB.xvg",
                   "rmsd_backbone.xvg", "rmsd.xvg"]
GYR_CANDIDATES = ["gyrate_complex.xvg", "gyrate_tetramer.xvg", "gyrate_backbone.xvg",
                  "gyrate.xvg"]


def pick(candidates, kind):
    here = set(os.listdir("."))
    for c in candidates:
        if c in here:
            return c
    print(f"Error: no {kind} .xvg found (looked for: {', '.join(candidates)}).")
    print("       Run Stage 0 (prep_gmx) first -- it writes these files.")
    sys.exit(1)


print("=" * 70)
print(" FREE-ENERGY LANDSCAPE (RMSD vs radius of gyration)")
print("=" * 70)

rmsd_file, gyr_file = pick(RMSD_CANDIDATES, "RMSD"), pick(GYR_CANDIDATES, "gyration")
label = os.path.basename(os.getcwd())
temp = os.environ.get("MD_FEL_TEMPERATURE", "").strip()
temperature = float(temp) if temp else None

x = mdviz.xvg(rmsd_file)[1]
y = mdviz.xvg(gyr_file)[1]
n = min(len(x), len(y))  # Rg and RMSD can differ by a frame
x, y = x[:n], y[:n]
print(f" RMSD      : {rmsd_file}")
print(f" Gyration  : {gyr_file}")
print(f" Frames    : {n}")
print(f" Energy    : {'kJ/mol at %s K' % temp if temperature else 'kT'}")

fig = mdviz.fel({label: (x, y)}, temperature=temperature)
mdviz.title(fig, "Free-energy landscape")
for ext in ("png", "pdf"):
    fig.savefig(f"plot_fel.{ext}", **mdviz.SAVE)

# Where the deepest basin sits, in the same binning the figure uses.
from scipy.ndimage import gaussian_filter  # noqa: E402  (mdviz already requires scipy)
bx = np.linspace(x.min(), x.max(), 71)
by = np.linspace(y.min(), y.max(), 71)
h = gaussian_filter(np.histogram2d(x, y, [bx, by])[0], 1.5)
i, j = np.unravel_index(np.argmax(h), h.shape)
cx, cy = (bx[i] + bx[i + 1]) / 2, (by[j] + by[j + 1]) / 2
unit = "kJ/mol" if temperature else "kT"
scale = 0.008314462618 * temperature if temperature else 1.0
within1 = float(((-np.log(np.maximum(h, 1e-12) / h.max()) * scale) <= 1).sum()) / (h > 0).sum()

lines = [
    f"Free-energy landscape for {label}",
    f"  Sources           : {rmsd_file} + {gyr_file} ({n} frames)",
    f"  Energy scale      : {unit}" + (f" at {temp} K" if temperature else ""),
    f"  Deepest basin at  : RMSD {cx:.3f} nm, Rg {cy:.3f} nm",
    f"  Within 1 {unit:<6}   : {within1 * 100:.1f} % of the sampled area",
    f"  RMSD range        : {x.min():.3f} - {x.max():.3f} nm",
    f"  Rg range          : {y.min():.3f} - {y.max():.3f} nm",
]
open("fel_summary.txt", "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines))
print("\n[DONE] plot_fel.png / plot_fel.pdf / fel_summary.txt")
