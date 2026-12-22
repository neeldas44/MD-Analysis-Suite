import glob
import os
import sys
import re
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# "Modern" draws the mdviz layouts; "classic" keeps the original panel figure.
MODERN = os.environ.get("MD_PLOT_STYLE", "modern").strip().lower() != "classic"
if MODERN:
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import mdviz

# ==============================================================================
# Helper Function: Robust XVG Reader
# ==============================================================================
def read_xvg(filepath):
    if not os.path.exists(filepath):
        return None
    data = []
    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(("@", "#")):
                continue
            parts = line.split()
            if len(parts) >= 2:
                try:
                    data.append([float(parts[0]), float(parts[1])])
                except ValueError:
                    continue
    return np.array(data) if data else None

# ==============================================================================
# Publication Styling
# ==============================================================================
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 11,
    "axes.labelsize": 12,
    "axes.labelweight": "bold",
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "legend.fontsize": 9.2,
    "axes.linewidth": 1.3,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.size": 5,
    "ytick.major.size": 5,
    "xtick.major.width": 1.2,
    "ytick.major.width": 1.2,
    "xtick.top": False,
    "ytick.right": False,
})

PALETTE_PRIMARY = ["#264653", "#2a9d8f", "#e76f51", "#f4a261", "#457b9d", "#1d3557"]
PALETTE_CROSS = ["#6a0dad", "#d90429", "#0077b6", "#fb8500", "#38b000", "#7209b7"]
PALETTE_LIGAND = ["#d7191c", "#2b83ba", "#fdae61", "#abdda4"]

# ==============================================================================
# 1. Discover Available RMSD Files in Working Directory
# ==============================================================================
cwd_files = set(os.listdir("."))

internal_series = []
cross_series = []
ligand_series = []

# Detect individual chains
chain_files = sorted(glob.glob("rmsd_chain_[A-Za-z0-9].xvg"))
num_chains = len(chain_files)

has_complex = "rmsd_complex.xvg" in cwd_files or "rmsd_tetramer.xvg" in cwd_files
complex_file = "rmsd_complex.xvg" if "rmsd_complex.xvg" in cwd_files else "rmsd_tetramer.xvg"
has_dimer_ab = "rmsd_dimer_AB.xvg" in cwd_files

# Oligomer series mapping
if num_chains == 2 and has_complex and has_dimer_ab:
    internal_series.append(("Dimer AB", "rmsd_dimer_AB.xvg"))
else:
    if has_complex:
        label = "Tetramer" if "rmsd_tetramer.xvg" in cwd_files else "Complex"
        internal_series.append((label, complex_file))
    if has_dimer_ab:
        internal_series.append(("Dimer AB", "rmsd_dimer_AB.xvg"))

for cf in chain_files:
    m = re.match(r"rmsd_chain_([A-Za-z0-9])\.xvg", cf)
    if m:
        ch_id = m.group(1)
        internal_series.append((f"Chain {ch_id}", cf))

# Monomer fallback
if not internal_series:
    for mono_candidate in ["rmsd_backbone.xvg", "rmsd.xvg"]:
        if mono_candidate in cwd_files:
            internal_series.append(("Backbone", mono_candidate))
            break

# Cross-chain relative combinations
cross_files = sorted(glob.glob("rmsd_chain_*_wrt_*.xvg"))
for xf in cross_files:
    m = re.match(r"rmsd_chain_([A-Za-z0-9]+)_wrt_([A-Za-z0-9]+)\.xvg", xf)
    if m:
        target, ref = m.group(1), m.group(2)
        cross_series.append((f"Chain {target} (fit {ref})", xf))

# Ligand-specific series
if "rmsd_ligand_pocket_drift.xvg" in cwd_files:
    ligand_series.append(("Ligand In-Pocket Drift", "rmsd_ligand_pocket_drift.xvg"))
if "rmsd_ligand_internal.xvg" in cwd_files:
    ligand_series.append(("Ligand Internal RMSD", "rmsd_ligand_internal.xvg"))

has_ligand = len(ligand_series) > 0
has_cross = len(cross_series) > 0

if not internal_series and not cross_series and not ligand_series:
    print("Error: No RMSD .xvg files found in the current directory.")
    sys.exit(1)

# ==============================================================================
# 2. Strict Layout Routing & Consistent Panel Titling
# ==============================================================================
summary_stats = []

# Case 1: Oligomer + Ligand (A + B + C)
if (has_cross or num_chains > 1) and has_ligand:
    print("\n" + "=" * 70)
    print(" SYSTEM IDENTIFIED: OLIGOMER + LIGAND (3 Panels: A, B, C)")
    print("=" * 70)
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(19.0, 5.0), dpi=300)
    plot_axes = [
        (ax1, internal_series, PALETTE_PRIMARY, "(a) Protein Backbone Stability", "Backbone RMSD (nm)"),
        (ax2, cross_series, PALETTE_CROSS, "(b) Relative Inter-Subunit Drift", "Relative RMSD (nm)"),
        (ax3, ligand_series, PALETTE_LIGAND, "(c) Ligand Stability", "Ligand RMSD (nm)")
    ]

# Case 2: Oligomer Apo (A + B)
elif (has_cross or num_chains > 1) and not has_ligand:
    print("\n" + "=" * 70)
    print(f" SYSTEM IDENTIFIED: OLIGOMER APO (2 Panels: A, B)")
    print("=" * 70)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.0), dpi=300)
    plot_axes = [
        (ax1, internal_series, PALETTE_PRIMARY, "(a) Protein Backbone Stability", "Backbone RMSD (nm)"),
        (ax2, cross_series, PALETTE_CROSS, "(b) Relative Inter-Subunit Drift", "Relative RMSD (nm)")
    ]

# Case 3: Monomer + Ligand (A + B)
elif has_ligand and not (has_cross or num_chains > 1):
    print("\n" + "=" * 70)
    print(" SYSTEM IDENTIFIED: MONOMER + LIGAND (2 Panels: A, B)")
    print("=" * 70)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.0), dpi=300)
    plot_axes = [
        (ax1, internal_series, PALETTE_PRIMARY, "(a) Protein Backbone Stability", "Backbone RMSD (nm)"),
        (ax2, ligand_series, PALETTE_LIGAND, "(b) Ligand Stability", "Ligand RMSD (nm)")
    ]

# Case 4: Monomer Apo (A)
else:
    print("\n" + "=" * 70)
    print(" SYSTEM IDENTIFIED: MONOMER APO (1 Panel: A)")
    print("=" * 70)
    fig, ax1 = plt.subplots(1, 1, figsize=(7.5, 5.0), dpi=300)
    plot_axes = [
        (ax1, internal_series, PALETTE_PRIMARY, "(a) Protein Backbone Stability", "Backbone RMSD (nm)")
    ]

global_max_time = 0.0

for ax, series_list, color_palette, title, y_lbl in plot_axes:
    ax_max_time = 0.0
    ax_max_rmsd = 0.0
    plotted_count = 0

    for idx, (label, fname) in enumerate(series_list):
        data = read_xvg(fname)
        if data is None or len(data) == 0:
            continue

        time = data[:, 0]
        rmsd = data[:, 1]

        # Convert ps to ns if needed
        if np.nanmax(time) > 1000.0:
            time = time / 1000.0

        ax_max_time = max(ax_max_time, float(np.nanmax(time)))
        ax_max_rmsd = max(ax_max_rmsd, float(np.nanmax(rmsd)))
        global_max_time = max(global_max_time, ax_max_time)

        # Record metrics
        mean_r = float(np.mean(rmsd))
        std_r = float(np.std(rmsd))
        max_r = float(np.max(rmsd))
        summary_stats.append({
            "Metric": label,
            "File": fname,
            "Mean_nm": mean_r,
            "Std_nm": std_r,
            "Max_nm": max_r
        })

        color = color_palette[idx % len(color_palette)]
        lw = 2.0 if any(k in label for k in ["Complex", "Tetramer", "Dimer", "Backbone", "In-Pocket"]) else 1.6
        zorder = 5 if lw == 2.0 else 3

        # Adaptive rolling smoothing window (~1.5% trajectory window)
        window = max(5, int(len(time) * 0.015))
        rmsd_smooth = pd.Series(rmsd).rolling(window=window, min_periods=1).mean()

        # Raw background trace
        ax.plot(time, rmsd, color=color, alpha=0.18, linewidth=0.7, zorder=zorder - 1)
        # Smoothed trace
        ax.plot(time, rmsd_smooth, label=f"{label} ({mean_r:.2f}±{std_r:.2f} nm)",
                color=color, linewidth=lw, alpha=0.95, zorder=zorder)
        plotted_count += 1

    ax.set_title(title, loc="left", pad=10)
    ax.set_xlabel("Time (ns)", fontweight="bold")
    ax.set_ylabel(y_lbl, fontweight="bold")
    ax.set_xlim(0, ax_max_time if ax_max_time > 0 else 200)
    ax.set_ylim(0, max(ax_max_rmsd * 1.25, 0.4))

    ax.grid(True, linestyle="--", linewidth=0.6, alpha=0.45, color="#cccccc")
    if plotted_count > 0:
        ax.legend(
            loc="upper left",
            ncol=1,
            frameon=True,
            edgecolor="black",
            facecolor="white",
            fancybox=False,
            framealpha=0.95,
        )

written = ["plot_rmsd_publication.png", "plot_rmsd_publication.pdf"]
if MODERN:
    # The panel figure above was only needed for the statistics; redraw in mdviz layouts.
    plt.close(fig)
    chain_paths = {label: f for label, f in internal_series if label.startswith("Chain ")}
    assembly = next((f for label, f in internal_series if not label.startswith("Chain ")), None)
    if chain_paths:
        fig = mdviz.rmsd_panel(chain_paths, overall=assembly)
    else:
        fig = mdviz.timeseries({label: f for label, f in internal_series})
    mdviz.title(fig, "Backbone stability")
    for ext in ("png", "pdf"):
        fig.savefig(f"plot_rmsd_publication.{ext}", **mdviz.SAVE)
    plt.close(fig)

    # Cross-chain drift and ligand RMSD get their own figure in this layout.
    for series, stem, ylabel, heading in (
        (cross_series, "plot_rmsd_crosschain", "Relative RMSD (nm)", "Relative inter-subunit drift"),
        (ligand_series, "plot_rmsd_ligand", "Ligand RMSD (nm)", "Ligand stability in the binding pocket"),
    ):
        if not series:
            continue
        f2 = mdviz.timeseries({label: path for label, path in series}, ylabel=ylabel)
        mdviz.title(f2, heading)
        for ext in ("png", "pdf"):
            f2.savefig(f"{stem}.{ext}", **mdviz.SAVE)
            written.append(f"{stem}.{ext}")
        plt.close(f2)
else:
    plt.tight_layout()
    plt.savefig("plot_rmsd_publication.png", dpi=600, bbox_inches="tight")
    plt.savefig("plot_rmsd_publication.pdf", bbox_inches="tight")
    plt.close()
    # The classic figure carries these series in its own panels; drop any modern-only
    # files from an earlier run so the folder does not mix the two layouts.
    for stale in ("plot_rmsd_crosschain", "plot_rmsd_ligand"):
        for ext in ("png", "pdf"):
            if os.path.exists(f"{stale}.{ext}"):
                os.remove(f"{stale}.{ext}")

# Save Statistics Table
df_stats = pd.DataFrame(summary_stats)
df_stats.to_csv("rmsd_summary_statistics.csv", index=False)

print("\n" + "=" * 70)
print(f"{'Metric':<32} {'Mean (nm)':<12} {'Std (nm)':<12} {'Max (nm)':<10}")
print("-" * 70)
for _, r in df_stats.iterrows():
    print(f"{r['Metric']:<32} {r['Mean_nm']:<12.3f} {r['Std_nm']:<12.3f} {r['Max_nm']:<10.3f}")
print("=" * 70)
print(f"Saved: {', '.join(written)} (Evaluated up to {global_max_time:.1f} ns)")
print("Saved: rmsd_summary_statistics.csv\n")