import glob
import os
import sys
import re
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ==============================================================================
# Helper Function: Robust XVG Reader
# ==============================================================================
def read_gyrate_xvg(filepath):
    """Robust parser for GROMACS gyrate.xvg files."""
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
                    data.append([float(p) for p in parts[:5]])
                except ValueError:
                    continue
    return np.array(data) if data else None

# ==============================================================================
# Publication Styling
# ==============================================================================
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.labelweight": "bold",
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "legend.fontsize": 9,
    "axes.linewidth": 1.2,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.size": 5,
    "ytick.major.size": 5,
    "xtick.major.width": 1.2,
    "ytick.major.width": 1.2,
    "xtick.top": False,
    "ytick.right": False,
})

# ==============================================================================
# 1. Discover Gyration Files in Working Directory
# ==============================================================================
cwd_files = set(os.listdir("."))

main_file = None
is_oligomer = False

for candidate in ["gyrate_complex.xvg", "gyrate_tetramer.xvg"]:
    if candidate in cwd_files:
        main_file = candidate
        is_oligomer = True
        break

if main_file is None:
    for candidate in ["gyrate_backbone.xvg", "gyrate.xvg"]:
        if candidate in cwd_files:
            main_file = candidate
            is_oligomer = False
            break

# Identify individual chain gyrate files
chain_files = sorted(glob.glob("gyrate_chain_[A-Za-z0-9].xvg"))
if len(chain_files) > 1:
    is_oligomer = True

# Identify ligand gyrate file
ligand_file = "gyrate_ligand.xvg" if "gyrate_ligand.xvg" in cwd_files else None
has_ligand = ligand_file is not None

if main_file is None and not chain_files and ligand_file is None:
    print("Error: No gyration XVG files found in current directory.")
    sys.exit(1)

ref_file = main_file if main_file is not None else (chain_files[0] if chain_files else ligand_file)
main_data = read_gyrate_xvg(ref_file)

if main_data is None or len(main_data) == 0:
    print(f"Error: '{ref_file}' is missing or empty.")
    sys.exit(1)

# Time unit scaling (convert ps -> ns if needed)
time = main_data[:, 0]
if np.nanmax(time) > 1000.0:
    time = time / 1000.0

time_max = float(np.nanmax(time))
window = max(5, int(len(time) * 0.015))

print("\n" + "=" * 70)
if is_oligomer and has_ligand:
    print(" GYRATION SYSTEM DETECTED: PROTEIN OLIGOMER + LIGAND")
elif is_oligomer:
    print(f" GYRATION SYSTEM DETECTED: PROTEIN OLIGOMER ({len(chain_files)} Chains)")
elif has_ligand:
    print(" GYRATION SYSTEM DETECTED: PROTEIN MONOMER + LIGAND")
else:
    print(" GYRATION SYSTEM DETECTED: APO PROTEIN MONOMER")
print(f" Reference File: {ref_file} (Evaluated to {time_max:.1f} ns)")
print("=" * 70)

# ==============================================================================
# 2. Build Figure Layout (2-Panel or 3-Panel)
# ==============================================================================
stats_summary = []

COLOR_COMPLEX = "#264653"
CHAIN_COLORS = ["#2a9d8f", "#e76f51", "#f4a261", "#457b9d", "#9b5de5"]
AXIS_COLORS = [("#d95f02", r"$R_x$"), ("#7570b3", r"$R_y$"), ("#1b9e77", r"$R_z$")]
COLOR_LIGAND = "#d7191c"

if has_ligand:
    fig, (ax1, ax2, ax3) = plt.subplots(
        3, 1, figsize=(8.2, 7.8), sharex=True,
        gridspec_kw={"height_ratios": [1.2, 1.0, 0.9]}, dpi=300
    )
else:
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(8.2, 5.8), sharex=True,
        gridspec_kw={"height_ratios": [1.2, 1.0]}, dpi=300
    )

# -----------------------------------------------------------------------------
# Panel A: Protein Radius of Gyration Traces
# -----------------------------------------------------------------------------
all_rg_min = []
all_rg_max = []

if is_oligomer and main_file is not None:
    rg_complex = main_data[:, 1]
    rg_complex_smooth = pd.Series(rg_complex).rolling(window=window, min_periods=1).mean()
    all_rg_min.append(np.nanmin(rg_complex))
    all_rg_max.append(np.nanmax(rg_complex))

    m_c, s_c = float(np.mean(rg_complex)), float(np.std(rg_complex))
    stats_summary.append({"Entity": "Complex Total", "Mean_nm": m_c, "Std_nm": s_c, "Min_nm": float(np.min(rg_complex)), "Max_nm": float(np.max(rg_complex))})

    ax1.plot(time, rg_complex, color=COLOR_COMPLEX, alpha=0.18, linewidth=0.7)
    ax1.plot(time, rg_complex_smooth, color=COLOR_COMPLEX, linewidth=2.0, label=f"Complex ($R_g$) [{m_c:.2f}±{s_c:.2f} nm]")

    for idx, cf in enumerate(chain_files):
        c_data = read_gyrate_xvg(cf)
        if c_data is None:
            continue
        m = re.match(r"gyrate_chain_([A-Za-z0-9])\.xvg", cf)
        ch_id = m.group(1) if m else str(idx + 1)
        
        c_rg = c_data[:, 1]
        c_smooth = pd.Series(c_rg).rolling(window=window, min_periods=1).mean()
        all_rg_min.append(np.nanmin(c_rg))
        all_rg_max.append(np.nanmax(c_rg))

        m_ch, s_ch = float(np.mean(c_rg)), float(np.std(c_rg))
        stats_summary.append({"Entity": f"Chain {ch_id}", "Mean_nm": m_ch, "Std_nm": s_ch, "Min_nm": float(np.min(c_rg)), "Max_nm": float(np.max(c_rg))})

        color = CHAIN_COLORS[idx % len(CHAIN_COLORS)]
        ax1.plot(time, c_rg, color=color, alpha=0.15, linewidth=0.6)
        ax1.plot(time, c_smooth, color=color, linewidth=1.5, label=f"Chain {ch_id} [{m_ch:.2f}±{s_ch:.2f} nm]")

    ax1.set_title("(a) Protein Compactness & Subunit Folding ($R_g$)", loc="left", pad=8)

else:
    rg_mono = main_data[:, 1]
    rg_mono_smooth = pd.Series(rg_mono).rolling(window=window, min_periods=1).mean()
    all_rg_min.append(np.nanmin(rg_mono))
    all_rg_max.append(np.nanmax(rg_mono))

    m_m, s_m = float(np.mean(rg_mono)), float(np.std(rg_mono))
    stats_summary.append({"Entity": "Protein Monomer", "Mean_nm": m_m, "Std_nm": s_m, "Min_nm": float(np.min(rg_mono)), "Max_nm": float(np.max(rg_mono))})

    ax1.plot(time, rg_mono, color="#1f78b4", alpha=0.22, linewidth=0.75)
    ax1.plot(time, rg_mono_smooth, color="#1f78b4", linewidth=2.0, label=f"Protein ($R_g$) [{m_m:.2f}±{s_m:.2f} nm]")
    ax1.set_title("(a) Protein Radius of Gyration ($R_g$)", loc="left", pad=8)

ax1.set_ylabel(r"$R_g$ (nm)", fontweight="bold")
rg_min_val = min(all_rg_min) if all_rg_min else 0.0
rg_max_val = max(all_rg_max) if all_rg_max else 2.0
pad_rg = (rg_max_val - rg_min_val) * 0.25 if rg_max_val > rg_min_val else 0.1
ax1.set_ylim(max(0, rg_min_val - pad_rg), rg_max_val + pad_rg)
ax1.grid(True, linestyle="--", linewidth=0.5, alpha=0.35, color="gray")
ax1.legend(loc="upper right", ncol=2 if len(chain_files) >= 2 else 1, frameon=True, edgecolor="black", fancybox=False, framealpha=0.92)

# -----------------------------------------------------------------------------
# Panel B: Principal Moment Axes Components (Rx, Ry, Rz)
# -----------------------------------------------------------------------------
if main_data.shape[1] >= 5:
    rx, ry, rz = main_data[:, 2], main_data[:, 3], main_data[:, 4]
    comp_data = [rx, ry, rz]
    axis_labels = ["Rx", "Ry", "Rz"]

    comp_mins, comp_maxs = [], []
    for i, (col, lbl) in enumerate(AXIS_COLORS):
        raw = comp_data[i]
        smooth = pd.Series(raw).rolling(window=window, min_periods=1).mean()
        comp_mins.append(np.nanmin(raw))
        comp_maxs.append(np.nanmax(raw))

        m_a, s_a = float(np.mean(raw)), float(np.std(raw))
        stats_summary.append({"Entity": f"Principal {axis_labels[i]}", "Mean_nm": m_a, "Std_nm": s_a, "Min_nm": float(np.min(raw)), "Max_nm": float(np.max(raw))})

        ax2.plot(time, raw, color=col, alpha=0.18, linewidth=0.65)
        ax2.plot(time, smooth, color=col, linewidth=1.6, label=f"{lbl} [{m_a:.2f}±{s_a:.2f} nm]")

    panel_b_title = "(b) Complex Shape Anisotropy ($R_x, R_y, R_z$)" if is_oligomer else "(b) Protein Shape Anisotropy ($R_x, R_y, R_z$)"
    ax2.set_title(panel_b_title, loc="left", pad=8)
    ax2.set_ylabel("Inertia (nm)", fontweight="bold")

    c_min = min(comp_mins)
    c_max = max(comp_maxs)
    pad_comp = (c_max - c_min) * 0.25 if c_max > c_min else 0.1
    ax2.set_ylim(max(0, c_min - pad_comp), c_max + pad_comp)
    ax2.grid(True, linestyle="--", linewidth=0.5, alpha=0.35, color="gray")
    ax2.legend(loc="upper right", ncol=3, frameon=True, edgecolor="black", fancybox=False, framealpha=0.92)

# -----------------------------------------------------------------------------
# Panel C: Ligand Compactness (If Present)
# -----------------------------------------------------------------------------
if has_ligand:
    lig_data = read_gyrate_xvg(ligand_file)
    if lig_data is not None and len(lig_data) > 0:
        l_time = lig_data[:, 0]
        if np.nanmax(l_time) > 1000.0:
            l_time = l_time / 1000.0
        
        lig_rg = lig_data[:, 1]
        lig_smooth = pd.Series(lig_rg).rolling(window=window, min_periods=1).mean()

        m_l, s_l = float(np.mean(lig_rg)), float(np.std(lig_rg))
        stats_summary.append({"Entity": "Bound Ligand", "Mean_nm": m_l, "Std_nm": s_l, "Min_nm": float(np.min(lig_rg)), "Max_nm": float(np.max(lig_rg))})

        ax3.plot(l_time, lig_rg, color=COLOR_LIGAND, alpha=0.22, linewidth=0.75)
        ax3.plot(l_time, lig_smooth, color=COLOR_LIGAND, linewidth=1.8, label=f"Ligand ($R_g$) [{m_l:.2f}±{s_l:.2f} nm]")
        
        ax3.set_title("(c) Ligand Conformation & Compactness ($R_g$)", loc="left", pad=8)
        ax3.set_xlabel("Time (ns)", fontweight="bold")
        ax3.set_ylabel(r"Ligand $R_g$ (nm)", fontweight="bold")
        ax3.set_xlim(0, time_max)

        l_min, l_max = np.nanmin(lig_rg), np.nanmax(lig_rg)
        pad_l = (l_max - l_min) * 0.3 if l_max > l_min else 0.05
        ax3.set_ylim(max(0, l_min - pad_l), l_max + pad_l)
        ax3.grid(True, linestyle="--", linewidth=0.5, alpha=0.35, color="gray")
        ax3.legend(loc="upper right", frameon=True, edgecolor="black", fancybox=False, framealpha=0.92)
else:
    ax2.set_xlabel("Time (ns)", fontweight="bold")
    ax2.set_xlim(0, time_max)

plt.tight_layout()
plt.subplots_adjust(hspace=0.15)

out_png = "plot_gyrate_publication.png"
out_pdf = "plot_gyrate_publication.pdf"
plt.savefig(out_png, dpi=600, bbox_inches="tight")
plt.savefig(out_pdf, bbox_inches="tight")
plt.close()

# Save Statistics Table
df_stats = pd.DataFrame(stats_summary)
df_stats.to_csv("gyrate_summary_statistics.csv", index=False)

print("\n" + "=" * 70)
print(f"{'Entity':<24} {'Mean (nm)':<12} {'Std (nm)':<12} {'Min (nm)':<10} {'Max (nm)':<10}")
print("-" * 70)
for _, r in df_stats.iterrows():
    print(f"{r['Entity']:<24} {r['Mean_nm']:<12.3f} {r['Std_nm']:<12.3f} {r['Min_nm']:<10.3f} {r['Max_nm']:<10.3f}")
print("=" * 70)
print(f"Saved: {out_png} & {out_pdf}")
print("Saved: gyrate_summary_statistics.csv\n")