import glob
import os
import sys
import re
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# "Modern" draws the mdviz per-chain grid; "classic" keeps the original single-axes figure
# with its secondary-structure banner.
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
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.labelweight": "bold",
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.linewidth": 1.2,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.size": 5,
    "ytick.major.size": 5,
    "xtick.major.width": 1.2,
    "ytick.major.width": 1.2,
})

# ==============================================================================
# 1. Discover RMSF Files & Topology Boundaries
# ==============================================================================
cwd_files = set(os.listdir("."))

# Priority order for finding the primary RMSF file
rmsf_file = None
# Whole complex first: rmsf_dimer_AB.xvg only covers chains A+B, which breaks systems with 3+ chains.
for candidate in ["rmsf_complex.xvg", "rmsf_dimer_AB.xvg", "rmsf_tetramer.xvg", "rmsf_calpha.xvg", "rmsf.xvg"]:
    if candidate in cwd_files:
        rmsf_file = candidate
        break

if rmsf_file is None:
    print("Error: No RMSF XVG files found in current directory.")
    sys.exit(1)

raw_data = read_xvg(rmsf_file)
if raw_data is None or len(raw_data) == 0:
    print(f"Error: {rmsf_file} is empty or invalid.")
    sys.exit(1)

res_raw = raw_data[:, 0]
rmsf_raw = raw_data[:, 1]
total_residues = len(res_raw)

# Inspect protein_clean.pdb for exact chain lengths (excluding ligands/HETATMs)
chains_info = []
std_aa = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU",
    "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "HSD", "HSE",
    "HSP", "HID", "HIE", "HIP", "CYX", "CYM", "ASH", "GLH", "LYN", "ARN"
}

if os.path.exists("protein_clean.pdb"):
    with open("protein_clean.pdb", "r") as f:
        seen_res = {}
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                rname = line[17:20].strip()
                if rname in std_aa:
                    ch = line[21].strip() or "A"
                    res_seq = int(line[22:26].strip())
                    seen_res.setdefault(ch, set()).add(res_seq)

        for ch in sorted(seen_res.keys()):
            chains_info.append((ch, len(seen_res[ch])))

# Fallback: Check if residues are split into two equal subunits
if not chains_info:
    if "dimer" in rmsf_file.lower() or "dimer" in os.path.basename(os.getcwd()).lower():
        half = total_residues // 2
        chains_info = [("A", half), ("B", total_residues - half)]
    else:
        chains_info = [("A", total_residues)]

num_chains = len(chains_info)
is_oligomer = num_chains > 1 and total_residues >= (chains_info[0][1] * 2)

print("\n" + "=" * 70)
print(f" RMSF SYSTEM DETECTED: {'PROTEIN OLIGOMER (' + str(num_chains) + ' Chains)' if is_oligomer else 'PROTEIN MONOMER'}")
print(f" RMSF Data File      : {rmsf_file} ({total_residues} C-alpha residues)")
for ch, count in chains_info:
    print(f"   • Chain {ch}: {count} residues")
print("=" * 70)

# ==============================================================================
# 2. Setup Subplots & Secondary Structure Banner
# ==============================================================================
monomer_len = chains_info[0][1] if is_oligomer else total_residues

# SufT Reference secondary structure elements
sec_elements = [
    (11, 26, "alpha", r"$\alpha 1$"),
    (34, 39, "310", r"$\eta 1$"),
    (44, 48, "beta", r"$\beta 1$"),
    (53, 59, "beta", r"$\beta 2$"),
    (67, 84, "alpha", r"$\alpha 2$"),
    (88, 93, "beta", r"$\beta 3$"),
    (100, 104, "310", r"$\eta 2$"),
    (105, 111, "alpha", r"$\alpha 3$"),
]

show_ss = any(end <= monomer_len for start, end, _, _ in sec_elements)

if show_ss:
    fig, (ax_ss, ax1) = plt.subplots(
        2, 1, figsize=(8.8, 5.2), sharex=True,
        gridspec_kw={"height_ratios": [0.22, 2.5]}, dpi=300
    )
    for start, end, stype, label in sec_elements:
        if end > monomer_len:
            continue
        width = end - start + 1
        if stype == "alpha":
            ax_ss.add_patch(patches.Rectangle((start - 0.5, 0.15), width, 0.7, facecolor="#d73027", edgecolor="black", linewidth=0.8))
            ax_ss.text(start - 0.5 + width / 2, 0.5, label, ha="center", va="center", fontsize=8, color="white", fontweight="bold")
        elif stype == "310":
            ax_ss.add_patch(patches.Rectangle((start - 0.5, 0.25), width, 0.5, facecolor="#fc8d59", edgecolor="black", linewidth=0.8))
        elif stype == "beta":
            ax_ss.add_patch(patches.Rectangle((start - 0.5, 0.15), width, 0.7, facecolor="#4575b4", edgecolor="black", linewidth=0.8))
            ax_ss.text(start - 0.5 + width / 2, 0.5, label, ha="center", va="center", fontsize=8, color="white", fontweight="bold")
    ax_ss.set_ylim(0, 1)
    ax_ss.axis("off")
else:
    fig, ax1 = plt.subplots(figsize=(8.8, 4.8), dpi=300)

# ==============================================================================
# 3. Plot Fluctuations
# ==============================================================================
chain_colors = ["#02818a", "#d95f02", "#7570b3", "#e7298a", "#66a61e"]
stats_records = []
modern_chains = {}

if is_oligomer:
    curr_idx = 0
    for c_i, (ch_name, count) in enumerate(chains_info):
        sub_rmsf = rmsf_raw[curr_idx : curr_idx + count]
        res_axis = np.arange(1, len(sub_rmsf) + 1)
        mean_c = float(np.mean(sub_rmsf))
        std_c = float(np.std(sub_rmsf))
        max_c = float(np.max(sub_rmsf))
        peak_res = int(res_axis[np.argmax(sub_rmsf)])

        stats_records.append({
            "Subunit": f"Chain {ch_name}",
            "Residue_Count": count,
            "Mean_RMSF_nm": mean_c,
            "Std_RMSF_nm": std_c,
            "Max_RMSF_nm": max_c,
            "Peak_Residue": peak_res
        })

        modern_chains[f"Chain {ch_name}"] = sub_rmsf
        color = chain_colors[c_i % len(chain_colors)]
        ax1.plot(
            res_axis, sub_rmsf,
            label=f"Chain {ch_name} ({mean_c:.2f} ± {std_c:.2f} nm)",
            color=color, linewidth=1.8, alpha=0.9
        )
        curr_idx += count

    global_mean = float(np.mean(rmsf_raw))
    ax1.axhline(global_mean, color="#555555", linestyle="--", linewidth=1.1, alpha=0.75, label=f"Complex Mean ({global_mean:.2f} nm)")
    x_max = monomer_len
else:
    mean_val = float(np.mean(rmsf_raw))
    std_val = float(np.std(rmsf_raw))
    max_val = float(np.max(rmsf_raw))
    peak_res = int(res_raw[np.argmax(rmsf_raw)])

    stats_records.append({
        "Subunit": "Monomer",
        "Residue_Count": total_residues,
        "Mean_RMSF_nm": mean_val,
        "Std_RMSF_nm": std_val,
        "Max_RMSF_nm": max_val,
        "Peak_Residue": peak_res
    })

    modern_chains["Monomer"] = rmsf_raw
    ax1.plot(
        res_raw, rmsf_raw,
        label=f"Monomer ($C_\\alpha$) ({mean_val:.2f} ± {std_val:.2f} nm)",
        color="#02818a", linewidth=2.0
    )
    ax1.axhline(mean_val, color="#555555", linestyle="--", linewidth=1.1, alpha=0.75, label=f"Average ({mean_val:.2f} nm)")
    x_max = int(res_raw.max())

ax1.set_xlabel("Residue Number", fontweight="bold")
ax1.set_ylabel(r"Backbone $C_\alpha$ RMSF (nm)", fontweight="bold")
ax1.set_xlim(1, x_max)
ax1.set_ylim(0, max(np.max(rmsf_raw) * 1.30, 0.35))
ax1.grid(True, linestyle="--", linewidth=0.5, alpha=0.35, color="gray")

ax1.legend(
    loc="upper right",
    frameon=True,
    edgecolor="black",
    fancybox=False,
    framealpha=0.92,
    fontsize=8.8,
)

out_png = "plot_rmsf_publication.png"
out_pdf = "plot_rmsf_publication.pdf"

if MODERN:
    # The axes above were only needed for the statistics; redraw as a per-chain grid.
    # Note: the SufT secondary-structure banner is a classic-style feature and is not drawn here.
    plt.close(fig)
    n_cols = min(3, len(modern_chains))
    n_rows = int(np.ceil(len(modern_chains) / n_cols))
    fig = mdviz.rmsf_grid(modern_chains, ncols=n_cols, residue_axis=True,
                          figsize=(4.0 * n_cols + 0.6, 2.8 * n_rows + 0.8))
    mdviz.title(fig, "Per-residue flexibility")
    fig.savefig(out_png, **mdviz.SAVE)
    fig.savefig(out_pdf, **mdviz.SAVE)
    plt.close(fig)
else:
    plt.tight_layout()
    if show_ss:
        plt.subplots_adjust(hspace=0.04)
    plt.savefig(out_png, dpi=600, bbox_inches="tight")
    plt.savefig(out_pdf, bbox_inches="tight")
    plt.close()

# Save Statistics
df_stats = pd.DataFrame(stats_records)
df_stats.to_csv("rmsf_summary_statistics.csv", index=False)

print("\n" + "=" * 75)
print(f"{'Subunit':<16} {'Residues':<10} {'Mean (nm)':<12} {'Std (nm)':<12} {'Peak Res (Max nm)':<18}")
print("-" * 75)
for _, r in df_stats.iterrows():
    print(f"{r['Subunit']:<16} {int(r['Residue_Count']):<10} {r['Mean_RMSF_nm']:<12.3f} {r['Std_RMSF_nm']:<12.3f} {int(r['Peak_Residue'])} ({r['Max_RMSF_nm']:.3f} nm)")
print("=" * 75)
print(f"Saved: {out_png} & {out_pdf}")
print("Saved: rmsf_summary_statistics.csv\n")