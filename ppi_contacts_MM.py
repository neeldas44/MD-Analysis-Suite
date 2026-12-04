import glob
import os
import re
import sys
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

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
# 1. Discover gmx_MMPBSA Decomposition & Results Files
# ==============================================================================
decomp_files = sorted(glob.glob("*_DECOMP_MMPBSA.dat"))
if not decomp_files:
    print("[ERROR] No '*_DECOMP_MMPBSA.dat' file found in the current directory.")
    sys.exit(1)

decomp_file = decomp_files[0]
prefix = decomp_file.replace("_DECOMP_MMPBSA.dat", "")

print("\n" + "=" * 75)
print(f" PARSING MM-PBSA/GBSA PER-RESIDUE DECOMPOSITION: {decomp_file}")
print("=" * 75)

# ==============================================================================
# 2. Parse Total Energy Decomposition Blocks for GB and PB
# ==============================================================================
std_aa = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU",
    "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "ACE", "NME",
    "HSD", "HSE", "HSP", "HID", "HIE", "HIP", "CYX", "CYM", "ASH", "GLH", "LYN", "ARN"
}

def parse_decomp_dat(filepath):
    gb_records = []
    pb_records = []

    current_model = None
    in_tdc = False

    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line:
                continue

            if "GENERALIZED BORN" in line.upper():
                current_model = "GB"
                in_tdc = False
                continue
            if "POISSON BOLTZMANN" in line.upper():
                current_model = "PB"
                in_tdc = False
                continue

            if line.startswith(("Total Energy Decomposition", "Total Decomposition Contribution")):
                in_tdc = True
                continue
            elif line.startswith(("Sidechain Energy Decomposition", "Backbone Energy Decomposition",
                                  "Sidechain Decomposition", "Backbone Decomposition")):
                in_tdc = False
                continue

            if in_tdc and current_model in ("GB", "PB"):
                m = re.match(r"^([RL]):([A-Za-z0-9_]*):([A-Za-z0-9_]+):(\d+)", line)
                if m:
                    parts = [p.strip() for p in line.split(",")]
                    if len(parts) >= 19:
                        role_code, chain_id, res_name, res_num = m.groups()
                        is_small_mol = res_name.upper() not in std_aa
                        role = "Small_Mol" if is_small_mol else ("Receptor" if role_code == "R" else "Ligand_Chain")
                        ch_tag = f"({chain_id})" if chain_id else ("(Rec)" if role_code == "R" else "(Lig)")
                        res_clean = f"{res_name}{res_num}"
                        label = f"{res_clean} {ch_tag}"

                        try:
                            vdw_avg = float(parts[4])
                            eel_avg = float(parts[7])
                            pol_avg = float(parts[10])
                            npol_avg = float(parts[13])
                            tot_avg = float(parts[16])
                            tot_sd = float(parts[17])
                            tot_sem = float(parts[18])

                            rec = {
                                "Raw_ID": parts[0],
                                "Role": role,
                                "Is_Small_Mol": is_small_mol,
                                "Chain": chain_id if chain_id else role_code,
                                "Residue": res_clean,
                                "Label": label,
                                "vdW_kcal": vdw_avg,
                                "EEL_kcal": eel_avg,
                                "Polar_Solv_kcal": pol_avg,
                                "NonPolar_Solv_kcal": npol_avg,
                                "Total_DeltaG_kcal": tot_avg,
                                "Std_kcal": tot_sd,
                                "SEM_kcal": tot_sem,
                            }
                            if current_model == "GB":
                                gb_records.append(rec)
                            else:
                                pb_records.append(rec)
                        except ValueError:
                            continue

    cols = [
        "Raw_ID", "Role", "Is_Small_Mol", "Chain", "Residue", "Label",
        "vdW_kcal", "EEL_kcal", "Polar_Solv_kcal", "NonPolar_Solv_kcal",
        "Total_DeltaG_kcal", "Std_kcal", "SEM_kcal"
    ]
    return pd.DataFrame(gb_records, columns=cols), pd.DataFrame(pb_records, columns=cols)

df_gb, df_pb = parse_decomp_dat(decomp_file)

if df_gb.empty and df_pb.empty:
    print(f"[ERROR] Could not extract residue blocks from '{decomp_file}'.")
    sys.exit(1)

if not df_gb.empty:
    df_gb = df_gb.sort_values(by="Total_DeltaG_kcal", ascending=True).reset_index(drop=True)
    df_gb.to_csv(f"{prefix}_mm_gb_decomp_summary.csv", index=False)
    print(f"Saved: {prefix}_mm_gb_decomp_summary.csv ({len(df_gb)} entries)")

if not df_pb.empty:
    df_pb = df_pb.sort_values(by="Total_DeltaG_kcal", ascending=True).reset_index(drop=True)
    df_pb.to_csv(f"{prefix}_mm_pb_decomp_summary.csv", index=False)
    print(f"Saved: {prefix}_mm_pb_decomp_summary.csv ({len(df_pb)} entries)")

# ==============================================================================
# 3. Print Top Energetic Hotspots Summary
# ==============================================================================
def print_top_hotspots(df, model_name):
    if df.empty:
        return
    print("\n" + "-" * 88)
    print(f" TOP {model_name} ENERGETIC HOTSPOTS & REPULSIVE PENALTIES (kcal/mol)")
    print("-" * 88)
    print(f"{'Residue':<18} {'Role':<12} {'vdW':>8} {'EEL':>8} {'Polar':>8} {'Total ΔG ± SEM':>22}")
    print("-" * 88)

    favorable = df[df["Total_DeltaG_kcal"] < 0].head(8)
    unfavorable = df[df["Total_DeltaG_kcal"] > 0].tail(3)
    combined = pd.concat([favorable, unfavorable]).drop_duplicates(subset=["Raw_ID"])

    for _, r in combined.iterrows():
        dg_str = f"{r['Total_DeltaG_kcal']:+.2f} ± {r['SEM_kcal']:.2f}"
        print(f"{r['Label']:<18} {r['Role']:<12} {r['vdW_kcal']:>+8.2f} {r['EEL_kcal']:>+8.2f} {r['Polar_Solv_kcal']:>+8.2f} {dg_str:>22}")

print_top_hotspots(df_gb, "MM-GBSA")
print_top_hotspots(df_pb, "MM-PBSA")
print("=" * 88 + "\n")

# ==============================================================================
# 4. Publication Figure: Per-Residue Energetic Breakdown (GB vs PB)
# ==============================================================================
panels = []
if not df_gb.empty:
    panels.append((df_gb, "(a) MM-GBSA Per-Residue Free Energy"))
if not df_pb.empty:
    panel_letter = "(b)" if not df_gb.empty else "(a)"
    panels.append((df_pb, f"{panel_letter} MM-PBSA Per-Residue Free Energy"))

fig, axes = plt.subplots(1, len(panels), figsize=(7.5 * len(panels), 5.6), dpi=300)
if len(panels) == 1:
    axes = [axes]

for ax, (df_curr, title) in zip(axes, panels):
    # Exclude whole small-molecule ligand entry from amino acid bar ranking so pocket residues scale cleanly
    df_aa = df_curr[~df_curr["Is_Small_Mol"]].copy()
    if df_aa.empty:
        df_aa = df_curr.copy()

    fav = df_aa[df_aa["Total_DeltaG_kcal"] <= -0.25].head(12)
    unfav = df_aa[df_aa["Total_DeltaG_kcal"] >= 0.25].tail(3)
    plot_df = pd.concat([fav, unfav]).drop_duplicates(subset=["Raw_ID"])
    plot_df = plot_df.sort_values(by="Total_DeltaG_kcal", ascending=True).reset_index(drop=True)

    if plot_df.empty:
        plot_df = df_aa.head(12)

    labels = list(plot_df["Label"])
    vals = plot_df["Total_DeltaG_kcal"].values
    errs = plot_df["SEM_kcal"].values  # Use SEM for clean publication error bars
    colors = ["#2b83ba" if v < 0 else "#d7191c" for v in vals]

    y_pos = np.arange(len(labels))
    ax.barh(
        y_pos, vals, xerr=errs, color=colors,
        edgecolor="black", linewidth=0.8, height=0.65,
        error_kw={"ecolor": "#333333", "elinewidth": 1.0, "capsize": 2.5}
    )

    ax.axvline(0, color="black", linewidth=1.1)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=9.2, fontweight="bold")
    ax.invert_yaxis()

    span = max(abs(np.min(vals - errs)), abs(np.max(vals + errs)), 1.0)
    x_min = min(np.min(vals - errs) - span * 0.22, -0.5)
    x_max = max(np.max(vals + errs) + span * 0.22, 0.5)
    ax.set_xlim(x_min, x_max)

    offset = span * 0.03
    for i, (v, e) in enumerate(zip(vals, errs)):
        if v < 0:
            ax.text(v - e - offset, i, f"{v:.2f}", va="center", ha="right", fontsize=8.2, fontweight="bold")
        else:
            ax.text(v + e + offset, i, f"+{v:.2f}", va="center", ha="left", fontsize=8.2, fontweight="bold")

    ax.set_xlabel(r"Residue Contribution $\Delta G_{\mathrm{res}} \pm \mathrm{SEM}$ (kcal/mol)", fontweight="bold")
    ax.set_title(title, loc="left", pad=10)
    ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.4, axis="x")

plt.tight_layout()
plt.savefig("plot_MM_per_residue_decomp.png", dpi=600, bbox_inches="tight")
plt.savefig("plot_MM_per_residue_decomp.pdf", bbox_inches="tight")
plt.close()

print("Saved: plot_MM_per_residue_decomp.png & .pdf\n")
