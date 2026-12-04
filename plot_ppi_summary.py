import glob
import os
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np
import pandas as pd

# ==============================================================================
# Publication Styling Configuration
# ==============================================================================
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9.5,
    "axes.labelsize": 10.5,
    "axes.labelweight": "bold",
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "xtick.labelsize": 9.0,
    "ytick.labelsize": 9.0,
    "legend.fontsize": 8.5,
    "axes.linewidth": 1.2,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.size": 4.5,
    "ytick.major.size": 4.5,
    "xtick.major.width": 1.2,
    "ytick.major.width": 1.2,
})

# ==============================================================================
# 1. System Architecture & File Discovery
# ==============================================================================
energies_files = sorted(glob.glob("*_ENERGIES.csv"))
gb_decomp_files = sorted(glob.glob("*_mm_gb_decomp_summary.csv"))
pb_decomp_files = sorted(glob.glob("*_mm_pb_decomp_summary.csv"))

prefix = "System"
if energies_files:
    prefix = energies_files[0].replace("_ENERGIES.csv", "")
elif gb_decomp_files:
    prefix = gb_decomp_files[0].replace("_mm_gb_decomp_summary.csv", "")

df_gb_decomp = pd.read_csv(gb_decomp_files[0]) if gb_decomp_files else pd.DataFrame()
df_pb_decomp = pd.read_csv(pb_decomp_files[0]) if pb_decomp_files else pd.DataFrame()

has_small_mol = False
has_lig_chain = False
if not df_gb_decomp.empty and "Is_Small_Mol" in df_gb_decomp.columns:
    has_small_mol = bool(df_gb_decomp["Is_Small_Mol"].any())
    has_lig_chain = bool((df_gb_decomp["Role"] == "Ligand_Chain").any())
elif any(k in prefix.upper() for k in ["LIGAND", "COMPLEX", "DRUG", "INH", "UNK", "LIG"]):
    has_small_mol = True

if has_small_mol and ("DIMER" in prefix.upper() or "OLIGOMER" in prefix.upper()):
    sys_type = "OLIGOMER + LIGAND"
elif has_small_mol:
    sys_type = "MONOMER + LIGAND"
elif has_lig_chain or "DIMER" in prefix.upper():
    sys_type = "APO PROTEIN OLIGOMER"
else:
    sys_type = "PROTEIN COMPLEX"

print("\n" + "=" * 75)
print(f" GENERATING MASTER PPI / THERMODYNAMIC SUMMARY: {prefix}")
print(f" Detected Architecture : {sys_type}")
print("=" * 75)

# ==============================================================================
# 2. Helper Parsers
# ==============================================================================
def read_xvg(filepath):
    if not filepath or not os.path.exists(filepath):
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

def find_first(patterns):
    for pat in patterns:
        matches = sorted(glob.glob(pat))
        if matches:
            return matches[0]
    return None

def parse_energies_df(filepath):
    if not filepath or not os.path.exists(filepath):
        return pd.DataFrame(), pd.DataFrame()
    gb_lines, pb_lines = [], []
    curr, in_delta = None, False
    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            u = line.upper()
            if "GENERALIZED BORN" in u:
                curr, in_delta = "GB", False
                continue
            elif "POISSON BOLTZMANN" in u:
                curr, in_delta = "PB", False
                continue
            if u.startswith(("DELTA", "DIFFERENCES")):
                in_delta = True
                continue
            elif u.startswith(("COMPLEX", "RECEPTOR", "LIGAND")):
                in_delta = False
                continue
            if in_delta and curr == "GB":
                gb_lines.append(line)
            elif in_delta and curr == "PB":
                pb_lines.append(line)

    def to_df(lines_list):
        if len(lines_list) < 2:
            return pd.DataFrame()
        hdr = [h.strip().upper() for h in lines_list[0].split(",")]
        rows = []
        for r in lines_list[1:]:
            p = [x.strip() for x in r.split(",")]
            if len(p) == len(hdr):
                try:
                    rows.append([float(v) for v in p])
                except ValueError:
                    continue
        if not rows:
            return pd.DataFrame()
        df = pd.DataFrame(rows, columns=hdr)
        if "EEL" in df.columns and "EGB" in df.columns:
            df["NET_ELEC"] = df["EEL"] + df["EGB"]
        elif "EEL" in df.columns and "EPB" in df.columns:
            df["NET_ELEC"] = df["EEL"] + df["EPB"]
        if "ENPOLAR" in df.columns and "EDISPER" in df.columns:
            df["NET_NONPOLAR"] = df["ENPOLAR"] + df["EDISPER"]
        elif "ESURF" in df.columns:
            df["NET_NONPOLAR"] = df["ESURF"]
        return df

    return to_df(gb_lines), to_df(pb_lines)

def extract_top_nonmm_contacts():
    """Extracts top persistent contacts from ppi_contacts_nonMM.py CSV outputs."""
    patterns = [
        ("*inter_hbonds*.csv", "HB", "#2b83ba", 4),
        ("*inter_salt_bridges*.csv", "SB", "#d7191c", 3),
        ("*inter_hydrophobic*.csv", "HP", "#1b7837", 4),
        ("*ligand*hbonds*.csv", "HB", "#2b83ba", 4),
        ("*ligand*salt_bridges*.csv", "SB", "#d7191c", 3),
        ("*ligand*hydrophobic*.csv", "HP", "#1b7837", 4),
        ("*internal_hbonds*.csv", "HB", "#2b83ba", 4),
        ("*internal_salt_bridges*.csv", "SB", "#d7191c", 3),
        ("*internal_hydrophobic*.csv", "HP", "#1b7837", 4),
    ]
    items = []
    seen = set()
    for pat, tag, color, top_n in patterns:
        matches = sorted(glob.glob(pat))
        if not matches:
            continue
        df = pd.read_csv(matches[0])
        if df.empty or "Pair" not in df.columns or "Occupancy (%)" not in df.columns:
            continue
        df_s = df.sort_values(by="Occupancy (%)", ascending=False)
        for _, r in df_s.head(top_n).iterrows():
            pair_clean = str(r["Pair"]).strip()
            occ = float(r["Occupancy (%)"])
            lbl = f"[{tag}] {pair_clean}"
            if lbl not in seen and occ > 0:
                seen.add(lbl)
                items.append((lbl, occ, color))

    items.sort(key=lambda x: x[1], reverse=True)
    return items[:10]

df_gb_en, df_pb_en = parse_energies_df(energies_files[0] if energies_files else None)

# ==============================================================================
# 3. Initialize 2x2 Master Figure
# ==============================================================================
fig = plt.figure(figsize=(14.8, 10.2), dpi=300)
gs = gridspec.GridSpec(2, 2, hspace=0.34, wspace=0.28)

ax_hb = fig.add_subplot(gs[0, 0])     # (a) Persistent Non-MM Contacts / H-Bond Dynamics
ax_bar = fig.add_subplot(gs[0, 1])    # (b) MM/GBSA vs MM/PBSA Component Breakdown
ax_conv = fig.add_subplot(gs[1, 0])   # (c) ΔG_bind Trajectory Convergence
ax_res = fig.add_subplot(gs[1, 1])    # (d) Top Per-Residue Energetic Hotspots

fig.suptitle(
    f"Integrated Structural & Thermodynamic Profile — {prefix} [{sys_type}]",
    fontsize=13, fontweight="bold", y=0.98
)

# ------------------------------------------------------------------------------
# PANEL (a): Top Persistent Interfacial / Pocket Non-MM Contacts
# ------------------------------------------------------------------------------
contact_items = extract_top_nonmm_contacts()
hb_xvg = find_first(["*hb*.xvg"])
hb_data = read_xvg(hb_xvg)

if contact_items:
    c_lbls = [x[0] for x in contact_items]
    c_vals = [x[1] for x in contact_items]
    c_cols = [x[2] for x in contact_items]
    y_c = np.arange(len(c_lbls))

    ax_hb.barh(y_c, c_vals, color=c_cols, edgecolor="black", lw=0.8, height=0.62)
    ax_hb.set_yticks(y_c)
    ax_hb.set_yticklabels(c_lbls, fontsize=8.5, fontweight="bold")
    ax_hb.invert_yaxis()
    ax_hb.set_xlim(0, 116)

    for idx_c, val_c in enumerate(c_vals):
        ax_hb.text(val_c + 1.5, idx_c, f"{val_c:.1f}%", va="center", ha="left", fontsize=8.0, fontweight="bold")

    # Legend for contact classes
    from matplotlib.patches import Patch
    legend_handles = [
        Patch(facecolor="#2b83ba", edgecolor="black", label="H-Bond [HB]"),
        Patch(facecolor="#d7191c", edgecolor="black", label="Salt Bridge [SB]"),
        Patch(facecolor="#1b7837", edgecolor="black", label="Hydrophobic [HP]"),
    ]
    ax_hb.legend(handles=legend_handles, loc="lower right", frameon=True, edgecolor="black", fancybox=False, fontsize=7.8)
    ax_hb.set_xlabel("Trajectory Occupancy (%)")
    ax_hb.set_title("(a) Top Persistent Interfacial / Pocket Contacts", loc="left", pad=8)
    ax_hb.grid(True, linestyle="--", linewidth=0.5, alpha=0.35, axis="x")
elif hb_data is not None:
    t_hb = hb_data[:, 0]
    if t_hb.max() > 1000.0:
        t_hb = t_hb / 1000.0
    c_hb = hb_data[:, 1]
    ax_hb.plot(t_hb, c_hb, color="#abd9e9", alpha=0.38, lw=0.75, label="Raw Counts")
    win = max(5, int(len(c_hb) * 0.025))
    ma_hb = pd.Series(c_hb).rolling(window=win, min_periods=1).mean()
    ax_hb.plot(t_hb, ma_hb, color="#0571b0", lw=2.0, label=f"Moving Avg ({np.mean(c_hb):.1f} ± {np.std(c_hb):.1f})")
    ax_hb.set_xlabel("Simulation Time (ns)")
    ax_hb.set_ylabel("Hydrogen Bond Count")
    ax_hb.legend(loc="upper right", frameon=True, edgecolor="black", fancybox=False, fontsize=8.0)
    ax_hb.set_title("(a) Interfacial / Pocket Polar Dynamics", loc="left", pad=8)
    ax_hb.grid(True, linestyle="--", linewidth=0.5, alpha=0.35)
else:
    ax_hb.text(0.5, 0.5, "No Contact CSVs or H-Bond XVG Found", ha="center", va="center", fontsize=10)
    ax_hb.set_axis_off()

# ------------------------------------------------------------------------------
# PANEL (b): MM/GBSA vs MM/PBSA Thermodynamic Decomposition
# ------------------------------------------------------------------------------
if not df_gb_en.empty or not df_pb_en.empty:
    def get_stats(df, col):
        if df.empty or col not in df.columns:
            return 0.0, 0.0
        n = len(df)
        mean = float(df[col].mean())
        sem = float(df[col].std(ddof=1) / np.sqrt(n)) if n > 1 else 0.0
        return mean, sem

    comp_keys = [
        ("VDWAALS", r"$\Delta E_{\mathrm{vdW}}$"),
        ("NET_ELEC", r"$\Delta E_{\mathrm{elec}}+\Delta G_{\mathrm{pol}}$"),
        ("NET_NONPOLAR", r"$\Delta G_{\mathrm{nonpolar}}$"),
        ("TOTAL", r"$\Delta G_{\mathrm{bind}}$"),
    ]

    x_labels = [lbl for _, lbl in comp_keys]
    gb_means = [get_stats(df_gb_en, k)[0] for k, _ in comp_keys]
    gb_sems = [get_stats(df_gb_en, k)[1] for k, _ in comp_keys]
    pb_means = [get_stats(df_pb_en, k)[0] for k, _ in comp_keys]
    pb_sems = [get_stats(df_pb_en, k)[1] for k, _ in comp_keys]

    x = np.arange(len(x_labels))
    w = 0.35

    if not df_gb_en.empty:
        ax_bar.bar(
            x - w/2, gb_means, yerr=gb_sems, width=w, color="#2b83ba",
            edgecolor="black", lw=0.8, capsize=3, label="MM/GBSA (igb=5)"
        )
    if not df_pb_en.empty:
        ax_bar.bar(
            x + w/2, pb_means, yerr=pb_sems, width=w, color="#d7191c",
            edgecolor="black", lw=0.8, capsize=3, label="MM/PBSA (radiopt=0)"
        )

    ax_bar.axhline(0, color="black", lw=1.0)
    ax_bar.set_xticks(x)
    ax_bar.set_xticklabels(x_labels, fontweight="bold")
    ax_bar.set_ylabel("Free Energy (kcal/mol)")
    ax_bar.legend(loc="best", frameon=True, edgecolor="black", fancybox=False, fontsize=8.2)

    all_vals = gb_means + pb_means
    y_span = max(abs(min(all_vals)), abs(max(all_vals)), 10.0)
    ax_bar.set_ylim(min(all_vals) - y_span * 0.22, max(all_vals) + y_span * 0.25)

    for idx in range(len(x)):
        if not df_gb_en.empty:
            v = gb_means[idx]
            va = "bottom" if v >= 0 else "top"
            off = y_span * 0.03 if v >= 0 else -y_span * 0.03
            ax_bar.text(x[idx] - w/2, v + off, f"{v:.1f}", ha="center", va=va, fontsize=7.8, fontweight="bold")
        if not df_pb_en.empty:
            v = pb_means[idx]
            va = "bottom" if v >= 0 else "top"
            off = y_span * 0.03 if v >= 0 else -y_span * 0.03
            ax_bar.text(x[idx] + w/2, v + off, f"{v:.1f}", ha="center", va=va, fontsize=7.8, fontweight="bold")
else:
    ax_bar.text(0.5, 0.5, "No *_ENERGIES.csv Found", ha="center", va="center", fontsize=10)
    ax_bar.set_axis_off()

ax_bar.set_title("(b) MM/GBSA vs. MM/PBSA Component Breakdown", loc="left", pad=8)
ax_bar.grid(True, linestyle="--", linewidth=0.5, alpha=0.35, axis="y")

# ------------------------------------------------------------------------------
# PANEL (c): Frame-by-Frame ΔG_bind Convergence
# ------------------------------------------------------------------------------
df_conv = df_gb_en if not df_gb_en.empty else df_pb_en
conv_tag = "MM/GBSA" if not df_gb_en.empty else "MM/PBSA"

if not df_conv.empty and "TOTAL" in df_conv.columns:
    frames = df_conv["FRAME"].values if "FRAME" in df_conv.columns else np.arange(1, len(df_conv) + 1)
    tot_series = df_conv["TOTAL"].values

    ax_conv.plot(frames, tot_series, color="#bdbdbd", alpha=0.55, lw=0.8, label="Per-Frame ΔG")
    win_c = max(4, int(len(tot_series) * 0.06))
    ma_c = pd.Series(tot_series).rolling(window=win_c, min_periods=1).mean()
    cum_mean = np.cumsum(tot_series) / np.arange(1, len(tot_series) + 1)

    ax_conv.plot(frames, ma_c, color="#1b7837", lw=2.0, label="Rolling Mean")
    ax_conv.plot(frames, cum_mean, color="#762a83", lw=1.6, linestyle="--", label=f"Cumulative Mean ({tot_series.mean():.2f})")

    ax_conv.set_xlim(frames.min(), frames.max())
    ax_conv.set_xlabel("Analyzed Frame Index")
    ax_conv.set_ylabel(r"$\Delta G_{\mathrm{bind}}$ (kcal/mol)")
    ax_conv.legend(loc="best", frameon=True, edgecolor="black", fancybox=False, fontsize=8.0)
else:
    ax_conv.text(0.5, 0.5, "No Trajectory Energy Series Available", ha="center", va="center", fontsize=10)
    ax_conv.set_axis_off()

ax_conv.set_title(f"(c) {conv_tag} Binding Free Energy Convergence", loc="left", pad=8)
ax_conv.grid(True, linestyle="--", linewidth=0.5, alpha=0.35)

# ------------------------------------------------------------------------------
# PANEL (d): Top Per-Residue Energetic Hotspots
# ------------------------------------------------------------------------------
df_res = df_gb_decomp if not df_gb_decomp.empty else df_pb_decomp
res_tag = "MM/GBSA" if not df_gb_decomp.empty else "MM/PBSA"

if not df_res.empty:
    if "Is_Small_Mol" in df_res.columns:
        df_aa = df_res[~df_res["Is_Small_Mol"]].copy()
        if df_aa.empty:
            df_aa = df_res.copy()
    else:
        df_aa = df_res.copy()

    fav = df_aa[df_aa["Total_DeltaG_kcal"] <= -0.25].head(8)
    unfav = df_aa[df_aa["Total_DeltaG_kcal"] >= 0.25].tail(2)
    plot_res = pd.concat([fav, unfav]).drop_duplicates(subset=["Raw_ID"])
    plot_res = plot_res.sort_values(by="Total_DeltaG_kcal", ascending=True).reset_index(drop=True)

    if plot_res.empty:
        plot_res = df_aa.head(8)

    r_labels = list(plot_res["Label"])
    r_vals = plot_res["Total_DeltaG_kcal"].values
    r_errs = plot_res["SEM_kcal"].values if "SEM_kcal" in plot_res.columns else np.zeros_like(r_vals)
    r_colors = ["#2b83ba" if v < 0 else "#d7191c" for v in r_vals]

    y_p = np.arange(len(r_labels))
    ax_res.barh(
        y_p, r_vals, xerr=r_errs, color=r_colors,
        edgecolor="black", lw=0.8, height=0.62,
        error_kw={"ecolor": "#333333", "elinewidth": 1.0, "capsize": 2.5}
    )
    ax_res.axvline(0, color="black", lw=1.0)
    ax_res.set_yticks(y_p)
    ax_res.set_yticklabels(r_labels, fontsize=8.8, fontweight="bold")
    ax_res.invert_yaxis()

    r_span = max(abs(np.min(r_vals - r_errs)), abs(np.max(r_vals + r_errs)), 0.8)
    ax_res.set_xlim(min(np.min(r_vals - r_errs) - r_span * 0.25, -0.5), max(np.max(r_vals + r_errs) + r_span * 0.25, 0.5))

    off_r = r_span * 0.03
    for i, (v, e) in enumerate(zip(r_vals, r_errs)):
        if v < 0:
            ax_res.text(v - e - off_r, i, f"{v:.2f}", va="center", ha="right", fontsize=8.0, fontweight="bold")
        else:
            ax_res.text(v + e + off_r, i, f"+{v:.2f}", va="center", ha="left", fontsize=8.0, fontweight="bold")

    ax_res.set_xlabel(r"Residue Contribution $\Delta G_{\mathrm{res}} \pm \mathrm{SEM}$ (kcal/mol)")
else:
    ax_res.text(0.5, 0.5, "No Per-Residue Decomposition CSV Found", ha="center", va="center", fontsize=10)
    ax_res.set_axis_off()

ax_res.set_title(f"(d) Top {res_tag} Energetic Hotspots", loc="left", pad=8)
ax_res.grid(True, linestyle="--", linewidth=0.5, alpha=0.35, axis="x")

# ==============================================================================
# 4. Save Master Figure
# ==============================================================================
out_png = f"{prefix}_master_ppi_summary.png"
out_pdf = f"{prefix}_master_ppi_summary.pdf"
plt.savefig(out_png, dpi=600, bbox_inches="tight")
plt.savefig(out_pdf, bbox_inches="tight")
plt.close()

print(f"[OK] Saved Master Summary Figure: {out_png} & {out_pdf}\n")
