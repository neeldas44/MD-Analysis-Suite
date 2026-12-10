import glob
import os
import sys
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import mdtraj as md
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
})

def safe_df(records, default_cols):
    """Ensures DataFrame has default columns even when records are empty, avoiding KeyError on sort."""
    if not records:
        return pd.DataFrame(columns=default_cols)
    df = pd.DataFrame(records)
    for col in default_cols:
        if col not in df.columns:
            df[col] = []
    return df.sort_values(by="Occupancy (%)", ascending=False).reset_index(drop=True)

# ==============================================================================
# 1. Trajectory & Topology Verification
# ==============================================================================
traj_file = "md_noPBC.xtc"
top_file = None

for cand in ["protein_clean.pdb", "protein_clean.gro", "md.gro"]:
    if os.path.exists(cand):
        top_file = cand
        break

if not os.path.exists(traj_file) or top_file is None:
    print(f"Error: Trajectory '{traj_file}' or valid topology file not found.")
    sys.exit(1)

print(f"Loading trajectory: '{traj_file}' with topology: '{top_file}'...")
traj = md.load(traj_file, top=top_file)
top = traj.topology

n_frames = traj.n_frames
time_ns = traj.time / 1000.0 if np.nanmax(traj.time) > 1000.0 else traj.time

# ==============================================================================
# 2. Residue Identification & Ligand Isolation
# ==============================================================================
std_aa = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU",
    "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "ACE", "NME",
    "HSD", "HSE", "HSP", "HID", "HIE", "HIP", "CYX", "CYM", "ASH", "GLH", "LYN", "ARN"
}
std_water = {"SOL", "WAT", "HOH", "TIP3", "TIP4", "TIP5", "SPC", "SPCE"}
# Metal cofactors (ZN2, MG2, FE...) are not ligands: keep them out of ligand SASA/contacts.
std_ions = {"NA", "CL", "K", "POT", "SOD", "CLA", "CAL", "MG", "ZN", "CA", "CES", "BAR", "LIT", "RUB", "IOD", "BR",
            "ZN2", "MG2", "CA2", "FE", "FE2", "FE3", "CU", "CU1", "CU2", "MN", "MN2", "CO", "CO2", "NI", "NI2", "CD", "CD2"}

exclude_solv = std_water | std_ions

prot_atom_idx = [a.index for a in top.atoms if a.residue.name.upper() in std_aa]
lig_atom_idx = [a.index for a in top.atoms if a.residue.name.upper() not in std_aa and a.residue.name.upper() not in exclude_solv]

has_ligand = len(lig_atom_idx) > 0
lig_resname = top.atom(lig_atom_idx[0]).residue.name if has_ligand else None

# Slice out water/ions if present, but strictly keep protein + ligand
valid_atom_idx = sorted(prot_atom_idx + lig_atom_idx)
if len(valid_atom_idx) < traj.n_atoms:
    traj = traj.atom_slice(valid_atom_idx)
    top = traj.topology
    prot_atom_idx = [a.index for a in top.atoms if a.residue.name.upper() in std_aa]
    lig_atom_idx = [a.index for a in top.atoms if a.residue.name.upper() not in std_aa]

chains_dict = {}

if os.path.exists("protein_clean.pdb"):
    with open("protein_clean.pdb", "r") as f:
        seen_ca = {}
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                rname = line[17:20].strip().upper()
                if rname in std_aa:
                    ch = line[21].strip() or "A"
                    res_seq = int(line[22:26].strip())
                    seen_ca.setdefault(ch, []).append(res_seq)
        if seen_ca:
            curr_offset = 0
            for ch, r_list in seen_ca.items():
                count = len(r_list)
                chains_dict[ch] = (curr_offset, curr_offset + count)
                curr_offset += count

if not chains_dict:
    prot_residues = [r for r in top.residues if r.name.upper() in std_aa]
    res_nums = [r.resSeq for r in prot_residues]
    splits = [0]
    for i in range(1, len(res_nums)):
        if res_nums[i] <= res_nums[i - 1]:
            splits.append(i)
    splits.append(len(res_nums))

    if len(splits) > 2:
        for s_idx in range(len(splits) - 1):
            chains_dict[chr(65 + s_idx)] = (splits[s_idx], splits[s_idx + 1])
    else:
        chains_dict["A"] = (0, len(prot_residues))

num_chains = len(chains_dict)
NAMES_MAP = {1: "MONOMER", 2: "DIMER", 3: "TRIMER", 4: "TETRAMER"}
sys_name = NAMES_MAP.get(num_chains, f"{num_chains}-MER")

print("\n" + "=" * 70)
print(f" CONTACT SYSTEM DETECTED: {sys_name} {'+ LIGAND (' + lig_resname + ')' if has_ligand else '(APO)'}")
print(f" Trajectory: {n_frames} frames | Protein Atoms: {len(prot_atom_idx)} | Ligand Atoms: {len(lig_atom_idx)}")
for ch, (start, end) in chains_dict.items():
    print(f"   • Chain {ch}: Residues {start + 1} to {end} ({end - start} residues)")
print("=" * 70 + "\n")

def get_atom_entity(atom_idx):
    res = top.atom(atom_idx).residue
    if res.name.upper() not in std_aa:
        return "LIG", f"{res.name}:{res.resSeq}"
    for ch, (start, end) in chains_dict.items():
        if start <= res.index < end:
            return ch, f"{res.name}{res.resSeq}({ch})"
    return "A", f"{res.name}{res.resSeq}(A)"

# ==============================================================================
# 3. Hydrogen Bonds (Baker-Hubbard Criterion)
# ==============================================================================
print("Evaluating Hydrogen Bonds across trajectory...")
inter_chain_hb = {}
ligand_prot_hb = {}
intra_chain_hb = {}

for f_idx in range(n_frames):
    frame_hb = md.baker_hubbard(traj[f_idx], periodic=False)
    seen_inter = set()
    seen_lig = set()
    seen_intra = set()

    for d_idx, h_idx, a_idx in frame_hb:
        d_ent, d_tag = get_atom_entity(d_idx)
        a_ent, a_tag = get_atom_entity(a_idx)

        pair_label = f"{d_tag}-{a_tag}"

        if d_ent == "LIG" or a_ent == "LIG":
            if d_ent != a_ent:
                seen_lig.add(pair_label)
        elif d_ent != a_ent:
            seen_inter.add(pair_label)
        else:
            d_res_idx = top.atom(d_idx).residue.index
            a_res_idx = top.atom(a_idx).residue.index
            if abs(d_res_idx - a_res_idx) >= 3:
                seen_intra.add(pair_label)

    for p in seen_inter:
        inter_chain_hb[p] = inter_chain_hb.get(p, 0) + 1
    for p in seen_lig:
        ligand_prot_hb[p] = ligand_prot_hb.get(p, 0) + 1
    for p in seen_intra:
        intra_chain_hb[p] = intra_chain_hb.get(p, 0) + 1

hb_cols = ["Pair", "Type", "Frames", "Occupancy (%)"]
df_inter_hb = safe_df([
    {"Pair": k, "Type": "Inter-Chain", "Frames": v, "Occupancy (%)": (v / n_frames) * 100.0}
    for k, v in inter_chain_hb.items()
], hb_cols)

df_lig_hb = safe_df([
    {"Pair": k, "Type": "Protein-Ligand", "Frames": v, "Occupancy (%)": (v / n_frames) * 100.0}
    for k, v in ligand_prot_hb.items()
], hb_cols)

df_intra_hb = safe_df([
    {"Pair": k, "Type": "Intra-Chain", "Frames": v, "Occupancy (%)": (v / n_frames) * 100.0}
    for k, v in intra_chain_hb.items()
], hb_cols)

# Save H-bond CSVs
df_intra_hb.to_csv(f"{sys_name.lower()}_intra_hbonds.csv", index=False)
if num_chains > 1:
    df_inter_hb.to_csv(f"{sys_name.lower()}_inter_hbonds.csv", index=False)
if has_ligand:
    df_lig_hb.to_csv(f"{sys_name.lower()}_ligand_hbonds.csv", index=False)

# ==============================================================================
# 4. Salt Bridges (< 4.0 Å Criterion)
# ==============================================================================
print("Evaluating Salt Bridges (< 4.0 Å)...")
pos_atoms = [a.index for a in top.atoms if a.residue.name.upper() in ["ARG", "LYS"] and a.name in ["CZ", "NZ"]]
neg_atoms = [a.index for a in top.atoms if a.residue.name.upper() in ["ASP", "GLU"] and a.name in ["CG", "CD"]]

sb_inter_records = []
sb_intra_records = []

if pos_atoms and neg_atoms:
    sb_pairs = np.array([[p, n] for p in pos_atoms for n in neg_atoms])
    sb_dists = md.compute_distances(traj, sb_pairs) * 10.0  # Å

    for idx, (p_idx, n_idx) in enumerate(sb_pairs):
        occ = (np.sum(sb_dists[:, idx] < 4.0) / n_frames) * 100.0
        if occ >= 1.0:
            p_ent, p_tag = get_atom_entity(p_idx)
            n_ent, n_tag = get_atom_entity(n_idx)

            rec = {
                "Pair": f"{p_tag}-{n_tag}",
                "Mean_Dist_A": float(np.mean(sb_dists[:, idx])),
                "Occupancy (%)": occ
            }
            if p_ent != n_ent:
                sb_inter_records.append(rec)
            else:
                p_r_idx = top.atom(p_idx).residue.index
                n_r_idx = top.atom(n_idx).residue.index
                if abs(p_r_idx - n_r_idx) >= 3:
                    sb_intra_records.append(rec)

sb_cols = ["Pair", "Mean_Dist_A", "Occupancy (%)"]
df_inter_sb = safe_df(sb_inter_records, sb_cols)
df_intra_sb = safe_df(sb_intra_records, sb_cols)

df_intra_sb.to_csv(f"{sys_name.lower()}_intra_salt_bridges.csv", index=False)
if num_chains > 1:
    df_inter_sb.to_csv(f"{sys_name.lower()}_inter_salt_bridges.csv", index=False)

# ==============================================================================
# 5. Hydrophobic Contacts (< 4.5 Å Criterion)
# ==============================================================================
print("Evaluating Hydrophobic Contacts (< 4.5 Å)...")
hydro_names = {"LEU", "VAL", "ILE", "PHE", "MET", "TRP", "ALA", "PRO"}
h_prot_atoms = [a.index for a in top.atoms if a.residue.name.upper() in hydro_names and a.element.symbol == "C" and a.name not in ["C", "CA"]]
h_lig_atoms = [a.index for a in top.atoms if a.residue.name.upper() not in std_aa and a.element.symbol == "C"]

h_inter_dict = {}
h_lig_dict = {}
h_intra_dict = {}

# A) Protein-Protein Hydrophobic contacts
if len(h_prot_atoms) > 1:
    h_pairs = []
    for i in range(len(h_prot_atoms)):
        for j in range(i + 1, len(h_prot_atoms)):
            e1, _ = get_atom_entity(h_prot_atoms[i])
            e2, _ = get_atom_entity(h_prot_atoms[j])
            r1_idx = top.atom(h_prot_atoms[i]).residue.index
            r2_idx = top.atom(h_prot_atoms[j]).residue.index
            if e1 != e2 or abs(r1_idx - r2_idx) >= 3:
                h_pairs.append((h_prot_atoms[i], h_prot_atoms[j], e1 != e2))

    if h_pairs:
        h_arr = np.array([[p[0], p[1]] for p in h_pairs])
        h_dists = md.compute_distances(traj, h_arr) * 10.0  # Å

        for idx, (a1, a2, is_inter) in enumerate(h_pairs):
            occ = (np.sum(h_dists[:, idx] < 4.5) / n_frames) * 100.0
            if occ >= 5.0:
                _, t1 = get_atom_entity(a1)
                _, t2 = get_atom_entity(a2)
                key = f"{t1}-{t2}"
                if is_inter:
                    h_inter_dict[key] = max(h_inter_dict.get(key, 0.0), occ)
                else:
                    h_intra_dict[key] = max(h_intra_dict.get(key, 0.0), occ)

# B) Protein-Ligand Hydrophobic contacts
if has_ligand and len(h_prot_atoms) > 0 and len(h_lig_atoms) > 0:
    lig_h_pairs = np.array([[p, l] for p in h_prot_atoms for l in h_lig_atoms])
    lig_h_dists = md.compute_distances(traj, lig_h_pairs) * 10.0  # Å

    for idx, (p_atom, l_atom) in enumerate(lig_h_pairs):
        occ = (np.sum(lig_h_dists[:, idx] < 4.5) / n_frames) * 100.0
        if occ >= 5.0:
            _, p_tag = get_atom_entity(p_atom)
            _, l_tag = get_atom_entity(l_atom)
            key = f"{p_tag}-{l_tag}"
            h_lig_dict[key] = max(h_lig_dict.get(key, 0.0), occ)

h_cols = ["Pair", "Occupancy (%)"]
df_inter_h = safe_df([{"Pair": k, "Occupancy (%)": v} for k, v in h_inter_dict.items()], h_cols)
df_lig_h = safe_df([{"Pair": k, "Occupancy (%)": v} for k, v in h_lig_dict.items()], h_cols)
df_intra_h = safe_df([{"Pair": k, "Occupancy (%)": v} for k, v in h_intra_dict.items()], h_cols)

df_intra_h.to_csv(f"{sys_name.lower()}_intra_hydrophobic_contacts.csv", index=False)
if num_chains > 1:
    df_inter_h.to_csv(f"{sys_name.lower()}_inter_hydrophobic_contacts.csv", index=False)
if has_ligand:
    df_lig_h.to_csv(f"{sys_name.lower()}_ligand_hydrophobic_contacts.csv", index=False)

# ==============================================================================
# 6. GRAPH 1: Polar Contacts (H-Bonds & Salt Bridges)
# ==============================================================================
if num_chains > 1 and has_ligand:
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(19.0, 5.0), dpi=300)
    panels = [
        (ax1, df_inter_hb.head(8), df_inter_sb.head(4), "(a) Inter-Chain Polar Contacts"),
        (ax2, df_lig_hb.head(8), pd.DataFrame(columns=sb_cols), f"(b) Receptor–{lig_resname} H-Bonds"),
        (ax3, df_intra_hb.head(8), df_intra_sb.head(4), "(c) Intra-Chain Polar Contacts")
    ]
elif num_chains > 1:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.0), dpi=300)
    panels = [
        (ax1, df_inter_hb.head(8), df_inter_sb.head(4), "(a) Inter-Chain Polar Contacts"),
        (ax2, df_intra_hb.head(8), df_intra_sb.head(4), "(b) Intra-Chain Polar Contacts")
    ]
elif has_ligand:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.0), dpi=300)
    panels = [
        (ax1, df_lig_hb.head(8), pd.DataFrame(columns=sb_cols), f"(a) Receptor–{lig_resname} H-Bonds"),
        (ax2, df_intra_hb.head(8), df_intra_sb.head(4), "(b) Intra-Monomer Polar Contacts")
    ]
else:
    fig, ax1 = plt.subplots(figsize=(7.5, 5.0), dpi=300)
    panels = [(ax1, df_intra_hb.head(10), df_intra_sb.head(5), "(a) Intra-Monomer Polar Contacts")]

for ax, hb_sub, sb_sub, title in panels:
    labels = []
    values = []
    colors = []

    if not hb_sub.empty:
        for _, r in hb_sub.iterrows():
            labels.append(r["Pair"])
            values.append(r["Occupancy (%)"])
            colors.append("#2c7bb6")

    if not sb_sub.empty:
        for _, r in sb_sub.iterrows():
            labels.append(f"SB: {r['Pair']}")
            values.append(r["Occupancy (%)"])
            colors.append("#d7191c")

    y_pos = np.arange(len(labels))
    if len(labels) > 0:
        ax.barh(y_pos, values, color=colors, edgecolor="black", linewidth=0.8, height=0.65)
        ax.set_yticks(y_pos)
        ax.set_yticklabels(labels, fontsize=9.2, fontweight="bold")
        ax.invert_yaxis()
        ax.set_xlim(0, max(100.0, max(values) * 1.15 if values else 100.0))
        for i, v in enumerate(values):
            ax.text(v + 1.5, i, f"{v:.1f}%", va="center", fontsize=8.2, fontweight="bold")
    else:
        ax.text(0.5, 0.5, "No persistent interactions detected", ha="center", va="center", transform=ax.transAxes)

    ax.set_xlabel("Occupancy (%)", fontweight="bold")
    ax.set_title(title, loc="left", pad=10)
    ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.4, axis="x")

plt.tight_layout()
plt.savefig("plot_nonMM_hbond_saltbridge.png", dpi=300, bbox_inches="tight")
plt.savefig("plot_nonMM_hbond_saltbridge.pdf", bbox_inches="tight")
plt.close()
print("Saved: plot_nonMM_hbond_saltbridge.png & .pdf")

# ==============================================================================
# 7. GRAPH 2: Hydrophobic Contacts (< 4.5 Å)
# ==============================================================================
if num_chains > 1 and has_ligand:
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(19.0, 5.0), dpi=300)
    h_panels = [
        (ax1, df_inter_h.head(10), "(a) Inter-Chain Hydrophobic Contacts", "#e66101"),
        (ax2, df_lig_h.head(10), f"(b) Receptor–{lig_resname} Hydrophobic Contacts", "#2b83ba"),
        (ax3, df_intra_h.head(10), "(c) Intra-Chain Hydrophobic Contacts", "#5e3c99")
    ]
elif num_chains > 1:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.0), dpi=300)
    h_panels = [
        (ax1, df_inter_h.head(10), "(a) Inter-Chain Hydrophobic Contacts", "#e66101"),
        (ax2, df_intra_h.head(10), "(b) Intra-Chain Hydrophobic Contacts", "#5e3c99")
    ]
elif has_ligand:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.0), dpi=300)
    h_panels = [
        (ax1, df_lig_h.head(10), f"(a) Receptor–{lig_resname} Hydrophobic Contacts", "#2b83ba"),
        (ax2, df_intra_h.head(10), "(b) Intra-Monomer Hydrophobic Packing", "#5e3c99")
    ]
else:
    fig, ax1 = plt.subplots(figsize=(7.5, 5.0), dpi=300)
    h_panels = [(ax1, df_intra_h.head(10), "(a) Intra-Monomer Hydrophobic Packing", "#5e3c99")]

for ax, h_sub, title, bar_col in h_panels:
    labels = list(h_sub["Pair"]) if not h_sub.empty else []
    values = list(h_sub["Occupancy (%)"]) if not h_sub.empty else []
    y_pos = np.arange(len(labels))

    if len(labels) > 0:
        ax.barh(y_pos, values, color=bar_col, edgecolor="black", linewidth=0.8, height=0.65)
        ax.set_yticks(y_pos)
        ax.set_yticklabels(labels, fontsize=9.2, fontweight="bold")
        ax.invert_yaxis()
        ax.set_xlim(0, max(100.0, max(values) * 1.15 if values else 100.0))
        for i, v in enumerate(values):
            ax.text(v + 1.5, i, f"{v:.1f}%", va="center", fontsize=8.2, fontweight="bold")
    else:
        ax.text(0.5, 0.5, "No persistent hydrophobic contacts detected", ha="center", va="center", transform=ax.transAxes)

    ax.set_xlabel("Contact Occupancy (%)", fontweight="bold")
    ax.set_title(title, loc="left", pad=10)
    ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.4, axis="x")

plt.tight_layout()
plt.savefig("plot_nonMM_hydrophobic_contacts.png", dpi=300, bbox_inches="tight")
plt.savefig("plot_nonMM_hydrophobic_contacts.pdf", bbox_inches="tight")
plt.close()
print("Saved: plot_nonMM_hydrophobic_contacts.png & .pdf")

# ==============================================================================
# 8. Summary Callout Card
# ==============================================================================
card_lines = ["Top Interface Contacts:"]

if has_ligand:
    primary_hb = df_lig_hb if (num_chains == 1 or df_inter_hb.empty) else df_inter_hb
    primary_sb = df_inter_sb
else:
    primary_hb = df_inter_hb if num_chains > 1 else df_intra_hb
    primary_sb = df_inter_sb if num_chains > 1 else df_intra_sb

if not primary_hb.empty:
    for _, r in primary_hb.head(3).iterrows():
        card_lines.append(f"• {r['Pair']}: {r['Occupancy (%)']:.1f}%")

if not primary_sb.empty:
    top_sb = primary_sb.iloc[0]
    card_lines.append(f"• SB: {top_sb['Pair']} ({top_sb['Occupancy (%)']:.1f}%)")
elif len(primary_hb) >= 4:
    r4 = primary_hb.iloc[3]
    card_lines.append(f"• {r4['Pair']}: {r4['Occupancy (%)']:.1f}%")

if len(card_lines) == 1:
    card_lines.append("• No persistent polar contacts")

fig_card, ax_card = plt.subplots(figsize=(4.2, 2.2), dpi=300)
ax_card.axis("off")

box = patches.FancyBboxPatch(
    (0.04, 0.08), 0.92, 0.84,
    boxstyle="round,pad=0.03,rounding_size=0.08",
    facecolor="white",
    edgecolor="#666666",
    linewidth=2.0,
    transform=ax_card.transAxes
)
ax_card.add_patch(box)

text_content = "\n".join(card_lines)
ax_card.text(
    0.08, 0.50, text_content,
    fontsize=10.5,
    color="black",
    fontfamily="sans-serif",
    verticalalignment="center",
    horizontalalignment="left",
    transform=ax_card.transAxes,
    linespacing=1.35
)

plt.tight_layout()
plt.savefig("plot_nonMM_top_pairs_card.png", dpi=300, bbox_inches="tight", transparent=False)
plt.savefig("plot_nonMM_top_pairs_card.pdf", bbox_inches="tight")
plt.close()
print("Saved: plot_nonMM_top_pairs_card.png & .pdf")

print("\n" + "=" * 70)
print(f"Non-MM Contact Analysis Completed for {sys_name}!")
print("=" * 70)