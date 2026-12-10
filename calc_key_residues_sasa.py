import os
import re
import sys
import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np
import pandas as pd


# mdtraj's SASA C code holds the GIL for the whole call (freezing the GUI) and has an OpenMP race (shared loop
# index in sasa.cpp) that randomly corrupts whole frames. Small chunks keep the GUI live; each chunk runs twice and
# frames that disagree are recomputed alone (a single frame runs on one thread, so it cannot race).
def shrake_rupley_chunked(traj, chunk=25, **kw):
    parts = []
    for i in range(0, traj.n_frames, chunk):
        sub = traj[i:i + chunk]
        a, b = md.shrake_rupley(sub, **kw), md.shrake_rupley(sub, **kw)
        for k in np.nonzero((a != b).any(axis=1))[0]:
            a[k] = md.shrake_rupley(sub[int(k)], **kw)[0]
        parts.append(a)
    return np.concatenate(parts)

# ==============================================================================
# Publication Styling
# ==============================================================================
plt.rcParams.update({
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.family": "sans-serif",
    "axes.linewidth": 1.2,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.size": 5,
    "ytick.major.size": 5,
    "xtick.major.width": 1.2,
    "ytick.major.width": 1.2,
})

# ==============================================================================
# Helper Function: Parse Flexible Residue Input
# ==============================================================================
def parse_residue_input(user_input):
    """
    Parses strings like: '28, 30, 62, 66', '28 30 62', '24-28, 62'
    Returns a sorted list of unique integer residue numbers.
    """
    if not user_input or not user_input.strip():
        return []

    tokens = re.split(r"[,\s]+", user_input.strip())
    residues = set()
    for tok in tokens:
        if not tok:
            continue
        if "-" in tok:
            parts = tok.split("-")
            if len(parts) == 2 and parts[0].isdigit() and parts[1].isdigit():
                start, end = int(parts[0]), int(parts[1])
                residues.update(range(min(start, end), max(start, end) + 1))
        elif tok.isdigit():
            residues.add(int(tok))
        else:
            m = re.search(r"(\d+)", tok)
            if m:
                residues.add(int(m.group(1)))
    return sorted(list(residues))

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

time_ns = traj.time / 1000.0 if np.nanmax(traj.time) > 1000.0 else traj.time
n_frames = traj.n_frames

# ==============================================================================
# 2. Separate Protein Subunits and Small-Molecule Ligands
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

exclude_solv_ions = std_water | std_ions

prot_atom_idx = [
    atom.index for atom in traj.topology.atoms
    if atom.residue.name.upper() in std_aa
]

lig_atom_idx = [
    atom.index for atom in traj.topology.atoms
    if atom.residue.name.upper() not in std_aa and atom.residue.name.upper() not in exclude_solv_ions
]

has_ligand = len(lig_atom_idx) > 0
lig_resname = traj.topology.atom(lig_atom_idx[0]).residue.name if has_ligand else None

# Build genuine protein chain registry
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
                chains_dict[ch] = {
                    "start_idx": curr_offset,
                    "end_idx": curr_offset + count,
                    "count": count,
                    "res_seqs": r_list,
                }
                curr_offset += count

if not chains_dict:
    traj_prot_only = traj.atom_slice(prot_atom_idx)
    n_prot_res = traj_prot_only.topology.n_residues
    res_nums = [r.resSeq for r in traj_prot_only.topology.residues]
    splits = [0]
    for i in range(1, len(res_nums)):
        if res_nums[i] <= res_nums[i - 1]:
            splits.append(i)
    splits.append(len(res_nums))

    if len(splits) > 2:
        for s_idx in range(len(splits) - 1):
            ch_name = chr(65 + s_idx)
            s_start = splits[s_idx]
            s_end = splits[s_idx + 1]
            chains_dict[ch_name] = {
                "start_idx": s_start,
                "end_idx": s_end,
                "count": s_end - s_start,
                "res_seqs": res_nums[s_start:s_end],
            }
    else:
        chains_dict["A"] = {
            "start_idx": 0,
            "end_idx": n_prot_res,
            "count": n_prot_res,
            "res_seqs": res_nums,
        }

num_chains = len(chains_dict)
NAMES_MAP = {1: "MONOMER", 2: "DIMER", 3: "TRIMER", 4: "TETRAMER"}
sys_name = NAMES_MAP.get(num_chains, f"{num_chains}-MER")

print("\n" + "=" * 70)
print(f" SYSTEM DETECTED: {sys_name} {'+ LIGAND (' + lig_resname + ')' if has_ligand else '(APO)'}")
print(f" Structure: {n_frames} frames, {len(prot_atom_idx)} protein atoms, {traj.n_atoms} total atoms")
for ch, info in chains_dict.items():
    print(f"   • Chain {ch}: {info['count']} residues (Range: {min(info['res_seqs'])} - {max(info['res_seqs'])})")
print("=" * 70)

# ==============================================================================
# 3. Residue Target Selection (CLI Argument, Prompt, or Functional Interface)
# ==============================================================================
user_targets = {}
cli_input = " ".join(sys.argv[1:]) if len(sys.argv) > 1 else ""

if cli_input:
    parsed_cli = parse_residue_input(cli_input)
    for ch in chains_dict:
        user_targets[ch] = parsed_cli
else:
    print("\n>>> Enter residue numbers to analyze (e.g. '37, 38, 58, 62, 99, 103, 117, 118').")
    print(">>> Press [Enter] without typing to use default interface hotspots.\n")

    for ch, info in chains_dict.items():
        prompt = f"Enter residues for Chain {ch} [{min(info['res_seqs'])}-{max(info['res_seqs'])}]: "
        try:
            raw_in = input(prompt)
        except EOFError:
            raw_in = ""
        parsed = parse_residue_input(raw_in)
        if parsed:
            user_targets[ch] = parsed

# Default target list (SufT homodimer & active site cluster)
if sum(len(v) for v in user_targets.values()) == 0:
    default_hotspots = [37, 38, 58, 62, 99, 103, 117, 118]
    print(f"\n[INFO] No manual residues entered. Using auto-detected interface/pocket residues: {default_hotspots}")
    for ch in chains_dict:
        # Filter to residues within chain boundaries
        valid_res = [r for r in default_hotspots if min(chains_dict[ch]["res_seqs"]) <= r <= max(chains_dict[ch]["res_seqs"])]
        if valid_res:
            user_targets[ch] = valid_res

total_queried = sum(len(v) for v in user_targets.values())
if total_queried == 0:
    print("\nNo valid residues selected. Exiting.")
    sys.exit(0)

# ==============================================================================
# 4. SASA Computation (Complex, Isolated Receptor, and Subunits)
# ==============================================================================
print("\nComputing Shrake-Rupley per-residue SASA (probe = 1.4 Å)...")

# 1. Total Bound Complex (All protein chains + ligand)
traj_prot = traj.atom_slice(prot_atom_idx)
sasa_complex_all = shrake_rupley_chunked(traj, probe_radius=0.14, mode="residue") * 100.0  # Å²

# Slice only protein residue SASA in the bound state
prot_res_indices = [r.index for r in traj.topology.residues if r.name.upper() in std_aa]
sasa_bound_protein_res = sasa_complex_all[:, prot_res_indices]

# 2. Isolated Protein Receptor (Without Ligand, all protein chains together)
sasa_receptor_no_lig_res = shrake_rupley_chunked(traj_prot, probe_radius=0.14, mode="residue") * 100.0

# 3. Isolated Individual Protein Chains (For inter-chain burial)
isolated_chain_sasa = {}
if num_chains > 1:
    for ch, info in chains_dict.items():
        ch_atom_indices = traj_prot.topology.select(f"resid >= {info['start_idx']} and resid < {info['end_idx']}")
        traj_ch = traj_prot.atom_slice(ch_atom_indices)
        sasa_ch = shrake_rupley_chunked(traj_ch, probe_radius=0.14, mode="residue") * 100.0
        isolated_chain_sasa[ch] = sasa_ch

# ==============================================================================
# 5. Extract Metrics & Output Tables
# ==============================================================================
ts_data = {"Time_ns": time_ns}
summary_rows = []
plot_labels = []
plot_exposed = []
plot_buried = []

for ch, target_nums in user_targets.items():
    info = chains_dict[ch]
    ch_offset = info["start_idx"]
    res_seqs = info["res_seqs"]

    for r_num in target_nums:
        local_idx = None
        if r_num in res_seqs:
            local_idx = res_seqs.index(r_num)
        elif 1 <= r_num <= info["count"]:
            local_idx = r_num - 1

        if local_idx is None or local_idx >= info["count"]:
            continue

        global_prot_res_idx = ch_offset + local_idx
        res_obj = traj_prot.topology.residue(global_prot_res_idx)
        res_label = f"{res_obj.name}{r_num}({ch})"

        bound_sasa = sasa_bound_protein_res[:, global_prot_res_idx]
        rec_sasa = sasa_receptor_no_lig_res[:, global_prot_res_idx]

        m_bound = float(np.mean(bound_sasa))

        # Multi-chain oligomer handling
        if num_chains > 1:
            iso_ch_sasa = isolated_chain_sasa[ch][:, local_idx]
            delta_interchain = iso_ch_sasa - rec_sasa
            delta_total_burial = iso_ch_sasa - bound_sasa

            ts_data[f"{res_label}_Isolated_SASA"] = iso_ch_sasa
            ts_data[f"{res_label}_Bound_SASA"] = bound_sasa
            ts_data[f"{res_label}_Interchain_Burial"] = delta_interchain

            m_iso = float(np.mean(iso_ch_sasa))
            m_bur = float(np.mean(delta_total_burial))
            pct = (m_bur / m_iso * 100.0) if m_iso > 0 else 0.0

            row_data = {
                "Residue [Chain]": res_label,
                "Isolated SASA (Å²)": f"{m_iso:.2f} ± {np.std(iso_ch_sasa):.2f}",
                "Bound SASA (Å²)": f"{m_bound:.2f} ± {np.std(bound_sasa):.2f}",
                "Buried ΔSASA (Å²)": f"{m_bur:.2f} ± {np.std(delta_total_burial):.2f}",
                "Burial (%)": f"{pct:.1f}%",
            }

            if has_ligand:
                delta_lig_pocket = rec_sasa - bound_sasa
                ts_data[f"{res_label}_Ligand_Pocket_Burial"] = delta_lig_pocket
                m_lig_pock = float(np.mean(delta_lig_pocket))
                row_data["Ligand Burial (Å²)"] = f"{m_lig_pock:.2f} ± {np.std(delta_lig_pocket):.2f}"

            summary_rows.append(row_data)
            plot_labels.append(res_label)
            plot_exposed.append(m_bound)
            plot_buried.append(max(0.0, m_bur))

        # Monomer + Ligand handling
        elif has_ligand:
            delta_lig = rec_sasa - bound_sasa
            ts_data[f"{res_label}_Apo_SASA"] = rec_sasa
            ts_data[f"{res_label}_Bound_SASA"] = bound_sasa
            ts_data[f"{res_label}_Ligand_Buried_Area"] = delta_lig

            m_apo = float(np.mean(rec_sasa))
            m_bur = float(np.mean(delta_lig))
            pct = (m_bur / m_apo * 100.0) if m_apo > 0 else 0.0

            summary_rows.append({
                "Residue": res_label,
                "Apo SASA (Å²)": f"{m_apo:.2f} ± {np.std(rec_sasa):.2f}",
                "Bound SASA (Å²)": f"{m_bound:.2f} ± {np.std(bound_sasa):.2f}",
                "Buried by Ligand (Å²)": f"{m_bur:.2f} ± {np.std(delta_lig):.2f}",
                "Burial (%)": f"{pct:.1f}%",
            })
            plot_labels.append(res_label)
            plot_exposed.append(m_bound)
            plot_buried.append(max(0.0, m_bur))

        # Pure Monomer Apo handling
        else:
            ts_data[f"{res_label}_SASA"] = bound_sasa
            summary_rows.append({
                "Residue": res_label,
                "Mean SASA (Å²)": f"{m_bound:.2f} ± {np.std(bound_sasa):.2f}",
                "Min (Å²)": f"{np.min(bound_sasa):.2f}",
                "Max (Å²)": f"{np.max(bound_sasa):.2f}",
            })
            plot_labels.append(res_label)
            plot_exposed.append(m_bound)
            plot_buried.append(0.0)

# Save Timeseries CSV
df_ts = pd.DataFrame(ts_data)
out_csv = f"{sys_name.lower()}_selected_residues_sasa_timeseries.csv"
df_ts.to_csv(out_csv, index=False)

# Display Summary
df_summary = pd.DataFrame(summary_rows)
print("\n" + "=" * 100)
print(f"{sys_name} SELECTED RESIDUE ACCESSIBILITY & BURIAL SUMMARY")
print("=" * 100)
print(df_summary.to_string(index=False))
print("=" * 100)
print(f"\nSaved time-series data to: {out_csv}")

# ==============================================================================
# 6. Publication Visualization (Bar Plot)
# ==============================================================================
if plot_labels:
    fig, ax = plt.subplots(figsize=(max(8.0, len(plot_labels) * 0.8), 5.0), dpi=300)
    x = np.arange(len(plot_labels))
    width = 0.45

    if any(b > 0 for b in plot_buried):
        ax.bar(x - width / 2, plot_exposed, width, label="Solvent Exposed Area",
               color="#2c7bb6", edgecolor="black", linewidth=0.8)
        ax.bar(x + width / 2, plot_buried, width, label="Buried Interface Area (ΔSASA)",
               color="#d7191c", edgecolor="black", linewidth=0.8)
    else:
        ax.bar(x, plot_exposed, width, label="Solvent Accessible Area",
               color="#2c7bb6", edgecolor="black", linewidth=0.8)

    ax.set_xticks(x)
    ax.set_xticklabels(plot_labels, fontsize=9.5, fontweight="bold", rotation=30, ha="right")
    ax.set_ylabel(r"Surface Area ($\AA^2$)", fontsize=11, fontweight="bold")
    ax.set_title(f"Target Residue Accessibility & Burial Profile ({sys_name})", fontsize=12, fontweight="bold", loc="left")
    ax.set_ylim(0, max(max(plot_exposed + plot_buried) * 1.25, 50.0))
    ax.legend(loc="upper right", frameon=True, edgecolor="black", framealpha=0.92)
    ax.grid(axis="y", linestyle=":", alpha=0.6)

    plt.tight_layout()
    plt.savefig("plot_selected_residues_sasa.png", dpi=300, bbox_inches="tight")
    plt.savefig("plot_selected_residues_sasa.pdf", bbox_inches="tight")
    plt.close()
    print("Saved publication plots: plot_selected_residues_sasa.png & .pdf")