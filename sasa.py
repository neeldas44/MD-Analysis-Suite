import glob
import os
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
    "axes.linewidth": 1.1,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.size": 5,
    "ytick.major.size": 5,
    "xtick.major.width": 1.2,
    "ytick.major.width": 1.2,
})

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
window = max(5, int(len(time_ns) * 0.03))

# ==============================================================================
# 2. Robust Residue Identification & Ligand Isolation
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

# Discover genuine protein chains from PDB or coordinate resets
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
            chains_dict[ch_name] = (splits[s_idx], splits[s_idx + 1])
    else:
        chains_dict["A"] = (0, n_prot_res)

num_chains = len(chains_dict)
NAMES_MAP = {1: "MONOMER", 2: "DIMER", 3: "TRIMER", 4: "TETRAMER"}
sys_name = NAMES_MAP.get(num_chains, f"{num_chains}-MER")

print("\n" + "=" * 70)
print(f" SASA SYSTEM DETECTED: {sys_name} {'+ LIGAND (' + lig_resname + ')' if has_ligand else '(APO)'}")
print(f" Frames: {n_frames} | Total Atoms: {traj.n_atoms} | Protein Atoms: {len(prot_atom_idx)}")
if has_ligand:
    print(f" Ligand: '{lig_resname}' ({len(lig_atom_idx)} atoms)")
for ch, (start, end) in chains_dict.items():
    print(f"   • Chain {ch}: Residues {start + 1} to {end} ({end - start} residues)")
print("=" * 70 + "\n")

# Hydrophobic residue mask
hydrophobic_res = {"LEU", "VAL", "ILE", "PHE", "MET", "TRP", "PRO", "ALA"}
traj_prot = traj.atom_slice(prot_atom_idx)
is_hp_res = np.array([r.name.upper() in hydrophobic_res for r in traj_prot.topology.residues])

print("Computing Shrake-Rupley SASA (probe radius = 1.4 Å)...")
# 1. System bound SASA
sasa_all_atoms = shrake_rupley_chunked(traj, probe_radius=0.14, mode="atom") * 100.0
sasa_bound_protein = np.sum(sasa_all_atoms[:, prot_atom_idx], axis=1)

# 2. Isolated Protein SASA
sasa_prot_res_isolated = shrake_rupley_chunked(traj_prot, probe_radius=0.14, mode="residue") * 100.0
sasa_prot_total_isolated = np.sum(sasa_prot_res_isolated, axis=1)

# 3. Ligand SASA
if has_ligand:
    traj_lig = traj.atom_slice(lig_atom_idx)
    sasa_lig_isolated = np.sum(shrake_rupley_chunked(traj_lig, probe_radius=0.14, mode="atom") * 100.0, axis=1)
    sasa_lig_bound = np.sum(sasa_all_atoms[:, lig_atom_idx], axis=1)
    delta_sasa_ligand = sasa_lig_isolated - sasa_lig_bound

# ==============================================================================
# CASE 1: MONOMER (APO)
# ==============================================================================
if num_chains == 1 and not has_ligand:
    sasa_hp = np.sum(sasa_prot_res_isolated[:, is_hp_res], axis=1)
    sasa_polar = np.sum(sasa_prot_res_isolated[:, ~is_hp_res], axis=1)

    df_ts = pd.DataFrame({
        "Time_ns": time_ns,
        "SASA_Total_A2": sasa_prot_total_isolated,
        "SASA_Hydrophobic_A2": sasa_hp,
        "SASA_Polar_A2": sasa_polar,
    })
    df_ts.to_csv("monomer_sasa_timeseries.csv", index=False)

    mean_tot, std_tot = float(np.mean(sasa_prot_total_isolated)), float(np.std(sasa_prot_total_isolated))
    mean_hp = float(np.mean(sasa_hp))
    mean_pol = float(np.mean(sasa_polar))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.2), dpi=300)

    # Panel A
    ax1.plot(time_ns, sasa_prot_total_isolated, color="#2c7bb6", alpha=0.35, lw=0.8)
    ma_total = pd.Series(sasa_prot_total_isolated).rolling(window=window, min_periods=1).mean()
    ax1.plot(time_ns, ma_total, color="#2c7bb6", lw=2.2, label=rf"Mean: {mean_tot:.1f} ± {std_tot:.1f} $\AA^2$")
    ax1.set_xlabel("Simulation Time (ns)", fontsize=11, fontweight="bold")
    ax1.set_ylabel(r"Solvent Accessible Surface Area ($\AA^2$)", fontsize=11, fontweight="bold")
    ax1.set_title("A) Monomer Total Solvent Accessibility", fontsize=12, fontweight="bold", loc="left")
    ax1.set_xlim(0, time_ns.max())
    ax1.legend(loc="best", frameon=True)
    ax1.grid(True, linestyle=":", alpha=0.6)

    # Panel B
    ma_hp = pd.Series(sasa_hp).rolling(window=window, min_periods=1).mean()
    ma_pol = pd.Series(sasa_polar).rolling(window=window, min_periods=1).mean()
    ax2.plot(time_ns, sasa_polar, color="#1a9641", alpha=0.18, lw=0.75)
    ax2.plot(time_ns, sasa_hp, color="#e66101", alpha=0.18, lw=0.75)
    ax2.plot(time_ns, ma_pol, color="#1a9641", lw=2.2, label=rf"Polar/Charged: {mean_pol:.1f} $\AA^2$ ({(mean_pol/mean_tot)*100:.1f}%)")
    ax2.plot(time_ns, ma_hp, color="#e66101", lw=2.2, label=rf"Hydrophobic: {mean_hp:.1f} $\AA^2$ ({(mean_hp/mean_tot)*100:.1f}%)")
    ax2.set_xlabel("Simulation Time (ns)", fontsize=11, fontweight="bold")
    ax2.set_ylabel(r"Accessible Surface Area ($\AA^2$)", fontsize=11, fontweight="bold")
    ax2.set_title("B) Surface Polarity Evolution", fontsize=12, fontweight="bold", loc="left")
    ax2.set_xlim(0, time_ns.max())
    ax2.legend(loc="upper right", frameon=True)
    ax2.grid(True, linestyle=":", alpha=0.6)

    plt.tight_layout()
    plt.savefig("monomer_sasa_publication.png", dpi=300, bbox_inches="tight")
    plt.savefig("monomer_sasa_publication.pdf", bbox_inches="tight")
    plt.close()

# ==============================================================================
# CASE 2: MONOMER + LIGAND (e.g. Cefminox)
# ==============================================================================
elif num_chains == 1 and has_ligand:
    prot_buried_by_lig = sasa_prot_total_isolated - sasa_bound_protein

    df_ts = pd.DataFrame({
        "Time_ns": time_ns,
        "Protein_Isolated_SASA_A2": sasa_prot_total_isolated,
        "Protein_Bound_SASA_A2": sasa_bound_protein,
        "Ligand_Isolated_SASA_A2": sasa_lig_isolated,
        "Ligand_Bound_SASA_A2": sasa_lig_bound,
        "Ligand_Buried_Delta_SASA_A2": delta_sasa_ligand,
        "Protein_Pocket_Buried_A2": prot_buried_by_lig
    })
    df_ts.to_csv("monomer_ligand_sasa_timeseries.csv", index=False)

    m_prot, s_prot = float(np.mean(sasa_bound_protein)), float(np.std(sasa_bound_protein))
    m_lig_bur, s_lig_bur = float(np.mean(delta_sasa_ligand)), float(np.std(delta_sasa_ligand))
    m_lig_pct = (m_lig_bur / np.mean(sasa_lig_isolated)) * 100.0

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=300)

    # Panel A
    ax1.plot(time_ns, sasa_bound_protein, color="#2c7bb6", alpha=0.35, lw=0.8)
    ma_prot = pd.Series(sasa_bound_protein).rolling(window=window, min_periods=1).mean()
    ax1.plot(time_ns, ma_prot, color="#2c7bb6", lw=2.2, label=rf"Receptor Bound: {m_prot:.1f} ± {s_prot:.1f} $\AA^2$")
    ax1.plot(time_ns, pd.Series(sasa_prot_total_isolated).rolling(window=window).mean(), color="#7570b3", lw=1.5, ls="--", label="Apo Form (Unbound)")
    ax1.set_xlabel("Simulation Time (ns)", fontsize=11, fontweight="bold")
    ax1.set_ylabel(r"Solvent Accessible Surface Area ($\AA^2$)", fontsize=11, fontweight="bold")
    ax1.set_title("A) Receptor Solvent Accessibility", fontsize=12, fontweight="bold", loc="left")
    ax1.set_xlim(0, time_ns.max())
    ax1.legend(loc="best", frameon=True)
    ax1.grid(True, linestyle=":", alpha=0.6)

    # Panel B
    ax2.plot(time_ns, delta_sasa_ligand, color="#d7191c", alpha=0.35, lw=0.8)
    ma_bur = pd.Series(delta_sasa_ligand).rolling(window=window, min_periods=1).mean()
    ax2.plot(time_ns, ma_bur, color="#d7191c", lw=2.2, label=rf"Mean Buried: {m_lig_bur:.1f} ± {s_lig_bur:.1f} $\AA^2$ ({m_lig_pct:.1f}%)")
    ax2.set_xlabel("Simulation Time (ns)", fontsize=11, fontweight="bold")
    ax2.set_ylabel(r"Ligand Buried Area $\Delta\mathrm{SASA}$ ($\AA^2$)", fontsize=11, fontweight="bold")
    ax2.set_title(f"B) {lig_resname} Pocket Desolvation & Surface Burial", fontsize=12, fontweight="bold", loc="left")
    ax2.set_xlim(0, time_ns.max())
    ax2.set_ylim(0, max(np.max(delta_sasa_ligand) * 1.3, 200.0))
    ax2.legend(loc="upper right", frameon=True)
    ax2.grid(True, linestyle=":", alpha=0.6)

    plt.tight_layout()
    plt.savefig("monomer_ligand_sasa_publication.png", dpi=300, bbox_inches="tight")
    plt.savefig("monomer_ligand_sasa_publication.pdf", bbox_inches="tight")
    plt.close()

# ==============================================================================
# CASE 3 & 4: OLIGOMER (APO OR WITH LIGAND)
# ==============================================================================
else:
    isolated_sasa_dict = {}
    isolated_res_sasa = []
    csv_dict = {"Time_ns": time_ns, f"SASA_Complex_{sys_name}_A2": sasa_bound_protein}
    sum_isolated_sasa = np.zeros(n_frames)

    for ch, (start, end) in chains_dict.items():
        ch_idx = traj_prot.topology.select(f"resid >= {start} and resid < {end}")
        traj_ch = traj_prot.atom_slice(ch_idx)
        sasa_ch_res = shrake_rupley_chunked(traj_ch, probe_radius=0.14, mode="residue") * 100.0
        sasa_ch_tot = np.sum(sasa_ch_res, axis=1)

        isolated_sasa_dict[ch] = (sasa_ch_tot, sasa_ch_res)
        isolated_res_sasa.append(sasa_ch_res)
        sum_isolated_sasa += sasa_ch_tot
        csv_dict[f"SASA_Chain{ch}_A2"] = sasa_ch_tot

    sasa_isolated_res = np.hstack(isolated_res_sasa)

    # Inter-subunit Buried Surface Area
    delta_sasa = sum_isolated_sasa - sasa_prot_total_isolated
    bsa_per_monomer = delta_sasa / float(num_chains)

    delta_res_sasa = sasa_isolated_res - sasa_prot_res_isolated
    delta_hp = np.sum(delta_res_sasa[:, is_hp_res], axis=1)
    delta_polar = np.sum(delta_res_sasa[:, ~is_hp_res], axis=1)

    csv_dict["Delta_SASA_Interchain_A2"] = delta_sasa
    csv_dict["Buried_Surface_Area_BSA_per_Chain_A2"] = bsa_per_monomer
    csv_dict["Buried_Hydrophobic_A2"] = delta_hp
    csv_dict["Buried_Polar_A2"] = delta_polar

    if has_ligand:
        csv_dict["Ligand_Buried_Delta_SASA_A2"] = delta_sasa_ligand

    df_ts = pd.DataFrame(csv_dict)
    csv_filename = f"{sys_name.lower()}_sasa_timeseries.csv"
    df_ts.to_csv(csv_filename, index=False)

    mean_delta = float(np.mean(delta_sasa))
    mean_hp = float(np.mean(delta_hp))
    hp_pct = (mean_hp / mean_delta) * 100.0 if mean_delta > 0 else 0.0

    if has_ligand:
        fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(19.0, 5.2), dpi=300)
    else:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.2), dpi=300)

    # Panel A
    ax1.plot(time_ns, sasa_prot_total_isolated, color="#2c7bb6", lw=1.8, label=f"Complex ({''.join(chains_dict.keys())})")
    chain_palette = ["#fdae61", "#abd9e9", "#7570b3", "#e7298a", "#1b9e77"]
    for i, ch in enumerate(chains_dict):
        s_ch = isolated_sasa_dict[ch][0]
        col = chain_palette[i % len(chain_palette)]
        ax1.plot(time_ns, s_ch, color=col, lw=1.2, ls="--", label=f"Isolated Chain {ch}")

    ax1.set_xlabel("Simulation Time (ns)", fontsize=11, fontweight="bold")
    ax1.set_ylabel(r"Solvent Accessible Surface Area ($\AA^2$)", fontsize=11, fontweight="bold")
    ax1.set_title(f"A) {sys_name.capitalize()} Solvent Accessibility", fontsize=12, fontweight="bold", loc="left")
    ax1.set_xlim(0, time_ns.max())
    ax1.legend(loc="best", frameon=True)
    ax1.grid(True, linestyle=":", alpha=0.6)

    # Panel B
    ax2.plot(time_ns, delta_sasa, color="#d7191c", alpha=0.35, lw=0.8, label=r"Raw $\Delta\mathrm{SASA}$")
    ma_delta = pd.Series(delta_sasa).rolling(window=window, min_periods=1).mean()
    ax2.plot(time_ns, ma_delta, color="#d7191c", lw=2.2, label=rf"Mean: {mean_delta:.1f} $\AA^2$")
    ax2.fill_between(time_ns, delta_hp, color="#fdae61", alpha=0.25, label=f"Hydrophobic: {hp_pct:.1f}%")
    ax2.set_xlabel("Simulation Time (ns)", fontsize=11, fontweight="bold")
    ax2.set_ylabel(r"Buried Interface Area $\Delta\mathrm{SASA}$ ($\AA^2$)", fontsize=11, fontweight="bold")
    ax2.set_title("B) Inter-Chain Interface Burial", fontsize=12, fontweight="bold", loc="left")
    ax2.set_xlim(0, time_ns.max())
    ax2.set_ylim(0, max(np.max(delta_sasa) * 1.25, 500.0))
    ax2.legend(loc="best", frameon=True)
    ax2.grid(True, linestyle=":", alpha=0.6)

    # Panel C
    if has_ligand:
        m_lig_bur = float(np.mean(delta_sasa_ligand))
        pct_lig = (m_lig_bur / np.mean(sasa_lig_isolated)) * 100.0
        ax3.plot(time_ns, delta_sasa_ligand, color="#e66101", alpha=0.35, lw=0.8)
        ax3.plot(time_ns, pd.Series(delta_sasa_ligand).rolling(window=window).mean(), color="#e66101", lw=2.2,
                 label=rf"Mean Buried: {m_lig_bur:.1f} $\AA^2$ ({pct_lig:.1f}%)")
        ax3.set_xlabel("Simulation Time (ns)", fontsize=11, fontweight="bold")
        ax3.set_ylabel(r"Ligand Buried Area ($\AA^2$)", fontsize=11, fontweight="bold")
        ax3.set_title(f"C) {lig_resname} Pocket Desolvation", fontsize=12, fontweight="bold", loc="left")
        ax3.set_xlim(0, time_ns.max())
        ax3.set_ylim(0, max(np.max(delta_sasa_ligand) * 1.3, 200.0))
        ax3.legend(loc="upper right", frameon=True)
        ax3.grid(True, linestyle=":", alpha=0.6)

    plt.tight_layout()
    out_prefix = f"{sys_name.lower()}_sasa_publication"
    plt.savefig(f"{out_prefix}.png", dpi=300, bbox_inches="tight")
    plt.savefig(f"{out_prefix}.pdf", bbox_inches="tight")
    plt.close()

print("=" * 70)
print("SASA Processing Complete. Visualizations and Timeseries Saved.")
print("=" * 70)