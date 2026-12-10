import os, sys
os.environ["PATH"] = os.path.expanduser("~/.md_analysis_suite/mamba/envs/mmpbsa/bin") + os.pathsep + os.environ.get("PATH", "")
import glob
import os
import shutil
import subprocess
import sys
import mdtraj as md
import numpy as np

# ==============================================================================
# Helper Function: Terminal Formatting
# ==============================================================================
def banner(title):
    print("\n" + "=" * 75)
    print(f" {title}")
    print("=" * 75)

# ==============================================================================
# 0. Ensure Conda Environment 'gmxMMPBSA' is Active
# ==============================================================================
conda_env_target = "gmxMMPBSA"
conda_paths_to_check = [
    os.path.expanduser("~/miniconda3"),
    os.path.expanduser("~/anaconda3"),
    os.path.expanduser("~/miniconda"),
    os.path.expanduser("~/miniforge3"),
    os.path.expanduser("~/miniconda3"),
    "/usr/local/miniconda3",
]

env_bin_dir = None
for base_c in conda_paths_to_check:
    candidate_bin = os.path.join(base_c, "envs", conda_env_target, "bin")
    if os.path.isdir(candidate_bin):
        env_bin_dir = candidate_bin
        break

if env_bin_dir is not None:
    # Prepend gmxMMPBSA environment bin to PATH and set CONDA_PREFIX
    os.environ["PATH"] = env_bin_dir + os.pathsep + os.environ.get("PATH", "")
    os.environ["CONDA_PREFIX"] = os.path.dirname(env_bin_dir)
    os.environ["CONDA_DEFAULT_ENV"] = conda_env_target
    print(f"[CONDA] Set active environment to '{conda_env_target}' ({env_bin_dir})")
else:
    # Try finding via conda binary
    conda_exe = shutil.which("conda")
    if conda_exe:
        try:
            env_out = subprocess.check_output([conda_exe, "info", "--envs"], text=True)
            for line in env_out.splitlines():
                if line.startswith(conda_env_target):
                    parts = line.split()
                    if len(parts) >= 2 and os.path.isdir(parts[-1]):
                        target_dir = parts[-1]
                        env_bin_dir = os.path.join(target_dir, "bin")
                        os.environ["PATH"] = env_bin_dir + os.pathsep + os.environ.get("PATH", "")
                        os.environ["CONDA_PREFIX"] = target_dir
                        os.environ["CONDA_DEFAULT_ENV"] = conda_env_target
                        print(f"[CONDA] Found and set environment '{conda_env_target}' ({env_bin_dir})")
                        break
        except Exception:
            pass

# Verify gmx_MMPBSA executable availability (Cross-Platform: Windows WSL2 + Linux/macOS)
use_wsl = False
gmx_mmpbsa_bin = shutil.which("gmx_MMPBSA")

if gmx_mmpbsa_bin is None and sys.platform == "win32":
    wsl_exe = shutil.which("wsl")
    if wsl_exe:
        # First candidate is where [Setup MM-PBSA Engine] (mmpbsa_bootstrap.py) installs inside WSL2
        probe_cmd = (
            "for d in $HOME/.md_analysis_suite/mamba/envs/mmpbsa/bin "
            f"$HOME/miniconda3/envs/{conda_env_target}/bin "
            f"$HOME/miniforge3/envs/{conda_env_target}/bin "
            f"$HOME/anaconda3/envs/{conda_env_target}/bin; do "
            '[ -x "$d/gmx_MMPBSA" ] && echo "$d/gmx_MMPBSA" && exit 0; done; '
            "which gmx_MMPBSA 2>/dev/null"
        )
        try:
            wsl_path = subprocess.check_output(
                [wsl_exe, "-e", "bash", "-lc", probe_cmd], text=True, stderr=subprocess.DEVNULL
            ).strip()
            if wsl_path:
                gmx_mmpbsa_bin = wsl_path
                use_wsl = True
                print(f"[WSL2] Resolved gmx_MMPBSA inside WSL2: {gmx_mmpbsa_bin}")
        except Exception:
            pass

if gmx_mmpbsa_bin is None:
    print(f"[ERROR] 'gmx_MMPBSA' not found in PATH or '{conda_env_target}' environment.")
    if sys.platform == "win32":
        print("        Click [Setup MM-PBSA Engine] in the app to install it inside WSL2,")
        print("        or install a Conda env 'gmxMMPBSA' in WSL2 (conda install -c conda-forge gmx_mmpbsa).")
    else:
        print("        Click [Setup MM-PBSA Engine] in the app, or install 'gmx_mmpbsa' in a Conda env named 'gmxMMPBSA'.")
    sys.exit(1)

# ==============================================================================
# 1. Trajectory & Topology Verification
# ==============================================================================
banner("VERIFYING SIMULATION ARTIFACTS")

traj_file = "md_noPBC.xtc"
top_pdb = "protein_clean.pdb"
top_tpr = "protein_clean.tpr"
top_top = None

if not os.path.exists(traj_file):
    print(f"[ERROR] Required trajectory '{traj_file}' not found.")
    sys.exit(1)

if not os.path.exists(top_pdb):
    pdbs = glob.glob("*.pdb")
    if pdbs:
        top_pdb = pdbs[0]
        print(f"[WARN] 'protein_clean.pdb' not found. Using fallback: '{top_pdb}'")
    else:
        print("[ERROR] No PDB coordinate file found.")
        sys.exit(1)

if not os.path.exists(top_tpr):
    if os.path.exists("md.tpr"):
        top_tpr = "md.tpr"
        print(f"[WARN] 'protein_clean.tpr' not found. Using fallback: 'md.tpr'")
    else:
        print("[ERROR] No TPR topology file found.")
        sys.exit(1)

search_candidates = [
    "topol.top",
    "toppar/topol.top",
    "toppar/system.top",
    "system.top",
    "../topol.top"
]

for cand in search_candidates:
    if os.path.exists(cand):
        top_top = cand
        break

if top_top is None:
    deep_matches = glob.glob("**/topol*.top", recursive=True) + glob.glob("*.top") + glob.glob("toppar/*.top")
    if deep_matches:
        top_top = deep_matches[0]
    else:
        print("[ERROR] Required GROMACS topology file (.top) not found in directory or 'toppar/' subfolder.")
        sys.exit(1)

print(f"Reading frame headers from '{traj_file}'...")
with md.open(traj_file) as traj_info:
    n_frames = len(traj_info)
    _, head_times, _, _ = traj_info.read(n_frames=2)
t0_ps = float(head_times[0])
dt_ps = float(head_times[1] - head_times[0]) if len(head_times) > 1 else 1.0
print(f"Verified trajectory: {n_frames} frames available.")

# ==============================================================================
# 2. Residue Identification & Ligand Isolation
# ==============================================================================
std_aa = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU",
    "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "ACE", "NME",
    "HSD", "HSE", "HSP", "HID", "HIE", "HIP", "CYX", "CYM", "ASH", "GLH", "LYN", "ARN"
}
std_water = {"SOL", "WAT", "HOH", "TIP3", "TIP4", "TIP5", "SPC", "SPCE"}
std_ions = {"NA", "CL", "K", "POT", "SOD", "CLA", "CES", "BAR", "LIT", "RUB", "IOD", "BR"}
# Metal cofactors kept by Stage 0. Each is attached to the protein chain it sits closest to,
# so it always moves with that chain into the receptor or ligand group.
metal_names = {"ZN", "ZN2", "MG", "MG2", "CA", "CA2", "CAL", "FE", "FE2", "FE3", "CU", "CU1", "CU2",
               "MN", "MN2", "CO", "CO2", "NI", "NI2", "CD", "CD2"}
exclude_solv = std_water | std_ions

chains_dict = {}
ligand_atoms = []
ligand_resnames = set()
lig_res_atoms = {}
chain_xyz = {}
metal_sites = []  # (atom_idx, resname, xyz)

with open(top_pdb, "r") as f:
    for line in f:
        if line.startswith(("ATOM", "HETATM")):
            atom_idx = int(line[6:11].strip())
            rname = line[17:20].strip().upper()
            res_idx = int(line[22:26].strip())
            ch = line[21].strip() or "A"
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))

            if rname in std_aa:
                if ch not in chains_dict:
                    chains_dict[ch] = {"atoms": [], "residues": set()}
                chains_dict[ch]["atoms"].append(atom_idx)
                chains_dict[ch]["residues"].add(res_idx)
                chain_xyz.setdefault(ch, []).append(xyz)
            elif rname in metal_names:
                metal_sites.append((atom_idx, rname, xyz))
            elif rname not in exclude_solv:
                ligand_atoms.append(atom_idx)
                ligand_resnames.add(rname)
                lig_res_atoms.setdefault(rname, []).append(atom_idx)

metal_chain = {}
for atom_idx, rname, xyz in metal_sites:
    dists = {ch: float(np.min(np.linalg.norm(np.asarray(c) - xyz, axis=1))) for ch, c in chain_xyz.items()}
    if not dists:
        continue
    ch = min(dists, key=dists.get)
    chains_dict[ch]["atoms"].append(atom_idx)
    metal_chain[rname] = metal_chain.get(rname, set()) | {ch}
    print(f" [METAL] {rname} (atom {atom_idx}) attached to chain {ch} ({dists[ch]:.1f} Å from nearest atom)")

num_chains = len(chains_dict)
has_ligand = len(ligand_atoms) > 0
lig_name = next(iter(lig_res_atoms), "")
folder_name = os.path.basename(os.getcwd())

# ==============================================================================
# 3. System Partitioning & Binding Partner Strategy
# ==============================================================================
rec_atoms = []
lig_atoms = []
rec_desc = ""
lig_desc = ""

if num_chains <= 1 and not has_ligand:
    banner("SYSTEM IDENTIFIED: PURE APO MONOMER")
    print(f" System Name   : {folder_name}_MONOMER_APO")
    print(" [ALERT] A single chain without any bound ligand was detected.")
    print("         Binding free energy (MM-PBSA/GBSA) requires at least two interacting partners.")
    print("         Quitting safely without execution.")
    sys.exit(0)

elif num_chains <= 1 and has_ligand:
    sys_type = "MONOMER_LIGAND"
    sys_name = f"{folder_name}_{sys_type}"
    banner(f"SYSTEM IDENTIFIED: MONOMER + LIGAND ({lig_name})")
    
    ch_key = list(chains_dict.keys())[0] if chains_dict else "A"
    rec_atoms = sorted(chains_dict[ch_key]["atoms"])
    lig_atoms = sorted(ligand_atoms)
    rec_desc = f"Protein Chain {ch_key} ({len(rec_atoms)} atoms)"
    lig_desc = f"Ligand {lig_name} ({len(lig_atoms)} atoms)"

elif num_chains > 1 and has_ligand:
    sys_type = f"{num_chains}MER_LIGAND"
    sys_name = f"{folder_name}_{sys_type}"
    banner(f"SYSTEM IDENTIFIED: OLIGOMER ({num_chains} Chains) + LIGAND ({lig_name})")
    
    for ch, d in chains_dict.items():
        rec_atoms.extend(d["atoms"])
    rec_atoms = sorted(rec_atoms)
    lig_atoms = sorted(ligand_atoms)
    rec_desc = f"Protein Complex ({''.join(chains_dict.keys())}) ({len(rec_atoms)} atoms)"
    lig_desc = f"Ligand {lig_name} ({len(lig_atoms)} atoms)"

else:
    NAMES_MAP = {2: "DIMER", 3: "TRIMER", 4: "TETRAMER"}
    sys_type = NAMES_MAP.get(num_chains, f"{num_chains}-MER")
    sys_name = f"{folder_name}_{sys_type}"
    banner(f"SYSTEM IDENTIFIED: PROTEIN-PROTEIN OLIGOMER ({sys_type})")
    
    available_chains = sorted(list(chains_dict.keys()))
    if num_chains == 2:
        rec_chains = [available_chains[0]]
        lig_chains = [available_chains[1]]
    elif num_chains == 4:
        rec_chains = [available_chains[0], available_chains[1]]
        lig_chains = [available_chains[2], available_chains[3]]
    else:
        rec_chains = [available_chains[0]]
        lig_chains = available_chains[1:]

    for ch in rec_chains:
        rec_atoms.extend(chains_dict[ch]["atoms"])
    for ch in lig_chains:
        lig_atoms.extend(chains_dict[ch]["atoms"])
    
    rec_atoms = sorted(rec_atoms)
    lig_atoms = sorted(lig_atoms)
    rec_desc = f"Chain(s) {', '.join(rec_chains)} ({len(rec_atoms)} atoms)"
    lig_desc = f"Chain(s) {', '.join(lig_chains)} ({len(lig_atoms)} atoms)"

# ------------------------------------------------------------------------------
# 3b. User-chosen receptor / ligand from the MM-PBSA dialog (overrides the split above)
# ------------------------------------------------------------------------------
_sel_cfg = __import__("json").loads(os.environ.get("MD_MMPBSA_PARAMS_JSON", "{}"))
rec_sel = str(_sel_cfg.get("receptor_chains", "auto")).strip()
lig_sel = str(_sel_cfg.get("ligand_chains", "auto")).strip()

if rec_sel.lower() != "auto" or lig_sel.lower() != "auto":
    if "auto" in (rec_sel.lower(), lig_sel.lower()):
        print("[ERROR] Set both receptor_chains and ligand_chains, or leave both as 'auto'.")
        sys.exit(1)

    # GROMACS re-letters chains A, B, C... in topology order, so the k-th protein chain of the
    # pre-simulation PDB (chain ID, or CHARMM segid such as PROA) is the k-th chain here.
    ref_map = {}
    ref_pdb = str(_sel_cfg.get("reference_pdb", "none")).strip()
    if ref_pdb.lower() not in ("", "none"):
        if not os.path.exists(ref_pdb):
            print(f"[ERROR] reference_pdb '{ref_pdb}' not found in {os.getcwd()}.")
            sys.exit(1)
        ref_ca = {}
        with open(ref_pdb) as f:
            for line in f:
                if line.startswith("ATOM") and line[12:16].strip() == "CA" and line[17:20].strip().upper() in std_aa:
                    key = (line[21].strip() or line[72:76].strip()).upper()
                    ref_ca[key] = ref_ca.get(key, 0) + 1
        clean_chains = list(chains_dict)
        print(f"\n Reference PDB '{ref_pdb}' -> simulation chains:")
        for (key, n_ref), ch in zip(ref_ca.items(), clean_chains):
            n_sim = len(chains_dict[ch]["residues"])
            print(f"   • {key:<6} ({n_ref} res)  ->  Chain {ch} ({n_sim} res){'' if n_ref == n_sim else '   <-- MISMATCH'}")
            ref_map[key] = ch
        if len(ref_ca) != len(clean_chains) or any(
            ref_ca[k] != len(chains_dict[c]["residues"]) for k, c in ref_map.items()
        ):
            print(f"[ERROR] Reference has {len(ref_ca)} protein chains {list(ref_ca)}, simulation has "
                  f"{len(clean_chains)} {clean_chains}, or residue counts differ. Is this the right reference PDB?")
            sys.exit(1)

    def resolve_selection(sel):
        """'B,C' / 'PROB,PROC' (reference names) / residue names like 'PLP' -> (atoms, labels)."""
        atoms, labels = [], []
        for tok in [t.strip() for t in sel.replace(";", ",").replace("+", ",").split(",") if t.strip()]:
            up = tok.upper()
            if up in ref_map:
                atoms += chains_dict[ref_map[up]]["atoms"]
                labels.append(ref_map[up])
            elif tok in chains_dict or up in chains_dict:
                ch = tok if tok in chains_dict else up
                atoms += chains_dict[ch]["atoms"]
                labels.append(ch)
            elif up in lig_res_atoms:
                atoms += lig_res_atoms[up]
                labels.append(up)
            elif up in metal_chain:
                print(f" [NOTE] {up} is already part of chain(s) {', '.join(sorted(metal_chain[up]))}; "
                      f"it goes wherever that chain goes.")
            else:
                print(f"[ERROR] '{tok}' is not a chain or residue here. Chains: {list(chains_dict)}"
                      f"{', reference names: ' + str(list(ref_map)) if ref_map else ''}"
                      f"{', non-protein residues: ' + str(sorted(lig_res_atoms)) if lig_res_atoms else ''}")
                sys.exit(1)
        return sorted(set(atoms)), labels

    rec_atoms, rec_labels = resolve_selection(rec_sel)
    lig_atoms, lig_labels = resolve_selection(lig_sel)
    if not rec_atoms or not lig_atoms or set(rec_atoms) & set(lig_atoms):
        print("[ERROR] Receptor and ligand must both be non-empty and must not share any chain or residue.")
        sys.exit(1)
    rec_desc = f"{'+'.join(rec_labels)} ({len(rec_atoms)} atoms)"
    lig_desc = f"{'+'.join(lig_labels)} ({len(lig_atoms)} atoms)"
    sys_name = f"{folder_name}_{''.join(rec_labels)}_vs_{''.join(lig_labels)}"
    left_out = sorted(r for r in lig_res_atoms if r not in rec_labels + lig_labels)
    if left_out:
        print(f" [NOTE] Not in receptor or ligand, so left out of the energy: {', '.join(left_out)}")

print(f" System Name   : {sys_name}")
print(f" Active PDB    : {top_pdb}")
print(f" Structure TPR : {top_tpr}")
print(f" Topology TOP  : {top_top}")
print(f" Trajectory    : {traj_file} ({n_frames} frames)")
print(" Components    :")
for ch, d in chains_dict.items():
    print(f"   • Chain {ch}: {len(d['residues'])} residues ({min(d['residues'])}-{max(d['residues'])}), {len(d['atoms'])} atoms")
if has_ligand:
    print(f"   • Ligand    : '{lig_name}' ({len(ligand_atoms)} atoms)")

# ==============================================================================
# 4. Generate Dedicated Index Groups
# ==============================================================================
ndx_file = "mmpbsa_index.ndx"

def write_ndx_group(f_handle, grp_name, atom_list):
    f_handle.write(f"[ {grp_name} ]\n")
    for i, a in enumerate(atom_list):
        f_handle.write(f"{a:6d}")
        if (i + 1) % 15 == 0:
            f_handle.write("\n")
    if len(atom_list) % 15 != 0:
        f_handle.write("\n")

with open(ndx_file, "w") as f_ndx:
    write_ndx_group(f_ndx, "MMPBSA_Receptor", rec_atoms)
    write_ndx_group(f_ndx, "MMPBSA_Ligand", lig_atoms)

# ==============================================================================
# 5. Build Dynamic mmpbsa.in Input File
# ==============================================================================
in_file = "mmpbsa.in"
gui_cfg = json.loads(os.environ.get("MD_MMPBSA_PARAMS_JSON", "{}")) if "json" in globals() else __import__("json").loads(os.environ.get("MD_MMPBSA_PARAMS_JSON", "{}"))
def to_frame(val, default):
    """Frame number, or a time like '20ns' converted to the 1-based frame at that time."""
    v = str(val).strip().lower().replace(" ", "")
    if v.endswith("ns"):
        return min(n_frames, max(1, round((float(v[:-2]) * 1000.0 - t0_ps) / dt_ps) + 1))
    return int(v) if v.isdigit() else default

start_f = to_frame(gui_cfg.get("startframe", "auto"), 1)
end_f = to_frame(gui_cfg.get("endframe", "auto"), n_frames)
if start_f > end_f:
    print(f"[ERROR] MM-PBSA start ({start_f}) is after end ({end_f}). Fix startframe/endframe.")
    sys.exit(1)
interval = int(gui_cfg["interval"]) if gui_cfg.get("interval", "auto").isdigit() else (10 if n_frames >= 500 else 1)
temp_k = gui_cfg.get("temperature", "310.15")
igb_val = gui_cfg.get("igb", "5")
salt_val = gui_cfg.get("saltcon", "0.150")
radiopt_val = gui_cfg.get("radiopt", "0")
fill_val = gui_cfg.get("fillratio", "4.0")
indi_val = gui_cfg.get("indi", "2.0")
exdi_val = gui_cfg.get("exdi", "80.0")
idecomp_val = gui_cfg.get("idecomp", "1")
print_res_val = gui_cfg.get("print_res", "within 6")

mmpbsa_content = f"""&general
sys_name="{sys_name}",
startframe={start_f},
endframe={end_f},
interval={interval},
temperature={temp_k},
/
&gb
igb={igb_val},
saltcon={salt_val}
/
&pb
radiopt={radiopt_val},
istrng={salt_val},
fillratio={fill_val},
indi={indi_val},
exdi={exdi_val}
/
&decomp
idecomp={idecomp_val},
dec_verbose=1,
print_res="{print_res_val}"
/
"""

with open(in_file, "w") as f_in:
    f_in.write(mmpbsa_content)

out_dat = f"{sys_name}_FINAL_RESULTS_MMPBSA.dat"
decomp_dat = f"{sys_name}_DECOMP_MMPBSA.dat"
energy_csv = f"{sys_name}_ENERGIES.csv"

cmd = [
    gmx_mmpbsa_bin,
    "-O",
    "-i", in_file,
    "-cs", top_tpr,
    "-ci", ndx_file,
    "-cg", "0", "1",
    "-ct", traj_file,
    "-cp", top_top,
    "-o", out_dat,
    "-do", decomp_dat,
    "-eo", energy_csv
]

# ==============================================================================
# 6. Parameter Summary & Failsafe Pause-and-Play
# ==============================================================================
banner("EXECUTION PARAMETERS REVIEW")
print(f" Environment        : {conda_env_target} ({gmx_mmpbsa_bin})")
print(f" Configuration File : {in_file}")
print(f" Structure (-cs)    : {top_tpr}")
print(f" Topology (-cp)     : {top_top}")
print(f" Index File (-ci)   : {ndx_file}")
print(f" Group 0 (Receptor) : {rec_desc}")
print(f" Group 1 (Ligand)   : {lig_desc}")
print(f" Evaluated Frames   : {start_f} to {end_f} (Interval: {interval}) = "
      f"{(t0_ps + (start_f - 1) * dt_ps) / 1000:.1f} to {(t0_ps + (end_f - 1) * dt_ps) / 1000:.1f} ns")
print(f" Salt Concentration : 0.150 M (GB igb=5 / PB istrng=0.150)")
print(f" Solvation Radii    : mbondi2 (radiopt=0), indi={indi_val}, exdi={exdi_val}")
print(f" Per-Residue Decomp : Active (within 6 Å of interface)")
print("\nGenerated CLI Command:")
print(" " + " ".join(cmd))
print("=" * 75)

if gui_cfg:
    print("\n[GUI] Parameters confirmed via GUI popup. Initiating gmx_MMPBSA run...\n")
else:
  while True:
    choice = input("\n[PAUSE / PLAY] Do you want to proceed with execution now? (y/n/edit): ").strip().lower()
    if choice in ["y", "yes", ""]:
        print("\n[PLAY] Initiating gmx_MMPBSA run...\n")
        break
    elif choice in ["n", "no", "q", "quit"]:
        print("\n[PAUSED/ABORTED] Execution held. Input and index files have been prepared.")
        sys.exit(0)
    elif choice in ["e", "edit"]:
        editor = os.environ.get("EDITOR", "nano")
        subprocess.call([editor, in_file])
        print(f"Reloaded '{in_file}'. Ready.")
    else:
        print("Invalid response. Enter 'y' to run, 'n' to halt, or 'edit' to inspect 'mmpbsa.in'.")

if str(gui_cfg.get("dry_run", "no")).strip().lower().startswith("y"):
    banner("DRY RUN: inputs prepared, gmx_MMPBSA not started")
    print(f" Check the receptor/ligand split above, '{in_file}' and '{ndx_file}', then set dry_run = no to run.")
    sys.exit(0)

# ==============================================================================
# 7. Execution Dispatcher
# ==============================================================================
log_file = f"{sys_name}_mmpbsa.log"
print(f"Streaming execution output to console & '{log_file}'...")

with open(log_file, "w") as log:
    if use_wsl:
        wsl_bin_dir = os.path.dirname(gmx_mmpbsa_bin)
        quoted_args = " ".join(__import__("shlex").quote(str(a)) for a in cmd)
        exec_cmd = ["wsl", "-e", "bash", "-lc", f'export PATH="{wsl_bin_dir}:$PATH"; {quoted_args}']
    else:
        exec_cmd = cmd
    proc = subprocess.Popen(
        exec_cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        universal_newlines=True,
        bufsize=1,
        env=os.environ
    )
    for line in proc.stdout:
        sys.stdout.write(line)
        log.write(line)
    proc.wait()

if proc.returncode == 0:
    banner("MMPBSA CALCULATION COMPLETED SUCCESSFULLY")
    print(f" Primary Summary   : {out_dat}")
    print(f" Residue Breakdown : {decomp_dat}")
    print(f" Raw Energy CSV    : {energy_csv}")
    print(f" Complete Log      : {log_file}")
else:
    banner("MMPBSA ENCOUNTERED AN ERROR")
    print(f"Process exited with error code {proc.returncode}. Check '{log_file}' for details.")
    sys.exit(proc.returncode)