import glob
import os
import re
import numpy as np

SOLVENT_AND_IONS = {
    "HOH", "WAT", "TIP3", "TIP3P", "TIP4P", "SPC", "SPCE", "SOL",
    "NA", "CL", "K", "MG", "CA", "ZN", "MN", "FE", "CU", "SOD", "CLA", "POT"
}


def get_resolved_io():
    """Returns (xtc_path, gro_or_pdb_path) honoring GUI env vars or auto-discovery."""
    xtc = os.environ.get("MD_XTC", "").strip()
    gro = os.environ.get("MD_GRO", "").strip()

    if not xtc or not os.path.exists(xtc):
        candidates = sorted(
            [f for f in glob.glob("*.xtc") if not f.startswith(("#", "_GMXMMPBSA"))],
            key=lambda x: ("nopbc" in x.lower(), "cluster" in x.lower(), os.path.getsize(x)),
            reverse=True,
        )
        xtc = candidates[0] if candidates else ""

    if not gro or not os.path.exists(gro):
        candidates = sorted(
            [f for f in glob.glob("*.gro") + glob.glob("*.pdb") if not f.startswith(("#", "_GMXMMPBSA", "step1", "step2"))],
            key=lambda x: ("protein_clean" in x.lower(), x.endswith(".gro"), "md" in x.lower()),
            reverse=True,
        )
        gro = candidates[0] if candidates else ""

    return xtc, gro


def inspect_mdtraj_topology(traj):
    """
    Dynamically classifies chains and ligands in any MDTraj Trajectory/Topology.
    Returns a dict with protein_chains, ligand_residues, system_type, and chain_labels.
    """
    top = traj.topology
    protein_chains = []
    ligand_res_indices = []
    ligand_names = set()

    for chain in top.chains:
        prot_res = [r for r in chain.residues if r.is_protein]
        non_prot_res = [
            r for r in chain.residues
            if not r.is_protein and r.name.upper() not in SOLVENT_AND_IONS
        ]
        if len(prot_res) >= 5:
            protein_chains.append(chain.index)
        for r in non_prot_res:
            if r.n_atoms >= 4:
                ligand_res_indices.append(r.index)
                ligand_names.add(r.name.upper())

    alpha = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    chain_labels = {
        c_idx: f"Chain {alpha[i]}" if i < len(alpha) else f"Chain {i+1}"
        for i, c_idx in enumerate(protein_chains)
    }

    has_lig = len(ligand_res_indices) > 0
    n_chains = len(protein_chains)

    if has_lig and n_chains >= 2:
        sys_type = "OLIGOMER + LIGAND"
    elif has_lig and n_chains == 1:
        sys_type = "MONOMER + LIGAND"
    elif n_chains >= 2:
        sys_type = "APO PROTEIN OLIGOMER"
    else:
        sys_type = "APO PROTEIN MONOMER"

    return {
        "protein_chains": protein_chains,
        "chain_labels": chain_labels,
        "ligand_res_indices": ligand_res_indices,
        "ligand_names": sorted(ligand_names),
        "system_type": sys_type,
    }


def get_key_residues(traj, cutoff_nm=0.45, max_auto=12):
    """
    1. Reads user-defined 'key_residues.txt' in current folder if present
       (supports formats like 'D24, E26, T58' or '24 26 58').
    2. Otherwise auto-detects interfacial / binding-pocket residues within `cutoff_nm`
       of the bound ligand or partner protein chain(s).
    Returns list of MDTraj Residue objects.
    """
    import mdtraj as md

    top = traj.topology
    prot_residues = [r for r in top.residues if r.is_protein]

    # 1. Check optional user override file 'key_residues.txt'
    if os.path.exists("key_residues.txt"):
        with open("key_residues.txt", "r", encoding="utf-8") as f:
            raw = f.read()
        tokens = re.findall(r"[A-Za-z]{0,3}(\d+)", raw)
        target_nums = {int(t) for t in tokens}
        matched = [r for r in prot_residues if r.resSeq in target_nums]
        if matched:
            return matched

    # 2. Automatic interface / binding-pocket detection on reference frame 0
    info = inspect_mdtraj_topology(traj)
    ref = traj[0]
    selected = []

    if info["ligand_res_indices"]:
        lig_atoms = [
            a.index for r_idx in info["ligand_res_indices"]
            for a in top.residue(r_idx).atoms if a.element.symbol != "H"
        ]
        prot_atoms = [a.index for a in top.atoms if a.residue.is_protein and a.element.symbol != "H"]
        if lig_atoms and prot_atoms:
            near_atoms = md.compute_neighbors(ref, cutoff_nm, lig_atoms, haystack_indices=prot_atoms)[0]
            near_res = sorted({top.atom(a).residue for a in near_atoms}, key=lambda r: (r.chain.index, r.resSeq))
            selected.extend(near_res)

    elif len(info["protein_chains"]) >= 2:
        c0 = info["protein_chains"][0]
        atoms_c0 = [a.index for a in top.atoms if a.residue.chain.index == c0 and a.residue.is_protein and a.element.symbol != "H"]
        atoms_other = [a.index for a in top.atoms if a.residue.chain.index != c0 and a.residue.is_protein and a.element.symbol != "H"]
        if atoms_c0 and atoms_other:
            near_c0 = md.compute_neighbors(ref, cutoff_nm, atoms_other, haystack_indices=atoms_c0)[0]
            near_other = md.compute_neighbors(ref, cutoff_nm, atoms_c0, haystack_indices=atoms_other)[0]
            near_res = sorted(
                {top.atom(a).residue for a in np.concatenate([near_c0, near_other])},
                key=lambda r: (r.chain.index, r.resSeq),
            )
            selected.extend(near_res)

    # Deduplicate and cap at max_auto
    seen = set()
    final = []
    for r in selected:
        if r.index not in seen:
            seen.add(r.index)
            final.append(r)
    return final[:max_auto] if final else prot_residues[:min(8, len(prot_residues))]

def selection_sizes(tpr, selections, tag="probe"):
    """{selection expression: atom count} for a .tpr, using gmx select.

    Each selection is probed on its own. gmx select fails the WHOLE call when any one
    selection "never matches any atoms", so asking about water and lipid phosphorus
    together returns nothing at all on a soluble system -- which read as "could not
    read the selections" and skipped the analysis entirely. One call each costs four
    topology reads and tells the truth about each.

    A selection that matches nothing gets 0, which is how a caller says "no sodium in
    this system" instead of reporting a tool failure. Returns None only if gmx itself
    is missing.
    """
    import glob
    import md_env

    sizes = {}
    ndx = "%s_sel.ndx" % tag
    for sel in selections:
        for f in glob.glob(ndx) + glob.glob("#%s*#" % ndx):
            os.remove(f)
        rc, out = md_env.gmx(["select", "-s", tpr, "-on", ndx, "-select", sel])
        if rc == 127:
            return None
        n = 0
        if os.path.exists(ndx):
            for ln in open(ndx):
                if not ln.strip().startswith("["):
                    n += len(ln.split())
        elif rc != 0 and "never matches any atoms" not in out:
            n = 1          # a failure we do not understand: let the caller try it
        sizes[sel] = n
        for f in glob.glob(ndx) + glob.glob("#%s*#" % ndx):
            os.remove(f)
    return sizes

def time_axis(traj, times=None):
    """Frame times in ns, and the label to use, or frame numbers when there is no clock.

    mdtraj reports time in ps, always. Dividing only when the numbers look large
    mislabels any run of a nanosecond or less, where the picosecond values are already
    small: a 500 ps run came out as 0-500 marked "ns".
    """
    t = np.asarray(traj.time if times is None else times, dtype=float)
    n = t.size
    if n == 0 or not np.any(np.isfinite(t)) or np.allclose(t, 0):
        return np.arange(n, dtype=float), "Frame"
    return t / 1000.0, "Time (ns)"


def peptide_atoms(topology):
    """Every atom of every residue that has a C-alpha, and the names that selector misses.

    mdtraj's "protein" selector matches a whitelist of residue names, so a renamed residue
    is simply not protein to it. Constant-pH topologies rename every titratable residue
    (ASPT, GLUT, HSPT, LYST, ARGT), and on such a system the whitelist silently drops a
    quarter of the chain: the percentages would then be over the wrong denominator, which
    is worse than refusing to run. Carrying a full N-CA-C backbone is the property that
    actually matters here, so that is what is used.
    """
    named = set(topology.select("protein").tolist())
    # N, CA and C together, not CA alone: a lone CA atom is a calcium ion, and DSSP
    # cannot assign a residue without the rest of its backbone anyway
    ca_res = set()
    for res in topology.residues:
        if {"N", "CA", "C"} <= {a.name for a in res.atoms}:
            ca_res.add(res.index)
    atoms = [a.index for a in topology.atoms if a.residue.index in ca_res]
    missed = sorted({topology.residue(i).name for i in ca_res
                     if not any(a.index in named for a in topology.residue(i).atoms)})
    return np.array(atoms, dtype=int), missed


def residue_label(residue, multichain=None):
    """A residue name that stays unique when the system has more than one chain.

    Residue numbering restarts in a second chain, so "ASP12" alone names two different
    residues in a dimer and a CSV keyed on it silently merges them. The chain letter is
    added only when there IS more than one chain, so single-chain output is unchanged.
    """
    if multichain is None:
        multichain = residue.chain.topology.n_chains > 1
    if not multichain:
        return "%s%d" % (residue.name, residue.resSeq)
    return "%s:%s%d" % (chr(ord("A") + residue.chain.index % 26),
                        residue.name, residue.resSeq)


def peptide_residues(topology):
    """Residue indices carrying a full N-CA-C backbone, in order.

    The residue-level companion to peptide_atoms, for analyses that work per residue
    rather than per atom.
    """
    return [res.index for res in topology.residues
            if {"N", "CA", "C"} <= {a.name for a in res.atoms}]
