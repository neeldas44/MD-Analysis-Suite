#!/usr/bin/env bash
#
# Script: run_analysis_universal.sh
# Purpose: Universal, zero-loss GROMACS post-processing pipeline for APO proteins,
#          homo-/hetero-oligomers (with full cross-chain dimer fitting),
#          and PROTEIN-LIGAND systems.

set -euo pipefail
export PATH="$HOME/.md_analysis_suite/mamba/envs/mmpbsa/bin:$PATH"
export GMX_MAXBACKUP=-1  # do not keep #file.N# backups (each xtc backup is hundreds of MB)

DEFAULT_DIRS=(
    "sufT_trunc"
    "suft_mut_dimer"
    "suft_t58a"
    "suft_t58a_dimer"
)

TPR="${MD_TPR:-md.tpr}"   # the GUI passes the files it resolved; md.* otherwise
XTC="${MD_XTC:-md.xtc}"
GRO="${MD_GRO:-md.gro}"

format_ndx_group() {
    local target_ndx="$1"
    local group_name="$2"
    shift 2
    local count=$#
    if [[ $count -eq 0 ]]; then
        return 0
    fi
    echo "[ ${group_name} ]" >> "$target_ndx"
    echo "$@" | tr ' ' '\n' | awk '{
        printf "%6d", $1
        if (NR % 15 == 0) printf "\n"
    }
    END { if (NR % 15 != 0) printf "\n" }' >> "$target_ndx"
}

process_directory() {
    local TARGET_DIR="$1"

    if [[ ! -d "$TARGET_DIR" ]]; then
        echo "[WARN] Directory '$TARGET_DIR' not found. Skipping."
        return 0
    fi

    echo "=========================================================="
    echo "Processing directory: $TARGET_DIR"
    echo "=========================================================="

    pushd "$TARGET_DIR" > /dev/null

    for f in "$TPR" "$XTC" "$GRO"; do
        if [[ ! -f "$f" ]]; then
            echo "[ERROR] Missing '$f' in '$TARGET_DIR'. Skipping directory."
            popd > /dev/null
            return 0
        fi
    done

    # ----------------------------------------------------
    # Step 0: Inspect System & Build Extraction Index via GRO
    # ----------------------------------------------------
    echo "--> [0/5] Inspecting components and building extraction index from $GRO..."

    # Dump baseline index non-interactively
    printf "q\n" | gmx make_ndx -f "$GRO" -o temp_prep.ndx > /dev/null 2>&1

    # Detect every ligand and metal cofactor, filtering water, counter-ions and make_ndx's
    # built-in groups. Line 1: organic ligands. Line 2: metal cofactors.
    COFACTOR_INFO=$(python3 -c "
groups, cur = {}, None
with open('temp_prep.ndx') as f:
    for line in f:
        if line.startswith('['):
            cur = line.strip().strip('[] '); groups[cur] = 0
        elif cur:
            groups[cur] += len(line.split())
std = {'System','Protein','Protein-H','C-alpha','Backbone','MainChain','MainChain+Cb',
       'MainChain+H','SideChain','SideChain-H','Prot-Masses','non-Protein','Other',
       'Water','SOL','WAT','HOH','TIP3','TIP4','TIP5','SPC','SPCE','non-Water','Ion','Water_and_ions',
       'NA','CL','K','POT','SOD','CLA','CES','BAR','LIT','RUB','IOD','BR'}
metals = {'ZN','ZN2','MG','MG2','CA','CA2','CAL','FE','FE2','FE3','CU','CU1','CU2',
          'MN','MN2','CO','CO2','NI','NI2','CD','CD2'}
ligs = [g for g in groups if g not in std and g not in metals]
# shortcut: a metal group with more than 20 ions is taken as bulk salt, not a cofactor; make it configurable if real systems need more
mets = [g for g, n in groups.items() if g in metals and 0 < n <= 20]
print(' '.join(ligs)); print(' '.join(mets))
")
    LIGS_STR=$(echo "$COFACTOR_INFO" | sed -n 1p)
    METALS_STR=$(echo "$COFACTOR_INFO" | sed -n 2p)
    LIG_GROUP_NAME=${LIGS_STR%% *}   # first organic ligand drives the ligand RMSD/Rg calculations

    HAS_LIGAND=false
    EXTRACT_GROUP="Protein"
    [[ -n "$LIG_GROUP_NAME" ]] && HAS_LIGAND=true

    if [[ -n "$LIGS_STR$METALS_STR" ]]; then
        echo "    >>> LIGANDS DETECTED: '${LIGS_STR:-none}' | METAL COFACTORS KEPT: '${METALS_STR:-none}'"

        # Merge Protein with every ligand and metal cofactor so none is stripped from the trajectory
        MERGE_EXPR="\"Protein\""
        for g in $LIGS_STR $METALS_STR; do MERGE_EXPR="$MERGE_EXPR | \"$g\""; done
        printf "%s\nq\n" "$MERGE_EXPR" | \
            gmx make_ndx -f "$GRO" -n temp_prep.ndx -o temp_prep.ndx > /dev/null 2>&1

        EXTRACT_GROUP=$(grep '^\[' temp_prep.ndx | tail -1 | tr -d '[] ')
        echo "    >>> Extraction group: '$EXTRACT_GROUP'"
    else
        echo "    >>> No ligand or metal cofactor detected (Apo system)."
    fi

    # ----------------------------------------------------
    # Step 1: PBC Corrections & Fit
    # ----------------------------------------------------
    echo "--> [1/5] PBC treatment: clustering complex (-pbc cluster)..."
    printf "%s\n%s\n" "$EXTRACT_GROUP" "$EXTRACT_GROUP" | \
        gmx trjconv -s "$TPR" -f "$XTC" -n temp_prep.ndx -o md_clustered.xtc -pbc cluster

    echo "--> [2/5] PBC treatment: removing jumps (-pbc nojump)..."
    printf "%s\n" "$EXTRACT_GROUP" | \
        gmx trjconv -s "$TPR" -f md_clustered.xtc -n temp_prep.ndx -o md_nojump.xtc -pbc nojump

    echo "--> [3/5] Fitting trajectory to Protein Backbone (-fit rot+trans)..."
    printf "Backbone\n%s\n" "$EXTRACT_GROUP" | \
        gmx trjconv -s "$TPR" -f md_nojump.xtc -n temp_prep.ndx -o md_noPBC.xtc -fit rot+trans

    echo "--> Extracting reference PDB and matched TPR from frame 0..."
    printf "%s\n" "$EXTRACT_GROUP" | \
        gmx trjconv -s "$TPR" -f md_noPBC.xtc -n temp_prep.ndx -o protein_clean.pdb -dump 0
    printf "%s\n" "$EXTRACT_GROUP" | \
        gmx convert-tpr -s "$TPR" -n temp_prep.ndx -o protein_clean.tpr
    rm -f temp_prep.ndx

    # ----------------------------------------------------
    # Step 2: Build Custom Index Directly from PDB
    # ----------------------------------------------------
    echo "--> [4/5] Building index_custom.ndx directly from protein_clean.pdb..."

    # Detect chains that actually contain genuine PROTEIN amino acids
    # while-read instead of mapfile: macOS ships bash 3.2, which has no mapfile.
    CHAINS=()
    while IFS= read -r c; do CHAINS+=("$c"); done < <(awk '
        /^ATOM/ {
            res = substr($0, 18, 3)
            ch = substr($0, 22, 1)
            if (res ~ /^(ALA|ARG|ASN|ASP|CYS|GLN|GLU|GLY|HIS|ILE|LEU|LYS|MET|PHE|PRO|SER|THR|TRP|TYR|VAL|ACE|NME|HSD|HSE|HSP|HID|HIE|HIP|CYX|CYM)$/) {
                if (ch != " " && ch != "") print ch
            }
        }' protein_clean.pdb | sort -u)

    NUM_CHAINS=${#CHAINS[@]}

    # Start index with standard groups from the cleaned structure
    printf "q\n" | gmx make_ndx -f protein_clean.pdb -o index_custom.ndx > /dev/null 2>&1

    # Write individual chain groups for genuine protein subunits
    for ch in "${CHAINS[@]}"; do
        atoms_prot=$(awk -v c="$ch" '/^ATOM/ && substr($0, 22, 1) == c {print $2}' protein_clean.pdb)
        atoms_bb=$(awk -v c="$ch" '/^ATOM/ && substr($0, 22, 1) == c && ($3 ~ /^(N|CA|C|O)$/) {print $2}' protein_clean.pdb)
        atoms_ca=$(awk -v c="$ch" '/^ATOM/ && substr($0, 22, 1) == c && $3 == "CA" {print $2}' protein_clean.pdb)

        format_ndx_group "index_custom.ndx" "Chain_${ch}" $atoms_prot
        format_ndx_group "index_custom.ndx" "BB_Chain_${ch}" $atoms_bb
        format_ndx_group "index_custom.ndx" "CA_Chain_${ch}" $atoms_ca
    done

    # Build Dimer AB if genuine protein chains A and B both exist
    if [[ " ${CHAINS[*]} " =~ " A " ]] && [[ " ${CHAINS[*]} " =~ " B " ]]; then
        atoms_bb_ab=$(awk '/^ATOM/ && (substr($0, 22, 1) == "A" || substr($0, 22, 1) == "B") && ($3 ~ /^(N|CA|C|O)$/) {print $2}' protein_clean.pdb)
        atoms_ca_ab=$(awk '/^ATOM/ && (substr($0, 22, 1) == "A" || substr($0, 22, 1) == "B") && $3 == "CA" {print $2}' protein_clean.pdb)

        format_ndx_group "index_custom.ndx" "BB_Dimer_AB" $atoms_bb_ab
        format_ndx_group "index_custom.ndx" "CA_Dimer_AB" $atoms_ca_ab
    fi

    # Build dedicated Ligand groups if present
    if [ "$HAS_LIGAND" = true ]; then
        # Match the residue name only (cols 18-21): metal cofactors are HETATM too and must not join the ligand RMSD
        atoms_lig_all=$(awk -v lname="$LIG_GROUP_NAME" '/^(ATOM|HETATM)/ { r = substr($0, 18, 4); gsub(/ /, "", r); if (r == lname) print substr($0, 7, 5) + 0 }' protein_clean.pdb)
        atoms_lig_heavy=$(awk -v lname="$LIG_GROUP_NAME" '/^(ATOM|HETATM)/ { r = substr($0, 18, 4); gsub(/ /, "", r); a = substr($0, 13, 4); gsub(/ /, "", a); if (r == lname && a !~ /^H/) print substr($0, 7, 5) + 0 }' protein_clean.pdb)

        format_ndx_group "index_custom.ndx" "Ligand" $atoms_lig_all
        format_ndx_group "index_custom.ndx" "Ligand_Heavy" $atoms_lig_heavy
    fi

    # ----------------------------------------------------
    # Step 3: Run Analysis Calculations (Zero Feature Loss)
    # ----------------------------------------------------
    echo "--> [5/5] Calculating Trajectory Metrics..."

    # ----------------------------------------------------
    # CASE A: PROTEIN MONOMER SYSTEM (1 Protein Chain)
    # ----------------------------------------------------
    if [[ $NUM_CHAINS -le 1 ]]; then
        echo "    System identified as PROTEIN MONOMER."
        echo "    Calculating Monomer RMSD, RMSF & Rg..."
        printf "Backbone\nBackbone\n" | gmx rms -s protein_clean.tpr -f md_noPBC.xtc -n index_custom.ndx -o rmsd_backbone.xvg -tu ns
        printf "C-alpha\n" | gmx rmsf -s protein_clean.tpr -f md_noPBC.xtc -n index_custom.ndx -o rmsf_calpha.xvg -res
        printf "Backbone\n" | gmx gyrate -s protein_clean.tpr -f md_noPBC.xtc -n index_custom.ndx -o gyrate_backbone.xvg

    # ----------------------------------------------------
    # CASE B: PROTEIN OLIGOMER SYSTEM (Dimers, Trimers, Tetramers)
    # ----------------------------------------------------
    else
        echo "    System identified as PROTEIN OLIGOMER (${NUM_CHAINS} chains: ${CHAINS[*]})."
        echo "    Calculating Complex & Subunit Metrics..."

        # 1. Total Complex Backbone RMSD & C-alpha RMSF
        printf "Backbone\nBackbone\n" | gmx rms -s protein_clean.tpr -f md_noPBC.xtc -n index_custom.ndx -o rmsd_complex.xvg -tu ns
        printf "C-alpha\n" | gmx rmsf -s protein_clean.tpr -f md_noPBC.xtc -n index_custom.ndx -o rmsf_complex.xvg -res

        # 2. Individual Chain Internal Backbone RMSD & Gyration
        for ch in "${CHAINS[@]}"; do
            printf "BB_Chain_%s\nBB_Chain_%s\n" "$ch" "$ch" | \
                gmx rms -s protein_clean.tpr -f md_noPBC.xtc -n index_custom.ndx -o "rmsd_chain_${ch}.xvg" -tu ns
            printf "BB_Chain_%s\n" "$ch" | \
                gmx gyrate -s protein_clean.tpr -f md_noPBC.xtc -n index_custom.ndx -o "gyrate_chain_${ch}.xvg"
        done

        # 3. Inter-Chain Relative RMSDs (Cross-chain Dimer Fitting: All Permutations)
        for chain_ref in "${CHAINS[@]}"; do
            for chain_target in "${CHAINS[@]}"; do
                if [[ "$chain_ref" != "$chain_target" ]]; then
                    printf "BB_Chain_%s\nBB_Chain_%s\n" "$chain_ref" "$chain_target" | \
                        gmx rms -s protein_clean.tpr -f md_noPBC.xtc -n index_custom.ndx \
                        -o "rmsd_chain_${chain_target}_wrt_${chain_ref}.xvg" -tu ns
                fi
            done
        done

        # 4. Joint Dimer AB Specific Profiles (if chains A and B are present)
        if [[ " ${CHAINS[*]} " =~ " A " ]] && [[ " ${CHAINS[*]} " =~ " B " ]]; then
            printf "BB_Dimer_AB\nBB_Dimer_AB\n" | \
                gmx rms -s protein_clean.tpr -f md_noPBC.xtc -n index_custom.ndx -o rmsd_dimer_AB.xvg -tu ns
            printf "CA_Dimer_AB\n" | \
                gmx rmsf -s protein_clean.tpr -f md_noPBC.xtc -n index_custom.ndx -o rmsf_dimer_AB.xvg -res
        fi

        # 5. Complex Radius of Gyration
        printf "Backbone\n" | gmx gyrate -s protein_clean.tpr -f md_noPBC.xtc -n index_custom.ndx -o gyrate_complex.xvg
    fi

    # ----------------------------------------------------
    # CASE C: LIGAND-SPECIFIC CALCULATIONS (If Ligand is Present)
    # ----------------------------------------------------
    if [ "$HAS_LIGAND" = true ]; then
        echo "    Executing Ligand-specific Calculations for '$LIG_GROUP_NAME'..."

        # A) In-Pocket Positional Drift (Fit to Protein Backbone, calculate Ligand drift)
        printf "Backbone\nLigand_Heavy\n" | \
            gmx rms -s protein_clean.tpr -f md_noPBC.xtc -n index_custom.ndx -o rmsd_ligand_pocket_drift.xvg -tu ns

        # B) Ligand Internal Conformational RMSD (Fit to Ligand, calculate Ligand)
        printf "Ligand_Heavy\nLigand_Heavy\n" | \
            gmx rms -s protein_clean.tpr -f md_noPBC.xtc -n index_custom.ndx -o rmsd_ligand_internal.xvg -tu ns

        # C) Ligand Radius of Gyration
        printf "Ligand\n" | \
            gmx gyrate -s protein_clean.tpr -f md_noPBC.xtc -n index_custom.ndx -o gyrate_ligand.xvg
    fi

    # Clean intermediate files
    rm -f md_clustered.xtc md_nojump.xtc

    popd > /dev/null
    echo "[DONE] Finished processing $TARGET_DIR"
    echo ""
}

# ----------------------------------------------------
# Directory Dispatcher
# ----------------------------------------------------
TARGETS=("$@")
if [[ ${#TARGETS[@]} -eq 0 ]]; then
    AUTO_DIRS=()
    for d in */; do
        d_clean="${d%/}"
        if [[ -f "$d_clean/md.tpr" && -f "$d_clean/md.xtc" ]]; then
            AUTO_DIRS+=("$d_clean")
        fi
    done

    if [[ ${#AUTO_DIRS[@]} -gt 0 ]]; then
        TARGETS=("${AUTO_DIRS[@]}")
    else
        TARGETS=("${DEFAULT_DIRS[@]}")
    fi
fi

for DIR in "${TARGETS[@]}"; do
    process_directory "$DIR"
done

echo "All specified trajectories successfully analyzed."
