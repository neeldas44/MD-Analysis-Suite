# MDAnalysis Suite (GROMACS-GUI) — GROMACS Trajectory Analysis & MM-PBSA/MM-GBSA GUI

**MDAnalysis Suite** (GROMACS-GUI) is a free, cross-platform desktop GUI (Windows, Linux, macOS) that automates
post-processing of **GROMACS molecular dynamics (MD) simulations**: PBC correction, **RMSD, RMSF,
radius of gyration (Rg), SASA**, protein–ligand and protein–protein **contacts (hydrogen bonds,
salt bridges, hydrophobic)**, and **MM-PBSA / MM-GBSA binding free energy** with
[gmx_MMPBSA](https://github.com/Valdes-Tresanco-MS/gmx_MMPBSA), ending in publication-quality
figures and an automated report (Markdown, LaTeX, Word).

Point it at one simulation folder or a parent folder holding many runs. It finds the production
trajectory, works out the system type (apo protein, protein–ligand complex, homo-/hetero-oligomer)
and runs the whole pipeline in batch. No scripting needed.

> Keywords: GROMACS analysis GUI, MD trajectory analysis tool, gmx_MMPBSA GUI, MM-PBSA calculation,
> MM-GBSA binding free energy, protein-ligand MD analysis, RMSD RMSF plot, SASA calculation,
> hydrogen bond analysis, molecular dynamics post-processing, drug discovery, computational biology.

---

## Features

| Step | Module | Output |
|---|---|---|
| 0 | GROMACS PBC fix & prep (`trjconv -pbc cluster / nojump / fit`) | `md_noPBC.xtc`, `protein_clean.pdb/.tpr`, `index_custom.ndx`, `.xvg` metrics |
| 1 | RMSD (backbone, ligand pocket drift, ligand internal) | `plot_rmsd_publication.png/.pdf`, CSV |
| 2 | RMSF per residue (per chain) | `plot_rmsf_publication.png/.pdf`, CSV |
| 3 | Radius of gyration (+ principal axes) | `plot_gyrate_publication.png/.pdf`, CSV |
| 4 | Global SASA (complex, isolated protein, ligand, per chain) | SASA plots, time-series CSV |
| 5 | Key-residue SASA & burial by ligand | per-residue burial table and plots |
| 6 | Non-MM contacts: H-bonds, salt bridges, hydrophobic | contact occupancy plots, top-pairs card |
| 6b | Membrane properties: area per lipid, thickness, chain order, protein depth | `plot_membrane_properties.png/.pdf`, `membrane_summary.txt`, CSVs |
| 6c | Channel pore profile with **CHAP**: radius, hydrophobicity, water density | `plot_pore_profile.png/.pdf`, `pore_summary.txt`, `pore_lining_residues.csv` |
| 6d | Free-energy landscape: G = −kT ln(P/P<sub>max</sub>) over RMSD and R<sub>g</sub> | `plot_fel.png/.pdf`, `fel_summary.txt` |
| 6e | Secondary structure over time (DSSP, Kabsch–Sander via mdtraj) | `plot_dssp.png/.pdf`, `dssp_per_residue.csv`, `dssp_timeline.csv`, `dssp_summary.txt` |
| 6f | Essential dynamics: PCA of the C<sub>α</sub> covariance matrix | `plot_pca.png/.pdf`, `pca_projections.csv`, `pca_eigenvalues.csv`, `pca_summary.txt` |
| 6g | Conformational clustering with representative structures | `plot_clusters.png/.pdf`, `cluster_summary.csv`, `cluster_N_representative.pdb` |
| 7 | **gmx_MMPBSA** (MM-GBSA + MM-PBSA, per-residue decomposition) | `*_FINAL_RESULTS_MMPBSA.dat`, `*_ENERGIES.csv`, `*_DECOMP_MMPBSA.dat` |
| 8 | MM per-residue decomposition plot | energetic hotspot plots |
| 9–10 | Thermodynamic report | `.md`, `.tex`, `.docx` |
| 11 | Master 4-panel summary figure | `System_master_ppi_summary.png/.pdf` |

- **System auto-detection:** monomer, homo-/hetero-dimers to hexamers, ligands and cofactors.
- **Batch mode:** queue many simulation folders and run them all in one go.
- **Editable MM-PBSA parameters:** frame window (frame numbers or times such as `20ns`), interval,
  `igb`, salt concentration, dielectric constants, decomposition cutoff.
- **Choose the receptor and ligand chains** for MM-PBSA, by chain letter or by the chain IDs /
  CHARMM-GUI segment names (PROA, PROB…) of your pre-simulation PDB, with a **dry run** to check
  the split before spending hours on gmx_MMPBSA.
- **Cofactors kept:** every organic ligand (e.g. PLP) and metal cofactor (Zn²⁺, Mg²⁺, Fe…) stays in
  the processed trajectory, and each metal moves with the protein chain it is bound to.
- **One-click engine setup:** the **[Setup MM-PBSA Engine]** button installs GROMACS + gmx_MMPBSA
  + AmberTools into `~/.md_analysis_suite` with Micromamba (inside WSL2 on Windows).
- **Customisable:** edit any analysis module from the GUI (**Edit Module Code…**). Overrides are
  saved in `~/.md_analysis_suite/custom_engines`.

---

## Installation

### Option A — Standalone app (no Python needed)

Download the archive for your OS from the
[**latest release**](https://github.com/neeldas44/MD-Analysis-Suite/releases/latest) and
extract it. **Keep the folder together** — the executable loads the rest of the app from
beside it, so moving it out on its own will not start.

| OS | File | How to run |
|---|---|---|
| Windows 10/11 (x64) | `MD_Analysis_Suite-Windows-x64.zip` | Extract, then run `MD_Analysis_Suite\MD_Analysis_Suite.exe`. If SmartScreen warns, choose *More info → Run anyway*. |
| Linux (x64) | `MD_Analysis_Suite-Linux-x64.zip` | `unzip`, then `chmod +x MD_Analysis_Suite/MD_Analysis_Suite && ./MD_Analysis_Suite/MD_Analysis_Suite` |
| macOS (Apple Silicon) | `MD_Analysis_Suite-macOS-arm64.zip` | Unzip, then right-click → *Open* the first time (the app is unsigned). Or run `xattr -dr com.apple.quarantine MD_Analysis_Suite.app`. |

From v1.0.7 the app ships as a folder rather than a single file. A one-file build had to
unpack ~200 MB to a temp directory before Python started, which is several seconds of
nothing on screen; unpacked already, it starts in about a third of the time and the
loading screen appears almost at once.

The RMSD, RMSF, Rg, SASA, contact, plotting and report modules work immediately. **Step 0
(GROMACS prep) and Step 7 (gmx_MMPBSA) need GROMACS and gmx_MMPBSA.** Install them as below.

### Install GROMACS + gmx_MMPBSA (for Step 0 and MM-PBSA)

**Easiest:** open the app and click **[Setup MM-PBSA Engine]**. It installs everything into
`~/.md_analysis_suite/mamba/envs/mmpbsa`, and the pipeline finds it there automatically.

- **Windows:** both tools run inside **WSL2**. The setup button enables WSL2 + Ubuntu if needed
  (this may ask for administrator rights and a reboot), then installs the engine inside Ubuntu.
  Or set it up yourself in PowerShell:
  ```powershell
  wsl --install -d Ubuntu
  ```
- **Linux:** needs `curl`, `bzip2` and `bash`. Nothing else.
- **macOS:** the same as Linux. On Apple Silicon the setup falls back to Rosetta (`osx-64`) packages
  where native ARM builds are missing.

**Manual install (any OS, or inside WSL2):**
```bash
conda create -n mmpbsa -c conda-forge python=3.11 gmx_mmpbsa ambertools gromacs
conda activate mmpbsa
```
The app also finds `gmx_MMPBSA` on your `PATH` or in common conda locations (`~/miniconda3`,
`~/anaconda3`, `~/miniforge3`).

### Option B — Run from source

Requires Python 3.10+ with Tkinter.

```bash
git clone https://github.com/neeldas44/MD-Analysis-Suite.git
cd MD-Analysis-Suite
python -m pip install -r requirements.txt
python md_analysis_suite_win.py
```

- **Linux:** install Tk first (`sudo apt install python3-tk` on Debian/Ubuntu, `sudo dnf install python3-tkinter` on Fedora).
- **macOS:** use the python.org installer or `brew install python-tk`.

From source, the GUI runs the `.py` modules next to it, so edits take effect at once.

#### Qt front end

The Qt front end is what the released executable now contains:

```bash
python -m pip install PySide6
python md_analysis_suite_qt.py [RUN_FOLDER]
```

It runs the same engines through the same contract and reads the module list from
`md_analysis_suite_win.py`, so the two front ends cannot disagree about which analyses
exist. It is a `QWidget` (`analysis_widget.AnalysisWidget`) with a thin window around it,
so another Qt program can embed the analysis view instead of launching a separate window,
and it is the only front end that can restyle a finished figure.

MM-PBSA engine setup and its parameter editor have not been rebuilt in Qt. Rather than
drop them from the release, "Setup MM-PBSA Engine" offers to open the classic Tk window,
which the executable also contains:

```bash
python md_analysis_suite_qt.py --classic     # or: MD_Analysis_Suite.exe --classic
python md_analysis_suite_win.py              # the same window, from source
```

It opens as a separate process, so the Qt window stays usable. Embedded in another
program the offer is not made, because relaunching would start the host, not this app.

### Build the standalone app yourself

```bash
python build.py exe      # packs the modules in, runs PyInstaller on the Qt app, then restores the source
```
The result is in `dist/`. `python build.py check` verifies that every module is present.

The engines are unpacked to a temporary folder and run through `runpy`, so PyInstaller
cannot see what they import. Everything they need is listed in `ENGINE_IMPORTS` in
`build.py`; an engine that gains a dependency needs it added there, or the frozen app will
fail only when someone ticks that step. The release workflow calls `build.py` rather than
repeating the PyInstaller command, so there is one place to change.
Pushing a `v*` tag makes GitHub Actions build the Windows, Linux and macOS binaries and attach
them to a release.

---

## Quick start

1. **Prepare your simulation folder.** For the full pipeline, use the standard GROMACS names:
   ```
   my_complex/
   ├── md.tpr      # production run input
   ├── md.xtc      # production trajectory
   ├── md.gro      # final structure
   └── topol.top   # topology (needed for MM-PBSA; toppar/ also searched)
   ```
   Other names work too: the app picks the production files automatically, and for restarted
   runs it prefers the joined trajectory (e.g. `md_200ns_full.xtc` over `md.xtc` /
   `md_continue.xtc`). Check the chosen files in the folder list, and use **Edit Selected Files**
   to change them. Stage 0 processes exactly the files shown there.
2. **Add folders:** click **+ Add Folder (Auto-Discover)** and choose one run, or a parent folder to queue every
   run inside it. Wildcards (`*.xtc`, `*.tpr`) pick production files automatically and skip
   em/nvt/npt.
3. **Pick the modules** you want. Use **Post-MMPBSA** to replot existing results without
   re-running gmx_MMPBSA.
4. Click **Run Batch Pipeline**. If MM-PBSA is selected, a parameter dialog opens first. Set the
   frame window there, for example `startframe=1`, `endframe=50ns`, `interval=10`.
5. Results (PNG + PDF figures, CSVs, reports) are written into each simulation folder.

**Tip:** check that your ligand stays bound before trusting MM-PBSA. A large *Ligand In-Pocket
Drift* RMSD (several nm) means it left the pocket. In that case, restrict the MM-PBSA window to
the bound part of the trajectory.

---

## Opening on a run folder

Both front ends accept a run folder, or a parent of several, as an argument:

```bash
MD_Analysis_Suite.exe /path/to/run
```

The folders are discovered and queued at startup, so a program that has just finished a
simulation can hand the run straight over instead of leaving you to browse back to it. A
path that holds no trajectory and topology is reported in the console rather than as a
pop-up, since on startup it came from a program rather than from someone choosing it.

## Viewing the figures

**View Plots** shows every `.png` the selected runs produced as thumbnails; click one for
full size. With nothing selected it shows the figures from every queued run, which is the
quick way to compare the same analysis across a batch.

### Restyling a figure (Qt front end)

Each thumbnail offers **Edit colours & fonts**, which reopens the figure itself rather than
the image: series colours, the colormap on a landscape, the heading, titles, axis and
legend text, and font sizes. The legend follows a colour change. Saving rewrites the PNG and
the PDF beside it with the options the module used, so nothing is cropped or downsampled.

Only the styling changes; the numbers behind the figure are never touched. A plot is
editable only if its figure was captured while the module ran, so re-run a module to make
its figures editable, and modules that draw inside their own environment — Membrane
Properties and Channel Pore Profile — are marked *not editable*.

The captured figures live under `~/.md_analysis_suite/figcache`, deliberately not in the run
folder: they are Python pickles, and a pickle that travelled with a shared run folder could
run code on whoever opened it.

## Membranes and channels

Two optional steps work on the **whole system** (`md.xtc` + `md.tpr`/`md.gro`), not on the
protein-only files Stage 0 writes, so they run with or without Stage 0. Both are off by default
and each needs one extra environment, installed once:

```bash
micromamba create -n memb -c conda-forge python=3.11 mdanalysis lipyphilic matplotlib pandas
micromamba create -n chap -c bioconda -c conda-forge chap_mddb
```
Use the app's own root prefix (`export MAMBA_ROOT_PREFIX=~/.md_analysis_suite/mamba`), and run
both **inside WSL2** on Windows. If an environment is missing, the step prints this command and stops.

### Membrane Properties

Area per lipid and bilayer thickness over time, acyl-chain order parameters, and how deep the
protein sits relative to the midplane. Lipid naming is read from the structure, so **CHARMM36**
(`POPC`, `CHL1` ...), **AMBER Lipid21** (head and tails as separate residues: `PC`, `PA`, `OL`) and
**Martini 3** all work. Order parameters pair each chain carbon with its hydrogens by distance, so
no per-force-field hydrogen table is needed; Martini uses bead-to-bead vectors instead.

Checked against a POPC bilayer: area per lipid 64.8 ± 0.4 Å², P–P thickness 38.3 Å, against
experimental 64.3 Å² and ~39 Å ([Kučerka et al. 2011](https://doi.org/10.1016/j.bbamem.2011.07.022)).
The order-parameter dip at the oleoyl C9=C10 double bond comes out as it should.

Area per lipid is the box area divided by the lipids in one leaflet, so an **embedded protein's
cross-section is counted as lipid area**, and the number is meaningless for a micelle, a monolayer
or a strongly curved patch. Use a Voronoi method (lipyphilic) if you need per-lipid areas.

### Channel Pore Profile (CHAP)

For ion channels, transporters and any pore. The trajectory is first made whole and protein-centred
(`gmx trjconv -pbc mol -center`), then [CHAP](https://www.channotation.org) traces the permeation
pathway and reports along it: pore radius, the hydrophobicity of the lining, and water density —
which is what shows a **hydrophobic gate** (a stretch wide enough for water but empty of it).
Outputs include the radius profile with the 1.4 Å water radius marked, the narrowest-point radius
over time, and a table of pore-lining residues. CHAP's own `chap/chap_out.obj` opens in a 3D viewer.

- **Selection:** the pathway is traced through `Protein` by default. Set `CHAP_SEL_PATHWAY` to a
  GROMACS selection (e.g. `chain A or chain B`) for one channel in a larger system, and
  `CHAP_EXTRA_ARGS` for CHAP's own flags.
- If CHAP stops with *"radius at initial probe position is infinite"*, the probe started outside
  the protein: the selection is wrong, or that protein has no pore.
- CHAP ships GROMACS 2025 and cannot read a 2026 `.tpr`, which is why it is given the `.gro`.

CHAP: [Klesse, Rao, Sansom & Tucker, *J Mol Biol* **431**:3353 (2019)](https://doi.org/10.1016/j.jmb.2019.06.003).

---

## Structure, motion and shape

Three analyses that read the trajectory directly rather than GROMACS `.xvg` output, so they
need Stage 0's `md_noPBC.xtc` and `protein_clean.pdb/.gro` but no GROMACS install.

**Secondary structure (DSSP).** Answers what RMSD cannot: a protein can hold a steady RMSD
while a helix quietly unwinds. The assignment is mdtraj's Kabsch–Sander implementation, so
no external `dssp` binary is needed. Compare *structured start* and *structured end* in
`dssp_summary.txt` to see whether structure was lost over the run.

Residues are taken to be chain if they have a C<sub>α</sub>, not if their name is on a list.
This matters for constant-pH topologies, where titratable residues are renamed (`ASPT`,
`GLUT`, `HSPT`, `LYST`, `ARGT`): the name-based selector drops them, which breaks the
backbone into fragments and badly understates helix and sheet. Any such names are reported
in the summary.

**Essential dynamics (PCA).** The trajectory is superposed on its own average, the
covariance matrix of the C<sub>α</sub> coordinates is diagonalised, and the frames are
projected onto the leading eigenvectors — the construction `gmx covar` and `gmx anaeig`
use, with numpy doing the eigendecomposition. A high PC1 share means one collective motion
dominates. `pca_projections.csv` can serve as the axes of a free-energy landscape, which is
a more usual pair than RMSD and R<sub>g</sub>.

**Conformational clustering.** Groups frames by pairwise C<sub>α</sub> RMSD (mdtraj) with
average linkage (scipy), and writes each cluster's representative as a PDB. The
representative is the medoid — the member with the lowest mean RMSD to the rest — so it is
a real frame, never an average of several. Set `MD_CLUSTER_CUTOFF` (nm, default `0.2`) to
group more or less loosely; many tiny clusters mean the run never settled. Long
trajectories are strided to keep the distance matrix in memory, and the summary says by how
much.

## Choosing the receptor and ligand for MM-PBSA

By default (`auto`) the split depends on the system:

| System | Receptor | Ligand |
|---|---|---|
| Protein + small molecule | all protein chains | the small molecule(s) |
| 2 chains | chain A | chain B |
| 4 chains | A + B | C + D |
| 3, 5, 6… chains | chain A | all other chains |

For protein–protein complexes, set the split yourself in the MM-PBSA dialog:

| Field | Example | Meaning |
|---|---|---|
| `receptor_chains` | `PROB,PROC,PLP` | Chains (and organic cofactors by residue name) in the receptor |
| `ligand_chains` | `PROA,PROF` | Chains in the ligand |
| `reference_pdb` | `step3_input.pdb` | PDB in each folder whose chain IDs / segment names you are using |
| `dry_run` | `yes` | Show the split and write `mmpbsa.in` + `mmpbsa_index.ndx`, but do not run gmx_MMPBSA |

- **Chain names:** GROMACS renames chains A, B, C… in topology order. Either type those letters,
  or set `reference_pdb` to the PDB you built the simulation from and use its names. CHARMM-GUI
  PDBs have no chain IDs, so their segment names (PROA, PROB…) are used.
- **Use the right reference:** chains are matched by order and checked by residue count. A PDB
  that doesn't match the simulation (e.g. the original crystal structure) stops with a table
  marking each mismatch.
- **Metals** (Zn²⁺, Mg²⁺…) are attached automatically to the chain they sit closest to and go
  wherever that chain goes; you don't need to list them.
- **Organic cofactors** (e.g. PLP) must be listed by residue name. Any that aren't are left out of
  the energy, and the log says so.
- The dialog values apply to every folder in the batch, so batch together only systems with the
  same chain layout.

**Example: SufT as the ligand** (CHARMM-GUI systems, `reference_pdb = step3_input.pdb`):

| System | `receptor_chains` | `ligand_chains` |
|---|---|---|
| SufU(Zn)–SufT₂ (PROA = SufU, PROB/PROC = SufT) | `PROA` | `PROB,PROC` |
| SufS₂–SufU₂–SufT₂ hexamer (PROB/PROC = SufS, PROD/PROE = SufU, PROA/PROF = SufT) | `PROB,PROC,PROD,PROE,PLP` | `PROA,PROF` |

Run once with `dry_run = yes` and check the *Group 0 (Receptor)* / *Group 1 (Ligand)* lines in the
log, then run again with `dry_run = no`.

---

## Troubleshooting

| Problem | Fix |
|---|---|
| "gmx_MMPBSA not found" | Click **[Setup MM-PBSA Engine]**, or install it as shown above. On Windows it must be installed **inside WSL2**. |
| Stage 0 skipped ("Missing …") | Check the files chosen in the folder list, and fix them with **Edit Selected Files**. |
| Stage 0 skipped ("already PBC-processed") | The selected trajectory is a `*noPBC*` file. Select the raw production `.xtc` to re-run Stage 0. |
| MM-PBSA: "'X' is not a chain or residue here" | Use the chain letters or reference names the error lists, or set `reference_pdb`. |
| MM-PBSA: reference "MISMATCH" table | `reference_pdb` is not the structure you simulated. Use the PDB the topology was built from (e.g. CHARMM-GUI `step3_input.pdb`). |
| Stage 0 says outputs already exist | Delete `protein_clean.*` and the `*.xvg` files in the folder to force re-processing. |
| macOS: "app is damaged / can't be opened" | `xattr -d com.apple.quarantine MD_Analysis_Suite`, then open it again. |
| Linux: `No module named tkinter` (source install) | `sudo apt install python3-tk` |
| Summary figure shows "No *_ENERGIES.csv Found" | MM-PBSA did not finish or failed. Check `*_mmpbsa.log` in the folder. |

---

## Free-energy landscape

The **Free-Energy Landscape** step reuses the RMSD and radius-of-gyration files Stage 0 already
writes, so it needs no extra input and runs in seconds.

G = −kT ln(P/P<sub>max</sub>), which puts the deepest basin at 0 and makes every other point a
relative cost. The scale is kT unless you set `MD_FEL_TEMPERATURE` to a temperature in kelvin, which
switches the colour bar to kJ/mol:

```bash
set MD_FEL_TEMPERATURE=310.15     # Windows
export MD_FEL_TEMPERATURE=310.15  # Linux/macOS
```

It picks the first file it finds — `rmsd_complex.xvg`, `rmsd_tetramer.xvg`, `rmsd_dimer_AB.xvg`,
`rmsd_backbone.xvg`, `rmsd.xvg`, and the matching `gyrate_*.xvg` — so the whole assembly is used
when one exists. `fel_summary.txt` records where the deepest basin sits and how much of the sampled
area lies within 1 kT (or 1 kJ/mol) of it.

### Plot style

The header has a **Plot Style** box with two choices, applied to every step of the run:

| Style | What it looks like |
|---|---|
| **Modern** (default) | the `mdviz` look — no top/right frame, light grey axes and labels, soft grid |
| **Classic** | matplotlib's own defaults, which is how every figure before v1.0.4 was drawn |

**RMSD** and **RMSF** change layout with the setting, not just colours:

| Step | Modern | Classic |
|---|---|---|
| RMSD | `plot_rmsd_publication` = whole assembly in a large panel beside a per-chain grid; cross-chain drift and ligand RMSD get their own files (`plot_rmsd_crosschain`, `plot_rmsd_ligand`), each with a marginal distribution | one figure with up to three panels (a/b/c) and per-series means in the legend |
| RMSF | one panel per chain on a shared y-scale, with the curve filled | all chains on one axes, with the SufT secondary-structure banner |

Everything else (free-energy landscape aside) changes only through matplotlib's rcParams, so a step
that hard-codes its own colours, fonts or grid keeps them; what changes there is the frame, the axis
colours and the grid. Outside the GUI, set `MD_PLOT_STYLE=classic` to get the same effect.

Two details worth knowing: the per-chain means that Classic prints in the RMSD legend are in
`rmsd_summary_statistics.csv` either way, and the secondary-structure banner is SufT-specific, so it
only ever appears in Classic and only for systems of that length.

Each step now starts from a clean rcParams baseline, so the figure font multiplier no longer
compounds from one step to the next within a run.

Plotting lives in `mdviz.py`, a small shared module: the palette, the figure style, and chart
helpers (`fel`, `rmsd_panel`, `rmsf_grid`, `rmsd_matrix`, `timeseries`, `stacked_area`,
`contact_network`, `occupancy_bars`). Running `python mdviz.py` executes a self-check on synthetic
data. Its `xvg()` reader converts ps to ns and drops frames that fall off the dominant time grid, so
a restart saved at a finer interval no longer over-weights that window in a histogram or landscape.
Comparing systems side by side (`mdviz.fel({"WT": (...), "T58A": (...)})`) shares one bin grid and
one colour scale across the panels; the per-folder step plots one system at a time.

---

## Changelog

### v1.0.6
- **New:** Qt front end, and it is what the released binary now contains. Built as a `QWidget`,
  so another Qt program can embed the analysis view instead of launching a window. The step list
  and folder discovery are read from `md_analysis_suite_win.py`, so registering a step is
  unchanged and the two front ends cannot drift.
- **New:** Secondary structure over time (DSSP, Kabsch–Sander via mdtraj), essential dynamics
  (PCA of the C<sub>α</sub> covariance matrix) and conformational clustering with a real frame —
  the medoid — written out as the representative structure. All three read the trajectory through
  mdtraj and scipy, so they need no GROMACS install.
- **New:** Restyling a finished figure — colours, colormap, fonts and text — without re-running
  the analysis. The figure object is pickled at `savefig` time under your own data directory,
  never in the run folder, because unpickling a shared one would run code.
- **New:** A run folder can be passed on the command line, and View Plots shows a run's figures
  as thumbnails.
- **New:** `--classic` and a button to open the Tk window as a separate process, since MM-PBSA
  engine setup and its parameter editor have not been rebuilt in Qt.
- **New:** `--selftest` runs the engines headlessly and writes the outcome to a file; a windowed
  binary has no console, so starting the window proves only that Qt starts.
- **Fixed:** mdtraj's protein selector matches a whitelist of residue names, so constant-pH
  topologies — ASPT, GLUT, HSPT, LYST, ARGT — were not protein to it. On one run that dropped 44
  of 185 residues and broke the backbone into fragments: helix came out 12.7% against 25.0 and
  sheet 10.6% against 25.5. A residue is taken to be chain if it has a C<sub>α</sub>, and
  unfamiliar names are reported rather than passed over.
- **Fixed:** `name CA` also selects a calcium ion, which `.gro` files write as CA with no element
  to tell it apart. One diffusing ion could dominate PC1 or smear the RMSD matrix. A residue now
  has to carry N, CA and C.
- **Fixed:** times were divided by 1000 only when they looked large, so a run of a nanosecond or
  less was labelled and written to CSV as a thousand times its real length.
- **Fixed:** the eigenvalue table assumed twenty modes and raised on any peptide with fewer.
- **Fixed:** the release workflow repeated the PyInstaller command instead of calling `build.py`,
  which is how the two drifted apart. `scipy.ndimage`, `scipy.cluster.hierarchy`, PySide6 and
  scipy were all missing from the frozen build or `requirements.txt`, so a tag would have failed.

### v1.0.5
- **New:** Free-Energy Landscape step — G = −kT ln(P/P<sub>max</sub>) over RMSD and R<sub>g</sub>,
  with `MD_FEL_TEMPERATURE` for kJ/mol.
- **New:** `mdviz.py`, a shared plotting style and chart library the new step builds on. Existing
  steps keep their own plot layouts for now.
- **New:** Plot Style selector (Modern / Classic) in the header, or `MD_PLOT_STYLE=classic`. RMSD
  and RMSF switch layout with it; the other steps switch style only.
- **Fixed:** in a per-chain RMSF grid, chains of different lengths were cropped to the shortest
  because the panels shared one x-axis.
- **Fixed:** the figure font multiplier compounded across steps in a run, because each step
  inherited the previous step's rcParams.

### v1.0.4
- **New:** Membrane Properties — area per lipid, thickness, acyl-chain order parameters and protein
  insertion depth, for CHARMM36, AMBER Lipid21 and Martini 3 naming.
- **New:** Channel Pore Profile — pore radius, lining hydrophobicity and water density along the
  permeation pathway with CHAP, plus pore-lining residues.
- Both steps read the whole system, so they work with or without Stage 0, and each asks for its
  own environment (`memb`, `chap`) only when you first switch it on.

### v1.0.3
- **New:** choose the MM-PBSA receptor and ligand (`receptor_chains`, `ligand_chains`) by chain
  letter, by the chain IDs / segment names of a reference PDB, or by cofactor residue name.
- **New:** an MM-PBSA dry run (`dry_run = yes`) that shows the split and prepares the inputs
  without running gmx_MMPBSA.
- **Fixed:** Stage 0 kept only the first cofactor. It now keeps every organic ligand and metal
  cofactor (e.g. both PLPs and both Zn²⁺ of a SufS₂–SufU₂–SufT₂ hexamer).
- **Fixed:** Stage 0 always processed `md.xtc`. It now uses the files selected in the GUI, and the
  picker prefers joined trajectories of restarted runs.
- **Fixed:** metals followed no chain in MM-PBSA, and could even become the "ligand". Each is now
  attached to its nearest chain. SASA and contacts no longer count metals as ligands.
- **Fixed:** apo systems with `SOL` water could be mistaken for ligand complexes in Stage 0.
- **Fixed:** RMSF crashed (or showed only chains A+B) for systems with 3 or more chains.
- **Fixed:** the MM-PBSA dialog was clipped at Windows display scaling; it now sizes to its content.

### v1.0.2
- **Fixed:** the app showed *Not Responding* during SASA. SASA now runs in chunks and the GUI
  stays responsive.
- **Fixed:** an OpenMP race in mdtraj's SASA code randomly corrupted whole frames. Frames are now
  cross-checked and recomputed when the checks disagree.
- **New:** the MM-PBSA frame window accepts times (`20ns`) as well as frame numbers.
- **Fixed:** when gmx_MMPBSA fails, the MM-dependent steps are skipped instead of drawing empty
  figures.
- **New:** Step 0 GROMACS PBC prep runs from the GUI (through WSL2 on Windows, native bash on
  Linux/macOS), with live output.
- **Fixed:** the WSL2 command quoting, the bundled modules, the Windows line endings and the macOS
  bash 3.2 compatibility of Step 0.

### v1.0.1
- One-click MM-PBSA/WSL2 engine setup.

---

## Citation

If MD Analysis Suite helps your research, please cite this repository:

```
Das, S. MD Analysis Suite: a cross-platform GUI for GROMACS trajectory analysis and MM-PBSA/MM-GBSA
binding free energy. GitHub, https://github.com/neeldas44/MD-Analysis-Suite
```

Please also cite the tools it builds on:
[GROMACS](https://www.gromacs.org),
[gmx_MMPBSA](https://doi.org/10.1021/acs.jctc.1c00645) (Valdés-Tresanco et al., *J. Chem. Theory Comput.* 2021),
[AmberTools](https://ambermd.org/AmberTools.php) and
[MDTraj](https://doi.org/10.1016/j.bpj.2015.08.015) (McGibbon et al., *Biophys. J.* 2015).
