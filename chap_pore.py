"""Pore / permeation-pathway analysis of a channel or transporter with CHAP.

Runs in the simulation folder. Needs the 'chap' environment (bioconda chap_mddb)
and the app's own GROMACS, both under ~/.md_analysis_suite.

CHAP traces the permeation pathway through the protein and reports, along that
pathway: the pore radius, the hydrophobicity of the lining, and the water density
(which is what shows a hydrophobic gate - a dry stretch in a pore wide enough for
water). Outputs: chap/ (CHAP's own files), 3 or 4 figures, 2 CSVs and a summary.

CHAP: Klesse, Rao, Sansom & Tucker, J Mol Biol 431:3353 (2019).
"""

import json
import os
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# The GUI runs engines from a temp folder with the run folder as the working
# directory, so md_env.py is found next to this file, not on the usual path.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import md_env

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

OUT = "chap"
# CHAP writes energies as -FLT_MAX where it has no data.
NODATA = -3.0e38

WATER_RESNAMES = ("SOL", "WAT", "HOH", "TIP3", "TIP3P", "T3P", "SPC", "SPCE", "TIP4")


def fail(msg):
    print(f"Error: {msg}")
    sys.exit(1)


def pick(*names):
    for n in names:
        if os.path.isfile(n):
            return n
    return None


def water_selection(gro_path):
    """CHAP selection for water oxygens in this system, or None if there is no water.

    Water naming differs by force field (SOL/OW, WAT/O, TIP3/OH2), and CHAP stops
    with an error when a selection matches nothing, so read the real names.
    """
    oxy = {}
    with open(gro_path, errors="ignore") as fh:
        for i, line in enumerate(fh):
            if i < 2 or len(line) < 15:
                continue
            res = line[5:10].strip().upper()
            atom = line[10:15].strip()
            if res in WATER_RESNAMES and atom[:1] == "O":
                oxy.setdefault(res, atom)
                if len(oxy) > 2:
                    break
    if not oxy:
        return None
    res, atom = sorted(oxy.items())[0]
    return f"resname {res} and name {atom}"


def run(cmd, what):
    print(f"  $ {' '.join(str(c) for c in cmd[-1:])[:160]}")
    p = subprocess.run(cmd, text=True, capture_output=True, **md_env.POPEN_KW)
    if p.returncode != 0:
        tail = "\n".join((p.stderr or p.stdout or "").strip().splitlines()[-12:])
        fail(f"{what} failed:\n{tail}")
    return p


# ==============================================================================
# 1. Whole, centred trajectory for CHAP
# ==============================================================================
def prepare_trajectory(xtc, tpr):
    """gmx trjconv -pbc mol -center -> chap/whole.xtc + chap/whole.gro.

    A protein split across the periodic boundary has no pathway to trace, and the
    .gro keeps CHAP (GROMACS 2025) from having to read a newer .tpr.
    """
    gmx = md_env.find("mmpbsa", "gmx")
    if not gmx:
        fail("GROMACS not found. Click [Setup MM-PBSA Engine] in the app first.")
    whole = os.path.join(OUT, "whole.xtc")
    gro = os.path.join(OUT, "whole.gro")
    if os.path.isfile(whole) and os.path.isfile(gro):
        print(f"Using existing {whole} (delete {OUT}/ to redo it).")
        return whole, gro
    print("Making a whole, protein-centred trajectory (gmx trjconv -pbc mol)...")
    for out, extra in ((whole, []), (gro, ["-dump", "0"])):
        args = [gmx, "trjconv", "-s", md_env.to_posix(os.path.abspath(tpr)),
                "-f", md_env.to_posix(os.path.abspath(xtc)),
                "-o", md_env.to_posix(os.path.abspath(out)),
                "-pbc", "mol", "-center", *extra]
        # trjconv asks for the centring group, then the output group.
        line = "printf 'Protein\\nSystem\\n' | " + " ".join(
            "'" + str(a).replace("'", "'\\''") + "'" for a in args)
        cmd = md_env.command("mmpbsa", ["bash", "-c", line], cwd=os.getcwd())
        run(cmd, "gmx trjconv")
    return whole, gro


# ==============================================================================
# 2. CHAP
# ==============================================================================
def run_chap(xtc, gro, sel_pathway, extra_args):
    out_base = os.path.join(OUT, "chap_out")
    js = out_base + ".json"
    if os.path.isfile(js):
        print(f"Using existing {js} (delete it to re-run CHAP).")
        return js
    chap = md_env.find("chap", "chap")
    if not chap:
        fail("CHAP not found. Install it with:\n"
             "  micromamba create -n chap -c bioconda -c conda-forge chap_mddb\n"
             "(root prefix ~/.md_analysis_suite/mamba; inside WSL2 on Windows)")
    args = [chap, "-f", md_env.to_posix(os.path.abspath(xtc)),
            "-s", md_env.to_posix(os.path.abspath(gro)),
            "-sel-pathway", sel_pathway,
            "-out-filename", md_env.to_posix(os.path.abspath(out_base))]
    sel_solvent = water_selection(gro)
    if sel_solvent:
        args += ["-sel-solvent", sel_solvent]
        print(f"Water for the density profile: '{sel_solvent}'")
    else:
        print("No water found: the solvent-density profile will be empty.")
    args += extra_args
    print("Running CHAP (about 1-2 s per frame)...")
    _, log = md_env.stream(md_env.command("chap", args, cwd=os.getcwd()),
                           log_path=os.path.join(OUT, "chap.log"))
    if not os.path.isfile(js):
        if "radius at initial probe position is infinite" in log:
            fail("CHAP could not start inside a pore: the probe began outside the "
                 "protein.\nThis protein may have no pore, or the pathway selection "
                 "may be wrong.\nTry a tighter selection (e.g. only the channel "
                 "chains) or pass -pf-cutoff 1.0 via CHAP_EXTRA_ARGS.")
        tail = "\n".join(log.strip().splitlines()[-15:])
        fail(f"CHAP produced no JSON. Last lines of {OUT}/chap.log:\n{tail}")
    return js


# ==============================================================================
# 3. Figures and tables
# ==============================================================================
def clean(series):
    a = np.asarray(series, dtype=float)
    a[a <= NODATA] = np.nan
    return a


def plot_profile(prof, n_frames):
    s = np.asarray(prof["s"], dtype=float) * 10.0          # nm -> A
    r = clean(prof["radiusMean"]) * 10.0
    sd = clean(prof["radiusSd"]) * 10.0
    phob = clean(prof["pfHydrophobicityMean"])
    dens = clean(prof["densityMean"])

    panels = 3 if np.nansum(dens) > 0 else 2
    fig, axes = plt.subplots(panels, 1, figsize=(7.0, 2.6 * panels), sharex=True)

    ax = axes[0]
    ax.plot(s, r, color="#1f77b4", lw=1.8)
    if n_frames > 1:
        ax.fill_between(s, r - sd, r + sd, color="#1f77b4", alpha=0.20, lw=0)
    # 1.4 A is the radius of a water molecule: below it no water passes.
    ax.axhline(1.4, color="#d62728", ls="--", lw=1.1)
    ax.text(s[0], 1.5, " water radius (1.4 $\\AA$)", color="#d62728", fontsize=8, va="bottom")
    i = int(np.nanargmin(r))
    ax.plot(s[i], r[i], "v", color="#d62728", ms=7)
    ax.annotate(f"{r[i]:.2f} $\\AA$", (s[i], r[i]), textcoords="offset points",
                xytext=(6, -11), fontsize=8, color="#d62728")
    ax.set_ylabel("Pore radius ($\\AA$)")
    ax.set_ylim(bottom=0)

    ax = axes[1]
    ax.plot(s, phob, color="#2ca02c", lw=1.6)
    ax.axhline(0.0, color="grey", lw=0.8)
    ax.set_ylabel("Pore-facing\nhydrophobicity")

    if panels == 3:
        ax = axes[2]
        ax.plot(s, dens, color="#9467bd", lw=1.6)
        ax.set_ylabel("Water density\n(nm$^{-3}$)")

    axes[-1].set_xlabel("Position along the pathway, s ($\\AA$)")
    axes[0].set_title("Permeation pathway (CHAP)", fontweight="bold")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"plot_pore_profile.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved: plot_pore_profile.png & .pdf")
    return s, r, sd, phob, dens, i


def plot_timeseries(ts):
    t = np.asarray(ts["t"], dtype=float) / 1000.0           # ps -> ns
    r = clean(ts["minRadius"]) * 10.0
    fig, ax = plt.subplots(figsize=(7.0, 2.8))
    ax.plot(t, r, color="#1f77b4", lw=1.2)
    ax.axhline(1.4, color="#d62728", ls="--", lw=1.1)
    ax.set_xlabel("Time (ns)")
    ax.set_ylabel("Minimum pore radius ($\\AA$)")
    ax.set_title("Narrowest point of the pathway over time", fontweight="bold")
    ax.set_ylim(bottom=0)
    open_pct = 100.0 * np.mean(r >= 1.4)
    ax.text(0.99, 0.95, f"wide enough for water in {open_pct:.0f}% of frames",
            transform=ax.transAxes, ha="right", va="top", fontsize=8)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"plot_pore_radius_vs_time.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved: plot_pore_radius_vs_time.png & .pdf")
    return open_pct


def lining_table(res):
    lining = np.asarray(res["poreLining"]["mean"], dtype=float)
    facing = np.asarray(res["poreFacing"]["mean"], dtype=float)
    keep = lining > 0.5
    df = pd.DataFrame({
        "resid": np.asarray(res["id"])[keep],
        "resname": np.asarray(res["name"])[keep],
        "chain": np.asarray(res["chain"])[keep],
        "s_A": np.asarray(res["s"]["mean"], dtype=float)[keep] * 10.0,
        "pore_radius_A": np.asarray(res["poreRadius"]["mean"], dtype=float)[keep] * 10.0,
        "hydrophobicity": np.asarray(res["hydrophobicity"], dtype=float)[keep],
        "fraction_lining": lining[keep],
        "fraction_facing": facing[keep],
    }).sort_values("s_A")
    df.to_csv("pore_lining_residues.csv", index=False)
    print(f"Saved: pore_lining_residues.csv ({len(df)} residues)")
    return df


# ==============================================================================
# 4. Main
# ==============================================================================
def main():
    xtc = pick("md.xtc", "md_noPBC.xtc")
    tpr = pick("md.tpr")
    if not xtc or not tpr:
        fail("md.xtc and md.tpr are needed in this folder (CHAP works on the whole "
             "system, not on the protein-only files Stage 0 writes).")
    os.makedirs(OUT, exist_ok=True)

    sel = os.environ.get("CHAP_SEL_PATHWAY", "Protein")
    extra = os.environ.get("CHAP_EXTRA_ARGS", "").split()

    whole, gro = prepare_trajectory(xtc, tpr)
    js = run_chap(whole, gro, sel, extra)

    with open(js) as fh:
        data = json.load(fh)
    prof, summ = data["pathwayProfile"], data["pathwaySummary"]
    ts = data["pathwayScalarTimeSeries"]
    n_frames = len(ts["t"])

    print("\n" + "=" * 70)
    print(f" PERMEATION PATHWAY (CHAP) - {n_frames} frame(s), selection '{sel}'")
    print("=" * 70)

    s, r, sd, phob, dens, i = plot_profile(prof, n_frames)
    open_pct = plot_timeseries(ts) if n_frames > 1 else None

    pd.DataFrame({
        "s_A": s, "radius_A": r, "radius_sd_A": sd,
        "hydrophobicity": phob, "water_density_nm-3": dens,
    }).to_csv("pore_profile.csv", index=False)
    print("Saved: pore_profile.csv")

    df = lining_table(data["residueSummary"])

    min_r = summ["minRadius"]["mean"] * 10.0
    min_sd = summ["minRadius"]["sd"] * 10.0
    lines = [
        f"Pathway length      : {summ['length']['mean'] * 10.0:8.1f} A",
        f"Pathway volume      : {summ['volume']['mean'] * 1000.0:8.1f} A^3",
        f"Minimum radius      : {min_r:8.2f} +/- {min_sd:.2f} A"
        f"  (at s = {summ['argMinRadius']['mean'] * 10.0:.1f} A)",
        f"Pore-lining residues: {len(df):8d}",
    ]
    if open_pct is not None:
        lines.append(f"Wide enough for water (radius >= 1.4 A): {open_pct:.0f}% of frames")
    verdict = ("open to water" if min_r >= 1.4 else
               "constricted below the radius of a water molecule")
    lines.append(f"Narrowest point is {verdict}.")
    if np.nansum(dens) > 0:
        wide = r >= 1.4
        dry = wide & (dens < 5.0)   # bulk water is ~33 nm^-3
        if dry.any():
            lines.append(
                f"Dewetted stretch: {dry.sum() * (s[1] - s[0]):.1f} A of the pathway is "
                "wide enough for water but nearly empty (a hydrophobic gate).")
    body = "\n".join(lines)
    print("\n" + body + "\n")
    with open("pore_summary.txt", "w") as fh:
        fh.write(f"Permeation pathway (CHAP), {n_frames} frame(s), selection '{sel}'\n")
        fh.write("=" * 70 + "\n" + body + "\n\n")
        fh.write("Narrowest residues (by pore radius):\n")
        fh.write(df.nsmallest(10, "pore_radius_A").to_string(index=False) + "\n\n")
        fh.write("CHAP: Klesse, Rao, Sansom & Tucker, J Mol Biol 431:3353 (2019).\n")
    print("Saved: pore_summary.txt")
    print(f"CHAP's own files (including {OUT}/chap_out.obj for 3D viewing) are in {OUT}/.")


if __name__ == "__main__":
    main()
