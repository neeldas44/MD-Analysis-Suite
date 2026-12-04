import glob
import sys
import numpy as np
import pandas as pd

# ==============================================================================
# 1. Discover *_ENERGIES.csv
# ==============================================================================
csv_files = sorted(glob.glob("*_ENERGIES.csv"))
if not csv_files:
    print("[ERROR] No '*_ENERGIES.csv' found in the current directory.")
    sys.exit(1)

csv_file = csv_files[0]
prefix = csv_file.replace("_ENERGIES.csv", "")
out_md = f"{prefix}_MMPBSA_Report.md"

print(f"Parsing '{csv_file}'...")

# ==============================================================================
# 2. Parse Frame-by-Frame Delta Blocks & Compute Coupled Frame Statistics
# ==============================================================================
def parse_energies_csv(filepath):
    gb_lines = []
    pb_lines = []
    current_model = None
    in_delta = False

    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line:
                continue

            u_line = line.upper()
            if "GENERALIZED BORN" in u_line:
                current_model = "GB"
                in_delta = False
                continue
            elif "POISSON BOLTZMANN" in u_line:
                current_model = "PB"
                in_delta = False
                continue

            if u_line.startswith(("DELTA", "DIFFERENCES")):
                in_delta = True
                continue
            elif u_line.startswith(("COMPLEX", "RECEPTOR", "LIGAND")):
                in_delta = False
                continue

            if in_delta and current_model == "GB":
                gb_lines.append(line)
            elif in_delta and current_model == "PB":
                pb_lines.append(line)

    def lines_to_stats(lines_list):
        if len(lines_list) < 2:
            return {}
        header = [h.strip().upper() for h in lines_list[0].split(",")]
        rows = []
        for r in lines_list[1:]:
            parts = [p.strip() for p in r.split(",")]
            if len(parts) == len(header):
                try:
                    rows.append([float(x) for x in parts])
                except ValueError:
                    continue
        if not rows:
            return {}
        df = pd.DataFrame(rows, columns=header)
        n = len(df)

        # Compute exact frame-by-frame coupled sums for true SEM propagation
        if "EEL" in df.columns and "EGB" in df.columns:
            df["NET_ELEC"] = df["EEL"] + df["EGB"]
        elif "EEL" in df.columns and "EPB" in df.columns:
            df["NET_ELEC"] = df["EEL"] + df["EPB"]

        if "ENPOLAR" in df.columns and "EDISPER" in df.columns:
            df["NET_NONPOLAR"] = df["ENPOLAR"] + df["EDISPER"]

        stats = {}
        for col in df.columns:
            if col.startswith("FRAME"):
                continue
            avg = float(df[col].mean())
            sd = float(df[col].std(ddof=1)) if n > 1 else 0.0
            sem = sd / np.sqrt(n) if n > 0 else 0.0
            stats[col] = (avg, sd, sem)
        return stats

    return lines_to_stats(gb_lines), lines_to_stats(pb_lines)

gb, pb = parse_energies_csv(csv_file)

if not gb and not pb:
    print(f"[ERROR] Could not extract DELTA energy blocks from '{csv_file}'.")
    sys.exit(1)

# ==============================================================================
# 3. Pure-ASCII / LaTeX Safe Formatting Helpers
# ==============================================================================
def fmt_val(tup, star=False, bold=False):
    if tup is None:
        return "---"
    avg, _, sem = tup
    sign = "+" if avg > 0 else ("-" if avg < 0 else "")
    s_mark = "*" if star else ""
    core = f"{sign}{abs(avg):.2f} \\pm {sem:.2f}{s_mark}"
    return f"$\\mathbf{{{core}}}$" if bold else f"${core}$"

def fmt_num(val):
    if val is None:
        return "---"
    sign = "+" if val > 0 else ("-" if val < 0 else "")
    return f"{sign}{abs(val):.2f}"

def get_term(d, candidates):
    for c in candidates:
        if c in d:
            return d[c]
    return None

def render(template_str, mapping):
    out = template_str
    for k, v in mapping.items():
        out = out.replace(f"__{k}__", str(v))
    return out

# Extract GB terms
gb_vdw = get_term(gb, ["VDWAALS", "DELTA VDWAALS"])
gb_eel = get_term(gb, ["EEL", "DELTA EEL"])
gb_egb = get_term(gb, ["EGB", "DELTA EGB"])
gb_esurf = get_term(gb, ["ESURF", "DELTA ESURF"])
gb_ggas = get_term(gb, ["DELTA G GAS", "GGAS"])
gb_gsolv = get_term(gb, ["DELTA G SOLV", "GSOLV"])
gb_total = get_term(gb, ["DELTA TOTAL", "TOTAL"])
gb_net_elec = get_term(gb, ["NET_ELEC"])

# Extract PB terms
pb_vdw = get_term(pb, ["VDWAALS", "DELTA VDWAALS"])
pb_eel = get_term(pb, ["EEL", "DELTA EEL"])
pb_epb = get_term(pb, ["EPB", "DELTA EPB"])
pb_enpolar = get_term(pb, ["ENPOLAR", "DELTA ENPOLAR"])
pb_edisper = get_term(pb, ["EDISPER", "DELTA EDISPER"])
pb_ggas = get_term(pb, ["DELTA G GAS", "GGAS"])
pb_gsolv = get_term(pb, ["DELTA G SOLV", "GSOLV"])
pb_total = get_term(pb, ["DELTA TOTAL", "TOTAL"])
pb_net_elec = get_term(pb, ["NET_ELEC"])
pb_net_nonpolar = get_term(pb, ["NET_NONPOLAR", "ENPOLAR"])

# ==============================================================================
# 4. Build Clean ASCII-Safe Markdown Report
# ==============================================================================
lines = []
lines.append(f"### MMPBSA/MMGBSA - `{prefix}`\n")
lines.append("| Parameter / Energy Component | MM/GBSA (GB-OBC2, `igb=5`) | MM/PBSA (PB, `radiopt=0`) |")
lines.append("| :--- | :---: | :---: |")
lines.append(f"| $\\Delta E_{{\\text{{vdW}}}}$ (van der Waals) | {fmt_val(gb_vdw)} | {fmt_val(pb_vdw)} |")
lines.append(f"| $\\Delta E_{{\\text{{elec}}}}$ (Coulombic / Gas) | {fmt_val(gb_eel)} | {fmt_val(pb_eel, star=True)} |")
lines.append(f"| $\\Delta G_{{\\text{{gas}}}}$ ($\\Delta E_{{\\text{{MM}}}}$) | {fmt_val(gb_ggas)} | {fmt_val(pb_ggas, star=True)} |")
lines.append(f"| $\\Delta G_{{\\text{{polar}}}}$ ($\\Delta E_{{\\text{{GB/PB}}}}$) | {fmt_val(gb_egb)} | {fmt_val(pb_epb)} |")
lines.append(f"| $\\Delta E_{{\\text{{elec}}}} + \\Delta G_{{\\text{{polar}}}}$ (*Net Electrostatics*) | {fmt_val(gb_net_elec)} | {fmt_val(pb_net_elec)} |")
lines.append(f"| $\\Delta E_{{\\text{{SURF}}}} / \\Delta E_{{\\text{{NPOLAR}}}}$ (Cavity) | {fmt_val(gb_esurf)} | {fmt_val(pb_enpolar)} |")
lines.append(f"| $\\Delta E_{{\\text{{DISPER}}}}$ (Solvent Dispersion) | --- | {fmt_val(pb_edisper)} |")
lines.append(f"| $\\Delta G_{{\\text{{nonpolar}}}}$ (*Net Non-Polar Solvation*) | {fmt_val(gb_esurf)} | {fmt_val(pb_net_nonpolar)} |")
lines.append(f"| $\\Delta G_{{\\text{{solv}}}}$ (Total Solvation) | {fmt_val(gb_gsolv)} | {fmt_val(pb_gsolv)} |")
lines.append(f"| **$\\Delta G_{{\\text{{bind}}}}$ (Net Free Energy)** | {fmt_val(gb_total, bold=True)} | {fmt_val(pb_total, bold=True)} |\n")

lines.append("$$\n\\Delta G_{\\text{gas}} = \\Delta E_{\\text{vdW}} + \\Delta E_{\\text{elec}}\n$$\n")
lines.append("$$\n\\Delta G_{\\text{solv}} = \\Delta G_{\\text{polar}} + \\Delta G_{\\text{nonpolar}}\n$$\n")
lines.append("$$\n\\Delta G_{\\text{bind}} = \\Delta G_{\\text{gas}} + \\Delta G_{\\text{solv}} = \\Delta E_{\\text{vdW}} + \\left(\\Delta E_{\\text{elec}} + \\Delta G_{\\text{polar}}\\right) + \\Delta G_{\\text{nonpolar}}\n$$\n")

if gb_vdw and gb_eel and gb_egb and gb_esurf and gb_ggas and gb_gsolv and gb_total:
    gb_block = """#### 1. MM/GBSA Calculations (All values in kcal/mol)

* **Gas Phase ($\\Delta G_{\\text{gas}}$):**
  $$\\Delta G_{\\text{gas}} = __VDW__ + (__EEL__) = \\mathbf{__GGAS__}$$

* **Solvation Free Energy ($\\Delta G_{\\text{solv}}$):**
  $$\\Delta G_{\\text{nonpolar}} = \\Delta E_{\\text{SURF}} = __ESURF__$$
  $$\\Delta G_{\\text{solv}} = __EGB__ + (__ESURF__) = \\mathbf{__GSOLV__}$$

* **Net Electrostatic Balance:**
  $$\\Delta E_{\\text{elec}} + \\Delta G_{\\text{polar}} = __EEL__ + (__EGB__) = \\mathbf{__NETELEC__}$$

* **Net Binding Free Energy ($\\Delta G_{\\text{bind}}$):**
  $$\\Delta G_{\\text{bind}} = \\Delta G_{\\text{gas}} + \\Delta G_{\\text{solv}} = __GGAS__ + (__GSOLV__) = \\mathbf{__TOTAL__}$$
  $$\\text{Or: } \\Delta G_{\\text{bind}} = \\underbrace{__VDW__}_{\\Delta E_{\\text{vdW}}} + \\underbrace{__NETELEC__}_{\\text{Net Elec}} + \\underbrace{(__ESURF__)}_{\\Delta G_{\\text{nonpolar}}} = \\mathbf{__TOTAL__} \\text{ (__STATUS__)}$$
"""
    lines.append(render(gb_block, {
        "VDW": fmt_num(gb_vdw[0]),
        "EEL": fmt_num(gb_eel[0]),
        "GGAS": fmt_num(gb_ggas[0]),
        "EGB": fmt_num(gb_egb[0]),
        "ESURF": fmt_num(gb_esurf[0]),
        "GSOLV": fmt_num(gb_gsolv[0]),
        "NETELEC": fmt_num(gb_net_elec[0]),
        "TOTAL": fmt_num(gb_total[0]),
        "STATUS": "Favorable" if gb_total[0] < 0 else "Unfavorable",
    }))

if pb_vdw and pb_eel and pb_epb and pb_enpolar and pb_ggas and pb_gsolv and pb_total:
    if pb_edisper:
        np_block = render("""* **Non-polar Solvation ($\\Delta G_{\\text{nonpolar}}$):**
  $$\\Delta G_{\\text{nonpolar}} = \\Delta E_{\\text{NPOLAR}} + \\Delta E_{\\text{DISPER}} = __ENPOLAR__ + (__EDISPER__) = \\mathbf{__NETNP__}$$
""", {
            "ENPOLAR": fmt_num(pb_enpolar[0]),
            "EDISPER": fmt_num(pb_edisper[0]),
            "NETNP": fmt_num(pb_net_nonpolar[0]),
        })
    else:
        np_block = render("""* **Non-polar Solvation ($\\Delta G_{\\text{nonpolar}}$):**
  $$\\Delta G_{\\text{nonpolar}} = \\Delta E_{\\text{NPOLAR}} = \\mathbf{__ENPOLAR__}$$
""", {"ENPOLAR": fmt_num(pb_enpolar[0])})

    pb_block = """#### 2. MM/PBSA Calculations (All values in kcal/mol)

* **Gas Phase ($\\Delta G_{\\text{gas}}$ with $\\varepsilon_{\\text{in}} = 2.0$):**
  $$\\Delta G_{\\text{gas}} = __VDW__ + (__EEL__) = \\mathbf{__GGAS__}$$

__NPBLOCK__
* **Solvation Free Energy ($\\Delta G_{\\text{solv}}$):**
  $$\\Delta G_{\\text{solv}} = __EPB__ + (__NETNP__) = \\mathbf{__GSOLV__}$$

* **Net Electrostatic Balance:**
  $$\\Delta E_{\\text{elec}} + \\Delta G_{\\text{polar}} = __EEL__ + (__EPB__) = \\mathbf{__NETELEC__}$$

* **Net Binding Free Energy ($\\Delta G_{\\text{bind}}$):**
  $$\\Delta G_{\\text{bind}} = \\Delta G_{\\text{gas}} + \\Delta G_{\\text{solv}} = __GGAS__ + (__GSOLV__) = \\mathbf{__TOTAL__}$$
  $$\\text{Or: } \\Delta G_{\\text{bind}} = \\underbrace{__VDW__}_{\\Delta E_{\\text{vdW}}} + \\underbrace{__NETELEC__}_{\\text{Net Elec}} + \\underbrace{(__NETNP__)}_{\\Delta G_{\\text{nonpolar}}} = \\mathbf{__TOTAL__} \\text{ (__STATUS__)}$$
"""
    lines.append(render(pb_block, {
        "VDW": fmt_num(pb_vdw[0]),
        "EEL": fmt_num(pb_eel[0]),
        "GGAS": fmt_num(pb_ggas[0]),
        "NPBLOCK": np_block,
        "EPB": fmt_num(pb_epb[0]),
        "NETNP": fmt_num(pb_net_nonpolar[0]),
        "GSOLV": fmt_num(pb_gsolv[0]),
        "NETELEC": fmt_num(pb_net_elec[0]),
        "TOTAL": fmt_num(pb_total[0]),
        "STATUS": "Favorable" if pb_total[0] < 0 else "Unfavorable",
    }))

report_text = "\n".join(lines)

with open(out_md, "w", encoding="utf-8") as f:
    f.write(report_text)

print("\n" + "=" * 75)
print(report_text)
print("=" * 75)
print(f"Saved formatted report to: {out_md}")
