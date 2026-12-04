import glob
import re
import sys

try:
    from docx import Document
    from docx.shared import Pt, RGBColor
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    HAS_DOCX = True
except ImportError:
    HAS_DOCX = False

# ==============================================================================
# 1. Discover Input Markdown Report
# ==============================================================================
md_files = sorted(glob.glob("*_MMPBSA_Report.md"))
if not md_files:
    print("[ERROR] No '*_MMPBSA_Report.md' file found in the current directory.")
    sys.exit(1)

md_file = md_files[0]
prefix = md_file.replace("_MMPBSA_Report.md", "")
tex_file = f"{prefix}_MMPBSA_Report.tex"
docx_file = f"{prefix}_MMPBSA_Report.docx"

with open(md_file, "r", encoding="utf-8") as f:
    raw_lines = [line.rstrip("\n") for line in f]

# ==============================================================================
# 2. Markdown -> LaTeX (.tex) Converter
# ==============================================================================
def md_inline_to_tex(text):
    """Converts Markdown bold/italic/code into LaTeX without breaking inline math."""
    # First convert **...** and *...* across the full string (even spanning $...$)
    t = re.sub(r"\*\*(.+?)\*\*", r"\\textbf{\1}", text)
    t = re.sub(r"(?<!\*)\*(?!\*)(.+?)(?<!\*)\*(?!\*)", r"\\textit{\1}", t)
    t = re.sub(r"`(.+?)`", r"\\texttt{\1}", t)

    # Escape special characters (% & _) ONLY outside $...$ math mode
    tokens = re.split(r"(\$.*?\$)", t)
    out = []
    for tok in tokens:
        if tok.startswith("$") and tok.endswith("$"):
            out.append(tok)
        else:
            clean = tok.replace("%", "\\%").replace("&", "\\&").replace("_", "\\_")
            out.append(clean)
    return "".join(out)

def build_tex(lines):
    tex = [
        "% Auto-generated MM-PBSA/GBSA Thermodynamic Report",
        "\\documentclass[11pt,a4paper]{article}",
        "\\usepackage[utf8]{inputenc}",
        "\\usepackage[T1]{fontenc}",
        "\\usepackage{amsmath,amssymb}",
        "\\usepackage{booktabs}",
        "\\usepackage{geometry}",
        "\\geometry{margin=0.85in}",
        "",
        "\\begin{document}",
        ""
    ]

    i = 0
    n = len(lines)
    in_itemize = False

    while i < n:
        line = lines[i].strip()

        if not line:
            i += 1
            continue

        # Section Headings close any open itemize list
        if line.startswith("### "):
            if in_itemize:
                tex.append("\\end{itemize}\n")
                in_itemize = False
            hdr = md_inline_to_tex(line[4:].strip())
            tex.append(f"\\section*{{{hdr}}}\n")
            i += 1
            continue

        if line.startswith("#### "):
            if in_itemize:
                tex.append("\\end{itemize}\n")
                in_itemize = False
            hdr = md_inline_to_tex(line[5:].strip())
            tex.append(f"\\subsection*{{{hdr}}}\n")
            i += 1
            continue

        # Markdown Table Block
        if line.startswith("|"):
            if in_itemize:
                tex.append("\\end{itemize}\n")
                in_itemize = False

            table_rows = []
            while i < n and lines[i].strip().startswith("|"):
                row_str = lines[i].strip().strip("|")
                cells = [c.strip() for c in row_str.split("|")]
                if not all(re.match(r"^:?-+:?$", c) for c in cells):
                    table_rows.append(cells)
                i += 1

            if table_rows:
                ncols = len(table_rows[0])
                col_spec = "l" + "c" * (ncols - 1)
                tex.append("\\begin{table}[h!]")
                tex.append("\\centering")
                tex.append(f"\\begin{{tabular}}{{{col_spec}}}")
                tex.append("\\toprule")

                hdr_cells = [f"\\textbf{{{md_inline_to_tex(c)}}}" for c in table_rows[0]]
                tex.append(" & ".join(hdr_cells) + " \\\\")
                tex.append("\\midrule")

                for r_idx, r in enumerate(table_rows[1:]):
                    if r_idx == len(table_rows) - 2:
                        tex.append("\\midrule")
                    row_cells = [md_inline_to_tex(c) for c in r]
                    tex.append(" & ".join(row_cells) + " \\\\")

                tex.append("\\bottomrule")
                tex.append("\\end{tabular}")
                tex.append("\\end{table}\n")
            continue

        # Multi-line Display Math Block $$ ... $$
        if line == "$$":
            math_lines = []
            i += 1
            while i < n and lines[i].strip() != "$$":
                math_lines.append(lines[i].strip())
                i += 1
            i += 1
            indent = "  " if in_itemize else ""
            tex.append(f"{indent}\\begin{{equation*}}")
            for ml in math_lines:
                tex.append(f"{indent}  {ml}")
            tex.append(f"{indent}\\end{{equation*}}\n")
            continue

        # Single-line Display Math $$ ... $$
        if line.startswith("$$") and line.endswith("$$") and len(line) > 4:
            expr = line[2:-2].strip()
            indent = "  " if in_itemize else ""
            tex.append(f"{indent}\\begin{{equation*}}")
            tex.append(f"{indent}  {expr}")
            tex.append(f"{indent}\\end{{equation*}}\n")
            i += 1
            continue

        # Bullet List Items (keep itemize open across indented equations)
        if line.startswith("* "):
            if not in_itemize:
                tex.append("\\begin{itemize}")
                in_itemize = True
            item_txt = md_inline_to_tex(line[2:].strip())
            tex.append(f"  \\item {item_txt}")
            i += 1
            continue

        # Standard Text Line
        tex.append("  " + md_inline_to_tex(line))
        i += 1

    if in_itemize:
        tex.append("\\end{itemize}\n")

    tex.append("\\end{document}\n")
    return "\n".join(tex)

tex_output = build_tex(raw_lines)
with open(tex_file, "w", encoding="utf-8") as f:
    f.write(tex_output)
print(f"[OK] Generated LaTeX file : {tex_file}")

# ==============================================================================
# 3. Markdown -> Word (.docx) Converter
# ==============================================================================
def latex_to_readable_unicode(text):
    """Converts LaTeX math and Markdown formatting into clean Unicode for Word."""
    t = text.replace("$$", "").replace("$", "")
    replacements = [
        (r"\Delta E_{\text{vdW}}", "ΔE_vdW"),
        (r"\Delta E_{\text{elec}}", "ΔE_elec"),
        (r"\Delta G_{\text{gas}}", "ΔG_gas"),
        (r"\Delta E_{\text{MM}}", "ΔE_MM"),
        (r"\Delta G_{\text{polar}}", "ΔG_polar"),
        (r"\Delta E_{\text{GB/PB}}", "ΔE_GB/PB"),
        (r"\Delta E_{\text{SURF}}", "ΔE_SURF"),
        (r"\Delta E_{\text{NPOLAR}}", "ΔE_NPOLAR"),
        (r"\Delta E_{\text{DISPER}}", "ΔE_DISPER"),
        (r"\Delta G_{\text{nonpolar}}", "ΔG_nonpolar"),
        (r"\Delta G_{\text{solv}}", "ΔG_solv"),
        (r"\Delta G_{\text{bind}}", "ΔG_bind"),
        (r"\varepsilon_{\text{in}}", "ε_in"),
        (r"\Delta", "Δ"),
        (r"\pm", "±"),
        (r"\left(", "("),
        (r"\right)", ")"),
    ]
    for old, new in replacements:
        t = t.replace(old, new)

    # Iteratively unwrap \mathbf{...}, \text{...}, and \underbrace{A}_{B} -> A
    for _ in range(3):
        t = re.sub(r"\\underbrace\{([^{}]+)\}_\{[^{}]+\}", r"\1", t)
        t = re.sub(r"\\mathbf\{([^{}]+)\}", r"\1", t)
        t = re.sub(r"\\text\{([^{}]+)\}", r"\1", t)

    # Strip Markdown emphasis/code markers
    t = t.replace("**", "").replace("*", "").replace("`", "")
    return t.strip()

def set_cell_shading(cell, fill_hex):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), fill_hex)
    tcPr.append(shd)

def build_docx(lines, out_path):
    if not HAS_DOCX:
        print("[WARN] 'python-docx' is not installed. Run 'pip install python-docx' to generate .docx.")
        return

    doc = Document()
    style = doc.styles["Normal"]
    style.font.name = "Calibri"
    style.font.size = Pt(10.5)

    i = 0
    n = len(lines)

    while i < n:
        line = lines[i].strip()
        if not line:
            i += 1
            continue

        if line.startswith("### "):
            title_txt = latex_to_readable_unicode(line[4:])
            p = doc.add_heading(title_txt, level=1)
            for run in p.runs:
                run.font.color.rgb = RGBColor(0x1B, 0x36, 0x5D)
            i += 1
            continue

        if line.startswith("#### "):
            sub_txt = latex_to_readable_unicode(line[5:])
            p = doc.add_heading(sub_txt, level=2)
            for run in p.runs:
                run.font.color.rgb = RGBColor(0x2B, 0x54, 0x7E)
            i += 1
            continue

        if line.startswith("|"):
            table_rows = []
            while i < n and lines[i].strip().startswith("|"):
                row_str = lines[i].strip().strip("|")
                cells = [c.strip() for c in row_str.split("|")]
                if not all(re.match(r"^:?-+:?$", c) for c in cells):
                    table_rows.append(cells)
                i += 1

            if table_rows:
                nrows = len(table_rows)
                ncols = len(table_rows[0])
                table = doc.add_table(rows=nrows, cols=ncols)
                table.style = "Table Grid"
                table.alignment = WD_TABLE_ALIGNMENT.CENTER

                for r_idx, row_data in enumerate(table_rows):
                    row_cells = table.rows[r_idx].cells
                    is_header = (r_idx == 0)
                    is_final = (r_idx == nrows - 1)

                    if is_header:
                        bg_hex = "1B365D"
                    elif is_final:
                        bg_hex = "E6EEF8"
                    elif r_idx % 2 == 0:
                        bg_hex = "F7F9FC"
                    else:
                        bg_hex = "FFFFFF"

                    for c_idx, raw_cell in enumerate(row_data):
                        cell = row_cells[c_idx]
                        cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
                        set_cell_shading(cell, bg_hex)

                        p = cell.paragraphs[0]
                        p.alignment = WD_ALIGN_PARAGRAPH.LEFT if c_idx == 0 else WD_ALIGN_PARAGRAPH.CENTER
                        p.paragraph_format.space_before = Pt(3)
                        p.paragraph_format.space_after = Pt(3)

                        clean_txt = latex_to_readable_unicode(raw_cell)
                        run = p.add_run(clean_txt)
                        run.font.name = "Calibri"
                        run.font.size = Pt(10)

                        if is_header:
                            run.bold = True
                            run.font.color.rgb = RGBColor(0xFF, 0xFF, 0xFF)
                        elif is_final or "**" in raw_cell:
                            run.bold = True
                            run.font.color.rgb = RGBColor(0x00, 0x00, 0x00)

                doc.add_paragraph()
            continue

        if line == "$$":
            math_lines = []
            i += 1
            while i < n and lines[i].strip() != "$$":
                math_lines.append(lines[i].strip())
                i += 1
            i += 1
            eq_str = latex_to_readable_unicode(" ".join(math_lines))
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.space_before = Pt(4)
            p.paragraph_format.space_after = Pt(6)
            run = p.add_run(eq_str)
            run.font.name = "Cambria Math"
            run.font.size = Pt(11)
            if "=" in eq_str:
                run.bold = True
            continue

        if line.startswith("$$") and line.endswith("$$") and len(line) > 4:
            eq_str = latex_to_readable_unicode(line)
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.space_before = Pt(2)
            p.paragraph_format.space_after = Pt(6)
            run = p.add_run(eq_str)
            run.font.name = "Cambria Math"
            run.font.size = Pt(10.5)
            run.bold = True
            i += 1
            continue

        if line.startswith("* "):
            bullet_txt = latex_to_readable_unicode(line[2:])
            p = doc.add_paragraph(style="List Bullet")
            p.paragraph_format.space_before = Pt(4)
            p.paragraph_format.space_after = Pt(2)
            run = p.add_run(bullet_txt)
            run.bold = True
            run.font.size = Pt(10.5)
            i += 1
            continue

        p = doc.add_paragraph(latex_to_readable_unicode(line))
        i += 1

    doc.save(out_path)
    print(f"[OK] Generated Word file  : {out_path}")

build_docx(raw_lines, docx_file)
