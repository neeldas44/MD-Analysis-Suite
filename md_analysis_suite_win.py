#!/usr/bin/env python3
"""
GROMACS & MM-PBSA/GBSA Automated Analysis Suite — Native Windows Edition
Includes:
  - Pre-flight MM/GBSA & MM/PBSA Parameter Editor popup
  - Live thread-safe input() interceptor popup (Custom Input vs. Auto-Detect/Default)
  - Built-in script customizer & persistent user override layer
"""
import base64
import builtins
import ctypes
import fnmatch
import io
import json
import os
os.environ["MPLBACKEND"] = "Agg"
import matplotlib
matplotlib.use("Agg")
import queue
import runpy
import shutil
import subprocess
import sys
import tempfile
import threading
import traceback
import zlib
import tkinter as tk
import tkinter.font as tkfont
from tkinter import filedialog, messagebox, scrolledtext, ttk

if sys.platform == "win32":
    try:
        ctypes.windll.shcore.SetProcessDpiAwareness(1)
    except Exception:
        try:
            ctypes.windll.user32.SetProcessDPIAware()
        except Exception:
            pass

# ==============================================================================
# 1. Embedded Analysis Engines & Persistent User Override Layer
# ==============================================================================
EMBEDDED_ENGINES = {}

USER_OVERRIDE_DIR = os.path.join(os.path.expanduser("~"), ".md_analysis_suite", "custom_engines")

class PlotWindow(tk.Toplevel):
    """A thumbnail grid of the figures in a run folder, with a full-size view on click.

    Thumbnails are made with PIL, which the app already carries for its window icon, and a
    reference to every PhotoImage is kept on the instance: Tk does not own them, so without
    that the images are garbage collected and the grid draws blank.
    """

    # four of these plus their padding must fit inside the window's width once the
    # scrollbar has taken its share, or the fourth column is clipped
    THUMB = (248, 196)

    def __init__(self, master, items, log=None):
        super().__init__(master)
        self.title(f"Plots ({len(items)})")
        self.geometry("1100x760")
        self._refs = []
        self._log = log

        bar = ttk.Frame(self, padding=(8, 6))
        bar.pack(fill=tk.X)
        self._caption = ttk.Label(bar, text="Click a plot to see it full size.")
        self._caption.pack(side=tk.LEFT)
        ttk.Button(bar, text="Close", command=self.destroy).pack(side=tk.RIGHT)

        canvas = tk.Canvas(self, highlightthickness=0)
        bar_y = ttk.Scrollbar(self, orient=tk.VERTICAL, command=canvas.yview)
        grid = ttk.Frame(canvas)
        grid.bind("<Configure>", lambda e: canvas.configure(scrollregion=canvas.bbox("all")))
        canvas.create_window((0, 0), window=grid, anchor="nw")
        canvas.configure(yscrollcommand=bar_y.set)
        canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        bar_y.pack(side=tk.RIGHT, fill=tk.Y)
        canvas.bind_all("<MouseWheel>", lambda e: canvas.yview_scroll(int(-e.delta / 120), "units"))

        from PIL import Image, ImageTk
        cols, bad = 4, 0
        for i, (folder, path) in enumerate(items):
            try:
                im = Image.open(path)
                im.thumbnail(self.THUMB, Image.LANCZOS)
                photo = ImageTk.PhotoImage(im)
            except Exception:
                bad += 1                      # a half-written figure must not stop the rest
                continue
            self._refs.append(photo)
            cell = ttk.Frame(grid, padding=6)
            cell.grid(row=i // cols, column=i % cols, sticky="n")
            lbl = ttk.Label(cell, image=photo, cursor="hand2")
            lbl.pack()
            lbl.bind("<Button-1>", lambda e, pth=path: self._full(pth))
            ttk.Label(cell, text=os.path.basename(path), wraplength=self.THUMB[0]).pack()
            if len(items) > 1 and (i == 0 or items[i - 1][0] != folder):
                ttk.Label(cell, text=os.path.basename(folder), foreground="#2a6fb0").pack()
        if bad and log:
            log(f"[PLOTS] {bad} image(s) could not be read.\n")

    def _full(self, path):
        from PIL import Image, ImageTk
        top = tk.Toplevel(self)
        top.title(os.path.basename(path))
        im = Image.open(path)
        # fit the screen rather than opening a window larger than the display
        mw, mh = int(top.winfo_screenwidth() * 0.9), int(top.winfo_screenheight() * 0.85)
        if im.width > mw or im.height > mh:
            im.thumbnail((mw, mh), Image.LANCZOS)
        photo = ImageTk.PhotoImage(im)
        top._ref = photo
        ttk.Label(top, image=photo).pack()
        ttk.Label(top, text=path).pack(pady=(2, 6))


PIPELINE_STEPS = [
    ("GROMACS PBC & XVG Prep (WSL2)", "prep_gmx.py", True),
    ("RMSD Analysis", "rmsd.py", True),
    ("RMSF Analysis", "rmsf.py", True),
    ("Radius of Gyration", "gyr.py", True),
    ("Global SASA", "sasa.py", True),
    ("Key Residues SASA", "calc_key_residues_sasa.py", True),
    ("Non-MM Contacts (H-Bonds / SB / Hydrophobic)", "ppi_contacts_nonMM.py", True),
    ("Free-Energy Landscape (RMSD vs Rg)", "fel.py", True),
    ("Secondary Structure over time (DSSP)", "dssp.py", True),
    ("Essential Dynamics (PCA)", "pca.py", True),
    ("Conformational Clustering (+ representative PDBs)", "clustering.py", True),
    ("Membrane Properties (area/lipid, thickness, order)", "membrane_analysis.py", False),
    ("Channel Pore Profile (CHAP)", "chap_pore.py", False),
    ("Run gmx_MMPBSA", "run_mmpbsa.py", False),
    ("MM Per-Residue Decomposition Plot", "ppi_contacts_MM.py", True),
    ("Generate Thermodynamic Report (.md)", "generate_mmpbsa_report.py", True),
    ("Convert Report to LaTeX (.tex) & Word (.docx)", "convert_mmpbsa_report.py", True),
    ("Master 4-Panel Summary Figure", "plot_ppi_summary.py", True),
]

DEFAULT_MMPBSA_PARAMS = [
    ("startframe", "1", "First frame, or a time like '20ns'"),
    ("endframe", "auto", "Last frame, or a time like '100ns' ('auto' = end of trajectory)"),
    ("interval", "auto", "Frame stride ('auto' = 10 if >=500 frames else 1)"),
    ("temperature", "310.15", "Simulation temperature (K)"),
    ("igb", "5", "Generalized Born model (2=OBC1, 5=OBC2, 8=GBn2)"),
    ("saltcon", "0.150", "Ionic strength / salt concentration (M)"),
    ("radiopt", "0", "PB atomic radii option (0=mbondi2/default, 1=optimized)"),
    ("fillratio", "4.0", "PB grid fill ratio"),
    ("indi", "2.0", "Internal solute dielectric constant"),
    ("exdi", "80.0", "External solvent dielectric constant"),
    ("idecomp", "1", "Per-residue decomposition (1=1-4 EEL/VDW, 2=total)"),
    ("print_res", "within 6", "Interface decomposition cutoff (e.g. 'within 6')"),
    ("receptor_chains", "auto", "Receptor: chains/residues, e.g. 'B,C' or 'PROB,PROC' or 'B,C,PLP'"),
    ("ligand_chains", "auto", "Ligand: e.g. 'D,E' ('auto' = built-in split by chain count)"),
    ("reference_pdb", "none", "Pre-simulation PDB in each folder, to use its chain IDs/segids"),
    ("dry_run", "no", "yes = only show the split and write inputs; skip gmx_MMPBSA"),
]


# Non-step files the pipeline needs at runtime (packed by build.py alongside the step scripts).
SUPPORT_FILES = ["run_analysis_universal.sh", "md_topology_utils.py", "md_env.py", "mdviz.py"]


def engine_names():
    return [s for _, s, _ in PIPELINE_STEPS] + SUPPORT_FILES


def get_engine_bytes(fname):
    """Built-in source of an engine, or None if unavailable.

    When running from source (not frozen), the file next to this script wins, so
    edits take effect without repacking. Frozen builds use EMBEDDED_ENGINES.
    """
    if not getattr(sys, "frozen", False):
        disk_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), fname)
        if os.path.isfile(disk_path) and os.path.getsize(disk_path) > 0:
            with open(disk_path, "rb") as f:
                data = f.read()
            return data.replace(b"\r\n", b"\n") if fname.endswith(".sh") else data
    b64_blob = EMBEDDED_ENGINES.get(fname, "")
    if not b64_blob:
        return None
    return zlib.decompress(base64.b64decode(b64_blob.encode("ascii")))


def available_engines():
    return [f for f in engine_names() if get_engine_bytes(f) is not None]


def get_default_script_text(fname):
    raw = get_engine_bytes(fname)
    return raw.decode("utf-8", errors="replace") if raw is not None else ""


def materialize_engines(cache_dir):
    os.makedirs(cache_dir, exist_ok=True)
    os.makedirs(USER_OVERRIDE_DIR, exist_ok=True)
    for fname in engine_names():
        out_path = os.path.join(cache_dir, fname)
        override_path = os.path.join(USER_OVERRIDE_DIR, fname)
        if os.path.exists(override_path):
            shutil.copy2(override_path, out_path)
            continue
        raw_bytes = get_engine_bytes(fname)
        if raw_bytes is not None:
            with open(out_path, "wb") as f:
                f.write(raw_bytes)


def build_mmpbsa_input_text(params):
    """Record of the GUI-edited gmx_MMPBSA parameters (written as mmpbsa_gui.in).

    run_mmpbsa.py builds the mmpbsa.in that is actually executed (from
    MD_MMPBSA_PARAMS_JSON), resolving 'auto' frame values from the trajectory.
    """
    # Every key comes from DEFAULT_MMPBSA_PARAMS, so a missing key can no longer
    # raise KeyError and kill the worker thread.
    params = {**{k: d for k, d, _ in DEFAULT_MMPBSA_PARAMS}, **(params or {})}
    return f"""&general
  sys_name="MD_Suite_Analysis",
  startframe={params['startframe']},
  endframe={params['endframe']},
  interval={params['interval']},
  verbose=1,
/
&gb
  igb={params['igb']},
  saltcon={params['saltcon']},
  intdiel={params['indi']},
  extdiel={params['exdi']},
/
&pb
  istrng={params['saltcon']},
  indi={params['indi']},
  exdi={params['exdi']},
  radiopt={params['radiopt']},
/
&decomp
  idecomp={params['idecomp']},
  dec_verbose=1,
/
"""


# ==============================================================================
# 2. Universal MD File Resolver
# ==============================================================================
def score_xtc(filename, fullpath):
    fn = filename.lower()
    if fn.startswith(("#", "_gmxmmpbsa")):
        return -1000
    score = 0
    if "nopbc" in fn:
        score += 50
    if any(k in fn for k in ("cluster", "center", "fit")):
        score += 35
    if any(k in fn for k in ("md", "prod", "step5")):
        score += 25
    if any(k in fn for k in ("nvt", "npt", "em", "min", "equil")):
        score -= 40
    # Restarted runs: prefer the joined trajectory over its pieces (md_200ns_full vs md / md_continue).
    if any(k in fn for k in ("full", "whole", "complete", "concat", "joined", "merged")):
        score += 20
    if any(k in fn for k in ("first", "part", "recover", "continue", "prev", "_cut")):
        score -= 20
    try:
        score += min((os.path.getsize(fullpath) / (1024 * 1024)) * 0.05, 30)
    except OSError:
        pass
    return score


def score_tpr(filename):
    fn = filename.lower()
    if fn.startswith(("#", "_gmxmmpbsa")):
        return -1000
    score = 0
    if "protein_clean" in fn:
        score += 55
    if any(k in fn for k in ("md", "prod", "step5")):
        score += 35
    if any(k in fn for k in ("nvt", "npt", "em", "min", "equil")):
        score -= 40
    return score


def score_gro_pdb(filename):
    fn = filename.lower()
    if fn.startswith(("#", "_gmxmmpbsa", "step1", "step2")):
        return -1000
    score = 0
    if "protein_clean" in fn:
        score += 60
    if fn.endswith(".gro"):
        score += 10
    if any(k in fn for k in ("md", "prod", "step5")):
        score += 30
    if "step3" in fn:
        score += 15
    if any(k in fn for k in ("nvt", "npt", "em", "min")):
        score -= 35
    return score


def score_ndx(filename):
    fn = filename.lower()
    if fn.startswith(("#", "_gmxmmpbsa")):
        return -1000
    score = 0
    if "mmpbsa" in fn:
        score += 50
    if "custom" in fn:
        score += 40
    if fn == "index.ndx":
        score += 20
    return score


def resolve_md_files(folder, pat_xtc="*.xtc", pat_tpr="*.tpr", pat_gro="*.gro", pat_ndx="*.ndx"):
    try:
        entries = os.listdir(folder)
    except OSError:
        return None

    xtcs, tprs, gros, ndxs = [], [], [], []
    for f in entries:
        fp = os.path.join(folder, f)
        if not os.path.isfile(fp) or f.startswith("#"):
            continue
        if fnmatch.fnmatch(f, pat_xtc) and f.endswith(".xtc"):
            xtcs.append((score_xtc(f, fp), f))
        if fnmatch.fnmatch(f, pat_tpr) and f.endswith(".tpr"):
            tprs.append((score_tpr(f), f))
        if f.endswith((".gro", ".pdb")):
            if pat_gro != "*.gro" and not fnmatch.fnmatch(f, pat_gro):
                continue
            gros.append((score_gro_pdb(f), f))
        if fnmatch.fnmatch(f, pat_ndx) and f.endswith(".ndx"):
            ndxs.append((score_ndx(f), f))

    xtcs = [x for x in xtcs if x[0] > -500]
    tprs = [x for x in tprs if x[0] > -500]
    gros = [x for x in gros if x[0] > -500]
    ndxs = [x for x in ndxs if x[0] > -500]

    if not xtcs or not tprs:
        return None

    xtcs.sort(key=lambda x: x[0], reverse=True)
    tprs.sort(key=lambda x: x[0], reverse=True)
    gros.sort(key=lambda x: x[0], reverse=True)
    ndxs.sort(key=lambda x: x[0], reverse=True)

    return {
        "xtc": xtcs[0][1],
        "tpr": tprs[0][1],
        "gro": gros[0][1] if gros else "",
        "ndx": ndxs[0][1] if ndxs else "",
    }


def discover_simulation_folders(root_path, pat_xtc="*.xtc", pat_tpr="*.tpr", pat_gro="*.gro", pat_ndx="*.ndx"):
    found = []
    direct = resolve_md_files(root_path, pat_xtc, pat_tpr, pat_gro, pat_ndx)
    if direct:
        found.append((os.path.abspath(root_path), direct))
        return found

    for dirpath, dirnames, _ in os.walk(root_path):
        dirnames[:] = [
            d for d in sorted(dirnames)
            if not d.startswith((".", "_", "toppar", "__pycache__"))
        ]
        if os.path.abspath(dirpath) == os.path.abspath(root_path):
            continue
        resolved = resolve_md_files(dirpath, pat_xtc, pat_tpr, pat_gro, pat_ndx)
        if resolved:
            found.append((os.path.abspath(dirpath), resolved))
            dirnames[:] = []
    return found


def stage_canonical_aliases(folder, resolved, stage0_selected=False):
    alias_map = {
        "md_noPBC.xtc": resolved.get("xtc"),
        "md.tpr": resolved.get("tpr"),
        "protein_clean.gro": resolved.get("gro") if resolved.get("gro", "").endswith(".gro") else None,
        "index.ndx": resolved.get("ndx"),
    }
    if stage0_selected:
        # Stage 0 (prep_gmx.py) writes the real PBC-corrected, solvent-stripped files.
        # Aliasing (on Windows: copying) the raw md.xtc / md.gro under these names
        # would hand downstream modules unprocessed, fully solvated data.
        alias_map.pop("md_noPBC.xtc", None)
        alias_map.pop("protein_clean.gro", None)
    for canonical, actual in alias_map.items():
        if not actual or canonical == actual:
            continue
        target_path = os.path.join(folder, canonical)
        src_path = os.path.join(folder, actual)
        if not os.path.exists(target_path) and os.path.exists(src_path):
            try:
                os.symlink(actual, target_path)
            except OSError:
                try:
                    shutil.copy2(src_path, target_path)
                except OSError:
                    pass


class QueueStream(io.TextIOBase):
    def __init__(self, log_fn):
        self.log_fn = log_fn

    def write(self, s):
        if s:
            self.log_fn(s)
        return len(s)

    def flush(self):
        pass


# ==============================================================================
# 3. Main Desktop GUI with Interactive Popups
# ==============================================================================
class MDPipelineGUI:
    def __init__(self, root):
        self.root = root
        self.root.title("GROMACS & MM-PBSA/GBSA Automated Analysis Suite")
        self.root.geometry("1300x850")
        self.root.minsize(1024, 680)

        self.runtime_dir = tempfile.mkdtemp(prefix="md_suite_engines_")
        materialize_engines(self.runtime_dir)

        self.targets = {}
        self.log_queue = queue.Queue()
        self.is_running = False
        self.stop_requested = False

        # Remember user choices across batch folders if "Apply to all folders" is checked
        self.batch_input_cache = {}
        self.mmpbsa_params = {k: default for k, default, _ in DEFAULT_MMPBSA_PARAMS}

        self.ui_scale = tk.DoubleVar(value=1.10)
        self.plot_font_scale = tk.DoubleVar(value=1.00)
        self.plot_style = tk.StringVar(value="Modern")

        self.font_ui = tkfont.Font(family="Segoe UI", size=11)
        self.font_ui_bold = tkfont.Font(family="Segoe UI", size=11, weight="bold")
        self.font_title = tkfont.Font(family="Segoe UI", size=15, weight="bold")
        self.font_mono = tkfont.Font(family="Consolas", size=10)

        self.style = ttk.Style()
        try:
            self.style.theme_use("vista" if sys.platform == "win32" else "clam")
        except tk.TclError:
            pass

        self._build_ui()
        self.apply_ui_scaling()
        self._bind_shortcuts()
        self._poll_logs()

    def _bind_shortcuts(self):
        self.root.bind("<Control-plus>", lambda e: self.step_ui_scale(0.1))
        self.root.bind("<Control-equal>", lambda e: self.step_ui_scale(0.1))
        self.root.bind("<Control-minus>", lambda e: self.step_ui_scale(-0.1))
        self.root.bind("<Control-0>", lambda e: self.set_ui_scale(1.10))

    def step_ui_scale(self, delta):
        new_val = round(min(2.0, max(0.8, self.ui_scale.get() + delta)), 2)
        self.ui_scale.set(new_val)
        self.apply_ui_scaling()

    def set_ui_scale(self, val):
        self.ui_scale.set(val)
        self.apply_ui_scaling()

    def apply_ui_scaling(self, *_):
        scale = self.ui_scale.get()
        base_pt = int(round(10 * scale))
        hdr_pt = int(round(14 * scale))
        row_h = int(round(26 * scale))

        self.font_ui.configure(size=base_pt)
        self.font_ui_bold.configure(size=base_pt)
        self.font_title.configure(size=hdr_pt)
        self.font_mono.configure(size=max(9, base_pt))

        for fname in ("TkDefaultFont", "TkTextFont", "TkMenuFont", "TkHeadingFont"):
            try:
                tkfont.nametofont(fname).configure(size=base_pt)
            except tk.TclError:
                pass

        for widget_style in ("TLabel", "TButton", "TCheckbutton", "TEntry", "TSpinbox", "TCombobox"):
            self.style.configure(widget_style, font=self.font_ui)
        self.style.configure("TLabelframe.Label", font=self.font_ui_bold)
        self.style.configure("Treeview", font=self.font_ui, rowheight=row_h)
        self.style.configure("Treeview.Heading", font=self.font_ui_bold)

        try:
            self.root.tk.call("tk", "scaling", 1.333 * scale)
        except tk.TclError:
            pass

        self.lbl_ui_pct.configure(text=f"{int(round(scale * 100))}%")

    def _build_ui(self):
        hdr_frame = ttk.Frame(self.root, padding=(12, 10))
        hdr_frame.pack(fill=tk.X)

        self.title_lbl = ttk.Label(
            hdr_frame, text="MD Post-Processing & MM-PBSA/GBSA Batch Suite", font=self.font_title
        )
        self.title_lbl.pack(side=tk.LEFT)
        readme_lbl = ttk.Label(hdr_frame, text="[README & Guide ↗]", foreground="#0066cc", cursor="hand2", font=self.font_ui_bold)
        readme_lbl.pack(side=tk.LEFT, padx=(14, 0))
        readme_lbl.bind("<Button-1>", lambda e: messagebox.showinfo("Quick Guide & Documentation", "1. Click '+ Add Folder' on a single run or parent folder of multiple runs.\n2. Wildcards (*.xtc, *.tpr, *) auto-select production files and skip equilibration/EM.\n3. Edit any mapping via 'Edit Selected Files', or customize code via 'Edit Module Code...'.\n\nFull docs & updates: https://github.com/neeldas44/MD-Analysis-Suite"))
        setup_lbl = ttk.Label(hdr_frame, text="[Setup MM-PBSA Engine]", foreground="#0b7a3e", cursor="hand2", font=self.font_ui_bold)
        setup_lbl.pack(side=tk.LEFT, padx=(14, 0))
        setup_lbl.bind("<Button-1>", lambda e: self.launch_mmpbsa_setup())

        scale_box = ttk.Frame(hdr_frame)
        scale_box.pack(side=tk.RIGHT)

        ttk.Label(scale_box, text="UI Font Scale:").pack(side=tk.LEFT, padx=(0, 4))
        ttk.Button(scale_box, text="A-", width=3, command=lambda: self.step_ui_scale(-0.1)).pack(side=tk.LEFT)
        self.lbl_ui_pct = ttk.Label(scale_box, text="110%", width=5, anchor=tk.CENTER)
        self.lbl_ui_pct.pack(side=tk.LEFT, padx=2)
        ttk.Button(scale_box, text="A+", width=3, command=lambda: self.step_ui_scale(0.1)).pack(side=tk.LEFT, padx=(0, 14))

        ttk.Label(scale_box, text="Plot Style:").pack(side=tk.LEFT, padx=(0, 4))
        ttk.Combobox(
            scale_box, textvariable=self.plot_style, values=["Modern", "Classic"],
            state="readonly", width=8, font=self.font_ui
        ).pack(side=tk.LEFT, padx=(0, 14))

        ttk.Label(scale_box, text="Figure Font Multiplier:").pack(side=tk.LEFT, padx=(0, 4))
        ttk.Spinbox(
            scale_box, from_=0.7, to=1.8, increment=0.1, textvariable=self.plot_font_scale,
            width=5, format="%.1f", font=self.font_ui
        ).pack(side=tk.LEFT)

        pat_frame = ttk.LabelFrame(
            self.root, text="File Discovery Patterns (Customize for External Naming Conventions)", padding=(10, 6)
        )
        pat_frame.pack(fill=tk.X, padx=12, pady=(0, 8))

        self.var_pat_xtc = tk.StringVar(value="*.xtc")
        self.var_pat_tpr = tk.StringVar(value="*.tpr")
        self.var_pat_gro = tk.StringVar(value="*")
        self.var_pat_ndx = tk.StringVar(value="*.ndx")

        for col_i, (lbl, var) in enumerate([
            ("Trajectory (.xtc):", self.var_pat_xtc),
            ("Run Input (.tpr):", self.var_pat_tpr),
            ("Structure (.gro/.pdb):", self.var_pat_gro),
            ("Index (.ndx):", self.var_pat_ndx),
        ]):
            ttk.Label(pat_frame, text=lbl).grid(row=0, column=col_i * 2, padx=(4, 4), sticky=tk.W)
            ttk.Entry(pat_frame, textvariable=var, width=14, font=self.font_ui).grid(
                row=0, column=col_i * 2 + 1, padx=(0, 10), sticky=tk.W
            )

        ttk.Button(pat_frame, text="Re-Scan Queued Folders", command=self.rescan_all).grid(row=0, column=8, padx=4)
        ttk.Label(pat_frame, text="Leave wildcards as-is to auto-rank production files (e.g. md_noPBC, prod, step5, protein_clean) and skip em/nvt/npt. Filter only if needed (e.g. prod_*.xtc).", foreground="#555555").grid(row=1, column=0, columnspan=9, sticky=tk.W, padx=(4, 0), pady=(5, 0))

        paned = ttk.PanedWindow(self.root, orient=tk.VERTICAL)
        paned.pack(fill=tk.BOTH, expand=True, padx=12, pady=(0, 10))

        top_pane = ttk.Frame(paned)
        paned.add(top_pane, weight=3)

        left_frame = ttk.LabelFrame(
            top_pane, text="Target Simulation Directories (Flat or Nested Parent Folders)", padding=8
        )
        left_frame.pack(side=tk.LEFT, fill=tk.BOTH, expand=True, padx=(0, 6))

        btn_bar = ttk.Frame(left_frame)
        btn_bar.pack(fill=tk.X, pady=(0, 6))
        ttk.Button(btn_bar, text="+ Add Folder (Auto-Discover)", command=self.add_folder).pack(side=tk.LEFT, padx=(0, 4))
        ttk.Button(btn_bar, text="Edit Selected Files", command=self.edit_selected_mapping).pack(side=tk.LEFT, padx=4)
        ttk.Button(btn_bar, text="Remove Selected", command=self.remove_selected).pack(side=tk.LEFT, padx=4)
        ttk.Button(btn_bar, text="Clear All", command=self.clear_all).pack(side=tk.LEFT, padx=4)
        ttk.Button(btn_bar, text="View Plots", command=self.view_plots).pack(side=tk.LEFT, padx=4)

        cols = ("status", "folder", "xtc", "tpr", "gro", "ndx")
        self.tree = ttk.Treeview(left_frame, columns=cols, show="headings", selectmode="extended", height=10)
        for col_id, col_txt, w, anc in [
            ("status", "Status", 90, tk.CENTER),
            ("folder", "Simulation Folder", 260, tk.W),
            ("xtc", "Trajectory", 120, tk.W),
            ("tpr", "Topology (.tpr)", 120, tk.W),
            ("gro", "Structure", 120, tk.W),
            ("ndx", "Index", 100, tk.W),
        ]:
            self.tree.heading(col_id, text=col_txt)
            self.tree.column(col_id, width=w, anchor=anc)

        y_scroll = ttk.Scrollbar(left_frame, orient=tk.VERTICAL, command=self.tree.yview)
        self.tree.configure(yscrollcommand=y_scroll.set)
        self.tree.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        y_scroll.pack(side=tk.RIGHT, fill=tk.Y)

        right_frame = ttk.LabelFrame(top_pane, text="Bundled Analysis Modules & Customization", padding=8)
        right_frame.pack(side=tk.RIGHT, fill=tk.Y, padx=(6, 0))

        sel_bar = ttk.Frame(right_frame)
        sel_bar.pack(fill=tk.X, pady=(0, 4))
        ttk.Button(sel_bar, text="Post-MMPBSA", command=self.select_post_mmpbsa).pack(side=tk.LEFT, padx=(0, 3))
        ttk.Button(sel_bar, text="All", command=self.select_all_steps).pack(side=tk.LEFT, padx=3)
        ttk.Button(sel_bar, text="None", command=self.deselect_all_steps).pack(side=tk.LEFT, padx=3)
        ttk.Button(sel_bar, text="Edit Module Code...", command=self.open_script_editor).pack(side=tk.RIGHT, padx=(6, 0))

        self.step_vars = []
        for label, script_name, default_on in PIPELINE_STEPS:
            if get_engine_bytes(script_name) is None:
                continue
            var = tk.BooleanVar(value=default_on)
            self.step_vars.append((var, label, script_name))
            is_mod = os.path.exists(os.path.join(USER_OVERRIDE_DIR, script_name))
            disp_lbl = f"{label} [Modified]" if is_mod else label
            ttk.Checkbutton(right_frame, text=disp_lbl, variable=var).pack(anchor=tk.W, pady=2)

        run_bar = ttk.Frame(right_frame)
        run_bar.pack(fill=tk.X, pady=(10, 0))
        self.btn_run = ttk.Button(run_bar, text="Run Batch Pipeline", command=self.start_pipeline)
        self.btn_run.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=(0, 4))
        self.btn_stop = ttk.Button(run_bar, text="Stop", command=self.request_stop, state=tk.DISABLED)
        self.btn_stop.pack(side=tk.RIGHT)

        bot_pane = ttk.LabelFrame(paned, text="Live Execution Console", padding=6)
        paned.add(bot_pane, weight=2)

        self.console = scrolledtext.ScrolledText(
            bot_pane, height=11, bg="#1e1e1e", fg="#e0e0e0", font=self.font_mono, state=tk.DISABLED
        )
        self.console.pack(fill=tk.BOTH, expand=True)

    # --------------------------------------------------------------------------
    # Popup 1: Pre-Flight MM/GBSA & MM/PBSA Parameter Dialog
    # --------------------------------------------------------------------------
    def prompt_mmpbsa_parameters(self):
        """
        Opens a modal parameter form whenever 'run_mmpbsa.py' is selected.
        Returns True if user confirms, False if cancelled.
        """
        dlg = tk.Toplevel(self.root)
        dlg.title("MM/GBSA & MM/PBSA Calculation Parameters")
        # No fixed size: Tk fits the dialog to its content, so it isn't clipped under Windows display scaling.
        dlg.transient(self.root)
        dlg.grab_set()

        confirmed = {"ok": False}
        entry_vars = {}

        ttk.Label(
            dlg,
            text="Review or edit MM/GBSA & MM/PBSA parameters before starting:",
            font=self.font_ui_bold,
        ).pack(anchor=tk.W, padx=14, pady=(12, 8))

        grid_frame = ttk.Frame(dlg, padding=(14, 4))
        grid_frame.pack(fill=tk.BOTH, expand=True)

        for idx, (param_key, default_val, desc) in enumerate(DEFAULT_MMPBSA_PARAMS):
            ttk.Label(grid_frame, text=f"{param_key}:", font=self.font_ui_bold).grid(
                row=idx, column=0, sticky=tk.W, pady=4, padx=(0, 8)
            )
            var = tk.StringVar(value=self.mmpbsa_params.get(param_key, default_val))
            entry_vars[param_key] = var
            ttk.Entry(grid_frame, textvariable=var, width=14, font=self.font_ui).grid(
                row=idx, column=1, sticky=tk.W, pady=4, padx=(0, 12)
            )
            ttk.Label(grid_frame, text=desc, foreground="#444444").grid(
                row=idx, column=2, sticky=tk.W, pady=4
            )

        btn_bar = ttk.Frame(dlg, padding=(14, 10))
        btn_bar.pack(fill=tk.X)

        def reset_defaults():
            for k, d_val, _ in DEFAULT_MMPBSA_PARAMS:
                entry_vars[k].set(d_val)

        def on_confirm():
            for k, var in entry_vars.items():
                val = var.get().strip()
                if not val:
                    messagebox.showwarning("Missing Value", f"Parameter '{k}' cannot be empty.", parent=dlg)
                    return
                self.mmpbsa_params[k] = val
            confirmed["ok"] = True
            dlg.destroy()

        ttk.Button(btn_bar, text="Reset Defaults", command=reset_defaults).pack(side=tk.LEFT)
        ttk.Button(btn_bar, text="Cancel Run", command=dlg.destroy).pack(side=tk.RIGHT, padx=(6, 0))
        ttk.Button(btn_bar, text="Apply & Start Pipeline", command=on_confirm).pack(side=tk.RIGHT)

        self.root.wait_window(dlg)
        return confirmed["ok"]

    # --------------------------------------------------------------------------
    # Popup 2: Live Thread-Safe input() Interceptor Dialog
    # --------------------------------------------------------------------------
    def gui_input_prompt(self, script_name, folder_name, prompt_text=""):
        """
        Called from worker thread whenever an analysis script calls input().
        Pauses worker thread until user chooses Option 1 (Custom Input) or Option 2 (Auto-Detect / Default).
        """
        cache_key = (script_name, prompt_text.strip())
        if cache_key in self.batch_input_cache:
            cached = self.batch_input_cache[cache_key]
            self.log(f"[AUTO-REPLY] Reusing batch choice for {script_name}: '{cached or 'Auto-Detect / Default'}'\n")
            return cached

        done_event = threading.Event()
        result_box = {"value": ""}

        def _show_dialog():
            dlg = tk.Toplevel(self.root)
            dlg.title(f"Input Required — {script_name}")
            dlg.geometry("620x320")
            dlg.transient(self.root)
            dlg.grab_set()
            dlg.protocol("WM_DELETE_WINDOW", lambda: choose_auto())

            ttk.Label(
                dlg,
                text=f"Module '{script_name}' paused on folder '{folder_name}':",
                font=self.font_ui_bold,
            ).pack(anchor=tk.W, padx=14, pady=(12, 6))

            msg_box = scrolledtext.ScrolledText(
                dlg, height=5, font=self.font_mono, bg="#f4f4f4", relief=tk.SOLID, borderwidth=1
            )
            msg_box.insert("1.0", prompt_text.strip() or "Enter custom values or choose Auto-Detect / Default:")
            msg_box.configure(state=tk.DISABLED)
            msg_box.pack(fill=tk.X, padx=14, pady=(0, 10))

            input_frame = ttk.Frame(dlg, padding=(14, 0))
            input_frame.pack(fill=tk.X)
            ttk.Label(input_frame, text="Option 1 — Custom Input (e.g. D24, E26, T58 or index #):").pack(anchor=tk.W)
            user_var = tk.StringVar(value="")
            ent = ttk.Entry(input_frame, textvariable=user_var, font=self.font_ui)
            ent.pack(fill=tk.X, pady=(4, 8))
            ent.focus_set()

            apply_all_var = tk.BooleanVar(value=False)
            ttk.Checkbutton(
                input_frame,
                text="Apply this same choice to all remaining folders in this batch",
                variable=apply_all_var,
            ).pack(anchor=tk.W, pady=(0, 8))

            def finish(val):
                result_box["value"] = val
                if apply_all_var.get():
                    self.batch_input_cache[cache_key] = val
                dlg.destroy()
                done_event.set()

            def choose_custom(*_):
                finish(user_var.get().strip())

            def choose_auto():
                finish("")

            ent.bind("<Return>", choose_custom)

            btn_row = ttk.Frame(dlg, padding=(14, 6))
            btn_row.pack(fill=tk.X)
            ttk.Button(
                btn_row,
                text="Option 1: Submit Custom Input",
                command=choose_custom,
            ).pack(side=tk.LEFT, padx=(0, 8))
            ttk.Button(
                btn_row,
                text="Option 2: Use Auto-Detect / Default",
                command=choose_auto,
            ).pack(side=tk.RIGHT)

        self.root.after(0, _show_dialog)
        done_event.wait()
        self.log(f"[INPUT] Selected: '{result_box['value'] or 'Auto-Detect / Default'}'\n")
        return result_box["value"]

    # --------------------------------------------------------------------------
    # Built-In Module Code Editor & Developer .exe Rebuilder
    # --------------------------------------------------------------------------
    def open_script_editor(self):
        avail = available_engines()
        if not avail:
            messagebox.showinfo("No Embedded Modules", "No bundled modules found in this build.")
            return

        dlg = tk.Toplevel(self.root)
        dlg.title("Customize Analysis Module Code (Persistent User Overrides)")
        dlg.geometry("920x660")
        dlg.transient(self.root)
        dlg.grab_set()

        top_bar = ttk.Frame(dlg, padding=8)
        top_bar.pack(fill=tk.X)

        ttk.Label(top_bar, text="Select Script:").pack(side=tk.LEFT, padx=(0, 6))
        script_names = avail
        selected_script = tk.StringVar(value=script_names[0])

        combo = ttk.Combobox(top_bar, textvariable=selected_script, values=script_names, state="readonly", width=34, font=self.font_ui)
        combo.pack(side=tk.LEFT, padx=(0, 12))

        status_lbl = ttk.Label(top_bar, text="", foreground="#1b7837")
        status_lbl.pack(side=tk.LEFT)

        editor = scrolledtext.ScrolledText(dlg, font=self.font_mono, bg="#1e1e1e", fg="#e0e0e0", insertbackground="white", undo=True)
        editor.pack(fill=tk.BOTH, expand=True, padx=8, pady=(0, 8))

        def load_selected(*_):
            fn = selected_script.get()
            override_p = os.path.join(USER_OVERRIDE_DIR, fn)
            if os.path.exists(override_p):
                with open(override_p, "r", encoding="utf-8") as f:
                    txt = f.read()
                status_lbl.configure(text="Status: Active User Override")
            else:
                txt = get_default_script_text(fn)
                status_lbl.configure(text="Status: Built-in Default")
            editor.delete("1.0", tk.END)
            editor.insert("1.0", txt)

        def save_override():
            fn = selected_script.get()
            code_txt = editor.get("1.0", tk.END)
            os.makedirs(USER_OVERRIDE_DIR, exist_ok=True)
            # newline="\n" keeps shell scripts LF-only on Windows (CRLF breaks bash)
            with open(os.path.join(USER_OVERRIDE_DIR, fn), "w", encoding="utf-8", newline="\n") as f:
                f.write(code_txt)
            materialize_engines(self.runtime_dir)
            status_lbl.configure(text="Status: Saved & Active Immediately!")
            self.log(f"[CUSTOMIZE] Saved user override for '{fn}' -> {USER_OVERRIDE_DIR}\n")

        def reset_default():
            fn = selected_script.get()
            override_p = os.path.join(USER_OVERRIDE_DIR, fn)
            if os.path.exists(override_p):
                os.remove(override_p)
            materialize_engines(self.runtime_dir)
            load_selected()
            self.log(f"[CUSTOMIZE] Restored '{fn}' to built-in default.\n")

        def rebuild_dev_exe():
            src_dir = os.path.dirname(os.path.abspath(__file__))
            ps_script = os.path.join(src_dir, "rebuild_suite.ps1")
            if not os.path.exists(ps_script):
                messagebox.showinfo(
                    "Override Already Active",
                    "Your edits are already saved and active immediately for all future runs!\n\n"
                    f"Saved location:\n{USER_OVERRIDE_DIR}",
                )
                return
            fn = selected_script.get()
            with open(os.path.join(src_dir, fn), "w", encoding="utf-8") as f:
                f.write(editor.get("1.0", tk.END))
            dlg.destroy()
            self.log("\n[REBUILD] Running rebuild_suite.ps1 in background...\n")
            threading.Thread(
                target=lambda: subprocess.run(["powershell", "-ExecutionPolicy", "Bypass", "-File", ps_script]),
                daemon=True,
            ).start()

        combo.bind("<<ComboboxSelected>>", load_selected)
        load_selected()

        bot_bar = ttk.Frame(dlg, padding=(8, 4, 8, 10))
        bot_bar.pack(fill=tk.X)
        ttk.Button(bot_bar, text="Save & Apply Override (Immediate)", command=save_override).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Button(bot_bar, text="Reset to Built-in Default", command=reset_default).pack(side=tk.LEFT, padx=6)
        ttk.Button(bot_bar, text="Rebuild Standalone .exe (Dev)", command=rebuild_dev_exe).pack(side=tk.RIGHT)

    # --------------------------------------------------------------------------
    # Folder Management
    # --------------------------------------------------------------------------
    # --------------------------------------------------------------------------
    # Plot viewer
    # --------------------------------------------------------------------------
    def view_plots(self):
        """Show the plots of the selected runs (or of every queued run) in one window.

        Every engine writes its figures straight into the run folder with matplotlib, and
        until now nothing displayed them: the only way to see what an analysis produced was
        to leave the app and open a file browser.
        """
        sel = list(self.tree.selection()) or list(self.targets)
        if not sel:
            messagebox.showinfo("No Runs", "Add a run folder first; its plots appear here once an analysis has produced them.")
            return
        found = []
        for folder in sel:
            for name in sorted(os.listdir(folder)) if os.path.isdir(folder) else []:
                if name.lower().endswith(".png"):
                    found.append((folder, os.path.join(folder, name)))
        if not found:
            messagebox.showinfo(
                "No Plots Yet",
                "No .png figures in:\n" + "\n".join(sel[:6])
                + "\n\nRun an analysis first; each module writes its figures into the run folder.")
            return
        PlotWindow(self.root if hasattr(self, "root") else self.tree.winfo_toplevel(), found, self.log)

    def add_folder(self):
        chosen = filedialog.askdirectory(title="Select MD Simulation Folder or Parent Batch Directory")
        if not chosen:
            return
        self.add_folder_path(chosen)

    def add_folder_path(self, chosen, quiet=False):
        """Queue a run folder (or a parent of several) without going through the dialog.

        Split out of add_folder so a folder can also arrive on the command line: a calling program
        hands over the run it has just finished, and the user would otherwise have to browse
        back to a path they had just watched it write.

        quiet suppresses the "nothing found" pop-up, because on startup the folder comes from
        another program rather than from someone picking it.
        """
        discovered = discover_simulation_folders(
            chosen,
            self.var_pat_xtc.get().strip() or "*.xtc",
            self.var_pat_tpr.get().strip() or "*.tpr",
            self.var_pat_gro.get().strip() or "*.gro",
            self.var_pat_ndx.get().strip() or "*.ndx",
        )
        if not discovered:
            if quiet:
                self.log(f"[DISCOVER] No run with both .xtc and .tpr under '{chosen}' yet.\n")
                return 0
            messagebox.showwarning(
                "No MD Runs Detected",
                f"No folders containing both trajectory (.xtc) and topology (.tpr) files were found under:\n{chosen}",
            )
            return 0

        added = 0
        for folder_path, resolved in discovered:
            if folder_path not in self.targets:
                self.targets[folder_path] = resolved
                self.tree.insert(
                    "", tk.END, iid=folder_path,
                    values=("Queued", folder_path, resolved["xtc"], resolved["tpr"], resolved["gro"] or "(none)", resolved["ndx"] or "(none)"),
                )
                added += 1
        self.log(f"[DISCOVER] Added {added} simulation folder(s) from '{chosen}'.\n")
        return added


    def launch_mmpbsa_setup(self):
        import threading
        win = tk.Toplevel(self.root)
        win.title("MM-PBSA / GROMACS Engine Auto-Setup")
        win.geometry("740x420")
        txt = tk.Text(win, bg="#111111", fg="#e6e6e6", font=("Consolas", 9))
        txt.pack(fill=tk.BOTH, expand=True, padx=8, pady=8)
        def log(msg):
            win.after(0, lambda m=msg: (txt.insert(tk.END, m + "\n"), txt.see(tk.END)))
        def worker():
            try:
                import mmpbsa_bootstrap
                ok = mmpbsa_bootstrap.install_mmpbsa_engine(log)
                log("[SUCCESS] Setup finished! You can close this window and run MM-PBSA." if ok else "[NOTICE] Setup paused or incomplete — review messages above.")
            except Exception as ex:
                log(f"[ERROR] {ex}")
        threading.Thread(target=worker, daemon=True).start()

    def rescan_all(self):
        for fp in list(self.targets.keys()):
            resolved = resolve_md_files(
                fp,
                self.var_pat_xtc.get().strip() or "*.xtc",
                self.var_pat_tpr.get().strip() or "*.tpr",
                self.var_pat_gro.get().strip() or "*.gro",
                self.var_pat_ndx.get().strip() or "*.ndx",
            )
            if resolved:
                self.targets[fp] = resolved
                self.tree.item(
                    fp,
                    values=("Queued", fp, resolved["xtc"], resolved["tpr"], resolved["gro"] or "(none)", resolved["ndx"] or "(none)"),
                )
        self.log("[RESCAN] Re-evaluated file mappings across queued folders.\n")

    def edit_selected_mapping(self):
        sel = self.tree.selection()
        if not sel:
            messagebox.showinfo("Select Folder", "Select a folder row in the table first.")
            return
        fp = sel[0]
        res = self.targets[fp]
        files_in_dir = sorted([f for f in os.listdir(fp) if os.path.isfile(os.path.join(fp, f))])

        dlg = tk.Toplevel(self.root)
        dlg.title(f"File Override — {os.path.basename(fp)}")
        dlg.geometry("520x270")
        dlg.transient(self.root)
        dlg.grab_set()

        entries = {}
        for idx, (key, label) in enumerate([
            ("xtc", "Trajectory (.xtc):"),
            ("tpr", "Topology (.tpr):"),
            ("gro", "Structure (.gro/.pdb):"),
            ("ndx", "Index (.ndx):"),
        ]):
            ttk.Label(dlg, text=label).grid(row=idx, column=0, padx=10, pady=8, sticky=tk.W)
            cb = ttk.Combobox(dlg, values=[""] + files_in_dir, width=36, font=self.font_ui)
            cb.set(res.get(key, ""))
            cb.grid(row=idx, column=1, padx=10, pady=8)
            entries[key] = cb

        def save_override():
            for k in entries:
                self.targets[fp][k] = entries[k].get().strip()
            r = self.targets[fp]
            self.tree.item(fp, values=("Queued", fp, r["xtc"], r["tpr"], r["gro"] or "(none)", r["ndx"] or "(none)"))
            dlg.destroy()

        ttk.Button(dlg, text="Apply Override", command=save_override).grid(row=4, column=1, pady=12, sticky=tk.E, padx=10)

    def remove_selected(self):
        for item in self.tree.selection():
            self.targets.pop(item, None)
            self.tree.delete(item)

    def clear_all(self):
        self.targets.clear()
        for item in self.tree.get_children():
            self.tree.delete(item)

    def select_post_mmpbsa(self):
        for var, _, script in self.step_vars:
            var.set(script != "run_mmpbsa.py")

    def select_all_steps(self):
        for var, _, _ in self.step_vars:
            var.set(True)

    def deselect_all_steps(self):
        for var, _, _ in self.step_vars:
            var.set(False)

    # --------------------------------------------------------------------------
    # In-Process Execution Engine with Live input() Interception
    # --------------------------------------------------------------------------
    def log(self, text):
        self.log_queue.put(text)

    def _poll_logs(self):
        n_chunks = 0
        while not self.log_queue.empty() and n_chunks < 100:
            n_chunks += 1
            msg = self.log_queue.get_nowait()
            self.console.configure(state=tk.NORMAL)
            self.console.insert(tk.END, msg)
            self.console.see(tk.END)
            self.console.configure(state=tk.DISABLED)
        self.root.after(100, self._poll_logs)

    def _set_status(self, folder, status_text):
        def _update():
            if self.tree.exists(folder):
                vals = list(self.tree.item(folder, "values"))
                vals[0] = status_text
                self.tree.item(folder, values=vals)
        self.root.after(0, _update)

    def start_pipeline(self):
        if self.is_running:
            return
        if not self.targets:
            messagebox.showwarning("Empty Queue", "Add at least one simulation folder before running.")
            return
        active_scripts = [s for var, _, s in self.step_vars if var.get()]
        if not active_scripts:
            messagebox.showwarning("No Modules Selected", "Select at least one analysis module.")
            return

        # Pop up MM/GBSA & MM/PBSA parameter editor BEFORE running if run_mmpbsa.py is selected
        if "run_mmpbsa.py" in active_scripts:
            if not self.prompt_mmpbsa_parameters():
                self.log("[CANCELLED] Pipeline aborted at MM/GBSA & MM/PBSA parameter dialog.\n")
                return

        self.batch_input_cache.clear()
        self.is_running = True
        self.stop_requested = False
        self.btn_run.configure(state=tk.DISABLED)
        self.btn_stop.configure(state=tk.NORMAL)

        thread = threading.Thread(
            target=self._run_worker,
            args=(list(self.targets.items()), active_scripts, float(self.plot_font_scale.get()),
                  dict(self.mmpbsa_params), self.plot_style.get()),
            daemon=True,
        )
        thread.start()

    def request_stop(self):
        self.stop_requested = True
        self.log("\n[STOP] Stop requested — halting after active module...\n")

    def _run_worker(self, items, scripts, fig_font_mult, mmpbsa_cfg, plot_style="Modern"):
        import matplotlib as mpl
        mpl.use("Agg")

        orig_cwd = os.getcwd()
        orig_stdout, orig_stderr = sys.stdout, sys.stderr
        orig_input = builtins.input
        stream_proxy = QueueStream(self.log)

        for folder, resolved in items:
            if self.stop_requested:
                break

            folder_short = os.path.basename(folder)
            self._set_status(folder, "Running...")
            self.log("\n" + "=" * 80 + "\n")
            self.log(f"[FOLDER] {folder}\n")
            self.log(f"  XTC: {resolved['xtc']} | TPR: {resolved['tpr']} | GRO: {resolved['gro']} | NDX: {resolved['ndx']}\n")
            self.log("=" * 80 + "\n")

            try:
                stage_canonical_aliases(folder, resolved, stage0_selected="prep_gmx.py" in scripts)

                # Write GUI-configured MM/GBSA & MM/PBSA input file and export env vars
                mmpbsa_in_path = os.path.join(folder, "mmpbsa_gui.in")
                if "run_mmpbsa.py" in scripts:
                    with open(mmpbsa_in_path, "w", encoding="utf-8") as mf:
                        mf.write(build_mmpbsa_input_text(mmpbsa_cfg))
                    os.environ["MD_MMPBSA_IN"] = mmpbsa_in_path
                    os.environ["MD_MMPBSA_PARAMS_JSON"] = json.dumps(mmpbsa_cfg)
                    for k, v in mmpbsa_cfg.items():
                        os.environ[f"MMPBSA_{k.upper()}"] = str(v)

                os.environ["MPLBACKEND"] = "Agg"
                os.environ["MD_FIG_FONT_SCALE"] = str(fig_font_mult)
                os.environ["MD_PLOT_STYLE"] = "classic" if plot_style == "Classic" else "modern"
                os.environ["MD_XTC"] = resolved["xtc"]
                os.environ["MD_TPR"] = resolved["tpr"]
                os.environ["MD_GRO"] = resolved["gro"]
                os.environ["MD_NDX"] = resolved["ndx"]
            except Exception:
                self.log(f"[EXCEPTION] Pre-module setup failed:\n{traceback.format_exc()}\n")
                self._set_status(folder, "Error")
                continue

            folder_ok = True
            for script in scripts:
                if self.stop_requested:
                    folder_ok = False
                    break

                script_path = os.path.join(self.runtime_dir, script)
                self.log(f"\n>>> Executing Module: {script}\n")

                # Intercept any builtins.input() call inside this module with a GUI popup
                def hooked_input(prompt="", _s=script, _f=folder_short):
                    if prompt:
                        self.log(str(prompt) + "\n")
                    return self.gui_input_prompt(_s, _f, str(prompt))

                script_ok = True
                try:
                    os.chdir(folder)
                    sys.stdout = stream_proxy
                    sys.stderr = stream_proxy
                    builtins.input = hooked_input

                    # Reset to the chosen style first: every script shares this process, so
                    # without it one script's rcParams (and the font multiplier) carry into
                    # the next.
                    mpl.rcdefaults()
                    mpl.use("Agg")
                    if plot_style != "Classic":
                        if self.runtime_dir not in sys.path:
                            sys.path.insert(0, self.runtime_dir)
                        import mdviz
                        mdviz.apply()

                    base_rc = {
                        k: mpl.rcParams[k]
                        for k in ("font.size", "axes.labelsize", "axes.titlesize", "xtick.labelsize", "ytick.labelsize", "legend.fontsize", "figure.titlesize")
                        if isinstance(mpl.rcParams.get(k), (int, float))
                    }
                    if abs(fig_font_mult - 1.0) > 1e-3:
                        for k, v in base_rc.items():
                            mpl.rcParams[k] = round(v * fig_font_mult, 1)

                    runpy.run_path(script_path, run_name="__main__")
                except SystemExit as se:
                    if se.code not in (0, None):
                        self.log(f"[ERROR] {script} exited with code {se.code}\n")
                        script_ok = folder_ok = False
                except Exception:
                    self.log(f"[EXCEPTION] Error in {script}:\n{traceback.format_exc()}\n")
                    script_ok = folder_ok = False
                finally:
                    builtins.input = orig_input
                    sys.stdout = orig_stdout
                    sys.stderr = orig_stderr
                    os.chdir(orig_cwd)

                # Every step after MM-PBSA reads its output; running them on missing/stale files makes empty or wrong figures.
                if script == "run_mmpbsa.py" and not script_ok:
                    self.log("[SKIP] MM-PBSA failed — skipping the MM-dependent steps for this folder.\n")
                    break
                if script == "run_mmpbsa.py" and str(mmpbsa_cfg.get("dry_run", "no")).strip().lower().startswith("y"):
                    self.log("[SKIP] MM-PBSA dry run — skipping the MM-dependent steps for this folder.\n")
                    break

            self._set_status(folder, "Done" if folder_ok else "Error")

        self.log("\n" + "=" * 80 + "\n[COMPLETE] Batch pipeline execution finished.\n" + "=" * 80 + "\n")
        self.is_running = False
        self.root.after(0, lambda: self.btn_run.configure(state=tk.NORMAL))
        self.root.after(0, lambda: self.btn_stop.configure(state=tk.DISABLED))

    def cleanup(self):
        shutil.rmtree(self.runtime_dir, ignore_errors=True)


if __name__ == "__main__":
    root = tk.Tk()
    try:
        import ctypes, os, sys
        if sys.platform == "win32":
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("neeldas44.MDAnalysisSuite.1.1")
        base_dir = getattr(sys, "_MEIPASS", os.path.dirname(os.path.abspath(__file__)))
        ico_p, png_p = os.path.join(base_dir, "app_logo.ico"), os.path.join(base_dir, "app_logo.png")
        if sys.platform == "win32" and os.path.exists(ico_p):
            root.iconbitmap(ico_p)
        elif os.path.exists(png_p):
            from PIL import Image, ImageTk
            root._icon_ref = ImageTk.PhotoImage(Image.open(png_p))
            root.iconphoto(True, root._icon_ref)
    except Exception:
        pass
    app = MDPipelineGUI(root)
    # A folder given on the command line is queued straight away. A calling program passes the run it
    # has just finished, so clicking through to analysis lands on that run instead of an empty
    # list and a file browser.
    for _arg in sys.argv[1:]:
        if os.path.isdir(_arg):
            try:
                app.add_folder_path(os.path.abspath(_arg), quiet=True)
            except Exception as _e:                      # never let it stop the app opening
                app.log(f"[DISCOVER] Could not queue '{_arg}': {_e}\n")
    try:
        root.mainloop()
    finally:
        app.cleanup()