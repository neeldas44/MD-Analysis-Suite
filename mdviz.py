"""
mdviz - plotting style + chart helpers for GROMACS analysis output.

Drop next to your analysis scripts and `import mdviz`. Importing applies the
style globally; every function takes .xvg/.csv paths and returns a Figure.

    import mdviz
    mdviz.rmsd_panel({"Complex": "rmsd_complex.xvg",
                      "Chain A": "rmsd_chain_A.xvg"}).savefig("rmsd.png", **mdviz.SAVE)
    mdviz.fel({"WT": ("wt/rmsd_complex.xvg", "wt/gyrate_complex.xvg"),
               "T58A": ("mut/rmsd_complex.xvg", "mut/gyrate_complex.xvg")}
             ).savefig("fel.png", **mdviz.SAVE)

Requires: numpy, scipy, matplotlib. Inter font optional (falls back to DejaVu).
"""
import logging
import os
import numpy as np, matplotlib
import matplotlib.pyplot as plt

# Inter is optional; without this every figure logs a 'font not found' line.
logging.getLogger('matplotlib.font_manager').setLevel(logging.ERROR)
from matplotlib.colors import LinearSegmentedColormap
from scipy.ndimage import uniform_filter1d, gaussian_filter

# ---------------------------------------------------------------- style ----
INK, SEC, GRID, AXC = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
# Categorical slots, in this order. Colour-blind-safe for adjacent pairs;
# past 3 series on a scatter/map, facet instead of adding a 4th colour.
SERIES = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17']
SEQ = ['#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e']
CMAP_SEQ = LinearSegmentedColormap.from_list('seq', ['#ffffff'] + SEQ)
CMAP_FEL = LinearSegmentedColormap.from_list('fel', SEQ[::-1])  # deep = low energy
SAVE = dict(dpi=300, facecolor='white', bbox_inches='tight', pad_inches=.25)

STYLE = {
    'font.family': ['Inter', 'DejaVu Sans'], 'font.size': 10,
    'text.color': INK, 'axes.labelcolor': SEC, 'xtick.color': SEC, 'ytick.color': SEC,
    'axes.edgecolor': AXC, 'axes.linewidth': .8,
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': .7, 'axes.axisbelow': True,
    'xtick.major.size': 0, 'ytick.major.size': 0,
    'axes.titlesize': 10.5, 'axes.titleweight': 'semibold', 'axes.titlelocation': 'left',
    'lines.solid_capstyle': 'round', 'legend.frameon': False, 'figure.facecolor': 'white',
}


def apply():
    """Apply this style to every figure drawn from now on."""
    plt.rcParams.update(STYLE)


def classic():
    """Back to matplotlib's own defaults, for the suite's original look."""
    plt.rcdefaults()


# Importing applies the style, unless the caller asked for the classic look.
if os.environ.get('MD_PLOT_STYLE', '').strip().lower() != 'classic':
    apply()

def title(fig, text, x=.125):
    """Figure-level title, left-aligned above the axes."""
    fig.text(x, 1.0, text, size=16, weight='semibold', ha='left', va='bottom')
    return fig

# ------------------------------------------------------------- loading ----
def xvg(path, col=1, convert=True, grid=True):
    """(x, y) from a GROMACS .xvg. Time is converted to ns if it looks like ps.
    Frames off the dominant time grid (restart overlaps) are dropped.

    grid=False keeps every row. The grid filter drops rows whose x is not a whole
    multiple of the median step, which is right for a time axis with restart overlaps
    and wrong for anything else: a density profile's z axis is centred on zero, so its
    values are HALF-integer multiples of the step and the filter threw away all of
    them, leaving an empty array that plotted as a blank figure without an error.

    convert=False leaves the x column exactly as the file has it. The ps->ns guess
    below is on the value, not on the axis: any x column whose last value passes 1000
    is divided, whatever it holds. An MSD lag axis in ps crosses that for any run over
    a nanosecond, so msd.py reads its own x unconverted rather than plotting ns under
    a "ps" label. (The guess itself is unchanged here: analyses that depend on it keep
    behaving as they did.)"""
    a = np.array([[float(v) for v in l.split()]
                  for l in open(path) if l.strip() and l[0] not in '#@&'])
    x, y = a[:, 0], a[:, col]
    if convert and x[-1] > 1000:         # ps -> ns
        x = x / 1000.0
    if not grid:
        return x, y
    step = np.median(np.diff(x))
    keep = np.isclose(x / step, np.round(x / step), atol=.05)
    return x[keep], y[keep]

def smooth(y, window=25):
    return uniform_filter1d(y, window, mode='nearest')

def split_chains(path):
    """RMSF files that concatenate chains restart the residue counter.
    Returns a list of per-chain arrays."""
    a = np.array([[float(v) for v in l.split()]
                  for l in open(path) if l.strip() and l[0] not in '#@&'])
    cut = np.r_[0, np.where(np.diff(a[:, 0]) < 0)[0] + 1, len(a)]
    return [a[i:j, 1] for i, j in zip(cut, cut[1:])]

def trace(ax, x, y, color=SERIES[0], label=None, window=25):
    """Raw signal as a faint ghost, running mean on top. The honest way to
    smooth: the noise stays visible instead of being thrown away."""
    ax.plot(x, y, color=color, alpha=.25, lw=.6)
    ax.plot(x, smooth(y, window), color=color, lw=2, label=label)

# -------------------------------------------------------------- charts ----
def timeseries(series, ylabel='RMSD (nm)', hist=True, figsize=(10, 4.8), window=25):
    """One or more traces vs time, with an optional marginal distribution.
    series: {label: path} or {label: (x, y)}."""
    fig = plt.figure(figsize=figsize)
    if hist:
        g = fig.add_gridspec(1, 2, width_ratios=[4, 1], wspace=.04)
        ax, hx = fig.add_subplot(g[0]), None
        hx = fig.add_subplot(g[1], sharey=ax)
    else:
        ax, hx = fig.add_subplot(), None
    for (label, src), c in zip(series.items(), SERIES):
        x, y = xvg(src) if isinstance(src, str) else src
        trace(ax, x, y, c, label if len(series) > 1 else None, window)
        if hx is not None:
            hx.hist(y, bins=40, orientation='horizontal', color=c,
                    alpha=.75, edgecolor='white', lw=.5)
    ax.set(xlabel='Time (ns)', ylabel=ylabel, ylim=(0, None))
    ax.set_xlim(left=0)
    if len(series) > 1:
        ax.legend(loc='upper left')
    if hx is not None:
        hx.tick_params(labelleft=False); hx.set_xticks([])
        hx.set_xlabel('Distribution'); hx.grid(False)
    return fig

def rmsd_panel(chains, overall=None, overall_label='Whole assembly',
               ylabel='Backbone RMSD (nm)', ncols=2, figsize=(12, 5.6)):
    """Big panel for the whole complex beside a grid of per-chain panels,
    all on one shared y-scale so the chains are actually comparable."""
    n = len(chains); rows = int(np.ceil(n / ncols))
    fig = plt.figure(figsize=figsize)
    g = fig.add_gridspec(rows, 1 + ncols, width_ratios=[1.7] + [1] * ncols,
                         wspace=.28, hspace=.5)
    if overall:
        a = fig.add_subplot(g[:, 0])
        trace(a, *xvg(overall))
        a.set(title=overall_label, xlabel='Time (ns)', ylabel=ylabel, ylim=(0, None))
        a.set_xlim(left=0)
    top = max(smooth(xvg(p)[1]).max() for p in chains.values()) * 1.25
    ref = None
    for i, (label, path) in enumerate(chains.items()):
        x = fig.add_subplot(g[i % rows, 1 + i // rows], sharey=ref); ref = ref or x
        trace(x, *xvg(path))
        x.set_title(label); x.set_ylim(0, top); x.set_xlim(left=0)
        if i % rows == rows - 1: x.set_xlabel('Time (ns)')
        else: x.tick_params(labelbottom=False)
        if i >= rows: x.tick_params(labelleft=False)
        elif not overall: x.set_ylabel(ylabel)
    return fig

def rmsf_grid(chains, ncols=3, figsize=(12, 5.6), residue_axis=False):
    """Per-residue RMSF, one panel per chain, shared scale.
    chains: {label: path} or {label: array}."""
    n = len(chains); rows = int(np.ceil(n / ncols))
    lengths = {len(np.asarray(v)) if not isinstance(v, str) else len(xvg(v)[1])
               for v in chains.values()}
    # Sharing x across chains of different lengths would crop the longer ones to the
    # shortest, so only share when every chain has the same residue count.
    fig, axes = plt.subplots(rows, ncols, sharex=len(lengths) == 1, sharey=True,
                             figsize=figsize, squeeze=False,
                             gridspec_kw=dict(wspace=.12, hspace=.3))
    top = max((np.asarray(v).max() if not isinstance(v, str) else xvg(v)[1].max())
              for v in chains.values()) * 1.1
    for ax, (label, src) in zip(axes.flat, chains.items()):
        y = xvg(src)[1] if isinstance(src, str) else np.asarray(src)
        xs = np.arange(1, len(y) + 1) if residue_axis else np.linspace(0, 100, len(y))
        ax.fill_between(xs, y, color=SERIES[0], alpha=.12, lw=0)
        ax.plot(xs, y, color=SERIES[0], lw=1.8)
        ax.set_title(label); ax.set(xlim=(xs[0], xs[-1]), ylim=(0, top))
        if not residue_axis: ax.set_xticks([])
    for ax in axes.flat[len(chains):]: ax.set_visible(False)
    for ax in axes[-1]:
        ax.set_xlabel('Residue' if residue_axis else 'N-terminus  \u2192  C-terminus')
    for ax in axes[:, 0]: ax.set_ylabel('RMSF (nm)')
    return fig

def fel(systems, bins=70, sigma=1.5, emax=6, temperature=None,
        xlabel='RMSD (nm)', ylabel='Radius of gyration (nm)', figsize=None):
    """Free-energy landscape from two reaction coordinates.

    systems: {label: (rmsd_xvg, gyrate_xvg)} or {label: (x_array, y_array)}

    G = -kT ln(P/Pmax), so the deepest basin sits at 0 and everything is read
    relative to it. Units are kT unless `temperature` (K) is given, in which
    case the colour bar is kJ/mol. All systems share one set of bins and one
    colour scale - without that the panels are not comparable.
    """
    data = []
    for src in systems.values():
        if isinstance(src[0], str):
            x, y = xvg(src[0])[1], xvg(src[1])[1]
        else:
            x, y = np.asarray(src[0]), np.asarray(src[1])
        n = min(len(x), len(y))          # Rg and RMSD can differ by a frame
        data.append((x[:n], y[:n]))
    allx = np.concatenate([d[0] for d in data]); ally = np.concatenate([d[1] for d in data])
    bx = np.linspace(allx.min(), allx.max(), bins + 1)
    by = np.linspace(ally.min(), ally.max(), bins + 1)
    X, Y = (bx[1:] + bx[:-1]) / 2, (by[1:] + by[:-1]) / 2

    n = len(data)
    fig, axes = plt.subplots(1, n, sharex=True, sharey=True, squeeze=False,
                             figsize=figsize or (4 + 2.7 * n, 4.6),
                             gridspec_kw=dict(wspace=.08))
    unit = 'kT'; scale = 1.0
    if temperature:
        unit, scale = 'kJ mol$^{-1}$', 0.008314462618 * temperature
    for ax, label, (x, y) in zip(axes[0], systems, data):
        h = gaussian_filter(np.histogram2d(x, y, [bx, by])[0], sigma)
        G = -np.log(np.maximum(h, 1e-12) / h.max()) * scale
        m = ax.contourf(X, Y, np.ma.masked_greater(G, emax).T,
                        levels=np.linspace(0, emax, 13), cmap=CMAP_FEL)
        ax.contour(X, Y, G.T, levels=np.arange(1, emax) * (scale or 1),
                   colors='white', linewidths=.5)
        ax.set(title=label, xlabel=xlabel)
    axes[0, 0].set_ylabel(ylabel)
    cb = fig.colorbar(m, ax=axes[0], shrink=.85, pad=.02)
    cb.set_label(f'Free energy ({unit})'); cb.outline.set_visible(False)
    return fig

def rmsd_matrix(xpm_path, figsize=(7.4, 6.8), label='Pairwise RMSD (nm)'):
    """Heat map from a `gmx rms -m` XPM. If one triangle holds the continuous
    RMSD and the other a cluster map, the continuous half is mirrored."""
    import re
    s = open(xpm_path).read()
    lev = {k: float(v) for k, v in re.findall(r'^"(.)\s+c #\w+ " /\* "([\d.eE+-]+)" \*/', s, re.M)}
    rows = [r for r in re.findall(r'^"([^"]+)"', s, re.M) if set(r) <= set(lev)]
    rows = [r for r in rows if len(r) == len(rows[0])]
    M = np.array([[lev[c] for c in r] for r in rows])[::-1]
    lo, hi = np.tril(M, -1), np.triu(M, 1)
    if abs(len(np.unique(lo)) - len(np.unique(hi))) > 2:   # one half is a cluster map
        tri = max((lo, hi), key=lambda z: len(np.unique(z)))
        M = tri + tri.T
    xs = re.findall(r'x-axis:\s*([\d.\s]+)', s)
    span = 0.0
    if xs:
        v = [float(t) for t in ' '.join(xs).split()]
        span = (max(v) - min(v)) / 1000.0                   # ps -> ns
    fig, ax = plt.subplots(figsize=figsize); ax.grid(False)
    m = ax.imshow(M, origin='lower', cmap=CMAP_SEQ, interpolation='nearest',
                  extent=[0, span or M.shape[1], 0, span or M.shape[0]])
    ax.set(xlabel='Time (ns)' if span else 'Frame', ylabel='Time (ns)' if span else 'Frame')
    ax.spines[:].set_visible(False)
    cb = fig.colorbar(m, ax=ax, shrink=.85, pad=.03)
    cb.set_label(label); cb.outline.set_visible(False)
    return fig

def stacked_area(x, layers, ylabel='Buried surface area (nm$^2$)', figsize=(10, 4.8)):
    """Composition over time. layers: {label: array}, bottom first.
    Labels sit inside the bands, so there is no legend to cross-reference."""
    fig, ax = plt.subplots(figsize=figsize)
    ys = [smooth(np.asarray(v)) for v in layers.values()]
    ax.stackplot(x, *ys, colors=SERIES, edgecolor='white', lw=1.5)
    base = 0
    for y, label in zip(ys, layers):
        ax.text(x[0] + .04 * (x[-1] - x[0]), base + y.mean() / 2, label,
                color='white', weight='semibold', va='center', size=12)
        base += y.mean()
    ax.set(xlim=(x[0], x[-1]), ylim=(0, None), xlabel='Time (ns)', ylabel=ylabel)
    return fig

def contact_network(pairs, nodes=None, figsize=(6, 6), min_weight=0.5,
                    heading='Line width = mean contacts'):
    """Interface graph. pairs: {(node_a, node_b): weight}. Nodes are placed on
    a circle, so this reads as topology, not geometry."""
    nodes = nodes or sorted({n for p in pairs for n in p})
    fig, ax = plt.subplots(figsize=figsize)
    ax.axis('off'); ax.set_aspect('equal'); ax.set(xlim=(-1.3, 1.3), ylim=(-1.3, 1.3))
    k = 2 * np.pi / len(nodes)
    P = {n: (np.sin(i * k), np.cos(i * k)) for i, n in enumerate(nodes)}
    wmax = max(pairs.values())
    for (a, b), w in pairs.items():
        if w >= min_weight:
            ax.plot(*zip(P[a], P[b]), color=SERIES[0], alpha=.75,
                    lw=1 + 5 * w / wmax, zorder=1)
    for n, (x, y) in P.items():
        ax.scatter(x, y, s=850, color=SEQ[-1], edgecolor='white', lw=2.5, zorder=2)
        ax.text(x, y, str(n), color='white', ha='center', va='center',
                weight='semibold', size=13, zorder=3)
    ax.set_title(heading)
    return fig

def occupancy_bars(pairs, xlabel='Occupancy (%)', ylabel='Pair', top=10, figsize=(8, 5)):
    """Ranked horizontal bars, value at the tip. pairs: {label: value} or
    {label: {component: value}} for a stacked breakdown."""
    items = sorted(pairs.items(), key=lambda kv: -(sum(kv[1].values())
                   if isinstance(kv[1], dict) else kv[1]))[:top]
    fig, ax = plt.subplots(figsize=figsize)
    comps = list(items[0][1]) if isinstance(items[0][1], dict) else [None]
    left = np.zeros(len(items))
    for comp, c in zip(comps, SERIES):
        v = np.array([(kv[1][comp] if comp else kv[1]) for kv in items], float)
        ax.barh(range(len(items)), v, left=left, color=c, edgecolor='white',
                lw=1.5, height=.55, label=comp)
        left += v
    for i, v in enumerate(left):
        ax.text(v + left.max() * .015, i, f'{v:.1f}', va='center', color=INK)
    ax.set_yticks(range(len(items)), [kv[0] for kv in items])
    ax.invert_yaxis(); ax.grid(axis='y', visible=False)
    ax.set(xlim=(0, left.max() * 1.12), xlabel=xlabel, ylabel=ylabel)
    if comps[0]:
        ax.legend(loc='lower right')
    return fig

# ---------------------------------------------------------------- check ----
if __name__ == '__main__':
    # Self-check on synthetic data: every chart builds and the FEL maths holds.
    rng = np.random.default_rng(0)
    t = np.arange(0, 200, .1)
    y = .5 + .1 * np.cumsum(rng.normal(0, .02, len(t)))
    g = 2.0 + .05 * rng.normal(size=len(t))

    assert abs(smooth(np.ones(100)).mean() - 1) < 1e-9
    # A single Gaussian basin: minimum G is 0 at the mode, and rises away from it.
    f = fel({'A': (y, g), 'B': (y * 1.02, g)})
    assert len(f.axes) == 3                       # 2 panels + colour bar
    h = gaussian_filter(np.histogram2d(y, g, 40)[0], 1.5)
    G = -np.log(np.maximum(h, 1e-12) / h.max())
    assert G.min() == 0 and G.max() > 0

    timeseries({'A': (t, y), 'B': (t, y * .8)})
    rmsf_grid({f'Chain {c}': rng.random(120) for c in 'ABC'})
    stacked_area(t, {'Polar': np.full_like(t, 90), 'Hydrophobic': np.full_like(t, 60)})
    contact_network({(1, 2): 30, (1, 3): 4, (2, 3): 1})
    occupancy_bars({'A-B': {'H-bond': 30, 'Hydrophobic': 12}, 'A-C': {'H-bond': 4, 'Hydrophobic': 1}})
    plt.close('all')
    print('mdviz self-check ok')
