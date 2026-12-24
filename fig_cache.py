"""Keep the live figure an engine drew, so it can be restyled later.

A PNG is pixels: once written, its colours and fonts cannot be changed. The figure object
that produced it can be. Engines run in this process, so the figure exists for a moment at
savefig time, and `capture` pickles it then.

The pickles live under the user's own data directory, never in the run folder. Unpickling
executes code, so a pickle that travelled with a shared run folder would be a way to run
code on whoever opened it. Keeping the cache local means only figures this machine drew
are ever loaded.

shortcut: a figure drawn in another process is not captured, so the membrane and pore
modules, which run inside their own environment, are reported as not editable.
"""

import hashlib
import os
import pickle
import sys

CACHE_ENV = "MD_SUITE_FIG_CACHE"


def cache_dir():
    """Where the pickles go. Overridable so tests do not touch the real one."""
    d = os.environ.get(CACHE_ENV)
    if not d:
        d = os.path.join(os.path.expanduser("~"), ".md_analysis_suite", "figcache")
    return d


def key_for(image_path):
    """One pickle per written image, keyed by where it was written."""
    full = os.path.abspath(image_path)
    if sys.platform == "win32":
        full = full.lower()                  # the same file reached by two spellings
    return hashlib.sha1(full.encode("utf-8")).hexdigest() + ".pkl"


def path_for(image_path):
    return os.path.join(cache_dir(), key_for(image_path))


# savefig options worth carrying over; anything else is left to matplotlib's defaults
KEEP_KW = ("dpi", "bbox_inches", "facecolor", "edgecolor", "transparent", "pad_inches")


def save(fig, image_path, kw=None):
    """Pickle `fig`, and how it was written, for `image_path`.

    The options matter as much as the figure: the engines save with bbox_inches="tight",
    and the house style draws the heading above the axes, so writing the figure again
    without that option crops the heading off.
    """
    try:
        os.makedirs(cache_dir(), exist_ok=True)
        tmp = path_for(image_path) + ".part"
        keep = {k: v for k, v in (kw or {}).items() if k in KEEP_KW}
        with open(tmp, "wb") as fh:
            pickle.dump({"fig": fig, "kw": keep}, fh, protocol=4)
        os.replace(tmp, path_for(image_path))   # never leave a half-written pickle
        return True
    except Exception:
        # a figure holding something unpicklable is normal; the image is still written,
        # it just cannot be restyled
        try:
            if os.path.exists(tmp):
                os.remove(tmp)
        except Exception:
            pass
        return False


def editable(image_path):
    return os.path.isfile(path_for(image_path))


def _payload(image_path):
    p = path_for(image_path)
    if not os.path.isfile(p):
        return None
    try:
        with open(p, "rb") as fh:
            d = pickle.load(fh)
    except Exception:
        return None                             # a stale pickle must not break the gallery
    return d if isinstance(d, dict) else {"fig": d, "kw": {}}


def load(image_path):
    """The figure that produced this image, or None."""
    d = _payload(image_path)
    return d["fig"] if d else None


def save_kwargs(image_path):
    """How that image was written, so it can be written the same way again."""
    d = _payload(image_path)
    return dict(d["kw"]) if d else {}


def write(fig, image_path, also=(".pdf",)):
    """Save an edited figure: the image, its siblings, and the pickle behind them.

    The editor must go through this rather than plain savefig. The capture hook only runs
    during an engine, so a bare savefig would leave the pickle holding the figure as it was
    before the edit, and reopening the editor would show the old colours back again.
    """
    kw = save_kwargs(image_path)
    fig.savefig(image_path, **kw)
    stem = os.path.splitext(image_path)[0]
    pdf_kw = {k: v for k, v in kw.items() if k != "dpi"}   # dpi is meaningless for vector
    for ext in also:
        if os.path.isfile(stem + ext):   # engines write a PDF beside the PNG; keep it in step
            fig.savefig(stem + ext, **pdf_kw)
    return save(fig, image_path, kw)


def forget(image_path):
    try:
        os.remove(path_for(image_path))
    except OSError:
        pass


class capture(object):
    """While this is open, every savefig also pickles the figure that made it.

    One hook on Figure.savefig rather than an edit to each of the engines, which keeps the
    engines ordinary scripts that know nothing about the GUI.
    """

    def __init__(self, exts=(".png",), log=None):
        self.exts = exts
        self.log = log
        self._orig = None

    def __enter__(self):
        from matplotlib.figure import Figure
        self._orig = Figure.savefig
        orig, exts = self._orig, self.exts

        def savefig(fig, fname, *a, **kw):
            out = orig(fig, fname, *a, **kw)
            try:
                name = fname if isinstance(fname, str) else getattr(fname, "name", "")
                if name and os.path.splitext(name)[1].lower() in exts:
                    save(fig, name, kw)
            except Exception:
                pass                            # capturing must never break a run
            return out

        Figure.savefig = savefig
        return self

    def __exit__(self, *exc):
        from matplotlib.figure import Figure
        if self._orig is not None:
            Figure.savefig = self._orig         # leaving the hook in place would leak
        return False
