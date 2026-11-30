r"""CourseMaterial figure typography and PDF output.

PDF text uses Latin Modern Roman and Latin Modern Math through the root
preamble.tex. Plotting scripts supply model data and geometric layout.
"""
from pathlib import Path
from contextlib import contextmanager
import shutil
import os
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

ROOT = Path(__file__).resolve().parent
COLORS = ("#24689b", "#c25b32", "#75619d", "#2e8064", "#a47920", "#65727d")
FONT_SIZE = 16
LABEL_SIZE = 18
TICK_SIZE = 15
LEGEND_SIZE = 15
_FONTS_READY = False


def apply_style():
    """Set shared fonts, label sizes and line styles."""
    global _FONTS_READY
    if not _FONTS_READY:
        folders = {Path("/usr/share/texmf/fonts/opentype/public/lm"),
                   Path("/usr/share/texmf/fonts/opentype/public/lm-math")}
        if shutil.which("kpsewhich"):
            for name in ("lmroman10-regular.otf", "latinmodern-math.otf"):
                result = subprocess.run(["kpsewhich", name], capture_output=True,
                                        text=True, check=False)
                if result.returncode == 0 and result.stdout.strip():
                    folders.add(Path(result.stdout.strip()).parent)
        for folder in folders:
            if folder.exists():
                for path in folder.glob("*.otf"):
                    font_manager.fontManager.addfont(str(path))
        _FONTS_READY = True
    plt.rcParams.update({
        "font.family": "serif", "font.serif": ["Latin Modern Roman"],
        "font.sans-serif": ["Latin Modern Sans"],
        "font.monospace": ["Latin Modern Mono"],
        "mathtext.fontset": "custom", "mathtext.rm": "Latin Modern Math",
        "mathtext.it": "Latin Modern Math", "mathtext.bf": "Latin Modern Math",
        "mathtext.sf": "Latin Modern Sans", "mathtext.tt": "Latin Modern Mono",
        "mathtext.cal": "Latin Modern Math", "mathtext.fallback": None,
        "font.size": FONT_SIZE, "axes.labelsize": LABEL_SIZE,
        "axes.titlesize": FONT_SIZE, "xtick.labelsize": TICK_SIZE,
        "ytick.labelsize": TICK_SIZE, "legend.fontsize": LEGEND_SIZE,
        "legend.frameon": False, "legend.borderaxespad": .6,
        "legend.handlelength": 1.8, "legend.columnspacing": 1.2,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 1.0, "axes.labelpad": 9,
        "xtick.major.size": 4.5, "ytick.major.size": 4.5,
        "xtick.major.pad": 5, "ytick.major.pad": 5,
        "lines.linewidth": 1.9, "lines.markersize": 5,
        "axes.prop_cycle": plt.cycler(color=COLORS),
        "axes.unicode_minus": True, "figure.facecolor": "white",
        "axes.facecolor": "white", "savefig.facecolor": "white",
        "savefig.transparent": False, "pdf.fonttype": 42,
        "ps.fonttype": 42, "svg.fonttype": "none",
        "pgf.texsystem": "xelatex", "pgf.rcfonts": False,
        "pgf.preamble": (r"\def\CourseFigureStandalone{1}" + "\n" +
                         r"\input{" + (ROOT / "preamble.tex").as_posix() + "}"),
    })


@contextmanager
def _tex_engine(engine):
    if engine not in ("xelatex", "lualatex"):
        raise ValueError("Figure TeX engine must be xelatex or lualatex.")
    if shutil.which(engine) is None:
        raise RuntimeError(f"The requested figure engine {engine} is unavailable.")
    # Dense contour paths and orbital meshes retain all vector geometry.
    # Extra token memory is read by child XeTeX processes at runtime.
    memory = {"extra_mem_top": "40000000", "extra_mem_bot": "10000000"}
    previous = {key: os.environ.get(key) for key in memory}
    try:
        for key, value in memory.items():
            os.environ.setdefault(key, value)
        with matplotlib.rc_context({"pgf.texsystem": engine}):
            yield
    finally:
        for key, value in previous.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


def save_figure(fig, path, padding=.12, *, close=True, engine="xelatex"):
    """Save a PDF with shared TeX fonts and complete label bounds.

    Dense vector paths receive additional XeTeX token memory. LuaLaTeX is
    also supported; both engines consume the same root preamble.tex.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    artists = list(fig.legends) + list(fig.texts)
    for ax in fig.axes:
        artists += [ax.xaxis.label, ax.yaxis.label] + list(ax.texts)
        if hasattr(ax, "zaxis"):
            artists.append(ax.zaxis.label)
        if ax.get_legend() is not None:
            artists.append(ax.get_legend())
    options = dict(bbox_inches="tight", bbox_extra_artists=artists,
                   pad_inches=padding)
    if path.suffix.lower() == ".pdf":
        options.update(backend="pgf", metadata={"Creator": "CourseMaterial",
                       "CreationDate": None, "ModDate": None})
        with _tex_engine(engine):
            fig.savefig(path, **options)
    else:
        fig.savefig(path, **options)
    if close:
        plt.close(fig)


def outside_legend(ax, *, columns=2, side="top", **kwargs):
    """Place a legend outside data; callers reserve the matching panel margin."""
    if side == "top":
        defaults = dict(loc="lower center", bbox_to_anchor=(.5, 1.03))
    elif side == "bottom":
        defaults = dict(loc="upper center", bbox_to_anchor=(.5, -.24))
    elif side == "right":
        defaults = dict(loc="upper left", bbox_to_anchor=(1.03, 1.0))
    else:
        raise ValueError("Legend side must be top, bottom or right.")
    defaults.update(ncol=columns, fontsize=LEGEND_SIZE, frameon=False)
    defaults.update(kwargs)
    return ax.legend(**defaults)


def style_3d(ax, elevation=24, azimuth=-55):
    """Set readable type, pale panes and camera; retain caller's physical aspect."""
    ax.view_init(elev=elevation, azim=azimuth)
    ax.tick_params(pad=3, labelsize=TICK_SIZE)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.labelpad = 13
        axis.pane.set_facecolor((.97, .98, .99, 1))
        axis.pane.set_edgecolor((.82, .85, .88, 1))


apply_style()
