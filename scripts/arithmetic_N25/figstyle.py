"""Shared Matplotlib style for the fixed-angle manuscript figures (2026-11-24).
Okabe-Ito colorblind-safe accents; Computer-Modern mathtext so labels match an amsart paper."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
os.makedirs(OUT, exist_ok=True)

BLUE = "#0072B2"
ORANGE = "#E69F00"
VERMILION = "#D55E00"
TEAL = "#009E73"
INK = "#222222"
GREY = "#8a8a8a"
LIGHT = "#d9d9d9"

SINGLE = 3.4   # inches, single-column width
DOUBLE = 6.8   # inches, two-panel width

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["cmr10", "CMU Serif", "DejaVu Serif"],
    "mathtext.fontset": "cm",
    "axes.formatter.use_mathtext": True,
    "axes.unicode_minus": False,
    "font.size": 10,
    "axes.labelsize": 10,
    "axes.titlesize": 9.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8,
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.edgecolor": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "axes.linewidth": 0.6,
    "grid.color": LIGHT,
    "grid.linewidth": 0.4,
    "lines.linewidth": 1.0,
    "savefig.facecolor": "white",
    "savefig.dpi": 300,
    "figure.facecolor": "white",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
})


def save(fig, name):
    """Write name.pdf, name.svg (vector) and name.png (300 dpi) into out/."""
    paths = []
    for ext, kw in (("pdf", {}), ("svg", {}), ("png", {"dpi": 300})):
        p = os.path.join(OUT, f"{name}.{ext}")
        fig.savefig(p, bbox_inches="tight", pad_inches=0.02, **kw)
        paths.append(p)
    plt.close(fig)
    for p in paths:
        print("wrote", os.path.relpath(p, HERE))


def panel_label(ax, s, x=-0.02, y=1.02):
    ax.text(x, y, r"$\mathbf{" + s + "}$", transform=ax.transAxes, fontsize=10, va="bottom", ha="right")
