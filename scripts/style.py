"""Shared figure style for Figures 3, 4, S1 and S2.

Figures are saved at their printed size, and Ghostscript then converts all text to outlines, so the
PDFs embed no fonts.
"""
import shutil
import subprocess
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
OUT = ROOT / "outputs" / "figures"
BLUE, ORANGE, AQUA = "#1d55a6", "#c2501c", "#0e7f57"
INK, INK2, GRID, RULE = "#1b1b1a", "#52514e", "#e6e5e0", "#cfcdc7"
COL, FULL = 3.3125, 7.0  # column and text width in inches
PT = 9  # minimum printed text size

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Nimbus Sans", "TeX Gyre Heros"],
    "font.size": PT, "axes.titlesize": PT, "axes.labelsize": PT, "xtick.labelsize": PT, "ytick.labelsize": PT,
    "legend.fontsize": PT, "text.color": INK, "axes.labelcolor": INK2, "axes.edgecolor": INK2, "axes.linewidth": 0.8,
    "xtick.color": INK2, "ytick.color": INK2, "xtick.major.size": 3, "xtick.major.width": 0.8, "ytick.major.size": 0,
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
    "axes.grid": True, "axes.grid.axis": "y", "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "legend.frameon": False, "legend.handlelength": 1.2, "legend.handleheight": 0.8, "legend.columnspacing": 1.0,
    "pdf.fonttype": 3, "savefig.bbox": "standard",  # text is outlined afterwards
})


def save(fig, name: str) -> None:
    """Save at the printed size, then convert all text to outlines with Ghostscript."""
    OUT.mkdir(parents=True, exist_ok=True)
    gs = shutil.which("gs")
    if gs is None:
        raise SystemExit("Ghostscript (gs) is required to outline figure fonts")
    with tempfile.TemporaryDirectory() as tmp:
        raw = Path(tmp) / name
        fig.savefig(raw)
        subprocess.run([gs, "-q", "-o", str(OUT / name), "-dNoOutputFonts", "-dCompatibilityLevel=1.5", "-dOmitInfoDate",
                        "-dOmitID", "-dOmitXMP", "-sDEVICE=pdfwrite", str(raw)], check=True)
    plt.close(fig)


def header(ax, title: str, subtitle: str = "") -> None:
    """Two-line panel header above the axes: bold title, muted subtitle."""
    ax.annotate(title, xy=(0, 1), xycoords="axes fraction", xytext=(0, 15 if subtitle else 5), textcoords="offset points",
                fontweight="bold", color=INK, va="bottom", ha="left")
    if subtitle:
        ax.annotate(subtitle, xy=(0, 1), xycoords="axes fraction", xytext=(0, 4), textcoords="offset points",
                    color=INK2, va="bottom", ha="left")
