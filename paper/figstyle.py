"""Shared style for the manuscript figures.

Sizes match the Bioinformatics layout (oup-authoring-template, large: text width 178 mm, column 86 mm), so every figure
is included at 100% and its fonts print at the sizes set here (7 pt text, 8 pt panel letters).
Colours follow one role each across all figures (categorical slots validated for colour-vision deficiency):
TrackPilot orange, metadata-matched or proxy tracks blue, label-free defaults dark grey, random panels light grey,
other panel rules aqua and violet, negative correlations red; the k = 0 / 4 / 8 ramp is one orange hue, light to dark.
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

TEXT_W = 506.46 / 72.27   # \textwidth, inches
COL_W = 244.69 / 72.27    # \columnwidth, inches

INK, INK2, GRID, AXIS, SURFACE = "#191919", "#666666", "#e7e7e7", "#8c8c8c", "#ffffff"
TP = "#f47230"          # TrackPilot
MATCHED = "#257de0"     # metadata-matched / proxy tracks
DEFAULT = "#595959"     # label-free default (all-track mean)
RANDOM = "#a8a8a8"      # random panels
ALT1 = "#6a4ce2"        # another panel rule (largest unweighted disagreement)
ALT2 = "#00b894"        # another panel rule (largest predicted effect)
NEG = "#ec4647"         # negative correlation with the assay
NEUTRAL = "#c4c4c4"     # neutral bars / background points
K_RAMP = ["#f4a070", "#e0622a", "#9c3a0c"]   # after k = 0, 4, 8 measurements


def setup():
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial",
        "font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "legend.fontsize": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
        "axes.labelpad": 2.0, "axes.titlepad": 3.0, "axes.edgecolor": AXIS, "axes.labelcolor": INK,
        "xtick.color": INK2, "ytick.color": INK2, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
        "text.color": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
        "legend.frameon": False, "legend.handlelength": 1.4, "legend.borderaxespad": 0.2,
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "pdf.fonttype": 42, "ps.fonttype": 42, "lines.solid_capstyle": "round",
    })


def ygrid(ax):
    ax.grid(axis="y", color=GRID, linewidth=0.5)


def title(ax, letter, text="", sub=None):
    """Left-aligned panel title '(a)  text' with the letter in bold, and an optional second line in the secondary
    ink between the title and the plot."""
    head = f"$\\mathbf{{({letter})}}$" + (f"  {text}" if text else "")
    ax.set_title(head, loc="left", fontsize=7, color=INK, pad=12 if sub else 3)
    if sub:
        ax.annotate(sub, (0, 1), xycoords="axes fraction", xytext=(0, 3.5), textcoords="offset points",
                    ha="left", va="bottom", fontsize=6.5, color=INK2)


def save(fig, path):
    fig.savefig(path)
    print(f"wrote {path}")
