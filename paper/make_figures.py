"""Figure 2 of the manuscript: the pre-registered Siraj test (run from the repository root).

usage: python paper/make_figures.py
Inputs: results/a1/reframe/label_efficiency.tsv (mean Spearman correlation against the number of measured variants,
        125 loci, labels relative to the measured reference oligo) and results/a1/siraj_ref/siraj_by_locus.tsv
        (per-locus paired differences of the pre-registered comparisons)
Outputs: paper/figures/fig_siraj.pdf
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, INK2, GRID = "#191919", "#666666", "#e6e5e1"
METHOD, RANDOM, HARM, NEUTRAL = "#257de0", "#f47230", "#ec4647", "#b9b8b4"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 7.5, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "legend.frameon": False})

curves = pd.read_csv("results/a1/reframe/label_efficiency.tsv", sep="\t")
loci = pd.read_csv("results/a1/siraj_ref/siraj_by_locus.tsv", sep="\t", index_col=0)
cols = [("all", "Profiled (matched tracks kept)", "matched-track mean", "C1_D_k8", 8, "P1"),
        ("hide_exact", "Related-only (own cell line hidden)", "related-cell mean", "C2_D_k16", 16, "P4"),
        ("hide_matched", "Unprofiled (own and related hidden)", "all-track mean", "C3_D_k8", 8, "P3")]

fig, axes = plt.subplots(2, 3, figsize=(7.1, 4.4), gridspec_kw=dict(height_ratios=[1.05, 1]))
for j, (scen, title, default, col, k_test, hyp) in enumerate(cols):
    c = curves[curves.scenario == scen].sort_values("k")
    ax = axes[0, j]
    ax.axhline(c.oracle.iloc[0], color=INK2, lw=0.8, ls=(0, (1, 1.5)), label="best single track (all labels)")
    ax.axhline(c.default.iloc[0], color=INK2, lw=1.0, ls=(0, (4, 2)), label="label-free default")
    ax.plot(c.k, c.random, color=RANDOM, lw=1.6, marker="o", ms=3.2, mec="white", mew=0.6, label="random panel")
    ax.plot(c.k, c.pilot, color=METHOD, lw=2.0, marker="o", ms=3.6, mec="white", mew=0.6, label="TrackPilot panel")
    ax.set_xticks([2, 4, 8, 12, 16])
    ax.set_xlim(1.2, 16.8)
    ax.set_ylim(0.16 if scen == "hide_matched" else 0.37, 0.56)
    ax.set_title(title, fontsize=7.5, color=INK, loc="left", pad=12)
    ax.text(0, 1.015, f"default: {default}", transform=ax.transAxes, fontsize=6.5, color=INK2, va="bottom")
    ax.set_xlabel("measured variants $k$")
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    if j == 0:
        ax.set_ylabel("Spearman $\\rho$ on held-out variants")

    d = loci[col].dropna().sort_values().to_numpy()
    ax = axes[1, j]
    colour = np.where((d < -0.05) & (j == 0), HARM, np.where(d > 0, METHOD, NEUTRAL))
    ax.bar(np.arange(len(d)), d, width=1.0, color=colour, edgecolor="white", linewidth=0.15)
    ax.axhline(0, color=INK2, lw=0.6)
    if j == 0:
        ax.axhline(-0.05, color=HARM, lw=0.7, ls=(0, (1, 1.5)))
        ax.text(len(d) - 1, -0.06, "harm margin $-0.05$", color=HARM, fontsize=6, ha="right", va="top")
    ax.set_xlim(-1, len(d))
    ax.set_ylim(-0.16, 0.46)
    ax.set_xticks([])
    ax.set_xlabel(f"125 loci, sorted ($k={k_test}$)")
    note = f"{hyp}: mean {d.mean():+.3f}\n{(d > 0).sum()}/{len(d)} loci > 0"
    if j == 0:
        note += f"\n{(d < -0.05).sum()} loci below the margin"
    ax.text(0.03, 0.95, note, transform=ax.transAxes, ha="left", va="top", fontsize=6.5, color=INK)
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    if j == 0:
        ax.set_ylabel("TrackPilot $-$ default ($\\Delta\\rho$)")
for ax, letter in zip(axes.flat, "abcdef"):
    ax.text(-0.04, 1.08, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", ha="right", va="bottom")
h, l = axes[0, 0].get_legend_handles_labels()
order = [3, 2, 1, 0]
fig.legend([h[i] for i in order], [l[i] for i in order], loc="upper center", ncol=4, fontsize=7, handlelength=2.2,
           bbox_to_anchor=(0.5, 1.0))
fig.tight_layout(w_pad=1.6, h_pad=1.2, rect=(0, 0, 1, 0.95))
fig.savefig("paper/figures/fig_siraj.pdf")
if __import__("sys").argv[1:] == ["--preview"]:
    fig.savefig("paper/figures/fig_siraj_preview.png", dpi=200)
print("wrote paper/figures/fig_siraj.pdf")
