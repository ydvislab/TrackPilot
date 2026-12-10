"""Figure 2 of the manuscript (run from the repository root): per-locus paired differences on the 125 Siraj loci.

usage: .venv/bin/python paper/make_figures.py
Inputs: results/a1/siraj_ref/siraj_by_locus.tsv (per-locus paired differences, pre-registered Siraj test, labels
        relative to the measured reference oligo; docs/internal/siraj_refnorm_zh.md)
Outputs: paper/figures/fig_siraj.pdf
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as st  # noqa: E402
from figstyle import plt  # noqa: E402

st.setup()
d = pd.read_csv("results/a1/siraj_ref/siraj_by_locus.tsv", sep="\t", index_col=0)
panels = [("C1_D_k8", "Profiled, $k=8$ (P1, P2)", "TrackPilot $-$ matched mean"),
          ("C2_D_k16", "Related-only, $k=16$ (P4)", "TrackPilot $-$ related-cell mean"),
          ("C3_D_k8", "Unprofiled, $k=8$ (P3)", "TrackPilot $-$ all-track mean")]
lo, hi = -0.15, 0.45
assert d[[c for c, _, _ in panels]].stack().between(lo, hi).all(), "a locus falls outside the plotted range"
bins = np.round(np.arange(lo, hi + 1e-9, 0.015), 3)   # 0 is a bin edge, so bars split cleanly by sign

fig, axes = plt.subplots(1, 3, figsize=(st.TEXT_W, 1.95), sharey=True, layout="constrained")
for ax, letter, (col, head, sub) in zip(axes, "abc", panels):
    x = d[col].dropna()
    # stacked, so loci with no difference (6 in panel a, all in the bin just right of 0) sit under the gains
    ax.hist([x[x <= 0], x[x > 0]], bins=bins, stacked=True, color=[st.NEUTRAL, st.TP], edgecolor=st.SURFACE,
            linewidth=0.4, label=["baseline better or tied", "TrackPilot better"])
    ax.axvline(0, color=st.INK, linewidth=0.6)
    ax.axvline(x.mean(), color=st.INK, linewidth=0.7, linestyle=(0, (3, 2)), ymax=0.86)
    ax.text(x.mean() + 0.012, 0.86, f"mean {x.mean():+.3f}", transform=ax.get_xaxis_transform(), ha="left",
            va="top", fontsize=6.5)
    ax.text(0.98, 0.98, f"{(x > 0).sum()}/{len(x)} loci > 0", transform=ax.transAxes, ha="right", va="top",
            fontsize=6.5)
    if col == "C1_D_k8":
        ax.axvline(-0.05, color=st.INK2, linewidth=0.7, linestyle=(0, (1, 1.5)), ymax=0.86)
        ax.text(-0.056, 0.86, "harm\nthreshold", transform=ax.get_xaxis_transform(), ha="right", va="top",
                fontsize=6, color=st.INK2, linespacing=1.0)
    st.title(ax, letter, head, sub)
    st.ygrid(ax)
    ax.set_xlim(lo, hi)
    ax.set_xticks([-0.1, 0, 0.1, 0.2, 0.3, 0.4])
    ax.set_xticklabels(["$-$0.1", "0", "0.1", "0.2", "0.3", "0.4"])
axes[0].set_ylabel("Loci")
h, lab = axes[2].get_legend_handles_labels()
axes[2].legend(h[::-1], lab[::-1], loc="center right", bbox_to_anchor=(1.0, 0.62), fontsize=6.5)
fig.supxlabel("Difference in Spearman correlation on held-out variants", fontsize=7)
st.save(fig, "paper/figures/fig_siraj.pdf")
