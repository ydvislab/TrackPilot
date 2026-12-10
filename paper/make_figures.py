"""Figure 2 of the manuscript (run from the repository root): per-locus paired differences on the 125 Siraj loci.

usage: python paper/make_figures.py
Inputs: results/a1/siraj_ref/siraj_by_locus.tsv (per-locus paired differences, pre-registered Siraj test, labels
        relative to the measured reference oligo)
Outputs: paper/figures/fig_siraj.pdf

One bar per locus, loci ranked by the difference (TrackPilot minus the label-free baseline of the scenario); orange
where TrackPilot is better. Dashed: the mean over loci. Callout 1: the pre-registered harm threshold of P2 (defined
in the caption). All text, tick labels included, at 8 pt.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as st  # noqa: E402
from figstyle import plt  # noqa: E402

W, H = st.TEXT_W, 1.72          # inches
LEFT, GAP, RIGHT = 0.52, 0.20, 0.06
BOTTOM, TOP = 0.36, 0.27
PW = (W - LEFT - RIGHT - 2 * GAP) / 3
PH = H - BOTTOM - TOP
MINUS = "−"
GREY = "#8a8a87"                # loci where the baseline is better or tied (as in Fig. 1)
FS = 8

PANELS = [("C1_D_k8", "matched mean"),          # profiled, k = 8 (P1, P2)
          ("C2_D_k16", "related-cell mean"),    # related-only, k = 16 (P4)
          ("C3_D_k8", "all-track mean")]        # unprofiled, k = 8 (P3)
HARM = -0.05                                    # P2: loci worse by more than this
LO, HI = -0.15, 0.46


def signed(v, fmt="{:.3f}"):
    return ("+" if v >= 0 else MINUS) + fmt.format(abs(v))


def tick(v):
    return "0" if abs(v) < 1e-9 else (MINUS if v < 0 else "") + f"{abs(v):g}"


def main():
    st.setup()
    d = pd.read_csv("results/a1/siraj_ref/siraj_by_locus.tsv", sep="\t", index_col=0)
    assert d[[c for c, _ in PANELS]].stack().between(LO, HI).all(), "a locus falls outside the plotted range"
    fig = plt.figure(figsize=(W, H))
    for i, (col, base) in enumerate(PANELS):
        x0 = LEFT + i * (PW + GAP)
        ax = fig.add_axes([x0 / W, BOTTOM / H, PW / W, PH / H])
        v = np.sort(d[col].dropna().to_numpy())
        n = len(v)
        r = np.arange(1, n + 1)
        better = v > 0
        ax.bar(r[~better], v[~better], width=1.0, color=GREY, linewidth=0, zorder=3)
        ax.bar(r[better], v[better], width=1.0, color=st.TP, linewidth=0, zorder=3)
        ax.axhline(0, color=st.INK, lw=0.6, zorder=4)
        m = v.mean()
        ax.axhline(m, color=st.INK, lw=0.8, ls=(0, (3, 1.8)), zorder=4)
        ax.text(4, m + 0.016, f"mean {signed(m)}", ha="left", va="baseline", fontsize=FS)
        ax.text(4, 0.39, f"{better.sum()} of {n} loci $>0$", ha="left", va="baseline", fontsize=FS)
        if col == "C1_D_k8":
            ax.axhline(HARM, color=st.INK2, lw=0.8, ls=(0, (1, 1.5)), zorder=4)
            st.badge(ax, 100, HARM, 1)
        ax.set_xlim(0, n + 1)
        ax.set_ylim(LO, HI)
        ax.set_xticks([1, 25, 50, 75, 100, 125])
        yt = [-0.1, 0, 0.1, 0.2, 0.3, 0.4]
        ax.set_yticks(yt)
        ax.tick_params(labelsize=FS)
        if i == 0:
            ax.set_yticklabels([tick(t) for t in yt])
            ax.set_ylabel("Difference in Spearman $\\rho$", fontsize=FS)
        else:
            ax.tick_params(axis="y", labelleft=False)
        st.ygrid(ax)
        st.panel_title(fig, x0, H - 0.13, "abc"[i], f"TrackPilot {MINUS} {base}")
    fig.text((LEFT + (W - LEFT - RIGHT) / 2) / W, 0.04 / H, "Loci, ranked by the difference", ha="center",
             va="baseline", fontsize=FS)
    st.save(fig, "paper/figures/fig_siraj.pdf")


if __name__ == "__main__":
    main()
