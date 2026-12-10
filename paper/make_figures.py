"""Figure 2 of the manuscript (run from the repository root): per-locus paired differences on the 125 Siraj loci.

usage: python paper/make_figures.py
Inputs: results/a1/siraj_ref/siraj_by_locus.tsv (per-locus paired differences, pre-registered Siraj test, labels
        relative to the measured reference oligo)
Outputs: paper/figures/fig_siraj.pdf

Laid out like Fig. 3: a title and a one-row legend above each panel, nothing written inside the plots. One bar per
locus, loci ranked by the difference (TrackPilot minus the label-free baseline of the scenario); orange where
TrackPilot is better. Dashed: the mean over loci. Callout 1: the pre-registered harm threshold of P2 (defined in the
caption). All text at 8 pt.
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as st  # noqa: E402
from figstyle import plt  # noqa: E402

W, H = st.TEXT_W, 2.08          # inches; the tallest that keeps the manuscript within its pages
YB = 0.40                       # plot bottom
HP = H - YB - 0.44              # plot height; title and legend rows above, as in Fig. 3
TY = H - 0.13                   # title baseline
LY = YB + HP + 0.17             # legend row centre
LEFT, GAP, RIGHT = 0.50, 0.30, 0.12
PW = (W - LEFT - RIGHT - 2 * GAP) / 3
MINUS = "−"
GREY = "#8a8a87"                # loci where the baseline is better or tied
DASH = (0, (3, 1.8))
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


def legend_row(fig, x, handles, labels):
    """A one-row legend without frame, its left edge at x (inches), centred on the legend row."""
    fig.legend(handles, labels, loc="center left", bbox_to_anchor=(x / W, LY / H), ncol=len(handles), frameon=False,
               fontsize=FS, handlelength=1.0, handleheight=0.7, handletextpad=0.4, columnspacing=1.2,
               borderaxespad=0, borderpad=0)


def main():
    st.setup()
    d = pd.read_csv("results/a1/siraj_ref/siraj_by_locus.tsv", sep="\t", index_col=0)
    assert d[[c for c, _ in PANELS]].stack().between(LO, HI).all(), "a locus falls outside the plotted range"
    fig = plt.figure(figsize=(W, H))
    for i, (col, base) in enumerate(PANELS):
        x0 = LEFT + i * (PW + GAP)
        ax = fig.add_axes([x0 / W, YB / H, PW / W, HP / H])
        v = np.sort(d[col].dropna().to_numpy())
        n = len(v)
        r = np.arange(1, n + 1)
        better = v > 0
        ax.bar(r[~better], v[~better], width=1.0, color=GREY, linewidth=0, zorder=3)
        ax.bar(r[better], v[better], width=1.0, color=st.TP, linewidth=0, zorder=3)
        ax.axhline(0, color=st.AXIS, lw=0.6, zorder=4)
        m = v.mean()
        ax.axhline(m, color=st.INK, lw=0.9, ls=DASH, zorder=5)
        if col == "C1_D_k8":
            ax.axhline(HARM, color=st.INK2, lw=0.8, ls=(0, (1, 1.5)), zorder=4)
            xb = 45                                     # where the bars are flat, clear of the zero line
            assert np.abs(v[xb - 8:xb + 8]).max() < 0.01
            st.badge(ax, xb, HARM, 1)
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
        ax.set_xlabel("Locus rank", fontsize=FS)
        st.ygrid(ax)
        tx = 0.06 if i == 0 else x0
        st.panel_title(fig, tx, TY, "abc"[i], f"TrackPilot {MINUS} {base}")
        legend_row(fig, tx, [Patch(fc=st.TP, lw=0), Line2D([], [], color=st.INK, lw=0.9, ls=DASH)],
                   [f"better ({better.sum()} of {n})", f"mean {signed(m)}"])
    st.save(fig, "paper/figures/fig_siraj.pdf")


if __name__ == "__main__":
    main()
