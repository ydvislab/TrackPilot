"""Figure 3 of the manuscript and Supplementary Fig. S1, from the tracked held-out results (run from the repository
root after paper/v3_results.py):
    python paper/make_figures.py
Inputs: results/v3/summary.tsv, results/v3/by_unit.tsv
Outputs: paper/figures/fig_curves.pdf (Fig. 3), paper/figures/fig_s1_siraj_by_locus.pdf (Fig. S1) and,
where results/v3/noise.tsv is present, paper/figures/fig_s2_noise.pdf (Fig. S2)

Fig. 3: accuracy minus the label-free default against the number of measured variants k, on the held-out units; one
panel per scenario of the Siraj test loci and one for the neuron test regions. Fig. S1: the per-locus differences at
k = 8, loci ranked. A title row above each plot and nothing written inside them, all text at 8 pt; in Fig. 3 the
legend, shared by the four panels, is one row below them, in Fig. S1 above.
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

R = "results/v3"
FS = 8
MINUS = "−"
DASH = (0, (3, 1.8))
GREY = "#8a8a87"                # loci where the default is better or tied
SCEN = {"all": "profiled", "hide_exact": "related-only", "hide_matched": "unprofiled"}
DEFAULT_NAME = {"all": "matched mean", "hide_exact": "related-cell mean", "hide_matched": "all-track mean"}


def signed(v, fmt="{:.3f}"):
    return ("+" if v >= 0 else MINUS) + fmt.format(abs(v))


def tick(v):
    return "0" if abs(v) < 1e-9 else (MINUS if v < 0 else "") + f"{abs(v):g}"


def legend_row(fig, x, y, W, H, handles, labels, handlelength=1.6, columnspacing=1.4):
    fig.legend(handles, labels, loc="center left", bbox_to_anchor=(x / W, y / H), ncol=len(handles), frameon=False,
               fontsize=FS, handlelength=handlelength, handleheight=0.7, handletextpad=0.4,
               columnspacing=columnspacing, borderaxespad=0, borderpad=0)


def curves(S):
    """Fig. 3: TrackPilot, the base model and a random panel, each minus the default, against k."""
    panels = [("siraj", "all", "Siraj, profiled"), ("siraj", "hide_exact", "Siraj, related-only"),
              ("siraj", "hide_matched", "Siraj, unprofiled"), ("neuron", "hide_matched", "Neurons, unprofiled")]
    lines = [("random", "random panel", st.RANDOM, 1.0, "-"), ("base", "base model", st.DEFAULT, 1.0, DASH),
             ("pilot", "TrackPilot", st.TP, 1.6, "-")]
    W, H = st.TEXT_W, 2.0
    YB, TOP = 0.58, 0.30                       # plot bottom (axis labels and the legend row below); title row above
    HP = H - YB - TOP
    LEFT, GAP, RIGHT = 0.52, 0.22, 0.10
    PW = (W - LEFT - RIGHT - 3 * GAP) / 4
    # the y range covers what is drawn: every line, and the interval of TrackPilot only
    drawn = []
    for d, s, _ in panels:
        g = S[(S.dataset == d) & (S.scenario == s) & (S.k > 0)]
        drawn += list(g[g.method.isin([m for m, *_ in lines])].vs_default)
        drawn += list(g[g.method == "pilot"][["vs_default_lo", "vs_default_hi"]].to_numpy().ravel())
    lo, hi = min(drawn) - 0.012, max(drawn) + 0.008
    fig = plt.figure(figsize=(W, H))
    for i, (ds, scen, title) in enumerate(panels):
        x0 = LEFT + i * (PW + GAP)
        ax = fig.add_axes([x0 / W, YB / H, PW / W, HP / H])
        st.ygrid(ax)
        ax.axhline(0, color=st.INK, lw=0.8, zorder=3)
        g = S[(S.dataset == ds) & (S.scenario == scen)]
        for m, label, color, lw, ls in lines:
            c = g[(g.method == m) & (g.k > 0)].sort_values("k")
            if m == "pilot":
                ax.fill_between(c.k, c.vs_default_lo, c.vs_default_hi, color=st.TP, alpha=0.18, lw=0, zorder=2)
            ax.plot(c.k, c.vs_default, color=color, lw=lw, ls=ls, marker="o" if m == "pilot" else None, ms=3.0,
                    mec=st.SURFACE, mew=0.5, zorder=5 if m == "pilot" else 4)
        ax.set_xscale("log", base=2)
        ax.set_xlim(0.85, 19)
        ax.set_xticks([1, 2, 4, 8, 16])
        ax.set_xticklabels(["1", "2", "4", "8", "16"])
        ax.minorticks_off()
        ax.set_ylim(lo, hi)
        yt = np.round(np.arange(np.ceil(lo / 0.05), np.floor(hi / 0.05) + 1) * 0.05, 2)
        ax.set_yticks(yt)
        ax.tick_params(labelsize=FS)
        if i == 0:
            ax.set_yticklabels(["0" if abs(t) < 1e-9 else (MINUS if t < 0 else "") + f"{abs(t):.2f}" for t in yt])
            ax.set_ylabel("Difference in Spearman $\\rho$", fontsize=FS)
        else:
            ax.tick_params(axis="y", labelleft=False)
        ax.set_xlabel("Measured variants $k$", fontsize=FS)
        st.panel_title(fig, 0.06 if i == 0 else x0, H - 0.13, "abcd"[i], title)
    handles = [Line2D([], [], color=st.TP, lw=1.6, marker="o", ms=3.0, mec=st.SURFACE, mew=0.5),
               Patch(fc=st.TP, alpha=0.18, lw=0), Line2D([], [], color=st.DEFAULT, lw=1.0, ls=DASH),
               Line2D([], [], color=st.RANDOM, lw=1.0), Line2D([], [], color=st.INK, lw=0.8)]
    labels = ["TrackPilot", "95% interval", "base model", "random panel, same inference", "label-free default"]
    fig.legend(handles, labels, loc="center", bbox_to_anchor=((LEFT + (W - RIGHT)) / 2 / W, 0.10 / H),
               ncol=len(handles), frameon=False, fontsize=FS, handlelength=1.6, handleheight=0.7, handletextpad=0.4,
               columnspacing=1.6, borderaxespad=0, borderpad=0)   # one row below the panels
    st.save(fig, "paper/figures/fig_curves.pdf")


def by_locus(U):
    """Fig. S1: per-locus TrackPilot minus default at k = 8, Siraj test loci, one panel per scenario."""
    W, H = st.TEXT_W, 2.08
    YB, TOP = 0.40, 0.44
    HP = H - YB - TOP
    LEFT, GAP, RIGHT = 0.50, 0.30, 0.12
    PW = (W - LEFT - RIGHT - 2 * GAP) / 3
    u = U[(U.dataset == "siraj") & (U.method == "pilot") & (U.k == 8)]
    d = (u.rho - u.default)
    lo = np.floor(min(d.min(), -0.06) / 0.05) * 0.05
    hi = np.ceil(d.max() / 0.05) * 0.05
    fig = plt.figure(figsize=(W, H))
    for i, scen in enumerate(["all", "hide_exact", "hide_matched"]):
        x0 = LEFT + i * (PW + GAP)
        ax = fig.add_axes([x0 / W, YB / H, PW / W, HP / H])
        g = u[u.scenario == scen]
        v = np.sort((g.rho - g.default).to_numpy())
        n = len(v)
        r = np.arange(1, n + 1)
        better = v > 0
        ax.bar(r[~better], v[~better], width=1.0, color=GREY, linewidth=0, zorder=3)
        ax.bar(r[better], v[better], width=1.0, color=st.TP, linewidth=0, zorder=3)
        ax.axhline(0, color=st.AXIS, lw=0.6, zorder=4)
        m = v.mean()
        ax.axhline(m, color=st.INK, lw=0.9, ls=DASH, zorder=5)
        if scen == "all":
            ax.axhline(-0.05, color=st.INK2, lw=0.8, ls=(0, (1, 1.5)), zorder=4)
            xb = int(np.searchsorted(v, 0)) // 2 + 2          # left part of the plot, where the bars are short
            st.badge(ax, max(xb, 4), -0.05, 1, open=True)
        ax.set_xlim(0, n + 1)
        ax.set_ylim(lo, hi)
        ax.set_xticks([1, 20, 40, 60])
        yt = np.round(np.arange(lo, hi + 1e-9, 0.05), 2)
        yt = [t for t in yt if abs(t * 100 % 10) < 1e-6] if len(yt) > 8 else yt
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
        st.panel_title(fig, tx, H - 0.13, "abc"[i], f"TrackPilot {MINUS} {DEFAULT_NAME[scen]}")
        legend_row(fig, tx, YB + HP + 0.17, W, H,
                   [Patch(fc=st.TP, lw=0), Line2D([], [], color=st.INK, lw=0.9, ls=DASH)],
                   [f"better: {better.sum()} of {n}", f"mean {signed(m)}"], handlelength=1.0, columnspacing=0.9)
    st.save(fig, "paper/figures/fig_s1_siraj_by_locus.pdf")


def noise_curves(N):
    """Fig. S2: what the gain over the default becomes when the measurements the method receives carry their own
    error. Columns are the scenarios of the Siraj test loci, rows the two ways of ordering the panel (the
    sequential one, which the redrawn values also steer, and the one-round one, fixed before any measurement),
    and one line per level of added error. All six panels share the y axis."""
    panels = [("all", "profiled"), ("hide_exact", "related-only"), ("hide_matched", "unprofiled")]
    rows = [("pilot", "Sequential"), ("oneround", "One round")]
    lines = [(0.0, "the measured value", st.TP, 1.6, "-", True),
             (0.5, "$+\\,0.5\\times$ its standard error", st.DEFAULT, 1.0, (0, (5.5, 1.8)), False),
             (1.0, "$+\\,1\\times$", st.DEFAULT, 1.0, (0, (4, 1.5, 1, 1.5)), False),
             (2.0, "$+\\,2\\times$", st.DEFAULT, 1.0, (0, (1, 1.6)), False)]
    N = N[(N.dataset == "siraj") & N.method.isin([m for m, _ in rows])]
    W, H = st.TEXT_W, 3.45
    YB, TOP, RGAP = 0.58, 0.26, 0.44
    HP = (H - YB - TOP - RGAP) / 2
    LEFT, GAP, RIGHT = 0.58, 0.26, 0.10
    PW = (W - LEFT - RIGHT - 2 * GAP) / 3
    drawn = list(N.gain) + list(N[N.noise == 0][["gain_lo", "gain_hi"]].to_numpy().ravel())
    lo, hi = min(drawn) - 0.012, max(drawn) + 0.008
    fig = plt.figure(figsize=(W, H))
    for r, (method, rname) in enumerate(rows):
        yb = YB + (len(rows) - 1 - r) * (HP + RGAP)
        for i, (scen, sname) in enumerate(panels):
            x0 = LEFT + i * (PW + GAP)
            ax = fig.add_axes([x0 / W, yb / H, PW / W, HP / H])
            st.ygrid(ax)
            ax.axhline(0, color=st.INK, lw=0.8, zorder=3)
            g = N[(N.scenario == scen) & (N.method == method)]
            for c, _, color, lw, ls, mark in lines:
                d = g[g.noise == c].sort_values("k")
                if mark:
                    ax.fill_between(d.k, d.gain_lo, d.gain_hi, color=st.TP, alpha=0.18, lw=0, zorder=2)
                ax.plot(d.k, d.gain, color=color, lw=lw, ls=ls, marker="o" if mark else None, ms=3.0,
                        mec=st.SURFACE, mew=0.5, zorder=5 if mark else 4)
            ax.set_xscale("log", base=2)
            ax.set_xlim(0.85, 19)
            ax.set_xticks([1, 2, 4, 8, 16])
            ax.set_xticklabels(["1", "2", "4", "8", "16"])
            ax.minorticks_off()
            ax.set_ylim(lo, hi)
            yt = np.round(np.arange(np.ceil(lo / 0.025), np.floor(hi / 0.025) + 1) * 0.025, 3)
            ax.set_yticks(yt)
            ax.tick_params(labelsize=FS)
            if i == 0:
                ax.set_yticklabels([tick(t) for t in yt])
                ax.set_ylabel("Gain over the default", fontsize=FS)
            else:
                ax.tick_params(axis="y", labelleft=False)
            if r == len(rows) - 1:
                ax.set_xlabel("Measured variants $k$", fontsize=FS)
            else:
                ax.tick_params(axis="x", labelbottom=False)
            st.panel_title(fig, 0.06 if i == 0 else x0, yb + HP + 0.11, "abcdef"[r * len(panels) + i],
                           f"{rname}, {sname}")
    handles = [Line2D([], [], color=st.TP, lw=1.6, marker="o", ms=3.0, mec=st.SURFACE, mew=0.5),
               Patch(fc=st.TP, alpha=0.18, lw=0)]
    handles += [Line2D([], [], color=c, lw=w, ls=l) for _, _, c, w, l, m in lines if not m]
    labels = [lines[0][1], "95% interval"] + [t for _, t, *_ in lines[1:]]
    fig.legend(handles, labels, loc="center", bbox_to_anchor=((LEFT + (W - RIGHT)) / 2 / W, 0.10 / H),
               ncol=len(handles), frameon=False, fontsize=FS, handlelength=1.8, handleheight=0.7, handletextpad=0.4,
               columnspacing=1.5, borderaxespad=0, borderpad=0)
    st.save(fig, "paper/figures/fig_s2_noise.pdf")


def main():
    st.setup()
    S = pd.read_csv(f"{R}/summary.tsv", sep="\t")
    U = pd.read_csv(f"{R}/by_unit.tsv", sep="\t")
    curves(S)
    by_locus(U)
    if os.path.exists(f"{R}/noise.tsv"):
        noise_curves(pd.read_csv(f"{R}/noise.tsv", sep="\t"))
    else:
        print(f"skip Fig. S2: {R}/noise.tsv is not here (paper/v3_noise_results.py)")


if __name__ == "__main__":
    main()
