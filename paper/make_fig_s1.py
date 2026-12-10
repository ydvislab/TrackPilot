"""Supplementary Fig. S1: Kircher test set, learning curve averaged over the 11 test regions (experiments in one
region averaged first), as in Table 2 of the paper. Run from the repository root:
    python paper/make_fig_s1.py
With the local runs present (pilot/results/proxy_select_ce_test/summary.tsv: common evaluation set, the
pre-registered version) it first recomputes results/a1/fig_s1_kircher_curve_by_region.tsv; otherwise it plots the
tracked copy of that table. Writes paper/figures/fig_s1_kircher_curve.pdf (included at its natural size)."""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as st  # noqa: E402
from figstyle import plt  # noqa: E402

RUNS = "pilot/results/proxy_select_ce_test/summary.tsv"
TABLE = "results/a1/fig_s1_kircher_curve_by_region.tsv"


def extract():
    s = pd.read_csv(RUNS, sep="\t")
    scen = s.groupby("element").scenario.agg(lambda x: "hide_matched" if (x == "hide_matched").any() else "all")
    s = s[s.scenario == s.element.map(scen)]
    s = s.assign(region=s.element.map(lambda e: "TERT" if e.startswith("TERT") else e.split(".")[0].split("-flip")[0]))
    assert s.region.nunique() == 11
    curve = (s[s.k > 0].groupby(["strategy", "k", "region"]).rho_bma.mean().groupby(["strategy", "k"]).mean()
             .unstack("k"))
    ref = s[s.k == 0].groupby(["strategy", "region"]).rho_pick.mean().groupby("strategy").mean()
    curve.assign(**{f"ref_{k}": v for k, v in ref.items()}).round(4).to_csv(TABLE, sep="\t")


def dodge(ys, gap):
    """Label heights near ys (any order) with at least gap between neighbours, shifting overlapping runs as a block."""
    order = sorted(range(len(ys)), key=lambda i: ys[i])
    out = [ys[i] for i in order]
    for _ in range(100):
        moved = False
        for a in range(len(out) - 1):
            if out[a + 1] - out[a] < gap - 1e-9:
                mid = (out[a] + out[a + 1]) / 2
                out[a], out[a + 1] = mid - gap / 2, mid + gap / 2
                moved = True
        if not moved:
            break
    res = [0.0] * len(ys)
    for r, i in enumerate(order):
        res[i] = out[r]
    return res


def plot(out="paper/figures/fig_s1_kircher_curve.pdf"):
    """Learning curves of the four panel rules with direct labels at 8 pt (no legend); dashed: the two references."""
    st.setup()
    t = pd.read_csv(TABLE, sep="	", index_col=0)
    ks = [int(c) for c in t.columns if not c.startswith("ref_")]
    lines = [("random", "random", st.RANDOM, 1.0),
             ("high_effect", "predicted effect", st.ALT2, 1.0),
             ("disagree", "disagreement", st.ALT1, 1.0),
             ("disc", "TrackPilot", st.TP, 1.6)]
    refs = [("ref_oracle", "best single track"), ("ref_all_mean", "all-track mean")]
    W, H = st.COL_W, 2.25
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0.50 / W, 0.40 / H, (W - 0.50 - 1.02) / W, (H - 0.52) / H])
    st.ygrid(ax)
    ends, names, colors = [], [], []
    for col, label in refs:
        v = float(t[col].iloc[0])
        ax.axhline(v, color=st.DEFAULT, lw=0.8, ls=(0, (3, 1.8)), zorder=2)
        ends.append(v), names.append(label), colors.append(st.DEFAULT)
    for name, label, color, lw in lines:
        y = t.loc[name, [str(k) for k in ks]].astype(float).to_numpy()
        ax.plot(ks, y, color=color, lw=lw, marker="o", ms=3.4, mec=st.SURFACE, mew=0.5,
                zorder=4 if name == "disc" else 3)
        ends.append(y[-1]), names.append(label), colors.append(color)
    lo, hi = 0.14, 0.48
    ax.set_xlim(1.2, 16.8)
    ax.set_ylim(lo, hi)
    gap = 0.125 / ((H - 0.52) / (hi - lo))      # one 8-pt line, in data units
    for y0, y1, label, color in zip(ends, dodge(ends, gap), names, colors):   # leader in the series colour
        ax.plot([16.8, 17.4, 17.9], [y0, y0, y1], color=color, lw=1.0, clip_on=False, solid_capstyle="butt")
        ax.text(18.1, y1, label, ha="left", va="center_baseline", fontsize=8, clip_on=False)
    ax.set_xticks(ks)
    ax.tick_params(labelsize=8)
    ax.set_yticks([0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45])
    ax.set_xlabel("Measured variants $k$", fontsize=8)
    ax.set_ylabel("Spearman $\\rho$, held-out variants", fontsize=8)
    st.save(fig, out)
    print(t.round(3).to_string())


if __name__ == "__main__":
    if os.path.exists(RUNS):
        extract()
    plot()
