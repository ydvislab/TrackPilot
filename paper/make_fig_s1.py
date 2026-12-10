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


def plot(out="paper/figures/fig_s1_kircher_curve.pdf"):
    st.setup()
    t = pd.read_csv(TABLE, sep="\t", index_col=0)
    ks = [c for c in t.columns if not c.startswith("ref_")]
    lines = [("random", "random panel", st.RANDOM, 1.0),
             ("high_effect", "largest predicted effect", st.ALT2, 1.0),
             ("disagree", "largest unweighted disagreement", st.ALT1, 1.0),
             ("disc", "pilot panel (TrackPilot)", st.TP, 1.6)]
    fig, ax = plt.subplots(figsize=(st.COL_W, 2.35), layout="constrained")
    st.ygrid(ax)
    for col, label in [("ref_oracle", "best single track (uses all labels)"), ("ref_all_mean", "all-track mean (no labels)")]:
        v = t[col].iloc[0]
        ax.axhline(v, color=st.DEFAULT, lw=0.7, ls=(0, (3, 2)))
        ax.text(16.3, v + 0.004, label, ha="right", va="bottom", fontsize=6, color=st.INK2)
    for name, label, color, lw in lines:
        y = t.loc[name, ks].astype(float)
        ax.plot([int(k) for k in ks], y.values, color=color, lw=lw, marker="o", ms=3.2, mec=st.SURFACE, mew=0.5,
                label=label, zorder=4 if name == "disc" else 3)
    ax.set_xticks([int(k) for k in ks])
    ax.set_xlim(1.3, 16.7)
    ax.set_ylim(0.14, 0.48)
    ax.set_xlabel("Measured variants $k$")
    ax.set_ylabel("Spearman correlation, held-out variants")
    h, lab = ax.get_legend_handles_labels()
    ax.legend(h[::-1], lab[::-1], loc="lower right", bbox_to_anchor=(1.0, 0.04), fontsize=6)
    st.save(fig, out)
    print(t.round(3).to_string())


if __name__ == "__main__":
    if os.path.exists(RUNS):
        extract()
    plot()
