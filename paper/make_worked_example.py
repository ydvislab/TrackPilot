"""Figure 3, worked example: IRF4 enhancer in SK-MEL-28 (Kircher test set), unprofiled scenario, repeat 0, AlphaGenome.
(a) measured effects along the element with the pilot panel; (b) posterior over track families after 0, 4 and 8
measurements; (c) held-out variants, measured against predicted. Run from the repository root (package installed):
    python paper/make_worked_example.py      -> paper/figures/fig_worked_example.pdf
The run is first written to pilot/results/figdata/ (local only: it holds measured effects, which are not
redistributed); the plot is drawn from those tables.
"""
import os
import sys
import textwrap

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as st  # noqa: E402
from figstyle import plt  # noqa: E402

E, REP, KS = "IRF4", 0, [0, 4, 8]
FIGDATA = "pilot/results/figdata"
OUTPUT_NAME = {"DNASE": "DNase", "ATAC": "ATAC", "CAGE": "CAGE"}


def extract(out_dir=FIGDATA):
    sys.path.insert(0, "tests")
    from paper_data import ROOT, load, rank_corr, variants
    from trackpilot import TrackPilot, read_predictions
    X, y, matched, related = load(E, "data/variants_grch38.tsv", "predictions/alphagenome_all")
    _, meta = read_predictions(os.path.join(ROOT, "predictions/alphagenome_all", f"{E}__ALL_FOLDS.tsv.gz"))
    tp = TrackPilot(X, None, matched | related)
    n = len(y)
    pool = np.random.default_rng([0, REP]).choice(n, int(0.5 * n), replace=False)
    out = np.ones(n, bool)
    out[pool] = False
    panel = list(tp.suggest(8, y.index[pool], oracle=y))
    pred, default = tp.fit(y.loc[panel]).predict(), tp.prior_prediction()
    stats = dict(rho_tp=rank_corr(pred[out], y[out]), rho_default=rank_corr(default[out], y[out]),
                 p_check=tp.signal_check(y.loc[panel]))

    # family weights after k measurements; a family is named by its most common biosample and output type
    fam = pd.Series(tp.families[:len(tp.tracks)], index=tp.tracks)
    m = meta.reindex(tp.tracks)
    name = (m.biosample_name.fillna("?") + " " + m.output_type.fillna("").map(lambda o: OUTPUT_NAME.get(o, o))).str.strip()
    label = name.groupby(fam.to_numpy()).agg(lambda s: s.value_counts().index[0] + (f" (+{len(s) - 1})" if len(s) > 1 else ""))
    W = pd.DataFrame({f"w{k}": pd.Series(np.exp(tp.log_prior) if k == 0 else tp.fit(y.loc[panel[:k]]).weights,
                                         index=tp.hypotheses).groupby(tp.families).sum() for k in KS})
    W = W.sort_values("w8", ascending=False).head(4).assign(label=lambda d: label.reindex(d.index))

    pos = variants("data/variants_grch38.tsv")
    pos = pos[pos.element == E].set_index("key").pos.reindex(y.index)
    v = pd.DataFrame(dict(pos=pos - pos.min() + 1, measured=y, predicted=pred, held_out=out,
                          panel=[panel.index(k) + 1 if k in panel else 0 for k in y.index]), index=y.index)
    os.makedirs(out_dir, exist_ok=True)
    v.to_csv(os.path.join(out_dir, "fig3_variants.tsv"), sep="\t")
    W.to_csv(os.path.join(out_dir, "fig3_families.tsv"), sep="\t")
    pd.Series(stats).to_csv(os.path.join(out_dir, "fig3_stats.tsv"), sep="\t", header=False)
    print(f"{E}: rho TrackPilot {stats['rho_tp']:.3f}, all-track mean {stats['rho_default']:.3f}, "
          f"check P {stats['p_check']:.3f} -> {out_dir}")


def place_numbers(ax, xy, r=6.5):
    """Number the panel points 1..k next to their markers, each label at the free side (8 candidate directions,
    away from the other markers and labels already placed), so no two labels or label and marker overlap."""
    fig = ax.figure
    fig.canvas.draw()
    pts = ax.transData.transform(xy)
    placed = list(pts)
    dirs = [(np.cos(a), np.sin(a)) for a in np.deg2rad([45, 135, -45, -135, 0, 180, 90, -90])]
    for i, p in enumerate(pts):
        best = max(dirs, key=lambda d: min(np.hypot(*(p + np.array(d) * r * fig.dpi / 72 - q)) for q in placed
                                         if not np.allclose(q, p)) if len(placed) > 1 else 0)
        off = np.array(best) * r
        ax.annotate(str(i + 1), xy[i], xytext=off, textcoords="offset points", ha="center", va="center",
                    fontsize=6, fontweight="bold", color=st.INK)
        placed.append(p + off * fig.dpi / 72)


def plot(fig_dir=FIGDATA, out="paper/figures/fig_worked_example.pdf"):
    st.setup()
    v = pd.read_csv(os.path.join(fig_dir, "fig3_variants.tsv"), sep="\t", index_col=0)
    W = pd.read_csv(os.path.join(fig_dir, "fig3_families.tsv"), sep="\t", index_col=0)
    s = pd.read_csv(os.path.join(fig_dir, "fig3_stats.tsv"), sep="\t", header=None, index_col=0)[1]
    panel = v[v.panel > 0].sort_values("panel")

    fig, ax = plt.subplots(1, 3, figsize=(st.TEXT_W, 1.95), layout="constrained",
                           gridspec_kw=dict(width_ratios=[1.45, 1.05, 0.85]))
    a = ax[0]
    a.axhline(0, color=st.AXIS, lw=0.5)
    a.scatter(v.pos, v.measured, s=2.5, c=st.NEUTRAL, lw=0, rasterized=True)
    a.scatter(panel.pos, panel.measured, s=20, c=st.TP, lw=0.6, edgecolor=st.SURFACE, zorder=3)
    a.set_xlabel("Position in the element (bp)")
    a.set_ylabel("Measured effect (log$_2$)")
    st.title(a, "a", "Pilot panel, numbered in order of choice",
             sub=f"{len(v):,} substitutions; panel in orange")

    b = ax[1]
    yk = np.arange(len(W))
    h = 0.26
    for j, (k, c) in enumerate(zip(KS, st.K_RAMP)):
        b.barh(yk + (j - 1) * h, W[f"w{k}"], height=h * 0.92, color=c, label=f"$k = {k}$")
    b.set_yticks(yk)
    b.set_yticklabels([textwrap.fill(t, 20) for t in W.label], fontsize=6.2, linespacing=1.0)
    b.tick_params(axis="y", length=0)
    b.invert_yaxis()
    b.set_xlim(0, 1.08 * W.w8.max())
    b.set_xlabel("Posterior weight of the family")
    b.grid(axis="x", color=st.GRID, linewidth=0.5)
    b.spines["left"].set_visible(False)
    st.title(b, "b", "Leading track families")
    b.title.set(y=1.0)
    b.set_title(b.get_title(loc="left"), loc="left", pad=12)
    b.legend(loc="lower left", bbox_to_anchor=(-0.01, 0.99), ncol=3, fontsize=6, handlelength=1.0,
             handletextpad=0.4, columnspacing=1.0, borderaxespad=0)

    c = ax[2]
    ho = v[v.held_out.astype(bool)]
    c.scatter(ho.predicted, ho.measured, s=2.5, c=st.TP, lw=0, alpha=0.55, rasterized=True)
    c.set_xlabel("Prediction after $k = 8$")
    c.set_ylabel("Measured effect (log$_2$)")
    c.text(0.97, 0.04, f"TrackPilot $\\rho$ = {s.rho_tp:.2f}\nall-track mean $\\rho$ = {s.rho_default:.2f}\n"
           f"check $P$ = {s.p_check:.2f}", transform=c.transAxes, ha="right", va="bottom", fontsize=6.2,
           linespacing=1.15)
    st.title(c, "c", "Held-out variants", sub=f"{len(ho):,} variants outside the pool")

    place_numbers(a, panel[["pos", "measured"]].to_numpy(float))
    st.save(fig, out)


if __name__ == "__main__":
    extract()
    plot()
