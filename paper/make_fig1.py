"""Figure 1: (a) the problem, on one element: the per-track Spearman correlation with the assay (IRF4 enhancer,
SK-MEL-28, Kircher et al., every label used); (b) TrackPilot as a schematic (no data).
Run from the repository root:
    python paper/make_fig1.py
With the local data present (pilot/data, pilot/predictions) it first writes the per-track correlations to
results/a1/figdata/fig1_irf4_track_rho.tsv (derived statistics only); panel (a) is drawn from that table, so the
figure can be redrawn without the data. Writes paper/figures/fig1_overview.pdf at the text width.
"""
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as st  # noqa: E402
from figstyle import plt  # noqa: E402

E = "IRF4"
TABLE = "results/a1/figdata/fig1_irf4_track_rho.tsv"
W, H = st.TEXT_W, 2.62   # inches
TITLE_Y, SUB_Y = 2.50, 2.35   # baselines of the panel titles, inches


def extract():
    sys.path.insert(0, "tests")
    from paper_data import ROOT, available, load, rank_corr, variants
    from trackpilot import read_predictions
    if not available("data/variants_grch38.tsv", f"predictions/alphagenome_all/{E}__ALL_FOLDS.tsv.gz"):
        return False
    X, y, matched, related = load(E, "data/variants_grch38.tsv", "predictions/alphagenome_all")
    v = variants("data/variants_grch38.tsv")
    pe = v[v.element == E].pred_element.iloc[0]
    _, meta = read_predictions(os.path.join(ROOT, "predictions/alphagenome_all", f"{pe}__ALL_FOLDS.tsv.gz"))
    meta = meta.reindex(X.columns)
    yy = y.to_numpy()
    m = np.asarray(matched)
    rho = [rank_corr(X.iloc[:, j].to_numpy(), yy) for j in range(X.shape[1])]
    # Default predictors as in the benchmark: means of tracks scaled to unit standard deviation (not centred).
    Z = X / X.std(ddof=0)
    means = {"all-track mean": rank_corr(Z.mean(axis=1).to_numpy(), yy),
             "proxy mean": rank_corr(Z.loc[:, m].mean(axis=1).to_numpy(), yy)}
    tracks = pd.DataFrame(dict(name=X.columns, kind="track", proxy=m.astype(int), related=np.asarray(related).astype(int),
                               output_type=meta.get("output_type", pd.Series("", index=X.columns)).to_numpy(),
                               biosample=meta.get("biosample_name", pd.Series("", index=X.columns)).to_numpy(),
                               biosample_type=meta.get("biosample_type", pd.Series("", index=X.columns)).to_numpy(),
                               rho=rho))
    t = pd.concat([tracks, pd.DataFrame(dict(name=list(means), kind="mean", proxy=[0, 1], rho=list(means.values())))])
    os.makedirs(os.path.dirname(TABLE), exist_ok=True)
    t.round(5).to_csv(TABLE, sep="\t", index=False)
    print(f"{E}: {len(yy)} variants, {X.shape[1]} tracks, {m.sum()} proxy tracks -> {TABLE}")
    print(tracks.groupby("output_type").rho.describe().round(3).to_string())
    return True


def axes_in(fig, x, y, w, h):
    """Axes placed in inches from the lower left corner of the figure."""
    return fig.add_axes([x / W, y / H, w / W, h / H])


def problem(fig, table):
    """Panel (a), from the per-track table only: every dot is one track, rows by output type."""
    t = pd.read_csv(table, sep="\t", keep_default_na=False)
    tr, mn = t[t.kind == "track"].copy(), t[t.kind == "mean"].set_index("name").rho.astype(float)
    tr["rho"] = tr.rho.astype(float)
    tr["proxy"] = tr.proxy.astype(int).astype(bool)
    tr["output_type"] = tr.output_type.replace({"DNASE": "DNase", "": "track"})
    rho, proxy = tr.rho.to_numpy(), tr.proxy.to_numpy()
    neg = np.mean(rho < 0)
    print(f"{len(rho)} tracks, negative {neg:.1%}, proxy tracks {proxy.sum()} ({rho[proxy].min():+.2f} to "
          f"{rho[proxy].max():+.2f}); all-track mean {mn['all-track mean']:+.3f}; proxy mean {mn['proxy mean']:+.3f}")
    print(tr.groupby("output_type").rho.agg(["size", "median", "min", "max"]).round(3).to_string())

    rows = tr.groupby("output_type").rho.median().sort_values(ascending=False).index.tolist()
    ax = axes_in(fig, 0.62, 0.45, 1.98, 1.62)
    rng = np.random.default_rng(0)    # vertical jitter within a row only; x is each track's value
    for r, otype in enumerate(rows):
        g = tr[tr.output_type == otype]
        yj = r + rng.uniform(-0.32, 0.32, len(g))
        col = np.where(g.rho < 0, st.NEG, "#8f8f8c")
        sel = ~g.proxy.to_numpy()
        ax.scatter(g.rho[sel], yj[sel], s=2.6, c=col[sel], lw=0, alpha=0.75, rasterized=True)
        ax.scatter(g.rho[~sel], yj[~sel], s=13, c=st.MATCHED, lw=0.5, edgecolor=st.SURFACE, zorder=4)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f"{o}\n$n$ = {int((tr.output_type == o).sum())}" for o in rows], linespacing=1.15)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(len(rows) - 0.45, -0.75)
    for name, label, color, dx, ha in [("all-track mean", "all-track mean", st.DEFAULT, -0.015, "right"),
                                       ("proxy mean", "proxy mean", st.MATCHED, 0.015, "left")]:
        x = mn[name]
        ax.plot([x, x], [len(rows) - 0.45, -0.5], color=color, lw=0.9, ls=(0, (3, 1.8)), zorder=1)
        ax.text(x + dx, -0.72, f"{label}\n$\\rho$ = {x:.2f}", ha=ha, va="top", fontsize=7, linespacing=1.1)
    ax.axvline(0, color=st.INK, lw=0.5, ymin=0, ymax=0.83, zorder=0)
    ax.text(-0.5, -0.72, f"$\\rho < 0$:\n{neg:.0%} of tracks", ha="left", va="top", fontsize=7, linespacing=1.1)
    ax.set_xlim(-0.52, 0.85)
    ax.set_xticks([-0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8])
    ax.set_xticklabels(["$-$0.4", "$-$0.2", "0", "0.2", "0.4", "0.6", "0.8"])
    ax.grid(axis="x", color=st.GRID, linewidth=0.5)
    ax.set_xlabel("Spearman $\\rho$ of one track with the measured effects")
    fig.text(0.06 / W, TITLE_Y / H, f"$\\mathbf{{(a)}}$  {len(rho):,} tracks disagree on one element", ha="left",
             va="baseline", fontsize=8)
    fig.text(0.06 / W, SUB_Y / H, "IRF4 enhancer, SK-MEL-28; one dot per track",
             ha="left", va="baseline", fontsize=7, color=st.INK2)


def schematic(fig):
    """Panel (b): one prediction matrix (variants x hypotheses) through the four steps; the bars above it are the
    hypothesis weights, drawn to one scale from one weight vector. All values are schematic."""
    x0 = 2.98
    ax = axes_in(fig, x0, 0, W - x0, 2.27)     # drawn in inches
    ax.set_xlim(x0, W)
    ax.set_ylim(0, 2.27)
    ax.axis("off")
    fig.text(x0 / W, TITLE_Y / H, "$\\mathbf{(b)}$  TrackPilot", ha="left", va="baseline", fontsize=8)
    fig.text(x0 / W, SUB_Y / H, "each track is a calibrated hypothesis; measure where they disagree",
             ha="left", va="baseline", fontsize=7, color=st.INK2)

    c, nr, nc, ga = 0.10, 8, 6, 0.04            # cell size (in), variants, tracks, gap before the anchor column
    mw = nc * c + ga + c                        # matrix width with the anchor column
    ybot = 0.72
    ytop = ybot + nr * c
    base = ytop + 0.04                          # baseline of the weight bars
    scale = 0.28                                # bar height (in) of weight 1
    row = 3                                     # the disputed variant
    yrow = ytop - (row + 0.5) * c
    M = np.array([[.20, .35, .30, .25, .15, .30], [.55, .70, .60, .65, .45, .60], [.30, .15, .25, .20, .35, .20],
                  [.10, .85, .20, .90, .15, .75], [.65, .50, .55, .60, .70, .55], [.40, .30, .45, .35, .30, .40],
                  [.80, .60, .70, .75, .85, .65], [.25, .45, .35, .40, .20, .35]])
    matched = [1, 2]
    M = np.column_stack([M, M[:, matched].mean(axis=1)])          # the anchor: mean of the matched tracks
    prior = np.r_[[0.05 / nc] * nc, 0.95]
    post = np.array([0.01, 0.07, 0.01, 0.60, 0.01, 0.20, 0.10])  # tracks 0-5, anchor; sums to 1
    lo, hi = np.array([0.95, 0.95, 0.94]), np.array([0.24, 0.24, 0.24])
    light = "#a3a3a0"

    def grey(v):
        return tuple(lo + (hi - lo) * v)

    def xcol(xl, j):
        return xl + j * c + (ga if j == nc else 0.0)

    def matrix(xl, mark=False):
        for i in range(nr):
            for j in range(nc + 1):
                ax.add_patch(Rectangle((xcol(xl, j), ytop - (i + 1) * c), c, c, lw=0.6, ec=st.SURFACE,
                                       fc=grey(M[i, j])))
        ax.add_patch(Rectangle((xl + matched[0] * c, ybot), len(matched) * c, nr * c, fc="none", ec=st.MATCHED,
                               lw=1.0, zorder=3))
        ax.add_patch(Rectangle((xcol(xl, nc), ybot), c, nr * c, fc="none", ec=st.MATCHED, lw=1.0, zorder=3))
        if mark:
            ax.add_patch(Rectangle((xl - 0.015, yrow - c / 2), mw + 0.03, c, fc="none", ec=st.TP, lw=1.1, zorder=4))

    def weights(xl, w, colors):
        ax.plot([xl, xl + mw], [base, base], color=st.AXIS, lw=0.5)
        for j in range(nc + 1):
            ax.add_patch(Rectangle((xcol(xl, j) + 0.15 * c, base), 0.7 * c, max(w[j] * scale, 0.012),
                                   fc=colors[j], lw=0))

    def column(xl, w, vals, edge, header, hcolor):
        for i, v in enumerate(vals):
            fc = st.SURFACE if v is None else (st.TP if v == "y" else grey(v))
            ax.add_patch(Rectangle((xl, ytop - (i + 1) * c), w, c, lw=0.6, fc=fc,
                                   ec="#d4d4d0" if v is None else st.SURFACE))
        if edge:
            ax.add_patch(Rectangle((xl, ybot), w, nr * c, fc="none", ec=edge, lw=1.1, zorder=3))
        ax.text(xl + w / 2, base + 0.035, header, ha="center", va="baseline", fontsize=8, color=hcolor)

    def label(xc, num, head, desc):
        ax.text(xc, 0.47, f"$\\mathbf{{{num}}}$  {head}", ha="center", va="baseline", fontsize=7.5)
        ax.text(xc, 0.325, desc, ha="center", va="baseline", fontsize=7, color=st.INK2)

    def arrow(p, q, color=st.INK, **kw):
        ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=7, lw=0.8, color=color, shrinkA=0,
                                     shrinkB=0, **kw))

    def bracket(xa, xb, text):
        ax.plot([xa, xa, xb, xb], [0.23, 0.19, 0.19, 0.23], color=st.AXIS, lw=0.6)
        ax.text((xa + xb) / 2, 0.145, text, ha="center", va="top", fontsize=7, family="DejaVu Sans Mono",
                color=st.INK2)

    x1, x2, xy, x3, xh = 3.18, 4.22, 5.21, 5.36, 6.45   # left edges: matrices, measured column, predictions
    ax.add_patch(FancyBboxPatch((4.12, 0.68), 2.04, 1.54, boxstyle="round,pad=0,rounding_size=0.06", fc="#fdf0e8",
                                ec="none", zorder=-5))
    prior_cols = [light] * nc + [st.MATCHED]

    # 1: prior from metadata: the anchor (mean of the matched tracks) holds most of the mass
    matrix(x1)
    weights(x1, prior, prior_cols)
    ax.text(x1 - 0.05, (ybot + ytop) / 2, "variants", rotation=90, ha="right", va="center", fontsize=7,
            color=st.INK2)
    ax.text(x1 - 0.05, base + 0.135, "weight", rotation=90, ha="right", va="center", fontsize=7, color=st.INK2)
    ax.text(x1 + nc * c / 2, ybot - 0.10, "tracks", ha="center", va="baseline", fontsize=7, color=st.INK2)
    ax.text(xcol(x1, nc) + c / 2, ybot - 0.10, "anchor", ha="center", va="baseline", fontsize=7, color=st.MATCHED)
    label(x1 + mw / 2, 1, "Prior", "from metadata")

    # 2: choose the variant on which the weighted hypotheses disagree most
    matrix(x2, mark=True)
    weights(x2, prior, prior_cols)
    label(x2 + mw / 2, 2, "Choose", "most disputed variant")

    # 3: measure it; the posterior moves to the hypotheses that predicted the measurements
    column(xy, c, [None] * row + ["y"] + [None] * (nr - row - 1), None, "$y$", st.TP)
    matrix(x3, mark=True)
    weights(x3, post, [light, st.TP, light, st.TP, light, st.TP, st.MATCHED])
    label((xy + x3 + mw) / 2, 3, "Measure", "update posterior")

    # 4: the posterior average over hypotheses, for every variant
    column(xh, 0.16, list(M @ post), st.TP, "$\\hat{y}$", st.INK)
    label(xh + 0.08, 4, "Predict", "model average")

    arrow((x1 + mw + 0.05, yrow), (x2 - 0.05, yrow))
    arrow((x2 + mw + 0.03, yrow), (xy - 0.03, yrow), st.TP)
    arrow((x3 + mw + 0.05, yrow), (xh - 0.05, yrow))
    arrow((x3 + mw / 2, base + 0.33), (x2 + mw / 2, base + 0.33), st.TP, connectionstyle="arc3,rad=0.22")
    ax.text((x2 + x3 + mw) / 2, base + 0.50, "repeat for $k$ variants (default 8)", ha="center", va="baseline",
            fontsize=7, color=st.INK)
    bracket(x1, x2 + mw, "trackpilot suggest")
    bracket(x3, xh + 0.16, "trackpilot predict")


def plot(table=TABLE, out="paper/figures/fig1_overview.pdf"):
    st.setup()
    fig = plt.figure(figsize=(W, H))
    problem(fig, table)
    schematic(fig)
    st.save(fig, out)


if __name__ == "__main__":
    if not extract() and not os.path.exists(TABLE):
        sys.exit(f"neither the local data nor {TABLE} is present: run this once on the machine with the data")
    plot()
