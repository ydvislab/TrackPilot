"""Figure 1: (a) the problem, on one element: the per-track Spearman correlation with the assay (IRF4 enhancer,
SK-MEL-28, Kircher et al., every label used); (b) TrackPilot as a schematic (no data).
Run from the repository root:
    python paper/make_fig1.py
With the local data present (pilot/data, pilot/predictions) it first writes the per-track correlations to
results/a1/figdata/fig1_irf4_track_rho.tsv (derived statistics only); panel (a) is drawn from that table, so the
figure can be redrawn without the data. Writes paper/figures/fig1_overview.pdf at the text width and, with
python-pptx installed, paper/figures/fig1_overview.pptx: panel (b) as editable PowerPoint shapes drawn from the same
shape list (schematic.py), panel (a) as a picture.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as st  # noqa: E402
import schematic as sc  # noqa: E402
from figstyle import plt  # noqa: E402

E = "IRF4"
TABLE = "results/a1/figdata/fig1_irf4_track_rho.tsv"
W, H = st.TEXT_W, 2.78   # inches (the taller panel b carries both ways of running the panel)
TITLE_Y = 2.66            # baseline of the panel titles, inches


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
    """Panel (a), from the per-track table only: every dot is one track, rows by output type. Numbered callouts:
    1 tracks with rho < 0, 2 the all-track mean, 3 the proxy mean (defined in the caption)."""
    t = pd.read_csv(table, sep="\t", keep_default_na=False)
    tr, mn = t[t.kind == "track"].copy(), t[t.kind == "mean"].set_index("name").rho.astype(float)
    tr["rho"] = tr.rho.astype(float)
    tr["proxy"] = tr.proxy.astype(int).astype(bool)
    tr["output_type"] = tr.output_type.replace({"DNASE": "DNase", "": "track"})
    rho, proxy = tr.rho.to_numpy(), tr.proxy.to_numpy()
    neg = np.mean(rho < 0)
    print(f"{len(rho)} tracks, negative {neg:.1%} ({(rho < 0).sum()}), proxy tracks {proxy.sum()} "
          f"({rho[proxy].min():+.2f} to {rho[proxy].max():+.2f}); all-track mean {mn['all-track mean']:+.3f}; "
          f"proxy mean {mn['proxy mean']:+.3f}")
    print(tr.groupby("output_type").rho.agg(["size", "median", "min", "max"]).round(3).to_string())

    rows = tr.groupby("output_type").rho.median().sort_values(ascending=False).index.tolist()
    ax = axes_in(fig, 0.50, 0.40, 2.16, 2.08)
    rng = np.random.default_rng(0)    # vertical jitter within a row only; x is each track's value
    for r, otype in enumerate(rows):
        g = tr[tr.output_type == otype]
        yj = r + rng.uniform(-0.33, 0.33, len(g))
        col = np.where(g.rho < 0, st.NEG, "#8a8a87")
        sel = ~g.proxy.to_numpy()
        ax.scatter(g.rho[sel], yj[sel], s=6, c=col[sel], lw=0.25, edgecolor=st.SURFACE)
        ax.scatter(g.rho[~sel], yj[~sel], s=20, c=st.MATCHED, lw=0.6, edgecolor=st.SURFACE, zorder=4)
    top, bot = -1.0, len(rows) - 0.5
    ax.set_ylim(bot, top)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows, fontsize=8)
    ax.tick_params(axis="y", length=0, pad=3)
    ax.spines["left"].set_visible(False)
    for gx in [-0.4, -0.2, 0.2, 0.4, 0.6, 0.8]:    # grid kept below the callouts
        ax.plot([gx, gx], [bot, -0.45], color=st.GRID, lw=0.5, zorder=0)
    ax.plot([0, 0], [bot, -0.45], color=st.INK, lw=0.6, zorder=0)
    yb = -0.74                                       # callout row
    for n, name, color in [(2, "all-track mean", st.DEFAULT), (3, "proxy mean", st.MATCHED)]:
        x = mn[name]
        ax.plot([x, x], [bot, -0.55], color=color, lw=1.0, ls=(0, (3, 1.8)), zorder=1)
        st.badge(ax, x, yb, n, open=True)
    ax.plot([-0.45, -0.45, -0.02, -0.02], [-0.44, -0.52, -0.52, -0.44], color=st.INK, lw=0.6)
    st.badge(ax, -0.235, yb, 1, open=True)
    ax.set_xlim(-0.52, 0.85)
    ax.set_xticks([-0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8])
    ax.set_xticklabels(["−0.4", "−0.2", "0", "0.2", "0.4", "0.6", "0.8"], fontsize=8)
    ax.set_xlabel("Spearman $\\rho$ with the measured effects", fontsize=8)
    st.panel_title(fig, 0.06, TITLE_Y, "a", f"{len(rho):,} tracks disagree on one element")


def schematic_shapes():
    """Panel (b) as a list of shapes (schematic.py): one prediction matrix (variants x hypotheses) through the four
    numbered steps; bars above the matrix are the hypothesis weights (heights schematic). No data."""
    x0 = 2.98
    c, nr, nc, ga = 0.105, 8, 6, 0.04           # cell size (in), variants, tracks, gap before the anchor column
    mw = nc * c + ga + c                        # matrix width with the anchor column
    ybot = 0.68
    ytop = ybot + nr * c
    base = ytop + 0.04                          # baseline of the weight bars
    row = 3                                     # the disputed variant
    yrow = ytop - (row + 0.5) * c
    M = np.array([[.20, .35, .30, .25, .15, .30], [.55, .70, .60, .65, .45, .60], [.30, .15, .25, .20, .35, .20],
                  [.10, .85, .20, .90, .15, .75], [.65, .50, .55, .60, .70, .55], [.40, .30, .45, .35, .30, .40],
                  [.80, .60, .70, .75, .85, .65], [.25, .45, .35, .40, .20, .35]])
    matched = [1, 2]
    M = np.column_stack([M, M[:, matched].mean(axis=1)])          # the anchor: mean of the matched tracks
    # bar heights (in), schematic: the anchor first holds most weight; after measurements it moves to the
    # tracks that predicted them (orange). Every bar stays visible.
    h_prior = np.r_[[0.05] * nc, 0.29]
    h_post = np.array([0.03, 0.08, 0.03, 0.27, 0.03, 0.15, 0.06])
    lo, hi = np.array([0.95, 0.95, 0.94]), np.array([0.24, 0.24, 0.24])
    grey_bar = "#8a8a87"
    S = []

    def grey(v):
        return "#%02x%02x%02x" % tuple(int(round(255 * u)) for u in lo + (hi - lo) * v)

    def xcol(xl, j):
        return xl + j * c + (ga if j == nc else 0.0)

    def matrix(xl, g, mark=False):
        for i in range(nr):
            for j in range(nc + 1):
                S.append(sc.rect(xcol(xl, j), ytop - (i + 1) * c, c, c, fill=grey(M[i, j]), edge=st.SURFACE, lw=0.6,
                                 group=g))
        S.append(sc.rect(xl + matched[0] * c, ybot, len(matched) * c, nr * c, edge=st.MATCHED, lw=1.1, z=3, group=g))
        S.append(sc.rect(xcol(xl, nc), ybot, c, nr * c, edge=st.MATCHED, lw=1.1, z=3, group=g))
        if mark:
            S.append(sc.rect(xl - 0.015, yrow - c / 2, mw + 0.03, c, edge=st.TP, lw=1.2, z=4, group=g))

    def weights(xl, h, colors, g):
        S.append(sc.line([xl - 0.01, xl + mw + 0.01], [base, base], st.INK, 0.6, z=2, group=g))
        for j in range(nc + 1):
            S.append(sc.rect(xcol(xl, j) + 0.12 * c, base, 0.76 * c, h[j], fill=colors[j], z=1, group=g))

    def column(xl, w, vals, edge, header, hcolor, g):
        for i, v in enumerate(vals):
            fill = st.SURFACE if v is None else (st.TP if v == "y" else grey(v))
            S.append(sc.rect(xl, ytop - (i + 1) * c, w, c, fill=fill, edge="#c8c8c4" if v is None else st.SURFACE,
                             lw=0.6, group=g))
        if edge:
            S.append(sc.rect(xl, ybot, w, nr * c, edge=edge, lw=1.2, z=3, group=g))
        S.append(sc.text(xl + w / 2, base + 0.04, [(header, True)], ha="center", color=hcolor, z=6, group=g))

    def step(xc, n, head, g):
        """Numbered step: black badge and name, centred at xc."""
        xb = xc - (0.20 + sc.text_width([(head, False)])) / 2
        S.append(sc.badge(xb + 0.075, 0.385, n, z=7, group=g))
        S.append(sc.text(xb + 0.20, 0.347, head, z=6, group=g))

    def command(xa, xb, name):
        S.append(sc.line([xa, xa, xb, xb], [0.25, 0.21, 0.21, 0.25], st.INK2, 0.6, group="commands"))
        tw = sc.text_width([(name, False)])
        S.append(sc.rect((xa + xb - tw) / 2 - 0.05, 0.015, tw + 0.10, 0.17, fill="#efefec", radius=0.06, z=1,
                         group="commands"))
        S.append(sc.text((xa + xb) / 2, 0.063, name, ha="center", z=6, group="commands"))

    x1, x2, xy, x3, xh = 3.16, 4.29, 5.29, 5.44, 6.57   # left edges: matrices, measured column, predictions
    S.append(sc.text(x0, TITLE_Y, "(b)", bold=True, z=6, group="title"))
    S.append(sc.text(x0 + 0.22, TITLE_Y, "TrackPilot", z=6, group="title"))
    S.append(sc.rect(4.20, 0.63, 2.06, 1.89, fill="#fdf0e8", radius=0.06, z=-5))
    prior_cols = [grey_bar] * nc + [st.MATCHED]

    # 1: prior from metadata
    matrix(x1, "1 prior")
    weights(x1, h_prior, prior_cols, "1 prior")
    S.append(sc.text(x1 - 0.105, (ybot + ytop) / 2, "variants", rot=90, ha="center", z=6, group="1 prior"))
    S.append(sc.text(x1 + nc * c / 2, ybot - 0.12, "tracks", ha="center", z=6, group="1 prior"))
    S.append(sc.text(x1 + nc * c / 2, base + 0.10, "weights", ha="center", z=6, group="1 prior"))
    step(x1 + mw / 2, 1, "Prior", "1 prior")

    # 2: choose the variant on which the weighted hypotheses disagree most
    matrix(x2, "2 choose", mark=True)
    weights(x2, h_prior, prior_cols, "2 choose")
    step(x2 + mw / 2, 2, "Choose", "2 choose")

    # 3: measure it; the weights move to the hypotheses that predicted the measurements
    column(xy, c, [None] * row + ["y"] + [None] * (nr - row - 1), None, "y", st.TP, "3 measure")
    matrix(x3, "3 measure", mark=True)
    weights(x3, h_post, [grey_bar, st.TP, grey_bar, st.TP, grey_bar, st.TP, st.MATCHED], "3 measure")
    step((xy + x3 + mw) / 2, 3, "Measure", "3 measure")

    # 4: the posterior average over hypotheses, for every variant
    w = h_post / h_post.sum()
    column(xh, 0.17, list(M @ w), st.TP, "ŷ", st.INK, "4 predict")
    step(xh + 0.085, 4, "Predict", "4 predict")

    S.append(sc.arrow((x1 + mw + 0.05, yrow), (x2 - 0.05, yrow), z=5, group="flow"))
    S.append(sc.arrow((x2 + mw + 0.03, yrow), (xy - 0.03, yrow), st.TP, z=5, group="flow"))
    S.append(sc.arrow((x3 + mw + 0.05, yrow), (xh - 0.05, yrow), z=5, group="flow"))
    # the two ways of ordering the measurements, told apart by what each loop encloses: the dashed loop turns
    # inside step 2, so all k variants are chosen before anything is measured; the solid one passes through
    # step 3, so each choice follows the measurement of the one before it
    S.append(sc.arrow((x2 + mw - 0.02, base + 0.33), (x2 + 0.02, base + 0.33), st.TP, rad=0.40, dash=True, z=5,
                      group="one round"))
    S.append(sc.text(x2 + mw / 2, base + 0.55, "one round", ha="center", z=6, group="one round"))
    S.append(sc.arrow((x3 + mw / 2, base + 0.70), (x2 + mw / 2, base + 0.70), st.TP, rad=0.18, z=5,
                      group="sequential"))
    S.append(sc.text((x2 + x3 + mw) / 2, base + 0.86, [("k", True), (" rounds", False)], ha="center", z=6,
                     group="sequential"))
    command(x1, x2 + mw, "trackpilot suggest")
    command(x3, xh + 0.17, "trackpilot predict")
    return S


def schematic(fig):
    """Panel (b), drawn with matplotlib from schematic_shapes()."""
    x = 2.98 - 0.2
    ax = axes_in(fig, x, 0, W - x, H)          # data coordinates = figure inches
    ax.set_xlim(x, W)
    ax.set_ylim(0, H)
    ax.axis("off")
    ax.patch.set_visible(False)
    sc.draw_mpl(ax, schematic_shapes())


def write_pptx(table=TABLE, out="paper/figures/fig1_overview.pptx"):
    """Editable PowerPoint version: panel (b) as native shapes, panel (a) (data) as a 600 dpi picture."""
    import tempfile
    from PIL import Image
    fig = plt.figure(figsize=(W, H))
    problem(fig, table)
    with tempfile.TemporaryDirectory() as d:
        full = os.path.join(d, "a.png")
        fig.savefig(full, dpi=600)
        plt.close(fig)
        wa = 2.90                               # panel (a) occupies x < 2.90 in
        crop = os.path.join(d, "a_crop.png")
        Image.open(full).crop((0, 0, int(wa * 600), int(H * 600))).save(crop, dpi=(600, 600))
        sc.to_pptx(schematic_shapes(), out, (W, H), pictures=[(crop, 0, H, wa)])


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
    try:
        import pptx  # noqa: F401
    except ImportError:
        print("python-pptx not installed: skipped the editable fig1_overview.pptx")
    else:
        write_pptx()
