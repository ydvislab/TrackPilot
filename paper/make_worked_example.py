"""Figure 2, worked example: IRF4 enhancer in SK-MEL-28 (Kircher test set), unprofiled scenario, repeat 0, AlphaGenome.
(a) measured effects along the element with the pilot panel; (b) posterior over track families after 0, 4 and 8
measurements; (c) held-out variants, measured against predicted. Run from the repository root (package installed):
    python paper/make_worked_example.py      -> paper/figures/fig_worked_example.pdf
The run is first written to pilot/results/figdata/ (local only: it holds measured effects, which are not
redistributed); the plot is drawn from those tables.
"""
import os
import re
import sys
import textwrap

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter, MaxNLocator
from matplotlib.transforms import blended_transform_factory

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as st  # noqa: E402
from trackpilot.core import SIGNAL_P  # noqa: E402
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
    # accuracy on the variants outside the pool after k = 0..8 measurements (k = 0: the label-free default, which
    # here is the all-track mean), and the mean of the hidden proxy tracks on the same variants (tracks scaled to unit
    # standard deviation, as in Fig. 1): what the matched tracks would have given had they existed
    curve = pd.Series({k: rank_corr((default if k == 0 else tp.fit(y.loc[panel[:k]]).predict())[out], y[out])
                       for k in range(len(panel) + 1)}, name="rho")
    curve.index.name = "k"
    Z = X / X.std(ddof=0)
    stats["rho_proxy"] = rank_corr(Z.loc[:, np.asarray(matched)].mean(axis=1).to_numpy()[out], y.to_numpy()[out])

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
    curve.round(5).to_csv(os.path.join(out_dir, "fig3_curve.tsv"), sep="\t")
    print(f"{E}: rho TrackPilot {stats['rho_tp']:.3f}, all-track mean {stats['rho_default']:.3f}, "
          f"check P {stats['p_check']:.3f}, hidden proxy mean {stats['rho_proxy']:.3f} -> {out_dir}")
    print("accuracy after k measurements:", curve.round(3).to_dict())


def place_numbers(ax, xy, r=7.0, size=8):
    """Number the panel points 1..k next to their markers. Each label goes to the free side among 8 candidate
    directions (farthest from the other markers and the labels already placed), and only to a side where the whole
    label stays inside the plotting frame (so never on the tick labels); text extents are taken into account."""
    fig = ax.figure
    fig.canvas.draw()
    px = fig.dpi / 72                                # pixels per point
    pts = ax.transData.transform(xy)
    frame = ax.get_window_extent()
    half = 0.5 * size * px                           # half the label height (a digit is about as wide as high/1.5)
    placed = list(pts)
    dirs = [np.array((np.cos(a), np.sin(a))) for a in np.deg2rad([45, 135, -45, -135, 0, 180, 90, -90])]

    def inside(c):
        return (frame.x0 + half <= c[0] <= frame.x1 - half) and (frame.y0 + half <= c[1] <= frame.y1 - half)

    def clearance(c, p):
        return min((np.hypot(*(c - q)) for q in placed if not np.allclose(q, p)), default=np.inf)

    for i, p in enumerate(pts):
        cands = [p + d * r * px for d in dirs]
        ok = [c for c in cands if inside(c)] or cands
        best = max(ok, key=lambda c: clearance(c, p))
        off = (best - p) / px
        ax.annotate(str(i + 1), xy[i], xytext=off, textcoords="offset points", ha="center", va="center_baseline",
                    fontsize=size, fontweight="bold", color=st.INK)
        placed.append(best)


W_FIG, H_FIG = st.TEXT_W, 2.22     # inches
MINUS = "−"


def axes_in(fig, x, y, w, h):
    return fig.add_axes([x / W_FIG, y / H_FIG, w / W_FIG, h / H_FIG])


def wrap(label, width=22):
    return textwrap.fill(label, width)


def shared_output(labels):
    """The output name that every family label carries (before its '(+n)'), if they all share one, else None."""
    core = [re.sub(r" \(\+\d+\)$", "", t) for t in labels]
    return next((o for o in OUTPUT_NAME.values() if all(c.endswith(" " + o) for c in core)), None)


def families(b, W):
    """Panel (b): the weight of each leading family relative to its prior weight (the prior is the same for every
    family), after 4 (light) and 8 (dark) measurements, as grouped horizontal bars on a linear axis; the value of the
    bar at its end. The colours are named in a legend above the panel (plot()). An output shared by all labels
    is left out of them and returned, for the panel title."""
    w0 = float(W.w0.iloc[0])
    assert np.allclose(W.w0, w0, rtol=1e-6), "the family prior is expected to be uniform over families"
    f4, f8 = (W.w4 / w0).to_numpy(), (W.w8 / w0).to_numpy()
    rows = np.arange(len(W))
    h = 0.38
    xmax = 1.25 * max(f4.max(), f8.max())       # weights need not rise monotonically
    b.barh(rows - h / 2, f4, height=h, color=st.K_RAMP[0], lw=0, zorder=2)
    b.barh(rows + h / 2, f8, height=h, color=st.TP, lw=0, zorder=2)
    times = lambda v: f"{v:.1f}×" if v < 10 else f"{v:.0f}×"           # two significant digits
    for i in rows:
        for f, dy in ((f4, -h / 2), (f8, h / 2)):
            b.text(f[i] + 0.02 * xmax, i + dy, times(f[i]), ha="left", va="center_baseline", fontsize=8)
    b.set_xlim(0, xmax)
    b.set_ylim(len(W) - 0.45, -0.55)
    b.set_yticks(rows)
    out = shared_output(W.label)
    labels = [re.sub(rf" {out}(?= \(\+\d+\)$|$)", "", t) for t in W.label] if out else list(W.label)
    b.set_yticklabels([wrap(t) for t in labels], fontsize=8, linespacing=1.0)
    b.tick_params(axis="y", length=0, pad=3)
    b.spines["left"].set_visible(False)
    b.xaxis.set_major_locator(MaxNLocator(3, integer=True))
    b.grid(axis="x", color=st.GRID, lw=0.5, zorder=0)
    b.set_xlabel("Posterior / prior weight", fontsize=8)
    return out


def dodge(ys, gap):
    """Label heights near ys (in the given order) at least gap apart, overlapping neighbours moved apart symmetrically."""
    order = np.argsort(ys)
    out = np.asarray(ys, float)[order]
    for _ in range(100):
        d = np.diff(out)
        if (d >= gap - 1e-9).all():
            break
        a = int(np.argmin(d))
        mid = (out[a] + out[a + 1]) / 2
        out[a], out[a + 1] = mid - gap / 2, mid + gap / 2
    res = np.empty_like(out)
    res[order] = out
    return res


def legend_row(fig, x, y, handles, labels, handlelength=1.0):
    """A one-row legend without frame, its left edge at x and its centre at y (inches)."""
    fig.legend(handles, labels, loc="center left", bbox_to_anchor=(x / W_FIG, y / H_FIG), ncol=len(handles),
               frameon=False, fontsize=8, handlelength=handlelength, handleheight=0.7, handletextpad=0.4, columnspacing=1.2,
               borderaxespad=0, borderpad=0)


def plot(fig_dir=FIGDATA, out="paper/figures/fig_worked_example.pdf"):
    """(a) every substitution along the element, the pilot panel numbered in order of choice; (b) the weight of the
    four leading track families, as times their prior weight, after 4 and 8 measurements; (c) accuracy on the variants
    outside the pool after k = 0..8 measurements, against the label-free default (k = 0) and the hidden proxy tracks.
    All text at 8 pt; points drawn as vectors."""
    st.setup()
    v = pd.read_csv(os.path.join(fig_dir, "fig3_variants.tsv"), sep="\t", index_col=0)
    W = pd.read_csv(os.path.join(fig_dir, "fig3_families.tsv"), sep="\t", index_col=0)
    s = pd.read_csv(os.path.join(fig_dir, "fig3_stats.tsv"), sep="\t", header=None, index_col=0)[1]
    cur = pd.read_csv(os.path.join(fig_dir, "fig3_curve.tsv"), sep="\t", index_col=0).rho
    panel = v[v.panel > 0].sort_values("panel")
    fig = plt.figure(figsize=(W_FIG, H_FIG))
    yb, hp, ty = 0.40, 1.38, H_FIG - 0.13       # plot bottom and height, title baseline (in)

    # (a) measured effects along the element; the pilot panel numbered in order of choice
    a = axes_in(fig, 0.50, yb, 1.80, hp)
    a.axhline(0, color=st.AXIS, lw=0.5, zorder=1)
    a.scatter(v.pos, v.measured, s=3, c=st.NEUTRAL, lw=0, zorder=2)
    a.scatter(panel.pos, panel.measured, s=22, c=st.TP, lw=0.6, edgecolor=st.SURFACE, zorder=3)
    a.set_xlabel("Position in the element (bp)", fontsize=8)
    a.set_ylabel("Measured effect (log$_2$)", fontsize=8)
    st.panel_title(fig, 0.06, ty, "a", "Pilot panel, in order of choice")

    # (b) the four leading families: weight relative to the prior, after 4 and 8 measurements
    b = axes_in(fig, 3.62, yb, 1.00, hp)
    shared = families(b, W)
    st.panel_title(fig, 2.46, ty, "b", f"Leading track families ({shared})" if shared else "Leading track families")

    # (c) accuracy on the variants outside the pool as measurements accrue; dashed: the label-free default (= k = 0)
    # and the mean of the hidden proxy tracks (the blue of Fig. 1), named by callouts 1 and 2 as in Fig. 1a
    c = axes_in(fig, 5.50, yb, 1.20, hp)
    assert np.isclose(cur.iloc[0], s.rho_default, atol=1e-4) and np.isclose(cur.iloc[-1], s.rho_tp, atol=1e-4)
    dash = (0, (3, 1.8))
    c.axhline(s.rho_default, color=st.DEFAULT, lw=0.9, ls=dash, zorder=2)
    c.axhline(s.rho_proxy, color=st.MATCHED, lw=0.9, ls=dash, zorder=2)
    c.plot(cur.index, cur.values, color=st.TP, lw=1.6, marker="o", ms=3.6, mec=st.SURFACE, mew=0.5, zorder=4)
    lo = min(cur.min(), s.rho_default, s.rho_proxy)
    hi = max(cur.max(), s.rho_default, s.rho_proxy)
    c.set_ylim(lo - 0.10, hi + 0.10)
    c.set_xlim(-0.4, cur.index[-1] + 0.4)
    refs = (s.rho_default, s.rho_proxy)
    T = c.transData.transform
    xs = np.linspace(cur.index[0], cur.index[-1], 400)
    line = T(np.c_[xs, np.interp(xs, cur.index, cur.values)])
    xb = max(np.arange(0.5, cur.index[-1], 0.25),
             key=lambda x: min(np.hypot(*(line - T((x, r))).T).min() for r in refs))
    for n, r in enumerate(refs, 1):
        st.badge(c, xb, r, n, open=True)
    # the values compared in the text, right of the plot at the height of the curve's end and of each reference
    # (in the colour of its line; the curve's in ink), moved apart only as far as needed to stay legible
    unit = (T((0, 1)) - T((0, 0)))[1] * 72 / fig.dpi                      # points per unit of rho
    vals = [(s.rho_proxy, st.MATCHED), (cur.iloc[-1], st.INK), (s.rho_default, st.DEFAULT)]
    ys = dodge([v for v, _ in vals], 8.6 / unit)
    side = blended_transform_factory(c.transAxes, c.transData)
    for (v, col), yv in zip(vals, ys):
        c.text(1.0, yv, f" {v:.2f}", transform=side, ha="left", va="center_baseline", fontsize=8, color=col)
    c.set_xticks(range(0, int(cur.index[-1]) + 1, 2))
    c.set_xlabel("Measured variants $k$", fontsize=8)
    c.set_ylabel("Spearman $\\rho$", fontsize=8)
    st.ygrid(c)
    st.panel_title(fig, 5.10, ty, "c", "Accuracy on held-out variants")

    for ax in (a, c):
        ax.xaxis.set_major_formatter(FuncFormatter(lambda t, _: f"{t:g}".replace("-", MINUS)))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda t, _: f"{t:g}".replace("-", MINUS)))
    for ax in (a, b, c):
        ax.tick_params(labelsize=8)
    # legends: one row under each panel title, at 8 pt
    ly = yb + hp + 0.17
    legend_row(fig, 0.06, ly, [Line2D([], [], ls="", marker="o", ms=3.2, mfc=st.NEUTRAL, mec="none"),
                               Line2D([], [], ls="", marker="o", ms=5.2, mfc=st.TP, mec=st.SURFACE, mew=0.6)],
               ["all substitutions", "pilot panel"])
    legend_row(fig, 2.46, ly, [Patch(fc=st.K_RAMP[0], lw=0), Patch(fc=st.TP, lw=0)],
               ["after 4 measurements", "after 8"])
    legend_row(fig, 5.10, ly, [Line2D([], [], color=st.TP, lw=1.6, marker="o", ms=3.6, mec=st.SURFACE, mew=0.5)],
               ["TrackPilot"], handlelength=2.0)       # long enough not to read as dashed
    place_numbers(a, panel[["pos", "measured"]].to_numpy(float))
    st.save(fig, out)
    print(f"top families at k = 8: {W.w8.round(3).tolist()} (sum {W.w8.sum():.3f}, at k = 4 {W.w4.sum():.3f}); "
          f"{round(1 / W.w0.iloc[0])} families, prior {W.w0.iloc[0]:.4f} each; "
          f"rho TrackPilot {s.rho_tp:.3f}, all-track mean {s.rho_default:.3f}, hidden proxy mean {s.rho_proxy:.3f}, "
          f"check P {s.p_check:.3f} "
          f"({'kept the prediction' if s.p_check <= SIGNAL_P else 'FELL BACK to the default: revise the caption'})")


if __name__ == "__main__":
    extract()
    plot()
