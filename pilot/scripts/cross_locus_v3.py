"""Cross-locus prior with the frozen method (trackpilot.core.V3): the procedure and rules of cross_locus.py (which
tested the base model), on the v3 development and test loci of docs/internal/v3_split.tsv. Post hoc.

For each cell type and scenario, every one of the 125 Siraj loci first gets its single-locus result (sequential pilot
panel on its pool, repeats 0-19) and its posterior after 8 labels. For a target locus i and repeat rep, m other loci
are drawn (default_rng([1, rep, i]).permutation, first m), their posteriors are averaged (q), and the target's prior
becomes (1 - lam) prior + lam q; the target then chooses its own panel and fits as usual, with only its own k labels.
lam is chosen on the development loci (m = 10, unprofiled, k = 8, the smallest lam within 0.002 of the best), then
m in {1, 3, 10, 30} is run on the test loci. X1 and X2 are the criteria of cross_locus.py, read descriptively.

usage (from the repository root, after v3_extra.py run siraj_dev, which caches the development loci):
  python pilot/scripts/cross_locus_v3.py single     # every locus, cell type and scenario
  python pilot/scripts/cross_locus_v3.py dev        # lam grid on the development loci
  python pilot/scripts/cross_locus_v3.py test       # chosen lam on the test loci
  python pilot/scripts/cross_locus_v3.py evaluate
Output: pilot/results/cross_locus_v3/, results/v3/cross_locus/{decision.txt, secondary.tsv, by_locus.tsv}
"""
import os

for _v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ.setdefault(_v, "1")

import argparse
import glob
import pickle
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import beta, wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import v3_paper as vp  # noqa: E402
from paper_data import ROOT, SIRAJ, load, rank_corr  # noqa: E402
from trackpilot import TrackPilot  # noqa: E402
from trackpilot.core import V3  # noqa: E402

SPLIT = pd.read_csv(vp.SPLIT, sep="\t")
SPLIT = SPLIT[SPLIT.dataset == "siraj"]
LOCI = sorted(SPLIT.unit)
DEV = set(SPLIT[SPLIT.set == "dev"].unit)
CELLS, SCENS = ["K562", "HEPG2"], ["all", "hide_exact", "hide_matched"]
LAMS, MS = [0.25, 0.5, 0.75, 0.9], [1, 3, 10, 30]
OUT = os.path.join(ROOT, "results", "cross_locus_v3")
REPORT = "results/v3/cross_locus"
REPS = range(20)


def data(locus, cell):
    element = f"{locus}.{cell}"
    for path in [os.path.join(ROOT, "results", "v3_paper", "cache", "siraj", f"{element}.pkl"),
                 os.path.join(ROOT, "results", "v3_extra", "cache", "siraj_dev", f"{element}.pkl")]:
        if os.path.exists(path):
            return pd.read_pickle(path)
    return load(element, SIRAJ["variants"], SIRAJ["pred_dir"])


def build(locus, cell, scen):
    X, y, matched, related = data(locus, cell)
    if scen == "all":
        return TrackPilot(X, matched, **V3), y
    if scen == "hide_exact":
        return TrackPilot(X, related, matched, **V3), y
    return TrackPilot(X, None, matched | related, **V3), y


def split(n, rep):
    pool = np.random.default_rng([0, rep]).choice(n, int(0.5 * n), replace=False)
    out = np.ones(n, bool)
    out[pool] = False
    return pool, out


def panel_result(tp, y, pool, out, ks=(4, 8)):
    order = tp.suggest(max(ks), y.index[pool], oracle=y)
    rho, w = {}, None
    for k in ks:
        fit = tp.fit(y.loc[order[:k]])
        rho[k] = rank_corr(fit.predict()[out], y[out])
        if k == 8:
            w = pd.Series(fit.weights, index=tp.hypotheses)
    return rho, w


def single_path(cell, scen, locus):
    return os.path.join(OUT, "single", f"{cell}_{scen}", f"{locus}.pkl")


def single_job(args):
    cell, scen, locus = args
    path = single_path(cell, scen, locus)
    if os.path.exists(path):
        return None
    tp, y = build(locus, cell, scen)
    rows, post = [], {}
    for rep in REPS:
        pool, out = split(len(y), rep)
        rho, post[rep] = panel_result(tp, y, pool, out)
        rows += [(locus, cell, scen, rep, "single", 0.0, 0, k, r) for k, r in rho.items()]
        rows.append((locus, cell, scen, rep, "default", 0.0, 0, 0, rank_corr(tp.prior_prediction()[out], y[out])))
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".tmp", "wb") as fh:
        pickle.dump((rows, post), fh)
    os.replace(path + ".tmp", path)


def pooled(tp, ws):
    return sum(w.reindex(tp.hypotheses, fill_value=0.0).to_numpy() for w in ws) / len(ws)


def cross_job(args):
    cell, scen, locus, stage, lam_grid, ms = args
    path = os.path.join(OUT, stage, f"{cell}_{scen}", f"{locus}.tsv.gz")
    if os.path.exists(path):
        return None
    i = LOCI.index(locus)
    others = [j for j in range(len(LOCI)) if j != i]
    post = {j: pickle.load(open(single_path(cell, scen, LOCI[j]), "rb"))[1] for j in others}
    tp, y = build(locus, cell, scen)
    base = np.exp(tp.log_prior)
    rows = []
    for rep in REPS:
        pool, out = split(len(y), rep)
        perm = np.random.default_rng([1, rep, i]).permutation(others)
        for m in ms:
            q = pooled(tp, [post[j][rep] for j in perm[:m]])
            for lam in lam_grid:
                p = (1 - lam) * base + lam * q
                tp.log_prior = np.log(p / p.sum())
                rho, _ = panel_result(tp, y, pool, out)
                rows += [(locus, cell, scen, rep, "cross", lam, m, k, r) for k, r in rho.items()]
    tp.log_prior = np.log(base)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    pd.DataFrame(rows, columns=COLS).to_csv(path + ".tmp", sep="\t", index=False, compression="gzip")
    os.replace(path + ".tmp", path)


COLS = ["locus", "cell", "scenario", "rep", "method", "lam", "m", "k", "rho"]


def read(stage):
    single = [pickle.load(open(f, "rb"))[0] for f in glob.glob(os.path.join(OUT, "single", "*", "*.pkl"))]
    d = [pd.DataFrame([r for rows in single for r in rows], columns=COLS)]
    d += [pd.read_csv(f, sep="\t") for f in glob.glob(os.path.join(OUT, stage, "*", "*.tsv.gz"))]
    return pd.concat(d, ignore_index=True)


def by_locus(d, method, k, scen, lam=None, m=None):
    q = d[(d.method == method) & (d.k == k) & (d.scenario == scen)]
    if lam is not None:
        q = q[(q.lam == lam) & (q.m == m)]
    return q.groupby(["locus", "cell"]).rho.mean().groupby("locus").mean()


def choose():
    d = read("dev")
    d = d[d.locus.isin(DEV)]
    single = by_locus(d, "single", 8, "hide_matched").mean()
    res = {lam: by_locus(d, "cross", 8, "hide_matched", lam, 10).mean() for lam in LAMS}
    best = max(res.values())
    lam = min(v for v, r in res.items() if r >= best - 0.002)
    lines = [f"lam {v}: unprofiled k=8 mean rho {r:.4f} (single-locus {single:.4f})" for v, r in res.items()]
    lines.append(f"chosen lam = {lam}")
    os.makedirs(REPORT, exist_ok=True)
    open(os.path.join(REPORT, "choice.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return lam


def evaluate():
    d = read("test")
    d = d[~d.locus.isin(DEV)]
    lam = float(open(os.path.join(REPORT, "choice.txt")).read().split("chosen lam = ")[1])
    rng = np.random.default_rng(0)
    lines = [f"cross-locus prior, frozen method (V3), lam = {lam} (chosen on the development loci), m = 10, "
             f"{d.locus.nunique()} test loci, repeats 0-{d.rep.max()}; post hoc, criteria of cross_locus.py"]
    D1 = by_locus(d, "cross", 8, "hide_matched", lam, 10) - by_locus(d, "single", 8, "hide_matched")
    p1 = wilcoxon(D1, alternative="greater").pvalue
    x1 = D1.mean() >= 0.02 and p1 < 0.05
    lines.append(f"X1 unprofiled k=8: cross - single = {D1.mean():+.4f} (>= 0.02?), {int((D1 > 0).sum())}/{len(D1)} > 0,"
                 f" one-sided Wilcoxon p = {p1:.3g} -> {'met' if x1 else 'not met'}")
    D2 = by_locus(d, "cross", 8, "all", lam, 10) - by_locus(d, "default", 0, "all")
    lb = np.quantile(rng.choice(D2.to_numpy(), (10000, len(D2)), replace=True).mean(1), 0.05)
    x, n = int((D2 < -0.05).sum()), len(D2)
    ub = beta.ppf(0.95, x + 1, n - x) if x < n else 1.0
    x2 = lb > -0.02 and ub <= 0.15
    lines.append(f"X2 profiled k=8: cross - matched = {D2.mean():+.4f}, bootstrap lower bound {lb:+.4f} (> -0.02?), "
                 f"harmed {x}/{n}, upper bound {ub:.3f} (<= 0.15?) -> {'met' if x2 else 'not met'}")
    sec = []
    for scen in SCENS:
        dflt = by_locus(d, "default", 0, scen)
        for k in [4, 8]:
            s_, c_ = by_locus(d, "single", k, scen), by_locus(d, "cross", k, scen, lam, 10)
            sec.append(dict(scenario=scen, k=k, m=10, default=dflt.mean(), single=s_.mean(), cross=c_.mean(),
                            cross_minus_single=(c_ - s_).mean(), positive=int((c_ - s_ > 0).sum()), loci=len(s_)))
        for m in MS:
            c_ = by_locus(d, "cross", 8, scen, lam, m)
            sec.append(dict(scenario=scen, k=8, m=m, cross=c_.mean(),
                            cross_minus_single=(c_ - by_locus(d, "single", 8, scen)).mean()))
    os.makedirs(REPORT, exist_ok=True)
    open(os.path.join(REPORT, "decision.txt"), "w").write("\n".join(lines) + "\n")
    pd.DataFrame(sec).round(5).to_csv(os.path.join(REPORT, "secondary.tsv"), sep="\t", index=False)
    pd.DataFrame({"unprofiled_cross_minus_single_k8": D1, "profiled_cross_minus_matched_k8": D2}).round(5).to_csv(
        os.path.join(REPORT, "by_locus.tsv"), sep="\t")
    print("\n".join(lines))
    print(pd.DataFrame(sec).round(4).to_string(index=False))


def run_pool(fn, tasks, jobs):
    t0 = time.time()
    with Pool(jobs) as pool:
        for i, _ in enumerate(pool.imap_unordered(fn, tasks, chunksize=1)):
            if (i + 1) % 50 == 0:
                print(f"  {i + 1}/{len(tasks)} {time.time() - t0:.0f}s", flush=True)
    print(f"{len(tasks)} tasks, {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["single", "dev", "test", "evaluate"])
    ap.add_argument("--jobs", type=int, default=24)
    a = ap.parse_args()
    if a.cmd == "single":
        run_pool(single_job, [(c, s, l) for c in CELLS for s in SCENS for l in LOCI], a.jobs)
    elif a.cmd == "dev":
        run_pool(cross_job, [(c, s, l, "dev", LAMS, [10]) for c in CELLS for s in SCENS for l in sorted(DEV)], a.jobs)
        choose()
    elif a.cmd == "test":
        lam = float(open(os.path.join(REPORT, "choice.txt")).read().split("chosen lam = ")[1])
        run_pool(cross_job, [(c, s, l, "test", [lam], MS) for c in CELLS for s in SCENS
                             for l in LOCI if l not in DEV], a.jobs)
    else:
        evaluate()
