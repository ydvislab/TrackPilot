"""Evaluation of the frozen TrackPilot (trackpilot.core.V3) for the paper, on held-out units only.

Held out from the development of the method (docs/internal/method_v3_zh.md, v3_split.tsv): the Siraj test half
(63 loci), the 17 Kircher test experiments (11 regions), the neuron test half (80 regions); never used in development:
the Kircher mouse-cell experiments (5 regions) and every Enformer prediction. The protocol is that of v3_eval.py
(pool = random half of the variants, seed [0, repeat]; Spearman correlation on the other half; repeats 0-19).

Methods, each scored at k = 1, 2, 3, 4, 6, 8, 12, 16 labels:
  pilot        TrackPilot panel, chosen one variant at a time, each label revealed after its choice
  oneround     TrackPilot panel fixed before any measurement (one round)
  random       random panel from the pool, TrackPilot fit
  topeffect    the pool variants with the largest predicted effect (default prediction), TrackPilot fit
  base         the base model (V3 without its three changes), its own sequential panel
  no_slope, no_asinh, no_resid   V3 with one change removed, own sequential panel
  ridge_random, lasso_random, ridge_pilot, lasso_pilot   few-label regression over all tracks (k = 8, 16)
  refit_random, refit_pilot      the default re-fitted to the panel by least squares (sign of the slope)
and, per scenario and repeat, the label-free default and the best single track chosen with all held-out labels.

usage (from the repository root):
  python pilot/scripts/v3_paper.py run <dataset> [--jobs N]     datasets: see DATASETS
Output: pilot/results/v3_paper/<dataset>.tsv.gz (dataset, element, unit, scenario, repeat, k, method, rho)
Each element is first written to pilot/results/v3_paper/parts/<dataset>/ as it finishes, so an interrupted run resumes
where it stopped; inputs are first read into pilot/results/v3_paper/cache/ by --load-jobs processes (reading the
prediction tables takes much memory), and the elements are then evaluated by --jobs processes, one thread each.
"""
import os

for _v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:   # one BLAS thread per worker process
    os.environ.setdefault(_v, "1")

import argparse
import glob
import re
import sys
import time
import warnings
from functools import partial
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tests"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
from paper_data import ROOT, load, rank_corr, scenarios, variants  # noqa: E402
from trackpilot.core import V3  # noqa: E402

KS = [1, 2, 3, 4, 6, 8, 12, 16]
REG_KS = [8, 16]
REPEATS = range(0, 20)
BASE = dict(slope_center=0.0, slope_sd=1.0, transform=None, residual_tau2=0.0)   # the base model (trackpilot.core.BASE)
ABLATIONS = {"base": BASE, "no_slope": {**V3, "slope_center": 0.0, "slope_sd": 1.0},
             "no_asinh": {**V3, "transform": None}, "no_resid": {**V3, "residual_tau2": 0.0}}
SPLIT = os.path.join(HERE, "..", "..", "docs", "internal", "v3_split.tsv")
AG = "ALL_FOLDS"
# name: (variants table, prediction directory, version, unit set, full method set)
DATASETS = {
    "siraj": ("data/siraj_ref/proxy_variants.tsv", "predictions/siraj_all", AG, "siraj", True),
    "kircher": ("data/variants_grch38.tsv", "predictions/alphagenome_all", AG, "kircher", True),
    "neuron": ("data/kosicki/proxy_variants_alphagenome.tsv", "predictions/kosicki_alphagenome", AG, "neuron", True),
    "mouse": ("data/kircher_mouse/proxy_variants_alphagenome.tsv", "predictions/alphagenome_all", AG, "mouse", False),
    "siraj_fold": ("data/siraj_ref/proxy_variants.tsv", "predictions/siraj_all", "FOLD", "siraj", False),
    "kircher_fold": ("data/variants_grch38.tsv", "predictions/alphagenome_all", "FOLD", "kircher", False),
    # all 63 test loci (docs/internal/enformer_siraj63_zh.md); the first analysis had the 20 of them among its 40 loci
    "siraj_enf": ("data/enformer/siraj63_ref_proxy_variants.tsv", "predictions/enformer_siraj", "ENFORMER", "siraj", False),
    # device cross-check: the same 63 loci, all scored on one device (20 of them rescored; enformer_siraj63_zh.md, 4)
    "siraj_enf_onedevice": ("data/enformer/siraj63_ref_proxy_variants.tsv", "predictions/enformer_siraj_onedevice",
                            "ENFORMER", "siraj", False),
    "kircher_enf": ("data/variants_grch38.tsv", "predictions/enformer_kircher", "ENFORMER", "kircher", False),
    "neuron_enf": ("data/kosicki/proxy_variants_enformer.tsv", "predictions/kosicki_enformer", "ENFORMER", "neuron", False),
    "mouse_enf": ("data/kircher_mouse/proxy_variants_enformer.tsv", "predictions/enformer_kircher_mouse", "ENFORMER", "mouse", False),
    # AlphaGenome 2 (docs/internal/ag2_generalisation_zh.md): observed tracks of the condition panel (primary) and
    # all its tracks, imputed ones included (secondary)
    "siraj_ag2": ("data/ag2/siraj_ref_proxy_variants.tsv", "predictions/siraj_ag2", "AG2", "siraj", False),
    "siraj_ag2_all": ("data/ag2/siraj_ref_proxy_variants.tsv", "predictions/siraj_ag2", "AG2_ALL", "siraj", False),
    # the other three datasets, each with its own panel (docs/internal/ag2_extension_zh.md)
    "kircher_ag2": ("data/variants_grch38.tsv", "predictions/kircher_ag2", "AG2", "kircher", False),
    "kircher_ag2_all": ("data/variants_grch38.tsv", "predictions/kircher_ag2", "AG2_ALL", "kircher", False),
    "mouse_ag2": ("data/kircher_mouse/proxy_variants_alphagenome.tsv", "predictions/mouse_ag2", "AG2", "mouse", False),
    "mouse_ag2_all": ("data/kircher_mouse/proxy_variants_alphagenome.tsv", "predictions/mouse_ag2", "AG2_ALL", "mouse", False),
    "neuron_ag2": ("data/ag2/neuron_proxy_variants.tsv", "predictions/neuron_ag2", "AG2", "neuron", False),
    "neuron_ag2_all": ("data/ag2/neuron_proxy_variants.tsv", "predictions/neuron_ag2", "AG2_ALL", "neuron", False),
    # descriptive comparison: the 334 parts scored before the API change put back (ag2_extension_zh.md, section 10)
    "neuron_ag2_mixed": ("data/ag2/neuron_proxy_variants.tsv", "predictions/neuron_ag2_mixed", "AG2", "neuron", False),
    "neuron_ag2_mixed_all": ("data/ag2/neuron_proxy_variants.tsv", "predictions/neuron_ag2_mixed", "AG2_ALL", "neuron",
                             False),
}
MOUSE = ["RET", "UC88", "TCF7L2", "ZFAND3", "ZRSh-13", "ZRSh-13h2"]


def region(element):
    """Kircher experiments in one genomic region share a unit (LDLR and LDLR.2, the SORT1 and TERT experiments, ...)."""
    return re.split(r"[.-]", element)[0]


def test_units(kind):
    s = pd.read_csv(SPLIT, sep="\t")
    if kind == "siraj40":
        loci = set(open(os.path.join(ROOT, "data", "enformer", "siraj_loci40.txt")).read().split())
        return set(s[(s.dataset == "siraj") & (s.set == "test")].unit) & loci
    if kind == "mouse":
        return set(MOUSE)
    return set(s[(s.dataset == kind) & (s.set == "test")].unit)


def elements(name):
    vpath, _, _, kind, _ = DATASETS[name]
    v = variants(vpath)
    keep = test_units(kind)
    e = v[v.pred_element.isin(keep)][["element", "pred_element"]].drop_duplicates()
    unit = e.element.map(region) if kind in ("kircher", "mouse") else e.pred_element
    return list(zip(e.element, unit))


def cached_load(name, element):
    path = os.path.join(ROOT, "results", "v3_paper", "cache", name, f"{element}.pkl")
    if os.path.exists(path):
        return pd.read_pickle(path)
    vpath, pdir, version, _, _ = DATASETS[name]
    if version == "FOLD":
        pe = variants(vpath).set_index("element").pred_element.get(element)
        pe = pe.iloc[0] if isinstance(pe, pd.Series) else pe
        f = glob.glob(os.path.join(ROOT, pdir, f"{pe}__FOLD_*.tsv.gz"))
        if len(f) != 1:
            raise FileNotFoundError(f"{element}: {len(f)} held-out-fold prediction files")
        version = os.path.basename(f[0]).split("__")[1][: -len(".tsv.gz")]
    res = load(element, vpath, pdir, version=version)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    pd.to_pickle(res, path)
    return res


def ridge(Z, y, panel):
    """Ridge over all tracks fitted on the panel, penalty by exact leave-one-out (as in proxy_select.py)."""
    Xs, ys = Z[panel], y[panel]
    xm, ym = Xs.mean(0), ys.mean()
    Xc, yc = Xs - xm, ys - ym
    K = Xc @ Xc.T
    best = None
    for lam in np.trace(K) / len(panel) * np.logspace(-3, 3, 13):
        Hm = K @ np.linalg.inv(K + lam * np.eye(len(panel)))
        loo = np.mean(((yc - Hm @ yc) / np.maximum(1 - np.diag(Hm) - 1 / len(panel), 1e-6)) ** 2)
        if best is None or loo < best[0]:
            best = (loo, lam)
    w = Xc.T @ np.linalg.solve(K + best[1] * np.eye(len(panel)), yc)
    return ym + (Z - xm) @ w


def lasso(Z, y, panel):
    """LASSO over all tracks, LassoCV with leave-one-out (as in proxy_select.py); an all-zero fit ranks nothing."""
    from sklearn.linear_model import LassoCV
    from sklearn.model_selection import LeaveOneOut
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = LassoCV(alphas=20, cv=LeaveOneOut(), max_iter=5000).fit(Z[panel], y[panel])
    return m.predict(Z)


def score(pred, y, test):
    p = np.asarray(pred, float)[test]
    return 0.0 if np.ptp(p) == 0 else rank_corr(p, y[test])


def refit(default, y, panel):
    """The default re-fitted by least squares on the panel: only the sign of the fitted slope changes the ranking."""
    if len(panel) < 2:
        return default
    d = default[panel]
    b = np.cov(d, y[panel], bias=True)[0, 1]
    return default * (np.sign(b) if b != 0 else 1.0)


def job(item, name):
    element, unit = item
    full = DATASETS[name][4]
    X, y, matched, related = cached_load(name, element)
    yv = y.to_numpy(float)
    n = len(y)
    rows = []
    tps = scenarios(X, matched, related, **V3)
    alts = {m: scenarios(X, matched, related, **o) for m, o in ABLATIONS.items()} if full else {}
    for scen, tp in tps.items():
        default = tp.prior_prediction().to_numpy()
        Zt = tp.Z[:, :len(tp.tracks)]
        Zraw = X.loc[:, tp.tracks].to_numpy(float)
        Zraw = Zraw / Zraw.std(0)                       # scaled tracks, as in proxy_select.py
        for rep in REPEATS:
            rng = np.random.default_rng([0, rep])
            pool = rng.choice(n, int(0.5 * n), replace=False)
            test = np.ones(n, bool)
            test[pool] = False
            ranks = pd.DataFrame(Zt[test]).rank().to_numpy()
            ry = pd.Series(yv[test]).rank().to_numpy()
            best = np.nanmax([np.corrcoef(ranks[:, t], ry)[0, 1] for t in range(ranks.shape[1])])
            rows += [(scen, rep, 0, "default", score(default, yv, test)), (scen, rep, 0, "best_track", best)]
            panels = {"pilot": tp.suggest(max(KS), y.index[pool], oracle=y),
                      "random": list(y.index[np.random.default_rng([1, rep]).permutation(pool)[:max(KS)]]),
                      "topeffect": list(y.index[pool[np.argsort(-np.abs(default[pool]), kind="stable")[:max(KS)]]])}
            if full:
                panels["oneround"] = tp.suggest(max(KS), y.index[pool])
            for method, order in panels.items():
                for k in KS:
                    rows.append((scen, rep, k, method, score(tp.fit(y.loc[order[:k]]).predict(), yv, test)))
            if full:
                for method, alt in alts.items():
                    if scen not in alt:
                        continue
                    order = alt[scen].suggest(max(KS), y.index[pool], oracle=y)
                    for k in KS:
                        rows.append((scen, rep, k, method, score(alt[scen].fit(y.loc[order[:k]]).predict(), yv, test)))
                for pname in ["random", "pilot"]:
                    pos = tp._rows(panels[pname])
                    for k in REG_KS:
                        p = pos[:k]
                        rows.append((scen, rep, k, f"ridge_{pname}", score(ridge(Zraw, yv, p), yv, test)))
                        rows.append((scen, rep, k, f"lasso_{pname}", score(lasso(Zraw, yv, p), yv, test)))
                    for k in KS:
                        rows.append((scen, rep, k, f"refit_{pname}", score(refit(default, yv, pos[:k]), yv, test)))
    return [(name, element, unit) + r for r in rows]


COLUMNS = ["dataset", "element", "unit", "scenario", "repeat", "k", "method", "rho"]


def part_path(name, element):
    return os.path.join(ROOT, "results", "v3_paper", "parts", name, f"{element}.tsv.gz")


def load_only(item, name):
    try:
        cached_load(name, item[0])
    except Exception as e:  # noqa: BLE001  (reported by run)
        return f"{item[0]}: {e!r}"


def job_saved(item, name):
    path = part_path(name, item[0])
    if os.path.exists(path):
        return None
    try:
        d = pd.DataFrame(job(item, name), columns=COLUMNS)
    except Exception as e:  # noqa: BLE001  (reported by run)
        return f"{item[0]}: {e!r}"
    os.makedirs(os.path.dirname(path), exist_ok=True)
    d.to_csv(path + ".tmp", sep="\t", index=False, compression="gzip")
    os.replace(path + ".tmp", path)


def run(a):
    items = elements(a.dataset)
    out_dir = os.path.join(ROOT, "results", "v3_paper")
    os.makedirs(out_dir, exist_ok=True)
    t0 = time.time()
    todo = [it for it in items if not os.path.exists(part_path(a.dataset, it[0]))]
    unread = [it for it in todo if not os.path.exists(os.path.join(out_dir, "cache", a.dataset, f"{it[0]}.pkl"))]
    errors = []
    if unread:
        with Pool(min(a.load_jobs, len(unread))) as pool:
            errors += [e for e in pool.map(partial(load_only, name=a.dataset), unread, chunksize=1) if e]
    if todo:
        with Pool(min(a.jobs, len(todo))) as pool:
            for e in pool.imap_unordered(partial(job_saved, name=a.dataset), todo, chunksize=1):
                if e:
                    errors.append(e)
                    print("FAILED", e, flush=True)
    missing = [it[0] for it in items if not os.path.exists(part_path(a.dataset, it[0]))]
    if missing:
        print(f"{a.dataset}: {len(missing)} of {len(items)} elements missing; errors: {errors[:3]}", flush=True)
        raise SystemExit(1)
    d = pd.concat([pd.read_csv(part_path(a.dataset, it[0]), sep="\t") for it in items], ignore_index=True)
    d.to_csv(os.path.join(out_dir, f"{a.dataset}.tsv.gz"), sep="\t", index=False)
    print(f"{a.dataset}: {len(items)} elements, {d.unit.nunique()} units, {len(d)} rows, {time.time() - t0:.0f}s",
          flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run"])
    ap.add_argument("dataset", choices=list(DATASETS))
    ap.add_argument("--jobs", type=int, default=24)
    ap.add_argument("--load-jobs", type=int, default=6)
    run(ap.parse_args())
