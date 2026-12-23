"""How much of the gain survives when the measurements the method receives carry their own error?

In the paper's evaluation the panel's measurements and the evaluation labels come from one saturation
experiment, so the method is handed the published value of every variant it orders. A laboratory that orders
eight variants measures them anew, and those measurements carry an error of their own. Here the value the
method receives for a variant it measures is redrawn from N(y, (c*se)^2), with the standard error reported for
that variant; the evaluation labels are untouched. Three panels are compared at every level: the sequential
one, where the redrawn values also steer which variant is measured next, as they would in a laboratory; the
one-round one, fixed before any measurement, so the error reaches only the weighting step and the panel is
the same at every level; and a random one of the same size.

c = 0 is the paper's analysis and reproduces it row for row (checked in paper/v3_noise_results.py); c = 0.5, 1
and 2 stand for a repeat experiment that is twice as precise as, as precise as, and half as precise as the
published one. One draw per element and repeat, shared by the three scenarios and by every k: the laboratory
measures once.

Post hoc and descriptive. The method (trackpilot.core.V3), the units, the pools (seed [0, repeat]) and the
held-out variants are those of v3_paper.py, so every row pairs with one of its rows.

Siraj only: it is the one dataset here whose variant table reports a per-variant standard error (median 0.179,
about 0.39 of the spread of effects within an element). Kircher 2019 reports none, and the neuron and mouse
tables carry a column of zeros.

usage (from the repository root):
  python pilot/scripts/v3_noise.py run siraj [--jobs N]
"""
import os

for _v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:   # one BLAS thread per worker process
    os.environ.setdefault(_v, "1")

import argparse
import sys
import time
import zlib
from functools import partial
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import v3_paper as vp  # noqa: E402
from paper_data import ROOT, variants  # noqa: E402
from trackpilot.core import V3  # noqa: E402

LEVELS = [0.0, 0.5, 1.0, 2.0]
OUT = os.path.join(ROOT, "results", "v3_noise")
COLUMNS = ["dataset", "element", "unit", "noise", "scenario", "repeat", "k", "method", "rho"]


def standard_error(name, element, index):
    """The reported standard error of every measurement, in the order paper_data.load gives the labels."""
    v = variants(vp.DATASETS[name][0])
    lab = v[v.element == element]
    se = pd.Series(lab.se.to_numpy(float), index=lab.key).reindex(index)
    if se.isna().any() or not (se > 0).all():
        raise ValueError(f"{element}: {int(se.isna().sum())} missing and {int((se <= 0).sum())} non-positive "
                         f"standard errors; this dataset cannot carry the analysis")
    return se.to_numpy(float)


def job(item, name):
    element, unit = item
    X, y, matched, related = vp.cached_load(name, element)
    yv = y.to_numpy(float)
    se = standard_error(name, element, y.index)
    n = len(y)
    tps = vp.scenarios(X, matched, related, **V3)
    rows = []
    for rep in vp.REPEATS:
        pool = np.random.default_rng([0, rep]).choice(n, int(0.5 * n), replace=False)   # the pool of v3_paper.py
        test = np.ones(n, bool)
        test[pool] = False
        # the laboratory measures once: one draw per element and repeat, used by every scenario, level and k
        draw = np.random.default_rng([3, zlib.crc32(element.encode()), rep]).normal(size=n) * se
        order_random = list(y.index[np.random.default_rng([1, rep]).permutation(pool)[:max(vp.KS)]])
        for scen, tp in tps.items():
            rows.append((0.0, scen, rep, 0, "default", vp.score(tp.prior_prediction().to_numpy(), yv, test)))
            # fixed before any measurement, so it does not move with the noise: computed once per scenario
            order_oneround = list(tp.suggest(max(vp.KS), y.index[pool]))
            for c in LEVELS:
                measured = pd.Series(yv + c * draw, index=y.index)   # c = 0 is exactly the labels of v3_paper.py
                panels = {"pilot": tp.suggest(max(vp.KS), y.index[pool], oracle=measured),
                          "oneround": order_oneround,
                          "random": order_random}
                for method, panel in panels.items():
                    for k in vp.KS:
                        rho = vp.score(tp.fit(measured.loc[panel[:k]]).predict(), yv, test)
                        rows.append((c, scen, rep, k, method, rho))
    return [(name, element, unit) + r for r in rows]


def part_path(name, element):
    return os.path.join(OUT, "parts", name, f"{element}.tsv.gz")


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
    items = vp.elements(a.dataset)
    if a.only:
        items = [it for it in items if it[0] in a.only.split(",")]
    t0, errors = time.time(), []
    todo = [it for it in items if not os.path.exists(part_path(a.dataset, it[0]))]
    if todo:
        with Pool(min(a.jobs, len(todo))) as pool:
            for e in pool.imap_unordered(partial(job_saved, name=a.dataset), todo, chunksize=1):
                if e:
                    errors.append(e)
                    print("FAILED", e, flush=True)
    missing = [it[0] for it in items if not os.path.exists(part_path(a.dataset, it[0]))]
    if missing:
        print(f"{a.dataset}: {len(missing)} of {len(items)} elements missing; errors: {errors[:2]}", flush=True)
        raise SystemExit(1)
    if a.only:
        print(f"{a.dataset}: {len(items)} elements done, {time.time() - t0:.0f}s", flush=True)
        return
    os.makedirs(OUT, exist_ok=True)
    d = pd.concat([pd.read_csv(part_path(a.dataset, it[0]), sep="\t") for it in items], ignore_index=True)
    d.to_csv(os.path.join(OUT, f"{a.dataset}.tsv.gz"), sep="\t", index=False)
    print(f"{a.dataset}: {len(items)} elements, {d.unit.nunique()} units, {len(d)} rows, "
          f"{time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run"])
    ap.add_argument("dataset", choices=list(vp.DATASETS))
    ap.add_argument("--jobs", type=int, default=24)
    ap.add_argument("--only", default="", help="comma-separated elements (a timing check; no combined output)")
    run(ap.parse_args())
