"""Method v3 development and test runs (docs/internal/method_v3_zh.md), with the trackpilot package.

Same protocol as the paper's frozen runs (pilot/scripts/trackpilot_reproduce.py reproduces those exactly): for each
element, scenario and repeat, a random half of the variants is the pool (seed [0, repeat]), the panel is chosen
sequentially from the pool with each label revealed after its choice, and the Spearman correlation is computed on the
other half after k labels. The label-free default (matched mean, related-cell mean or all-track mean) is scored on the
same half.

usage (from the repository root):
  python pilot/scripts/v3_eval.py run --dataset siraj --set dev --name v2 --opts '{}' --repeats 0-4 --jobs 30
  python pilot/scripts/v3_eval.py summary --dataset siraj --set dev
Output: pilot/results/v3/<dataset>_<set>/<name>.tsv.gz (element, unit, scenario, repeat, k, rho, rho_default)
"""
import argparse
import json
import os
import sys
import time
from functools import partial
from multiprocessing import Pool

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tests"))
from paper_data import ROOT, load, rank_corr, scenarios, variants  # noqa: E402
from trackpilot.core import BASE  # noqa: E402

DATA = {"siraj": ("data/siraj_ref/proxy_variants.tsv", "predictions/siraj_all"),
        "kircher": ("data/variants_grch38.tsv", "predictions/alphagenome_all"),
        "neuron": ("data/kosicki/proxy_variants_alphagenome.tsv", "predictions/kosicki_alphagenome"),
        "neuron_enformer": ("data/kosicki/proxy_variants_enformer.tsv", "predictions/kosicki_enformer")}
KS = [1, 2, 3, 4, 6, 8, 12, 16]
SPLIT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "docs", "internal", "v3_split.tsv")


def units(dataset, which):
    s = pd.read_csv(SPLIT, sep="\t")
    s = s[(s.dataset == dataset.split("_")[0]) & (s.set == which)]
    return set(s.unit)


def elements(dataset, which):
    vpath, _ = DATA[dataset]
    v = variants(vpath)
    keep = units(dataset, which)
    e = v[v.pred_element.isin(keep)][["element", "pred_element"]].drop_duplicates()
    return list(zip(e.element, e.pred_element))


def cached_load(dataset, element):
    """load() of tests/paper_data.py, cached as a pickle per element (the tidy prediction tables are slow to read)."""
    path = os.path.join(ROOT, "results", "v3", "cache", dataset, f"{element}.pkl")
    if os.path.exists(path):
        return pd.read_pickle(path)
    vpath, pdir = DATA[dataset]
    res = load(element, vpath, pdir)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    pd.to_pickle(res, path)
    return res


def job(item, dataset, opts, repeats):
    element, unit = item
    X, y, matched, related = cached_load(dataset, element)
    n = len(y)
    rows = []
    for scen, tp in scenarios(X, matched, related, **{**BASE, **opts}).items():
        default = tp.prior_prediction()
        for rep in repeats:
            rng = np.random.default_rng([0, rep])
            pool = rng.choice(n, int(0.5 * n), replace=False)
            out = np.ones(n, bool)
            out[pool] = False
            rho_default = rank_corr(default[out], y[out])
            order = tp.suggest(max(KS), y.index[pool], oracle=y)
            for k in KS:
                if k <= len(order):
                    rho = rank_corr(tp.fit(y.loc[order[:k]]).predict()[out], y[out])
                    rows.append((element, unit, scen, rep, k, rho, rho_default))
    return rows


def run(a):
    opts = json.loads(a.opts)
    lo, hi = (int(x) for x in a.repeats.split("-"))
    items = elements(a.dataset, a.set)
    out_dir = os.path.join(ROOT, "results", "v3", f"{a.dataset}_{a.set}")
    os.makedirs(out_dir, exist_ok=True)
    t0 = time.time()
    with Pool(a.jobs) as pool:
        res = pool.map(partial(job, dataset=a.dataset, opts=opts, repeats=range(lo, hi + 1)), items, chunksize=1)
    d = pd.DataFrame([r for rr in res for r in rr],
                     columns=["element", "unit", "scenario", "repeat", "k", "rho", "rho_default"])
    d.to_csv(os.path.join(out_dir, f"{a.name}.tsv.gz"), sep="\t", index=False)
    with open(os.path.join(out_dir, f"{a.name}.opts.json"), "w") as f:
        json.dump(dict(opts=opts, repeats=a.repeats, elements=len(items), seconds=round(time.time() - t0)), f)
    print(f"{a.dataset}/{a.set} {a.name}: {len(items)} elements, {len(d)} rows, {time.time() - t0:.0f}s")


def unit_means(path):
    d = pd.read_csv(path, sep="\t")
    return d.groupby(["unit", "scenario", "k"])[["rho", "rho_default"]].mean()


def summary(a):
    out_dir = os.path.join(ROOT, "results", "v3", f"{a.dataset}_{a.set}")
    names = sorted(f[:-7] for f in os.listdir(out_dir) if f.endswith(".tsv.gz"))
    base = unit_means(os.path.join(out_dir, "v2.tsv.gz")) if "v2" in names else None
    rows = []
    for name in names:
        u = unit_means(os.path.join(out_dir, f"{name}.tsv.gz"))
        m = u.groupby(["scenario", "k"]).mean()
        for (scen, k), r in m.iterrows():
            row = dict(config=name, scenario=scen, k=k, rho=r.rho, minus_default=r.rho - r.rho_default)
            if base is not None:
                j = u.join(base.rho.rename("v2"), how="inner")
                dv = (j.rho - j.v2).groupby(["scenario", "k"]).mean()
                row["minus_v2"] = dv.get((scen, k), np.nan)
            rows.append(row)
    s = pd.DataFrame(rows)
    s.to_csv(os.path.join(out_dir, "summary.tsv"), sep="\t", index=False, float_format="%.4f")
    wide = s[s.k.isin([2, 4, 8, 16])].pivot_table(index="config", columns=["scenario", "k"],
                                                   values="minus_v2" if base is not None else "rho")
    pd.set_option("display.width", 250)
    print(wide.round(4).to_string())


def select(a):
    """Selection rule of docs/internal/method_v3_zh.md section 4, on the development sets."""
    base = os.path.join(ROOT, "results", "v3")
    def table(ds):
        d = os.path.join(base, f"{ds}_dev")
        return {f[:-7]: unit_means(os.path.join(d, f)) for f in os.listdir(d) if f.endswith(".tsv.gz")}
    S, N = table("siraj"), table("neuron")
    K = table("kircher") if os.path.isdir(os.path.join(base, "kircher_dev")) else {}
    v2 = S["v2"].rho
    rows = []
    for name in sorted(set(S) & set(N)):
        u = S[name]
        g = u.groupby(["scenario", "k"]).mean()
        gain = (u.rho - v2).groupby(["scenario", "k"]).mean()
        obj = np.mean([gain[(s, 8)] for s in ["all", "hide_exact", "hide_matched"]])
        small = min(g.loc[(s, k), "rho"] - g.loc[(s, k), "rho_default"]
                    for s in ["all", "hide_exact", "hide_matched"] for k in [2, 4])
        c2 = gain[("all", 8)]
        n = N[name].groupby(["scenario", "k"]).mean().loc[("hide_matched", 8)]
        c3 = n.rho - n.rho_default
        row = dict(config=name, objective=obj, small_k_vs_default=small, profiled_k8_vs_v2=c2,
                   neuron_k8_vs_default=c3, ok=bool(small >= -0.005 and c2 >= -0.005 and c3 >= -0.005))
        if name in K:
            kg = (K[name].rho - K["v2"].rho).groupby(["scenario", "k"]).mean()
            row["kircher_k8_vs_v2"] = np.mean([kg[(s, 8)] for s in kg.index.get_level_values(0).unique()])
        rows.append(row)
    r = pd.DataFrame(rows).sort_values("objective", ascending=False)
    opts = {}
    for name in r.config:
        p = os.path.join(base, "siraj_dev", f"{name}.opts.json")
        opts[name] = json.load(open(p))["opts"] if os.path.exists(p) else {}
    r.insert(1, "opts", r.config.map(lambda c: json.dumps(opts[c], sort_keys=True)))
    os.makedirs("results/v3", exist_ok=True)
    r.to_csv("results/v3/dev_selection.tsv", sep="\t", index=False, float_format="%.5f")
    pd.set_option("display.width", 250)
    print(r.drop(columns="opts").round(4).to_string(index=False))


def test(a):
    """Held-out tests V1-V4 of docs/internal/method_v3_zh.md section 5 (frozen v3 against v2 and the default)."""
    from scipy.stats import beta as beta_dist, wilcoxon
    base = os.path.join(ROOT, "results", "v3")
    def um(ds, name):
        return unit_means(os.path.join(base, f"{ds}_test", f"{name}.tsv.gz"))
    rng = np.random.default_rng(1)
    def lower(x, n_boot=10000):
        x = np.asarray(x)
        return float(np.quantile(rng.choice(x, (n_boot, len(x))).mean(1), 0.05))
    v3, v2 = um("siraj", "v3"), um("siraj", "v2")
    out = []
    d = (v3.rho - v2.rho).xs(("hide_matched", 8), level=["scenario", "k"])
    p = wilcoxon(d, alternative="greater").pvalue
    out.append(("V1", "Siraj test, unprofiled, k=8: v3 - v2 > 0 (one-sided Wilcoxon)", len(d), d.mean(), p, p < 0.05))
    d = (v3.rho - v3.rho_default).xs(("all", 8), level=["scenario", "k"])
    x = int((d < -0.05).sum())
    ub = float(beta_dist.ppf(0.95, x + 1, len(d) - x)) if x < len(d) else 1.0
    lb = lower(d)
    out.append(("V2", f"Siraj test, profiled, k=8: v3 - matched mean, lower bound {lb:+.4f} > -0.02; "
                      f"{x} of {len(d)} loci D < -0.05, upper bound {ub:.3f} <= 0.15", len(d), d.mean(), lb,
                lb > -0.02 and ub <= 0.15))
    for scen in ["all", "hide_exact", "hide_matched"]:
        d = (v3.rho - v3.rho_default).xs((scen, 2), level=["scenario", "k"])
        lb = lower(d)
        out.append(("V3", f"Siraj test, {scen}, k=2: v3 - default, lower bound > -0.02", len(d), d.mean(), lb, lb > -0.02))
    n3 = um("neuron", "v3")
    d = (n3.rho - n3.rho_default).xs(("hide_matched", 8), level=["scenario", "k"])
    lb = lower(d)
    out.append(("V4", "Neuron test, unprofiled, k=8: v3 - all-track mean, lower bound > -0.02", len(d), d.mean(), lb, lb > -0.02))
    r = pd.DataFrame(out, columns=["test", "statement", "units", "mean", "p_or_bound", "holds"])
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 140)
    print(r.to_string(index=False))
    r.to_csv(os.path.join(base, "v3_tests.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "summary", "select", "test"])
    ap.add_argument("--dataset", choices=list(DATA))
    ap.add_argument("--set", choices=["dev", "test"])
    ap.add_argument("--name", default="v2")
    ap.add_argument("--opts", default="{}")
    ap.add_argument("--repeats", default="0-4")
    ap.add_argument("--jobs", type=int, default=30)
    a = ap.parse_args()
    {"run": run, "summary": summary, "select": select, "test": test}[a.cmd](a)
