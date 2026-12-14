"""Derived result tables of the paper (run from the repository root after pilot/scripts/v3_paper.py and
pilot/scripts/run_v3_extra.sh).

Inputs (local only, they hold measured effects): pilot/results/v3_paper/<dataset>.tsv.gz and, where present, the
further methods of the same runs in pilot/results/v3_extra/<dataset>.tsv.gz (same units, pools and held-out variants)
Outputs (tracked; Siraj-derived rows under CC-BY-NC 4.0):
  results/v3/by_unit.tsv   mean Spearman correlation per unit (locus or region), scenario, method and k, averaged over
                           repeats and over the cell types or experiments of the unit, with the unit's label-free default
  results/v3/summary.tsv   per dataset, scenario, method and k: mean over units, mean difference from the default and
                           from TrackPilot, 95% bootstrap interval of each difference, units better, one-sided Wilcoxon P
"""
import glob
import os
import zlib

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

IN = "pilot/results/v3_paper"
EXTRA = "pilot/results/v3_extra"
OUT = "results/v3"
B = 10000


def boot_ci(x, key):
    """95% bootstrap interval and one-sided 95% lower bound of the mean; the seed depends only on the row, so a row's
    interval does not change when other datasets are added."""
    rng = np.random.default_rng([0, zlib.crc32(key.encode())])
    x = np.asarray(x, float)
    m = rng.choice(x, (B, len(x))).mean(1)
    return np.quantile(m, 0.025), np.quantile(m, 0.975), np.quantile(m, 0.05)


def wil(x):
    x = np.asarray(x, float)
    x = x[x != 0]
    return wilcoxon(x, alternative="greater").pvalue if len(x) >= 2 else np.nan


def main():
    os.makedirs(OUT, exist_ok=True)
    units, rows = [], []
    for f in sorted(glob.glob(os.path.join(IN, "*.tsv.gz"))):
        d = pd.read_csv(f, sep="\t")
        ds = d.dataset.iloc[0]
        x = os.path.join(EXTRA, os.path.basename(f))
        if os.path.exists(x):
            d = pd.concat([d, pd.read_csv(x, sep="\t")], ignore_index=True)
        u = d.groupby(["unit", "scenario", "method", "k"]).rho.mean().reset_index()
        dflt = u[u.method == "default"].set_index(["unit", "scenario"]).rho.rename("default")
        tp = u[u.method == "pilot"].set_index(["unit", "scenario", "k"]).rho.rename("trackpilot")
        u = u.join(dflt, on=["unit", "scenario"]).join(tp, on=["unit", "scenario", "k"])
        u.insert(0, "dataset", ds)
        units.append(u)
        for (scen, method, k), g in u.groupby(["scenario", "method", "k"]):
            r = dict(dataset=ds, scenario=scen, method=method, k=k, units=len(g), rho=g.rho.mean(),
                     default=g.default.mean())
            for ref in ["default", "trackpilot"]:
                if ref == "trackpilot" and (method == "pilot" or g.trackpilot.isna().all()):
                    continue
                diff = (g.rho - g[ref]) if ref == "default" else (g.trackpilot - g.rho)
                if method == "default" or (diff == 0).all():
                    continue
                lo, hi, lb = boot_ci(diff, f"{ds}|{scen}|{method}|{k}|{ref}")
                key = "vs_default" if ref == "default" else "tp_minus"
                r.update({key: diff.mean(), f"{key}_lo": lo, f"{key}_hi": hi, f"{key}_lb": lb,
                          f"{key}_better": int((diff > 0).sum()), f"{key}_p": wil(diff)})
            r["harm005"] = int(((g.rho - g.default) < -0.05).sum())
            rows.append(r)
    pd.concat(units).to_csv(os.path.join(OUT, "by_unit.tsv"), sep="\t", index=False, float_format="%.5f")
    s = pd.DataFrame(rows)
    s.to_csv(os.path.join(OUT, "summary.tsv"), sep="\t", index=False, float_format="%.5g")
    print(f"wrote {OUT}/by_unit.tsv, {OUT}/summary.tsv ({len(s)} rows)")


if __name__ == "__main__":
    main()
