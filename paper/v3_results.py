"""Derived result tables of the paper (run from the repository root after pilot/scripts/v3_paper.py and
pilot/scripts/run_v3_extra.sh).

Inputs (local only, they hold measured effects): pilot/results/v3_paper/<dataset>.tsv.gz and, where present, the
further methods of the same runs in pilot/results/v3_extra/<dataset>.tsv.gz (same units, pools and held-out variants).
A dataset or a method this run does not produce keeps the rows the table already holds (keep_other_datasets), so
rerunning part of the pipeline changes that part and nothing else.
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


def keep_other_datasets(new, name):
    """Keep the rows this run did not produce, by dataset and by method.

    The per-element runs of pilot/results/v3_paper and v3_extra are large and were deleted after they had been
    summarised here, so a rerun sees only what has been scored again. The table is the record of the rest. Rows are
    therefore replaced per dataset *and method*: a dataset scored again without its further analyses (v3_extra is
    absent, so no eig, coda, uniform, ... rows) keeps those methods as they stand instead of losing them. What was
    kept is printed. Delete the table to build it from the runs alone.
    """
    path = os.path.join(OUT, name)
    if not os.path.exists(path):
        return new
    old = pd.read_csv(path, sep="\t")
    cols = list(old.columns)   # keep the column order of the table, so that a rerun changes rows and not layout
    key = [c for c in ("dataset", "method") if c in old.columns and c in new.columns]
    old = old[~pd.MultiIndex.from_frame(old[key]).isin(pd.MultiIndex.from_frame(new[key].drop_duplicates()))]
    if len(old):
        n = old.groupby("dataset").method.nunique()
        print(f"{name}: kept {len(old)} rows this run did not produce: "
              + ", ".join(f"{ds} ({c} method{'s' if c > 1 else ''})" for ds, c in n.items()))
    out = pd.concat([new, old], ignore_index=True).sort_values("dataset", kind="stable", ignore_index=True)
    assert set(out.columns) == set(cols), f"{name}: columns differ from the table on disk"
    return out[cols]


def main():
    os.makedirs(OUT, exist_ok=True)
    units, rows = [], []
    for f in sorted(glob.glob(os.path.join(IN, "*.tsv.gz"))):
        d = pd.read_csv(f, sep="\t")
        ds = d.dataset.iloc[0]
        if "_ag2" in ds or ds.endswith("_onedevice"):
            continue   # AlphaGenome 2: paper/ag2_results.py and paper/ag2_extension_results.py -> results/ag2;
            # siraj_enf_onedevice is the Enformer device cross-check of docs/internal/enformer_siraj63_zh.md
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
    u, s = pd.concat(units), pd.DataFrame(rows)
    u, s = (keep_other_datasets(x, name) for x, name in [(u, "by_unit.tsv"), (s, "summary.tsv")])
    u.to_csv(os.path.join(OUT, "by_unit.tsv"), sep="\t", index=False, float_format="%.5f")
    s.to_csv(os.path.join(OUT, "summary.tsv"), sep="\t", index=False, float_format="%.5g")
    print(f"wrote {OUT}/by_unit.tsv, {OUT}/summary.tsv ({len(s)} rows, "
          f"{s.dataset.nunique()} datasets: {', '.join(sorted(s.dataset.unique()))})")


if __name__ == "__main__":
    main()
