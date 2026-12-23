"""Derived table of the measurement-noise analysis (run from the repository root after pilot/scripts/v3_noise.py).
Post hoc and descriptive.

Input (local only): pilot/results/v3_noise/<dataset>.tsv.gz
Output (tracked; Siraj-derived rows under CC-BY-NC 4.0): results/v3/noise.tsv

One row per noise level, scenario, method and k: the mean Spearman correlation over units, the gain over the
label-free default, and the paired change in that gain against the same run without added noise. Intervals are
10,000-sample bootstrap percentiles over units, with the seed fixed by the row, as elsewhere in the paper.

The level-0 rows are the paper's own analysis. The script checks them against results/v3/summary.tsv and stops if
they differ by more than rounding, so the noise harness cannot drift away from the analysis it perturbs.
"""
import os
import zlib

import numpy as np
import pandas as pd

IN, OUT = "pilot/results/v3_noise", "results/v3"
B = 10000
TOL = 5e-6


def boot(x, key):
    rng = np.random.default_rng([4, zlib.crc32(key.encode())])
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    m = rng.choice(x, (B, len(x))).mean(1)
    return np.quantile(m, 0.025), np.quantile(m, 0.975)


def by_unit(d):
    """Average within an element over repeats, then over the elements of a unit, as the paper does."""
    e = d.groupby(["unit", "element", "scenario", "method", "k", "noise"]).rho.mean()
    return e.groupby(["unit", "scenario", "method", "k", "noise"]).mean()


def check_against_the_paper(u, ds):
    """The level-0 rows are v3_paper.py's own; they must match the tracked table."""
    path = os.path.join(OUT, "summary.tsv")
    if not os.path.exists(path):
        print("summary.tsv is not here: the level-0 check is skipped")
        return
    S = pd.read_csv(path, sep="\t")
    S = S[(S.dataset == ds) & S.method.isin(["pilot", "oneround", "random", "default"])].set_index(["scenario", "method", "k"]).rho
    mine = u.xs(0.0, level="noise").groupby(["scenario", "method", "k"]).mean()
    j = mine.to_frame("noise0").join(S.to_frame("paper"), how="inner")
    worst = (j.noise0 - j.paper).abs().max()
    if not (len(j) and worst < TOL):
        raise SystemExit(f"level 0 does not reproduce summary.tsv: {len(j)} rows compared, worst difference {worst:.3g}")
    print(f"level 0 reproduces summary.tsv on {len(j)} rows, worst difference {worst:.3g}")


def table(ds):
    f = os.path.join(IN, f"{ds}.tsv.gz")
    if not os.path.exists(f):
        return None
    u = by_unit(pd.read_csv(f, sep="\t"))
    check_against_the_paper(u, ds)
    default = u.xs(("default", 0, 0.0), level=("method", "k", "noise"))
    rows = []
    for (scen, method, k), g in u[u.index.get_level_values("method") != "default"].groupby(
            ["scenario", "method", "k"]):
        d = default.xs(scen, level="scenario")
        gains = {c: (g.xs(c, level="noise").droplevel(["scenario", "method", "k"]) - d).dropna()
                 for c in sorted(g.index.get_level_values("noise").unique())}
        for c, gain in gains.items():
            lo, hi = boot(gain, f"noise|{ds}|{scen}|{method}|{k}|{c}")
            lost = (gain - gains[0.0]).dropna()          # paired over units: what the added error costs
            llo, lhi = boot(lost, f"lost|{ds}|{scen}|{method}|{k}|{c}") if c else (0.0, 0.0)
            rows.append(dict(dataset=ds, noise=c, scenario=scen, method=method, k=k, units=len(gain),
                             default=d.reindex(gain.index).mean(), rho=gain.add(d.reindex(gain.index)).mean(),
                             gain=gain.mean(), gain_lo=lo, gain_hi=hi, better=int((gain > 0).sum()),
                             # the share of the gain that survives, left out where the clean gain is too small
                             # for a ratio to mean anything
                             kept=gain.mean() / gains[0.0].mean() if gains[0.0].mean() > 0.005 else np.nan,
                             vs_clean=lost.mean(), vs_clean_lo=llo, vs_clean_hi=lhi))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    out = [t for t in (table(ds) for ds in ["siraj"]) if t is not None]
    if not out:
        print(f"no run output in {IN}: results/v3/noise.tsv is kept as it stands")
        raise SystemExit(0)
    d = pd.concat(out, ignore_index=True).sort_values(["dataset", "scenario", "method", "k", "noise"],
                                                      kind="stable", ignore_index=True)
    d.to_csv(os.path.join(OUT, "noise.tsv"), sep="\t", index=False, float_format="%.5f")
    print(f"wrote {OUT}/noise.tsv: {len(d)} rows")
