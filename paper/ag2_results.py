"""Pre-registered tests and descriptive tables for AlphaGenome 2 (docs/internal/ag2_generalisation_zh.md, section 5).

Run from the repository root after
  python pilot/scripts/v3_paper.py run siraj_ag2      (and siraj_ag2_all, secondary)
Inputs (local only, they hold measured effects): pilot/results/v3_paper/siraj_ag2[_all].tsv.gz;
results/v3/by_unit.tsv for AlphaGenome 1 on the same 63 loci.
Outputs (tracked; Siraj-derived rows under CC-BY-NC 4.0):
  results/ag2/decision.txt   A1-A4 and the decision of the spec (primary: observed tracks)
  results/ag2/summary.tsv    per track set, scenario, method and k: mean over loci, difference from the default with
                             95% bootstrap interval, one-sided lower bound, loci better, one-sided Wilcoxon P
  results/ag2/vs_ag1.tsv     default, TrackPilot (k = 8) and best single track per scenario, AlphaGenome 1 and 2
  results/ag2/tracks.tsv     candidate tracks of the panel by role, output type and imputation mode (the same for
                             every locus, checked)
"""
import glob
import os
import zlib

import numpy as np
import pandas as pd
from scipy.stats import beta, wilcoxon

IN = "pilot/results/v3_paper"
PRED = "pilot/predictions/siraj_ag2"
PANEL = "docs/internal/ag2_conditions.tsv"
OUT = "results/ag2"
B = 10000
MARGIN, HARM, HARM_UB, P3_MIN = -0.02, -0.05, 0.15, 0.03


def boot(x, key):
    """95% interval and one-sided 95% lower bound of the mean (seed from the row key, as paper/v3_results.py)."""
    rng = np.random.default_rng([0, zlib.crc32(key.encode())])
    m = rng.choice(np.asarray(x, float), (B, len(x))).mean(1)
    return np.quantile(m, 0.025), np.quantile(m, 0.975), np.quantile(m, 0.05)


def wil(x):
    x = np.asarray(x, float)
    x = x[x != 0]
    return wilcoxon(x, alternative="greater").pvalue if len(x) >= 2 else np.nan


def per_unit(path):
    d = pd.read_csv(path, sep="\t")
    u = d.groupby(["unit", "scenario", "method", "k"]).rho.mean().reset_index()
    dflt = u[u.method == "default"].set_index(["unit", "scenario"]).rho.rename("default")
    return u.join(dflt, on=["unit", "scenario"])


def summary(u, name):
    rows = []
    for (scen, method, k), g in u.groupby(["scenario", "method", "k"]):
        diff = g.rho - g.default
        r = dict(tracks=name, scenario=scen, method=method, k=k, units=len(g), rho=g.rho.mean(),
                 default=g.default.mean())
        if method != "default" and not (diff == 0).all():
            lo, hi, lb = boot(diff, f"ag2|{name}|{scen}|{method}|{k}")
            r.update(vs_default=diff.mean(), lo=lo, hi=hi, lb=lb, better=int((diff > 0).sum()), p=wil(diff),
                     harm005=int((diff < HARM).sum()))
        rows.append(r)
    return pd.DataFrame(rows)


def tests(u, name):
    def d(scen, k):
        g = u[(u.scenario == scen) & (u.method == "pilot") & (u.k == k)]
        return (g.rho - g.default).to_numpy(), len(g)

    out, ok = [], {}
    x, n = d("all", 8)
    lb = boot(x, f"ag2|{name}|A1")[2]
    harmed = int((x < HARM).sum())
    ub = beta.ppf(0.95, harmed + 1, n - harmed) if harmed < n else 1.0
    ok["A1"] = bool(lb > MARGIN and ub <= HARM_UB)
    out.append(f"A1 profiled, k=8: TrackPilot - default = {x.mean():+.4f}, one-sided 95% lower bound {lb:+.4f} "
               f"(> {MARGIN}?); harmed (D < {HARM}) {harmed}/{n}, upper bound {ub:.3f} (<= {HARM_UB}?) "
               f"-> {'HOLDS' if ok['A1'] else 'FAILS'}")
    a2 = []
    for scen in ["all", "hide_exact", "hide_matched"]:
        x, n = d(scen, 2)
        if n == 0:
            out.append(f"A2 {scen}, k=2: not available (no such tracks)")
            continue
        lb = boot(x, f"ag2|{name}|A2|{scen}")[2]
        a2.append(lb > MARGIN)
        out.append(f"A2 {scen}, k=2: TrackPilot - default = {x.mean():+.4f}, lower bound {lb:+.4f} (> {MARGIN}?) "
                   f"-> {'HOLDS' if a2[-1] else 'FAILS'}")
    ok["A2"] = bool(a2) and all(a2)
    x, n = d("hide_matched", 8)
    p = wil(x)
    ok["A3"] = bool(n and x.mean() >= P3_MIN and p < 0.05)
    out.append(f"A3 unprofiled, k=8: TrackPilot - default = {x.mean():+.4f} (>= {P3_MIN}?), one-sided Wilcoxon "
               f"P = {p:.3g} -> {'HOLDS' if ok['A3'] else 'FAILS'}   [{n} loci]")
    x, n = d("hide_exact", 16)
    if n:
        p = wil(x)
        ok["A4"] = bool(x.mean() > 0 and p < 0.05)
        out.append(f"A4 related only, k=16: TrackPilot - default = {x.mean():+.4f}, one-sided Wilcoxon P = {p:.3g} "
                   f"-> {'HOLDS' if ok['A4'] else 'FAILS'}   [{n} loci]")
    else:
        ok["A4"] = False
        out.append("A4 related only, k=16: not available (no related tracks in the panel)")
    holds = ok["A1"] and ok["A2"] and (ok["A3"] or ok["A4"])
    out.append("DECISION: " + ("HOLDS ON ALPHAGENOME 2: A1 and A2 hold, and A3 or A4 holds." if holds else
                               "NOT SUPPORTED ON ALPHAGENOME 2 (see the failing tests above)."))
    return out


def track_counts():
    """Tracks of the panel by role, output type and imputation mode, from the assembled prediction files."""
    files = sorted(glob.glob(os.path.join(PRED, "*__AG2_ALL.tsv.gz")))
    if not files or not os.path.exists(PANEL):
        return None
    cols = ["variant_id", "output_type", "track_name", "track_strand", "imputation_mode", "condition"]
    sets = []
    for f in files:
        d = pd.read_csv(f, sep="\t", usecols=cols, low_memory=False)
        d = d[d.variant_id == d.variant_id.iloc[0]].drop(columns="variant_id")
        sets.append(d.sort_values(["output_type", "track_name", "track_strand"]).reset_index(drop=True))
    assert all(s.equals(sets[0]) for s in sets), "loci differ in their tracks"
    role = pd.read_csv(PANEL, sep="\t").set_index("condition").role
    t = sets[0].assign(role=sets[0].condition.map(role))
    out = t.groupby(["role", "output_type", "imputation_mode"]).size().rename("tracks").reset_index()
    out.to_csv(os.path.join(OUT, "tracks.tsv"), sep="\t", index=False)
    return f"{len(files)} loci, {len(t)} tracks per locus, {int((t.imputation_mode == 'observed').sum())} observed"


def main():
    os.makedirs(OUT, exist_ok=True)
    lines, summ, units = [], [], {}
    for name, f in [("observed", "siraj_ag2"), ("all", "siraj_ag2_all")]:
        path = os.path.join(IN, f"{f}.tsv.gz")
        if not os.path.exists(path):
            continue
        u = per_unit(path)
        units[name] = u
        summ.append(summary(u, name))
        head = "PRIMARY (observed tracks of the panel)" if name == "observed" else "SECONDARY (all tracks, imputed ones included)"
        lines += [f"== {head}: {u.unit.nunique()} loci, frozen method V3, repeats 0-19"] + tests(u, name) + [""]
    open(os.path.join(OUT, "decision.txt"), "w").write("\n".join(lines))
    print("\n".join(lines))
    pd.concat(summ).to_csv(os.path.join(OUT, "summary.tsv"), sep="\t", index=False, float_format="%.5g")
    # AlphaGenome 1 on the same loci (results/v3/by_unit.tsv, dataset siraj)
    ag1 = pd.read_csv("results/v3/by_unit.tsv", sep="\t")
    ag1 = ag1[(ag1.dataset == "siraj")]
    rows = []
    for label, u in [("AlphaGenome 1", ag1)] + [(f"AlphaGenome 2 ({k})", v) for k, v in units.items()]:
        if label.startswith("AlphaGenome 1"):
            u = u[u.unit.isin(units["observed"].unit.unique())] if "observed" in units else u
        for scen, g in u.groupby("scenario"):
            pick = lambda m, k: g[(g.method == m) & (g.k == k)].rho.mean()
            rows.append(dict(model=label, scenario=scen, loci=g.unit.nunique(), default=pick("default", 0),
                             trackpilot_k8=pick("pilot", 8), best_track=pick("best_track", 0)))
    v = pd.DataFrame(rows)
    v["gain_k8"] = v.trackpilot_k8 - v.default
    v.to_csv(os.path.join(OUT, "vs_ag1.tsv"), sep="\t", index=False, float_format="%.4f")
    print(v.round(3).to_string(index=False))
    print(track_counts() or "no assembled prediction files: tracks.tsv not written")


if __name__ == "__main__":
    main()
