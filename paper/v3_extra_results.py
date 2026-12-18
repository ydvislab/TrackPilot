"""Derived tables of the further held-out analyses (run from the repository root after pilot/scripts/run_v3_extra.sh
and paper/v3_results.py). Post hoc and descriptive.

Inputs (local only): pilot/results/v3_paper/<dataset>.tsv.gz, pilot/results/v3_extra/<dataset>.tsv.gz and diag/;
results/v3/by_unit.tsv. A dataset whose run is not on the machine is skipped and its rows in the table are kept as
they stand (write_table), so rerunning one dataset changes that dataset's rows and nothing else.
Outputs (tracked; Siraj-derived rows under CC-BY-NC 4.0), in results/v3/:
  coda_choice.txt          prior weight kap of the CODA-style baseline, chosen on the development units: the largest
                           mean Spearman correlation of its single track at k = 8 (mean of the profiled and unprofiled
                           scenarios, then of the Siraj and Kircher development units); ties within 0.005 go to the
                           smallest kap (the rule of the base model's comparison)
  quartiles.tsv            Siraj test loci in quartiles of the gap between the default and the best single track
  lines_without_tracks.tsv Kircher test regions measured in human cell lines without tracks of their own
  direction.tsv            share of significant held-out variants whose sign is right
  applicability.tsv        the applicability check after k = 8 measurements, at thresholds 0.05-0.5
  eig_cover.tsv            posterior mass of the hypotheses kept by the information-gain panel
  worst_units.tsv          the largest loss against the default at k = 8 per dataset and scenario, by unit and by
                           element (cell type or experiment)
"""
import glob
import os
import zlib

import numpy as np
import pandas as pd

P3, PX, OUT = "pilot/results/v3_paper", "pilot/results/v3_extra", "results/v3"
B = 10000
KAPPAS = [0, 3, 10, 30]


def run_output(ds):
    """The per-element run of a dataset, or None where it is not on this machine."""
    f = os.path.join(P3, f"{ds}.tsv.gz")
    return pd.read_csv(f, sep="\t") if os.path.exists(f) else None


def write_table(rows, name, fmt="%.5f", key="dataset"):
    """Write a derived table, keeping the rows of the datasets this run cannot recompute.

    The per-element runs are local only (Section S4) and those of a dataset may no longer be on the machine, while
    the table in results/v3 is the tracked record of them. So a rerun replaces the rows it recomputed, keeps the
    rest as they stand, in the order and the columns of the table on disk, and says which ones it kept.
    """
    new, path = pd.DataFrame(rows), os.path.join(OUT, name)
    old = pd.read_csv(path, sep="\t") if os.path.exists(path) else None
    if not len(new):
        print(f"{name}: kept as it stands (nothing to recompute it from)")
        return
    if old is None or key not in old.columns or key not in new.columns:
        new.to_csv(path, sep="\t", index=False, float_format=fmt)
        return
    cols, have = list(old.columns), set(new[key])
    parts = [new[new[key] == g] if g in have else old[old[key] == g] for g in old[key].drop_duplicates()]
    parts.append(new[~new[key].isin(set(old[key]))])
    out = pd.concat([p for p in parts if len(p)], ignore_index=True)
    assert set(out.columns) == set(cols), f"{name}: columns differ from the table on disk"
    kept = sorted(set(old[key]) - have)
    if kept:
        print(f"{name}: kept {', '.join(map(str, kept))} (no run output in {PX} or {P3})")
    out[cols].to_csv(path, sep="\t", index=False, float_format=fmt)


def boot(x, key):
    rng = np.random.default_rng([1, zlib.crc32(key.encode())])
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    m = rng.choice(x, (B, len(x))).mean(1)
    return np.quantile(m, 0.025), np.quantile(m, 0.975)


def coda_choice():
    res = {}
    for ds in ["siraj_dev", "kircher_dev"]:
        f = os.path.join(PX, f"{ds}.tsv.gz")
        if not os.path.exists(f):
            return None
        d = pd.read_csv(f, sep="\t")
        d = d[(d.k == 8) & d.method.str.startswith("coda_map@")]
        u = d.groupby(["unit", "scenario", "method"]).rho.mean().groupby(["scenario", "method"]).mean()
        res[ds] = u.groupby("method").mean()
    score = pd.concat(res, axis=1).mean(1)
    best = score.max()
    kap = min(k for k in KAPPAS if score[f"coda_map@{k}"] >= best - 0.005)
    lines = [f"kap {k}: {score[f'coda_map@{k}']:.4f} (Siraj development {res['siraj_dev'][f'coda_map@{k}']:.4f}, "
             f"Kircher development {res['kircher_dev'][f'coda_map@{k}']:.4f})" for k in KAPPAS]
    lines.append(f"chosen kap = {kap}")
    open(os.path.join(OUT, "coda_choice.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return kap


def quartiles(U):
    s = U[U.dataset == "siraj"]
    best = s[s.method == "best_track"].set_index(["unit", "scenario"]).rho.rename("best")
    d = s[(s.method == "pilot") & (s.k == 8)].set_index(["unit", "scenario"])[["rho", "default"]].join(best)
    d["gap"], d["gain"] = d.best - d.default, d.rho - d.default
    rows = []
    for scen, g in d.groupby(level="scenario"):
        q = pd.qcut(g.gap, 4, labels=[1, 2, 3, 4])
        for i, h in g.groupby(q, observed=True):
            lo, hi = boot(h.gain, f"quartile|{scen}|{i}")
            rows.append(dict(scenario=scen, quartile=i, units=len(h), gap=h.gap.mean(), default=h.default.mean(),
                             trackpilot=h.rho.mean(), gain=h.gain.mean(), gain_lo=lo, gain_hi=hi,
                             better=int((h.gain > 0).sum())))
    write_table(rows, "quartiles.tsv", key="scenario")


def lines_without_tracks():
    v = pd.read_csv("pilot/data/variants_grch38.tsv", sep="\t", low_memory=False)
    px = v.groupby("element").agg(proxy=("biosample_is_proxy", "first"), cell=("mpra_cell_line", "first"))
    rows = []
    for ds, model in [("kircher", "AlphaGenome"), ("kircher_enf", "Enformer")]:
        d = run_output(ds)
        if d is None:
            continue
        d = d[d.element.map(px.proxy).fillna(False).astype(bool)]
        e = d.groupby(["element", "scenario", "method", "k"]).rho.mean().reset_index()
        e["region"] = e.element.map(lambda x: "TERT (glioblastoma)" if x.startswith("TERT") else x)
        e["cell"] = e.element.map(px.cell)
        r = e.groupby(["region", "scenario", "method", "k"]).rho.mean()
        for reg in sorted(e.region.unique()):
            g = r[reg]
            rows.append(dict(model=model, region=reg, cell=e[e.region == reg].cell.iloc[0].split(" (")[0]
                             if not reg.startswith("TERT") else "glioblastoma lines (3)",
                             proxy_mean=g[("all", "default", 0)], tp_profiled=g[("all", "pilot", 8)],
                             all_track_mean=g[("hide_matched", "default", 0)],
                             tp_unprofiled=g[("hide_matched", "pilot", 8)],
                             random_unprofiled=g[("hide_matched", "random", 8)],
                             best_track=g[("hide_matched", "best_track", 0)]))
    write_table(rows, "lines_without_tracks.tsv", key="model")


def diag(ds):
    f = os.path.join(PX, "diag", f"{ds}.tsv.gz")
    return pd.read_csv(f, sep="\t") if os.path.exists(f) else None


def direction():
    rows = []
    for ds in ["siraj", "kircher", "siraj_fold", "kircher_fold", "siraj_enf", "kircher_enf"]:
        d = diag(ds)
        if d is None:
            continue
        d = d[d.metric == "acc"]
        if d.empty:
            continue
        e = d.groupby(["unit", "element", "scenario", "method", "k"]).value.mean()
        u = e.groupby(["unit", "scenario", "method", "k"]).mean().reset_index()
        for scen, g in u.groupby("scenario"):
            w = g.pivot_table(index="unit", columns=["method", "k"], values="value")
            r = dict(dataset=ds, scenario=scen, units=len(w), default=w[("default", 0)].mean())
            for k in (8, 16):
                for m in ["pilot", "pilot_no_offset"]:
                    diff = w[(m, k)] - w[("default", 0)]
                    lo, hi = boot(diff, f"dir|{ds}|{scen}|{m}|{k}")
                    r.update({f"{m}_{k}": w[(m, k)].mean(), f"{m}_{k}_minus_default": diff.mean(),
                              f"{m}_{k}_lo": lo, f"{m}_{k}_hi": hi})
            rows.append(r)
    write_table(rows, "direction.tsv")


def applicability():
    rows = []
    for ds in ["siraj", "kircher", "neuron", "mouse", "siraj_fold", "kircher_fold", "siraj_enf", "kircher_enf",
               "neuron_enf", "mouse_enf"]:
        d = diag(ds)
        if d is None:
            continue
        r = run_output(ds)
        if r is None:
            continue
        p = d[d.metric == "p_check"].set_index(["element", "scenario", "repeat"]).value.rename("p")
        tp = r[(r.method == "pilot") & (r.k == 8)].set_index(["element", "scenario", "repeat"])
        dflt = r[r.method == "default"].set_index(["element", "scenario", "repeat"]).rho.rename("default")
        x = tp[["unit", "rho"]].join(dflt).join(p).reset_index()
        for scen, g in x.groupby("scenario"):
            for thr in [0.05, 0.1, 0.2, 0.3, 0.5]:
                g = g.assign(checked=np.where(g.p > thr, g.default, g.rho))
                u = g.groupby(["unit", "element"])[["rho", "default", "checked", "p"]].mean().groupby("unit").mean()
                fb = (g.p > thr).groupby(g.unit).mean()
                c_u, c_d = u.checked - u.rho, u.checked - u.default
                lo1, hi1 = boot(c_u, f"app|{ds}|{scen}|{thr}|u")
                lo2, hi2 = boot(c_d, f"app|{ds}|{scen}|{thr}|d")
                rows.append(dict(dataset=ds, scenario=scen, threshold=thr, units=len(u), fallback=fb.mean(),
                                 default=u.default.mean(), unchecked=u.rho.mean(), checked=u.checked.mean(),
                                 checked_minus_unchecked=c_u.mean(), cu_lo=lo1, cu_hi=hi1,
                                 checked_minus_default=c_d.mean(), cd_lo=lo2, cd_hi=hi2,
                                 unchecked_minus_default=(u.rho - u.default).mean()))
    write_table(rows, "applicability.tsv")


def eig_cover():
    rows = []
    for ds in ["siraj", "kircher", "neuron"]:
        d = diag(ds)
        if d is None:
            continue
        d = d[d.metric == "cover"]
        for (scen, m), g in d.groupby(["scenario", "method"]):
            first, low = g[g.k == 0].value, g[g.k == 16].value
            rows.append(dict(dataset=ds, scenario=scen, method=m, first_median=first.median(), first_min=first.min(),
                             lowest_median=low.median(), lowest_min=low.min()))
    write_table(rows, "eig_cover.tsv", fmt="%.4f")


def worst_units(U):
    rows = []
    for ds in ["siraj", "kircher", "neuron"]:
        r = run_output(ds)
        if r is None:
            continue
        e = r[((r.method == "pilot") & (r.k == 8)) | (r.method == "default")]
        e = e.groupby(["unit", "element", "scenario", "method"]).rho.mean().unstack("method")
        e["d"] = e.pilot - e.default
        u = U[(U.dataset == ds) & (U.method == "pilot") & (U.k == 8)].assign(d=lambda x: x.rho - x.default)
        for scen, g in u.groupby("scenario"):
            ge = e.xs(scen, level="scenario")
            rows.append(dict(dataset=ds, scenario=scen, units=len(g), worst_unit=g.d.min(),
                             worst_unit_name=g.loc[g.d.idxmin(), "unit"], below_005=int((g.d < -0.05).sum()),
                             elements=len(ge), worst_element=ge.d.min(), worst_element_name=ge.d.idxmin()[1],
                             elements_below_005=int((ge.d < -0.05).sum())))
    write_table(rows, "worst_units.tsv")


if __name__ == "__main__":
    U = pd.read_csv(os.path.join(OUT, "by_unit.tsv"), sep="\t")
    coda_choice()
    quartiles(U)
    lines_without_tracks()
    worst_units(U)
    direction()
    applicability()
    eig_cover()
    print("wrote", ", ".join(sorted(os.path.basename(f) for f in glob.glob(os.path.join(OUT, "*")))))
