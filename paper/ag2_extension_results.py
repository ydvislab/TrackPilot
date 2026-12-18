"""Test B1 and descriptive tables for AlphaGenome 2 on the Kircher, mouse-cell and neuron test units
(docs/internal/ag2_extension_zh.md, sections 6 and 7). The Siraj tests stay in paper/ag2_results.py.

Run from the repository root after
  python pilot/scripts/v3_paper.py run neuron_ag2      (and kircher_ag2, mouse_ag2 and the _all versions)
Inputs (local only, they hold measured effects): pilot/results/v3_paper/{kircher,mouse,neuron}_ag2[_all].tsv.gz;
results/v3/by_unit.tsv for AlphaGenome 1 and Enformer on the same units.
Outputs (tracked):
  results/ag2/extension_decision.txt   B1 (primary: observed tracks), and the same test on all tracks (secondary)
  results/ag2/extension_summary.tsv    per dataset, track set, scenario, method and k: mean over units, difference
                                       from the default with 95% bootstrap interval, one-sided lower bound, units
                                       better, one-sided Wilcoxon P (descriptive except B1)
  results/ag2/three_models.tsv         default, TrackPilot (k = 8) and best single track per dataset and scenario for
                                       AlphaGenome 1, Enformer and AlphaGenome 2 on the same units
  results/ag2/extension_tracks.tsv     candidate tracks of each panel by role, output type and imputation mode
"""
import glob
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ag2_results import MARGIN, boot, per_unit, summary  # noqa: E402   the Siraj definitions, unchanged

IN = "pilot/results/v3_paper"
OUT = "results/ag2"
DATASETS = ["kircher", "mouse", "neuron"]
# the neuron set with the 334 parts scored before the API change put back (section 10 of the specification): a
# descriptive comparison with neuron_ag2, which alone decides B1
MIXED = ["neuron_mixed"]


def b1(u, name):
    g = u[(u.scenario == "hide_matched") & (u.method == "pilot") & (u.k == 8)]
    x = (g.rho - g.default).to_numpy()
    if not len(x):
        return False, f"B1 neurons, unprofiled, k=8: not available ({name})"
    lb = boot(x, f"ag2x|{name}|B1")[2]
    ok = bool(lb > MARGIN)
    return ok, (f"B1 neurons, unprofiled, k=8: TrackPilot - default = {x.mean():+.4f}, one-sided 95% lower bound "
                f"{lb:+.4f} (> {MARGIN}?), {int((x > 0).sum())}/{len(x)} regions better -> "
                f"{'HOLDS' if ok else 'FAILS'}   [{len(x)} regions]")


def track_counts(ds):
    panel = f"docs/internal/ag2_conditions_{ds}.tsv"
    files = sorted(glob.glob(f"pilot/predictions/{ds}_ag2/*__AG2_ALL.tsv.gz"))
    if not files or not os.path.exists(panel):
        return None
    cols = ["variant_id", "output_type", "track_name", "track_strand", "imputation_mode", "condition"]
    sets = []
    for f in files:
        d = pd.read_csv(f, sep="\t", usecols=cols, low_memory=False)
        d = d[d.variant_id == d.variant_id.iloc[0]].drop(columns="variant_id")
        sets.append(d.sort_values(["output_type", "track_name", "track_strand"]).reset_index(drop=True))
    assert all(s.equals(sets[0]) for s in sets), f"{ds}: units differ in their tracks"
    role = pd.read_csv(panel, sep="\t").set_index("condition").role
    t = sets[0].assign(role=sets[0].condition.map(role))
    return t.groupby(["role", "output_type", "imputation_mode"]).size().rename("tracks").reset_index() \
        .assign(dataset=ds, prediction_files=len(files))


def main():
    os.makedirs(OUT, exist_ok=True)
    lines, summ, units = [], [], {}
    for ds in DATASETS + MIXED:
        for tracks, suffix in [("observed", ""), ("all", "_all")]:
            name = f"{ds}_ag2{suffix}" if ds in DATASETS else f"neuron_ag2_mixed{suffix}"
            path = os.path.join(IN, f"{name}.tsv.gz")
            if os.path.exists(path):
                units[ds, tracks] = u = per_unit(path)
                summ.append(summary(u, f"{ds}/{tracks}").assign(dataset=ds))
    for tracks, head in [("observed", "PRIMARY (observed tracks of the panel)"),
                         ("all", "SECONDARY (all tracks, imputed ones included; not part of the decision)")]:
        if ("neuron", tracks) in units:
            u = units["neuron", tracks]
            ok, line = b1(u, tracks)
            lines += [f"== {head}: {u.unit.nunique()} neuron regions, frozen method V3, repeats 0-19", line]
            if tracks == "observed":
                lines.append("DECISION: " + ("V4 HOLDS ON ALPHAGENOME 2." if ok else
                                             "V4 NOT SUPPORTED ON ALPHAGENOME 2."))
            lines.append("")
    for tracks in ["observed", "all"]:
        if ("neuron_mixed", tracks) in units and ("neuron", tracks) in units:
            m, s = units["neuron_mixed", tracks], units["neuron", tracks]
            k8 = [g[(g.scenario == "hide_matched") & (g.method == "pilot") & (g.k == 8)] for g in (s, m)]
            label = "observed tracks" if tracks == "observed" else "all tracks, imputed ones included"
            lines += [f"== MIXED NEURON SET, {label} (the 334 parts scored before the API change put back;"
                      " descriptive, not part of the decision)", b1(m, f"mixed/{tracks}")[1].replace("B1 ", "B1-style "),
                      f"  same rows, single-version set: {(k8[0].rho - k8[0].default).mean():+.4f}; mixed minus "
                      f"single-version mean rho at k=8: {k8[1].rho.mean() - k8[0].rho.mean():+.4f} "
                      f"(defaults {k8[1].default.mean() - k8[0].default.mean():+.4f})", ""]
    if lines:
        open(os.path.join(OUT, "extension_decision.txt"), "w").write("\n".join(lines))
        print("\n".join(lines))
    if summ:
        s = pd.concat(summ)
        s = s[["dataset"] + [c for c in s.columns if c != "dataset"]]
        s.to_csv(os.path.join(OUT, "extension_summary.tsv"), sep="\t", index=False, float_format="%.5g")
    # the three models on the units scored by AlphaGenome 2 (results/v3/by_unit.tsv: dataset and dataset_enf)
    by = pd.read_csv("results/v3/by_unit.tsv", sep="\t")
    rows = []
    for ds in DATASETS:
        if (ds, "observed") not in units:
            continue
        keep = set(units[ds, "observed"].unit)
        models = [("AlphaGenome 1", by[by.dataset == ds]), ("Enformer", by[by.dataset == f"{ds}_enf"])] + \
            [(f"AlphaGenome 2 ({t})", units[ds, t]) for t in ["observed", "all"] if (ds, t) in units]
        for label, u in models:
            u = u[u.unit.isin(keep)]
            for scen, g in u.groupby("scenario"):
                pick = lambda m, k: g[(g.method == m) & (g.k == k)].rho.mean()
                rows.append(dict(dataset=ds, model=label, scenario=scen, units=g.unit.nunique(),
                                 default=pick("default", 0), trackpilot_k8=pick("pilot", 8),
                                 best_track=pick("best_track", 0)))
    if rows:
        v = pd.DataFrame(rows)
        v["gain_k8"] = v.trackpilot_k8 - v.default
        v.to_csv(os.path.join(OUT, "three_models.tsv"), sep="\t", index=False, float_format="%.4f")
        print(v.round(3).to_string(index=False))
    t = [x for x in (track_counts(ds) for ds in DATASETS) if x is not None]
    if t:
        pd.concat(t).to_csv(os.path.join(OUT, "extension_tracks.tsv"), sep="\t", index=False)
    print(f"track tables for {len(t)} of {len(DATASETS)} datasets" if t else "no assembled prediction files")


if __name__ == "__main__":
    main()
