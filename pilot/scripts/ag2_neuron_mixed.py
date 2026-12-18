"""The mixed neuron set of docs/internal/ag2_extension_zh.md, section 10 (descriptive only; B1 uses neuron_ag2).

The 334 neuron parts written before the API change (docs/internal/ag2_neuron_parts_before_change.tsv) were moved to
predictions/neuron_ag2_before_change and rescored. This script
  1. compares each old part with its rescored version (max and mean |diff|, Pearson, per-track Spearman), and
  2. builds predictions/neuron_ag2_mixed: hard links to every rescored part, except the 334 old ones, then assembles
     the prediction files as alphagenome2_extend.py does.
usage (from the worktree root): python pilot/scripts/ag2_neuron_mixed.py
Output: pilot/results/ag2_speed/neuron_mixed_vs_single.{txt,tsv}
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alphagenome2_extend as x  # noqa: E402

LIST = "docs/internal/ag2_neuron_parts_before_change.tsv"
OLD = os.path.join(os.path.dirname(x.out_dir("neuron")), "neuron_ag2_before_change", "parts")
MIXED = os.path.join(os.path.dirname(x.out_dir("neuron")), "neuron_ag2_mixed")
KEY = ["variant_id", "output_type", "track_name", "track_strand"]

old = pd.read_csv(LIST, sep="\t")
rows = []
for r in old.itertuples():
    a = pd.read_csv(os.path.join(OLD, r.region, r.part), sep="\t", low_memory=False)
    b = pd.read_csv(os.path.join(x.out_dir("neuron"), "parts", r.region, r.part), sep="\t", low_memory=False)
    m = a.merge(b, on=KEY, suffixes=("_old", "_new"))
    assert len(m) == len(a) == len(b), f"{r.region}/{r.part}: rows differ"
    d = (m.raw_score_old - m.raw_score_new).abs()
    sp = m.groupby("track_name").apply(lambda g: g.raw_score_old.corr(g.raw_score_new, method="spearman"),
                                       include_groups=False)
    rows.append(dict(region=r.region, part=r.part, written=r.written, scores=len(m), max_abs_diff=d.max(),
                     mean_abs_diff=d.mean(), pearson=np.corrcoef(m.raw_score_old, m.raw_score_new)[0, 1],
                     min_track_spearman=sp.min()))
t = pd.DataFrame(rows)
os.makedirs(x.s.SPEED, exist_ok=True)
t.to_csv(os.path.join(x.s.SPEED, "neuron_mixed_vs_single.tsv"), sep="\t", index=False, float_format="%.6g")

reg, v = x.regions("neuron", "test")
panel = pd.read_csv(x.panel_path("neuron"), sep="\t")
moved = set(zip(old.region, old.part))
for row in reg.itertuples():
    for c in panel.condition:
        name = os.path.basename(x.part("neuron", row.region, c))
        src = os.path.join(OLD, row.region, name) if (row.region, name) in moved else x.part("neuron", row.region, c)
        dst = os.path.join(MIXED, "parts", row.region, name)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        if os.path.exists(dst):
            os.remove(dst)
        os.link(src, dst)
real = x.out_dir
x.out_dir = lambda ds: MIXED if ds == "neuron" else real(ds)
complete = sum(x.assemble("neuron", row, panel, v) for row in reg.itertuples())
lines = [f"old parts compared with their rescored versions: {len(t)} parts in {t.region.nunique()} regions",
         f"  max |diff| {t.max_abs_diff.max():.4g}, mean |diff| {t.mean_abs_diff.mean():.3g}, Pearson min "
         f"{t.pearson.min():.6f}, per-track Spearman min {t.min_track_spearman.min():.6f}",
         f"  parts written before 2026-12-14 23:20 (old version for certain): {int((t.written < '2026-12-14 23:20').sum())}"
         f", max |diff| {t[t.written < '2026-12-14 23:20'].max_abs_diff.max():.4g}; written 23:20-01:02: "
         f"{int((t.written >= '2026-12-14 23:20').sum())}, max |diff| {t[t.written >= '2026-12-14 23:20'].max_abs_diff.max():.4g}",
         f"mixed set: {complete}/{len(reg)} regions assembled in {MIXED}"]
open(os.path.join(x.s.SPEED, "neuron_mixed_vs_single.txt"), "w").write("\n".join(lines) + "\n")
# the same summary where the paper can cite it (no label or score, only differences between two scored versions)
t.groupby("region").agg(parts=("part", "size"), written_first=("written", "min"), written_last=("written", "max"),
                        max_abs_diff=("max_abs_diff", "max"), mean_abs_diff=("mean_abs_diff", "mean"),
                        min_pearson=("pearson", "min"), min_track_spearman=("min_track_spearman", "min")) \
    .reset_index().to_csv("results/ag2/neuron_api_change.tsv", sep="\t", index=False, float_format="%.6g")
print("\n".join(lines))
