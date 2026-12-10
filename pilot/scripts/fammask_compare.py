"""Revision check (post hoc, descriptive): frozen TrackPilot on the Kircher test regions with track families computed
from all tracks (as frozen) or from the retained tracks only (--family-after-mask). Unit: the genomic region
(experiments sharing a region averaged first, as in the paper). Strategy disc (pilot panel), posterior-weighted
prediction (rho_bma), and the label-free defaults for reference.

usage: python fammask_compare.py <frozen root> <fammask root> <out.tsv>
       e.g. pilot/results/proxy_select_v2/p0.95_fam pilot/results/proxy_select_v2_fammask results/a1/revision/fammask_kircher.tsv
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

DEV = ["PKLR-48h", "F9", "HNF4A", "IRF6", "BCL11A"]


def region(e):
    return "TERT" if e.startswith("TERT") else e.split(".")[0].split("-flip")[0]


def read(root):
    s = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob(os.path.join(root, "*", "summary.tsv")))])
    s = s[~s.element.isin(DEV)]
    s["region"] = s.element.map(region)
    return s


def by_region(s, scen, k):
    q = s[(s.scenario == scen) & (s.strategy == "disc") & (s.k == k)]
    return q.groupby(["region", "element"]).rho_bma.mean().groupby("region").mean()


a, b = read(sys.argv[1]), read(sys.argv[2])
rows = []
rng = np.random.default_rng(0)
for scen in ["all", "hide_exact", "hide_matched"]:
    for k in [8, 16]:
        x, y = by_region(a, scen, k), by_region(b, scen, k)
        reg = x.index.intersection(y.index)
        if not len(reg):
            continue
        d = (y[reg] - x[reg]).to_numpy()
        bm = d[rng.integers(0, len(d), (10000, len(d)))].mean(1)
        rows.append(dict(scenario=scen, k=k, regions=len(reg), frozen=x[reg].mean(), fammask=y[reg].mean(),
                         change=d.mean(), ci_low=np.quantile(bm, 0.025), ci_high=np.quantile(bm, 0.975),
                         max_abs_change=np.abs(d).max()))
t = pd.DataFrame(rows)
os.makedirs(os.path.dirname(sys.argv[3]) or ".", exist_ok=True)
t.round(4).to_csv(sys.argv[3], sep="\t", index=False)
print(t.to_string(index=False, float_format=lambda v: f"{v:+.4f}"))
