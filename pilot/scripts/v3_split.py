"""Development / test split for method v3 (docs/internal/method_v3_zh.md), fixed before any v3 result is computed.

Siraj loci and neuron regions are split in half at random with a fixed seed; Kircher keeps its original split
(development: the five elements v1 and v2 were developed on; test: the 17 pre-registered test elements).

usage (from the repository root): python pilot/scripts/v3_split.py
Output: docs/internal/v3_split.tsv (dataset, unit, set)
"""
import os

import numpy as np
import pandas as pd

ROOT = "pilot"
SEED = 20261210
KIRCHER_DEV = ["BCL11A", "F9", "HNF4A", "IRF6", "PKLR-48h"]
KIRCHER_TEST = ["FOXE1", "GP1BA", "HBB", "HBG1", "IRF4", "LDLR", "LDLR.2", "MSMB", "MYCrs11986220", "MYCrs6983267",
                "SORT1", "SORT1-flip", "SORT1.2", "TERT-GAa", "TERT-GBM", "TERT-GSc", "TERT-HEK"]


def halves(units, rng):
    units = np.array(sorted(units))
    dev = set(rng.permutation(units)[: len(units) // 2])
    return {u: "dev" if u in dev else "test" for u in units}


def main():
    rng = np.random.default_rng(SEED)
    rows = []
    siraj = pd.read_csv(os.path.join(ROOT, "data/siraj_ref/proxy_variants.tsv"), sep="\t", usecols=["pred_element"])
    for u, s in halves(siraj.pred_element.unique(), rng).items():
        rows.append(("siraj", u, s))
    neuron = pd.read_csv(os.path.join(ROOT, "data/kosicki/proxy_variants_alphagenome.tsv"), sep="\t",
                         usecols=["pred_element"])
    for u, s in halves(neuron.pred_element.unique(), rng).items():
        rows.append(("neuron", u, s))
    rows += [("kircher", u, "dev") for u in KIRCHER_DEV] + [("kircher", u, "test") for u in KIRCHER_TEST]
    out = pd.DataFrame(rows, columns=["dataset", "unit", "set"]).sort_values(["dataset", "set", "unit"])
    out.to_csv("docs/internal/v3_split.tsv", sep="\t", index=False)
    print(out.groupby(["dataset", "set"]).size().to_string())


if __name__ == "__main__":
    main()
