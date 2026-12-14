"""Track availability on the held-out units: the metadata rules and the track counts behind the scenarios.

For every held-out element of the AlphaGenome and Enformer datasets of the paper (pilot/scripts/v3_paper.py), this
records the keywords that define the matched (or proxy) tracks, the exact biosample names that define the related
tracks, and the numbers of retained, matched and related tracks after the tracks with missing scores or zero variance
are dropped (as trackpilot.core.TrackPilot does).

usage (from the repository root; needs the local prediction tables):
  python paper/track_rules.py
Output: results/v3/track_rules.tsv, read by paper/make_supplement.py (Table S18).
"""
import os
import sys
from multiprocessing import Pool

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "pilot", "scripts"))
sys.path.insert(0, os.path.join(HERE, "..", "tests"))
import v3_paper  # noqa: E402  (DATASETS, elements, variants)
from paper_data import load  # noqa: E402

OUT = os.path.join(HERE, "..", "results", "v3", "track_rules.tsv")
NAMES = {"siraj": ("Siraj", "AlphaGenome"), "kircher": ("Kircher", "AlphaGenome"), "neuron": ("Neurons", "AlphaGenome"),
         "mouse": ("Mouse cells", "AlphaGenome"), "siraj_enf": ("Siraj", "Enformer"),
         "kircher_enf": ("Kircher", "Enformer"), "neuron_enf": ("Neurons", "Enformer"),
         "mouse_enf": ("Mouse cells", "Enformer")}


def one(item):
    name, element, unit = item
    vpath, pdir, version, _, _ = v3_paper.DATASETS[name]
    X, _, matched, related = load(element, vpath, pdir, version=version)
    ok = ((X.std(ddof=0) > 0) & X.notna().all()).to_numpy()
    v = v3_paper.variants(vpath)
    row = v[v.element == element].iloc[0]
    data, model = NAMES[name]
    return dict(dataset=data, model=model, element=element, unit=unit,
                cell_type=row.get("cell_type", ""), keywords=row.get("model_biosample_keywords", ""),
                related_biosamples=row.get("related_biosamples", ""),
                tracks=int(ok.sum()), matched=int((matched & ok).sum()), related=int((related & ok).sum()))


def annotate(d):
    """The assayed cells and whether the matched tracks are proxies (Kircher: from its variant table; Siraj and
    neurons: exact matches; mouse cells: human proxies)."""
    kv = v3_paper.variants(v3_paper.DATASETS["kircher"][0]).drop_duplicates("element").set_index("element")
    names = {"HEPG2": "HepG2", "iN": "iPSC-derived neurons"}
    d["assayed_cells"] = [kv.mpra_cell_line.get(e, "") if ds == "Kircher" else names.get(c, c)
                          for ds, e, c in zip(d.dataset, d.element, d.cell_type)]
    d["proxy"] = [bool(kv.biosample_is_proxy.get(e, False)) if ds == "Kircher" else ds == "Mouse cells"
                  for ds, e in zip(d.dataset, d.element)]
    return d


if __name__ == "__main__":
    if "--annotate-only" in sys.argv:   # add the two annotation columns to an existing table
        d = annotate(pd.read_csv(OUT, sep="\t", keep_default_na=False).drop(columns=["assayed_cells", "proxy"],
                                                                             errors="ignore"))
        d.to_csv(OUT, sep="\t", index=False)
        raise SystemExit
    items = [(n, e, u) for n in NAMES for e, u in v3_paper.elements(n)]
    with Pool(int(os.environ.get("JOBS", "6"))) as p:
        rows = p.map(one, items, chunksize=1)
    d = annotate(pd.DataFrame(rows).fillna(""))
    d.to_csv(OUT, sep="\t", index=False)
    print(f"{len(d)} elements -> {OUT}")
