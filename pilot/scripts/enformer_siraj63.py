"""Enformer on all 63 Siraj test loci (docs/internal/enformer_siraj63_zh.md).

The first Enformer analysis scored 40 random Siraj loci (20 of them in the test half) for want of compute. This scores
the 43 other test loci with the same model, scorer and variant-table rules (enformer_score.py, unchanged), so that
AlphaGenome, Enformer and AlphaGenome 2 share the 63 Siraj test loci.

usage (from the repository root, with .venv-enformer):
  python pilot/scripts/enformer_siraj63.py table                     # variant table of the 63 test loci (no model)
  python pilot/scripts/enformer_siraj63.py check --device cuda      # device and batch check on a scored locus
  python pilot/scripts/enformer_siraj63.py run --device cuda --batch 8
The script may be run from a checkout other than the one holding the data: --pilot names the pilot directory.
"""
import argparse, os, subprocess, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SPLIT = os.path.join(HERE, "..", "..", "docs", "internal", "v3_split.tsv")
TABLE40 = "data/enformer/siraj_ref_proxy_variants.tsv"      # the 40 loci of the first analysis
TABLE63 = "data/enformer/siraj63_ref_proxy_variants.tsv"
OUT = "predictions/enformer_siraj"
CELL = {"HEPG2": "HepG2", "K562": "K562"}                    # cell_type -> row of data/enformer/related_biosamples.tsv
DEVICE_TOL, BATCH_TOL = 0.01, 1e-3                          # CPU and MPS agreed to 0.005 (enformer_generalisation_zh.md)

ap = argparse.ArgumentParser()
ap.add_argument("step", choices=["table", "check", "run"])
ap.add_argument("--pilot", default="pilot")
ap.add_argument("--device", default="cuda")
ap.add_argument("--batch", type=int, default=8)
a = ap.parse_args()
P = lambda rel: os.path.join(a.pilot, rel)


def test_loci():
    s = pd.read_csv(SPLIT, sep="\t")
    return sorted(s[(s.dataset == "siraj") & (s.set == "test")].unit)


def loci40():
    return set(open(P("data/enformer/siraj_loci40.txt")).read().split())


def score(out, elements, device, batch, limit=0):
    cmd = [sys.executable, os.path.join(HERE, "enformer_score.py"), a.pilot, "--variants", TABLE63, "--out", out,
           "--elements", ",".join(elements), "--device", device, "--batch", str(batch)]
    if limit:
        cmd += ["--limit", str(limit)]
    print(" ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def read(path):
    d = pd.read_csv(path, sep="\t", usecols=["variant_id", "track_name", "raw_score"])
    return d.set_index(["variant_id", "track_name"]).raw_score


if a.step == "table":
    # the Siraj variant table with Enformer's related biosamples per cell type, as for the 40 loci
    v = pd.read_csv(P("data/siraj_ref/proxy_variants.tsv"), sep="\t", low_memory=False)
    rel = pd.read_csv(P("data/enformer/related_biosamples.tsv"), sep="\t").set_index("cell").related
    v = v[v.pred_element.isin(test_loci())].copy()
    v["related_biosamples"] = v.cell_type.map(CELL).map(rel)
    assert v.related_biosamples.notna().all()
    old = pd.read_csv(P(TABLE40), sep="\t", low_memory=False)
    both = sorted(set(old.pred_element) & set(v.pred_element))
    key = ["element", "chrom", "pos", "ref", "alt"]
    x = old[old.pred_element.isin(both)].sort_values(key).reset_index(drop=True)
    y = v[v.pred_element.isin(both)].sort_values(key).reset_index(drop=True)
    pd.testing.assert_frame_equal(x, y[x.columns])          # the rule reproduces the first table on the shared loci
    v.to_csv(P(TABLE63), sep="\t", index=False)
    print(f"{v.pred_element.nunique()} test loci, {len(v)} rows -> {P(TABLE63)}; identical to the first table on "
          f"the {len(both)} shared loci")

elif a.step == "check":
    # one locus scored on the Mac (MPS, batch 1): its first 64 variants with this device at batch 1 and at --batch
    if a.device.startswith("cuda"):            # this machine also has a 4-GB T400: say which GPU is used
        import torch
        i = torch.device(a.device).index or 0
        print(f"{a.device}: {torch.cuda.get_device_name(i)} "
              f"({torch.cuda.get_device_properties(i).total_memory / 2**30:.0f} GB)", flush=True)
    locus = sorted(set(test_loci()) & loci40())[0]
    ref = read(P(f"{OUT}/{locus}__ENFORMER.tsv.gz"))
    res = {}
    for b in sorted({1, a.batch}):
        out = f"predictions/enformer_siraj_check/{a.device}_b{b}"
        f = P(f"{out}/{locus}__ENFORMER.tsv.gz")
        if os.path.exists(f):
            os.remove(f)
        score(out, [locus], a.device, b, limit=64)
        res[b] = read(f)
    x = res[1]
    r = ref.reindex(x.index)
    assert r.notna().all(), "variants missing from the reference scores"
    d_dev = float(np.abs(x - r).max())
    d_batch = float(np.abs(res[a.batch] - x.reindex(res[a.batch].index)).max())
    print(f"{locus}: {len(x)} scores; {a.device} batch 1 vs Mac MPS: max |diff| {d_dev:.4g}, "
          f"r = {np.corrcoef(x, r)[0, 1]:.8f}; batch {a.batch} vs batch 1: max |diff| {d_batch:.4g}")
    ok = d_dev <= DEVICE_TOL and d_batch <= BATCH_TOL
    print("CHECK PASSED" if ok else f"CHECK FAILED (tolerances {DEVICE_TOL} and {BATCH_TOL}): do not run")
    sys.exit(0 if ok else 1)

else:
    todo = [l for l in test_loci() if l not in loci40()]
    print(f"{len(todo)} test loci to score", flush=True)
    score(OUT, todo, a.device, a.batch)
    done = [l for l in test_loci() if os.path.exists(P(f"{OUT}/{l}__ENFORMER.tsv.gz"))]
    print(f"{len(done)} of 63 test loci scored")
