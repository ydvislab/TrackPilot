"""AlphaGenome 2 variant-effect scores for the Siraj test loci (spec: docs/internal/ag2_generalisation_zh.md).

AlphaGenome 2 (alphagenome >= 2.1, alphagenome.models.v2) predicts for one condition (a tissue or cell type, given as a
composite ontology CURIE) per call, where AlphaGenome 1 returned every biosample's tracks at once. The candidate tracks
of TrackPilot are therefore those of a fixed panel of conditions (subcommand select). Scoring is as for AlphaGenome 1
(pilot/scripts/alphagenome_score.py): in-silico mutagenesis of the element, 1-Mb window centred on it, the recommended
CAGE, DNASE and ATAC scorers (CenterMaskScorer, width 501, DIFF_LOG2_SUM), raw scores.

Subcommands, in the order of the spec (no subcommand reads a measured effect):
  dry-run       the plan (loci, conditions, requests), no API call
  conditions    supported human conditions and their imputation mode per output type
                -> pilot/data/ag2/supported_conditions.tsv
  speed         time the scoring of one development locus for two conditions (never a test locus)
                -> pilot/results/ag2_speed/speed.txt
  select N      fix the panel of N conditions by the rule of the spec -> docs/internal/ag2_conditions.tsv, and the
                variant table with AlphaGenome 2 biosample names for the related tracks
                -> pilot/data/ag2/siraj_ref_proxy_variants.tsv
  run           score every test locus for every condition of the panel; resumable, one part file per locus and
                condition -> pilot/predictions/siraj_ag2/<locus>__AG2.tsv.gz (observed tracks, primary) and
                <locus>__AG2_ALL.tsv.gz (all tracks, secondary)

API key: environment variable ALPHAGENOME_API_KEY, else the file named by ALPHAGENOME_API_KEY_FILE (default
~/.alphagenome_api_key). The key is never printed or written anywhere.

usage (from the repository root, Python >= 3.11 with alphagenome 2.1):
  python pilot/scripts/alphagenome2_score.py dry-run
  python pilot/scripts/alphagenome2_score.py conditions
  python pilot/scripts/alphagenome2_score.py speed
  python pilot/scripts/alphagenome2_score.py select 24
  python pilot/scripts/alphagenome2_score.py run [--parallel 2] [--workers 5]
"""
import argparse
import concurrent.futures
import os
import re
import sys
import threading
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
PILOT = os.path.join(REPO, "pilot")
SPLIT = os.path.join(REPO, "docs", "internal", "v3_split.tsv")
PANEL = os.path.join(REPO, "docs", "internal", "ag2_conditions.tsv")
VARIANTS = os.path.join(PILOT, "data", "siraj_ref", "proxy_variants.tsv")
AG2_DATA = os.path.join(PILOT, "data", "ag2")
CONDITIONS = os.path.join(AG2_DATA, "supported_conditions.tsv")
AG2_VARIANTS = os.path.join(AG2_DATA, "siraj_ref_proxy_variants.tsv")
OUT = os.path.join(PILOT, "predictions", "siraj_ag2")
SPEED = os.path.join(PILOT, "results", "ag2_speed")

OUTPUTS = ["CAGE", "DNASE", "ATAC"]
SEQ_LEN = "SEQUENCE_LENGTH_1MB"
MATCHED = {"K562": ["K562"], "HEPG2": ["HepG2"]}
# keywords for related biosamples, as for Enformer (docs/internal/enformer_generalisation_zh.md, section 3)
RELATED = {"HEPG2": ["liver", "hepatocyte", "HuH-7"],
           "K562": ["CD34", "common myeloid progenitor", "hematopoietic multipotent progenitor", "HL-60", "myelocyte",
                    "bone marrow"]}
MIN_PANEL, MAX_PANEL, BUDGET_H = 16, 48, 24.0
MAX_RELATED, MIN_OTHER = 6, 8
KEEP = ["variant_id", "output_type", "track_name", "track_strand", "imputation_mode", "biosample_name",
        "biosample_type", "biosample_curie", "raw_score"]


def api_key():
    key = os.environ.get("ALPHAGENOME_API_KEY", "").strip()
    if not key:
        path = os.path.expanduser(os.environ.get("ALPHAGENOME_API_KEY_FILE", "~/.alphagenome_api_key"))
        if os.path.exists(path):
            key = open(path, encoding="utf-8").read().strip()
    if not key:
        sys.exit("no AlphaGenome key: set ALPHAGENOME_API_KEY or put the key in ~/.alphagenome_api_key")
    return key


def client(model_version=None):
    from alphagenome.models.v2 import dna_client
    return dna_client.create(api_key(), model_version=model_version)


def units(kind):
    s = pd.read_csv(SPLIT, sep="\t")
    return sorted(s[(s.dataset == "siraj") & (s.set == kind)].unit)


def loci(kind):
    """Siraj loci of the development or test half: region (1-based, inclusive) and its variants."""
    v = pd.read_csv(VARIANTS, sep="\t", low_memory=False)
    v = v[v.pred_element.isin(units(kind))]
    g = v.groupby("pred_element").agg(chrom=("chrom", "first"), start=("pos", "min"), end=("pos", "max"),
                                      n=("pos", "size")).reset_index()
    return g.rename(columns={"pred_element": "locus"})


def slug(condition):
    return re.sub(r"[^A-Za-z0-9]+", "_", condition).strip("_")


def eligible(conds):
    """Conditions with at least one observed (measured) CAGE, DNASE or ATAC output."""
    cols = [c for c in ["cage", "dnase", "atac"] if c in conds]
    return conds[(conds[cols] == "observed").any(axis=1)]


def has_any(names, keywords):
    names = names.fillna("").astype(str)
    hit = pd.Series(False, index=names.index)
    for k in keywords:
        hit |= names.str.contains(k, case=False, regex=False)
    return hit


def scorers():
    from alphagenome.models.v2 import variant_scorers
    return [variant_scorers.RECOMMENDED_VARIANT_SCORERS[k] for k in OUTPUTS]


def with_retry(fn, what, tries=7):
    import grpc
    for i in range(tries):
        try:
            return fn()
        except grpc.RpcError as e:
            code = e.code() if hasattr(e, "code") else None
            retry = code in (grpc.StatusCode.RESOURCE_EXHAUSTED, grpc.StatusCode.UNAVAILABLE,
                             grpc.StatusCode.DEADLINE_EXCEEDED, grpc.StatusCode.INTERNAL)
            if not retry or i == tries - 1:
                raise
            wait = min(600, 15 * 2 ** i)
            print(f"  {what}: {code.name if code else 'error'}, retry in {wait}s", flush=True)
            time.sleep(wait)


def score_locus(dna, row, condition, workers):
    """ISM of one locus for one condition: tidy table of the kept columns, track names prefixed with the condition
    so that equally named tracks of different conditions stay apart."""
    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client, variant_scorers
    region = genome.Interval(chromosome=row.chrom, start=int(row.start) - 1, end=int(row.end))
    interval = region.resize(dna_client.SUPPORTED_SEQUENCE_LENGTHS[SEQ_LEN])
    scores = with_retry(lambda: dna.score_ism_variants(interval=interval, ism_interval=region, condition=condition,
                                                       variant_scorers=scorers(), progress_bar=False,
                                                       max_workers=workers), f"{row.locus} {condition}")
    # every variant carries the same tracks for each scorer, and each scorer its own output type
    for k, sc in enumerate(scorers()):
        sets = {tuple(per_variant[k].var["name"]) for per_variant in scores}
        assert len(sets) == 1, f"{row.locus} {condition}: scorer {k} has {len(sets)} different track sets"
        assert all(per_variant[k].uns["variant_scorer"] == sc for per_variant in scores)
    assert len(scores) == 3 * (int(row.end) - int(row.start) + 1), f"{row.locus}: {len(scores)} variants"
    df = variant_scorers.tidy_scores(scores, stringify_objects=True)
    for c in KEEP:
        if c not in df:
            df[c] = ""
    df = df[KEEP].copy()
    df["condition"] = condition
    df["track_name"] = condition + "|" + df.track_name.astype(str)
    return df


def cmd_dry_run(a):
    test = loci("test")
    print(f"test loci {len(test)}, labelled rows per locus (K562 and HepG2) {sorted(map(int, test.n.unique()))}, "
          f"widths {sorted(map(int, (test.end - test.start + 1).unique()))} bp")
    panel = pd.read_csv(PANEL, sep="\t") if os.path.exists(PANEL) else None
    n = len(panel) if panel is not None else "N (not selected yet)"
    chunks = int(np.ceil((test.end - test.start + 1).max() / 10))
    print(f"panel conditions: {n}; requests per locus and condition: {chunks} (10-bp ISM chunks)")
    if panel is not None:
        print(panel.role.value_counts().to_string())
        print(f"requests in total: {len(test) * len(panel) * chunks}")


def cmd_conditions(a):
    os.makedirs(AG2_DATA, exist_ok=True)
    conds = client().supported_conditions()
    conds.to_csv(CONDITIONS, sep="\t", index=False)
    e = eligible(conds)
    print(f"{len(conds)} supported human conditions, {len(e)} with an observed CAGE, DNASE or ATAC output -> {CONDITIONS}")
    for ct, kws in MATCHED.items():
        print(f"matched {ct}: {e[has_any(e.biosample_name, kws)].biosample_name.tolist()}")


def cmd_speed(a):
    """One development locus (the first in sort order), two conditions: the first K562 condition and one other
    eligible condition (seed 1). Only times are recorded; the predictions are not used anywhere."""
    conds = eligible(pd.read_csv(CONDITIONS, sep="\t"))
    k562 = conds[has_any(conds.biosample_name, MATCHED["K562"])]
    other = conds.drop(k562.index).sort_values("condition")
    picks = [k562.sort_values("condition").condition.iloc[0],
             other.condition.iloc[int(np.random.default_rng(1).integers(len(other)))]]
    row = loci("dev").iloc[0]
    dna = client()
    os.makedirs(SPEED, exist_ok=True)
    lines, secs = [], []
    for c in picks:
        t0 = time.time()
        df = score_locus(dna, row, c, a.workers)
        dt = time.time() - t0
        secs.append(dt)
        df.to_csv(os.path.join(SPEED, f"{row.locus}__{slug(c)}.tsv.gz"), sep="\t", index=False)
        tracks = df.drop_duplicates(["output_type", "track_name", "track_strand"])
        lines.append(f"{row.locus} {c}: {dt:.0f}s, {df.variant_id.nunique()} variants, {len(tracks)} tracks "
                     f"({tracks.groupby(['output_type', 'imputation_mode']).size().to_dict()})")
        print(lines[-1], flush=True)
    per_cond_h = float(np.mean(secs)) * len(loci("test")) / 3600       # one call at a time: a conservative figure
    n = int(min(MAX_PANEL, max(MIN_PANEL, np.floor(BUDGET_H / per_cond_h))))
    lines.append(f"mean {np.mean(secs):.0f}s per locus and condition (workers {a.workers}); {len(loci('test'))} test "
                 f"loci one call at a time -> {per_cond_h:.2f} h per condition; panel size by the rule of the spec: "
                 f"N = {n} (budget {BUDGET_H:.0f} h, bounds {MIN_PANEL}-{MAX_PANEL})")
    print(lines[-1])
    open(os.path.join(SPEED, "speed.txt"), "w").write("\n".join(lines) + "\n")


def draw(df, n, seed):
    """n rows of df (in its order) drawn without replacement, kept in that order."""
    if n >= len(df):
        return df
    return df.iloc[np.sort(np.random.default_rng(seed).choice(len(df), n, replace=False))]


def cmd_select(a):
    """The panel (spec, section 3.2), from metadata only: every matched condition; the related conditions of each cell
    type, at most MAX_RELATED of them (drawn with default_rng(0) when there are more); then other eligible conditions
    drawn with default_rng(1) up to N in total, at least MIN_OTHER. Conditions are taken in sort order of their string."""
    conds = eligible(pd.read_csv(CONDITIONS, sep="\t")).sort_values("condition").reset_index(drop=True)
    role = pd.Series("", index=conds.index, dtype=object)
    for ct, kws in MATCHED.items():
        role[has_any(conds.biosample_name, kws) & (role == "")] = f"matched_{ct}"
    for ct, kws in RELATED.items():
        role[has_any(conds.biosample_name, kws) & (role == "")] = f"related_{ct}"
    conds["role"] = role
    missing = [ct for ct in MATCHED if not (conds.role == f"matched_{ct}").any()]
    if missing:
        sys.exit(f"no eligible condition for {missing}: stop here and report (spec, section 3.2)")
    fixed = [conds[conds.role.str.startswith("matched_")]]
    fixed += [draw(conds[conds.role == f"related_{ct}"], MAX_RELATED, 0) for ct in RELATED]
    fixed = pd.concat(fixed)
    rest = conds[conds.role == ""]
    others = draw(rest, max(MIN_OTHER, a.n - len(fixed)), 1).assign(role="other")
    panel = pd.concat([fixed, others]).reset_index(drop=True)
    cols = ["condition", "biosample_name", "biosample_type", "role"] + [c for c in ["cage", "dnase", "atac"] if c in panel]
    panel[cols].to_csv(PANEL, sep="\t", index=False)
    print(f"panel {len(panel)} conditions ({len(fixed)} matched or related, {len(others)} drawn) -> {PANEL}")
    print(panel[cols].to_string(index=False))
    # the variant table with the AlphaGenome 2 names of the related biosamples (all Siraj loci; v3_paper.py keeps the
    # test half)
    v = pd.read_csv(VARIANTS, sep="\t", low_memory=False)
    for ct in RELATED:
        names = sorted(panel[panel.role == f"related_{ct}"].biosample_name.unique())
        v.loc[v.cell_type == ct, "related_biosamples"] = ";".join(names)
    os.makedirs(AG2_DATA, exist_ok=True)
    v.to_csv(AG2_VARIANTS, sep="\t", index=False)
    print(f"-> {AG2_VARIANTS} ({v.pred_element.nunique()} loci, {len(v)} rows)")


def assemble(locus, panel):
    parts = [os.path.join(OUT, "parts", locus, f"{slug(c)}.tsv.gz") for c in panel.condition]
    if not all(os.path.exists(p) for p in parts):
        return False
    d = pd.concat([pd.read_csv(p, sep="\t", low_memory=False) for p in parts], ignore_index=True)
    for name, sub in [("AG2_ALL", d), ("AG2", d[d.imputation_mode == "observed"])]:
        path = os.path.join(OUT, f"{locus}__{name}.tsv.gz")
        sub.to_csv(path + ".tmp", sep="\t", index=False, compression="gzip")
        os.replace(path + ".tmp", path)
    return True


def cmd_run(a):
    panel = pd.read_csv(PANEL, sep="\t")
    test = loci("test").set_index("locus")
    os.makedirs(OUT, exist_ok=True)
    todo = [(l, c) for l in test.index for c in panel.condition
            if not os.path.exists(os.path.join(OUT, "parts", l, f"{slug(c)}.tsv.gz"))]
    print(f"{len(test)} loci x {len(panel)} conditions; {len(todo)} calls to make", flush=True)
    dna = client()
    lock, done, t0 = threading.Lock(), [0], time.time()

    def one(task):
        locus, c = task
        row = test.loc[locus]
        row = row.copy()
        row["locus"] = locus
        df = score_locus(dna, row, c, a.workers)
        path = os.path.join(OUT, "parts", locus, f"{slug(c)}.tsv.gz")
        os.makedirs(os.path.dirname(path), exist_ok=True)
        df.to_csv(path + ".tmp", sep="\t", index=False, compression="gzip")
        os.replace(path + ".tmp", path)
        with lock:
            done[0] += 1
            el = time.time() - t0
            print(f"{done[0]}/{len(todo)} {locus} {c}: {len(df)} rows; {el / 60:.0f} min, "
                  f"about {el / done[0] * (len(todo) - done[0]) / 3600:.1f} h left", flush=True)

    failed = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.parallel) as ex:
        futs = {ex.submit(one, t): t for t in todo}
        for f in concurrent.futures.as_completed(futs):
            if f.exception() is not None:
                failed.append(futs[f])
                print(f"FAILED {futs[f]}: {f.exception()!r}", flush=True)
    complete = sum(assemble(l, panel) for l in test.index)
    print(f"assembled {complete}/{len(test)} loci -> {OUT}; failed calls {len(failed)}", flush=True)
    if failed or complete < len(test):
        raise SystemExit(1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("dry-run")
    sub.add_parser("conditions")
    for name in ["speed", "run"]:
        p = sub.add_parser(name)
        p.add_argument("--workers", type=int, default=5, help="parallel ISM chunk requests within one call")
        p.add_argument("--parallel", type=int, default=2, help="locus x condition calls at the same time")
    p = sub.add_parser("select")
    p.add_argument("n", type=int)
    a = ap.parse_args()
    {"dry-run": cmd_dry_run, "conditions": cmd_conditions, "speed": cmd_speed, "select": cmd_select,
     "run": cmd_run}[a.cmd](a)
