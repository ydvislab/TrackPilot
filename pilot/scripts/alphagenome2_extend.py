"""AlphaGenome 2 for the Kircher, mouse-cell and neuron test units (spec: docs/internal/ag2_extension_zh.md).

Model, scorers, track sets and checks are those of the Siraj test (alphagenome2_score.py, which stays frozen; its helpers
are imported). Each dataset has its own condition panel, chosen from metadata by the rule of the spec (section 4).
Kircher and mouse cells are saturation mutagenesis: in-silico mutagenesis (ISM) of each region, as for Siraj, and
experiments that measured the same region share it. The neuron variants are scattered over their regions (ISM would
score about nine times as many), so only the measured SNVs are scored (score_variants), one call per region and
condition, in the 1-Mb window that ISM of the region would use.

Subcommands, in the order of the spec (none reads a measured effect); D is kircher, mouse or neuron:
  dry-run D   units, regions, variants and calls; no API call
  select D    the panel -> docs/internal/ag2_conditions_D.tsv; for neurons also the variant table with the AlphaGenome 2
              names of the related biosamples -> pilot/data/ag2/neuron_proxy_variants.tsv
  speed D     time one development unit for two conditions (never a test unit) -> pilot/results/ag2_speed/D.txt; for
              neurons also compare per-variant and ISM scores in one 10-bp window (stop if max |diff| >= 1e-3)
  run D       every test region for every panel condition; resumable, one part file per region and condition
              -> pilot/predictions/D_ag2/<prediction element>__AG2.tsv.gz (observed tracks, primary) and
              <prediction element>__AG2_ALL.tsv.gz (all tracks, secondary)
API key as in alphagenome2_score.py: ALPHAGENOME_API_KEY, else ~/.alphagenome_api_key; never printed or written.

usage (from the repository root, Python >= 3.11 with alphagenome 2.1):
  python pilot/scripts/alphagenome2_extend.py select kircher
  python pilot/scripts/alphagenome2_extend.py speed kircher
  python pilot/scripts/alphagenome2_extend.py run kircher [--parallel 2] [--workers 5]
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

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alphagenome2_score as s  # noqa: E402   the frozen Siraj script: helpers and paths only

N_PANEL, MAX_GROUP, MAX_RELATED, MIN_OTHER = 20, 6, 6, 8
CHECK_TOL, BUDGET_H = 1e-3, 36.0
CHUNK = 64   # variants per score_variants request (added 2026-12-15 during the neuron run: a call holding every
             # variant of a large region was retried whole whenever one variant hit the per-minute quota, and
             # regions above about 250 variants never finished; batching only, scores unchanged, spec section 10)
MOUSE = ["RET", "UC88", "TCF7L2", "ZFAND3", "ZRSh-13", "ZRSh-13h2"]      # as pilot/scripts/v3_paper.py
DATASETS = {"kircher": dict(variants="data/variants_grch38.tsv", mode="ism"),
            "mouse": dict(variants="data/kircher_mouse/proxy_variants_alphagenome.tsv", mode="ism"),
            "neuron": dict(variants="data/kosicki/proxy_variants_alphagenome.tsv", mode="variants")}
NEURON_VARIANTS = os.path.join(s.AG2_DATA, "neuron_proxy_variants.tsv")


def panel_path(ds):
    return os.path.join(s.REPO, "docs", "internal", f"ag2_conditions_{ds}.tsv")


def out_dir(ds):
    return os.path.join(s.PILOT, "predictions", f"{ds}_ag2")


def split_units(ds, kind):
    if ds == "mouse":
        return MOUSE if kind == "test" else []
    sp = pd.read_csv(s.SPLIT, sep="\t")
    return sorted(sp[(sp.dataset == ds) & (sp.set == kind)].unit)


def region_of(ds, element):
    """Kircher and mouse experiments in one genomic region share it (as region() in v3_paper.py); a neuron prediction
    element is already a region."""
    return re.split(r"[.-]", element)[0] if ds in ("kircher", "mouse") else element


def table(ds):
    v = pd.read_csv(os.path.join(s.PILOT, DATASETS[ds]["variants"]), sep="\t", low_memory=False)
    if "pred_element" not in v:                  # Kircher: one prediction file per experiment
        v["pred_element"] = v.element
    v["key"] = v.chrom + ":" + v.pos.astype(str) + ":" + v.ref + ">" + v.alt
    return v


def regions(ds, kind):
    """Regions of the development or test units (1-based, inclusive, from the measured SNVs) and their variants."""
    v = table(ds)
    v = v[v.pred_element.isin(split_units(ds, kind))].copy()
    v["region"] = v.pred_element.map(lambda e: region_of(ds, e))
    g = v.groupby("region").agg(chrom=("chrom", "first"), chroms=("chrom", "nunique"), start=("pos", "min"),
                                end=("pos", "max"), snvs=("key", "nunique"),
                                elements=("pred_element", lambda x: ",".join(sorted(set(x))))).reset_index()
    assert (g.chroms == 1).all(), "a region spans chromosomes"
    g["calls_variants"] = (3 * (g.end - g.start + 1)) if DATASETS[ds]["mode"] == "ism" else g.snvs
    return g, v


def keyword_groups(ds):
    _, v = regions(ds, "test")
    return sorted(set(v.model_biosample_keywords.dropna()))


def related_names(ds):
    """The AlphaGenome 1 related-biosample list of the dataset (neurons only; one list for every unit)."""
    if ds != "neuron":
        return []
    _, v = regions(ds, "test")
    lists = set(v.related_biosamples.dropna())
    assert len(lists) == 1, f"{len(lists)} related lists"
    return [x for x in lists.pop().split(";") if x]


def hits(conds, keywords):
    return s.has_any(conds.biosample_name, keywords) | s.has_any(conds.condition, keywords)


def tidy(scores, condition, expected, what):
    """The checks of alphagenome2_score.score_locus, then the kept columns with condition-prefixed track names."""
    from alphagenome.models.v2 import variant_scorers
    for k, sc in enumerate(s.scorers()):
        sets = {tuple(per_variant[k].var["name"]) for per_variant in scores}
        assert len(sets) == 1, f"{what}: scorer {k} has {len(sets)} different track sets"
        assert all(per_variant[k].uns["variant_scorer"] == sc for per_variant in scores)
    assert len(scores) == expected, f"{what}: {len(scores)} variants, {expected} expected"
    df = variant_scorers.tidy_scores(scores, stringify_objects=True)
    for c in s.KEEP:
        if c not in df:
            df[c] = ""
    df = df[s.KEEP].copy()
    df["condition"] = condition
    df["track_name"] = condition + "|" + df.track_name.astype(str)
    return df


def window(row):
    """The 1-Mb input centred on the region, as alphagenome2_score.score_locus."""
    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client
    region = genome.Interval(chromosome=row.chrom, start=int(row.start) - 1, end=int(row.end))
    return region, region.resize(dna_client.SUPPORTED_SEQUENCE_LENGTHS[s.SEQ_LEN])


def score_ism(dna, row, condition, workers, ism=None):
    region, interval = window(row)
    ism = ism or region
    scores = s.with_retry(lambda: dna.score_ism_variants(interval=interval, ism_interval=ism, condition=condition,
                                                         variant_scorers=s.scorers(), progress_bar=False,
                                                         max_workers=workers), f"{row.region} {condition}")
    return tidy(scores, condition, 3 * (ism.end - ism.start), f"{row.region} {condition}")


def score_list(dna, row, condition, workers, snvs, chunk=None):
    """snvs: rows with chrom, pos (1-based), ref, alt. Requested in batches of `chunk` variants (default CHUNK), each
    retried on its own; every variant is scored separately either way, so the table does not depend on the batches."""
    from alphagenome.data import genome
    _, interval = window(row)
    vs = [genome.Variant(chromosome=r.chrom, position=int(r.pos), reference_bases=r.ref, alternate_bases=r.alt)
          for r in snvs.itertuples()]
    chunk = chunk or CHUNK
    scores = []
    for i in range(0, len(vs), chunk):
        part = vs[i:i + chunk]
        scores += s.with_retry(lambda part=part: dna.score_variants(
            intervals=interval, variants=part, conditions=[condition] * len(part), variant_scorers=s.scorers(),
            progress_bar=False, max_workers=workers), f"{row.region} {condition} variants {i + 1}-{i + len(part)}")
    return tidy(scores, condition, len(vs), f"{row.region} {condition}")


def score_region(dna, ds, row, condition, workers, v):
    if DATASETS[ds]["mode"] == "ism":
        return score_ism(dna, row, condition, workers)
    snvs = v[v.region == row.region][["chrom", "pos", "ref", "alt"]].drop_duplicates().sort_values(["pos", "alt"])
    return score_list(dna, row, condition, workers, snvs)


def cmd_dry_run(a):
    reg, v = regions(a.dataset, "test")
    print(f"{a.dataset}: {v.pred_element.nunique()} test prediction elements in {len(reg)} regions, {v.key.nunique()} "
          f"measured SNVs; {DATASETS[a.dataset]['mode']} scoring, {int(reg.calls_variants.sum())} variants per condition")
    print(reg[["region", "chrom", "start", "end", "snvs", "calls_variants", "elements"]].to_string(index=False))
    if os.path.exists(panel_path(a.dataset)):
        panel = pd.read_csv(panel_path(a.dataset), sep="\t")
        print(panel.role.value_counts().to_string())
        print(f"calls: {len(reg) * len(panel)}; variants x conditions: {int(reg.calls_variants.sum()) * len(panel)}")


def cmd_select(a):
    """The panel (spec, section 4), from metadata only: the matched conditions of every keyword group of the test
    units, at most MAX_GROUP per group (default_rng(0)); for neurons the related conditions, at most MAX_RELATED
    (default_rng(0)); then other eligible conditions (default_rng(1)) up to N_PANEL, at least MIN_OTHER. Conditions
    matching a keyword or a related name are never drawn as other. Conditions are taken in sort order of their string."""
    ds = a.dataset
    conds = s.eligible(pd.read_csv(s.CONDITIONS, sep="\t")).sort_values("condition").reset_index(drop=True)
    role = pd.Series("", index=conds.index, dtype=object)
    groups = pd.Series("", index=conds.index, dtype=object)
    chosen = []
    for grp in keyword_groups(ds):
        h = conds[hits(conds, [k for k in grp.split(";") if k])]
        if h.empty:
            sys.exit(f"{ds}: no eligible condition for the keywords {grp!r}: stop here and report (spec, section 4)")
        role[h.index] = role[h.index].where(role[h.index] != "", "candidate")
        for i in s.draw(h, MAX_GROUP, 0).index:
            groups[i] = groups[i] + (" | " if groups[i] else "") + grp
            chosen.append(i)
    role[sorted(set(chosen))] = "matched"
    names = related_names(ds)
    if names:
        rel = conds[s.has_any(conds.biosample_name, names) & (role == "")]
        role[rel.index] = "candidate"
        role[s.draw(rel, MAX_RELATED, 0).index] = "related"
    conds["role"], conds["keywords"] = role, groups
    fixed = conds[conds.role.isin(["matched", "related"])]
    rest = conds[conds.role == ""]
    others = s.draw(rest, max(MIN_OTHER, N_PANEL - len(fixed)), 1).assign(role="other")
    panel = pd.concat([fixed, others]).reset_index(drop=True)
    cols = ["condition", "biosample_name", "biosample_type", "role", "keywords"] + \
        [c for c in ["cage", "dnase", "atac"] if c in panel]
    panel[cols].to_csv(panel_path(ds), sep="\t", index=False)
    print(f"{ds}: panel {len(panel)} conditions ({len(fixed)} matched or related, {len(others)} drawn) "
          f"-> {panel_path(ds)}")
    print(panel[cols].to_string(index=False))
    if ds == "neuron":      # AlphaGenome 2 names of the related biosamples (all neuron units; v3_paper keeps the test)
        v = table(ds).drop(columns="key")
        v["related_biosamples"] = ";".join(sorted(panel[panel.role == "related"].biosample_name.unique()))
        os.makedirs(s.AG2_DATA, exist_ok=True)
        v.to_csv(NEURON_VARIANTS, sep="\t", index=False)
        print(f"-> {NEURON_VARIANTS} ({v.pred_element.nunique()} regions, {len(v)} rows)")


def cmd_speed(a):
    """One development region (the first in sort order), two conditions: the first matched condition of the panel and
    one other eligible condition outside it (default_rng(1)). Only times and track counts are recorded; the predictions
    are not used anywhere. Neurons: per-variant against ISM scores in a 10-bp window of the same region."""
    ds = a.dataset
    if ds == "mouse":
        sys.exit("mouse cells have no development units: their time follows from the Kircher speed test (spec, section 8)")
    panel = pd.read_csv(panel_path(ds), sep="\t")
    conds = s.eligible(pd.read_csv(s.CONDITIONS, sep="\t")).sort_values("condition")
    other = conds[~conds.condition.isin(panel.condition)]
    picks = [panel[panel.role == "matched"].condition.sort_values().iloc[0],
             other.condition.iloc[int(np.random.default_rng(1).integers(len(other)))]]
    reg, v = regions(ds, "dev")
    row = reg.iloc[0]
    dna = s.client()
    os.makedirs(s.SPEED, exist_ok=True)
    lines, rates = [], []
    for c in picks:
        t0 = time.time()
        df = score_region(dna, ds, row, c, a.workers, v)
        dt = time.time() - t0
        rates.append(dt / df.variant_id.nunique())
        tracks = df.drop_duplicates(["output_type", "track_name", "track_strand"])
        lines.append(f"{ds} {row.region} {c}: {dt:.0f}s, {df.variant_id.nunique()} variants, {len(tracks)} tracks "
                     f"({tracks.groupby(['output_type', 'imputation_mode']).size().to_dict()})")
        print(lines[-1], flush=True)
    if ds == "neuron":
        from alphagenome.data import genome
        p0 = int(v[v.region == row.region].pos.min())
        ism = genome.Interval(chromosome=row.chrom, start=p0 - 1, end=p0 + 9)
        a_df = score_ism(dna, row, picks[0], a.workers, ism=ism)
        snvs = a_df.variant_id.drop_duplicates().str.extract(r"^(?P<chrom>[^:]+):(?P<pos>\d+):(?P<ref>[ACGT])>(?P<alt>[ACGT])$")
        assert snvs.notna().all().all() and len(snvs) == 30, "unexpected ISM variant ids"
        b_df = score_list(dna, row, picks[0], a.workers, snvs.astype({"pos": int}))
        k = ["variant_id", "output_type", "track_name", "track_strand"]
        m = a_df.merge(b_df, on=k, suffixes=("_ism", "_one"))
        assert len(m) == len(a_df) == len(b_df), "ISM and per-variant scores cover different variants or tracks"
        diff = float(np.abs(m.raw_score_ism.astype(float) - m.raw_score_one.astype(float)).max())
        lines.append(f"per-variant vs ISM, {ism.end - ism.start} positions x 3: {len(m)} scores, max |diff| {diff:.3g} "
                     f"(< {CHECK_TOL}?) -> {'OK' if diff < CHECK_TOL else 'STOP: report before scoring'}")
        print(lines[-1], flush=True)
    test, _ = regions(ds, "test")
    n = int(test.calls_variants.sum()) * len(panel)
    h = float(np.mean(rates)) * n / 3600
    lines.append(f"mean {np.mean(rates):.4f}s per variant and condition, one call at a time (workers {a.workers}); "
                 f"test: {n} variants x conditions -> {h:.1f} h one call at a time, about {h / 2:.1f} h with "
                 f"--parallel 2 (the spec stops above {BUDGET_H:.0f} h for the three datasets together)")
    print(lines[-1])
    open(os.path.join(s.SPEED, f"{ds}.txt"), "w").write("\n".join(lines) + "\n")
    if ds == "neuron" and diff >= CHECK_TOL:
        raise SystemExit(1)


def part(ds, region, condition):
    return os.path.join(out_dir(ds), "parts", region, f"{s.slug(condition)}.tsv.gz")


def assemble(ds, row, panel, v):
    parts = [part(ds, row.region, c) for c in panel.condition]
    if not all(os.path.exists(p) for p in parts):
        return False
    d = pd.concat([pd.read_csv(p, sep="\t", low_memory=False) for p in parts], ignore_index=True)
    for e in row.elements.split(","):
        keys = set(v.key[v.pred_element == e])
        sub = d[d.variant_id.isin(keys)]
        missing = keys - set(sub.variant_id)
        assert not missing, f"{e}: {len(missing)} measured SNVs without a score (e.g. {sorted(missing)[:2]})"
        for name, x in [("AG2_ALL", sub), ("AG2", sub[sub.imputation_mode == "observed"])]:
            path = os.path.join(out_dir(ds), f"{e}__{name}.tsv.gz")
            x.to_csv(path + ".tmp", sep="\t", index=False, compression="gzip")
            os.replace(path + ".tmp", path)
    return True


def cmd_run(a):
    ds = a.dataset
    panel = pd.read_csv(panel_path(ds), sep="\t")
    reg, v = regions(ds, "test")
    rows = reg.set_index("region", drop=False)
    os.makedirs(out_dir(ds), exist_ok=True)
    todo = [(r, c) for r in reg.region for c in panel.condition if not os.path.exists(part(ds, r, c))]
    print(f"{ds}: {len(reg)} regions x {len(panel)} conditions; {len(todo)} calls to make", flush=True)
    dna = s.client()
    lock, done, t0 = threading.Lock(), [0], time.time()

    def one(task):
        region, c = task
        df = score_region(dna, ds, rows.loc[region], c, a.workers, v)
        path = part(ds, region, c)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        df.to_csv(path + ".tmp", sep="\t", index=False, compression="gzip")
        os.replace(path + ".tmp", path)
        with lock:
            done[0] += 1
            el = time.time() - t0
            print(f"{done[0]}/{len(todo)} {region} {c}: {len(df)} rows; {el / 60:.0f} min, "
                  f"about {el / done[0] * (len(todo) - done[0]) / 3600:.1f} h left", flush=True)

    failed = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.parallel) as ex:
        futs = {ex.submit(one, t): t for t in todo}
        for f in concurrent.futures.as_completed(futs):
            if f.exception() is not None:
                failed.append(futs[f])
                print(f"FAILED {futs[f]}: {f.exception()!r}", flush=True)
    complete = sum(assemble(ds, r, panel, v) for r in reg.itertuples())
    print(f"{ds}: assembled {complete}/{len(reg)} regions -> {out_dir(ds)}; failed calls {len(failed)}", flush=True)
    if failed or complete < len(reg):
        raise SystemExit(1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ["dry-run", "select", "speed", "run"]:
        p = sub.add_parser(name)
        p.add_argument("dataset", choices=sorted(DATASETS))
        if name in ("speed", "run"):
            p.add_argument("--workers", type=int, default=5, help="parallel requests within one call")
            p.add_argument("--parallel", type=int, default=2, help="region x condition calls at the same time")
    a = ap.parse_args()
    {"dry-run": cmd_dry_run, "select": cmd_select, "speed": cmd_speed, "run": cmd_run}[a.cmd](a)
