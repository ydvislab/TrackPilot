"""Optional: score every substitution of a region with AlphaGenome by in-silico mutagenesis.

AlphaGenome 1 (score_region): needs `pip install trackpilot[alphagenome]`. The calls are those of
pilot/scripts/alphagenome_score.py, which produced the paper's AlphaGenome predictions: 1-Mb context centred on the
region, the recommended CAGE, DNase and ATAC scorers, all human biosamples, default (distilled) checkpoint.

AlphaGenome 2 (score_region_ag2): needs `pip install trackpilot[alphagenome2]` (alphagenome >= 2.1, Python >= 3.11).
AlphaGenome 2 predicts for one condition (a tissue or cell type, given as an ontology CURIE such as EFO:0002067 for
K562) per request, so the region is scored once per condition. The calls and checks are those of
pilot/scripts/alphagenome2_score.py, which produced the paper's AlphaGenome 2 predictions: as for AlphaGenome 1, with
the client's 10-bp ISM requests; track names prefixed with the condition, and the imputation mode of every track kept.

Both need an API key in the environment variable ALPHAGENOME_API_KEY. The key is read from the environment only and
never printed or written; AlphaGenome's terms of use apply.
"""
from __future__ import annotations

import os
import sys
import time

import pandas as pd


def score_region(region, outputs=("CAGE", "DNASE", "ATAC"), chunk_bp=100, model_version="ALL_FOLDS",
                 seq_len="SEQUENCE_LENGTH_1MB"):
    """Tidy scores (one row per variant x track) for every substitution in `region` ('chrom:start-end', 1-based,
    inclusive, GRCh38)."""
    from alphagenome.data import genome
    from alphagenome.models.v1 import dna_client, variant_scorers

    key = os.environ.get("ALPHAGENOME_API_KEY")
    if not key:
        raise SystemExit("set ALPHAGENOME_API_KEY (see https://github.com/google-deepmind/alphagenome)")
    chrom, span = region.split(":")
    start, end = (int(x.replace(",", "")) for x in span.split("-"))
    scorers = [variant_scorers.RECOMMENDED_VARIANT_SCORERS[k] for k in outputs]
    client = dna_client.create(key, model_version=dna_client.ModelVersion[model_version])
    interval = genome.Interval(chromosome=chrom, start=start - 1, end=end).resize(
        dna_client.SUPPORTED_SEQUENCE_LENGTHS[seq_len])
    parts = []
    for s in range(start, end + 1, chunk_bp):
        e = min(s + chunk_bp - 1, end)
        t0 = time.time()
        scores = client.score_ism_variants(interval=interval, ism_interval=genome.Interval(chromosome=chrom,
                                           start=s - 1, end=e), variant_scorers=scorers,
                                           organism=dna_client.Organism.HOMO_SAPIENS, progress_bar=False)
        # score_ism_variants does not record which scorer produced each AnnData (alphagenome 0.10.0): attach them
        # by position and check that each position keeps one track set
        names_at = {}
        for per_variant in scores:
            assert len(per_variant) == len(scorers)
            for i, ad in enumerate(per_variant):
                ad.uns["variant_scorer"] = scorers[i]
                names = tuple(ad.var["name"]) if "name" in ad.var else tuple(ad.var.index)
                assert names_at.setdefault(i, names) == names, f"scorer {i}: track set differs between variants"
        parts.append(variant_scorers.tidy_scores(scores))
        print(f"  {chrom}:{s}-{e}: {time.time() - t0:.0f}s", flush=True)
    df = pd.concat(parts, ignore_index=True)
    df["variant_id"] = df.variant_id.astype(str)          # e.g. chr11:5227002:G>A
    return df


# AlphaGenome 2 -------------------------------------------------------------------------------------------------------

AG2_COLUMNS = ["variant_id", "output_type", "track_name", "track_strand", "imputation_mode", "biosample_name",
               "biosample_type", "biosample_curie", "raw_score"]
LIST_HINT = "trackpilot score-alphagenome --model 2 --list-conditions -o conditions.tsv lists them"


def _client_v2(model_version="ALL_FOLDS"):
    from alphagenome.models.v2 import dna_client
    key = os.environ.get("ALPHAGENOME_API_KEY", "").strip()
    if not key:
        raise SystemExit("set ALPHAGENOME_API_KEY (see https://github.com/google-deepmind/alphagenome)")
    return dna_client.create(key, model_version=dna_client.ModelVersion[model_version])


def supported_conditions(model_version="ALL_FOLDS"):
    """AlphaGenome 2's human conditions (column `condition`, e.g. EFO:0002067), their biosample name and type, and the
    imputation mode of each output type (columns cage, dnase, atac, ...): observed, imputed_supported or
    imputed_exploratory. One API call."""
    return _client_v2(model_version).supported_conditions()


def _with_retry(fn, what, tries=7):
    """Retry on quota and transient server errors, waiting 15 s, 30 s, ... (at most 10 min) between tries."""
    import grpc
    transient = (grpc.StatusCode.RESOURCE_EXHAUSTED, grpc.StatusCode.UNAVAILABLE, grpc.StatusCode.DEADLINE_EXCEEDED,
                 grpc.StatusCode.INTERNAL)
    for i in range(tries):
        try:
            return fn()
        except grpc.RpcError as e:
            code = e.code() if hasattr(e, "code") else None
            if code not in transient or i == tries - 1:
                raise
            wait = min(600, 15 * 2 ** i)
            print(f"  {what}: {code.name}, retry in {wait}s", file=sys.stderr, flush=True)
            time.sleep(wait)


def _check_conditions(table, conditions, outputs, observed_only):
    """Stop before any scoring if a condition is not supported or, when only observed tracks are kept, has no
    observed output among `outputs`."""
    table = table.drop_duplicates("condition").set_index("condition")
    unknown = [c for c in conditions if c not in table.index]
    if unknown:
        raise SystemExit(f"not AlphaGenome 2 conditions: {', '.join(unknown)} ({LIST_HINT})")
    if observed_only:
        cols = [o.lower() for o in outputs if o.lower() in table]
        none = [c for c in conditions if not (table.loc[c, cols] == "observed").any()]
        if none:
            raise SystemExit(f"no observed {', '.join(outputs)} output for {', '.join(none)}: name other conditions "
                             f"({LIST_HINT}) or pass --all-tracks to keep imputed tracks")


def _score_ag2(client, interval, ism, condition, scorers, workers):
    """ISM of `ism` for one condition (the client sends 10-bp requests, `workers` at a time), checked and tidied as in
    pilot/scripts/alphagenome2_score.py."""
    from alphagenome.models.v2 import variant_scorers
    what = f"{condition} {ism.chromosome}:{ism.start + 1}-{ism.end}"
    scores = _with_retry(lambda: client.score_ism_variants(interval=interval, ism_interval=ism, condition=condition,
                                                           variant_scorers=scorers, progress_bar=False,
                                                           max_workers=workers), what)
    # three substitutions per position; for each scorer, every variant carries the same tracks and is tagged with it
    if len(scores) != 3 * ism.width:
        raise RuntimeError(f"{what}: {len(scores)} variants scored, expected {3 * ism.width}")
    for k, sc in enumerate(scorers):
        sets = {tuple(per_variant[k].var["name"]) for per_variant in scores}
        if len(sets) != 1:
            raise RuntimeError(f"{what}: scorer {k} has {len(sets)} different track sets")
        if not all(per_variant[k].uns["variant_scorer"] == sc for per_variant in scores):
            raise RuntimeError(f"{what}: scores of scorer {k} are tagged with another scorer")
    df = variant_scorers.tidy_scores(scores, stringify_objects=True)
    for c in AG2_COLUMNS:
        if c not in df:
            df[c] = ""
    df = df[AG2_COLUMNS].copy()
    df["condition"] = condition
    # equally named tracks of different conditions stay apart
    df["track_name"] = condition + "|" + df.track_name.astype(str)
    return df


def score_region_ag2(region, conditions, outputs=("CAGE", "DNASE", "ATAC"), observed_only=True, chunk_bp=100,
                     workers=5, model_version="ALL_FOLDS", seq_len="SEQUENCE_LENGTH_1MB"):
    """Tidy AlphaGenome 2 scores (one row per variant x track) for every substitution in `region` ('chrom:start-end',
    1-based, inclusive, GRCh38), for each of `conditions` (ontology CURIEs as in supported_conditions(), e.g.
    'EFO:0002067' for K562).

    Columns: variant_id, output_type, track_name ('<condition>|<AlphaGenome track name>'), track_strand,
    imputation_mode, biosample_name, biosample_type, biosample_curie, raw_score and condition. With observed_only (the
    default, as in the paper's primary analysis) only tracks whose imputation_mode is 'observed' are kept.
    """
    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client, variant_scorers

    conditions = list(dict.fromkeys(c.strip() for c in conditions if c and c.strip()))
    if not conditions:
        raise SystemExit("AlphaGenome 2 predicts for one condition per request: name at least one, e.g. "
                         f"--condition EFO:0002067 for K562 ({LIST_HINT})")
    chrom, span = region.split(":")
    start, end = (int(x.replace(",", "")) for x in span.split("-"))
    scorers = [variant_scorers.RECOMMENDED_VARIANT_SCORERS[k] for k in outputs]
    client = _client_v2(model_version)
    _check_conditions(client.supported_conditions(), conditions, outputs, observed_only)
    interval = genome.Interval(chromosome=chrom, start=start - 1, end=end).resize(
        dna_client.SUPPORTED_SEQUENCE_LENGTHS[seq_len])
    parts = []
    for c in conditions:
        for s in range(start, end + 1, chunk_bp):
            e = min(s + chunk_bp - 1, end)
            t0 = time.time()
            parts.append(_score_ag2(client, interval, genome.Interval(chromosome=chrom, start=s - 1, end=e), c,
                                    scorers, workers))
            print(f"  {c} {chrom}:{s}-{e}: {time.time() - t0:.0f}s", file=sys.stderr, flush=True)
    df = pd.concat(parts, ignore_index=True)
    tracks = df.drop_duplicates(["output_type", "track_name", "track_strand"])
    for c in conditions:
        t = tracks[tracks.condition == c]
        modes = ", ".join(f"{n} {m}" for m, n in t.imputation_mode.value_counts().items())
        print(f"{c} ({t.biosample_name.iloc[0] if len(t) else '?'}): {len(t)} tracks ({modes})", file=sys.stderr)
    if observed_only:
        df = df[df.imputation_mode == "observed"].reset_index(drop=True)
        missing = [c for c in conditions if c not in set(df.condition)]
        if len(df) == 0:
            raise SystemExit("no observed track in the scores: pass --all-tracks to keep imputed tracks")
        if missing:
            print(f"warning: no observed track for {', '.join(missing)}", file=sys.stderr)
        print(f"kept the {df.drop_duplicates(['output_type', 'track_name', 'track_strand']).shape[0]} observed tracks"
              " (--all-tracks keeps imputed tracks too)", file=sys.stderr)
    return df
