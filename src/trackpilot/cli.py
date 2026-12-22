"""Command-line interface.

  trackpilot demo     [-o trackpilot-demo]       the example, offline: validate, suggest, predict and a report
  trackpilot validate PREDICTIONS [LABELS] --anchor K562    check the inputs without running anything
  trackpilot suggest  PREDICTIONS -k 8 --anchor K562 [--pool pool.txt] [-o panel.tsv] [--record run.json]
  trackpilot predict  PREDICTIONS LABELS --anchor K562 [-o predictions.tsv] [--posterior tracks.tsv] [--report r.html]
                      [--record run.json]
  trackpilot score-alphagenome --region chr11:5227000-5228000 -o predictions.tsv.gz    (needs ALPHAGENOME_API_KEY)
  trackpilot score-alphagenome --model 2 --condition EFO:0002067 --region chr11:5227000-5228000 -o predictions.tsv.gz
  trackpilot score-alphagenome --model 2 --list-conditions -o conditions.tsv
  trackpilot ask "check scores.tsv and measured.tsv" [--preview | --run] [--llm]   one sentence (Chinese or English)
                      to a command above: shows the standard command, runs it only with --run
  trackpilot config init --url https://api.example.com/v1 --model NAME [--key-env VAR | --no-key]   the optional
                      language service for ask --llm; trackpilot config show; trackpilot config check
"""
from __future__ import annotations

import argparse
import sys
import time

import numpy as np
import pandas as pd

from . import __version__
from .core import ANCHOR, SIGNAL_P, TrackPilot
from .io import OUTPUTS, match_tracks, read_labels, read_predictions, read_table, split_list
from .validation import Issue, check_anchor, check_ids, check_labels, file_format, summarize_predictions, \
    validate


def _say(issues, file=None):
    for i in issues:
        print(i.text(), file=file or sys.stderr)


def _stop(issues, what):
    """Print the errors that stop a command and exit with status 1."""
    _say(issues)
    print(f"trackpilot {what}: stopped (see the errors above; trackpilot validate checks the inputs)", file=sys.stderr)
    raise SystemExit(1)


def _common(sp):
    sp.add_argument("predictions", help="predicted effects: long TSV (variant_id, track_name, raw_score, ...) or wide")
    sp.add_argument("--anchor", default="", help="keywords naming the cell type in track metadata, ';'-separated "
                    "(e.g. 'K562' or 'liver;hepatocyte'); their tracks' mean becomes the anchor hypothesis")
    sp.add_argument("--anchor-biosamples", default="", help="exact biosample names added to the anchor")
    sp.add_argument("--exclude", default="", help="keywords of tracks to leave out (simulate an unprofiled cell type)")
    sp.add_argument("--outputs", default=",".join(OUTPUTS), help="output types to use (long input only)")
    sp.add_argument("--anchor-prior", type=float, default=0.95, help="prior mass of the anchor (paper: 0.95)")


def _pilot(a, what):
    t0 = time.time()
    outputs = split_list(a.outputs)
    try:
        table = read_table(a.predictions)
        X, meta = read_predictions(table, outputs)
    except Exception:
        rep = validate(a.predictions, outputs=outputs)      # the reason, with the next step
        if rep.errors:
            _stop(rep.errors, what)
        raise
    anchor = match_tracks(meta, split_list(a.anchor), split_list(a.anchor_biosamples))
    exclude = match_tracks(meta, split_list(a.exclude)) if a.exclude else None
    no_hit = bool(a.anchor or a.anchor_biosamples) and not anchor.any()
    base, issues = check_anchor(X, meta, a.anchor, a.anchor_biosamples, a.exclude, a.anchor_prior,
                                _tracks_all(table, outputs) if no_hit else None, outputs)
    if [i for i in issues if i.level == "error"]:
        _stop(issues, what)
    try:
        tp = TrackPilot(X, anchor if anchor.any() else None, exclude, anchor_prior=a.anchor_prior)
    except Exception:
        rep = validate(a.predictions, outputs=outputs, anchor=a.anchor, anchor_biosamples=a.anchor_biosamples,
                       exclude=a.exclude, anchor_prior=a.anchor_prior)
        if rep.errors:
            _stop(rep.errors, what)
        raise
    T = len(tp.tracks)
    msg = f"{len(tp.variants)} variants, {T} tracks in {len(np.unique(tp.families[:T]))} families"
    msg += (f"; anchor = mean of {tp.n_anchor_tracks} matched tracks" if tp.n_anchor_tracks else
            f"; no anchor ({base['reason']}): equal prior weight on each track family")
    print(msg, file=sys.stderr)
    _say([i for i in issues if i.level != "note"])
    info = dict(file=a.predictions, **file_format(a.predictions), **summarize_predictions(table, X, outputs),
                n_tracks_used=T, n_tracks_left_out=len(tp.dropped), n_excluded=base["n_excluded"])
    return tp, meta, t0, dict(predictions=info, anchor=base)


def _tracks_all(table, outputs):
    """The tracks of every output type of a long table (to tell why an --anchor keyword matched nothing)."""
    if "raw_score" in table and "output_type" in table and outputs and not table.output_type.isin(outputs).all():
        return table.drop_duplicates(["output_type", "track_name"])
    return None


def _labels(path, column, variants, predictions, what, duplicates="error"):
    """Check a label file against the predictions; stop on errors, print warnings. Returns (summary, matching)."""
    summary, issues, y = check_labels(path, column, duplicates)
    if y is None:
        _stop([i for i in issues if i.level == "error"], what)
    matching, more = check_ids(variants, y, predictions, path, few_warning=what == "predict")
    issues += more
    if [i for i in issues if i.level == "error"]:
        _stop([i for i in issues if i.level == "error"], what)
    _say([i for i in issues if i.level == "warning"])
    return summary, matching


def suggest(a):
    tp, _, t0, info = _pilot(a, "suggest")
    pool = None
    if a.pool:
        pool = [v for v in pd.read_csv(a.pool, sep="\t", header=None)[0].astype(str) if v != "variant_id"]
        known = set(tp.variants.astype(str))
        missing = [v for v in pool if v not in known]
        if missing:
            _stop([Issue("error", a.pool, f"{len(missing)} of {len(pool)} variant ids are not in {a.predictions}",
                         "remove them from the pool or check the id format", missing[:5])], "suggest")
    measured = None
    if a.measured:
        info["labels"], info["matching"] = _labels(a.measured, None, tp.variants, a.predictions, "suggest",
                                                   duplicates="warning")
        if info["matching"]["n_unmatched"]:
            _stop([Issue("error", a.measured, f"{info['matching']['n_unmatched']} measured variant(s) are not in "
                         f"{a.predictions}", "remove them from the file or check the id format",
                         info["matching"]["unmatched"][:5])], "suggest")
        measured = read_labels(a.measured)
    panel = tp.suggest(a.k, pool, measured)
    out = pd.DataFrame(dict(order=np.arange(1, len(panel) + 1), variant_id=panel))
    out.to_csv(a.out or sys.stdout, sep="\t", index=False)
    if a.record:
        from .record import build_record, write_record
        inputs = dict(predictions=info["predictions"], measured=info.get("labels"),
                      pool=dict(file=a.pool) if a.pool else None)
        write_record(a.record, build_record(a, "suggest", inputs, dict(panel=a.out, record=a.record),
                                            dict(panel=list(map(str, panel)), anchor=info["anchor"]["baseline"])))
    print(f"pilot panel of {len(panel)} variants ({time.time() - t0:.1f}s)", file=sys.stderr)


def predict(a):
    tp, meta, t0, info = _pilot(a, "predict")
    info["labels"], info["matching"] = _labels(a.labels, a.column, tp.variants, a.predictions, "predict")
    y = read_labels(a.labels, a.column)
    y = y[y.index.isin(tp.variants)]
    fit = tp.fit(y)
    p = tp.signal_check(y)
    fallback = p > a.check_p
    checked = (tp.prior_prediction() if fallback else fit.predict()).rename("prediction_checked")
    out = pd.concat([fit.predict(), checked, fit.predict_no_offset(), fit.predict_map(), tp.prior_prediction(),
                     y.rename("measured")], axis=1)
    # the fallback is the label-free default in standardised track units: a ranking score, not a calibrated effect
    out["checked_source"] = "default_ranking_score" if fallback else "posterior_average"
    out.index.name = "variant_id"
    out.to_csv(a.out or sys.stdout, sep="\t", float_format="%.6g")
    post = posterior_table(tp, fit, meta)
    if a.posterior:
        post.to_csv(a.posterior, sep="\t", index=False, float_format="%.6g")
    column = info["labels"]["column"]
    info["check"] = dict(p=p, threshold=a.check_p, fallback=bool(fallback), checked_source=out.checked_source.iloc[0])
    info["note"] = getattr(a, "note", "")
    if a.record:
        from .record import build_record, write_record
        results = dict(applicability_check_p=p, check_p=a.check_p, checked_source=out.checked_source.iloc[0],
                       n_variants=len(out), n_measured=int(y.notna().sum()), leading_hypothesis=fit.map_hypothesis)
        info["record"] = build_record(a, "predict", dict(predictions=info["predictions"], labels=info["labels"]),
                                      dict(predictions=a.out, posterior=a.posterior, report=a.report,
                                           record=a.record), results, column, info["note"])
        write_record(a.record, info["record"])
    if a.report:
        from .report import write_report
        write_report(a.report, tp, fit, post, out, context=info)
    verdict = ("the labels fit no track better than shuffled labels: prediction_checked is the label-free default, a "
               "ranking score in standardised track units, not a calibrated effect" if fallback
               else "the labels fit the tracks better than shuffled labels: prediction_checked is the posterior average")
    print(summary(tp, fit, post) + f"\napplicability check P = {p:.2f} ({verdict})\n({time.time() - t0:.1f}s)",
          file=sys.stderr)


def posterior_table(tp, fit, meta):
    m = meta.reindex(tp.hypotheses)
    if ANCHOR in tp.hypotheses:
        m.loc[ANCHOR, "biosample_name"] = f"mean of {tp.n_anchor_tracks} matched tracks"
    post = pd.DataFrame(dict(hypothesis=tp.hypotheses, weight=fit.weights, family=tp.families,
                             intercept=fit.intercept, slope=fit.slope))
    post["family_weight"] = post.groupby("family").weight.transform("sum")
    for c in ["output_type", "biosample_name"]:
        if c in m:
            post[c] = m[c].to_numpy()
    return post.sort_values("weight", ascending=False)


def summary(tp, fit, post):
    fam = post.groupby("family").weight.sum().sort_values(ascending=False)
    top = post[post.family == fam.index[0]].iloc[0]
    lines = [f"leading track family: {top.get('biosample_name', top.hypothesis)} ({fam.iloc[0]:.2f} of the posterior;"
             f" top hypothesis {top.hypothesis})",
             f"track families holding 90% of the posterior: {int(np.searchsorted(fam.cumsum().to_numpy(), 0.9)) + 1}"]
    if ANCHOR in tp.hypotheses:
        lines.append(f"anchor weight: {float(post.weight[post.hypothesis == ANCHOR].iloc[0]):.2f}")
    return "\n".join(lines)


def score_alphagenome(a):
    if a.model == 1:
        only_2 = [f for f, v in [("--condition", a.condition), ("--list-conditions", a.list_conditions),
                                 ("--all-tracks", a.all_tracks), ("--workers", a.workers)] if v]
        if only_2:
            a.parser.error(f"{', '.join(only_2)}: AlphaGenome 2 only (add --model 2)")
    if a.model == 2 and a.list_conditions:
        from .alphagenome import supported_conditions
        conds = supported_conditions()
        conds.to_csv(a.out, sep="\t", index=False)
        print(f"wrote {len(conds)} AlphaGenome 2 conditions to {a.out}", file=sys.stderr)
        return
    if not a.region:
        a.parser.error("the following arguments are required: --region")
    if a.model == 1:
        from .alphagenome import score_region
        df = score_region(a.region, split_list(a.outputs), a.chunk_bp)
    else:
        from .alphagenome import score_region_ag2
        conditions = [c for arg in a.condition or [] for c in split_list(arg)]
        df = score_region_ag2(a.region, conditions, split_list(a.outputs), observed_only=not a.all_tracks,
                              chunk_bp=a.chunk_bp, workers=a.workers or 5)
    df.to_csv(a.out, sep="\t", index=False)
    print(f"wrote {len(df)} rows to {a.out}", file=sys.stderr)


def validate_cmd(a):
    rep = validate(a.predictions, a.labels, column=a.column, anchor=a.anchor, anchor_biosamples=a.anchor_biosamples,
                   exclude=a.exclude, outputs=split_list(a.outputs), anchor_prior=a.anchor_prior)
    print(rep.format())
    if a.unmatched and rep.matching:
        pd.DataFrame(dict(variant_id=rep.matching["unmatched"])).to_csv(a.unmatched, sep="\t", index=False)
        print(f"wrote the {len(rep.matching['unmatched'])} unmatched variant ids to {a.unmatched}")
    if not rep.ok:
        raise SystemExit(1)


def demo_cmd(a):
    from .demo import run_demo
    run_demo(a.out, overwrite=a.overwrite)


def ask_cmd(a):
    from .dispatch import ask
    code = ask(" ".join(a.request), mode="preview" if a.preview else "run" if a.run else "show", llm=a.llm)
    if code:
        raise SystemExit(code)


def _show_config(cfg, path):
    from .config import key_state
    llm = cfg["llm"]
    print(f"configuration: {path}")
    print(f"  service: {llm['url']} (OpenAI-compatible chat completions)")
    print(f"  model:   {llm['model']}")
    if llm["key_env"]:
        print(f"  key:     read from the environment variable {llm['key_env']} ({key_state(llm)}); the key itself is "
              "never stored")
    else:
        print("  key:     none (no key is sent)")
    print(f"  timeout: {llm['timeout']:g} s")


def config_cmd(a):
    from .config import DEFAULT_KEY_ENV, DEFAULT_TIMEOUT, ConfigError, config_path, load_config, save_config
    try:
        if a.action == "init":
            if not a.url or not a.model:
                raise ConfigError("config init needs --url and --model, e.g. trackpilot config init --url "
                                  "https://api.example.com/v1 --model NAME")
            if a.no_key and a.key_env:
                raise ConfigError("give --key-env or --no-key, not both")
            llm = dict(url=a.url, model=a.model, key_env="" if a.no_key else (a.key_env or DEFAULT_KEY_ENV),
                       timeout=DEFAULT_TIMEOUT if a.timeout is None else a.timeout)
            path = save_config(llm, overwrite=a.overwrite)
            print(f"wrote {path}")
            cfg = load_config(path)
            _show_config(cfg, path)
            if cfg["llm"]["key_env"]:
                print(f"next: set {cfg['llm']['key_env']} to your key in the shell, then run trackpilot config check")
            else:
                print("next: trackpilot config check")
            return
        given = [f for f, v in [("--url", a.url), ("--model", a.model), ("--key-env", a.key_env),
                                ("--no-key", a.no_key), ("--timeout", a.timeout), ("--overwrite", a.overwrite)] if v]
        if given:
            raise ConfigError(f"{', '.join(given)} only go with trackpilot config init")
        path = config_path()
        cfg = load_config(path)
        if cfg is None:
            raise ConfigError(f"no language service is configured ({path} does not exist); write it with "
                              "trackpilot config init --url ADDRESS --model NAME")
        if a.action == "show":
            _show_config(cfg, path)
            return
        from .llm import ServiceError, check_connection
        try:
            seconds, reply = check_connection(cfg["llm"])
        except ServiceError as e:
            print(f"trackpilot config check: connection failed ({e.kind}): {e.en}", file=sys.stderr)
            raise SystemExit(3) from None
        print(f"connection OK: {cfg['llm']['url']}, model {cfg['llm']['model']}, answered in {seconds:.1f} s "
              f"({reply!r})")
    except ConfigError as e:
        print(f"trackpilot config: {e}", file=sys.stderr)
        raise SystemExit(1) from None


def build_parser():
    ap = argparse.ArgumentParser(prog="trackpilot", description="Choose which genomic foundation-model tracks to "
                                 "trust for a cell type from a few measured variants.")
    ap.add_argument("--version", action="version", version=f"trackpilot {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("demo", help="run the bundled example offline: validate, suggest, predict and an HTML report")
    d.add_argument("-o", "--out", default="trackpilot-demo", help="folder for the demo's files (default: "
                   "trackpilot-demo); it must not hold files yet, unless --overwrite is given")
    d.add_argument("--overwrite", action="store_true", help="replace the demo's files in an existing folder")
    d.set_defaults(func=demo_cmd)
    v = sub.add_parser("validate", help="check the input files and the options, without running anything")
    _common(v)
    v.add_argument("labels", nargs="?", default=None, help="measured effects to check against the predictions "
                   "(optional)")
    v.add_argument("--column", default=None, help="label column (default: effect, else the second column)")
    v.add_argument("--unmatched", default="", help="write the labelled variant ids not found in the predictions here")
    v.set_defaults(func=validate_cmd)
    s = sub.add_parser("suggest", help="choose the pilot panel: the variants to measure")
    _common(s)
    s.add_argument("-k", type=int, default=8, help="panel size (paper: 8)")
    s.add_argument("--pool", default="", help="file of variant ids that can be measured (default: all)")
    s.add_argument("--measured", default="", help="labels already measured (variant_id, effect): suggest k more")
    s.add_argument("-o", "--out", default="")
    s.add_argument("--record", default="", help="write a run record (JSON: versions, parameters, inputs, outputs, "
                   "the command to reproduce the run) here")
    s.set_defaults(func=suggest)
    p = sub.add_parser("predict", help="posterior over tracks and predictions for every variant")
    _common(p)
    p.add_argument("labels", help="measured effects: TSV/CSV with variant_id and effect")
    p.add_argument("--column", default=None, help="label column (default: effect, else the second column)")
    p.add_argument("-o", "--out", default="", help="predictions per variant (default: stdout)")
    p.add_argument("--posterior", default="", help="write the posterior over tracks here")
    p.add_argument("--report", default="", help="write an HTML report here")
    p.add_argument("--record", default="", help="write a run record (JSON: versions, parameters, random seed, inputs, "
                   "outputs, the command to reproduce the run) here")
    p.add_argument("--check-p", type=float, default=SIGNAL_P, help="applicability check: fall back to the default "
                   f"when the permutation P exceeds this (paper: {SIGNAL_P}; 0.2 is stricter, for assays that may be "
                   "weak)")
    p.set_defaults(func=predict)
    g = sub.add_parser("score-alphagenome", help="score every substitution of a region with AlphaGenome (ISM)")
    g.add_argument("--region", help="chrom:start-end, 1-based inclusive, GRCh38 (required unless --list-conditions)")
    g.add_argument("--outputs", default=",".join(OUTPUTS))
    g.add_argument("--chunk-bp", type=int, default=100)
    g.add_argument("-o", "--out", required=True)
    g.add_argument("--model", type=int, choices=[1, 2], default=1, help="AlphaGenome 1 (default: every human "
                   "biosample at once) or AlphaGenome 2 (one condition per request; needs trackpilot[alphagenome2])")
    g.add_argument("--condition", action="extend", nargs="+", metavar="CURIE", help="--model 2: condition(s) to "
                   "score, as ontology CURIEs (e.g. EFO:0002067 for K562); the region is scored once per condition")
    g.add_argument("--list-conditions", action="store_true", help="--model 2: write the supported conditions and "
                   "the imputation mode of each output type to -o, and stop")
    g.add_argument("--all-tracks", action="store_true", help="--model 2: keep imputed tracks too (imputed_supported, "
                   "imputed_exploratory); default: observed tracks only, as in the paper's primary analysis")
    g.add_argument("--workers", type=int, default=None, help="--model 2: parallel 10-bp ISM requests (default 5)")
    g.set_defaults(func=score_alphagenome, parser=g)
    k = sub.add_parser("ask", help="one sentence, in Chinese or English, to the matching command: checking files, "
                       "explaining an option or a report, suggest or predict; shows the command and runs nothing "
                       "unless --run is given")
    k.add_argument("request", nargs="+", help="the request, in quotes (e.g. \"check scores.tsv and measured.tsv\")")
    mode = k.add_mutually_exclusive_group()
    mode.add_argument("--preview", action="store_true", help="show only the standard command (or what is missing)")
    mode.add_argument("--run", action="store_true", help="run the command after showing it")
    k.add_argument("--llm", action="store_true", help="read the request with the language service set up by "
                   "trackpilot config instead of the local rules; only the sentence (file and folder names replaced "
                   "by aliases) and the option definitions are sent, and the reading is checked as the local rules' is")
    k.set_defaults(func=ask_cmd)
    c = sub.add_parser("config", help="the optional language service for ask --llm: init writes the settings (never "
                       "the key), show prints them, check sends one short test request")
    c.add_argument("action", choices=["init", "show", "check"], help="init: write the settings; show: print them; "
                   "check: send one short request and report whether the service answers (and how fast)")
    c.add_argument("--url", help="init: the service address, e.g. https://api.example.com/v1 or "
                   "http://localhost:11434/v1 (OpenAI-compatible chat completions)")
    c.add_argument("--model", help="init: the model name the service knows")
    c.add_argument("--key-env", default=None, help="init: the NAME of the environment variable that holds the key "
                   "(default TRACKPILOT_LLM_API_KEY; never ALPHAGENOME_API_KEY). The key itself is never stored")
    c.add_argument("--no-key", action="store_true", help="init: the service needs no key (e.g. a local server)")
    c.add_argument("--timeout", type=float, default=None, help="init: seconds to wait for an answer (default 30)")
    c.add_argument("--overwrite", action="store_true", help="init: replace an existing configuration")
    c.set_defaults(func=config_cmd)
    return ap


def main(argv=None):
    a = build_parser().parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    main()
