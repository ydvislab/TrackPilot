"""The report's first section and the run record, on a normal run and on a fallback to the default: the report
agrees with the predictions table (values, source, unit), the record reruns to the same files, and every file name
and user-given text is escaped."""
import hashlib
import json
import os
import re

import numpy as np
import pandas as pd
import pytest

from trackpilot import TrackPilot, read_labels, read_predictions
from trackpilot.cli import main, posterior_table
from trackpilot.demo import example_files
from trackpilot.report import write_report

PRED, MEAS = map(str, example_files())


def run(tmp, labels, *extra):
    out = {k: str(tmp / f) for k, f in [("o", "pred.tsv"), ("posterior", "post.tsv"), ("report", "report.html"),
                                         ("record", "run.json")]}
    main(["predict", PRED, labels, "-o", out["o"], "--posterior", out["posterior"], "--report", out["report"],
          "--record", out["record"], *extra])
    preds = pd.read_csv(out["o"], sep="\t")
    report = open(out["report"], encoding="utf-8").read()
    record = json.load(open(out["record"], encoding="utf-8"))
    return preds, report, record, out


def text(html):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", html))


@pytest.fixture(scope="module")
def panel_labels(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("labels")
    main(["suggest", PRED, "-k", "8", "-o", str(tmp / "panel.tsv")])
    ids = pd.read_csv(tmp / "panel.tsv", sep="\t").variant_id
    lab = read_labels(MEAS).loc[ids].reset_index()
    lab.to_csv(tmp / "measured.tsv", sep="\t", index=False)
    noise = pd.DataFrame(dict(variant_id=ids, effect=np.round(np.random.default_rng(0).normal(size=len(ids)), 4)))
    noise.to_csv(tmp / "noise.tsv", sep="\t", index=False)
    return str(tmp / "measured.tsv"), str(tmp / "noise.tsv")


@pytest.mark.parametrize("case", ["normal", "fallback"])
def test_report_agrees_with_the_table(tmp_path, panel_labels, case):
    labels = panel_labels[0] if case == "normal" else panel_labels[1]
    preds, report, record, _ = run(tmp_path, labels)
    t = text(report)
    source = preds.checked_source.unique()
    assert len(source) == 1 and source[0] == record["results"]["checked_source"]
    assert f"checked_source = {source[0]}" in t
    p = record["results"]["applicability_check_p"]
    assert f"P = {p:.3f} with {int(preds.measured.notna().sum())} measured variants" in t
    assert f"{len(preds)} variants" in t and f"{int(preds.measured.notna().sum())} valid measurements used" in t
    assert "1. What data was used" in t and "2. Which column to read" in t and "3. How far to trust it" in t
    assert "column effect (the column named effect)" in t and "72000 rows read, 72000 kept" in t
    assert "No accuracy is shown for the unmeasured variants" in t
    assert "Spearman" not in report and "in-sample" not in report     # removed: it read as an accuracy
    if case == "normal":
        assert p <= 0.5 and source[0] == "posterior_average"
        assert (preds.prediction_checked == preds.prediction).all()
        assert "in this run it equals prediction" in t and "on the scale of your labels (column effect)" in t
        assert "is the default ranking score" not in t
    else:
        assert p > 0.5 and source[0] == "default_ranking_score"
        assert (preds.prediction_checked == preds.prior_prediction).all()
        assert "In this run, prediction_checked is the default ranking score" in t
        assert "Its unit is standardised track units" in t and "not as an effect size" in t


def test_report_invents_no_accuracy(tmp_path_factory, panel_labels):
    _, report, _, _ = run(tmp_path_factory.mktemp("run"), panel_labels[0])   # (a folder named after no test)
    t = text(report).lower()
    assert "accuracy" in t
    for m in re.finditer(r"accuracy", t):           # every mention says what accuracy is not, or how to get one
        window = t[max(0, m.start() - 80):m.end() + 40]
        assert re.search(r"\bnot\b|\bno accuracy\b|estimate", window), window
    assert not re.search(r"accura\w*\s*[:=]?\s*\d", t)      # no number next to it
    assert "spearman" not in t and "in-sample" not in t       # nor a correlation on the variants used for the fit


def test_record_reruns_to_the_same_outputs(tmp_path, panel_labels):
    preds, _, rec, out = run(tmp_path, panel_labels[0], "--anchor", "lung", "--exclude", "dermis")
    assert rec["trackpilot"] and rec["python"] and set(rec["packages"]) == {"numpy", "pandas", "scipy"}
    assert rec["parameters"]["anchor"] == "lung" and rec["parameters"]["column"] == "effect"
    assert rec["parameters"]["anchor_prior"] == 0.95 and rec["parameters"]["check_p"] == 0.5
    assert rec["model"]["alpha"] == 0.1 and rec["model"]["transform"] == "asinh"
    assert rec["random"]["applicability_check"] == dict(seed=0, permutations=200)
    assert rec["inputs"]["predictions"]["sha256"] == hashlib.sha256(open(PRED, "rb").read()).hexdigest()
    assert rec["inputs"]["predictions"]["n_tracks_used"] == 110 and rec["inputs"]["labels"]["n_values"] == 8
    assert rec["outputs"]["predictions"]["sha256"] == hashlib.sha256(open(out["o"], "rb").read()).hexdigest()
    assert "--anchor lung" in rec["reproduce"] and "--column effect" in rec["reproduce"]
    # rerun the recorded command into another folder
    again = tmp_path / "again"
    again.mkdir()
    argv, swap = rec["argv"][1:], {v: str(again / os.path.basename(v)) for v in out.values()}
    main([swap.get(x, x) for x in argv])
    for k in ("predictions", "posterior"):
        new = hashlib.sha256(open(swap[rec["outputs"][k]["path"]], "rb").read()).hexdigest()
        assert new == rec["outputs"][k]["sha256"]


def test_record_holds_no_credentials(tmp_path, panel_labels):
    _, _, rec, out = run(tmp_path, panel_labels[0])
    assert set(rec) == {"trackpilot", "created", "python", "platform", "packages", "command", "working_directory",
                        "parameters", "model", "random", "inputs", "outputs", "results", "argv", "reproduce",
                        "credentials"}
    raw = open(out["record"], encoding="utf-8").read().lower()
    assert "api_key" not in raw and ".alphagenome" not in raw     # neither the variable nor the key file


def test_suggest_record(tmp_path):
    rec_path = tmp_path / "s.json"
    main(["suggest", PRED, "-k", "4", "--anchor", "lung", "-o", str(tmp_path / "p.tsv"), "--record", str(rec_path)])
    rec = json.load(open(rec_path, encoding="utf-8"))
    assert rec["command"] == "suggest" and rec["parameters"]["k"] == 4 and "no random numbers" in rec["random"]["note"]
    assert rec["results"]["panel"] == pd.read_csv(tmp_path / "p.tsv", sep="\t").variant_id.tolist()
    swap = {str(tmp_path / "p.tsv"): str(tmp_path / "p2.tsv"), str(rec_path): str(tmp_path / "s2.json")}
    main([swap.get(x, x) for x in rec["argv"][1:]])
    assert (tmp_path / "p.tsv").read_text() == (tmp_path / "p2.tsv").read_text()


def test_names_and_user_text_are_escaped(tmp_path, panel_labels):
    long = pd.read_csv(PRED, sep="\t")
    evil = "<script>alert(1)</script> & co"
    long = long.assign(biosample_name=long.biosample_name.where(long.biosample_name != "fibroblast of lung", evil),
                       track_name=long.track_name.str.replace("fibroblast of lung", "<b>lung</b>", regex=False))
    pred = tmp_path / "pred & co's.tsv"
    long.to_csv(pred, sep="\t", index=False)
    out = tmp_path / "r.html"
    main(["predict", str(pred), panel_labels[0], "--anchor", "<img src=x onerror=alert(1)>", "-o",
          str(tmp_path / "p.tsv"), "--report", str(out), "--record", str(tmp_path / "r.json")])
    html = out.read_text(encoding="utf-8")
    for raw in ["<script>", "<img src=x", "<b>lung</b>", "co's.tsv", "& co<"]:
        assert raw not in html, raw
    for escaped in ["&lt;script&gt;", "&lt;img src=x onerror=alert(1)&gt;", "&lt;b&gt;lung&lt;/b&gt;",
                    "pred &amp; co&#x27;s.tsv"]:
        assert escaped in html, escaped


def test_write_report_without_context(tmp_path, panel_labels):
    """The Python API (write_report without the command-line context) still works and answers the three questions."""
    X, meta = read_predictions(PRED)
    y = read_labels(panel_labels[0])
    tp = TrackPilot(X)
    fit = tp.fit(y)
    preds = pd.concat([fit.predict(), y.rename("measured")], axis=1)
    write_report(tmp_path / "r.html", tp, fit, posterior_table(tp, fit, meta), preds)
    t = text((tmp_path / "r.html").read_text(encoding="utf-8"))
    assert "1. What data was used" in t and "8 measured variants used" in t and "Read prediction" in t
    assert "Add --record run.json" in t
