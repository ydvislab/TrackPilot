"""trackpilot validate and the checks suggest and predict share (trackpilot.validation), on the example and on
hand-made broken files: what is read, what is merged or left out, and an error with a next step for each problem."""
import os

import numpy as np
import pandas as pd
import pytest

from trackpilot import TrackPilot, match_tracks, read_predictions, validate
from trackpilot.cli import main
from trackpilot.demo import example_files

PRED, MEAS = map(str, example_files())


@pytest.fixture(scope="module")
def long():
    return pd.read_csv(PRED, sep="\t")


@pytest.fixture(scope="module")
def labels():
    return pd.read_csv(MEAS, sep="\t")


def write(df, path, **kw):
    df.to_csv(path, sep="," if str(path).endswith((".csv", ".csv.gz")) else "\t", index=False, **kw)
    return str(path)


def levels(rep):
    return [(i.level, i.file) for i in rep.issues]


def assert_actionable(rep):
    """Every error names the file (or option), the reason and the next step."""
    for i in rep.errors:
        assert i.file and i.reason and i.hint, i


# ---- the example -------------------------------------------------------------------------------------------------

def test_example_passes(capsys):
    rep = validate(PRED, MEAS)
    assert rep.ok and not rep.issues
    p = rep.predictions
    assert (p["format"], p["separator"], p["compression"]) == ("long", "tab", "gzip")
    assert (p["rows_read"], p["rows_kept"], p["n_variants"], p["n_tracks"], p["n_tracks_usable"]) == \
        (72000, 72000, 600, 120, 120)
    assert rep.labels["column"] == "effect" and rep.labels["column_reason"] == "the column named effect"
    assert (rep.matching["n_matched"], rep.matching["n_unmatched"], rep.matching["n_valid"]) == (600, 0, 600)
    assert rep.anchor["status"] == "not_given"
    main(["validate", PRED, MEAS])                      # exit status 0: no SystemExit
    out = capsys.readouterr().out
    assert "No problems found." in out and "600 of 600 labelled variants" in out
    assert rep.to_dict()["ok"] is True


@pytest.mark.parametrize("suffix", [".tsv", ".tsv.gz", ".csv", ".csv.gz", ".tsv.bz2"])
def test_formats_and_compression(tmp_path, long, suffix):
    path = write(long.head(1200), tmp_path / f"pred{suffix}")
    rep = validate(path)
    assert rep.ok, rep.format()
    assert rep.predictions["format"] == "long"
    assert rep.predictions["separator"] == ("comma" if ".csv" in suffix else "tab")
    assert rep.predictions["compression"] == {".gz": "gzip", ".bz2": "bzip2"}.get(os.path.splitext(suffix)[1], "")


def test_wide_table(tmp_path):
    X, _ = read_predictions(PRED)
    path = str(tmp_path / "wide.csv")
    X.to_csv(path)
    rep = validate(path, MEAS)
    assert rep.ok and rep.predictions["format"] == "wide"
    assert rep.predictions["id_column"] == "variant_id" and rep.predictions["score_columns"] == 120
    assert rep.matching["n_matched"] == 600


# ---- prediction tables -------------------------------------------------------------------------------------------

def test_long_table_without_raw_score_is_not_read_as_wide(tmp_path, long):
    path = write(long.head(500).rename(columns={"raw_score": "score"}), tmp_path / "pred.tsv")
    rep = validate(path)
    assert not rep.ok and rep.predictions["format"] == "long"
    assert "raw_score" in rep.errors[0].reason and "score" in rep.errors[0].hint
    assert_actionable(rep)
    with pytest.raises(ValueError, match="raw_score"):        # suggest and predict say the same
        read_predictions(path)
    with pytest.raises(SystemExit) as ex:
        main(["suggest", path, "-k", "2"])
    assert ex.value.code == 1


def test_wrong_separator(tmp_path, long):
    path = str(tmp_path / "pred.tsv")
    long.head(100).to_csv(path, index=False)                 # commas in a .tsv file
    rep = validate(path)
    assert not rep.ok and "only one column" in rep.errors[0].reason and ".csv" in rep.errors[0].hint
    assert_actionable(rep)


def test_empty_tables(tmp_path):
    empty = tmp_path / "empty.tsv"
    empty.write_text("")
    header = tmp_path / "header.tsv"
    header.write_text("variant_id\ttrack_name\traw_score\n")
    for path, reason in [(empty, "empty"), (header, "no rows"), (tmp_path / "missing.tsv", "not found")]:
        rep = validate(str(path))
        assert not rep.ok and reason in rep.errors[0].reason
        assert rep.errors[0].file == str(path)
        assert_actionable(rep)


def test_duplicate_rows_are_averaged_and_reported(tmp_path, long):
    base = long.head(1200)                                    # 2 tracks x 600 variants
    v, t = base.variant_id.iloc[0], base.track_name.iloc[0]
    same = base.iloc[[1]]                                     # an identical repeat
    other = base.iloc[[0]].assign(raw_score=base.raw_score.iloc[0] + 1.0)   # a conflicting repeat
    path = write(pd.concat([base, same, other], ignore_index=True), tmp_path / "pred.tsv")
    rep = validate(path)
    assert rep.ok
    p = rep.predictions
    assert (p["duplicate_rows"], p["duplicate_pairs"], p["conflicting_pairs"], p["rows_merged"]) == (2, 2, 1, 2)
    w = [i for i in rep.warnings if "averaged" in i.reason][0]
    assert f"{v} | DNASE|{t}|." in w.examples[0]              # the conflict comes first
    X, _ = read_predictions(path)                             # the rule is unchanged: the mean
    assert X.loc[v, f"DNASE|{t}|."] == pytest.approx(base.raw_score.iloc[0] + 0.5)


def test_non_numeric_and_non_finite_scores(tmp_path, long):
    base = long.head(3000).astype({"raw_score": object})   # 5 tracks
    bad = base.copy()
    bad.loc[5, "raw_score"] = "n/a?"
    rep = validate(write(bad, tmp_path / "bad.tsv"))
    assert not rep.ok and "not numbers" in rep.errors[0].reason
    assert rep.errors[0].examples == ["line 7: 'n/a?'"]
    assert_actionable(rep)
    inf = base.copy()
    inf.loc[5, "raw_score"] = np.inf
    rep = validate(write(inf, tmp_path / "inf.tsv"))
    assert rep.ok and rep.predictions["n_tracks_usable"] == rep.predictions["n_tracks"] - 1
    assert any("infinite" in i.reason for i in rep.warnings)
    assert any("will be left out" in i.reason for i in rep.warnings)


def test_missing_scores_name_the_variants(tmp_path, long):
    holes = long[~((long.variant_id == long.variant_id.iloc[3]) & long.track_name.str.contains("rep1"))]
    rep = validate(write(holes, tmp_path / "pred.tsv"))
    assert rep.ok and rep.predictions["n_tracks_usable"] == 108
    w = [i for i in rep.warnings if "will be left out" in i.reason][0]
    assert "12 of 120 tracks" in w.reason and long.variant_id.iloc[3] in w.hint


def test_output_type_filter(tmp_path, long):
    path = write(long, tmp_path / "pred.tsv.gz")
    rep = validate(path, outputs="RNA_SEQ")
    assert not rep.ok and "--outputs" in rep.errors[0].hint
    rep = validate(path, outputs="CAGE")
    assert rep.ok and rep.predictions["rows_kept"] == 21600 and rep.predictions["n_tracks"] == 36
    assert any("left out (--outputs CAGE)" in i.reason for i in rep.issues if i.level == "note")


def test_wide_table_problems(tmp_path):
    X, _ = read_predictions(PRED)
    w = X.iloc[:50, :5].reset_index()
    dup = pd.concat([w, w.iloc[[0]]])
    rep = validate(write(dup, tmp_path / "dup.tsv"))
    assert not rep.ok and "more than one row" in rep.errors[0].reason
    txt = w.assign(gene="HBB")
    rep = validate(write(txt, tmp_path / "text.tsv"))
    assert not rep.ok and "hold text" in rep.errors[0].reason and "'gene'" in rep.errors[0].examples[0]
    for r in [validate(write(dup, tmp_path / "dup.tsv")), rep]:
        assert_actionable(r)


# ---- labels and matching -----------------------------------------------------------------------------------------

def test_label_column_fallback_is_reported(tmp_path, labels):
    path = write(labels.rename(columns={"effect": "log2fc"}).assign(note="x"), tmp_path / "lab.tsv")
    rep = validate(PRED, path)
    assert rep.ok and rep.labels["column"] == "log2fc"
    assert "second column" in rep.labels["column_reason"]
    assert any("'log2fc'" in i.reason and "--column" in i.hint for i in rep.warnings)
    rep = validate(PRED, path, column="log2fc")
    assert rep.ok and not rep.warnings and rep.labels["column_reason"] == "named with --column"
    rep = validate(PRED, path, column="lfc")
    assert not rep.ok and "--column 'lfc'" in rep.errors[0].reason


def test_label_problems(tmp_path, labels):
    cases = {
        "text": (labels.astype({"effect": object}).assign(effect=lambda d: d.effect.where(d.index != 2, "high")),
                 "not numbers"),
        "inf": (labels.assign(effect=lambda d: d.effect.where(d.index != 2, np.inf)), "infinite"),
        "dup": (pd.concat([labels, labels.head(2)]), "more than one row"),
        "noid": (labels.rename(columns={"variant_id": "Variant"}), "variant_id"),
        "second_is_id": (labels[["effect", "variant_id"]].rename(columns={"effect": "value"}), "variant_id itself"),
    }
    for name, (df, reason) in cases.items():
        rep = validate(PRED, write(df, tmp_path / f"{name}.tsv"))
        assert not rep.ok and reason in rep.errors[0].reason, (name, rep.format())
        assert rep.errors[0].file.endswith(f"{name}.tsv")
        assert_actionable(rep)
    rep = validate(PRED, write(labels.assign(effect=lambda d: d.effect.where(d.index > 3)), tmp_path / "na.tsv"))
    assert rep.ok and rep.matching["n_valid"] == 596 and any("no value" in i.reason for i in rep.warnings)


def test_partial_match_lists_the_missing_records(tmp_path, labels, capsys):
    lab = pd.concat([labels.head(10), pd.DataFrame(dict(variant_id=["chr7:9:A>C", "rs1"], effect=[1.0, 2.0]))])
    path = write(lab, tmp_path / "lab.tsv")
    rep = validate(PRED, path)
    assert rep.ok
    assert (rep.matching["n_matched"], rep.matching["n_unmatched"]) == (10, 2)
    assert rep.matching["unmatched"] == ["chr7:9:A>C", "rs1"]
    w = [i for i in rep.warnings if "not in" in i.reason][0]
    assert w.examples == ["chr7:9:A>C", "rs1"]
    out = tmp_path / "unmatched.tsv"
    main(["validate", PRED, path, "--unmatched", str(out)])
    assert pd.read_csv(out, sep="\t").variant_id.tolist() == ["chr7:9:A>C", "rs1"]
    # predict ignores them, says so, and gives the same numbers as without them
    main(["predict", PRED, path, "-o", str(tmp_path / "p1.tsv")])
    assert "2 of 12 variant ids are not in" in capsys.readouterr().err
    main(["predict", PRED, write(labels.head(10), tmp_path / "lab10.tsv"), "-o", str(tmp_path / "p2.tsv")])
    assert (tmp_path / "p1.tsv").read_text() == (tmp_path / "p2.tsv").read_text()


def test_no_match_stops_with_a_hint(tmp_path, labels, capsys):
    other = labels.assign(variant_id=labels.variant_id.str.replace("chr7:", "7_", regex=False)
                          .str.replace(":", "_", regex=False).str.replace(">", "_", regex=False))
    path = write(other, tmp_path / "lab.tsv")
    rep = validate(PRED, path)
    assert not rep.ok and rep.matching["n_matched"] == 0
    e = rep.errors[0]
    assert e.file == path and "none of the 600 variant ids" in e.reason
    assert "600 would match" in e.hint and "7_1000000_A_C" in e.hint
    assert_actionable(rep)
    for cmd in (["validate", PRED, path], ["predict", PRED, path]):
        with pytest.raises(SystemExit) as ex:
            main(cmd)
        assert ex.value.code == 1
    assert "none of the 600 variant ids" in capsys.readouterr().err
    rep = validate(PRED, write(labels.assign(variant_id="x" + labels.variant_id), tmp_path / "lab2.tsv"))
    assert "identically" in rep.errors[0].hint


def test_few_measurements_warn(tmp_path, labels):
    rep = validate(PRED, write(labels.head(2), tmp_path / "lab.tsv"))
    assert rep.ok and any("applicability check" in i.reason for i in rep.warnings)


# ---- keywords ----------------------------------------------------------------------------------------------------

def anchor_tracks(*args, **kw):
    X, meta = read_predictions(kw.pop("pred", PRED), kw.get("outputs", ("CAGE", "DNASE", "ATAC")))
    anc = match_tracks(meta, *args)
    exc = match_tracks(meta, kw.get("exclude", [])) if kw.get("exclude") else None
    return TrackPilot(X, anc if anc.any() else None, exc).n_anchor_tracks


@pytest.mark.parametrize("kw, status, n", [
    (dict(), "not_given", 0),
    (dict(anchor="lung"), "matched", 10),
    (dict(anchor="lung;fibroblast"), "matched", 20),
    (dict(anchor="lung", exclude="dermis"), "matched", 10),
    (dict(anchor_biosamples="K562"), "matched", 10),
    (dict(anchor="lnug"), "no_hit", 0),
    (dict(anchor="lung", exclude="fibroblast"), "filtered", 0),
])
def test_anchor_status(kw, status, n):
    rep = validate(PRED, **kw)
    assert rep.anchor["status"] == status and rep.anchor["n_anchor_tracks"] == n
    from trackpilot.io import split_list
    assert n == anchor_tracks(split_list(kw.get("anchor", "")), split_list(kw.get("anchor_biosamples", "")),
                              exclude=split_list(kw.get("exclude", "")))
    if n:
        assert rep.anchor["baseline"].startswith(f"anchor: the mean of {n} matched tracks")
    else:
        assert rep.anchor["baseline"].startswith("no anchor") and rep.anchor["reason"] in rep.anchor["baseline"]


def test_anchor_messages(tmp_path, long, capsys):
    rep = validate(PRED, anchor="hepatocytes")
    w = rep.warnings[0]
    assert w.file == "--anchor" and "did you mean 'hepatocyte'" in w.hint and "no anchor" in w.hint
    rep = validate(PRED, anchor="lung", exclude="fibroblast")
    assert "10 left out by --exclude" in rep.anchor["reason"]
    rep = validate(PRED, anchor="lung;kidney")
    assert rep.anchor["status"] == "matched" and any("'kidney'" in i.reason for i in rep.warnings)
    rep = validate(PRED, exclude="kidney")
    assert any(i.file == "--exclude" for i in rep.warnings)
    # only tracks of an output type that --outputs leaves out
    path = write(long.assign(output_type=np.where(long.biosample_name == "K562", "RNA_SEQ", long.output_type)),
                 tmp_path / "pred.tsv")
    rep = validate(path, anchor="K562")
    assert rep.anchor["status"] == "filtered" and "RNA_SEQ" in rep.anchor["reason"]
    # suggest and predict describe the same three cases
    main(["suggest", PRED, "-k", "1", "--anchor", "lnug"])
    err = capsys.readouterr().err
    assert "no anchor (--anchor 'lnug' matches no track)" in err and "check the spelling" in err
    main(["suggest", PRED, "-k", "1", "--anchor", "lung", "--exclude", "fibroblast"])
    assert "none is used: 10 left out by --exclude" in capsys.readouterr().err
    main(["suggest", PRED, "-k", "1"])
    assert "no anchor (no --anchor given)" in capsys.readouterr().err


def test_exclude_everything_is_an_error():
    rep = validate(PRED, exclude="rep")
    assert not rep.ok and rep.errors[0].file == "--exclude"
    assert_actionable(rep)


def test_suggest_measured_and_pool_ids(tmp_path, labels):
    bad = write(pd.DataFrame(dict(variant_id=["nope"], effect=[1.0])), tmp_path / "m.tsv")
    with pytest.raises(SystemExit):
        main(["suggest", PRED, "-k", "2", "--measured", bad])
    pool = tmp_path / "pool.txt"
    pool.write_text("variant_id\nchr7:1000000:A>C\nnope\n")
    with pytest.raises(SystemExit):
        main(["suggest", PRED, "-k", "1", "--pool", str(pool)])
    # repeated ids still work for suggest --measured (each row is a measurement), with a warning
    rep = write(pd.concat([labels.head(3), labels.head(1)]), tmp_path / "rep.tsv")
    main(["suggest", PRED, "-k", "2", "--measured", rep, "-o", str(tmp_path / "more.tsv")])
    assert len(pd.read_csv(tmp_path / "more.tsv", sep="\t")) == 2
