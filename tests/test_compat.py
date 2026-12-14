"""Outputs on previously valid inputs stay the same as those of trackpilot 0.1.0.

tests/data/compat/ holds the TSV files that trackpilot 0.1.0 (commit 7f9f35a, before validate, demo and the new
report) wrote for the commands in run_scenarios() on the example files: the README example, an anchor with an
excluded family, a second round after a first, a fallback to the default (labels of pure noise) and a wide CSV table.
The test runs the same commands with the current package and compares every file: variant ids, columns and text
fields exactly, numbers to the six significant digits the files are written with.
"""
import os
import shutil

import numpy as np
import pandas as pd
import pytest

from trackpilot.cli import main

HERE = os.path.dirname(__file__)
GOLDEN = os.path.join(HERE, "data", "compat")
FILES = ["panel_default.tsv", "pred_default.tsv", "post_default.tsv", "panel_anchor.tsv", "pred_anchor.tsv",
         "post_anchor.tsv", "panel_more.tsv", "pred_fallback.tsv", "pred_wide.tsv", "post_wide.tsv"]


def measured_for(panel, meas, out):
    """The README's extraction of the example measurements for a panel (plain pandas)."""
    p = pd.read_csv(panel, sep="\t")
    m = pd.read_csv(meas, sep="\t")
    m[m.variant_id.isin(p.variant_id)].to_csv(out, sep="\t", index=False)


def run_scenarios(pred, meas, out):
    """The commands behind tests/data/compat/ (only options that trackpilot 0.1.0 already had)."""
    j = lambda name: os.path.join(out, name)  # noqa: E731
    # the README example
    main(["suggest", pred, "-k", "8", "-o", j("panel_default.tsv")])
    measured_for(j("panel_default.tsv"), meas, j("measured_default.tsv"))
    main(["predict", pred, j("measured_default.tsv"), "-o", j("pred_default.tsv"), "--posterior", j("post_default.tsv")])
    # an anchor, with one family left out
    main(["suggest", pred, "-k", "8", "--anchor", "lung", "--exclude", "dermis", "-o", j("panel_anchor.tsv")])
    measured_for(j("panel_anchor.tsv"), meas, j("measured_anchor.tsv"))
    main(["predict", pred, j("measured_anchor.tsv"), "--anchor", "lung", "--exclude", "dermis",
          "-o", j("pred_anchor.tsv"), "--posterior", j("post_anchor.tsv")])
    # a second round given the first
    main(["suggest", pred, "-k", "4", "--measured", j("measured_default.tsv"), "-o", j("panel_more.tsv")])
    # labels of pure noise: the applicability check falls back to the default (P = 0.995)
    ids = pd.read_csv(j("panel_default.tsv"), sep="\t").variant_id
    noise = pd.DataFrame(dict(variant_id=ids, effect=np.round(np.random.default_rng(0).normal(size=len(ids)), 4)))
    noise.to_csv(j("noise.tsv"), sep="\t", index=False)
    main(["predict", pred, j("noise.tsv"), "-o", j("pred_fallback.tsv")])
    # the same predictions as a wide CSV table (variants x tracks)
    long = pd.read_csv(pred, sep="\t")
    long = long.assign(track=long.output_type + "|" + long.track_name + "|" + long.track_strand)
    long.pivot_table(index="variant_id", columns="track", values="raw_score").to_csv(j("wide.csv"))
    main(["predict", j("wide.csv"), j("measured_default.tsv"), "--anchor", "lung", "--exclude", "dermis",
          "-o", j("pred_wide.tsv"), "--posterior", j("post_wide.tsv")])


def assert_same_table(path, golden):
    a, b = pd.read_csv(path, sep="\t"), pd.read_csv(golden, sep="\t")
    assert list(a.columns) == list(b.columns) and len(a) == len(b)
    for c in a.columns:
        if pd.api.types.is_numeric_dtype(b[c]):
            np.testing.assert_allclose(a[c].to_numpy(float), b[c].to_numpy(float), rtol=1e-5, atol=1e-12,
                                       err_msg=f"{os.path.basename(path)}: column {c}")
        else:
            assert a[c].astype(str).tolist() == b[c].astype(str).tolist(), f"{os.path.basename(path)}: column {c}"


@pytest.fixture(scope="module")
def outputs(tmp_path_factory):
    from trackpilot.demo import example_files
    out = tmp_path_factory.mktemp("compat")
    pred, meas = example_files()
    run_scenarios(str(pred), str(meas), str(out))
    return out


@pytest.mark.parametrize("name", FILES)
def test_outputs_unchanged(outputs, name):
    assert_same_table(os.path.join(outputs, name), os.path.join(GOLDEN, name))


def test_golden_scenarios_cover_both_branches():
    assert set(pd.read_csv(os.path.join(GOLDEN, "pred_default.tsv"), sep="\t").checked_source) == {"posterior_average"}
    assert set(pd.read_csv(os.path.join(GOLDEN, "pred_fallback.tsv"), sep="\t").checked_source) == {
        "default_ranking_score"}


if __name__ == "__main__":       # regenerate tests/data/compat/ (only with the package version they record)
    import sys
    os.makedirs(GOLDEN, exist_ok=True)
    tmp = os.path.join(GOLDEN, "_tmp")
    os.makedirs(tmp, exist_ok=True)
    run_scenarios(sys.argv[1], sys.argv[2], tmp)
    for f in FILES:
        shutil.move(os.path.join(tmp, f), os.path.join(GOLDEN, f))
    shutil.rmtree(tmp)
