"""The measurement-noise analysis covers both ways of ordering the panel, and the two behave as they must.

Section S2.2 reports what survives when the measurements the method receives carry their own error. It compares
the sequential panel, the one-round panel that `trackpilot suggest -k 8` chooses, and a random one. The checks
here are the properties that make that comparison mean what the text says it means:

  * the one-round panel is fixed before any measurement, so added error cannot move it;
  * the sequential panel does move, or there would be nothing to compare;
  * at k = 1 the two coincide by construction;
  * the level-0 rows are the paper's own analysis, so they must match results/v3/summary.tsv.

The first two need the local prediction tables and are skipped without them. The rest read tracked tables.
"""
import os

import numpy as np
import pandas as pd
import pytest

from paper_data import ROOT, SIRAJ, available, load, scenarios
from trackpilot.core import V3

NOISE = os.path.join(ROOT, "..", "results", "v3", "noise.tsv")
SUMMARY = os.path.join(ROOT, "..", "results", "v3", "summary.tsv")
RAW = os.path.join(ROOT, "results", "v3_noise", "siraj.tsv.gz")
KS = [1, 2, 3, 4, 6, 8, 12, 16]
LEVELS = [0.0, 0.5, 1.0, 2.0]
LOCUS = "10_121010256_A_G_wC.HEPG2"

needs_tables = pytest.mark.skipif(not os.path.exists(NOISE), reason="results/v3/noise.tsv is not here")
needs_raw = pytest.mark.skipif(not os.path.exists(RAW), reason="the v3_noise run output is local only")
needs_data = pytest.mark.skipif(not available(SIRAJ["variants"], SIRAJ["pred_dir"]),
                                reason="paper data not present (pilot/data, pilot/predictions are local only)")


@pytest.fixture(scope="module")
def noise():
    return pd.read_csv(NOISE, sep="\t")


@needs_tables
def test_all_three_panels_are_reported(noise):
    assert sorted(noise.method.unique()) == ["oneround", "pilot", "random"]


@needs_tables
def test_every_cell_is_present(noise):
    cells = noise.groupby(["scenario", "method", "k", "noise"]).size()
    assert len(cells) == 3 * 3 * len(KS) * len(LEVELS)
    assert (cells == 1).all()
    assert (noise.units == 63).all()


@needs_tables
def test_level_zero_matches_the_paper(noise):
    """The level-0 rows are v3_paper.py's own, for every panel the analysis carries."""
    s = pd.read_csv(SUMMARY, sep="\t")
    s = s[(s.dataset == "siraj") & s.method.isin(["pilot", "oneround", "random"])]
    s = s.set_index(["scenario", "method", "k"]).rho
    mine = noise[noise.noise == 0.0].set_index(["scenario", "method", "k"]).rho
    both = mine.to_frame("noise0").join(s.to_frame("paper"), how="inner")
    assert len(both) == 3 * 3 * len(KS)
    assert (both.noise0 - both.paper).abs().max() < 5e-6


@needs_tables
def test_one_round_never_falls_below_the_default(noise):
    """What the text claims of the panel the software chooses by default."""
    one = noise[noise.method == "oneround"]
    assert (one.gain > 0).all()
    at8 = one[one.k == 8]
    assert len(at8) == 3 * len(LEVELS)
    assert (at8.gain_lo > 0).all()


@needs_raw
def test_the_two_orderings_coincide_at_k_one():
    """With one variant to choose there is no measurement in hand either way."""
    d = pd.read_csv(RAW, sep="\t")
    key = ["element", "scenario", "repeat", "noise"]
    one = d[(d.method == "oneround") & (d.k == 1)].set_index(key).rho
    seq = d[(d.method == "pilot") & (d.k == 1)].set_index(key).rho
    both = one.to_frame("one").join(seq.to_frame("seq"), how="inner")
    assert len(both) == 126 * 3 * 20 * len(LEVELS)
    assert (both.one - both.seq).abs().max() == 0


@needs_data
def test_added_error_moves_the_sequential_panel_and_not_the_one_round_panel():
    X, y, matched, related = load(LOCUS, SIRAJ["variants"], SIRAJ["pred_dir"])
    n = len(y)
    pool = y.index[np.random.default_rng([0, 0]).choice(n, int(0.5 * n), replace=False)]
    noisy = pd.Series(y.to_numpy(float) + np.random.default_rng(11).normal(size=n) * y.std(), index=y.index)
    moved = 0
    for tp in scenarios(X, matched, related, **V3).values():
        before = list(tp.suggest(max(KS), pool))
        clean_seq = list(tp.suggest(max(KS), pool, oracle=y))
        noisy_seq = list(tp.suggest(max(KS), pool, oracle=noisy))
        # the one-round call takes no measurement, and the sequential calls leave nothing behind that changes it
        assert list(tp.suggest(max(KS), pool)) == before
        moved += noisy_seq != clean_seq
    assert moved > 0, "the sequential panel ignored the measurements; the comparison would be vacuous"
