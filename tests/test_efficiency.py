"""Small offline checks for the paper benchmark. No assay data are required."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "paper"))
import benchmark_efficiency as bench
import efficiency_table as table


def test_benchmark_selection_has_no_access_to_held_out_effects():
    rng = np.random.default_rng(49)
    names = [f"v{i}" for i in range(24)]
    X = pd.DataFrame(rng.normal(size=(24, 15)), index=names)
    y = pd.Series(rng.normal(size=24), index=names)
    tp = bench.TrackPilot(X)
    pool, test = bench.split(y.index, 2)
    assert not set(pool) & set(y.index[test])
    assert len(pool) == test.sum() == 12
    for method in bench.METHODS:
        selected = bench.select(tp, y, pool, method, 4)
        assert len(set(selected)) == 4 and set(selected) <= set(pool)
        altered = y.copy()
        altered.iloc[test] = 123.0
        if method == "oneround":
            altered.loc[pool] = -123.0
        assert selected == bench.select(tp, altered, pool, method, 4)


def test_check_pairs_and_deduplicate_shared_costs():
    cfg = {"loci": ["locus"], "repeats": 2, "k": 8}
    d = pd.MultiIndex.from_product([cfg["loci"], ["HEPG2", "K562"], table.SCENARIOS,
                                    range(2), table.NAMES],
                                   names=table.PAIR + ["method"]).to_frame(index=False)
    d = d.assign(k=8, rounds=np.where(d.method == "oneround", 1, 8),
                 pool_hash="pool", pool_size=12, tracks=10, variants=24, rho=0.22, default=0.21)
    for s in table.STAGES:
        for suffix in ("_ms", "_samples", "_peak_mib", "_start_mib"):
            d[s + suffix] = 2.0
    table.validate(d, cfg)
    full = pd.read_csv(table.ROOT / "results/v3/summary.tsv", sep="\t")
    summary, stages = table.main_stats(d, full)
    assert summary.units.eq(63).all() and summary.timed_loci.eq(1).all()
    assert summary.stage_sum_ms_median.eq(10).all()
    assert stages[stages.method == "pilot"].n.tolist() == [1, 6, 12, 12, 12]
    with pytest.raises(ValueError, match="Missing"):
        table.validate(d.iloc[:-1], cfg)
    d.loc[0, "pool_hash"] = "other"
    with pytest.raises(ValueError, match="Mismatched"):
        table.validate(d, cfg)
