"""The guards that keep a rerun of the paper's table scripts from dropping the datasets it cannot recompute.

The per-element runs are local only and those of a dataset may no longer be on the machine, while the tables in
results/v3 are the tracked record of them (Section S4). Rerunning one dataset must therefore replace that dataset's
rows and leave every other row as it stands. Offline: temporary files only, no data of the study.
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "paper"))
import v3_extra_results as xr  # noqa: E402
import v3_results as vr  # noqa: E402


def table(path, rows):
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


def test_keep_other_datasets_replaces_one_and_keeps_the_rest(tmp_path, monkeypatch):
    monkeypatch.setattr(vr, "OUT", str(tmp_path))
    table(tmp_path / "summary.tsv", [dict(dataset="siraj", scenario="all", method="pilot", rho=0.4),
                                     dict(dataset="siraj_enf", scenario="all", method="pilot", rho=0.3)])
    out = vr.keep_other_datasets(
        pd.DataFrame([dict(dataset="siraj_enf", scenario="all", method="pilot", rho=0.9)]), "summary.tsv")
    assert list(out.columns) == ["dataset", "scenario", "method", "rho"]   # the columns of the table on disk
    assert out.loc[out.dataset == "siraj", "rho"].iloc[0] == 0.4    # kept: its run is no longer on the machine
    assert out.loc[out.dataset == "siraj_enf", "rho"].iloc[0] == 0.9


def test_keep_other_datasets_keeps_a_method_this_run_did_not_produce(tmp_path, monkeypatch):
    """Rerunning v3_paper.py for a dataset whose v3_extra run is not on the machine must not drop its further
    methods: they are in the table and nowhere else."""
    monkeypatch.setattr(vr, "OUT", str(tmp_path))
    table(tmp_path / "summary.tsv", [dict(dataset="siraj", scenario="all", method="pilot", rho=0.4),
                                     dict(dataset="siraj", scenario="all", method="eig", rho=0.3),
                                     dict(dataset="siraj", scenario="all", method="coda_map@3", rho=0.2)])
    new = pd.DataFrame([dict(dataset="siraj", scenario="all", method="pilot", rho=0.9)])
    out = vr.keep_other_datasets(new, "summary.tsv")
    assert sorted(out.method) == ["coda_map@3", "eig", "pilot"]
    assert out.loc[out.method == "pilot", "rho"].iloc[0] == 0.9     # recomputed
    assert out.loc[out.method == "eig", "rho"].iloc[0] == 0.3       # kept: its run is not on the machine


def test_keep_other_datasets_builds_the_table_where_there_is_none(tmp_path, monkeypatch):
    monkeypatch.setattr(vr, "OUT", str(tmp_path))
    new = pd.DataFrame([dict(dataset="siraj_enf", scenario="all", method="pilot", rho=0.9)])
    assert vr.keep_other_datasets(new, "summary.tsv").equals(new)


def test_write_table_keeps_the_rows_and_the_order_of_the_table_on_disk(tmp_path, monkeypatch):
    monkeypatch.setattr(xr, "OUT", str(tmp_path))
    table(tmp_path / "direction.tsv", [dict(dataset="siraj", scenario="all", units=63, v=0.1),
                                       dict(dataset="kircher", scenario="all", units=11, v=0.2),
                                       dict(dataset="siraj_enf", scenario="all", units=20, v=0.3)])
    xr.write_table([dict(dataset="siraj_enf", scenario="all", units=63, v=0.9)], "direction.tsv")
    out = pd.read_csv(tmp_path / "direction.tsv", sep="\t")
    assert list(out.dataset) == ["siraj", "kircher", "siraj_enf"]
    assert list(out.units) == [63, 11, 63]                          # the rerun's 63 loci, not the former 20
    assert list(out.v) == [0.1, 0.2, 0.9]


def test_write_table_appends_a_dataset_the_table_does_not_hold(tmp_path, monkeypatch):
    monkeypatch.setattr(xr, "OUT", str(tmp_path))
    table(tmp_path / "direction.tsv", [dict(dataset="siraj", scenario="all", v=0.1)])
    xr.write_table([dict(dataset="mouse_ag2", scenario="all", v=0.5)], "direction.tsv")
    out = pd.read_csv(tmp_path / "direction.tsv", sep="\t")
    assert list(out.dataset) == ["siraj", "mouse_ag2"]


def test_write_table_leaves_the_file_alone_when_nothing_was_computed(tmp_path, monkeypatch):
    monkeypatch.setattr(xr, "OUT", str(tmp_path))
    table(tmp_path / "worst_units.tsv", [dict(dataset="siraj", scenario="all", v=0.1)])
    xr.write_table([], "worst_units.tsv")
    assert pd.read_csv(tmp_path / "worst_units.tsv", sep="\t").v.tolist() == [0.1]
