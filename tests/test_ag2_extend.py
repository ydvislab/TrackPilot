"""The AlphaGenome 2 extension (pilot/scripts/alphagenome2_extend.py) with a fake client: the panel rule of each
dataset, the stop when an experiment has no matched condition, ISM scoring (Kircher), per-variant scoring and its
check against ISM (neurons), resumable runs, and the tables TrackPilot reads.

Needs alphagenome >= 2.1 (Python >= 3.11) and the local Kircher and neuron variant tables; skipped otherwise. No API
call is made, and no measured effect is compared with a prediction.
"""
import os
import sys
import types
import zlib

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("alphagenome.models.v2.dna_client")
anndata = pytest.importorskip("anndata")

from paper_data import ROOT, available, load, scenarios  # noqa: E402

pytestmark = pytest.mark.skipif(
    not available("data/variants_grch38.tsv", "data/kosicki/proxy_variants_alphagenome.tsv"),
    reason="local Kircher and neuron data not present")
sys.path.insert(0, os.path.join(ROOT, "scripts"))

KIRCHER = ["HeLa-S3", "K562", "melanocyte of skin", "HepG2", "HEK293", "LNCaP clone FGC", "SK-N-SH",
           "astrocyte of the cerebellum"]
MOUSE = ["BE2C"] + [f"fibroblast of tissue {i}" for i in range(8)]
NEURON = ["glutamatergic neuron", "motor neuron", "brain", "spinal cord", "putamen", "pons", "frontal cortex",
          "substantia nigra"]
A = types.SimpleNamespace


def conditions(islet=True):
    names = KIRCHER + MOUSE + NEURON + (["islet precursor cell"] if islet else []) + \
        [f"other tissue {i}" for i in range(30)]
    rows = [dict(condition=f"UBERON:{i:07d}_CL:{i + 1000:07d}", biosample_type="tissue", biosample_name=n,
                 cage="imputed_supported", dnase="observed" if i % 2 else "imputed_exploratory",
                 atac="imputed_supported" if i % 2 else "observed") for i, n in enumerate(names)]
    rows.append(dict(condition="CL:0000540", biosample_type="primary_cell", biosample_name="neuron",
                     cage="observed", dnase="observed", atac="imputed_supported"))
    rows[-2].update(cage="imputed_exploratory", dnase="imputed_exploratory", atac="imputed_exploratory")  # ineligible
    return pd.DataFrame(rows)


class FakeClient:
    """Answers like alphagenome.models.v2.dna_client.DnaClient. A score depends only on the condition, the variant,
    the output type and the track, so ISM and per-variant scoring agree (unless `noise` is set)."""

    def __init__(self, ref, conds):
        self.ref, self.conds, self.calls, self.noise = ref, conds.set_index("condition"), [], 0.0

    def one(self, interval, variant, condition, variant_scorers, noise=0.0):
        c = self.conds.loc[condition]
        per = []
        for sc in variant_scorers:
            ot = sc.requested_output.name
            strands = ["+", "-"] if ot == "CAGE" else ["."]
            var = pd.DataFrame(dict(name=[f"{ot} {c.biosample_name} {s}" for s in strands], strand=strands,
                                    biosample_name=c.biosample_name, biosample_type=c.biosample_type,
                                    biosample_curie=condition, imputation_mode=c[ot.lower()]),
                               index=[str(i) for i in range(len(strands))])
            rng = np.random.default_rng(zlib.crc32(f"{condition}|{variant}|{ot}".encode()))
            x = rng.normal(size=(1, len(strands))) + noise
            ad = anndata.AnnData(X=x.astype(np.float32), var=var)
            ad.uns.update(interval=interval, variant=variant, variant_scorer=sc)
            per.append(ad)
        return per

    def score_ism_variants(self, interval, ism_interval, condition, variant_scorers, progress_bar, max_workers):
        from alphagenome.data import genome
        self.calls.append(("ism", condition))
        out = []
        for pos in range(ism_interval.start + 1, ism_interval.end + 1):
            ref = self.ref.get(f"{ism_interval.chromosome}:{pos}", "A")
            for alt in "ACGT".replace(ref, ""):
                out.append(self.one(interval, genome.Variant(ism_interval.chromosome, pos, ref, alt), condition,
                                    variant_scorers))
        return out

    def score_variants(self, intervals, variants, conditions, variant_scorers, progress_bar, max_workers):
        assert len(conditions) == len(variants)
        self.calls.append(("variants", conditions[0]))
        return [self.one(intervals, v, c, variant_scorers, self.noise) for v, c in zip(variants, conditions)]


@pytest.fixture
def ext(tmp_path, monkeypatch):
    import alphagenome2_extend as x
    s = x.s
    monkeypatch.setattr(s, "AG2_DATA", str(tmp_path / "data_ag2"))
    monkeypatch.setattr(s, "CONDITIONS", str(tmp_path / "data_ag2" / "supported_conditions.tsv"))
    monkeypatch.setattr(s, "SPEED", str(tmp_path / "speed"))
    monkeypatch.setattr(x, "NEURON_VARIANTS", str(tmp_path / "data_ag2" / "neuron.tsv"))
    monkeypatch.setattr(x, "panel_path", lambda ds: str(tmp_path / f"conditions_{ds}.tsv"))
    monkeypatch.setattr(x, "out_dir", lambda ds: str(tmp_path / f"{ds}_ag2"))
    os.makedirs(tmp_path / "data_ag2")
    ref = {}
    for ds in ["kircher", "neuron"]:
        v = x.table(ds)
        ref.update(dict(zip(v.chrom + ":" + v.pos.astype(str), v.ref)))
    fake = FakeClient(ref, conditions())
    monkeypatch.setattr(s, "client", lambda *a, **k: fake)
    return x, fake, tmp_path


def write_conditions(x, islet=True):
    conditions(islet).to_csv(x.s.CONDITIONS, sep="\t", index=False)


def test_panels(ext):
    x, fake, tmp = ext
    write_conditions(x, islet=False)
    with pytest.raises(SystemExit, match="no eligible condition"):           # MIN6 has no proxy: stop
        x.cmd_select(A(dataset="mouse"))
    write_conditions(x)

    x.cmd_select(A(dataset="kircher"))
    p = pd.read_csv(x.panel_path("kircher"), sep="\t")
    assert p.role.value_counts().to_dict() == {"other": 12, "matched": 8}
    assert set(p[p.role == "matched"].biosample_name) == set(KIRCHER)
    assert "other tissue 29" not in set(p.biosample_name)                    # ineligible

    x.cmd_select(A(dataset="mouse"))
    p = pd.read_csv(x.panel_path("mouse"), sep="\t")
    assert p.role.value_counts().to_dict() == {"other": 11, "matched": 9}    # BE2C, SK-N-SH, 6 fibroblasts, islet
    assert (p.biosample_name.str.startswith("fibroblast")).sum() == 6        # the other two are not drawn as other

    x.cmd_select(A(dataset="neuron"))
    p = pd.read_csv(x.panel_path("neuron"), sep="\t")
    assert p.role.value_counts().to_dict() == {"other": 11, "related": 6, "matched": 3}
    assert set(p[p.role == "matched"].biosample_name) == {"neuron", "glutamatergic neuron", "motor neuron"}
    rel = set(p[p.role == "related"].biosample_name)
    assert rel <= {"brain", "spinal cord", "putamen", "pons", "frontal cortex", "substantia nigra",
                   "astrocyte of the cerebellum"}
    v = pd.read_csv(x.NEURON_VARIANTS, sep="\t", low_memory=False)
    assert set(v.related_biosamples) == {";".join(sorted(rel))}
    assert len(v) == len(x.table("neuron"))


def small_panel(x, ds, roles):
    """The first condition of each role, to keep the fake run short."""
    p = pd.read_csv(x.panel_path(ds), sep="\t")
    p.groupby("role").head(1)[p.groupby("role").head(1).role.isin(roles)].to_csv(x.panel_path(ds), sep="\t",
                                                                               index=False)
    return pd.read_csv(x.panel_path(ds), sep="\t")


def observed_tracks(panel):
    return sum((panel[c] == "observed").sum() * (2 if c == "cage" else 1) for c in ["cage", "dnase", "atac"])


def test_kircher_ism(ext, monkeypatch, capsys):
    x, fake, tmp = ext
    write_conditions(x)
    x.cmd_select(A(dataset="kircher"))
    panel = small_panel(x, "kircher", ["matched", "other"])
    real = x.split_units
    monkeypatch.setattr(x, "split_units", lambda ds, kind: ["HBB"] if kind == "test" else real(ds, kind))
    x.cmd_run(A(dataset="kircher", parallel=2, workers=5))
    assert sorted(fake.calls) == sorted(("ism", c) for c in panel.condition)
    fake.calls.clear()
    x.cmd_run(A(dataset="kircher", parallel=2, workers=5))                   # resumable: nothing left
    assert fake.calls == []
    X, y, matched, related = load("HBB", "data/variants_grch38.tsv", x.out_dir("kircher"), version="AG2")
    assert X.shape == (561, observed_tracks(panel))
    assert X.columns.str.contains(r"\|UBERON:").all()
    assert related.sum() == 0
    X_all, *_ = load("HBB", "data/variants_grch38.tsv", x.out_dir("kircher"), version="AG2_ALL")
    assert X_all.shape == (561, 4 * len(panel))
    assert "FAILED" not in capsys.readouterr().out


def test_neuron_variants(ext, monkeypatch):
    x, fake, tmp = ext
    write_conditions(x)
    x.cmd_select(A(dataset="neuron"))
    panel = small_panel(x, "neuron", ["matched", "related", "other"])
    reg, v = x.regions("neuron", "test")
    region = sorted(reg.region)[0]
    real = x.split_units
    monkeypatch.setattr(x, "split_units", lambda ds, kind: [region] if kind == "test" else real(ds, kind))

    x.cmd_speed(A(dataset="neuron", workers=5))                              # per-variant equals ISM here
    text = open(os.path.join(x.s.SPEED, "neuron.txt")).read()
    assert "max |diff| 0 " in text and "-> OK" in text
    fake.noise = 0.01
    with pytest.raises(SystemExit):
        x.cmd_speed(A(dataset="neuron", workers=5))
    assert "STOP" in open(os.path.join(x.s.SPEED, "neuron.txt")).read()
    fake.noise = 0.0
    with pytest.raises(SystemExit, match="no development units"):
        x.cmd_speed(A(dataset="mouse", workers=5))

    fake.calls.clear()
    x.cmd_run(A(dataset="neuron", parallel=2, workers=5))
    n = int(reg.set_index("region").snvs[region])
    batches = -(-int(reg.set_index("region").calls_variants[region]) // x.CHUNK)
    assert sorted(fake.calls) == sorted([("variants", c) for c in panel.condition] * batches)
    element = v[v.pred_element == region].element.iloc[0]
    X, y, matched, related = load(element, x.NEURON_VARIANTS, x.out_dir("neuron"), version="AG2")
    assert X.shape[1] == observed_tracks(panel) and len(X) <= n
    assert int(matched.sum()) > 0 and int(related.sum()) > 0
    assert set(scenarios(X, matched, related)) == {"all", "hide_exact", "hide_matched"}


def test_neuron_batches_give_the_same_table(ext):
    """Requesting a region's variants in batches gives the table of one request holding them all."""
    x, fake, tmp = ext
    write_conditions(x)
    x.cmd_select(A(dataset="neuron"))
    reg, v = x.regions("neuron", "test")
    row = reg.sort_values("region").iloc[0]
    snvs = v[v.region == row.region][["chrom", "pos", "ref", "alt"]].drop_duplicates().sort_values(["pos", "alt"])
    cond = pd.read_csv(x.panel_path("neuron"), sep="\t").condition.iloc[0]
    whole = x.score_list(fake, row, cond, 5, snvs, chunk=len(snvs))
    fake.calls.clear()
    batched = x.score_list(fake, row, cond, 5, snvs, chunk=7)
    assert len(fake.calls) == -(-len(snvs) // 7) > 1
    pd.testing.assert_frame_equal(whole.reset_index(drop=True), batched.reset_index(drop=True))
