"""The AlphaGenome 2 scoring pipeline (pilot/scripts/alphagenome2_score.py) end to end with a fake client, on one
development locus: condition table, speed rule, panel, resumable scoring, and the tables TrackPilot reads.

Needs alphagenome >= 2.1 (Python >= 3.11) and the local Siraj variant table; skipped otherwise. No API call is made,
and no measured effect is compared with a prediction.
"""
import os
import sys
import types

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("alphagenome.models.v2.dna_client")
anndata = pytest.importorskip("anndata")

from paper_data import ROOT, SIRAJ, available, load, scenarios  # noqa: E402

pytestmark = pytest.mark.skipif(not available(SIRAJ["variants"]), reason="local Siraj data not present")
sys.path.insert(0, os.path.join(ROOT, "scripts"))

NAMES = ["K562", "HepG2", "liver", "HL-60"] + [f"other tissue {i}" for i in range(10)]
MODES = {"K562": ("imputed_supported", "observed", "imputed_exploratory"),   # cage, dnase, atac
         "HepG2": ("observed", "observed", "imputed_supported"),
         "liver": ("imputed_exploratory", "observed", "observed"),
         "HL-60": ("observed", "imputed_supported", "imputed_supported")}


def conditions():
    rows = []
    for i, n in enumerate(NAMES):
        cage, dnase, atac = MODES.get(n, ("imputed_supported", "observed" if i % 2 else "imputed_exploratory",
                                          "imputed_supported" if i % 2 else "observed"))
        rows.append(dict(condition=f"UBERON:{i:07d}_CL:{i:07d}", biosample_type="tissue", biosample_name=n,
                         cage=cage, dnase=dnase, atac=atac))
    rows[-1].update(cage="imputed_exploratory", dnase="imputed_exploratory", atac="imputed_exploratory")  # ineligible
    return pd.DataFrame(rows)


class FakeClient:
    """Answers like alphagenome.models.v2.dna_client.DnaClient: per ISM variant, one AnnData per scorer with the
    condition's tracks (CAGE on both strands, DNASE and ATAC unstranded) and their imputation modes."""

    def __init__(self, ref, conds):
        self.ref, self.conds, self.calls = ref, conds.set_index("condition"), []
        self.rng = np.random.default_rng(0)

    def supported_conditions(self):
        return self.conds.reset_index()

    def score_ism_variants(self, interval, ism_interval, condition, variant_scorers, progress_bar, max_workers):
        from alphagenome.data import genome
        self.calls.append(condition)
        c = self.conds.loc[condition]
        out = []
        for pos in range(ism_interval.start + 1, ism_interval.end + 1):
            ref = self.ref[f"{ism_interval.chromosome}:{pos}"]
            for alt in "ACGT".replace(ref, ""):
                per = []
                for sc in variant_scorers:
                    ot = sc.requested_output.name
                    strands = ["+", "-"] if ot == "CAGE" else ["."]
                    var = pd.DataFrame(dict(name=[f"{ot} {c.biosample_name} {s}" for s in strands], strand=strands,
                                            biosample_name=c.biosample_name, biosample_type="tissue",
                                            biosample_curie=condition, imputation_mode=c[ot.lower()]),
                                       index=[str(i) for i in range(len(strands))])
                    ad = anndata.AnnData(X=self.rng.normal(size=(1, len(strands))).astype(np.float32), var=var)
                    ad.uns.update(interval=interval, variant=genome.Variant(ism_interval.chromosome, pos, ref, alt),
                                  variant_scorer=sc)
                    per.append(ad)
                out.append(per)
        return out


def test_ag2_pipeline(tmp_path, monkeypatch, capsys):
    import alphagenome2_score as m
    for name, path in [("AG2_DATA", "data_ag2"), ("OUT", "pred"), ("SPEED", "speed"), ("PANEL", "conditions.tsv")]:
        monkeypatch.setattr(m, name, str(tmp_path / path))
    monkeypatch.setattr(m, "CONDITIONS", str(tmp_path / "data_ag2" / "supported_conditions.tsv"))
    monkeypatch.setattr(m, "AG2_VARIANTS", str(tmp_path / "data_ag2" / "variants.tsv"))
    v = pd.read_csv(m.VARIANTS, sep="\t", low_memory=False)
    fake = FakeClient(dict(zip(v.chrom + ":" + v.pos.astype(str), v.ref)), conditions())
    monkeypatch.setattr(m, "client", lambda *a, **k: fake)

    # the key comes from the environment or a file, and is never printed
    monkeypatch.setenv("ALPHAGENOME_API_KEY", "")
    (tmp_path / "key").write_text("fake-key-for-test\n")
    monkeypatch.setenv("ALPHAGENOME_API_KEY_FILE", str(tmp_path / "key"))
    assert m.api_key() == "fake-key-for-test"

    A = types.SimpleNamespace
    m.cmd_conditions(A())
    m.cmd_speed(A(workers=5, parallel=1))
    assert "N = 48" in (tmp_path / "speed" / "speed.txt").read_text()      # the fake is fast: the upper bound
    m.cmd_select(A(n=1))
    panel = pd.read_csv(m.PANEL, sep="\t")
    assert panel.role.value_counts().to_dict() == {"other": 8, "matched_K562": 1, "matched_HEPG2": 1,
                                                    "related_HEPG2": 1, "related_K562": 1}
    assert "other tissue 9" not in set(panel.biosample_name)                  # no observed output
    rel = pd.read_csv(m.AG2_VARIANTS, sep="\t", low_memory=False).groupby("cell_type").related_biosamples.first()
    assert rel.to_dict() == {"HEPG2": "liver", "K562": "HL-60"}

    dev = m.loci("dev").head(1)
    real = m.loci
    monkeypatch.setattr(m, "loci", lambda kind: dev if kind == "test" else real(kind))
    fake.calls.clear()
    m.cmd_run(A(parallel=2, workers=5))
    assert sorted(fake.calls) == sorted(panel.condition)
    fake.calls.clear()
    m.cmd_run(A(parallel=2, workers=5))                                       # resumable: nothing left
    assert fake.calls == []
    out = capsys.readouterr().out
    assert "fake-key-for-test" not in out

    locus = dev.locus.iloc[0]
    n_obs = sum((panel[c] == "observed").sum() * (2 if c == "cage" else 1) for c in ["cage", "dnase", "atac"])
    for ct, matched_obs, related_obs in [("K562", 1, 2), ("HEPG2", 3, 2)]:
        X, y, matched, related = load(f"{locus}.{ct}", m.AG2_VARIANTS, m.OUT, version="AG2")
        assert X.shape == (600, n_obs)
        assert X.columns.str.contains(r"\|UBERON:").all()                     # tracks keyed by condition
        assert (int(matched.sum()), int(related.sum())) == (matched_obs, related_obs)
        assert set(scenarios(X, matched, related)) == {"all", "hide_exact", "hide_matched"}
        X_all, *_ = load(f"{locus}.{ct}", m.AG2_VARIANTS, m.OUT, version="AG2_ALL")
        assert X_all.shape == (600, 4 * len(panel))
