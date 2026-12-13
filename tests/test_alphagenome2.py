"""trackpilot score-alphagenome with AlphaGenome 2 (--model 2), against a fake client: no API call is made.

The AlphaGenome 2 tests need alphagenome >= 2.1 (Python >= 3.11) and skip otherwise; the argument checks and the
AlphaGenome 1 dispatch run everywhere.
"""
import numpy as np
import pandas as pd
import pytest

from trackpilot import match_tracks, read_predictions
from trackpilot.cli import main

KEY = "fake-key-for-test"
REGION = "chr11:5227001-5227025"            # 25 bp: three ISM calls of 10, 10 and 5 bp per condition at --chunk-bp 10
K562, LIVER, NSC = "EFO:0002067", "UBERON:0002107", "CL:0000047"
# per condition: (output type, track name, strands, imputation mode); as in AlphaGenome 2, the modes of one output
# type can differ between tracks (K562 CAGE)
TRACKS = {K562: ("K562", "cell_line", [("CAGE", "hCAGE", "+-", "observed"),
                                       ("CAGE", "LQhCAGE", "+-", "imputed_exploratory"),
                                       ("DNASE", "DNase-seq", ".", "observed"),
                                       ("ATAC", "ATAC-seq", ".", "imputed_supported")]),
          LIVER: ("liver", "tissue", [("CAGE", "hCAGE", "+-", "observed"),
                                      ("DNASE", "DNase-seq", ".", "imputed_supported"),
                                      ("ATAC", "ATAC-seq", ".", "observed")]),
          NSC: ("neural stem cell", "primary_cell", [("CAGE", "hCAGE", "+-", "imputed_exploratory"),
                                                     ("DNASE", "DNase-seq", ".", "imputed_supported"),
                                                     ("ATAC", "ATAC-seq", ".", "imputed_supported")])}
SUMMARY = {K562: ("observed", "observed", "imputed_supported"), LIVER: ("observed", "imputed_supported", "observed"),
           NSC: ("imputed_exploratory", "imputed_supported", "imputed_supported")}      # cage, dnase, atac


class FakeClient:
    """Answers like alphagenome.models.v2.dna_client.DnaClient: per ISM variant, one AnnData per scorer with the
    condition's tracks and their imputation modes, tagged with the scorer as the real client does."""

    def __init__(self, fail_first=None, odd_tracks=False):
        self.calls, self.rng = [], np.random.default_rng(0)
        self.fail_first, self.odd_tracks = fail_first, odd_tracks

    def supported_conditions(self):
        return pd.DataFrame([dict(condition=c, biosample_type=TRACKS[c][1], biosample_name=TRACKS[c][0], cage=m[0],
                                  dnase=m[1], atac=m[2]) for c, m in SUMMARY.items()])

    def score_ism_variants(self, interval, ism_interval, condition=None, variant_scorers=(), *, progress_bar=True,
                           max_workers=5, **kw):
        import anndata
        from alphagenome.data import genome
        if self.fail_first is not None:
            err, self.fail_first = self.fail_first, None
            raise err
        assert interval.width == 2 ** 20 and interval.start <= ism_interval.start < ism_interval.end <= interval.end
        self.calls.append((condition, ism_interval.start, ism_interval.end, max_workers, progress_bar))
        name, btype, tracks = TRACKS[condition]
        out = []
        for pos in range(ism_interval.start + 1, ism_interval.end + 1):
            ref = "ACGT"[pos % 4]
            for alt in "ACGT".replace(ref, ""):
                per = []
                for sc in variant_scorers:
                    ot = sc.requested_output.name
                    rows = [(f"{condition}_{t}", s, mode) for o, t, strands, mode in tracks if o == ot for s in strands]
                    if self.odd_tracks and pos == ism_interval.end and ot == "DNASE":
                        rows = rows + [("extra", ".", "observed")]
                    var = pd.DataFrame(dict(name=[r[0] for r in rows], strand=[r[1] for r in rows],
                                            imputation_mode=[r[2] for r in rows], biosample_name=name,
                                            biosample_type=btype, biosample_curie=condition),
                                       index=[str(i) for i in range(len(rows))])
                    ad = anndata.AnnData(X=self.rng.normal(size=(1, len(rows))).astype(np.float32), var=var)
                    ad.uns.update(interval=interval, variant=genome.Variant(ism_interval.chromosome, pos, ref, alt),
                                  variant_scorer=sc)
                    per.append(ad)
                out.append(per)
        return out


@pytest.fixture
def fake(monkeypatch):
    """The fake behind alphagenome.models.v2.dna_client.create, which records the key and checkpoint it was given."""
    pytest.importorskip("alphagenome.models.v2.dna_client")
    pytest.importorskip("anndata")
    from alphagenome.models.v2 import dna_client
    client = FakeClient()
    client.created = []
    monkeypatch.setattr(dna_client, "create", lambda key, *, model_version=None, **kw:
                        client.created.append((key, model_version)) or client)
    monkeypatch.setenv("ALPHAGENOME_API_KEY", KEY)
    return client


def run(tmp_path, *args):
    out = tmp_path / "pred.tsv.gz"
    main(["score-alphagenome", "--model", "2", "--region", REGION, "--chunk-bp", "10", "-o", str(out), *args])
    return pd.read_csv(out, sep="\t")


def test_observed_tracks_by_default(fake, tmp_path, capsys):
    from alphagenome.models.v2 import dna_client
    df = run(tmp_path, "--condition", K562, "--condition", LIVER)
    # the key from the environment and the default checkpoint; never printed
    assert fake.created == [(KEY, dna_client.ModelVersion.ALL_FOLDS)]
    err = capsys.readouterr()
    assert KEY not in err.out + err.err
    # one ISM call per condition and chunk, the client's own 10-bp requests run 5 at a time
    assert [c[:3] for c in fake.calls] == [(c, s, e) for c in [K562, LIVER] for s, e in [(5227000, 5227010),
                                                                                         (5227010, 5227020),
                                                                                         (5227020, 5227025)]]
    assert {c[3:] for c in fake.calls} == {(5, False)}
    assert list(df.columns) == ["variant_id", "output_type", "track_name", "track_strand", "imputation_mode",
                                "biosample_name", "biosample_type", "biosample_curie", "raw_score", "condition"]
    assert set(df.imputation_mode) == {"observed"}
    assert df.variant_id.nunique() == 75 and df.variant_id.iloc[0] == "chr11:5227001:C>A"
    assert (df.track_name.str.split("|").str[0] == df.condition).all()
    tracks = df.drop_duplicates(["condition", "output_type", "track_name", "track_strand"])
    assert tracks.groupby("condition").output_type.value_counts().to_dict() == {
        (K562, "CAGE"): 2, (K562, "DNASE"): 1, (LIVER, "CAGE"): 2, (LIVER, "ATAC"): 1}
    assert len(df) == 75 * 6
    # TrackPilot reads the table as is, and --anchor K562 finds the K562 tracks
    X, meta = read_predictions(tmp_path / "pred.tsv.gz")
    assert X.shape == (75, 6) and not X.isna().any().any()
    assert match_tracks(meta, ["K562"]).sum() == 3


def test_all_tracks(fake, tmp_path):
    df = run(tmp_path, "--condition", f"{K562},{LIVER}", "--all-tracks", "--workers", "2")
    assert {c[3] for c in fake.calls} == {2}
    assert set(df.imputation_mode) == {"observed", "imputed_supported", "imputed_exploratory"}
    tracks = df.drop_duplicates(["condition", "output_type", "track_name", "track_strand"])
    assert tracks.condition.value_counts().to_dict() == {K562: 6, LIVER: 4}
    assert read_predictions(df)[0].shape == (75, 10)


def test_conditions_checked_before_scoring(fake, tmp_path):
    with pytest.raises(SystemExit, match="not AlphaGenome 2 conditions: EFO:9999999"):
        run(tmp_path, "--condition", K562, "EFO:9999999")
    with pytest.raises(SystemExit, match="no observed CAGE, DNASE, ATAC output for CL:0000047.*--all-tracks"):
        run(tmp_path, "--condition", NSC)
    with pytest.raises(SystemExit, match="one condition per request"):
        run(tmp_path)
    assert fake.calls == []
    df = run(tmp_path, "--condition", NSC, "--all-tracks")                 # imputed tracks only, on request
    assert set(df.condition) == {NSC} and "observed" not in set(df.imputation_mode)


def test_checks_on_scores(fake, tmp_path):
    fake.odd_tracks = True
    with pytest.raises(RuntimeError, match="scorer 1 has 2 different track sets"):
        run(tmp_path, "--condition", K562)
    fake.odd_tracks = False
    real = fake.score_ism_variants
    fake.score_ism_variants = lambda **kw: real(**kw)[:-1]
    with pytest.raises(RuntimeError, match="29 variants scored, expected 30"):
        run(tmp_path, "--condition", K562)
    fake.score_ism_variants = lambda **kw: [per[::-1] for per in real(**kw)]
    with pytest.raises(RuntimeError, match="tagged with another scorer"):
        run(tmp_path, "--condition", K562)


def test_retry_on_quota(fake, tmp_path, monkeypatch, capsys):
    import grpc
    import trackpilot.alphagenome as ag

    class Busy(grpc.RpcError):
        def code(self):
            return grpc.StatusCode.RESOURCE_EXHAUSTED

    waits = []
    monkeypatch.setattr(ag.time, "sleep", waits.append)
    fake.fail_first = Busy()
    df = run(tmp_path, "--condition", K562)
    assert waits == [15] and df.variant_id.nunique() == 75
    assert "RESOURCE_EXHAUSTED, retry in 15s" in capsys.readouterr().err

    class Denied(grpc.RpcError):
        def code(self):
            return grpc.StatusCode.PERMISSION_DENIED

    fake.fail_first = Denied()
    with pytest.raises(Denied):
        run(tmp_path, "--condition", K562)


def test_list_conditions(fake, tmp_path):
    out = tmp_path / "conditions.tsv"
    main(["score-alphagenome", "--model", "2", "--list-conditions", "-o", str(out)])
    conds = pd.read_csv(out, sep="\t")
    assert list(conds.condition) == [K562, LIVER, NSC] and fake.calls == []


def test_key_from_environment_only(fake, tmp_path, monkeypatch):
    monkeypatch.delenv("ALPHAGENOME_API_KEY")
    with pytest.raises(SystemExit, match="set ALPHAGENOME_API_KEY"):
        run(tmp_path, "--condition", K562)
    assert fake.created == []


def test_arguments(tmp_path, monkeypatch, capsys):
    """AlphaGenome 2 options need --model 2; --region is needed to score; AlphaGenome 1 stays the default."""
    out = str(tmp_path / "pred.tsv")
    for extra in (["--condition", K562], ["--all-tracks"], ["--list-conditions"], ["--workers", "3"]):
        with pytest.raises(SystemExit) as e:
            main(["score-alphagenome", "--region", REGION, "-o", out, *extra])
        assert e.value.code == 2 and "AlphaGenome 2 only (add --model 2)" in capsys.readouterr().err
    for model in ("1", "2"):
        with pytest.raises(SystemExit) as e:
            main(["score-alphagenome", "--model", model, "-o", out])
        assert e.value.code == 2 and "required: --region" in capsys.readouterr().err

    import trackpilot.alphagenome as ag
    seen = []
    monkeypatch.setattr(ag, "score_region", lambda *a, **k: seen.append((a, k)) or pd.DataFrame(dict(variant_id=["v"])))
    main(["score-alphagenome", "--region", REGION, "-o", out])
    assert seen == [((REGION, ["CAGE", "DNASE", "ATAC"], 100), {})]           # the AlphaGenome 1 call as before
