# TrackPilot

**Choosing which genomic foundation-model tracks to rely on for a cell type, from a handful of measured variants.**

Genomic foundation models such as AlphaGenome predict the effect of a variant on about a thousand tracks (cell types ×
assays). A laboratory studying variants in its own cell type has to decide which tracks to trust, and the
metadata-matched track is often not the best one or does not exist. TrackPilot treats every track as a hypothesis
with an unknown affine calibration, starts from the label-free default a laboratory would otherwise use (the
metadata-matched tracks when they exist, else the mean of all tracks), proposes a small pilot panel of variants on
which the tracks disagree, and turns the measured effects into a posterior-weighted prediction for every other
variant. It needs no retraining and no profile of the cell type and runs in seconds on one CPU core. In the paper's
held-out tests with AlphaGenome its mean accuracy was not below the default from the first measurement on (with
held-out checkpoints, Enformer or mouse cells, from the third), and it stayed near the default where no track
followed the assay.

This repository contains the TrackPilot package and the code, pre-registrations and summary tables behind the
manuscript *TrackPilot: adapting genomic foundation model predictions with targeted variant measurements*
(`paper/`).

## Installation

Python ≥ 3.10.

```bash
git clone https://github.com/ydvislab/TrackPilot
cd TrackPilot
pip install -e .                    # package and command-line tool
pip install -e ".[alphagenome]"     # optional: score regions with AlphaGenome 1 (needs your own API key)
pip install -e ".[alphagenome2]"    # or with AlphaGenome 2 (Python >= 3.11; needs your own API key)
pytest                              # unit tests
```

## Usage

1. **`trackpilot suggest`** picks a pilot panel: the `k` variants (default 8) whose measurement best tells the
   tracks apart. The whole panel is fixed in one round, so it can be ordered at once.
2. **`trackpilot predict`** takes the measured effects and returns the posterior over tracks, a calibrated
   prediction for every unmeasured variant (the posterior average), the same prediction without the fitted offsets
   (`prediction_no_offset`, for calling effect directions), and an HTML report. Predictions are on the scale of the
   labels. `prediction` is the recommended output. As a diagnostic, an applicability check also compares the fit of
   the labels with that of shuffled labels; if they fit no better (P > 0.5), `prediction_checked` falls back to the
   label-free default, a ranking score in standardised track units (`checked_source` says which branch was used).
   The check was tested with the paper's earlier base model; the frozen method stays near the default by itself
   when no track follows the assay.

```bash
cd examples
trackpilot suggest example_predictions.tsv.gz -k 8 -o panel.tsv
# measure the 8 variants in panel.tsv; in this example they are taken from example_measurements.tsv:
python -c "import pandas as pd; p = pd.read_csv('panel.tsv', sep='\t'); m = pd.read_csv('example_measurements.tsv', sep='\t'); m[m.variant_id.isin(p.variant_id)].to_csv('measured.tsv', sep='\t', index=False)"
trackpilot predict example_predictions.tsv.gz measured.tsv -o predictions.tsv --posterior tracks.tsv --report report.html
```

**Inputs**

- *Predictions*: a TSV with one row per variant and track, columns `variant_id`, `track_name`, `raw_score` and
  optionally `output_type`, `track_strand`, `biosample_name` (the tidy format of AlphaGenome's `tidy_scores`). A wide
  table (variants × tracks) works too, so any model can be used; the paper also uses Enformer.
  `trackpilot score-alphagenome` writes this table for a region with AlphaGenome 1 or 2 (see
  [Scoring a region with AlphaGenome](#scoring-a-region-with-alphagenome)).
- *`--anchor`*: keywords naming your cell type in the track metadata (e.g. `K562`, or `liver;hepatocyte`). The mean
  of the matching tracks becomes the anchor hypothesis with prior mass 0.95. Without a match, the prior is spread
  equally over families of near-identical tracks.
- *Labels*: a TSV/CSV with `variant_id` and `effect` (e.g. log2 fold change, alternative vs reference).
- *`-k`*: the number of variants to measure (default 8). In the paper's held-out tests with AlphaGenome, mean
  accuracy was above the label-free default from k = 1 and kept rising up to 16, the largest panel tested, wherever
  some tracks followed the assay; with held-out checkpoints, Enformer or mouse cells, from k = 3.
  `trackpilot suggest ... --measured first_round.tsv` proposes a further round given labels already measured.
- *Python*: `TrackPilot(X, anchor_mask).suggest(8)`, `.fit(labels).predict()`; see `src/trackpilot/core.py`.

The parameters are those frozen before the paper's held-out tests (`trackpilot.core.V3`): α = 0.1, β = 0.5, anchor
prior 0.95, track families at correlation 0.9, slope prior N(√β s, β s²/4) for every hypothesis, asinh transform of
labels and predictions, and a shared residual with τ² = 0.05 on 20 principal components. `trackpilot.core.BASE`
gives the earlier base model (`TrackPilot(X, anchor, **BASE)`), which reproduces the paper's earlier frozen runs.
On one CPU core, `suggest` and `predict` each take about 5 s for a 1,353-variant element with 1,018 tracks, most of it
to read the 34-MB prediction table.

### Scoring a region with AlphaGenome

`trackpilot score-alphagenome` scores every substitution of a region (1-based, inclusive, GRCh38) by in-silico
mutagenesis, with the calls that produced the paper's predictions: 1-Mb context centred on the region, the
recommended CAGE, DNase and ATAC scorers, default checkpoint, raw scores. It needs your own API key in the
environment variable `ALPHAGENOME_API_KEY` (read from the environment only, never printed or written; AlphaGenome's
terms of use apply).

```bash
export ALPHAGENOME_API_KEY=...
# AlphaGenome 1 (pip install -e ".[alphagenome]"): the tracks of every human biosample at once
trackpilot score-alphagenome --region chr11:5227001-5228000 -o predictions.tsv.gz
# AlphaGenome 2 (pip install -e ".[alphagenome2]", Python >= 3.11): one condition per request
trackpilot score-alphagenome --model 2 --list-conditions -o conditions.tsv
trackpilot score-alphagenome --model 2 --region chr11:5227001-5228000 -o predictions.tsv.gz \
    --condition EFO:0002067 EFO:0001187 UBERON:0002107        # K562, HepG2, liver
```

AlphaGenome 2 predicts for one condition (a tissue or cell type, named by an ontology CURIE such as `EFO:0002067`
for K562) per request, so the region is scored once per `--condition`, in 10-bp requests sent 5 at a time
(`--workers`). The candidate tracks are those of the conditions you name: name your cell type's condition (for
`--anchor`) and others to choose from. In the paper, a rule fixed before scoring took 22 conditions: those of the two
cell types, six related conditions for each and eight others at random. `--list-conditions` writes the supported
conditions with the imputation mode of each output type (`observed`, `imputed_supported` or `imputed_exploratory`).
The output keeps the columns `condition` and `imputation_mode`, and each `track_name` starts with its condition
(`EFO:0002067|...`), so that equally named tracks of different conditions stay apart. Only observed tracks are kept
by default, as in the paper's primary analysis; `--all-tracks` keeps the imputed tracks too. A condition with no
observed CAGE, DNase or ATAC output is refused before any scoring unless `--all-tracks` is given. The two extras pin
different versions of the `alphagenome` client (0.10.0 for AlphaGenome 1, as in the paper; ≥ 2.1 for AlphaGenome 2),
so install the one for the model you use.

## Repository layout

```
src/trackpilot/      the package: core.py (method), io.py (input), cli.py (commands), report.py, alphagenome.py
tests/               unit tests; test_reproduce.py checks the package against the paper's frozen runs (local data)
examples/            synthetic example (make_example.py regenerates it)
pilot/scripts/       data preparation, scoring and every analysis of the paper (see below)
pilot/data/ ...      downloaded data, predictions and per-run results (not tracked)
results/v3/          tracked tables behind the paper's numbers, tables and figures (development and held-out runs)
results/a1/          tracked summary tables of the earlier base model's pre-registered tests (Supplementary Table S1)
paper/               manuscript, supplement, figure and table scripts, LaTeX bundle (TrackPilot-LaTeX.zip)
docs/internal/       pre-registrations and analysis specifications (Chinese), each committed before its runs
```

## Manuscript sections and scripts

| Manuscript | Scripts (`pilot/scripts/` unless noted) | Tracked results |
|---|---|---|
| Methods (TrackPilot) | `src/trackpilot/core.py` | |
| Data: Kircher et al. | `download_data.py`, `build_variant_table.py` | |
| Data: Siraj et al. | `siraj_prepare.py` (`--ref-norm`: effects relative to the reference oligo) | |
| Data: Kosicki et al. (neurons) | `kosicki_prepare.py` | |
| Predictions | `alphagenome_score.py`, `enformer_score.py`; held-out folds `fold_map.py`, `run_siraj_folds.sh` | |
| Model development (Methods; Supplementary S1) | `v3_split.py`; `v3_eval.py run`, `summary`, `select`; protocol `docs/internal/method_v3_zh.md` | `results/v3/dev_selection.tsv`, `docs/internal/v3_split.tsv` |
| Held-out tests V1–V4 | `v3_eval.py test` | `docs/internal/v3_test_results.txt` |
| All held-out results (Tables 1–2, Figs 2–3, Supplementary S2) | `v3_paper.py run <dataset>` → `paper/v3_results.py` | `results/v3/by_unit.tsv`, `results/v3/summary.tsv` |
| Base model's pre-registered tests (Table S1) | earlier scripts listed in `docs/internal/`; `run_siraj.sh`, `proxy_select.py`, `prereg_test.py`, `kosicki_report.py`, `kircher_mouse_report.py`, `applicability_check.py`, `cross_locus.py`, `c1_report.py` | `results/a1/` |
| Tables | `paper/make_supplement.py` (Tables 1–2, S3, S5–S7) | `results/v3/` |
| Figures | `paper/make_all_figures.sh`: `paper/make_fig1.py` (Fig. 1), `paper/make_worked_example.py` (Fig. 2; needs the local predictions), `paper/make_figures.py` (Fig. 3, Fig. S1); shared style `paper/figstyle.py` | `results/v3/`, `results/a1/figdata/` |
| Package = frozen runs of the base model | `trackpilot_reproduce.py kircher\|siraj`, `tests/test_reproduce.py` | |

## Reproducing the analyses

The tables in `results/v3/` are tracked, so the tables of the paper and the supplement can be rebuilt without any
data: `python paper/make_supplement.py`. Rerunning the analyses needs the source data (not redistributed here) and
predictions regenerated with your own AlphaGenome API key (non-commercial terms; export it in the shell, never commit
it). The shell scripts are POSIX (`sh`); on Windows use Git Bash and set `PY=.venv/Scripts/python.exe`.

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt && pip install -e .
export ALPHAGENOME_API_KEY=...

# Kircher et al. 2019 (pinned and checksummed)
python pilot/scripts/download_data.py pilot
python pilot/scripts/build_variant_table.py pilot
python pilot/scripts/alphagenome_score.py pilot --all-biosamples --outputs CAGE,DNASE,ATAC --versions ALL_FOLDS
TEST=FOXE1,GP1BA,HBB,HBG1,IRF4,LDLR,LDLR.2,MSMB,MYCrs11986220,MYCrs6983267,SORT1,SORT1-flip,SORT1.2,TERT-GAa,TERT-GBM,TERT-GSc,TERT-HEK
python pilot/scripts/proxy_select.py pilot --elements $TEST --common-eval --tag ce_test
python pilot/scripts/prereg_test.py pilot ce_test

# Siraj et al. 2026: extract data_satmut.zip (Zenodo 10.5281/zenodo.15297965) to pilot/data/raw/siraj2026/
python pilot/scripts/siraj_prepare.py pilot
python pilot/scripts/siraj_prepare.py pilot --ref-norm
python pilot/scripts/alphagenome_score.py pilot --variants data/siraj/variants_grch38.tsv --out predictions/siraj_all \
    --versions ALL_FOLDS --outputs CAGE,DNASE,ATAC --all-biosamples
SET=siraj_ref sh pilot/scripts/run_siraj.sh 8

# check that the package reproduces the frozen runs of the base model
python pilot/scripts/trackpilot_reproduce.py siraj

# held-out evaluation of the frozen method and the derived tables
for ds in siraj kircher neuron siraj_fold kircher_fold siraj_enf kircher_enf neuron_enf mouse mouse_enf; do
    python pilot/scripts/v3_paper.py run $ds --jobs 12
done
python paper/v3_results.py && python paper/make_supplement.py
```

The other analyses follow the usage line at the top of each script in the table above. Enformer scoring uses
`enformer-pytorch` in a separate environment (see `pilot/scripts/enformer_score.py`).

## Data and model terms

- **Kircher et al.** (2019) *Nat Commun* 10:3583, doi:10.1038/s41467-019-11526-w; GEO GSE126550. Effect estimates are
  downloaded from the authors' repository (kircherlab/MPRA_SaturationMutagenesis) at a pinned commit.
- **Siraj et al.** (2026) *Nature*, doi:10.1038/s41586-026-10121-6; data on Zenodo, doi:10.5281/zenodo.15297965,
  CC-BY-NC-4.0. Not redistributed here.
- **Kosicki et al.** (2025) *Nat Commun* 16:4786; ENCODE ENCSR548AQS (CC BY 4.0).
- **AlphaGenome**: API and weights for non-commercial use under Google DeepMind's terms. Predictions are not
  redistributed; the scoring scripts regenerate them.
- **Enformer**: Avsec *et al.* (2021) *Nat Methods*; PyTorch port `enformer-pytorch`.

## Licence

- **Code** (`src/`, `tests/`, `examples/`, `pilot/scripts/`, `paper/*.py`): MIT, see [LICENSE](LICENSE).
- **Tables derived from the Siraj et al. data** (Siraj rows of `results/v3/`, `results/a1/siraj_*`, `results/a1/c1_siraj/`,
  `results/a1/cmp/cmp_siraj_*`, `results/a1/siraj_ref/`, `results/a1/direction/`, `results/a1/coda/coda_siraj_*`,
  `results/a1/eigconv/eigconv_siraj_*`, `results/a1/enformer_siraj/`, `paper/supplement.pdf`): CC-BY-NC-4.0, the
  licence of the source data. Cite Siraj et al. (2026) and the Zenodo record when using them.
- **Manuscript** (`paper/` text and figures): not licensed for reuse.
