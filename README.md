# TrackPilot

**Choosing which genomic foundation-model tracks to rely on for a cell type, from a handful of measured variants.**

Genomic foundation models such as AlphaGenome predict the effect of a variant on about a thousand tracks (cell types ×
assays). A laboratory studying variants in its own cell type has to decide which tracks to trust, and the
metadata-matched track is often not the best one or does not exist. TrackPilot treats every track as a hypothesis
with an unknown affine calibration, starts from the metadata-matched tracks when they exist, proposes a small pilot
panel of variants on which the tracks disagree, and turns the measured effects into a posterior-weighted prediction
for every other variant.

This repository contains the TrackPilot package and the code, pre-registrations and summary tables behind the
manuscript *TrackPilot: adapting genomic foundation model predictions with targeted variant measurements*
(`paper/`).

## Installation

Python ≥ 3.10.

```bash
git clone https://github.com/ydvislab/TrackPilot
cd TrackPilot
pip install -e .                    # package and command-line tool
pip install -e ".[alphagenome]"     # optional: score regions with AlphaGenome (needs your own API key)
pytest                              # unit tests
```

## Usage

1. **`trackpilot suggest`** picks a pilot panel: the `k` variants (default 8) whose measurement best tells the
   tracks apart. The whole panel is fixed in one round, so it can be ordered at once.
2. **`trackpilot predict`** takes the measured effects and returns the posterior over tracks, a calibrated
   prediction for every unmeasured variant (the posterior average), the same prediction without the fitted offsets
   (`prediction_no_offset`, for calling effect directions), and an HTML report. An applicability check compares the
   fit of the labels with that of shuffled labels; if they fit no better (P > 0.5), `prediction_checked` falls back
   to the label-free default (matched-track or all-track mean), a ranking score in standardised track units.
   `checked_source` says which branch was used.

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
  `trackpilot score-alphagenome --region chr:start-end -o predictions.tsv.gz` scores every substitution of a region
  with AlphaGenome (key in `ALPHAGENOME_API_KEY`).
- *`--anchor`*: keywords naming your cell type in the track metadata (e.g. `K562`, or `liver;hepatocyte`). The mean
  of the matching tracks becomes the anchor hypothesis with prior mass 0.95. Without a match, the prior is spread
  equally over families of near-identical tracks.
- *Labels*: a TSV/CSV with `variant_id` and `effect` (e.g. log2 fold change, alternative vs reference).
- *`-k`*: the number of variants to measure. 8 is the budget used in the paper's tests; accuracy kept rising up to
  16, and with 2–4 labels the prediction can fall below the label-free default.
  `trackpilot suggest ... --measured first_round.tsv` proposes a further round given labels already measured.
- *Python*: `TrackPilot(X, anchor_mask).suggest(8)`, `.fit(labels).predict()`; see `src/trackpilot/core.py`.

The parameters are those frozen before the paper's tests (α = 0.1, β = 0.5, anchor prior 0.95, track families at
correlation 0.9). A region of 1,353 variants × 1,018 tracks takes about 1 s to set up, 0.1 s per panel and 0.01 s
per prediction on a laptop.

## Repository layout

```
src/trackpilot/      the package: core.py (method), io.py (input), cli.py (commands), report.py, alphagenome.py
tests/               unit tests; test_reproduce.py checks the package against the paper's frozen runs (local data)
examples/            synthetic example (make_example.py regenerates it)
pilot/scripts/       data preparation, scoring and every analysis of the paper (see below)
pilot/data/ ...      downloaded data, predictions and per-run results (not tracked)
results/a1/          tracked summary tables from which the paper's numbers and supplementary tables are built
paper/               manuscript, supplement, figure and table scripts, LaTeX bundle (TrackPilot-LaTeX.zip)
docs/internal/       pre-registrations and analysis specifications (Chinese), each committed before its runs
```

## Manuscript sections and scripts

| Manuscript | Scripts (`pilot/scripts/` unless noted) | Tracked results (`results/a1/`) |
|---|---|---|
| Methods (TrackPilot) | `src/trackpilot/core.py`; evaluation harness `proxy_select.py` | |
| Data: Kircher et al. | `download_data.py`, `build_variant_table.py` | |
| Data: Siraj et al. | `siraj_prepare.py` (`--ref-norm`: effects relative to the reference oligo) | |
| Data: Kosicki et al. (neurons) | `kosicki_prepare.py` | |
| Predictions | `alphagenome_score.py`, `enformer_score.py`; held-out folds `fold_map.py`, `run_siraj_folds.sh` | |
| Pre-registered Siraj test (Table 1, Fig. 2) | `run_siraj.sh` (`SET=siraj_ref`) → `siraj_report.py`; `paper/make_figures.py` | `siraj_ref/` |
| Pre-registered Kircher test (Table 2, Fig. S1) | `proxy_select.py --common-eval` → `prereg_test.py`, `a1_report.py`; `paper/make_fig_s1.py` | `common_eval_*` |
| Figures (all) | `paper/make_all_figures.sh`: `paper/make_fig1.py` (Fig. 1; also the editable `paper/figures/fig1_overview.pptx`), `paper/make_figures.py` (Fig. 2), `paper/make_worked_example.py` (Fig. 3; needs the local predictions), `paper/make_fig_s1.py` (Fig. S1); shared style `paper/figstyle.py` | `figdata/`, `siraj_ref/`, `fig_s1_kircher_curve_by_region.tsv` |
| Panel choice, one-round panels, number of labels | `run_comparators.sh` → `cmp_report.py`; `run_eig_check.sh` → `eig_check_report.py`; `reframe_report.py` | `cmp/`, `eigconv/`, `reframe/` |
| Regression baselines (Table 2) and active model selection (Table S5) | `proxy_select.py --regression --controls`; `run_coda.sh` → `coda_report.py` | `common_eval_regression_baselines_*`, `coda/` |
| Second foundation model (Enformer) | `enformer_score.py` and the run scripts below with `enformer` | `enformer_*/`, `*_enformer/` |
| Training exposure (held-out checkpoints) | `run_c1.sh` → `c1_report.py`; `run_siraj.sh <jobs> fold` → `c1_siraj_compare.py` | `c1_*`, `siraj_ref/c1/` |
| Direction of effects; sharing across loci | `direction_report.py`; `cross_locus.py` | `direction/`, `cross_locus/` |
| Cell types without tracks of their own | `unprofiled_report.py`; `run_kircher_mouse.sh` → `kircher_mouse_report.py`; `run_kosicki.sh` → `kosicki_report.py` | `unprofiled/`, `kircher_mouse_*/`, `kosicki_*/` |
| Applicability check | `applicability_check.py`, `kircher_mouse_check.py` | `applicability/` |
| Track families from retained tracks; one-round panel with the check (post hoc) | `run_revision_checks.sh` → `fammask_compare.py`, `applicability_check.py` | `revision/`, `applicability/workflow*` |
| Supplementary tables | `paper/make_supplement.py` | all of the above |
| Package = frozen runs | `trackpilot_reproduce.py kircher\|siraj`, `tests/test_reproduce.py` | |

## Reproducing the analyses

The summary tables in `results/a1/` are tracked, so the supplementary tables can be rebuilt without any data:
`python paper/make_supplement.py`. Rerunning the analyses needs the source data (not redistributed here) and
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

# check that the package reproduces the frozen runs
python pilot/scripts/trackpilot_reproduce.py siraj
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
- **Tables derived from the Siraj et al. data** (`results/a1/siraj_*`, `results/a1/c1_siraj/`,
  `results/a1/cmp/cmp_siraj_*`, `results/a1/siraj_ref/`, `results/a1/direction/`, `results/a1/coda/coda_siraj_*`,
  `results/a1/eigconv/eigconv_siraj_*`, `results/a1/enformer_siraj/`, `paper/supplement.pdf`): CC-BY-NC-4.0, the
  licence of the source data. Cite Siraj et al. (2026) and the Zenodo record when using them.
- **Manuscript** (`paper/` text and figures): not licensed for reuse.
