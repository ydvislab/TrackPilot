#!/bin/sh
# Revision checks from the pre-submission review of 2026-12-09.
# Both are post hoc and descriptive: the frozen method and every pre-registered verdict stay as they are.
#
#  (1) Track families computed from the retained tracks only (--family-after-mask), as if hidden tracks did not exist.
#      The frozen method clusters all tracks before hiding any. Affects only the scenarios with hidden tracks and
#      only the family prior (the profiled scenario and the uniform-prior Kircher test are unchanged).
#      a. Siraj, main configuration, labels relative to the reference oligo; compared locus by locus with the frozen runs.
#      b. Kircher test regions, frozen configuration (Supplementary Table S15, AlphaGenome column).
#  (2) The recommended workflow, a one-round panel chosen before any measurement followed by the applicability check
#      (p* = 0.5), on the applicability test units; compared with the evaluated configuration (sequential panel +
#      check). Run without and with (1).
#
# usage (from the repository root, on the machine that holds pilot/data and pilot/predictions):
#   sh pilot/scripts/run_revision_checks.sh [parallel jobs, default 8]
# Outputs (tracked, small): results/a1/revision/
#   fammask_siraj/{siraj_decision.txt, siraj_by_locus.tsv, siraj_secondary.tsv, fammask_delta.tsv}
#   fammask_kircher.tsv
# and results/a1/applicability/{workflow.txt, workflow.tsv, workflow_fam.txt, workflow_fam.tsv}
PY=${PY:-.venv/bin/python}
J=${1:-8}
OUT=results/a1/revision
LOG=pilot/results/revision_logs
set -e
mkdir -p "$OUT" "$LOG"

if [ "$2" = "--siraj-one" ]; then
  l=$3
  "$PY" pilot/scripts/proxy_select.py pilot --variants data/siraj_ref/proxy_variants.tsv --pred-dir predictions/siraj_all \
    --common-eval --anchor-prior 0.95 --family-prior --controls --family-after-mask --elements "$l.K562,$l.HEPG2" \
    --tag "siraj_ref_fammask/$l" > "$LOG/$l.log" 2>&1 || echo "FAIL siraj $l"
  exit 0
fi
if [ "$2" = "--kircher-one" ]; then
  e=$3
  "$PY" pilot/scripts/proxy_select.py pilot --common-eval --anchor-prior 0.95 --family-prior --controls \
    --family-after-mask --elements "$e" --tag "v2_fammask/$e" > "$LOG/kircher_$e.log" 2>&1 || echo "FAIL kircher $e"
  exit 0
fi

echo "== (1a) Siraj, families after masking"
ls pilot/predictions/siraj_all/*__ALL_FOLDS.tsv.gz | xargs -n 1 basename | sed 's/__ALL_FOLDS.tsv.gz//' > "$LOG/loci.txt"
echo "$(wc -l < "$LOG/loci.txt" | tr -d ' ') loci"
xargs -P "$J" -n 1 sh "$0" "$J" --siraj-one < "$LOG/loci.txt"
"$PY" pilot/scripts/siraj_report.py pilot/results/proxy_select_siraj_ref_fammask "$OUT/fammask_siraj"
"$PY" pilot/scripts/c1_siraj_compare.py results/a1/siraj_ref/siraj_by_locus.tsv "$OUT/fammask_siraj/siraj_by_locus.tsv" \
  "$OUT/fammask_siraj/fammask_delta.tsv"

echo "== (1b) Kircher test regions, frozen configuration, families after masking"
ls pilot/results/proxy_select_v2/p0.95_fam/ > "$LOG/kircher_elements.txt"
xargs -P "$J" -n 1 sh "$0" "$J" --kircher-one < "$LOG/kircher_elements.txt"
"$PY" pilot/scripts/fammask_compare.py pilot/results/proxy_select_v2/p0.95_fam pilot/results/proxy_select_v2_fammask \
  "$OUT/fammask_kircher.tsv"

echo "== (2) one-round panel + applicability check"
if [ ! -f pilot/results/applicability/test.tsv.gz ]; then
  echo "sequential reference missing: running the applicability test units first (slow)"
  "$PY" pilot/scripts/applicability_check.py run --stage test --jobs "$J"
fi
"$PY" pilot/scripts/applicability_check.py workflow --pstar 0.5 --jobs "$J"
"$PY" pilot/scripts/applicability_check.py workflow --pstar 0.5 --jobs "$J" --family-after-mask

echo "done: see $OUT/ and results/a1/applicability/workflow*.txt"
