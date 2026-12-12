#!/bin/sh
# The further held-out analyses of the frozen method (v3_extra.py, cross_locus_v3.py), in order.
# usage (from the repository root): sh pilot/scripts/run_v3_extra.sh > pilot/results/v3_extra/run.log 2>&1
PY=${PY:-python}
set -e
date
(
  "$PY" pilot/scripts/v3_extra.py run kircher_dev --jobs 5
  "$PY" pilot/scripts/v3_extra.py run kircher --jobs 17
) &
"$PY" pilot/scripts/v3_extra.py run siraj_dev --jobs 14 --load-jobs 6
wait
date
"$PY" pilot/scripts/v3_extra.py run siraj --jobs 30
"$PY" pilot/scripts/v3_extra.py run neuron --jobs 30
for d in siraj_fold kircher_fold siraj_enf kircher_enf neuron_enf mouse mouse_enf; do
  "$PY" pilot/scripts/v3_extra.py run $d --jobs 30
done
date
"$PY" pilot/scripts/cross_locus_v3.py single --jobs 30
"$PY" pilot/scripts/cross_locus_v3.py dev --jobs 30
"$PY" pilot/scripts/cross_locus_v3.py test --jobs 30
"$PY" pilot/scripts/cross_locus_v3.py evaluate
date
echo ALL DONE
