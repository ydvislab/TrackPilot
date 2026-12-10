#!/bin/sh
# Redraw every figure of the manuscript and the supplement in the shared style (paper/figstyle.py).
# usage (from the repository root): sh paper/make_all_figures.sh
# On the machine that holds pilot/data and pilot/predictions, Fig. 1a and Fig. 3 are recomputed from the data first;
# elsewhere Fig. 1a is drawn from results/a1/figdata/ and Fig. 3 is skipped (its run data are local only).
PY=${PY:-.venv/bin/python}
set -e
"$PY" paper/make_fig1.py                       # Fig. 1   -> paper/figures/fig1_overview.pdf
"$PY" paper/make_figures.py                    # Fig. 2   -> paper/figures/fig_siraj.pdf
if [ -d pilot/predictions/alphagenome_all ]; then
  "$PY" paper/make_worked_example.py           # Fig. 3   -> paper/figures/fig_worked_example.pdf
else
  echo "skip Fig. 3: pilot/predictions/alphagenome_all not present"
fi
"$PY" paper/make_fig_s1.py                     # Fig. S1  -> paper/figures/fig_s1_kircher_curve.pdf
echo "done: paper/figures/"
