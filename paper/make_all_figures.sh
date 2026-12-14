#!/bin/sh
# Redraw every figure of the manuscript and the supplement in the shared style (paper/figstyle.py).
# usage (from the repository root): sh paper/make_all_figures.sh
# Figs 2 and S1 are drawn from results/v3. On the machine that holds pilot/data and pilot/predictions, Fig. 1a and
# Fig. 2 are recomputed from the data first;
# elsewhere Fig. 1a is drawn from results/a1/figdata/ and Fig. 2 is skipped (its run data are local only).
PY=${PY:-.venv/bin/python}
set -e
"$PY" paper/make_fig1.py                       # Fig. 1   -> paper/figures/fig1_overview.pdf
"$PY" paper/make_figures.py                    # Fig. 3, Fig. S1 -> paper/figures/fig_curves.pdf, fig_s1_siraj_by_locus.pdf
if [ -d pilot/predictions/alphagenome_all ]; then
  "$PY" paper/make_worked_example.py           # Fig. 2   -> paper/figures/fig_worked_example.pdf
else
  echo "skip Fig. 2: pilot/predictions/alphagenome_all not present"
fi
echo "done: paper/figures/"
