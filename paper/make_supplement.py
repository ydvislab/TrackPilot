"""Tables of the manuscript and the supplement from the tracked result tables (run from the repository root):
    python paper/make_supplement.py
Inputs: results/v3/summary.tsv, results/v3/by_unit.tsv (paper/v3_results.py), results/v3/dev_selection.tsv
(pilot/scripts/v3_eval.py select). Writes paper/table1.tex and paper/table2.tex (main text), paper/supp_tables_dev.tex
(Table S3) and paper/supp_tables.tex (Section S2). No number is typed by hand.
"""
import json

import numpy as np
import pandas as pd

R = "results/v3"
SCEN = {"all": "profiled", "hide_exact": "related-only", "hide_matched": "unprofiled"}
DEFAULT_NAME = {"all": "matched mean", "hide_exact": "related-cell mean", "hide_matched": "all-track mean"}
DATA = {  # dataset: (label, units word)
    "siraj": ("Siraj, 63 loci", "loci"), "kircher": ("Kircher, 11 regions", "regions"),
    "neuron": ("Neurons, 80 regions", "regions"), "mouse": ("Mouse cells, 5 regions", "regions"),
    "siraj_enf": ("Enformer: Siraj, 20 loci", "loci"), "kircher_enf": ("Enformer: Kircher, 11 regions", "regions"),
    "neuron_enf": ("Enformer: neurons, 80 regions", "regions"), "mouse_enf": ("Enformer: mouse cells, 5 regions", "regions"),
    "siraj_fold": ("Held-out-fold checkpoints: Siraj, 63 loci", "loci"),
    "kircher_fold": ("Held-out-fold checkpoints: Kircher, 11 regions", "regions"),
}
METHOD = {"random": "random panel", "topeffect": "largest predicted effects", "oneround": "one-round panel",
          "pilot": "TrackPilot", "base": "base model", "no_slope": "without the slope prior",
          "no_asinh": "without the transform", "no_resid": "without the shared residual",
          "ridge_random": "ridge, random panel", "lasso_random": "LASSO, random panel",
          "ridge_pilot": "ridge, TrackPilot panel", "lasso_pilot": "LASSO, TrackPilot panel",
          "refit_random": "default re-fitted, random panel", "refit_pilot": "default re-fitted, TrackPilot panel"}
SHORT = {"ridge_pilot": "ridge over all tracks", "lasso_pilot": "LASSO over all tracks",
         "refit_pilot": "default re-fitted"}


def f(x, d=3, sign=True):
    if pd.isna(x):
        return "--"
    if round(x, d) == 0:
        return f"{0:.{d}f}"
    s = f"{x:+.{d}f}" if sign else f"{x:.{d}f}"
    return s.replace("-", "$-$")


def pval(p):
    if pd.isna(p):
        return "--"
    if p >= 0.001:
        return f"{p:.3f}"
    m, e = f"{p:.0e}".split("e")
    return f"${m}\\times10^{{{int(e)}}}$"


S = pd.read_csv(f"{R}/summary.tsv", sep="\t")


def row(ds, scen, method, k):
    r = S[(S.dataset == ds) & (S.scenario == scen) & (S.method == method) & (S.k == k)]
    return None if r.empty else r.iloc[0]


def table1():
    """Held-out accuracy against the label-free default, AlphaGenome."""
    ks = [1, 2, 4, 8, 16]
    lines = [r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}llr" + "r" * len(ks) + "rr@{}}", r"\toprule",
             r" & & Default & \multicolumn{" + str(len(ks)) + r"}{c}{\tp{} $-$ default, $k$ measured} & \multicolumn{2}{c}{$k=8$} \\",
             r"\cmidrule(lr){4-" + str(3 + len(ks)) + r"}\cmidrule(l){" + str(4 + len(ks)) + "-" + str(5 + len(ks)) + "}",
             r"Data & Scenario & $\rho$ & " + " & ".join(str(k) for k in ks) + r" & 95\% interval & better \\", r"\midrule"]
    for ds in ["siraj", "kircher", "neuron"]:
        first = True
        for scen in ["all", "hide_exact", "hide_matched"]:
            r8 = row(ds, scen, "pilot", 8)
            if r8 is None:
                continue
            vals = [f(row(ds, scen, "pilot", k).vs_default) for k in ks]
            lines.append(f"{DATA[ds][0] if first else ''} & {SCEN[scen]} & {f(r8.default, sign=False)} & "
                         + " & ".join(vals) + f" & {f(r8.vs_default_lo)} to {f(r8.vs_default_hi)} & "
                         f"{int(r8.vs_default_better)}/{int(r8.units)} \\\\")
            first = False
    lines += [r"\bottomrule", r"\end{tabular*}"]
    open("paper/table1.tex", "w", encoding="utf8").write("\n".join(lines) + "\n")


def table2():
    """Siraj test loci: TrackPilot minus other panels, regression and ablations."""
    groups = [("Other panels, same inference", ["random", "topeffect", "oneround"]),
              ("Few-label regression, same panel", ["ridge_pilot", "lasso_pilot", "refit_pilot"]),
              ("Ablations, own panel", ["base", "no_slope", "no_asinh", "no_resid"])]
    cols = [("all", 8), ("hide_exact", 8), ("hide_matched", 8), ("hide_matched", 2)]
    lines = [r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}l" + "r" * len(cols) + "@{}}", r"\toprule",
             r"\tp{} minus & " + " & ".join(f"{SCEN[s]}, $k={k}$" for s, k in cols) + r" \\", r"\midrule"]
    for title, methods in groups:
        lines.append(r"\multicolumn{" + str(1 + len(cols)) + r"}{@{}l}{\textit{" + title + r"}} \\")
        for m in methods:
            cells = []
            for s, k in cols:
                r = row("siraj", s, m, k)
                cells.append("--" if r is None or pd.isna(r.get("tp_minus")) else
                             f"{f(r.tp_minus)} ({int(r.tp_minus_better)})")
            lines.append(f"\\quad {SHORT.get(m, METHOD[m])} & " + " & ".join(cells) + r" \\")
    lines.append(r"\midrule")
    cells = [f(row("siraj", s, "pilot", k).rho, sign=False) for s, k in cols]
    lines.append(r"\tp{} (mean $\rho$) & " + " & ".join(cells) + r" \\")
    cells = [f(row("siraj", s, "best_track", 0).rho, sign=False) for s, k in cols]
    lines.append(r"Best single track, all labels (reference) & " + " & ".join(cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular*}"]
    open("paper/table2.tex", "w", encoding="utf8").write("\n".join(lines) + "\n")


def candidates(opts):
    """Values of C1-C6 in one configuration; blank where it keeps the base model's value."""
    o = json.loads(opts) if isinstance(opts, str) and opts else {}
    c3 = "slope_center" in o or "slope_sd" in o
    return [f"{o['default_prior']:g}" if o.get("default_prior") else "",
            {"asinh": "asinh", "rank": "ranks"}.get(o.get("transform"), ""),
            f"{o['slope_center']:g}" if "slope_center" in o else "",
            {"family": "fam.", "family+assay": "fam.+assay"}.get(o.get("mean_hypotheses"), ""),
            f"{o['slope_sd']:g}" if "slope_sd" in o else ("1" if c3 else ""),
            f"{o['residual_tau2']:g}" if o.get("residual_tau2") else ""]


def table_s3():
    d = pd.read_csv(f"{R}/dev_selection.tsv", sep="\t", keep_default_na=False).replace("", np.nan)
    head = (r"C1 & C2 & C3 & C4 & C5 & C6 & Objective & $k\le4$ & Profiled & Neurons & Meets & Kircher \\")
    lines = [r"\begin{longtable}{@{}llllllrrrrcr@{}}",
             r"\caption{Every configuration compared on the development units (repeats 0--4), ordered by the objective."
             r" C1--C6: values of the candidates of Table~S2, blank where the base model's value is kept (C5 is shown"
             r" whenever C3 is changed). Objective: gain over the base model at $k=8$, mean of the three scenarios"
             r" (Siraj development loci). Constraints, each at least $-0.005$ to meet the rule: $k\le4$, the lowest of"
             r" the six means at $k=2$ and 4 minus the default (Siraj); Profiled, $k=8$, minus the base model (Siraj);"
             r" Neurons, unprofiled, $k=8$, minus the all-track mean (neuron development regions). Kircher: mean of the"
             r" profiled and unprofiled scenarios at $k=8$ minus the base model on the five development experiments,"
             r" recorded but not part of the rule (--: not run). First row: the frozen method; row with no candidate"
             r" values: the base model. Source: \texttt{results/v3/dev\_selection.tsv}.}\label{tab:s3}\\",
             r"\toprule", head, r"\midrule", r"\endfirsthead", r"\toprule", head, r"\midrule", r"\endhead"]
    for _, r in d.iterrows():
        kir = f(float(r.kircher_k8_vs_v2)) if not pd.isna(r.kircher_k8_vs_v2) else "--"
        lines.append(" & ".join(candidates(r.opts)) + f" & {f(float(r.objective))} & {f(float(r.small_k_vs_default))} & "
                     f"{f(float(r.profiled_k8_vs_v2))} & {f(float(r.neuron_k8_vs_default))} & "
                     f"{'yes' if str(r.ok) == 'True' else 'no'} & {kir} \\\\")
    lines += [r"\bottomrule", r"\end{longtable}"]
    open("paper/supp_tables_dev.tex", "w", encoding="utf8").write("\n".join(lines) + "\n")


def table_s5():
    """Accuracy against k on every held-out dataset."""
    ks = [1, 2, 4, 8, 16]
    out = [r"\begin{longtable}{@{}llrrrrrrr@{}}",
           r"\caption{Held-out accuracy against the number of measured variants $k$ (20 repeats; mean over units). Default:"
           r" the label-free default of the scenario; \tp{}: panel chosen one variant at a time; one round: panel fixed"
           r" before any measurement; random: random panel, same inference; base: the base model with its own panel;"
           r" $\Delta$: \tp{} minus default with its 95\% bootstrap interval over units; best track: the single track"
           r" chosen with all held-out labels (a reference that no method can use; with few held-out variants per unit,"
           r" as in the neuron tiles, the best of a thousand tracks is high by chance). One-round and base-model panels"
           r" were run on the Siraj, Kircher and neuron test units with AlphaGenome only.}\label{tab:s5}\\",
           r"\toprule", r"Scenario & $k$ & Default & \tp{} & One round & Random & Base & $\Delta$ (95\% interval) & Best track \\",
           r"\midrule", r"\endfirsthead", r"\toprule",
           r"Scenario & $k$ & Default & \tp{} & One round & Random & Base & $\Delta$ (95\% interval) & Best track \\",
           r"\midrule", r"\endhead"]
    for ds, (label, _) in DATA.items():
        if not (S.dataset == ds).any():
            continue
        out.append(r"\multicolumn{9}{@{}l}{\textit{" + label + r"}} \\")
        for scen in ["all", "hide_exact", "hide_matched"]:
            if row(ds, scen, "pilot", 8) is None:
                continue
            best = row(ds, scen, "best_track", 0)
            for k in ks:
                p = row(ds, scen, "pilot", k)
                cells = [f(p.default, sign=False), f(p.rho, sign=False)]
                for m in ["oneround", "random", "base"]:
                    r = row(ds, scen, m, k)
                    cells.append(f(r.rho, sign=False) if r is not None else "--")
                cells.append(f"{f(p.vs_default)} ({f(p.vs_default_lo)} to {f(p.vs_default_hi)})")
                cells.append(f(best.rho, sign=False) if k == ks[0] else "")
                out.append(f"{SCEN[scen] if k == ks[0] else ''} & {k} & " + " & ".join(cells) + r" \\")
    out += [r"\bottomrule", r"\end{longtable}"]
    return "\n".join(out)


def table_s6():
    """Comparisons at k = 8 on every AlphaGenome held-out dataset."""
    methods = ["random", "topeffect", "oneround", "ridge_random", "lasso_random", "ridge_pilot", "lasso_pilot",
               "refit_random", "refit_pilot", "base", "no_slope", "no_asinh", "no_resid"]
    out = [r"\begin{longtable}{@{}lllr@{}}",
           r"\caption{\tp{} minus each comparison at $k=8$ on the AlphaGenome held-out datasets: mean difference in"
           r" Spearman correlation, 95\% bootstrap interval over units, units where \tp{} is better and one-sided"
           r" Wilcoxon $P$. Ridge and LASSO over all tracks with leave-one-out penalties; an all-zero LASSO fit ranks"
           r" nothing ($\rho=0$). The re-fitted default changes the ranking only through the sign of the fitted"
           r" slope.}\label{tab:s6}\\",
           r"\toprule", r"Scenario & \tp{} minus & Difference (95\% interval) & Better, $P$ \\", r"\midrule",
           r"\endfirsthead", r"\toprule", r"Scenario & \tp{} minus & Difference (95\% interval) & Better, $P$ \\",
           r"\midrule", r"\endhead"]
    for ds in ["siraj", "kircher", "neuron"]:
        out.append(r"\multicolumn{4}{@{}l}{\textit{" + DATA[ds][0] + r"}} \\")
        for scen in ["all", "hide_exact", "hide_matched"]:
            first = True
            for m in methods:
                r = row(ds, scen, m, 8)
                if r is None or pd.isna(r.get("tp_minus")):
                    continue
                out.append(f"{SCEN[scen] if first else ''} & {METHOD[m]} & {f(r.tp_minus)} ({f(r.tp_minus_lo)} to "
                           f"{f(r.tp_minus_hi)}) & {int(r.tp_minus_better)}/{int(r.units)}, {pval(r.tp_minus_p)} \\\\")
                first = False
    out += [r"\bottomrule", r"\end{longtable}"]
    return "\n".join(out)


def table_s7():
    """Mouse-cell regions, per region."""
    U = pd.read_csv(f"{R}/by_unit.tsv", sep="\t")
    out = [r"\begin{table}[H]", r"\centering",
           r"\caption{Kircher experiments in mouse cell lines, which no human track profiles (five regions; the two ZRS"
           r" experiments averaged), $k=8$, 20 repeats. Profiled: the human proxy tracks named from metadata form the"
           r" anchor; unprofiled: they are hidden. Mean Spearman correlation of the default, \tp{} and a random panel"
           r" with the same inference, and the best single track chosen with all labels.}\label{tab:s7}",
           r"{\small", r"\begin{tabular}{@{}lllrrrr@{}}", r"\toprule",
           r"Model & Region & Scenario & Default & \tp{} & Random & Best track \\", r"\midrule"]
    for ds, model in [("mouse", "AlphaGenome"), ("mouse_enf", "Enformer")]:
        u = U[U.dataset == ds]
        if u.empty:
            continue
        first = True
        for unit in sorted(u.unit.unique()):
            for scen in ["all", "hide_matched"]:
                g = u[(u.unit == unit) & (u.scenario == scen)].set_index(["method", "k"]).rho
                if g.empty:
                    continue
                out.append(f"{model if first else ''} & {unit if scen == 'all' else ''} & {SCEN[scen]} & "
                           f"{f(g[('default', 0)], sign=False)} & {f(g[('pilot', 8)], sign=False)} & "
                           f"{f(g[('random', 8)], sign=False)} & {f(g[('best_track', 0)], sign=False)} \\\\")
                first = False
    out += [r"\bottomrule", r"\end{tabular}}", r"\end{table}"]
    return "\n".join(out)


def supp_tables():
    parts = [r"\begin{figure}[H]", r"\centering", r"\includegraphics{figures/fig_s1_siraj_by_locus.pdf}",
             r"\caption{Per-locus differences on the 63 Siraj test loci at $k=8$ (averaged over repeats and both cell"
             r" types): \tp{} minus the label-free default of each scenario. \cnum{1}~Harm threshold of V2 ($-0.05$)."
             r" Source: \texttt{paper/make\_figures.py}.}", r"\label{fig:s1}", r"\end{figure}",
             table_s5(), table_s6(), table_s7()]
    open("paper/supp_tables.tex", "w", encoding="utf8").write("\n\n".join(parts) + "\n")


if __name__ == "__main__":
    table_s3()
    table1()
    table2()
    supp_tables()
    print("wrote paper/table1.tex, paper/table2.tex, paper/supp_tables_dev.tex, paper/supp_tables.tex")
