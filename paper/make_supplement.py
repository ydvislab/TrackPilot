"""Tables of the manuscript and the supplement from the tracked result tables (run from the repository root):
    python paper/make_supplement.py
Inputs: results/v3/summary.tsv, results/v3/by_unit.tsv (paper/v3_results.py), results/v3/dev_selection.tsv
(pilot/scripts/v3_eval.py select), the further analyses in results/v3 (paper/v3_extra_results.py) and
results/v3/cross_locus (pilot/scripts/cross_locus_v3.py). Writes paper/table1.tex and paper/table2.tex (main text), paper/supp_tables_dev.tex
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
          "refit_random": "default re-fitted, random panel", "refit_pilot": "default re-fitted, TrackPilot panel",
          "eig": "expected information gain", "eig300": "expected information gain, 300 hypotheses",
          "static": "largest prior disagreement, one round", "disagree": "largest unweighted disagreement, one round",
          "metaridge_random": "ridge on residuals of the default, random panel",
          "metaridge_pilot": "ridge on residuals of the default, TrackPilot panel",
          "uniform": "uniform prior over tracks", "fam_after": "families from the retained tracks"}
KAP = int(open(f"{R}/coda_choice.txt").read().split("chosen kap = ")[1])
METHOD.update({f"coda_map@{KAP}": "CODA style, single track", f"coda_avg@{KAP}": "CODA style, posterior average",
               "coda_map@0": "MODEL SELECTOR style, single track", "coda_avg@0": "MODEL SELECTOR style, posterior average"})
SHORT = {"ridge_pilot": "ridge over all tracks", "lasso_pilot": "LASSO over all tracks",
         "refit_pilot": "default re-fitted", "metaridge_pilot": "ridge on residuals of the default",
         "eig": "expected information gain"}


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
    groups = [("Other panels, same inference", ["random", "topeffect", "eig", "oneround"]),
              ("Active model selection, own panel", [f"coda_map@{KAP}", f"coda_avg@{KAP}"]),
              ("Few-label regression, same panel", ["ridge_pilot", "lasso_pilot", "metaridge_pilot", "refit_pilot"]),
              ("Ablations, own panel", ["base", "no_slope", "no_asinh", "no_resid", "uniform"])]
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
    methods = ["random", "topeffect", "oneround", "eig", "eig300", "static", "disagree",
               f"coda_map@{KAP}", f"coda_avg@{KAP}", "coda_map@0", "coda_avg@0",
               "ridge_random", "lasso_random", "ridge_pilot", "lasso_pilot", "metaridge_random", "metaridge_pilot",
               "refit_random", "refit_pilot", "base", "no_slope", "no_asinh", "no_resid", "uniform", "fam_after"]
    out = [r"\begin{longtable}{@{}lllr@{}}",
           r"\caption{\tp{} minus each comparison at $k=8$ on the AlphaGenome held-out datasets: mean difference in"
           r" Spearman correlation, 95\% bootstrap interval over units, units where \tp{} is better and one-sided"
           r" Wilcoxon $P$. Ridge and LASSO over all tracks with leave-one-out penalties; an all-zero LASSO fit ranks"
           r" nothing ($\rho=0$). The re-fitted default changes the ranking only through the sign of the fitted"
           r" slope. Expected information gain: about which hypothesis holds, over the 100 (or 300) hypotheses of"
           r" largest weight. CODA and MODEL SELECTOR style: the frozen likelihood without metadata or families, prior"
           r" weight proportional to $\exp(\kappa r_t)$ with $r_t$ the correlation of track $t$ with the all-track mean"
           r" ($\kappa = " + str(KAP) + r"$, chosen on the development units; MODEL SELECTOR style: $\kappa=0$), panel"
           r" by expected information gain. Ridge on residuals of the default: the default calibrated on the panel"
           r" with the anchor's slope prior, plus ridge over all tracks on its residuals. Uniform prior: no metadata"
           r" anchor and no families. Families from the retained tracks: clustering after the tracks are hidden"
           r" instead of before.}\label{tab:s6}\\",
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


def small_table(label, caption, spec, head, body):
    return "\n".join([r"\begin{table}[H]", r"\centering", r"\caption{" + caption + r"}\label{" + label + "}",
                      r"{\small", r"\begin{tabular}{" + spec + "}", r"\toprule", head + r" \\", r"\midrule"]
                     + body + [r"\bottomrule", r"\end{tabular}}", r"\end{table}"])


def ci(m, lo, hi):
    return f"{f(m)} ({f(lo)} to {f(hi)})"


DS_NAME = {"siraj": "Siraj", "kircher": "Kircher", "neuron": "Neurons", "mouse": "Mouse cells",
           "siraj_fold": "Siraj, held-out folds", "kircher_fold": "Kircher, held-out folds",
           "siraj_enf": "Siraj, Enformer", "kircher_enf": "Kircher, Enformer", "neuron_enf": "Neurons, Enformer",
           "mouse_enf": "Mouse cells, Enformer"}


def table_direction():
    d = pd.read_csv(f"{R}/direction.tsv", sep="\t")
    body = []
    for _, r in d.iterrows():
        body.append(f"{DS_NAME[r.dataset]} & {SCEN[r.scenario]} & {int(r.units)} & {f(r.default, sign=False)} & "
                    f"{f(r.pilot_8, sign=False)} & {ci(r.pilot_8_minus_default, r.pilot_8_lo, r.pilot_8_hi)} & "
                    f"{f(r.pilot_no_offset_8, sign=False)} & "
                    f"{ci(r.pilot_no_offset_8_minus_default, r.pilot_no_offset_8_lo, r.pilot_no_offset_8_hi)} \\\\")
    return small_table("tab:s8", r"Direction of effects: share of the significant held-out variants whose sign is"
                       r" predicted correctly, $k=8$ (20 repeats; mean over units, repeats without a significant held-out"
                       r" variant skipped). Default: the sign of the label-free default; \tp{}: its posterior-average"
                       r" prediction; without offsets: the same average without the fitted intercepts, which"
                       r" \texttt{trackpilot predict} also reports. Differences from the default with 95\% bootstrap"
                       r" intervals over units. The neuron data have no significance calls.",
                       "@{}llrrrrrr@{}",
                       r"Data & Scenario & Units & Default & \tp{} & $-$ default & Without offsets & $-$ default", body)


def table_applicability():
    d = pd.read_csv(f"{R}/applicability.tsv", sep="\t")
    body = []
    for ds in DS_NAME:
        g = d[d.dataset == ds]
        first = True
        for scen in ["all", "hide_exact", "hide_matched"]:
            r = {thr: g[(g.scenario == scen) & (g.threshold == thr)] for thr in (0.5, 0.2)}
            if r[0.5].empty:
                continue
            a, b = r[0.5].iloc[0], r[0.2].iloc[0]
            body.append(f"{DS_NAME[ds] if first else ''} & {SCEN[scen]} & {f(a.unchecked_minus_default)} & "
                        f"{100 * a.fallback:.0f}\\% & {ci(a.checked_minus_unchecked, a.cu_lo, a.cu_hi)} & "
                        f"{ci(a.checked_minus_default, a.cd_lo, a.cd_hi)} & {100 * b.fallback:.0f}\\% & "
                        f"{f(b.checked_minus_default)} \\\\")
            first = False
    return small_table("tab:s9", r"Applicability check after $k=8$ measurements (20 repeats; mean over units). The"
                       r" check compares the log evidence of the measured labels with that of 200 random permutations;"
                       r" if the permutation $P$ exceeds the threshold, the label-free default is returned instead of"
                       r" the posterior average. Threshold 0.5: the package default, chosen for the base model on"
                       r" development units; 0.2: the stricter option. Unchecked: \tp{} without the check. Differences"
                       r" with 95\% bootstrap intervals over units.",
                       "@{}llrrrrrr@{}",
                       r" & & Unchecked & \multicolumn{3}{c}{Threshold 0.5} & \multicolumn{2}{c}{Threshold 0.2} \\"
                       "\n" r"\cmidrule(lr){4-6}\cmidrule(l){7-8}" "\n"
                       r"Data & Scenario & $-$ default & Fallback & Checked $-$ unchecked & Checked $-$ default &"
                       r" Fallback & Checked $-$ default", body)


def table_quartiles():
    d = pd.read_csv(f"{R}/quartiles.tsv", sep="\t")
    body = []
    for scen in ["all", "hide_exact", "hide_matched"]:
        for _, r in d[d.scenario == scen].iterrows():
            body.append(f"{SCEN[scen] if r.quartile == 1 else ''} & {int(r.quartile)} & {int(r.units)} & "
                        f"{f(r.gap, sign=False)} & {f(r.default, sign=False)} & {f(r.trackpilot, sign=False)} & "
                        f"{ci(r.gain, r.gain_lo, r.gain_hi)} & {int(r.better)} \\\\")
    return small_table("tab:s10", r"Where the gain is: the 63 Siraj test loci in quartiles of the gap between the"
                       r" label-free default and the best single track chosen with all held-out labels (1: smallest"
                       r" gap), $k=8$, 20 repeats. Gain: \tp{} minus the default, with its 95\% bootstrap interval over"
                       r" loci; better: loci in which \tp{} is better.", "@{}llrrrrrr@{}",
                       r"Scenario & Quartile & Loci & Gap & Default & \tp{} & Gain & Better", body)


def table_lines():
    d = pd.read_csv(f"{R}/lines_without_tracks.tsv", sep="\t")
    body = []
    for model, g in d.groupby("model", sort=False):
        first = True
        for _, r in g.iterrows():
            body.append(f"{model if first else ''} & {r.region} & {r.cell} & {f(r.proxy_mean, sign=False)} & "
                        f"{f(r.tp_profiled, sign=False)} & {f(r.all_track_mean, sign=False)} & "
                        f"{f(r.tp_unprofiled, sign=False)} & {f(r.random_unprofiled, sign=False)} \\\\")
            first = False
        m = g.mean(numeric_only=True)
        body.append(f" & Mean & & {f(m.proxy_mean, sign=False)} & {f(m.tp_profiled, sign=False)} & "
                    f"{f(m.all_track_mean, sign=False)} & {f(m.tp_unprofiled, sign=False)} & "
                    f"{f(m.random_unprofiled, sign=False)} \\\\")
    return small_table("tab:s11", r"Kircher test regions measured in human cell lines without tracks of their own"
                       r" (flagged before any run; the proxy biosample was named from metadata: K562 for HEL 92.1.7,"
                       r" melanocytes for SK-MEL-28, SK-N-SH and astrocytes for the glioblastoma lines), $k=8$, 20"
                       r" repeats; Spearman $\rho$. Profiled: the proxy tracks form the anchor; unprofiled: they are"
                       r" hidden; random: a random panel with \tp{}'s inference.", "@{}lllrrrrr@{}",
                       r" & & & \multicolumn{2}{c}{Profiled} & \multicolumn{3}{c}{Unprofiled} \\"
                       "\n" r"\cmidrule(lr){4-5}\cmidrule(l){6-8}" "\n"
                       r"Model & Region & Cell line & Proxy mean & \tp{} & All-track mean & \tp{} & Random", body)


def table_cover():
    d = pd.read_csv(f"{R}/eig_cover.tsv", sep="\t")
    body = []
    for ds in ["siraj", "kircher", "neuron"]:
        g = d[d.dataset == ds]
        first = True
        for scen in ["all", "hide_exact", "hide_matched"]:
            for m in ["eig", "eig300"]:
                r = g[(g.scenario == scen) & (g.method == m)]
                if r.empty:
                    continue
                r = r.iloc[0]
                d8 = row(ds, scen, "eig300", 8) if m == "eig300" else None
                diff = f(row(ds, scen, "eig", 8).rho - d8.rho) if d8 is not None else ""
                body.append(f"{DS_NAME[ds] if first else ''} & {SCEN[scen] if m == 'eig' else ''} & "
                            f"{100 if m == 'eig' else 300} & {r.first_median:.2f} ({r.first_min:.2f}) & "
                            f"{r.lowest_median:.2f} ({r.lowest_min:.2f}) & {diff} \\\\")
                first = False
    return small_table("tab:s12", r"Convergence of the information-gain panel: posterior mass held by the 100 or 300"
                       r" hypotheses of largest weight over which the gain is computed, at the first choice and the"
                       r" lowest over the 16 choices (median over runs, minimum in brackets), and the difference in"
                       r" mean Spearman $\rho$ at $k=8$ between the panels with 100 and 300 hypotheses.",
                       "@{}llrrrr@{}", r"Data & Scenario & Hypotheses & First choice & Lowest & 100 $-$ 300, $k=8$",
                       body)


def table_cross_locus():
    d = pd.read_csv(f"{R}/cross_locus/secondary.tsv", sep="\t")
    lam = open(f"{R}/cross_locus/choice.txt").read().split("chosen lam = ")[1].strip()
    body = []
    for scen in ["all", "hide_exact", "hide_matched"]:
        g = d[(d.scenario == scen)]
        first = True
        for _, r in g.iterrows():
            single = f(r.single, sign=False) if not pd.isna(r.single) else ""
            dflt = f(r.default, sign=False) if not pd.isna(r.default) else ""
            pos = f"{int(r.positive)}/{int(r.loci)}" if not pd.isna(r.positive) else ""
            body.append(f"{SCEN[scen] if first else ''} & {int(r.k)} & {int(r.m)} & {dflt} & {single} & "
                        f"{f(r.cross, sign=False)} & {f(r.cross_minus_single)} & {pos} \\\\")
            first = False
    return small_table("tab:s13", r"Cross-locus prior with the frozen method on the 63 Siraj test loci (20 repeats):"
                       r" the target's prior is mixed with the average posterior of $m$ other loci of the same cell"
                       r" type after eight measurements, with weight $\lambda = " + lam + r"$ chosen on the"
                       r" development loci; the target still uses only its own $k$ labels. Single: \tp{} without the"
                       r" mixture; positive: loci in which the mixture is better.", "@{}lrrrrrrr@{}",
                       r"Scenario & $k$ & $m$ & Default & Single & Cross-locus & $-$ single & Positive", body)


def supp_tables():
    parts = [r"\begin{figure}[H]", r"\centering", r"\includegraphics{figures/fig_s1_siraj_by_locus.pdf}",
             r"\caption{Per-locus differences on the 63 Siraj test loci at $k=8$ (averaged over repeats and both cell"
             r" types): \tp{} minus the label-free default of each scenario. \cnum{1}~Harm threshold of V2 ($-0.05$)."
             r" Source: \texttt{paper/make\_figures.py}.}", r"\label{fig:s1}", r"\end{figure}",
             table_s5(), table_s6(), table_s7(), table_direction(), table_applicability(),
             table_quartiles(), table_lines(), table_cover(), table_cross_locus()]
    open("paper/supp_tables.tex", "w", encoding="utf8").write("\n\n".join(parts) + "\n")


if __name__ == "__main__":
    table_s3()
    table1()
    table2()
    supp_tables()
    print("wrote paper/table1.tex, paper/table2.tex, paper/supp_tables_dev.tex, paper/supp_tables.tex")
