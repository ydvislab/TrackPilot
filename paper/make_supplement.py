"""Tables of the manuscript and the supplement from the tracked result tables (run from the repository root):
    python paper/make_supplement.py
Inputs: results/v3/summary.tsv, results/v3/by_unit.tsv (paper/v3_results.py), results/v3/dev_selection.tsv
(pilot/scripts/v3_eval.py select), the further analyses in results/v3 (paper/v3_extra_results.py) and
results/v3/cross_locus (pilot/scripts/cross_locus_v3.py); for AlphaGenome 2, results/ag2 (paper/ag2_results.py) and
docs/internal/ag2_conditions.tsv. Writes paper/table1.tex and paper/table2.tex (main text), paper/supp_tables_dev.tex
(Table S3), paper/supp_tables.tex (Section S2), paper/supp_ag2.tex (Section S3) and paper/supp_tracks.tex
(Section S5, from results/v3/track_rules.tsv, paper/track_rules.py). No number is typed by hand.

Every table has one style, that of the journal's template: caption (a title) above, horizontal rules only (top, below
the header, bottom; \\cmidrule under spanning headers, \\midrule only before a summary or a block of another kind),
full text width, definitions and sources in notes below, the label of a group on its first row only and space between
groups. The supplement's macros (\\tablebody, \\groupgap, \\blockgap, the L and P{} columns, tnotes) are defined in
paper/supplement.tex.
"""
import json
import os
import re

import numpy as np
import pandas as pd

R = "results/v3"
SCEN = {"all": "profiled", "hide_exact": "related-only", "hide_matched": "unprofiled"}
DEFAULT_NAME = {"all": "matched mean", "hide_exact": "related-cell mean", "hide_matched": "all-track mean"}
DATA = {  # dataset: (label, units word)
    "siraj": ("Siraj, 63 loci", "loci"), "kircher": ("Kircher, 11 regions", "regions"),
    "neuron": ("Neurons, 80 regions", "regions"), "mouse": ("Mouse cells, 5 regions", "regions"),
    "siraj_enf": ("Enformer: Siraj, 63 loci", "loci"), "kircher_enf": ("Enformer: Kircher, 11 regions", "regions"),
    "neuron_enf": ("Enformer: neurons, 80 regions", "regions"), "mouse_enf": ("Enformer: mouse cells, 5 regions", "regions"),
    "siraj_fold": ("Held-out-fold checkpoints: Siraj, 63 loci", "loci"),
    "kircher_fold": ("Held-out-fold checkpoints: Kircher, 11 regions", "regions"),
}
METHOD = {"random": "random panel", "topeffect": "largest predicted effects", "oneround": "one-round panel",
          "pilot": "TrackPilot", "base": "base model", "no_slope": "base single-track slope prior",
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
    if round(x, d) == 0:  # signed columns: an invisible sign keeps zero aligned with the signed values
        return (r"\phantom{+}" if sign else "") + f"{0:.{d}f}"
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


A2R = "results/ag2"
A2_TRACKS = {"observed": "observed tracks", "all": "all tracks, imputed ones included"}


def ag2_summary():
    """results/ag2/summary.tsv (paper/ag2_results.py), or None before the AlphaGenome 2 run."""
    p = f"{A2R}/summary.tsv"
    return pd.read_csv(p, sep="\t") if os.path.exists(p) else None


def ag2_row(a2, tracks, scen, method, k):
    r = a2[(a2.tracks == tracks) & (a2.scenario == scen) & (a2.method == method) & (a2.k == k)]
    return None if r.empty else r.iloc[0]


GROUP, BLOCK = r"\groupgap", r"\blockgap"      # supplement: space between groups, and between blocks inside one
MAIN_GROUP = r"\addlinespace[3pt]"              # main text: space between groups


def notes(text):
    return r"\begin{tnotes}" + text + r"\end{tnotes}"


def float_table(label, title, note, spec, head, body, x=False):
    """A supplementary table that fits on one page: title above, full text width, notes below. `spec` without the
    outer @{}; x: tabularx, for columns of running text (L, P{width})."""
    begin, end = ((r"\begin{tabularx}{\textwidth}{@{}" + spec + "@{}}", r"\end{tabularx}") if x else
                  (r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}" + spec + "@{}}", r"\end{tabular*}"))
    return "\n".join([r"\begin{table}[H]", r"\caption{" + title + r"}\label{" + label + "}", r"{\tablebody", begin,
                      r"\toprule", head + r" \\", r"\midrule"] + body + [r"\bottomrule", end + "}", notes(note),
                      r"\end{table}"])


def long_table(label, title, note, spec, head, body):
    """The same for a table that runs over pages (longtable; full width as \\LTleft = \\LTright = 0pt), with the
    header and a "(continued)" caption repeated on every page and the notes after the last row."""
    return "\n".join([r"{\tablebody", r"\begin{longtable}{@{\extracolsep{\fill}}" + spec + "@{}}",
                      r"\caption{" + title + r"}\label{" + label + r"}\\", r"\toprule", head + r" \\", r"\midrule",
                      r"\endfirsthead", r"\caption[]{(continued)}\\", r"\toprule", head + r" \\", r"\midrule",
                      r"\endhead"] + body + [r"\bottomrule", r"\end{longtable}}", notes(note), r"\bigskip"])


def heading(ncol, text, first):
    """An italic row naming a group of rows, with space above unless it opens the table."""
    return ([] if first else [GROUP]) + [r"\multicolumn{" + str(ncol) + r"}{@{}l}{\textit{" + text + r"}} \\"]


def table1():
    """Held-out accuracy against the label-free default: AlphaGenome, then AlphaGenome 2 (observed tracks)."""
    ks = [1, 2, 4, 8, 16]
    lines = [r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}llr" + "r" * len(ks) + "rrr@{}}", r"\toprule",
             r" & & Default & \multicolumn{" + str(len(ks)) + r"}{c}{\tp{} $-$ default, $k$ measured} & \multicolumn{3}{c}{$k=8$} \\",
             r"\cmidrule(lr){4-" + str(3 + len(ks)) + r"}\cmidrule(l){" + str(4 + len(ks)) + "-" + str(6 + len(ks)) + "}",
             r"Data & Scenario & $\rho$ & " + " & ".join(str(k) for k in ks) + r" & 95\% interval & better & large losses \\",
             r"\midrule"]
    # the one-round Siraj rows (a retrospective analysis on the same splits) follow the sequential ones
    for i, (ds, method, label) in enumerate([("siraj", "pilot", None), ("siraj", "oneround", "Siraj, one round"),
                                             ("kircher", "pilot", None), ("neuron", "pilot", None)]):
        if i:
            lines.append(MAIN_GROUP)
        first = True
        for scen in ["all", "hide_exact", "hide_matched"]:
            r8 = row(ds, scen, method, 8)
            if r8 is None:
                continue
            vals = [f(row(ds, scen, method, k).vs_default) for k in ks]
            lines.append(f"{(label or DATA[ds][0]) if first else ''} & {SCEN[scen]} & {f(r8.default, sign=False)} & "
                         + " & ".join(vals) + f" & {f(r8.vs_default_lo)} to {f(r8.vs_default_hi)} & "
                         f"{int(r8.vs_default_better)}/{int(r8.units)} & {int(r8.harm005)} \\\\")
            first = False
    a2 = ag2_summary()
    if a2 is not None:
        lines.append(r"\midrule")
        first = True
        for scen in ["all", "hide_exact", "hide_matched"]:
            r8 = ag2_row(a2, "observed", scen, "pilot", 8)
            vals = [f(ag2_row(a2, "observed", scen, "pilot", k).vs_default) for k in ks]
            lines.append(f"{'AlphaGenome 2: Siraj, ' + str(int(r8.units)) + ' loci' if first else ''} & {SCEN[scen]} & "
                         f"{f(r8.default, sign=False)} & " + " & ".join(vals) + f" & {f(r8.lo)} to {f(r8.hi)} & "
                         f"{int(r8.better)}/{int(r8.units)} & {int(r8.harm005)} \\\\")
            first = False
    lines += [r"\bottomrule", r"\end{tabular*}"]
    open("paper/table1.tex", "w", encoding="utf8").write("\n".join(lines) + "\n")


def table2():
    """Siraj test loci: TrackPilot minus other panels, regression and ablations."""
    groups = [("Other panels, same inference", ["random", "topeffect", "eig"]),
              ("Active model selection, own panel", [f"coda_map@{KAP}", f"coda_avg@{KAP}"]),
              ("Few-label regression, same panel", ["ridge_pilot", "lasso_pilot", "metaridge_pilot", "refit_pilot"]),
              ("Ablations, own panel", ["base", "no_slope", "no_asinh", "no_resid", "uniform"])]
    cols = [("all", 8), ("hide_exact", 8), ("hide_matched", 8), ("hide_matched", 2)]
    lines = [r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}l" + "r" * len(cols) + "@{}}", r"\toprule",
             r"\tp{} minus & " + " & ".join(f"{SCEN[s]}, $k={k}$" for s, k in cols) + r" \\", r"\midrule"]
    for i, (title, methods) in enumerate(groups):
        if i:
            lines.append(MAIN_GROUP)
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
    lines.append(r"Best single track, evaluation labels (reference) & " + " & ".join(cells) + r" \\")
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
    head = (r"\multicolumn{6}{@{}c}{Candidate values} & & \multicolumn{4}{c}{Constraints} & \\"
            "\n" r"\cmidrule(r){1-6}\cmidrule(lr){8-11}" "\n"
            r"C1 & C2 & C3 & C4 & C5 & C6 & Objective & $k\le4$ & Profiled & Neurons & All met & Kircher")
    body = []
    for i, (_, r) in enumerate(d.iterrows()):
        if i and i % 5 == 0:                      # a little space every five rows, to follow a row across
            body.append(BLOCK)
        kir = f(float(r.kircher_k8_vs_v2)) if not pd.isna(r.kircher_k8_vs_v2) else "--"
        cand = candidates(r.opts)
        cells = ([r"\multicolumn{6}{@{}l}{\textit{base model}}"] if not any(cand) else cand) + [
            f(float(r.objective)), f(float(r.small_k_vs_default)), f(float(r.profiled_k8_vs_v2)),
            f(float(r.neuron_k8_vs_default)), "yes" if str(r.ok) == "True" else "no", kir]
        if i == 0:                                 # the frozen method
            cells = [c if not c or c.startswith(r"\multicolumn") else r"\textbf{" + c + "}" for c in cells]
        body.append(" & ".join(cells) + r" \\")
    note = (r"Configurations ordered by the objective; bold: the frozen method. C1--C6: values of the candidates of"
            r" Table~S2, blank where the base model's value is kept (C5 is shown whenever C3 is changed). Objective:"
            r" gain over the base model at $k=8$, mean of the three scenarios (Siraj development loci). Constraints, each"
            r" at least $-0.005$ to meet the rule: $k\le4$, the lowest of the six means at $k=2$ and 4 minus the default"
            r" (Siraj); Profiled, $k=8$, minus the base model (Siraj); Neurons, unprofiled, $k=8$, minus the all-track"
            r" mean (neuron development regions). Kircher: mean of the profiled and unprofiled scenarios at $k=8$ minus"
            r" the base model on the five development experiments, recorded but not part of the rule (--: not run)."
            r" Source: \texttt{results/v3/dev\_selection.tsv}.")
    out = long_table("tab:s3", r"Every configuration compared on the development units (repeats 0--4).", note,
                     "llllllrrrrcr", head, body)
    open("paper/supp_tables_dev.tex", "w", encoding="utf8").write(out + "\n")


def table_s5():
    """Accuracy against k on every held-out dataset."""
    ks = [1, 2, 4, 8, 16]
    head = (r" & & \multicolumn{5}{c}{Mean Spearman $\rho$} & & \\" "\n" r"\cmidrule(lr){3-7}" "\n"
            r"Scenario & $k$ & Default & \tp{} & One round & Random & Base & $\Delta$ (95\% interval) & Best track")
    out = []
    for ds, (label, _) in DATA.items():
        if not (S.dataset == ds).any():
            continue
        out += heading(9, label, not out)
        for i, scen in enumerate([s for s in ["all", "hide_exact", "hide_matched"] if row(ds, s, "pilot", 8) is not None]):
            if i:
                out.append(BLOCK)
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
    note = (r"Default: the label-free default of the scenario; \tp{}: panel chosen one variant at a time; one round:"
            r" panel fixed before any measurement; random: random panel, same inference; base: the base model with its"
            r" own panel; $\Delta$: \tp{} minus default with its 95\% bootstrap interval over units; best track: the"
            r" single track chosen with all held-out labels (a reference that no method can use; with few held-out"
            r" variants per unit, as in the neuron tiles, the best of a thousand tracks is high by chance). One-round and"
            r" base-model panels were run on the Siraj, Kircher and neuron test units with AlphaGenome only; --: not run.")
    return long_table("tab:s5", r"Held-out accuracy against the number of measured variants $k$ (20 repeats; mean"
                      r" over units).", note, "llrrrrrrr", head, out)


def table_s6():
    """Comparisons at k = 8 on every AlphaGenome held-out dataset."""
    # the comparisons in four families, as in Table 2 of the main text
    families = [["random", "topeffect", "oneround", "eig", "eig300", "static", "disagree"],
                [f"coda_map@{KAP}", f"coda_avg@{KAP}", "coda_map@0", "coda_avg@0"],
                ["ridge_random", "lasso_random", "ridge_pilot", "lasso_pilot", "metaridge_random", "metaridge_pilot",
                 "refit_random", "refit_pilot"],
                ["base", "no_slope", "no_asinh", "no_resid", "uniform", "fam_after"]]
    head = r"Scenario & \tp{} minus & Difference (95\% interval) & Better & $P$"
    out = []
    for ds in ["siraj", "kircher", "neuron"]:
        out += heading(5, DATA[ds][0], not out)
        for i, scen in enumerate(["all", "hide_exact", "hide_matched"]):
            if i:
                out.append(GROUP)
            first = True
            for j, fam in enumerate(families):
                rows = [(m, row(ds, scen, m, 8)) for m in fam]
                rows = [(m, r) for m, r in rows if r is not None and not pd.isna(r.get("tp_minus"))]
                if rows and not first:
                    out.append(BLOCK)
                for m, r in rows:
                    out.append(f"{SCEN[scen] if first else ''} & {METHOD[m]} & {f(r.tp_minus)} ({f(r.tp_minus_lo)} to "
                               f"{f(r.tp_minus_hi)}) & {int(r.tp_minus_better)}/{int(r.units)} & {pval(r.tp_minus_p)} \\\\")
                    first = False
    note = (r"Mean difference in Spearman correlation, 95\% bootstrap interval over units, units where \tp{} is better"
            r" and one-sided Wilcoxon $P$. Comparisons in four groups: other panels with \tp{}'s inference, active model"
            r" selection, few-label regression and ablations. Ridge and LASSO over all tracks with leave-one-out"
            r" penalties; an all-zero LASSO fit ranks nothing ($\rho=0$). The re-fitted default changes the ranking only"
            r" through the sign of the fitted slope. Expected information gain: about which hypothesis holds, over the"
            r" 100 (or 300) hypotheses of largest weight. CODA and MODEL SELECTOR style: the frozen likelihood without"
            r" metadata or families, prior weight proportional to $\exp(\kappa r_t)$ with $r_t$ the correlation of track"
            r" $t$ with the all-track mean ($\kappa = " + str(KAP) + r"$, chosen on the development units; MODEL"
            r" SELECTOR style: $\kappa=0$), panel by expected information gain. Ridge on residuals of the default: the"
            r" default calibrated on the panel with the anchor's slope prior, plus ridge over all tracks on its"
            r" residuals. Uniform prior: no metadata anchor and no families. Families from the retained tracks:"
            r" clustering after the tracks are hidden instead of before.")
    return long_table("tab:s6", r"\tp{} minus each comparison at $k=8$ on the AlphaGenome held-out datasets.", note,
                      "llrrr", head, out)


def table_s7():
    """Mouse-cell regions, per region."""
    U = pd.read_csv(f"{R}/by_unit.tsv", sep="\t")
    out = []
    for ds, model in [("mouse", "AlphaGenome"), ("mouse_enf", "Enformer")]:
        u = U[U.dataset == ds]
        if u.empty:
            continue
        if out:
            out.append(GROUP)
        first = True
        for unit in sorted(u.unit.unique()):
            if not first:
                out.append(BLOCK)
            for scen in ["all", "hide_matched"]:
                g = u[(u.unit == unit) & (u.scenario == scen)].set_index(["method", "k"]).rho
                if g.empty:
                    continue
                out.append(f"{model if first else ''} & {unit if scen == 'all' else ''} & {SCEN[scen]} & "
                           f"{f(g[('default', 0)], sign=False)} & {f(g[('pilot', 8)], sign=False)} & "
                           f"{f(g[('random', 8)], sign=False)} & {f(g[('best_track', 0)], sign=False)} \\\\")
                first = False
    return float_table(
        "tab:s7", r"Kircher experiments in mouse cell lines, which no human track profiles (five regions; the two ZRS"
        r" experiments averaged), $k=8$, 20 repeats.",
        r"Profiled: the human proxy tracks named from metadata form the anchor; unprofiled: they are hidden. Mean"
        r" Spearman correlation of the default, \tp{} and a random panel with the same inference, and the best single"
        r" track chosen with the evaluation labels.",
        "lllrrrr", r" & & & \multicolumn{4}{c}{Mean Spearman $\rho$} \\ \cmidrule(l){4-7}" "\n"
        r"Model & Region & Scenario & Default & \tp{} & Random & Best track", out)


def ci(m, lo, hi):
    return f"{f(m)} ({f(lo)} to {f(hi)})"


DS_NAME = {"siraj": "Siraj", "kircher": "Kircher", "neuron": "Neurons", "mouse": "Mouse cells",
           "siraj_fold": "Siraj, held-out folds", "kircher_fold": "Kircher, held-out folds",
           "siraj_enf": "Siraj, Enformer", "kircher_enf": "Kircher, Enformer", "neuron_enf": "Neurons, Enformer",
           "mouse_enf": "Mouse cells, Enformer"}


def grouped(d, key):
    """Rows of d with the label of each group (column `key`) on its first row only and a gap between groups:
    (label or '', row, gap before)."""
    prev = None
    for _, r in d.iterrows():
        new = r[key] != prev
        yield (r[key] if new else ""), r, new and prev is not None
        prev = r[key]


def table_direction():
    d = pd.read_csv(f"{R}/direction.tsv", sep="\t")
    body = []
    for label, r, gap in grouped(d, "dataset"):
        if gap:
            body.append(GROUP)
        body.append(f"{DS_NAME[label] if label else ''} & {SCEN[r.scenario]} & {int(r.units)} & "
                    f"{f(r.default, sign=False)} & "
                    f"{f(r.pilot_8, sign=False)} & {ci(r.pilot_8_minus_default, r.pilot_8_lo, r.pilot_8_hi)} & "
                    f"{f(r.pilot_no_offset_8, sign=False)} & "
                    f"{ci(r.pilot_no_offset_8_minus_default, r.pilot_no_offset_8_lo, r.pilot_no_offset_8_hi)} \\\\")
    return float_table("tab:s8", r"Direction of effects: share of the significant held-out variants whose sign is"
                       r" predicted correctly, $k=8$ (20 repeats; mean over units).",
                       r"Repeats without a significant held-out variant skipped. Default: the sign of the label-free"
                       r" default; \tp{}: its posterior-average prediction; without offsets: the same average without the"
                       r" fitted intercepts and the shared residual, which \texttt{trackpilot predict} also reports."
                       r" Difference: minus the default, with its 95\% bootstrap interval over units. The neuron data"
                       r" have no significance calls.",
                       "llrrrrrr",
                       r" & & & & \multicolumn{2}{c}{\tp{}} & \multicolumn{2}{c}{\tp{} without offsets} \\"
                       "\n" r"\cmidrule(lr){5-6}\cmidrule(l){7-8}" "\n"
                       r"Data & Scenario & Units & Default & Share & Difference (95\% interval) & Share &"
                       r" Difference (95\% interval)", body)


def table_applicability():
    d = pd.read_csv(f"{R}/applicability.tsv", sep="\t")
    body = []
    for ds in DS_NAME:
        g = d[d.dataset == ds]
        if body and not g.empty:
            body.append(GROUP)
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
    return float_table("tab:s9", r"Applicability check after $k=8$ measurements (20 repeats; mean over units).",
                       r"The check compares the log evidence of the measured labels with that of 200 random"
                       r" permutations; if the permutation $P$ exceeds the threshold, the label-free default is returned"
                       r" instead of the posterior average. Threshold 0.5: the package default, chosen for the base model"
                       r" on development units; 0.2: the stricter option. Unchecked: \tp{} without the check; fallback:"
                       r" share of runs in which the default was returned. Differences with 95\% bootstrap intervals"
                       r" over units.",
                       "llrrrrrr",
                       r" & & Unchecked & \multicolumn{3}{c}{Threshold 0.5} & \multicolumn{2}{c}{Threshold 0.2} \\"
                       "\n" r"\cmidrule(lr){3-3}\cmidrule(lr){4-6}\cmidrule(l){7-8}" "\n"
                       r"Data & Scenario & $-$ default & Fallback & Checked $-$ unchecked & Checked $-$ default &"
                       r" Fallback & Checked $-$ default", body)


def table_quartiles():
    d = pd.read_csv(f"{R}/quartiles.tsv", sep="\t")
    body = []
    for scen in ["all", "hide_exact", "hide_matched"]:
        if body:
            body.append(GROUP)
        for _, r in d[d.scenario == scen].iterrows():
            body.append(f"{SCEN[scen] if r.quartile == 1 else ''} & {int(r.quartile)} & {int(r.units)} & "
                        f"{f(r.gap, sign=False)} & {f(r.default, sign=False)} & {f(r.trackpilot, sign=False)} & "
                        f"{ci(r.gain, r.gain_lo, r.gain_hi)} & {int(r.better)} \\\\")
    return float_table("tab:s10", r"Where the gain is: the 63 Siraj test loci in quartiles of the gap between the"
                       r" label-free default and the best single track chosen with all held-out labels, $k=8$, 20"
                       r" repeats.",
                       r"Quartile 1: smallest gap. Default and \tp{}: mean Spearman $\rho$; gain: \tp{} minus the"
                       r" default, with its 95\% bootstrap interval over loci; better: loci in which \tp{} is better.",
                       "llrrrrrr", r"Scenario & Quartile & Loci & Gap & Default & \tp{} & Gain (95\% interval) & Better",
                       body)


def table_lines():
    d = pd.read_csv(f"{R}/lines_without_tracks.tsv", sep="\t")
    body = []
    for model, g in d.groupby("model", sort=False):
        if body:
            body.append(GROUP)
        first = True
        for _, r in g.iterrows():
            body.append(f"{model if first else ''} & {r.region} & {r.cell} & {f(r.proxy_mean, sign=False)} & "
                        f"{f(r.tp_profiled, sign=False)} & {f(r.all_track_mean, sign=False)} & "
                        f"{f(r.tp_unprofiled, sign=False)} & {f(r.random_unprofiled, sign=False)} \\\\")
            first = False
        m = g.mean(numeric_only=True)
        body.append(r"\cmidrule(l){2-8}")
        body.append(f" & \\textit{{Mean}} & & {f(m.proxy_mean, sign=False)} & {f(m.tp_profiled, sign=False)} & "
                    f"{f(m.all_track_mean, sign=False)} & {f(m.tp_unprofiled, sign=False)} & "
                    f"{f(m.random_unprofiled, sign=False)} \\\\")
    return float_table("tab:s11", r"Kircher test regions measured in human cell lines without tracks of their own,"
                       r" $k=8$, 20 repeats; mean Spearman $\rho$.",
                       r"The regions were flagged before any run; the proxy biosample was named from metadata: K562 for"
                       r" HEL 92.1.7, melanocytes for SK-MEL-28, SK-N-SH and astrocytes for the glioblastoma lines."
                       r" Profiled: the proxy tracks form the anchor; unprofiled: they are hidden; random: a random panel"
                       r" with \tp{}'s inference.", "lllrrrrr",
                       r" & & & \multicolumn{2}{c}{Profiled} & \multicolumn{3}{c}{Unprofiled} \\"
                       "\n" r"\cmidrule(lr){4-5}\cmidrule(l){6-8}" "\n"
                       r"Model & Region & Cell line & Proxy mean & \tp{} & All-track mean & \tp{} & Random", body)


def table_cover():
    d = pd.read_csv(f"{R}/eig_cover.tsv", sep="\t")
    body = []
    for ds in ["siraj", "kircher", "neuron"]:
        g = d[d.dataset == ds]
        if body:
            body.append(GROUP)
        first = True
        for scen in ["all", "hide_exact", "hide_matched"]:
            if not first and not g[g.scenario == scen].empty:
                body.append(BLOCK)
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
    return float_table("tab:s12", r"Convergence of the information-gain panel.",
                       r"Posterior mass held by the 100 or 300 hypotheses of largest weight over which the gain is"
                       r" computed, at the first choice and the lowest over the 16 choices (median over runs, minimum in"
                       r" brackets), and the difference in mean Spearman $\rho$ at $k=8$ between the panels with 100 and"
                       r" 300 hypotheses.",
                       "llrrrr", r" & & & \multicolumn{2}{c}{Posterior mass held} & $\rho$, $k=8$ \\"
                       "\n" r"\cmidrule(lr){4-5}\cmidrule(l){6-6}" "\n"
                       r"Data & Scenario & Hypotheses & First choice & Lowest & 100 $-$ 300", body)


def table_cross_locus():
    d = pd.read_csv(f"{R}/cross_locus/secondary.tsv", sep="\t")
    lam = open(f"{R}/cross_locus/choice.txt").read().split("chosen lam = ")[1].strip()
    body = []
    for scen in ["all", "hide_exact", "hide_matched"]:
        if body:
            body.append(GROUP)
        g = d[(d.scenario == scen)]
        # secondary.tsv repeats the primary k = 8, m = 10 row inside the sweep over m: keep the primary row (the one
        # with default, single and positive) once, and order the rows by k, then m
        assert (g.groupby(["k", "m"]).cross.nunique() == 1).all(), "rows with the same k and m disagree"
        g = (g.sort_values("positive", na_position="last", kind="stable").drop_duplicates(["k", "m"])
             .sort_values(["k", "m"], kind="stable"))
        first = True
        for _, r in g.iterrows():
            single = f(r.single, sign=False) if not pd.isna(r.single) else ""
            dflt = f(r.default, sign=False) if not pd.isna(r.default) else ""
            pos = f"{int(r.positive)}/{int(r.loci)}" if not pd.isna(r.positive) else ""
            body.append(f"{SCEN[scen] if first else ''} & {int(r.k)} & {int(r.m)} & {dflt} & {single} & "
                        f"{f(r.cross, sign=False)} & {f(r.cross_minus_single)} & {pos} \\\\")
            first = False
    return float_table("tab:s13", r"Cross-locus prior with the frozen method on the 63 Siraj test loci (20 repeats).",
                       r"The target's prior is mixed with the average posterior of $m$ other loci of the same cell"
                       r" type after eight measurements, with weight $\lambda = " + lam + r"$ chosen on the"
                       r" development loci; the target still uses only its own $k$ labels. Single: \tp{} without the"
                       r" mixture; positive: loci in which the mixture is better (default, single and positive for"
                       r" $m=10$ only).", "lrrrrrrr",
                       r" & & & \multicolumn{3}{c}{Mean Spearman $\rho$} & & \\"
                       "\n" r"\cmidrule(lr){4-6}" "\n"
                       r"Scenario & $k$ & $m$ & Default & Single & Cross-locus & Cross-locus $-$ single & Positive",
                       body)


def tex(s):
    return re.sub(r"([&%#_$])", r"\\\1", str(s))


A2_ROLES = [("matched_HEPG2", "Matched, HepG2"), ("matched_K562", "Matched, K562"),
            ("related_HEPG2", "Related to HepG2"), ("related_K562", "Related to K562"),
            ("other", "Other, drawn at random")]
A2_OUT = ["CAGE", "DNASE", "ATAC"]


def ag2_tracks():
    return pd.read_csv(f"{A2R}/tracks.tsv", sep="\t")


def table_ag2_panel():
    panel = pd.read_csv("docs/internal/ag2_conditions.tsv", sep="\t")
    t = ag2_tracks()
    body = []
    for role, label in A2_ROLES:
        g = t[t.role == role]
        obs = g[g.imputation_mode == "observed"].groupby("output_type").tracks.sum()
        if body:
            body.append(BLOCK)
        body.append(f"{label} & " + "; ".join(tex(n) for n in panel[panel.role == role].biosample_name) + " & "
                    + " & ".join(str(int(obs.get(o, 0))) for o in A2_OUT)
                    + f" & {int(g[g.imputation_mode != 'observed'].tracks.sum())} \\\\")
    obs = t[t.imputation_mode == "observed"].groupby("output_type").tracks.sum()
    body += [r"\midrule", f"All & {len(panel)} conditions & " + " & ".join(str(int(obs.get(o, 0))) for o in A2_OUT)
             + f" & {int(t[t.imputation_mode != 'observed'].tracks.sum())} \\\\"]
    head = (r" & & \multicolumn{3}{c}{Observed tracks} & \\ \cmidrule(lr){3-5}"
            r" Role & Conditions (biosample) & CAGE & DNase & ATAC & Imputed")
    return float_table(
        "tab:ag2panel",
        r"AlphaGenome 2 condition panel, chosen from metadata by the rule fixed before scoring (Section~S3), and its"
        r" candidate tracks.",
        r"The candidate tracks are the same for every locus. Observed tracks are the candidates of the primary"
        r" analysis; imputed tracks (supported or exploratory) were added only in the secondary analysis. Sources:"
        r" \texttt{docs/internal/ag2\_conditions.tsv}, \texttt{results/ag2/tracks.tsv}.",
        r"P{3.4cm}Lrrrr", head, body, x=True)


def table_ag2_tests():
    """A1-A4 as written by paper/ag2_results.py (results/ag2/decision.txt), primary and secondary track sets."""
    scen = {"profiled": "all", "all": "all", "hide_exact": "hide_exact", "hide_matched": "hide_matched",
            "unprofiled": "hide_matched", "related only": "hide_exact"}
    pat = re.compile(r"^(A\d) (.+?), k=(\d+): TrackPilot - default = ([+-]\d\.\d+)(.*?)-> (HOLDS|FAILS)")
    blocks = re.split(r"^== ", open(f"{A2R}/decision.txt").read(), flags=re.M)[1:]
    body = []
    for blk in blocks:
        primary = blk.startswith("PRIMARY")
        body += heading(4, "Observed tracks (primary; the decision)" if primary else
                        "All tracks, imputed ones included (secondary; not part of the decision)", not body)
        last = None
        for line in blk.splitlines():
            m = pat.match(line)
            if m:
                test, sc, k, mean, rest, res = m.groups()
                if last is not None and test != last:
                    body.append(BLOCK)
                sc = scen[sc]
                lb = re.search(r"lower bound ([+-]\d\.\d+)", rest)
                harm = re.search(r"harmed \(D < -0\.05\) (\d+)/(\d+), upper bound (\d\.\d+)", rest)
                p = re.search(r"P = ([0-9.e+-]+)", rest)
                crit = []
                if lb:
                    crit.append(f"LB {f(float(lb.group(1)))} $>-0.02$")
                if harm:
                    crit.append(f"{harm.group(1)}/{harm.group(2)} loci $<-0.05$, UB {float(harm.group(3)):.3f} $\\le0.15$")
                if p:
                    crit.append((r"mean $\ge0.03$, " if test == "A3" else r"mean $>0$, ")
                                + f"$P={pval(float(p.group(1))).strip('$')}<0.05$")
                comp = (f"$k={k}$: \\tp{{}} $-$ default, {SCEN[sc]}" if test == "A2" else
                        f"{SCEN[sc]}, $k={k}$: \\tp{{}} $-$ {DEFAULT_NAME[sc]}")
                if test == last:
                    comp = r"\phantom{$k=" + k + r"$: }" + SCEN[sc]
                body.append(f"{test if test != last else ''} & {comp} & {f(float(mean))} & "
                            + "; ".join(crit) + f"; {res.lower()} \\\\")
                last = test
            elif line.startswith("DECISION"):
                body += [r"\cmidrule(l){2-4}",
                         r" & \multicolumn{3}{@{}l}{Decision: " + ("holds (A1 and A2, and A3 or A4)" if "HOLDS ON" in line
                         else "not supported") + r"} \\"]
    return float_table(
        "tab:ag2tests",
        r"Tests of the frozen method with AlphaGenome 2 on the 63 Siraj test loci, specified before any prediction"
        r" (20 repeats).",
        r"Mean: \tp{} minus the default; LB: one-sided 95\% bootstrap lower bound over loci; UB: one-sided 95\%"
        r" Clopper--Pearson upper bound; $P$: one-sided Wilcoxon signed-rank test over loci. A1 and A2 repeat V2 and V3"
        r" of the main text. Source: \texttt{results/ag2/decision.txt}.",
        r"lP{6.6cm}r@{\hspace{1.5em}}L", r"Test & Comparison & Mean & Criterion, result", body, x=True)


def table_ag2_models():
    """AlphaGenome (results/v3/summary.tsv, Siraj) and AlphaGenome 2 (results/ag2/summary.tsv) on the same 63 loci;
    results/ag2/vs_ag1.tsv holds the same numbers to four decimals."""
    a2 = ag2_summary()
    t = ag2_tracks()
    n = {"observed": int(t[t.imputation_mode == "observed"].tracks.sum()), "all": int(t.tracks.sum())}
    models = [("AlphaGenome", lambda sc, m, k: row("siraj", sc, m, k))] + [
        (f"AlphaGenome 2, {n['observed']} observed tracks" if tr == "observed" else f"AlphaGenome 2, all {n[tr]} tracks",
         lambda sc, m, k, tr=tr: ag2_row(a2, tr, sc, m, k)) for tr in ["observed", "all"]]
    body = []
    for label, get in models:
        if body:
            body.append(GROUP)
        for i, sc in enumerate(["all", "hide_exact", "hide_matched"]):
            p, best = get(sc, "pilot", 8), get(sc, "best_track", 0)
            body.append(f"{label if i == 0 else ''} & {SCEN[sc]} & {f(p.default, sign=False)} & "
                        f"{f(p.rho, sign=False)} & {f(p.rho - p.default)} & {f(best.rho, sign=False)} \\\\")
    return float_table(
        "tab:ag2models",
        r"The same 63 Siraj test loci with AlphaGenome and AlphaGenome 2; mean Spearman $\rho$ over loci, 20 repeats.",
        r"AlphaGenome: all CAGE, DNase and ATAC tracks of human biosamples; AlphaGenome 2: the panel of"
        r" Table~\ref{tab:ag2panel}. Gain: \tp{} minus the default. Best track: the single track chosen with all"
        r" held-out labels, a reference that no method can use. Descriptive: the candidate tracks differ in number and"
        r" kind. Sources: \texttt{results/v3/summary.tsv}, \texttt{results/ag2/summary.tsv}.",
        r"llrrrr", r"Model & Scenario & Default & \tp{}, $k=8$ & Gain & Best track", body)


def table_ag2_k():
    """Accuracy against k with AlphaGenome 2, both track sets (results/ag2/summary.tsv)."""
    a2 = ag2_summary()
    t = ag2_tracks()
    n = {"observed": int(t[t.imputation_mode == "observed"].tracks.sum()), "all": int(t.tracks.sum())}
    ks = [1, 2, 4, 8, 16]
    head = (r" & & \multicolumn{4}{c}{Mean Spearman $\rho$} & & \\" "\n" r"\cmidrule(lr){3-6}" "\n"
            r"Scenario & $k$ & Default & \tp{} & Random & Largest effects & $\Delta$ (95\% interval) & Best track")
    out = []
    for tr in ["observed", "all"]:
        out += heading(8, f"{n[tr]} observed tracks (primary)" if tr == "observed" else
                       f"All {n[tr]} tracks, imputed ones included (secondary)", not out)
        for i, sc in enumerate(["all", "hide_exact", "hide_matched"]):
            if i:
                out.append(BLOCK)
            best = ag2_row(a2, tr, sc, "best_track", 0)
            for k in ks:
                p = ag2_row(a2, tr, sc, "pilot", k)
                cells = [f(p.default, sign=False), f(p.rho, sign=False)]
                for m in ["random", "topeffect"]:
                    r = ag2_row(a2, tr, sc, m, k)
                    cells.append(f(r.rho, sign=False) if r is not None else "--")
                cells += [ci(p.vs_default, p.lo, p.hi), f(best.rho, sign=False) if k == ks[0] else ""]
                out.append(f"{SCEN[sc] if k == ks[0] else ''} & {k} & " + " & ".join(cells) + r" \\")
    return long_table(
        "tab:ag2k", r"Accuracy against the number of measured variants $k$ with AlphaGenome 2 on the 63 Siraj test loci"
        r" (20 repeats; mean over loci).",
        r"Default: the label-free default of the scenario; random and largest effects: other panels with \tp{}'s"
        r" inference; $\Delta$: \tp{} minus default with its 95\% bootstrap interval over loci; best track as in"
        r" Table~\ref{tab:ag2models}. Source: \texttt{results/ag2/summary.tsv}.",
        "llrrrrrr", head, out)


A2X_DS = [("kircher", "Kircher, 11 regions"), ("mouse", "Mouse cells, 5 regions"), ("neuron", "Neurons, 80 regions")]
A2X_SCEN = {"kircher": ["all", "hide_matched"], "mouse": ["all", "hide_matched"],
            "neuron": ["all", "hide_exact", "hide_matched"]}


def ag2x_summary():
    """results/ag2/extension_summary.tsv (paper/ag2_extension_results.py), or None before the extension run."""
    p = f"{A2R}/extension_summary.tsv"
    return pd.read_csv(p, sep="\t") if os.path.exists(p) else None


def ag2x_row(a2x, ds, tracks, scen, method, k):
    r = a2x[(a2x.tracks == f"{ds}/{tracks}") & (a2x.scenario == scen) & (a2x.method == method) & (a2x.k == k)]
    return None if r.empty else r.iloc[0]


def ag2x_tracks(ds=None):
    t = pd.read_csv(f"{A2R}/extension_tracks.tsv", sep="\t")
    return t if ds is None else t[t.dataset == ds]


def ag2x_n(ds):
    t = ag2x_tracks(ds)
    return {"observed": int(t[t.imputation_mode == "observed"].tracks.sum()), "all": int(t.tracks.sum())}


def table_ag2x_panel():
    """The condition panel of each of the three datasets (docs/internal/ag2_conditions_<ds>.tsv)."""
    roles = [("matched", "Matched"), ("related", "Related"), ("other", "Other, drawn at random")]
    body = []
    for ds, label in A2X_DS:
        panel = pd.read_csv(f"docs/internal/ag2_conditions_{ds}.tsv", sep="\t")
        t = ag2x_tracks(ds)
        body += heading(6, f"{label}: {len(panel)} conditions", not body)
        for role, rlabel in roles:
            g, names = t[t.role == role], panel[panel.role == role].biosample_name
            if not len(names):
                continue
            obs = g[g.imputation_mode == "observed"].groupby("output_type").tracks.sum()
            body.append(f"{rlabel} & " + "; ".join(tex(n) for n in names) + " & "
                        + " & ".join(str(int(obs.get(o, 0))) for o in A2_OUT)
                        + f" & {int(g[g.imputation_mode != 'observed'].tracks.sum())} \\\\")
        obs = t[t.imputation_mode == "observed"].groupby("output_type").tracks.sum()
        body.append(r"\quad All & & " + " & ".join(str(int(obs.get(o, 0))) for o in A2_OUT)
                    + f" & {int(t[t.imputation_mode != 'observed'].tracks.sum())} \\\\")
    head = (r" & & \multicolumn{3}{c}{Observed tracks} & \\ \cmidrule(lr){3-5}"
            r" Role & Conditions (biosample) & CAGE & DNase & ATAC & Imputed")
    return float_table(
        "tab:ag2xpanel",
        r"AlphaGenome 2 condition panels of the Kircher, mouse-cell and neuron test units, chosen from metadata by the"
        r" rule fixed before scoring (Section~S3.2), and their candidate tracks.",
        r"One panel per dataset, each with its own matched conditions; the related list is defined for the neurons"
        r" only, as with AlphaGenome. Observed tracks are the candidates of the primary analysis; imputed tracks were"
        r" added only in the secondary analysis. Sources:"
        r" \texttt{docs/internal/ag2\_conditions\_\{kircher,mouse,neuron\}.tsv},"
        r" \texttt{results/ag2/extension\_tracks.tsv}.",
        r"P{2.6cm}Lrrrr", head, body, x=True)


def table_ag2x_tests():
    """B1 and the mixed-set comparison (results/ag2/extension_decision.txt)."""
    pat = re.compile(r"^(B1[\w-]*) neurons, unprofiled, k=(\d+): TrackPilot - default = ([+-]\d\.\d+), one-sided 95% "
                     r"lower bound ([+-]\d\.\d+).*?, (\d+)/(\d+) regions better -> (HOLDS|FAILS)")
    body, blocks = [], re.split(r"^== ", open(f"{A2R}/extension_decision.txt").read(), flags=re.M)[1:]
    for blk in blocks:
        name = ("Observed tracks (primary; the decision)" if blk.startswith("PRIMARY") else
                "All tracks, imputed ones included (secondary)" if blk.startswith("SECONDARY") else
                "Mixed set, " + ("observed tracks" if "observed tracks" in blk.splitlines()[0] else "all tracks")
                + " (descriptive)")
        body += heading(5, name, not body)
        for line in blk.splitlines():
            m = pat.match(line)
            if m:
                test, k, mean, lb, better, units, res = m.groups()
                body.append(f"{'B1' if test == 'B1' else 'B1 style'} & unprofiled, $k={k}$ & {f(float(mean))} & "
                            f"{f(float(lb))} & {better}/{units} & {res.lower()} \\\\")
            elif line.startswith("DECISION"):
                body += [r"\cmidrule(l){2-6}", r" & \multicolumn{5}{@{}l}{Decision: "
                         + ("V4 holds on AlphaGenome 2" if "HOLDS" in line else "not supported") + r"} \\"]
    return float_table(
        "tab:ag2xtests",
        r"Test B1 of the frozen method with AlphaGenome 2 on the 80 neuron test regions, specified before any"
        r" prediction of these datasets (20 repeats).",
        r"B1 repeats V4 of the main text: the one-sided 95\% bootstrap lower bound (LB) of the mean difference over"
        r" regions must exceed the non-inferiority margin $-0.02$. Kircher and the mouse cells carry no test, as with"
        r" AlphaGenome. The mixed set puts back the 334 neuron parts scored before the API output changed"
        r" (Section~S3.2, Table~\ref{tab:ag2xapi}); it is descriptive. Source:"
        r" \texttt{results/ag2/extension\_decision.txt}.",
        r"llrrll", r"Test & Comparison & Mean & LB & Better & Result", body, x=True)


def table_ag2x_models():
    """The three models on the units AlphaGenome 2 scored (results/ag2/three_models.tsv)."""
    v = pd.read_csv(f"{A2R}/three_models.tsv", sep="\t")
    body = []
    for ds, label in A2X_DS:
        n = ag2x_n(ds)
        body += heading(6, label, not body)
        for model in ["AlphaGenome 1", "Enformer", "AlphaGenome 2 (observed)", "AlphaGenome 2 (all)"]:
            name = {"AlphaGenome 1": "AlphaGenome", "Enformer": "Enformer",
                    "AlphaGenome 2 (observed)": f"AlphaGenome 2, {n['observed']} observed tracks",
                    "AlphaGenome 2 (all)": f"AlphaGenome 2, all {n['all']} tracks"}[model]
            for i, scen in enumerate(A2X_SCEN[ds]):
                r = v[(v.dataset == ds) & (v.model == model) & (v.scenario == scen)]
                if r.empty:
                    continue
                r = r.iloc[0]
                body.append(f"{name if i == 0 else ''} & {SCEN[scen]} & {f(r.default, sign=False)} & "
                            f"{f(r.trackpilot_k8, sign=False)} & {f(r.gain_k8)} & {f(r.best_track, sign=False)} \\\\")
    return float_table(
        "tab:ag2xmodels",
        r"The Kircher, mouse-cell and neuron test units with AlphaGenome, Enformer and AlphaGenome 2; mean Spearman"
        r" $\rho$ over units, 20 repeats.",
        r"The same units, splits and repeats for every model. AlphaGenome: all CAGE, DNase and ATAC tracks of human"
        r" biosamples (1,018); Enformer: 1,322 such tracks; AlphaGenome 2: the panels of"
        r" Table~\ref{tab:ag2xpanel}. Gain: \tp{} minus the default. Best track: the single track chosen with all"
        r" held-out labels, a reference no method can use. Descriptive: the candidate tracks differ in number and"
        r" kind. Sources: \texttt{results/v3/by\_unit.tsv}, \texttt{results/ag2/three\_models.tsv}.",
        r"llrrrr", r"Model & Scenario & Default & \tp{}, $k=8$ & Gain & Best track", body)


def table_ag2x_k():
    """Accuracy against k on the three datasets, both track sets (results/ag2/extension_summary.tsv)."""
    a2x = ag2x_summary()
    ks = [1, 2, 4, 8, 16]
    head = (r" & & \multicolumn{4}{c}{Mean Spearman $\rho$} & & \\" "\n" r"\cmidrule(lr){3-6}" "\n"
            r"Scenario & $k$ & Default & \tp{} & Random & Largest effects & $\Delta$ (95\% interval) & Best track")
    out = []
    for ds, label in A2X_DS:
        n = ag2x_n(ds)
        for tr in ["observed", "all"]:
            out += heading(8, f"{label}: {n[tr]} observed tracks (primary)" if tr == "observed" else
                           f"{label}: all {n[tr]} tracks, imputed ones included (secondary)", not out)
            for i, scen in enumerate(A2X_SCEN[ds]):
                if i:
                    out.append(BLOCK)
                best = ag2x_row(a2x, ds, tr, scen, "best_track", 0)
                for k in ks:
                    p = ag2x_row(a2x, ds, tr, scen, "pilot", k)
                    if p is None:
                        continue
                    cells = [f(p.default, sign=False), f(p.rho, sign=False)]
                    for m in ["random", "topeffect"]:
                        r = ag2x_row(a2x, ds, tr, scen, m, k)
                        cells.append(f(r.rho, sign=False) if r is not None else "--")
                    cells += [ci(p.vs_default, p.lo, p.hi),
                              f(best.rho, sign=False) if k == ks[0] and best is not None else ""]
                    out.append(f"{SCEN[scen] if k == ks[0] else ''} & {k} & " + " & ".join(cells) + r" \\")
    return long_table(
        "tab:ag2xk", r"Accuracy against the number of measured variants $k$ with AlphaGenome 2 on the Kircher,"
        r" mouse-cell and neuron test units (20 repeats; mean over units).",
        r"Columns as in Table~\ref{tab:ag2k}. Source: \texttt{results/ag2/extension\_summary.tsv}.",
        "llrrrrrr", head, out)


def table_ag2x_api():
    """The neuron parts scored before and after the API output changed (results/ag2/neuron_api_change.tsv)."""
    t = pd.read_csv(f"{A2R}/neuron_api_change.tsv", sep="\t")
    body = [f"{tex(r.region)} & {int(r.parts)} & {r.written_first[5:16]} & {r.max_abs_diff:.4f} & "
            f"{r.mean_abs_diff:.5f} & {r.min_pearson:.5f} & {r.min_track_spearman:.4f} \\\\" for r in t.itertuples()]
    body += [r"\midrule", f"All & {int(t.parts.sum())} & & {t.max_abs_diff.max():.4f} & {t.mean_abs_diff.mean():.5f} & "
             f"{t.min_pearson.min():.5f} & {t.min_track_spearman.min():.4f} \\\\"]
    return float_table(
        "tab:ag2xapi",
        r"The neuron requests repeated after the AlphaGenome 2 service changed its output: the 334 parts written"
        r" before the change against their rescored versions (Section~S3.2).",
        r"One row per region. Part: one region and condition, 544--1,936 scores. Written: local time of the first"
        r" part of the region, 2026. The last three columns compare the two versions over the scores of the region"
        r" (Pearson and the smallest per-track Spearman correlation). KOSR028--030 were written after the change and"
        r" are identical. The paper's results use the rescored version throughout. Source:"
        r" \texttt{results/ag2/neuron\_api\_change.tsv}.",
        r"lllrrrr",
        r"Region & Parts & Written & Max $|$diff$|$ & Mean $|$diff$|$ & Pearson & Min track $\rho$", body)


def supp_ag2():
    if ag2_summary() is None:
        return
    parts = [table_ag2_panel(), table_ag2_tests(), table_ag2_models(), table_ag2_k()]
    if ag2x_summary() is not None:
        parts += [table_ag2x_panel(), table_ag2x_tests(), table_ag2x_models(), table_ag2x_k(), table_ag2x_api()]
    open("paper/supp_ag2.tex", "w", encoding="utf8").write("\n\n".join(parts) + "\n")


def supp_tables():
    parts = [r"\begin{figure}[H]", r"\centering", r"\includegraphics{figures/fig_s1_siraj_by_locus.pdf}",
             r"\caption{Per-locus differences on the 63 Siraj test loci at $k=8$ (averaged over repeats and both cell"
             r" types): \tp{} minus the label-free default of each scenario. \cnum{1}~Harm threshold of V2 ($-0.05$)."
             r" Source: \texttt{paper/make\_figures.py}.}", r"\label{fig:s1}", r"\end{figure}",
             table_s5(), table_s6(), table_s7(), table_direction(), table_applicability(),
             table_quartiles(), table_lines(), table_cover(), table_cross_locus()]
    open("paper/supp_tables.tex", "w", encoding="utf8").write("\n\n".join(parts) + "\n")


def supp_tracks():
    """Table S18: the metadata rules behind the scenarios and the track counts they give (results/v3/track_rules.tsv,
    paper/track_rules.py), written to paper/supp_tracks.tex (Section S5)."""
    d = pd.read_csv(f"{R}/track_rules.tsv", sep="\t", keep_default_na=False)
    tt = lambda x: x.replace("_", r"\_").replace("&", r"\&").replace(";", "; ")
    d["cells"] = d.assayed_cells
    d["proxy"] = d.proxy.astype(str) == "True"
    body, related = [], {}
    for ds in ["Siraj", "Kircher", "Mouse cells", "Neurons"]:
        a, e = d[(d.dataset == ds) & (d.model == "AlphaGenome")], d[(d.dataset == ds) & (d.model == "Enformer")]
        if body and len(a):
            body.append(GROUP)
        first = True
        for (cells, kw, proxy), g in a.groupby(["cells", "keywords", "proxy"], sort=False):
            ge = e[e.element.isin(g.element)]
            kwe = ";".join(sorted(set(ge.keywords))) if len(ge) else ""
            rel = [x for x in g.related_biosamples.iloc[0].split(";") if x]
            rele = sorted(set(sum(([x for x in r.split(";") if x] for r in ge.related_biosamples), [])))
            if rel:
                related[f"{ds}, {cells}"] = rel
            els = "" if ds in ("Siraj", "Neurons") else ": " + ", ".join(sorted(g.element))
            cnt = lambda h, c: (f"{h[c].min()}" if h[c].min() == h[c].max() else f"{h[c].min()}--{h[c].max()}") if len(h) else "--"
            body.append(f"{ds if first else ''} & {tt(cells)}{tt(els)} & {'proxy' if proxy else 'exact'} & {tt(kw)} & "
                        f"{'same' if kwe == kw else (tt(kwe) if kwe else '--')} & {cnt(g, 'matched')} / {cnt(ge, 'matched')} & "
                        + (f"{len(rel)} / {len(rele) if len(ge) else '--'} & {cnt(g, 'related')} / {cnt(ge, 'related')}" if rel else "-- & --")
                        + r" \\")
            first = False
    note = (r"Matched or proxy tracks contain one of the keywords in their biosample or track name (case-insensitive);"
            r" related tracks have one of a predefined list of biosample names exactly and are not matched. Counts"
            r" (AlphaGenome / Enformer) are of tracks retained after dropping those with missing scores or zero variance"
            f" (AlphaGenome {int(d[d.model == 'AlphaGenome'].tracks.median()):,}, Enformer "
            f"{int(d[d.model == 'Enformer'].tracks.median()):,}); --: not scored. Kircher and mouse cells have no related"
            r" list. The Enformer related lists use that model's biosample names; all lists are in"
            r" \texttt{results/v3/track\_rules.tsv}.")
    tab = float_table("tab:tracks", r"Metadata rules of the availability scenarios and the tracks they select on the"
                      r" held-out units (AlphaGenome / Enformer).", note, r"lLlLP{2.3cm}ccc",
                      r"Data & Assayed cells & Rule & Keywords & Enformer keywords & Matched & Related names"
                      r" & Related tracks", body, x=True)
    lines = "\n\n".join(r"\noindent\textbf{Related biosamples, " + tt(k) + r" (AlphaGenome).} " + tt(";".join(v)) + "."
                        for k, v in related.items())
    open("paper/supp_tracks.tex", "w", encoding="utf8").write(tab + "\n\n" + lines + "\n")


if __name__ == "__main__":
    table_s3()
    table1()
    table2()
    supp_tables()
    supp_ag2()
    if os.path.exists(f"{R}/track_rules.tsv"):
        supp_tracks()
    print("wrote paper/table1.tex, paper/table2.tex, paper/supp_tables_dev.tex, paper/supp_tables.tex"
          + (", paper/supp_ag2.tex" if ag2_summary() is not None else "")
          + (", paper/supp_tracks.tex" if os.path.exists(f"{R}/track_rules.tsv") else ""))
