"""A one-file HTML report of a TrackPilot fit (no external resources).

The first section answers the three questions a reader has before any table: what data was used, which column of
the predictions to read (and in which unit), and how far the result can be trusted. It shows no accuracy for the
unmeasured variants: that would need measurements the fit did not use. Every file name and user-given text is escaped.
"""
from __future__ import annotations

import html

import numpy as np

from .core import ANCHOR

CSS = """
:root { --bg: #fff; --fg: #1d1d1f; --muted: #6e6e73; --line: #e5e5ea; --bar: #2a6fdb; --anchor: #c2570c;
  --box: #f5f7fb; }
@media (prefers-color-scheme: dark) { :root { --bg: #161618; --fg: #f2f2f7; --muted: #a1a1a6; --line: #333;
  --bar: #6ea1ff; --anchor: #f29b5c; --box: #1f2126; } }
body { background: var(--bg); color: var(--fg); font: 14px/1.5 -apple-system, system-ui, sans-serif;
  max-width: 920px; margin: 32px auto; padding: 0 16px; }
h1 { font-size: 22px; } h2 { font-size: 16px; margin-top: 28px; } h3 { font-size: 14px; margin: 18px 0 6px; }
.muted { color: var(--muted); }
table { border-collapse: collapse; width: 100%; font-variant-numeric: tabular-nums; }
td, th { border-bottom: 1px solid var(--line); padding: 4px 8px; text-align: left; vertical-align: top; }
td.n, th.n { text-align: right; } .bar { height: 10px; background: var(--bar); border-radius: 0 3px 3px 0; }
.bar.a { background: var(--anchor); } .stats { display: flex; gap: 32px; flex-wrap: wrap; }
.stats div b { display: block; font-size: 22px; }
table.facts th { width: 150px; font-weight: 600; }
.callout { border-left: 4px solid var(--bar); background: var(--box); padding: 8px 12px; margin: 8px 0; }
.callout.warn { border-left-color: var(--anchor); }
code, pre { font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: 12.5px; }
pre { background: var(--box); padding: 8px 12px; white-space: pre-wrap; word-break: break-all; }
ul { padding-left: 20px; } li { margin: 4px 0; }
"""


def e(x):
    """Escape any text taken from files, options or metadata."""
    return html.escape(str(x), quote=True)


def _rows(df, cols):
    out = []
    for _, r in df.iterrows():
        tds = []
        for c, fmt in cols:
            v = r[c]
            if fmt == "bar":
                cls = "bar a" if r["hypothesis"] == ANCHOR else "bar"
                tds.append(f'<td style="width:30%"><div class="{cls}" style="width:{100 * v:.1f}%"></div></td>')
            elif fmt:
                tds.append(f'<td class="n">{v:{fmt}}</td>')
            else:
                tds.append(f"<td>{e(v)}</td>")
        out.append("<tr>" + "".join(tds) + "</tr>")
    return "\n".join(out)


def _facts(rows):
    return '<table class="facts">' + "".join(f"<tr><th>{e(k)}</th><td>{v}</td></tr>" for k, v in rows) + "</table>"


def _data_used(tp, preds, ctx):
    """What data was used: sizes, matches, the baseline and what was left out (values already escaped)."""
    p, lab, mt, anc = (ctx.get(k) or {} for k in ("predictions", "labels", "matching", "anchor"))
    m = int(preds.measured.notna().sum()) if "measured" in preds else 0
    rows = []
    if p:
        how = ", ".join(x for x in [{"long": "long table", "wide": "wide table"}.get(p.get("format"), ""),
                                    p.get("separator") and f"{p['separator']}-separated", p.get("compression")] if x)
        kept = p.get("rows_kept", p.get("rows_read"))
        extra = f" (output types {e(', '.join(p['outputs_used']))})" if p.get("outputs_used") else ""
        merged = (f"; {p['rows_merged']} rows that repeat a variant and track were averaged"
                  if p.get("rows_merged") else "")
        rows.append(("Predictions", f"<code>{e(p.get('file', ''))}</code>{' &middot; ' + e(how) if how else ''}<br>"
                     f"{p.get('rows_read')} rows read, {kept} kept{extra}{merged}"))
        left = p.get("n_tracks_left_out", len(tp.dropped))
        rows.append(("Tracks", f"{p.get('n_variants', len(tp.variants))} variants &times; {p.get('n_tracks')} tracks; "
                     f"<b>{len(tp.tracks)}</b> used by the model ({left} left out for missing or constant scores, "
                     f"{p.get('n_excluded', 0)} excluded by --exclude)"))
    else:
        rows.append(("Tracks", f"{len(tp.variants)} variants; <b>{len(tp.tracks)}</b> tracks used by the model "
                     f"({len(tp.dropped)} left out for missing or constant scores)"))
    if lab:
        rows.append(("Measurements", f"<code>{e(lab.get('file', ''))}</code>, column <code>{e(lab.get('column'))}"
                     f"</code> ({e(lab.get('column_reason', ''))})<br>{lab.get('rows_read')} rows read; "
                     f"{mt.get('n_matched', m)} found in the predictions, {mt.get('n_unmatched', 0)} not found "
                     f"(ignored); <b>{m}</b> valid measurements used"))
    else:
        rows.append(("Measurements", f"<b>{m}</b> measured variants used"))
    if anc:
        rows.append(("Baseline", e(anc.get("baseline", ""))))
    elif ANCHOR in tp.hypotheses:
        rows.append(("Baseline", f"anchor: the mean of {tp.n_anchor_tracks} matched tracks; it is also the "
                     "label-free default (prior_prediction)"))
    else:
        rows.append(("Baseline", "no anchor: equal prior weight on each track family; the label-free default "
                     "(prior_prediction) is the mean of all tracks"))
    return _facts(rows)


def _which_column(preds, ctx):
    unit = (f"the scale of your labels (column <code>{e((ctx.get('labels') or {}).get('column'))}</code>)"
            if (ctx.get("labels") or {}).get("column") else "the scale of your labels")
    source = str(preds.checked_source.iloc[0]) if "checked_source" in preds and len(preds) else ""
    if source == "default_ranking_score":
        box = ('<div class="callout warn"><b>In this run, <code>prediction_checked</code> is the default ranking '
               'score</b> (<code>checked_source</code> = <code>default_ranking_score</code>): the applicability check '
               'found that the measurements fit the tracks no better than shuffled measurements. Its unit is '
               '<b>standardised track units</b>: use it to rank variants, not as an effect size. It is not '
               'calibrated to your measurements. <code>prediction</code> still holds the posterior average, on '
               f'{unit}, but the check gives no evidence that it beats the default.</div>')
    elif source == "posterior_average":
        box = ('<div class="callout"><b>Read <code>prediction_checked</code></b> (<code>checked_source</code> = '
               '<code>posterior_average</code>): in this run it equals <code>prediction</code>, the posterior average '
               f'of all tracks calibrated to your measurements, on {unit}.</div>')
    else:
        box = f'<div class="callout"><b>Read <code>prediction</code></b>: the posterior average, on {unit}.</div>'
    cols = [("prediction", "posterior average over every track, each calibrated to your measurements; the "
             "recommended output", unit),
            ("prediction_checked", "prediction, or the default when the applicability check fails; "
             "<code>checked_source</code> says which", f"{unit}, or standardised track units when "
             "<code>checked_source</code> = <code>default_ranking_score</code>"),
            ("prediction_no_offset", "prediction without the fitted intercepts: use its sign to call effect "
             "directions", unit),
            ("prediction_map", "the single most probable track, calibrated", unit),
            ("prior_prediction", "label-free default: the anchor (mean of the matched tracks), else the mean of all "
             "tracks", "standardised track units (a ranking score)"),
            ("measured", "your measurements, where there is one", "your labels' unit")]
    table = ("<table><tr><th>column</th><th>what it is</th><th>unit</th></tr>"
             + "".join(f"<tr><td><code>{c}</code></td><td>{w}</td><td>{u}</td></tr>" for c, w, u in cols)
             + "</table>")
    return box + table


def _trust(preds, ctx, n90):
    m = int(preds.measured.notna().sum()) if "measured" in preds else 0
    check = ctx.get("check") or {}
    items = []
    if "p" in check:
        rec = (ctx.get("record") or {}).get("random", {}).get("applicability_check", {})
        perms = rec.get("permutations", 200)
        verdict = ("not above the threshold, so <code>prediction_checked</code> is the posterior average"
                   if not check.get("fallback") else
                   "above the threshold, so <code>prediction_checked</code> falls back to the default ranking score")
        items.append(f"<b>Applicability check: P = {check['p']:.3f}</b> with {m} measured variants (threshold "
                     f"{check['threshold']:g}; {perms} shuffles of the measurements). P is the share of shuffled "
                     f"measurements that fit the tracks at least as well as the real ones; here it is {verdict}. A "
                     "small P is evidence that some tracks follow your assay on these variants. It is not an accuracy.")
    else:
        items.append("<b>Applicability check</b>: <code>checked_source</code> in the predictions says whether "
                     "<code>prediction_checked</code> is the posterior average or the default.")
    if m < 3:
        items.append(f"<b>Very few measurements ({m}).</b> Shuffling one or two values mostly reproduces them, so the "
                     "check cannot give a small P: a fallback here says nothing about the tracks.")
    else:
        items.append(f"<b>Small samples.</b> With {m} measured variants, a large P is common even when a track "
                     "follows the assay: a fallback then means &ldquo;not enough evidence yet&rdquo; rather than "
                     "&ldquo;no signal&rdquo;. The threshold was set on the paper's development data and the check "
                     "was tested with its earlier base model.")
    items.append(f"<b>Spread of the posterior.</b> {n90} track families hold 90% of the posterior. Spread over many "
                 "families, it says that more measurements are needed before trusting one kind of track.")
    items.append("<b>No accuracy is shown for the unmeasured variants</b>: that needs measurements the fit did not "
                 "use. To estimate it, measure a few more variants that are not in the panel and compare them with "
                 "<code>prediction_checked</code>.")
    return "<ul>" + "".join(f"<li>{i}</li>" for i in items) + "</ul>"


def _how_made(ctx):
    rec = ctx.get("record")
    if not rec:
        return ('<h2>How this report was made</h2><p class="muted">Add <code>--record run.json</code> to keep the '
                "package version, every parameter, the inputs' checksums and the command that reruns this analysis."
                "</p>")
    ins = "".join(f"<tr><td>{e(k)}</td><td><code>{e(v.get('path', v.get('file', '')))}</code></td>"
                  f"<td><code>{e(str(v.get('sha256', ''))[:16])}</code></td></tr>"
                  for k, v in rec.get("inputs", {}).items())
    return (f"<h2>How this report was made</h2><p>TrackPilot {e(rec.get('trackpilot'))}, Python {e(rec.get('python'))}"
            f", {e(rec.get('created'))}. Command (inputs and options as used, defaults written out):</p>"
            f"<pre>{e(rec.get('reproduce', ''))}</pre>"
            f"<table><tr><th>input</th><th>file</th><th>SHA-256 (first 16)</th></tr>{ins}</table>"
            f'<p class="muted">The run record <code>{e((rec.get("outputs", {}).get("record") or {}).get("path", ""))}'
            "</code> holds the full parameters, versions and checksums of the outputs. It holds no API key or other "
            "credential.</p>")


def write_report(path, tp, fit, post, preds, context=None):
    """Write the report. context (optional, from trackpilot predict): the summaries of the inputs, the applicability
    check, the run record and a note; without it the first section shows what the fit itself holds."""
    ctx = context or {}
    fam = (post.groupby("family").agg(weight=("weight", "sum"), n=("weight", "size"),
                                      top=("hypothesis", "first"), biosample=("biosample_name", "first"))
           .sort_values("weight", ascending=False))
    n90 = int(np.searchsorted(fam.weight.cumsum().to_numpy(), 0.9)) + 1
    m = preds.measured.notna()
    anchor_w = float(post.weight[post.hypothesis == ANCHOR].sum())
    top = post.head(15).assign(label=lambda d: d.biosample_name.fillna("").astype(str))
    note = f'<div class="callout warn">{e(ctx["note"])}</div>' if ctx.get("note") else ""
    body = f"""<h1>TrackPilot report</h1>
<p class="muted">{len(tp.variants)} variants, {len(tp.tracks)} tracks,
{int(m.sum())} measured. Predictions are the posterior average over all hypotheses.</p>
{note}
<h2>Read this first</h2>
<h3>1. What data was used</h3>
{_data_used(tp, preds, ctx)}
<h3>2. Which column to read</h3>
{_which_column(preds, ctx)}
<h3>3. How far to trust it</h3>
{_trust(preds, ctx, n90)}
<h2>Posterior over tracks</h2>
<div class="stats"><div><b>{e(fam.biosample.iloc[0])}</b>leading track family
({fam.weight.iloc[0]:.2f} of the posterior, {fam.n.iloc[0]} tracks)</div>
<div><b>{n90}</b>track families hold 90% of the posterior</div>
<div><b>{anchor_w:.2f}</b>anchor weight{'' if ANCHOR in tp.hypotheses else ' (no anchor)'}</div></div>
<h2>Track families</h2>
<table><tr><th>#</th><th>biosample of the top track</th><th>weight</th><th class="n">p</th><th class="n">tracks</th></tr>
{_rows(fam.head(10).reset_index(drop=True).assign(hypothesis=lambda d: d.top, rank=lambda d: d.index + 1),
       [("rank", ""), ("biosample", ""), ("weight", "bar"), ("weight", ".3f"), ("n", "d")])}</table>
<h2>Hypotheses</h2>
<table><tr><th>hypothesis</th><th>biosample</th><th>weight</th><th class="n">p</th><th class="n">slope</th></tr>
{_rows(top, [("hypothesis", ""), ("label", ""), ("weight", "bar"), ("weight", ".3f"), ("slope", ".3g")])}</table>
{_how_made(ctx)}"""
    with open(path, "w", encoding="utf-8") as f:
        f.write(f'<!doctype html><html lang="en"><head><meta charset="utf-8">'
                f'<meta name="viewport" content="width=device-width, initial-scale=1"><title>TrackPilot report</title>'
                f"<style>{CSS}</style></head><body>{body}</body></html>")
