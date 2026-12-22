"""Checking the input files before a run: what TrackPilot reads from them, what it merges or leaves out, and why.

`trackpilot validate` and trackpilot.validate() share this module, and suggest and predict use it for their messages.
It reads the files exactly as trackpilot.io does and changes nothing: every rule it reports (duplicate rows averaged,
the label column, tracks left out, the anchor) is the rule the run applies.

Each problem is an Issue with a level, the file (or option) it concerns, the reason and the next step:
  error    the run would fail or mean nothing (validate exits with status 1)
  warning  the run works, but something is merged, ignored or left out
  note     how the files were read, for the record
"""
from __future__ import annotations

import difflib
import os
import re
from dataclasses import asdict, dataclass, field

import numpy as np
import pandas as pd

from .io import OUTPUTS, label_column, match_tracks, read_label_table, read_predictions, read_table, separator, \
    split_list

N_EXAMPLES = 5
COMPRESSION = {".gz": "gzip", ".bz2": "bzip2", ".zip": "zip", ".xz": "xz", ".zst": "zstandard"}
MIN_LABELS = 3   # with fewer measured variants, shuffled labels cannot differ enough for the applicability check


@dataclass
class Issue:
    level: str                  # "error", "warning" or "note"
    file: str                   # the file or option concerned
    reason: str
    hint: str = ""              # the next step
    examples: list = field(default_factory=list)

    def text(self):
        out = f"{self.level.upper():<8}{self.file}: {self.reason}"
        if self.examples:
            out += "\n        e.g. " + "; ".join(str(e) for e in self.examples)
        if self.hint:
            out += f"\n        next step: {self.hint}"
        return out


@dataclass
class ValidationReport:
    """What validate() found. `ok` is False when any issue is an error."""
    predictions: dict = field(default_factory=dict)
    labels: dict = field(default_factory=dict)
    matching: dict = field(default_factory=dict)
    anchor: dict = field(default_factory=dict)
    issues: list = field(default_factory=list)

    @property
    def errors(self):
        return [i for i in self.issues if i.level == "error"]

    @property
    def warnings(self):
        return [i for i in self.issues if i.level == "warning"]

    @property
    def ok(self):
        return not self.errors

    def to_dict(self):
        return dict(asdict(self), ok=self.ok)

    def format(self):
        """A plain-text account, as printed by trackpilot validate."""
        lines = []
        p = self.predictions
        if p:
            lines.append(f"Predictions  {p['file']}")
            if "format" in p:
                how = ", ".join(x for x in [p.get("separator") and f"{p['separator']}-separated",
                                            p.get("compression")] if x)
                kind = ("long table (one row per variant and track)" if p["format"] == "long"
                        else "wide table (one row per variant, one column per track)")
                lines.append(f"  format     {kind}{', ' + how if how else ''}")
                if p["format"] == "long":
                    lines.append(f"  columns    ids: variant_id; tracks: output_type|track_name|track_strand; "
                                 f"scores: raw_score")
                else:
                    lines.append(f"  columns    ids: {p['id_column']} (the first column); scores: the other "
                                 f"{p['score_columns']} columns, one per track")
            if "rows_read" in p:
                kept = p.get("rows_kept", p["rows_read"])
                extra = f" ({', '.join(p['outputs_used'])})" if p.get("outputs_used") else ""
                lines.append(f"  rows       {p['rows_read']} read, {kept} kept{extra}"
                             + (f", {p['rows_merged']} averaged into another row" if p.get("rows_merged") else ""))
            if "n_variants" in p:
                lines.append(f"  matrix     {p['n_variants']} variants x {p['n_tracks']} tracks; "
                             f"{p['n_tracks_usable']} tracks usable")
        lab = self.labels
        if lab:
            lines.append(f"Labels       {lab['file']}")
            if "column" in lab:
                lines.append(f"  column     {lab['column']} ({lab['column_reason']})")
                lines.append(f"  rows       {lab['rows_read']} read, {lab['n_values']} with a value")
        m = self.matching
        if m:
            lines.append(f"Matching     {m['n_matched']} of {m['n_labels']} labelled variants are in the predictions "
                         f"({m['n_unmatched']} not found); {m['n_valid']} valid measurements")
        a = self.anchor
        if a:
            lines.append(f"Anchor       {a['baseline']}")
        lines.append("")
        if not self.issues:
            lines.append("No problems found.")
        else:
            n_err, n_warn = len(self.errors), len(self.warnings)
            lines.append(f"{n_err} error(s), {n_warn} warning(s)" + (": the run would fail or mean nothing; fix the "
                                                                    "errors first." if n_err else "."))
            order = {"error": 0, "warning": 1, "note": 2}
            lines += [i.text() for i in sorted(self.issues, key=lambda i: order.get(i.level, 3))]
        return "\n".join(lines)


def _list(x):
    if x is None:
        return []
    return split_list(x) if isinstance(x, str) else [str(v) for v in x if str(v)]


def _name(src):
    return "<DataFrame>" if isinstance(src, pd.DataFrame) else str(src)


def _line(df, i):
    """Where row i of a table is: its line in the file (header = line 1) for a table read from a file (labels 0, 1,
    ... even after rows were filtered out), else its index label."""
    return f"line {i + 2}" if getattr(df, "attrs", {}).get("from_file") else f"row {i!r}"


def _bad_numbers(col):
    """Mask of cells that hold something other than a number or an empty cell."""
    if pd.api.types.is_numeric_dtype(col):
        return pd.Series(False, index=col.index)
    return pd.to_numeric(col, errors="coerce").isna() & col.notna()


def _track_keys(p):
    """The track key of every row of a long table, as read_predictions builds it."""
    get = lambda c, v: p[c] if c in p else pd.Series(v, index=p.index)  # noqa: E731
    return (get("output_type", "").astype(str) + "|" + p.track_name.astype(str) + "|"
            + get("track_strand", ".").fillna(".").astype(str))


def file_format(path):
    """How a prediction file is read: separator and compression, from its name."""
    low = str(path).lower()
    return dict(separator="comma" if separator(path) == "," else "tab",
                compression=next((v for k, v in COMPRESSION.items() if low.endswith(k)), ""))


def summarize_predictions(p, X, outputs=OUTPUTS):
    """Counts that a run reports cheaply: rows read and kept, rows averaged, variants and tracks, usable tracks.

    p is the table as read (read_table) and X, meta = read_predictions(p, outputs)."""
    s = dict(rows_read=int(len(p)))
    if "raw_score" in p:
        s["format"] = "long"
        if "output_type" in p and outputs:
            kept = p[p.output_type.isin(outputs)]
            s["outputs_used"] = list(outputs)
        else:
            kept = p
        s["rows_kept"] = int(len(kept))
        valued = int((kept.raw_score.notna() & kept.variant_id.notna()).sum())
        s["rows_merged"] = valued - int(X.notna().to_numpy().sum())      # rows averaged into another row
    else:
        s["format"] = "wide"
        s["rows_kept"] = int(len(p))
        s["id_column"] = str(p.columns[0])
        s["score_columns"] = int(p.shape[1] - 1)
    s["n_variants"], s["n_tracks"] = int(X.shape[0]), int(X.shape[1])
    s["n_tracks_usable"] = int(usable_tracks(X).sum())
    return s


def usable_tracks(X):
    """The tracks TrackPilot keeps: a score for every variant and not the same score everywhere (core.TrackPilot)."""
    with np.errstate(invalid="ignore"):                  # infinite scores give a NaN deviation: not usable
        return ((X.std(ddof=0) > 0) & X.notna().all()).to_numpy()


def check_predictions(src, outputs=OUTPUTS):
    """Check a prediction table (path or DataFrame).

    Returns (summary, issues, X, meta, table): X and meta as read_predictions returns them (None when the table
    cannot be used) and the table as read."""
    outputs = _list(outputs)
    name = _name(src)
    s, issues = dict(file=name), []

    def add(level, reason, hint="", examples=()):
        issues.append(Issue(level, name, reason, hint, list(examples)[:N_EXAMPLES]))

    if isinstance(src, pd.DataFrame):
        p = src
    else:
        if not os.path.isfile(src):
            add("error", "file not found", "check the path; a relative path starts from the folder you run the "
                "command in")
            return s, issues, None, None, None
        s.update(file_format(src))
        try:
            p = read_table(src)
            p.attrs["from_file"] = True
        except pd.errors.EmptyDataError:
            add("error", "the file is empty", "write the predictions into it (trackpilot score-alphagenome, or a "
                "table with variant_id, track_name and raw_score)")
            return s, issues, None, None, None
        except Exception as e:   # noqa: BLE001 - any reading failure is reported with its cause
            add("error", f"cannot be read as a {s['separator']}-separated table ({type(e).__name__}: {e})",
                "files ending in .csv or .csv.gz are read as comma-separated, all others as tab-separated; "
                "compression is recognised from the ending (.gz, .bz2, .zip, .xz)")
            return s, issues, None, None, None
    s["columns"] = [str(c) for c in p.columns[:20]]
    s["rows_read"] = int(len(p))
    if p.shape[1] < 2:
        head = str(p.columns[0]) if p.shape[1] else ""
        if "," in head:
            hint = ("the columns seem to be separated by commas: files are read as comma-separated only when the name "
                    "ends in .csv or .csv.gz, so rename the file (e.g. to .csv)")
        elif "\t" in head:
            hint = "the columns seem to be separated by tabs: rename the file to end in .tsv (or .tsv.gz)"
        elif " " in head.strip():
            hint = "the columns seem to be separated by spaces: separate them with tabs (or commas, in a .csv file)"
        else:
            hint = ("give a long table (variant_id, track_name, raw_score) or a wide one (variant ids, then one column "
                    "per track)")
        add("error", f"only one column was found ({head[:60]!r})", hint)
        return s, issues, None, None, p
    if len(p) == 0:
        add("error", "the table has a header but no rows", "write the predictions into it")
        return s, issues, None, None, p

    tracks_all = None
    if "raw_score" in p:
        s["format"] = "long"
        missing = [c for c in ("variant_id", "track_name") if c not in p]
        if missing:
            add("error", f"a long table (it has raw_score) also needs the column(s) {', '.join(missing)}",
                "one row per variant and track, with columns variant_id, track_name and raw_score (optionally "
                "output_type, track_strand, biosample_name)")
            return s, issues, None, None, p
        kept = p
        if "output_type" in p and outputs:
            counts = p.output_type.astype(str).value_counts()
            s["output_types"] = {str(k): int(v) for k, v in counts.items()}
            s["outputs_used"] = outputs
            kept = p[p.output_type.isin(outputs)]
            if len(kept) < len(p):
                tracks_all = p.drop_duplicates(["output_type", "track_name"])
                left_out = [t for t in counts.index if t not in outputs]
                add("note", f"{len(p) - len(kept)} rows of output type(s) {', '.join(left_out)} are left out "
                    f"(--outputs {','.join(outputs)})", "add them to --outputs to use them")
        s["rows_kept"] = int(len(kept))
        if len(kept) == 0:
            add("error", f"no row has an output_type among {', '.join(outputs)}",
                f"the file's output types are {', '.join(s['output_types'])}: choose with --outputs, e.g. "
                f"--outputs {','.join(list(s['output_types'])[:3])}")
            return s, issues, None, None, p
        bad = _bad_numbers(kept.raw_score)
        if bad.any():
            add("error", f"{int(bad.sum())} raw_score value(s) are not numbers",
                "correct those rows, or leave the cells empty (an empty cell is a missing score)",
                [f"{_line(kept, i)}: {v!r}" for i, v in kept.raw_score[bad].head(N_EXAMPLES).items()])
            return s, issues, None, None, p
        score = pd.to_numeric(kept.raw_score)
        no_id = kept.variant_id.isna()
        if no_id.any():
            add("warning", f"{int(no_id.sum())} row(s) have no variant_id and are ignored", "fill in the ids or delete "
                "the rows", [_line(kept, i) for i in kept.index[no_id][:N_EXAMPLES]])
        if score.isna().any():
            add("warning", f"{int(score.isna().sum())} row(s) have no raw_score; they are ignored, and a track that "
                "then lacks a variant is left out", "score the missing rows, or ignore this if the tracks concerned "
                "are not needed", [_line(kept, i) for i in kept.index[score.isna()][:N_EXAMPLES]])
        inf = np.isinf(score.to_numpy(float))
        if inf.any():
            add("warning", f"{int(inf.sum())} raw_score value(s) are infinite; the tracks holding them are left out",
                "replace them with finite values to keep those tracks",
                [_line(kept, i) for i in kept.index[inf][:N_EXAMPLES]])
        keys = pd.DataFrame(dict(variant_id=kept.variant_id, track=_track_keys(kept), raw_score=score))
        rep = keys.duplicated(["variant_id", "track"], keep=False) & keys.variant_id.notna()
        if rep.any():
            g = keys[rep].groupby(["variant_id", "track"], sort=False).raw_score
            n_pairs = int(g.ngroups)
            n_rep = int(rep.sum()) - n_pairs
            values = g.apply(lambda v: list(v))
            conflict = g.nunique() > 1
            s["duplicate_rows"], s["duplicate_pairs"] = n_rep, n_pairs
            s["conflicting_pairs"] = int(conflict.sum())
            shown = values[conflict] if conflict.any() else values
            add("warning", f"{n_rep} row(s) repeat a variant and track already in the table ({n_pairs} pairs); they "
                f"are averaged, as suggest and predict do. {int(conflict.sum())} pair(s) have different values",
                "if the repeats are replicates, averaging is intended; if they come from different conditions or "
                "models, give each its own track_name (or keep one per file)",
                [f"{v} | {t}: {', '.join(f'{x:.4g}' for x in vals)}"
                 for (v, t), vals in shown.head(N_EXAMPLES).items()])
    elif {"variant_id", "track_name"} <= set(p.columns):
        s["format"] = "long"
        numeric = [str(c) for c in p.columns if pd.api.types.is_numeric_dtype(p[c])]
        add("error", "the table has variant_id and track_name, like a long table, but no raw_score column (without it "
            "the table would be read as a wide table and fail)",
            "name the column of predicted effects raw_score"
            + (f" (numeric columns: {', '.join(numeric[:5])})" if numeric else ""))
        return s, issues, None, None, p
    else:
        s["format"] = "wide"
        idc = p.columns[0]
        s["id_column"], s["score_columns"] = str(idc), int(p.shape[1] - 1)
        if str(idc).startswith("Unnamed"):
            add("warning", "the first column has no header: it must hold the variant ids, but it may be a row number "
                "written by a spreadsheet or by pandas (index=True)", "remove the row-number column so that the "
                "variant ids come first")
        ids = p[idc]
        if ids.isna().any():
            add("warning", f"{int(ids.isna().sum())} row(s) have no variant id", "fill in the ids or delete the rows",
                [_line(p, i) for i in p.index[ids.isna()][:N_EXAMPLES]])
        dup = ids.duplicated(keep=False) & ids.notna()
        if dup.any():
            add("error", f"{int(ids[dup].nunique())} variant id(s) appear on more than one row; a wide table needs one "
                "row per variant", "keep one row per variant (average replicate rows first)",
                [f"{v} ({n} rows)" for v, n in ids[dup].value_counts().head(N_EXAMPLES).items()])
        text_cols = [c for c in p.columns[1:] if _bad_numbers(p[c]).any()]
        if text_cols:
            add("error", f"{len(text_cols)} column(s) hold text where a wide table needs numbers",
                "a wide table holds the variant ids in its first column and one numeric column per track: remove the "
                "text columns (e.g. annotations), or use the long format (variant_id, track_name, raw_score)",
                [f"column {str(c)!r}, {_line(p, i)}: {v!r}" for c in text_cols[:N_EXAMPLES]
                 for i, v in p[c][_bad_numbers(p[c])].head(1).items()])
        if dup.any() or text_cols:
            return s, issues, None, None, p
    if any(i.level == "error" for i in issues):
        return s, issues, None, None, p
    X, meta = read_predictions(p, outputs)
    s.update(summarize_predictions(p, X, outputs))
    if s["format"] == "long":
        no_score = keys.track.nunique() - X.shape[1]
        if no_score:
            add("warning", f"{no_score} track(s) have no score at all and are left out")
    ok = usable_tracks(X)
    if not ok.all():
        na = X.isna().to_numpy()
        n_na = na.sum(0)
        inf_t = np.isinf(X.to_numpy(float)).any(0) & (n_na == 0)
        const = ~ok & (n_na == 0) & ~inf_t
        reasons = [f"{int((n_na > 0).sum())} lack a score for some variants" if (n_na > 0).any() else "",
                   f"{int(inf_t.sum())} hold infinite values" if inf_t.any() else "",
                   f"{int(const.sum())} have the same score for every variant" if const.any() else ""]
        bad_variants = X.index[na[:, ~ok].any(1)] if (n_na > 0).any() else X.index[:0]
        hint = "nothing to do unless you need these tracks"
        if len(bad_variants) and len(bad_variants) < 0.1 * len(X):
            hint = (f"{len(bad_variants)} variant(s) cause the missing scores (e.g. "
                    f"{', '.join(map(str, bad_variants[:3]))}): score them, or remove them from the predictions to "
                    "keep the tracks")
        add("warning", f"{int((~ok).sum())} of {X.shape[1]} tracks will be left out: "
            + ", ".join(r for r in reasons if r), hint,
            [f"{t} ({int(n)} variants without a score)" if n else str(t)
             for t, n in zip(X.columns[~ok][:N_EXAMPLES], n_na[~ok][:N_EXAMPLES])])
    if ok.sum() < 2:
        add("error", f"{int(ok.sum())} usable track(s): TrackPilot needs at least two",
            "check that every track has a score for every variant (see the warnings above)")
    if X.shape[0] < 2:
        add("error", f"{X.shape[0]} variant(s): TrackPilot needs the variants of a region, at least two",
            "score every variant of the region")
    if any(i.level == "error" for i in issues):
        return s, issues, None, None, p
    s["_tracks_all"] = tracks_all
    return s, issues, X, meta, p


def _close(word, names):
    """Names that look like a mistyped keyword."""
    low = {str(n).lower(): str(n) for n in names}
    w = word.lower()
    hits = difflib.get_close_matches(w, list(low), n=3, cutoff=0.6)
    if len(w) >= 4:
        hits += [n for n in low if w[:4] in n and n not in hits]
    return [low[h] for h in hits[:3]]


def check_anchor(X, meta, anchor=(), anchor_biosamples=(), exclude=(), anchor_prior=0.95, tracks_all=None,
                 outputs=OUTPUTS):
    """Which tracks the keywords select, and the baseline (the anchor, or none) the run will use.

    Three cases are told apart when there is no anchor: no keyword given, keywords that match no track, and keywords
    whose tracks are all left out (unusable, excluded, or of an output type that --outputs leaves out)."""
    anchor, anchor_biosamples, exclude = _list(anchor), _list(anchor_biosamples), _list(exclude)
    ok = usable_tracks(X)
    excl = match_tracks(meta, exclude) if exclude else np.zeros(len(meta), bool)
    used = ok & ~excl
    given = bool(anchor or anchor_biosamples)
    hit = match_tracks(meta, anchor, anchor_biosamples) if given else np.zeros(len(meta), bool)
    final = hit & used
    s = dict(keywords=anchor, biosamples=anchor_biosamples, exclude=exclude, anchor_prior=anchor_prior,
             n_tracks_used=int(used.sum()), n_excluded=int((excl & ok).sum()), n_matched=int(hit.sum()),
             n_anchor_tracks=int(final.sum()) if anchor_prior > 0 else 0,
             hits={k: int(match_tracks(meta, [k]).sum()) for k in anchor},
             biosample_hits={b: int((meta.biosample_name == b).sum()) for b in anchor_biosamples})
    issues = []
    opt = "--anchor" if anchor else "--anchor-biosamples"
    shown = "; ".join(anchor + anchor_biosamples)
    for k in exclude:
        if not match_tracks(meta, [k]).any():
            issues.append(Issue("warning", "--exclude", f"{k!r} matches no track, so it leaves nothing out",
                                "check the spelling against the track and biosample names"))
    if exclude and not used.any():
        issues.append(Issue("error", "--exclude", "every usable track is excluded", "exclude fewer tracks"))
    default = (f"no anchor: equal prior weight on each track family, and the label-free default (prior_prediction) "
               f"is the mean of all {int(used.sum())} tracks")
    if not given:
        s["status"], s["reason"] = "not_given", "no --anchor given"
    elif anchor_prior <= 0:
        s["status"], s["reason"] = "prior_zero", "--anchor-prior is 0"
        issues.append(Issue("note", "--anchor-prior", "is 0, so the matched tracks are not used as an anchor"))
    elif final.any():
        s["status"], s["reason"] = "matched", ""
        for k, n in s["hits"].items():
            if n == 0:
                issues.append(Issue("warning", "--anchor", f"{k!r} matches no track (the other keywords do)",
                                    _suggest(k, meta)))
        for b, n in s["biosample_hits"].items():
            if n == 0:
                issues.append(Issue("warning", "--anchor-biosamples", f"{b!r} is not the name of any biosample "
                                    "(names must match exactly)", _suggest(b, meta)))
    elif hit.any():
        n_unusable, n_excl = int((hit & ~ok).sum()), int((hit & ok & excl).sum())
        why = ", ".join(x for x in [f"{n_unusable} unusable (missing or constant scores)" if n_unusable else "",
                                    f"{n_excl} left out by --exclude" if n_excl else ""] if x)
        s["status"], s["reason"] = "filtered", f"{opt} matches {int(hit.sum())} tracks, but none is used: {why}"
        issues.append(Issue("warning", opt, s["reason"], "the run goes on with " + default + "; drop the --exclude "
                            "keywords that remove the anchor, or fix the tracks' scores"))
    else:
        other = None
        if tracks_all is not None:
            ta = tracks_all if "biosample_name" in tracks_all else tracks_all.assign(biosample_name="")
            other = ta[match_tracks(ta, anchor, anchor_biosamples)]
        if other is not None and len(other):
            types = sorted(set(other.output_type.astype(str)))
            s["status"] = "filtered"
            s["reason"] = (f"{opt} {shown!r} matches only tracks of output type(s) {', '.join(types)}, which "
                           f"--outputs {','.join(_list(outputs))} leaves out")
            issues.append(Issue("warning", opt, s["reason"], f"add {','.join(types)} to --outputs to use them; "
                                "otherwise the run goes on with " + default))
        else:
            s["status"] = "no_hit"
            s["reason"] = f"{opt} {shown!r} matches no track"
            issues.append(Issue("warning", opt, f"{shown!r} matches no track name or biosample name",
                                _suggest(anchor[0] if anchor else anchor_biosamples[0], meta)
                                + " Without a match, the run goes on with " + default))
    if s["n_anchor_tracks"]:
        s["baseline"] = (f"anchor: the mean of {s['n_anchor_tracks']} matched tracks, with prior mass {anchor_prior}; "
                         "it is also the label-free default (prior_prediction)")
    else:
        s["baseline"] = default + f" ({s['reason']})"
    return s, issues


def _suggest(word, meta):
    names = sorted(set(meta.biosample_name.fillna("").astype(str)) - {""})
    close = _close(word, names)
    if close:
        q = [repr(c) for c in close]
        return "check the spelling: did you mean " + (", ".join(q[:-1]) + " or " if len(q) > 1 else "") + q[-1] + "?"
    some = ", ".join(repr(n) for n in names[:5])
    return f"check the spelling against the biosample names ({some}{', ...' if len(names) > 5 else ''})."


def check_labels(path, column=None, duplicates="error"):
    """Check a label table (variant_id and the measured effect).

    Returns (summary, issues, y): y as read_labels reads it, with missing values kept (None when the table cannot be
    used). duplicates="warning" for suggest --measured, which takes repeated ids as separate measurements."""
    name = str(path)
    s, issues = dict(file=name), []

    def add(level, reason, hint="", examples=()):
        issues.append(Issue(level, name, reason, hint, list(examples)[:N_EXAMPLES]))

    if not os.path.isfile(path):
        add("error", "file not found", "check the path; a relative path starts from the folder you run the command in")
        return s, issues, None
    try:
        lab = read_label_table(path)
        lab.attrs["from_file"] = True
    except Exception as e:   # noqa: BLE001
        add("error", f"cannot be read as a table ({type(e).__name__}: {e})",
            "labels are a table with a header and two columns, variant_id and effect, separated by tabs or commas")
        return s, issues, None
    s["columns"] = [str(c) for c in lab.columns[:20]]
    s["rows_read"] = int(len(lab))
    if "variant_id" not in lab:
        near = [c for c in lab.columns if str(c).strip().lower() in ("variant_id", "variant", "id", "variantid")]
        add("error", f"no column is named variant_id (columns: {', '.join(map(str, lab.columns[:6]))})",
            f"rename {str(near[0])!r} to variant_id" if near else "the header needs a column named variant_id; if "
            "the columns look wrong, the separator was not recognised: use tabs or commas")
        return s, issues, None
    if column and column not in lab:
        add("error", f"--column {column!r} is not a column (columns: {', '.join(map(str, lab.columns))})",
            "name one of the columns with --column")
        return s, issues, None
    if not column and "effect" not in lab and lab.shape[1] < 2:
        add("error", "the table has only the variant_id column", "add a column named effect with the measured "
            "effects")
        return s, issues, None
    col, why = label_column(lab.columns, column)
    s["column"], s["column_reason"] = str(col), why
    if col == "variant_id":
        add("error", "the second column is variant_id itself, and no column is named effect",
            "name the column of measured effects effect, or give it with --column")
        return s, issues, None
    if not column and "effect" not in lab:
        add("warning", f"no column is named effect, so the second column {str(col)!r} is used as the measured effect",
            f"if that is not the measured effect, name the right column with --column (columns: "
            f"{', '.join(map(str, lab.columns))})")
    if len(lab) == 0:
        add("error", "the table has a header but no rows", "add one row per measured variant")
        return s, issues, None
    bad = _bad_numbers(lab[col])
    if bad.any():
        add("error", f"{int(bad.sum())} value(s) of {str(col)!r} are not numbers",
            "correct them, or leave the cells empty (an empty cell is ignored)",
            [f"{lab.variant_id[i]} ({_line(lab, i)}): {v!r}" for i, v in lab[col][bad].head(N_EXAMPLES).items()])
        return s, issues, None
    y = lab.set_index("variant_id")[col].astype(float)
    s["n_values"] = int(y.notna().sum())
    if y.isna().any():
        add("warning", f"{int(y.isna().sum())} variant(s) have no value and are ignored", "fill in the values or "
            "ignore this", [str(v) for v in y.index[y.isna()][:N_EXAMPLES]])
    inf = np.isinf(y.to_numpy())
    if inf.any():
        add("error", f"{int(inf.sum())} value(s) are infinite", "replace them with finite values or leave the cells "
            "empty", [str(v) for v in y.index[inf][:N_EXAMPLES]])
    if y.index.isna().any():
        add("warning", f"{int(y.index.isna().sum())} row(s) have no variant_id and are ignored",
            "fill in the ids or delete the rows")
    dup = y.index.duplicated(keep=False) & ~y.index.isna()
    if dup.any():
        reps = pd.Series(y.index[dup]).value_counts()
        if duplicates == "error":
            add("error", f"{len(reps)} variant id(s) appear on more than one row", "average replicate measurements "
                "into one row per variant (predict needs one value per variant)",
                [f"{v} ({n} rows)" for v, n in reps.head(N_EXAMPLES).items()])
        else:
            add("warning", f"{len(reps)} variant id(s) appear on more than one row; each row counts as a measurement",
                "average replicate measurements into one row per variant",
                [f"{v} ({n} rows)" for v, n in reps.head(N_EXAMPLES).items()])
    if any(i.level == "error" for i in issues):
        return s, issues, None
    return s, issues, y


def _norm_id(v):
    """A variant id with case, a chr prefix and separators ignored (for a hint only, never for matching)."""
    return re.sub(r"[^0-9a-z]+", ":", re.sub(r"^chr", "", str(v).strip().lower())).strip(":")


def check_ids(variants, y, predictions="predictions", labels="labels", few_warning=True):
    """Match the labelled variants with the predictions, as predict does (exact ids). few_warning: warn when there
    are too few valid measurements for the applicability check (predict)."""
    ids = y.index
    found = ids.isin(variants)
    valid = found & np.isfinite(y.to_numpy(float))
    s = dict(n_labels=int(len(ids)), n_matched=int(found.sum()), n_unmatched=int((~found).sum()),
             n_valid=int(valid.sum()), unmatched=[str(v) for v in ids[~found]])
    issues = []
    if not found.any():
        norm = {_norm_id(v): v for v in variants}
        pairs = [(v, norm[_norm_id(v)]) for v in ids if _norm_id(v) in norm]
        if pairs:
            hint = (f"{len(pairs)} would match if case, a 'chr' prefix and separators were ignored (e.g. labels "
                    f"{str(pairs[0][0])!r}, predictions {str(pairs[0][1])!r}): write the ids the same way in both "
                    "files")
        else:
            hint = ("the ids must be written identically in both files; compare the two (labels: "
                    f"{', '.join(map(repr, map(str, ids[:2])))}; predictions: "
                    f"{', '.join(map(repr, map(str, variants[:2])))})")
        issues.append(Issue("error", labels, f"none of the {len(ids)} variant ids is in {predictions}", hint))
    elif (~found).any():
        issues.append(Issue("warning", labels, f"{int((~found).sum())} of {len(ids)} variant ids are not in "
                            f"{predictions} and are ignored", "check them for typos or another id format; "
                            "trackpilot validate ... --unmatched FILE writes the full list",
                            [str(v) for v in ids[~found][:N_EXAMPLES]]))
    if few_warning and 0 < s["n_valid"] < MIN_LABELS:
        issues.append(Issue("warning", labels, f"only {s['n_valid']} valid measurement(s): shuffling one or two "
                            "labels mostly reproduces them, so the applicability check cannot give a small P and "
                            "prediction_checked will usually be the default ranking score",
                            f"measure at least {MIN_LABELS} variants (the default panel has 8)"))
    elif found.any() and s["n_valid"] == 0:
        issues.append(Issue("error", labels, "the matched variants have no valid value", "fill in their values"))
    return s, issues


def validate(predictions, labels=None, *, column=None, anchor=(), anchor_biosamples=(), exclude=(), outputs=OUTPUTS,
             anchor_prior=0.95) -> ValidationReport:
    """Check the inputs of a run without running it.

    predictions   path of the prediction table (long or wide; CSV or TSV, optionally compressed) or a DataFrame
    labels        path of the measured effects (variant_id and effect), optional
    the other arguments are those of trackpilot suggest and predict (keywords as lists or ';'-separated strings)
    """
    rep = ValidationReport()
    ps, pi, X, meta, _ = check_predictions(predictions, outputs)
    tracks_all = ps.pop("_tracks_all", None)
    rep.predictions, rep.issues = ps, list(pi)
    if X is not None:
        rep.anchor, ai = check_anchor(X, meta, anchor, anchor_biosamples, exclude, anchor_prior, tracks_all, outputs)
        rep.issues += ai
    if labels is not None:
        ls, li, y = check_labels(labels, column)
        rep.labels = ls
        rep.issues += li
        if y is not None and X is not None:
            rep.matching, mi = check_ids(X.index, y, _name(predictions), str(labels))
            rep.issues += mi
    return rep
