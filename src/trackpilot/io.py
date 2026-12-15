"""Reading predictions and labels, and choosing anchor tracks from metadata."""
from __future__ import annotations

import numpy as np
import pandas as pd

OUTPUTS = ("CAGE", "DNASE", "ATAC")


def separator(path):
    """The column separator read_predictions uses: comma for .csv and .csv.gz files, else tab."""
    return "," if str(path).endswith((".csv", ".csv.gz")) else "\t"


def read_table(path):
    """The prediction table as read_predictions reads it, before any processing."""
    return pd.read_csv(path, sep=separator(path), low_memory=False)


def read_predictions(path_or_df, outputs=OUTPUTS):
    """Predicted effects as (variants x tracks DataFrame, track metadata DataFrame).

    Input: a long table with one row per variant and track, columns variant_id, track_name and raw_score, and
    optionally output_type, track_strand and biosample_name (the tidy format of AlphaGenome's tidy_scores and of
    trackpilot score-alphagenome). Tracks are keyed output_type|track_name|track_strand and sorted by key.
    A wide table (first column variant_id, one column per track) is read as is.
    """
    p = path_or_df if isinstance(path_or_df, pd.DataFrame) else read_table(path_or_df)
    if "raw_score" not in p:                                  # wide
        X = p.set_index(p.columns[0])
        meta = pd.DataFrame(dict(track_name=X.columns, biosample_name=X.columns, output_type=""), index=X.columns)
        try:
            return X.astype(float), meta
        except (TypeError, ValueError) as e:
            raise ValueError(_wide_error(p)) from e
    if "output_type" in p and outputs:
        p = p[p.output_type.isin(outputs)]
    for c, v in [("output_type", ""), ("track_strand", "."), ("biosample_name", "")]:
        if c not in p:
            p = p.assign(**{c: v})
    p = p.assign(track=p.output_type.astype(str) + "|" + p.track_name.astype(str) + "|"
                 + p.track_strand.fillna(".").astype(str))
    X = p.pivot_table(index="variant_id", columns="track", values="raw_score", aggfunc="mean")
    cols = [c for c in ["output_type", "track_name", "track_strand", "biosample_name", "biosample_type"] if c in p]
    meta = p.drop_duplicates("track").set_index("track").loc[X.columns, cols]
    return X, meta


def _wide_error(p):
    """Why a table without raw_score could not be read as a wide table."""
    if {"variant_id", "track_name"} <= set(p.columns):
        return ("the table has variant_id and track_name but no raw_score column, so it was read as a wide table and "
                "failed: name the column of predicted effects raw_score (trackpilot validate FILE shows the details)")
    text = [str(c) for c in p.columns[1:] if pd.to_numeric(p[c], errors="coerce").isna().gt(p[c].isna()).any()]
    return (f"a wide table holds the variant ids in its first column and numbers in every other column; "
            f"{len(text)} column(s) hold text ({', '.join(text[:3])}{', ...' if len(text) > 3 else ''}): remove them "
            "or use the long format (variant_id, track_name, raw_score); trackpilot validate FILE shows the details")


def read_label_table(path):
    """The label table as read_labels reads it (the separator is detected)."""
    return pd.read_csv(path, sep=None, engine="python")


def label_column(columns, column=None):
    """The label column read_labels uses, and why: `column` if given, else effect, else the second column."""
    if column:
        return column, "named with --column"
    if "effect" in columns:
        return "effect", "the column named effect"
    return columns[1], "no column is named effect, so the second column is used"


def read_labels(path, column=None):
    """Measured effects as a Series indexed by variant_id (column `effect` unless named otherwise)."""
    lab = read_label_table(path)
    col = label_column(lab.columns, column)[0]
    return lab.set_index("variant_id")[col].astype(float)


def match_tracks(meta, keywords=(), biosamples=()):
    """Tracks whose biosample name or track name contains any keyword (case-insensitive), or whose biosample name
    equals one of `biosamples` exactly."""
    text = meta.biosample_name.fillna("").astype(str) + " " + meta.track_name.astype(str)
    hit = np.zeros(len(meta), bool)
    for k in keywords:
        if k:
            hit |= text.str.contains(k, case=False, regex=False).to_numpy()
    if len(biosamples):
        hit |= meta.biosample_name.isin([b for b in biosamples if b]).to_numpy()
    return hit


def split_list(s):
    return [x.strip() for x in (s or "").replace(",", ";").split(";") if x.strip()]
