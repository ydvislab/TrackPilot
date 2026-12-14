"""TrackPilot inference: tracks as calibrated hypotheses, a metadata prior, and the pilot panel.

Every candidate track t is a hypothesis "measured effect y = a + b * z_t + noise", where z_t is the track's predicted
variant effect divided by its standard deviation over all variants of the region (not centred, so the sign keeps the
alt-vs-ref direction). With Gaussian priors on the intercept a and slope b, both integrate out and the measured panel
y_S under track t is distributed as

    y_S ~ N(s * m_t z_tS, s^2 [(1 - beta) I + alpha 11' + tau2 K_SS + v_t z_tS z_tS'])        s^2 = mean of y_S^2

with slope prior N(m_t s, v_t s^2) = N(sqrt(beta) s, (0.5 sqrt(beta) s)^2) for every hypothesis (each track is assumed
to predict the direction of the effects), labels and predictions taken through asinh(v / median|v|), and a residual
shared by all hypotheses, g ~ N(0, tau2 s^2 K), K from the top 20 principal components of the track predictions after
removing the common direction (tau2 = 0.05). The metadata anchor is the mean of the tracks whose metadata name the
cell type. The posterior over hypotheses is that marginal likelihood times the prior; predictions are the posterior
average of every hypothesis' predictive mean.

The pilot panel is chosen by Box-Hill model discrimination: each next variant maximises the posterior-weighted
variance of the hypotheses' predictive means. The one-round panel replaces each chosen variant's label by the current
posterior-average prediction, so the whole panel is fixed before any measurement.

The defaults are the frozen method of the paper (alpha = 0.1, beta = 0.5, anchor prior 0.95, family prior at
r = 0.9, and the three components above, chosen on development data: docs/internal/method_v3_zh.md). BASE gives the
base model without the three components, the earlier pre-registered version ported from pilot/scripts/proxy_select.py
without changing any computation; tests/test_reproduce.py checks it against the pre-registered runs.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.special import logsumexp
from scipy.stats import norm, rankdata

ANCHOR = "anchor"
DEFAULT = "default"       # v3: the all-track mean as an anchor hypothesis when no track matches the cell type
# the frozen method (the defaults of TrackPilot), as chosen on development data (docs/internal/method_v3_zh.md,
# docs/internal/v3_dev_selection.txt), and the base model without its three components (the pre-registered version)
V3 = dict(slope_center=1.0, slope_sd=0.5, transform="asinh", residual_tau2=0.05)
BASE = dict(slope_center=0.0, slope_sd=1.0, transform=None, residual_tau2=0.0)
SIGNAL_P = 0.5   # applicability check threshold, chosen on development units (docs/internal/applicability_check_zh.md)


def softmax(ll):
    w = np.exp(ll - ll.max())
    return w / w.sum()


def _asinh_scale(v):
    """m of the asinh transform: the median absolute value (else the mean, else 1)."""
    s = np.median(np.abs(v))
    return float(s if s > 0 else (np.mean(np.abs(v)) or 1.0))


def _transform(v, kind):
    """Monotone transform of one vector (labels or one hypothesis' predictions) to temper heavy tails."""
    v = np.asarray(v, float)
    if kind == "rank":
        return norm.ppf((rankdata(v) - 0.5) / len(v))
    if kind == "asinh":
        return np.arcsinh(v / _asinh_scale(v))
    raise ValueError(f"unknown transform {kind!r}")


def _scale(v):
    s = v.std()
    return v / s if s > 0 else v


def track_families(Z, r=0.9):
    """Cluster labels (0-based) of the columns of Z: average linkage on correlation distance, cut at 1 - r."""
    cl = fcluster(linkage(Z.T, method="average", metric="correlation"), t=1 - r, criterion="distance")
    return np.unique(cl, return_inverse=True)[1]


@dataclass
class Fit:
    """Posterior after a set of measurements."""
    hypotheses: pd.Index
    weights: np.ndarray          # posterior probability of each hypothesis
    intercept: np.ndarray        # posterior-mean intercept of each hypothesis' calibration line
    slope: np.ndarray            # posterior-mean slope (per unit of the scaled prediction)
    log_posterior: np.ndarray    # unnormalised
    s2: float                    # signal variance used to set the prior scale
    _Z: np.ndarray
    _variants: pd.Index
    _F: np.ndarray | None = None  # v3 structured residual: variant features (variants x components)
    _R: np.ndarray | None = None  # and the posterior-mean residual coefficients of each hypothesis (components x H)
    _label_scale: float | None = None   # asinh transform: m of psi(y) = asinh(y / m); predictions are mapped back

    def _out(self, v):
        """Back to the scale of the labels (monotone, so ranks are unchanged)."""
        return v if self._label_scale is None else self._label_scale * np.sinh(v)

    def _resid(self, w=None, t=None):
        if self._R is None:
            return 0.0
        return self._F @ (self._R @ w if w is not None else self._R[:, t])

    def predict(self):
        """Posterior-average prediction for every variant."""
        v = (self.intercept + self._Z * self.slope) @ self.weights + self._resid(w=self.weights)
        return pd.Series(self._out(v), index=self._variants, name="prediction")

    def predict_no_offset(self):
        """Posterior-average prediction without the fitted intercepts; use it to call effect directions."""
        return pd.Series(self._out((self._Z * self.slope) @ self.weights), index=self._variants,
                         name="prediction_no_offset")

    def predict_map(self):
        """Prediction of the single most probable hypothesis, calibrated."""
        t = int(np.argmax(self.log_posterior))
        return pd.Series(self._out(self.intercept[t] + self.slope[t] * self._Z[:, t] + self._resid(t=t)),
                         index=self._variants,
                         name="prediction_map")

    @property
    def map_hypothesis(self):
        return self.hypotheses[int(np.argmax(self.log_posterior))]


class TrackPilot:
    """Posterior over the tracks of one region.

    predictions  DataFrame, variants x tracks, raw predicted effects (e.g. from trackpilot.io.read_predictions)
    anchor       boolean mask over the tracks whose metadata name the cell type (or None); their mean becomes the
                 anchor hypothesis
    exclude      boolean mask of tracks to leave out (to simulate an unprofiled cell type, as in the paper); track
                 families are still computed over all tracks unless families_after_exclude=True (revision check:
                 families from the retained tracks only, as if the excluded tracks did not exist)
    """

    def __init__(self, predictions: pd.DataFrame, anchor=None, exclude=None, *, anchor_prior=0.95, family_r=0.9,
                 family_prior=True, alpha=0.1, beta=0.5, anchor_slope_sd=0.5, families_after_exclude=False,
                 default_prior=0.0, transform="asinh", slope_center=1.0, slope_sd=0.5, mean_hypotheses=None,
                 assay_share=0.1, residual_tau2=0.05, residual_pcs=20):
        """Model options; the defaults are the frozen method (V3), and **BASE gives the base model. The options
        default_prior, mean_hypotheses and transform="rank" are development candidates that were not selected.

        default_prior    without matched tracks, the all-track mean becomes an anchor hypothesis with this prior mass
        transform        None, "rank" (normal scores) or "asinh": applied to labels and predictions before the fit
        slope_center     single-track slope prior mean, in units of sqrt(beta) (base model: 0)
        slope_sd         single-track slope prior SD, in units of sqrt(beta) (base model: 1)
        residual_tau2    every hypothesis gets a shared structured residual g ~ N(0, residual_tau2 s^2 K), K from the
                         top residual_pcs principal components of the track predictions after removing the common
                         direction (the anchor, else the all-track mean); 0 = none (base model)
        mean_hypotheses  None, "family" (the mean of each family of two or more tracks holds half the family's mass)
                         or "family+assay" (also the mean of each assay type, holding assay_share of the mass)
        """
        X = predictions
        sd = X.std(ddof=0)
        ok = ((sd > 0) & X.notna().all()).to_numpy()
        self.dropped = list(X.columns[~ok])
        Z_all = (X.loc[:, ok] / X.loc[:, ok].std(ddof=0)).to_numpy(float)
        keep = np.ones(Z_all.shape[1], bool) if exclude is None else ~np.asarray(exclude, bool)[ok]
        anc = np.zeros(Z_all.shape[1], bool) if anchor is None else np.asarray(anchor, bool)[ok]
        anc = anc[keep]
        self.alpha, self.beta = alpha, beta
        self.transform = transform
        self.variants = X.index
        self.tracks = X.columns[ok][keep]
        Z = Z_all[:, keep]
        fam = track_families(Z, family_r) if families_after_exclude and not keep.all() else track_families(Z_all, family_r)[keep]
        clusters = np.unique(fam, return_inverse=True)[1]
        T, F = Z.shape[1], clusters.max() + 1
        counts = np.bincount(clusters)
        lp = -np.log(F) - np.log(counts[clusters]) if family_prior else np.full(T, -np.log(T))
        cols, names, fams, lps = [Z], list(self.tracks), list(clusters), list(lp)
        if mean_hypotheses:
            for f in np.flatnonzero(counts >= 2):
                m = Z[:, clusters == f].mean(1)
                if m.std() == 0:
                    continue
                cols.append((m / m.std())[:, None])
                names.append(f"family_mean|{f}")
                fams.append(f)
                f_mass = 1 / F if family_prior else counts[f] / T
                lps.append(np.log(f_mass / 2))
                for t in np.flatnonzero(clusters == f):
                    lps[t] += np.log(0.5)
            if "assay" in mean_hypotheses:
                assay = np.array([str(t).split("|")[0] for t in self.tracks])
                kinds = [a for a in np.unique(assay) if (assay == a).sum() >= 2 and Z[:, assay == a].mean(1).std() > 0]
                if kinds:
                    lps = [x + np.log1p(-assay_share) for x in lps]
                    for i, a in enumerate(kinds):
                        m = Z[:, assay == a].mean(1)
                        cols.append((m / m.std())[:, None])
                        names.append(f"assay_mean|{a}")
                        fams.append(F + i)
                        lps.append(np.log(assay_share / len(kinds)))
        n_plain = len(names)
        mass, anchor_name = 0.0, None
        if anchor_prior > 0 and anc.any():
            m, anchor_name, mass = Z[:, anc].mean(1), ANCHOR, anchor_prior
        elif default_prior > 0:
            m, anchor_name, mass = Z.mean(1), DEFAULT, default_prior
        if anchor_name:
            cols.append((m / m.std())[:, None])
            names.append(anchor_name)
            fams.append(max(fams) + 1)
        self._prior_raw = cols[-1][:, 0] if anchor_name == ANCHOR else Z.mean(1)
        self.Z = np.column_stack(cols)
        if transform:
            self.Z = np.column_stack([_scale(_transform(c, transform)) for c in self.Z.T])
        self.hypotheses = pd.Index(names)
        self.anchor_index = len(names) - 1 if anchor_name else None
        self.families = np.asarray(fams)
        self.n_anchor_tracks = int(anc.sum()) if anchor_name == ANCHOR else 0
        n_extra = len(names) - n_plain
        self.log_prior = np.concatenate([np.asarray(lps) + np.log1p(-mass),
                                         np.full(n_extra, np.log(max(mass, 1e-300)))])
        self.slope_mean = np.concatenate([np.full(n_plain, slope_center * np.sqrt(beta)),
                                          np.full(n_extra, np.sqrt(beta))])
        self.slope_var = np.concatenate([np.full(n_plain, slope_sd ** 2 * beta),
                                         np.full(n_extra, (anchor_slope_sd * np.sqrt(beta)) ** 2)])
        self.residual_tau2, self.F = residual_tau2, None
        if residual_tau2 > 0:
            Zt = self.Z[:, :T]
            d = self.Z[:, self.anchor_index] if self.anchor_index is not None else Zt.mean(1)
            d = d / d.std()
            U, sv, _ = np.linalg.svd(Zt - np.outer(d, d @ Zt) / len(d), full_matrices=False)
            F = U[:, :residual_pcs] * sv[:residual_pcs]
            self.F = F / np.sqrt(np.mean((F ** 2).sum(1)))      # K = F F' with mean diagonal 1

    # ---- inference -------------------------------------------------------------------------------------------
    def _posterior(self, rows, ys, transformed=False):
        """Log posterior, posterior-mean intercepts and slopes of every hypothesis, and s^2, for labels ys at rows
        (ys on the measurement scale, or already transformed when transformed=True)."""
        if self.transform and not transformed:
            ys = _transform(ys, self.transform)
        k = len(rows)
        zt = self.Z[rows].T
        mb, vb = self.slope_mean, self.slope_var
        s2 = max(float(np.mean(ys ** 2)), 1e-6)
        s = np.sqrt(s2)
        base = (1 - self.beta) * np.eye(k) + self.alpha
        if self.F is not None:
            Fk = self.F[rows]
            base = base + self.residual_tau2 * Fk @ Fk.T
        S = s2 * (base + vb[:, None, None] * zt[:, :, None] * zt[:, None, :])
        L = np.linalg.cholesky(S)
        r = ys - s * mb[:, None] * zt
        c = np.linalg.solve(S, r[..., None])[..., 0]
        ll = -0.5 * ((r * c).sum(1) + 2 * np.log(np.diagonal(L, axis1=1, axis2=2)).sum(1)) + self.log_prior
        R = None if self.F is None else s2 * self.residual_tau2 * Fk.T @ c.T
        return ll, s2 * self.alpha * c.sum(1), s * mb + s2 * vb * (zt * c).sum(1), s2, R

    def _means(self, P, A, B, R):
        """Posterior-mean prediction of every hypothesis at rows P."""
        mu = A + self.Z[P] * B
        return mu if R is None else mu + self.F[P] @ R

    def _rows(self, ids):
        pos = self.variants.get_indexer(pd.Index(ids))
        if (pos < 0).any():
            raise KeyError(f"{int((pos < 0).sum())} variants are not in the predictions")
        return pos

    def fit(self, labels: pd.Series) -> Fit:
        """Posterior given measured effects (a Series indexed by variant id)."""
        labels = labels.dropna()
        rows = self._rows(labels.index)
        ll, A, B, s2, R = self._posterior(rows, labels.to_numpy(float))
        scale = _asinh_scale(labels.to_numpy(float)) if self.transform == "asinh" else None
        return Fit(self.hypotheses, softmax(ll), A, B, ll, s2, self.Z, self.variants, self.F, R, scale)

    def signal_check(self, labels: pd.Series, n_perm=200, seed=0) -> float:
        """Applicability check: permutation P value of the mixture's log evidence for the measured labels.

        A large P means the labels are explained no better than after shuffling them. This is an empirical fallback
        rule, not a test that no track carries signal (few labels also give large P). Above SIGNAL_P (frozen on
        development data, evaluated with sequential panels) use prior_prediction() instead of the fit."""
        labels = labels.dropna()
        rows, ys = self._rows(labels.index), labels.to_numpy(float)
        obs = logsumexp(self._posterior(rows, ys)[0])
        rng = np.random.default_rng(seed)
        perm = np.array([logsumexp(self._posterior(rows, rng.permutation(ys))[0]) for _ in range(n_perm)])
        return (1 + int((perm >= obs).sum())) / (n_perm + 1)

    def prior_prediction(self):
        """Label-free default: the anchor (mean of the matched tracks) if there is one, else the all-track mean."""
        return pd.Series(self._prior_raw, index=self.variants, name="prior_prediction")

    # ---- choosing variants -----------------------------------------------------------------------------------
    def suggest(self, k, pool=None, measured: pd.Series | None = None, one_round=True, oracle: pd.Series | None = None):
        """Pilot panel of k variants from `pool` (default: every variant), after the already `measured` ones.

        one_round=True   the whole panel is fixed now: each chosen variant's label is replaced by the current
                         posterior-average prediction (what a laboratory ordering one batch does)
        oracle           a Series of true labels: choose sequentially, measuring each variant before choosing the
                         next (for benchmarks; one_round is then ignored)
        """
        pool_ids = self.variants if pool is None else pd.Index(pool)
        P = self._rows(pool_ids)
        measured = pd.Series(dtype=float) if measured is None else measured.dropna()
        order = list(self._rows(measured.index))
        yy = np.zeros(len(self.variants))
        yy[order] = measured.to_numpy(float)
        # one round with a transform: the measured labels are transformed once, the stand-in labels are model-scale
        pre = bool(self.transform) and oracle is None
        if pre and order:
            yy[order] = _transform(yy[order], self.transform)
        left = ~np.isin(P, order)
        chosen = []
        if order:
            ll, A, B, s2, R = self._posterior(np.array(order), yy[order], transformed=pre)
            w, mu, noise = softmax(ll), self._means(P, A, B, R), s2 * (1 - self.beta)
        else:
            w, mu, noise = softmax(self.log_prior), self.Z[P], 0.0
        for _ in range(min(k, int(left.sum()))):
            mbar = mu @ w
            score = ((mu - mbar[:, None]) ** 2) @ w / max(noise, 1e-12)
            score[~left] = -np.inf
            j = int(np.argmax(score))
            left[j] = False
            order.append(P[j])
            chosen.append(P[j])
            if oracle is not None:
                yy[P[j]] = oracle.loc[self.variants[P[j]]]
            else:
                yy[P[j]] = mbar[j] if one_round else np.nan
                if not one_round:
                    break           # sequential use without an oracle: return one variant, measure it, call again
            ll, A, B, s2, R = self._posterior(np.array(order), yy[order], transformed=pre)
            w, mu, noise = softmax(ll), self._means(P, A, B, R), s2 * (1 - self.beta)
        return list(self.variants[chosen])
