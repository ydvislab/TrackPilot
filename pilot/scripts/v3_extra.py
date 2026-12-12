"""Further held-out analyses of the frozen TrackPilot (trackpilot.core.V3), on the units, pools (seed [0, repeat]) and
held-out variants of v3_paper.py, so every row pairs with a v3_paper.py row. Post hoc and descriptive.

Methods (rows of pilot/results/v3_extra/<dataset>.tsv.gz, the columns of v3_paper.py), scored at k = 1, ..., 16:
  eig            panel by expected information gain about which hypothesis holds (the quantity that the pilot panel's
                 Box-Hill criterion approximates), V3 likelihood, over the 100 hypotheses of largest posterior weight;
                 V3 fit
  eig300         the same over 300 hypotheses (convergence check of eig; Siraj and Kircher)
  static         one round: the pool variants with the largest prior-weighted disagreement, the first score of the
                 pilot panel never updated; V3 fit
  disagree       one round: the pool variants with the largest unweighted variance across the tracks; V3 fit
  coda_map@<kap>, coda_avg@<kap>   active model selection in the style of CODA and MODEL SELECTOR with the V3
                 likelihood: no metadata anchor and no track families; prior weight of track t proportional to
                 exp(kap * r_t), r_t the correlation of its predictions with the all-track mean (kap = 0: uniform,
                 MODEL SELECTOR style); panel by expected information gain; output the single most probable track (map)
                 or the posterior average (avg). kap in 0, 3, 10, 30; report.py chooses kap on the development units.
  uniform        V3 with a uniform prior over the tracks (no metadata anchor, no families), own sequential panel
  fam_after      V3 with track families computed from the retained tracks only (scenarios with hidden tracks), own
                 sequential panel
  metaridge_random, metaridge_pilot   where the scenario has an anchor: the default calibrated on the panel (one
                 hypothesis with the anchor's slope prior), plus ridge over all tracks on its residuals (k = 8, 16)
Diagnostics (pilot/results/v3_extra/diag/<dataset>.tsv.gz: dataset, element, unit, scenario, repeat, k, method,
metric, value), on every dataset, from the pilot panel of v3_paper.py:
  p_check        P value of the applicability check (200 permutations) after k = 8 measurements
  acc            share of significant held-out variants (truth_class != 0) whose sign is right: default (k = 0),
                 pilot (posterior average) and pilot_no_offset (the same without the fitted offsets), k = 8 and 16
  cover          eig and eig300: posterior mass of the hypotheses kept, at the first choice (k = 0) and the smallest
                 over the 16 choices (k = 16)
The development units (siraj_dev, kircher_dev) are run with the coda methods only, to choose kap.

usage (from the repository root):
  python pilot/scripts/v3_extra.py run <dataset> [--jobs N]
"""
import os

for _v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:   # one BLAS thread per worker process
    os.environ.setdefault(_v, "1")

import argparse
import sys
import time
from functools import partial
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import v3_paper as vp  # noqa: E402
from paper_data import ROOT, scenarios, variants  # noqa: E402
from trackpilot import TrackPilot  # noqa: E402
from trackpilot.core import V3, softmax  # noqa: E402

KS = vp.KS
KAPPAS = [0, 3, 10, 30]
DEV = {"siraj_dev": "siraj", "kircher_dev": "kircher"}
FULL = {"siraj", "kircher", "neuron"} | set(DEV)
EIG300 = {"siraj", "kircher"}
OUT = os.path.join(ROOT, "results", "v3_extra")


def elements(name):
    if name not in DEV:
        return vp.elements(name)
    vpath, _, _, kind, _ = vp.DATASETS[DEV[name]]
    s = pd.read_csv(vp.SPLIT, sep="\t")
    keep = set(s[(s.dataset == kind) & (s.set == "dev")].unit)
    v = variants(vpath)
    e = v[v.pred_element.isin(keep)][["element", "pred_element"]].drop_duplicates()
    unit = e.element.map(vp.region) if kind == "kircher" else e.pred_element
    return list(zip(e.element, unit))


def load(name, element):
    return vp.cached_load(DEV.get(name, name), element) if name not in DEV else dev_load(name, element)


def dev_load(name, element):
    path = os.path.join(OUT, "cache", name, f"{element}.pkl")
    if os.path.exists(path):
        return pd.read_pickle(path)
    vpath, pdir, version, _, _ = vp.DATASETS[DEV[name]]
    res = vp.load(element, vpath, pdir, version=version)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    pd.to_pickle(res, path)
    return res


def eig_order(tp, y, pool_ids, kmax, top_n=100, grid=96):
    """Sequential panel by expected information gain about the hypothesis index. Under hypothesis t the next label at
    x is Gaussian, with the hypothesis' posterior predictive mean and variance (intercept, slope and shared residual
    integrated out, measurement noise included); the gain is the entropy of the weighted mixture minus the mean
    entropy of its components, by quadrature on `grid` points, over the top_n hypotheses of largest weight. Before
    any label s = 1. Returns the variant ids in order of choice and the mass kept at each choice."""
    P = tp._rows(pool_ids)
    nP = len(P)
    a, b, tau2, F = tp.alpha, tp.beta, tp.residual_tau2, tp.F
    kPP = (F[P] ** 2).sum(1) if F is not None else np.zeros(nP)
    left = np.ones(nP, bool)
    order, cover = [], []
    w = softmax(tp.log_prior)
    for _ in range(min(kmax, nP)):
        top = np.argsort(-w)[:top_n]
        cover.append(float(w[top].sum()))
        wt = w[top] / w[top].sum()
        zP = tp.Z[P][:, top]                                   # (nP, top)
        mb, vb = tp.slope_mean[top], tp.slope_var[top]
        if order:
            rows = np.array(order)
            zS = tp.Z[rows][:, top].T                           # (top, k)
            base = (1 - b) * np.eye(len(rows)) + a
            cross = np.full((nP, len(rows)), a)
            if F is not None:
                base = base + tau2 * F[rows] @ F[rows].T
                cross = cross + tau2 * F[P] @ F[rows].T
            Sss = s2 * (base[None] + vb[:, None, None] * zS[:, :, None] * zS[:, None, :])
            SxS = s2 * (cross[None] + vb[:, None, None] * zP.T[:, :, None] * zS[:, None, :])     # (top, nP, k)
            quad = np.einsum("tpk,tkp->tp", SxS, np.linalg.solve(Sss, SxS.transpose(0, 2, 1)))
            mu = A[top] + zP * B[top]
            if R is not None:
                mu = mu + F[P] @ R[:, top]
            v = (s2 * ((1 - b) + a + tau2 * kPP[None, :] + vb[:, None] * zP.T ** 2) - quad).T
        else:
            mu = zP * mb
            v = (1 - b) + a + tau2 * kPP[:, None] + vb * zP ** 2
        v = np.maximum(v, 1e-9)
        sd = np.sqrt(v)
        gain = np.full(nP, -np.inf)
        ch = max(8, 6400 // len(top))
        for c in range(0, nP, ch):
            mc, sc, vc = mu[c:c + ch], sd[c:c + ch], v[c:c + ch]
            lo, hi = (mc - 6 * sc).min(1), (mc + 6 * sc).max(1)
            g = lo[:, None] + (hi - lo)[:, None] * np.linspace(0, 1, grid)[None, :]
            dens = (np.exp(-0.5 * (g[:, :, None] - mc[:, None, :]) ** 2 / vc[:, None, :]) / sc[:, None, :]) @ wt
            dens /= np.sqrt(2 * np.pi)
            h_mix = -(dens * np.log(np.maximum(dens, 1e-300))).sum(1) * (hi - lo) / (grid - 1)
            gain[c:c + ch] = h_mix - 0.5 * np.log(2 * np.pi * np.e * vc) @ wt
        gain[~left] = -np.inf
        j = int(np.argmax(gain))
        left[j] = False
        order.append(P[j])
        rows = np.array(order)
        ll, A, B, s2, R = tp._posterior(rows, y.iloc[rows].to_numpy(float))
        w = softmax(ll)
    return list(tp.variants[order]), cover


def calibrated_default(m, yv, panel, alpha=0.1, beta=0.5, sd=0.5):
    """The default m (scaled) calibrated on the panel: one hypothesis, intercept N(0, alpha s^2), slope
    N(sqrt(beta) s, (sd sqrt(beta))^2 s^2), noise (1 - beta) s^2 (the anchor's prior in the base model)."""
    zs, ys = m[panel], yv[panel]
    s2 = max(float(np.mean(ys ** 2)), 1e-6)
    s = np.sqrt(s2)
    mb, vb = np.sqrt(beta), (sd * np.sqrt(beta)) ** 2
    S = s2 * ((1 - beta) * np.eye(len(panel)) + alpha + vb * np.outer(zs, zs))
    c = np.linalg.solve(S, ys - s * mb * zs)
    return s2 * alpha * c.sum() + (s * mb + s2 * vb * zs @ c) * m


def coda_model(X, matched, related, scen):
    """TrackPilot with the V3 likelihood, no anchor and no families (uniform prior over the retained tracks)."""
    exclude = None if scen == "all" else (matched if scen == "hide_exact" else matched | related)
    return TrackPilot(X, None, exclude, family_prior=False, **V3)


def job(item, name):
    element, unit = item
    X, y, matched, related = load(name, element)
    yv = y.to_numpy(float)
    n = len(y)
    dev, full = name in DEV, name in FULL
    vpath = vp.DATASETS[DEV.get(name, name)][0]
    v = variants(vpath)
    cls = v[v.element == element].drop_duplicates("key").set_index("key").truth_class.reindex(y.index).fillna(0)
    cls = cls.to_numpy(int)
    rows, diag = [], []
    tps = scenarios(X, matched, related, **V3)
    fam = scenarios(X, matched, related, families_after_exclude=True, **V3) if full and not dev else {}
    if dev:
        tps = {s: t for s, t in tps.items() if s in ("all", "hide_matched")}
    for scen, tp in tps.items():
        default = tp.prior_prediction().to_numpy()
        tc = coda_model(X, matched, related, scen) if full else None
        if tc is not None:
            Zr = X.loc[:, tc.tracks].to_numpy(float)
            Zr = Zr / Zr.std(0)
            cons = Zr.mean(1)
            r_cons = ((Zr - Zr.mean(0)) / Zr.std(0)).T @ ((cons - cons.mean()) / cons.std()) / n
            uniform_lp = tc.log_prior.copy()
        Zraw = X.loc[:, tp.tracks].to_numpy(float)
        Zraw = Zraw / Zraw.std(0)
        spread = Zraw.var(1)
        for rep in vp.REPEATS:
            rng = np.random.default_rng([0, rep])
            pool = rng.choice(n, int(0.5 * n), replace=False)
            test = np.ones(n, bool)
            test[pool] = False
            pool_ids = y.index[pool]

            def scored(method, order, model=tp):
                for k in KS:
                    rows.append((scen, rep, k, method, vp.score(model.fit(y.loc[order[:k]]).predict(), yv, test)))

            if full and not dev:
                pilot = tp.suggest(max(KS), pool_ids, oracle=y)
                for top_n, mname in [(100, "eig"), (300, "eig300")]:
                    if mname == "eig300" and name not in EIG300:
                        continue
                    order, cover = eig_order(tp, y, pool_ids, max(KS), top_n=top_n)
                    scored(mname, order)
                    diag.append((scen, rep, 0, mname, "cover", cover[0]))
                    diag.append((scen, rep, max(KS), mname, "cover", min(cover)))
                P = tp._rows(pool_ids)
                w0, mu0 = softmax(tp.log_prior), tp.Z[P]
                static = ((mu0 - (mu0 @ w0)[:, None]) ** 2) @ w0
                scored("static", list(y.index[P[np.argsort(-static, kind="stable")[:max(KS)]]]))
                scored("disagree", list(y.index[pool[np.argsort(-spread[pool], kind="stable")[:max(KS)]]]))
                tc.log_prior = uniform_lp
                scored("uniform", tc.suggest(max(KS), pool_ids, oracle=y), tc)
                if scen in fam and scen != "all":
                    scored("fam_after", fam[scen].suggest(max(KS), pool_ids, oracle=y), fam[scen])
                if tp.anchor_index is not None:
                    rnd = np.random.default_rng([1, rep]).permutation(pool)[:max(KS)]
                    for pname, pos in [("random", rnd), ("pilot", tp._rows(pilot))]:
                        for k in vp.REG_KS:
                            off = calibrated_default(default, yv, pos[:k])
                            pred = off + vp.ridge(Zraw, yv - off, pos[:k])
                            rows.append((scen, rep, k, f"metaridge_{pname}", vp.score(pred, yv, test)))
            if full:
                for kap in KAPPAS:
                    lp = kap * r_cons
                    lp = lp - lp.max()
                    tc.log_prior = lp - np.log(np.exp(lp).sum())
                    order, _ = eig_order(tc, y, pool_ids, max(KS))
                    for k in KS:
                        fit = tc.fit(y.loc[order[:k]])
                        t = int(np.argmax(fit.log_posterior))
                        rows.append((scen, rep, k, f"coda_map@{kap}",
                                     vp.score(fit.intercept[t] + fit.slope[t] * tc.Z[:, t], yv, test)))
                        rows.append((scen, rep, k, f"coda_avg@{kap}", vp.score(fit.predict(), yv, test)))
                tc.log_prior = uniform_lp
            if dev:
                continue
            if not full:
                pilot = tp.suggest(max(KS), pool_ids, oracle=y)
            diag.append((scen, rep, 8, "pilot", "p_check", tp.signal_check(y.loc[pilot[:8]], n_perm=200, seed=0)))
            sig = test & (cls != 0)
            if sig.any():
                diag.append((scen, rep, 0, "default", "acc", float(np.mean(np.sign(default[sig]) == cls[sig]))))
                for k in (8, 16):
                    fit = tp.fit(y.loc[pilot[:k]])
                    for mname, pred in [("pilot", fit.predict()), ("pilot_no_offset", fit.predict_no_offset())]:
                        p = pred.to_numpy()
                        diag.append((scen, rep, k, mname, "acc", float(np.mean(np.sign(p[sig]) == cls[sig]))))
    return ([(name, element, unit) + r for r in rows], [(name, element, unit) + r for r in diag])


COLUMNS = vp.COLUMNS
DIAG = ["dataset", "element", "unit", "scenario", "repeat", "k", "method", "metric", "value"]


def part_path(name, element, kind="rho"):
    return os.path.join(OUT, "parts", name, f"{element}.{kind}.tsv.gz")


def job_saved(item, name):
    path = part_path(name, item[0])
    if os.path.exists(path):
        return None
    try:
        r, d = job(item, name)
    except Exception as e:  # noqa: BLE001  (reported by run)
        import traceback
        return f"{item[0]}: {e!r}\n{traceback.format_exc()}"
    os.makedirs(os.path.dirname(path), exist_ok=True)
    dp = part_path(name, item[0], "diag")
    pd.DataFrame(d, columns=DIAG).to_csv(dp + ".tmp", sep="\t", index=False, compression="gzip")
    os.replace(dp + ".tmp", dp)
    pd.DataFrame(r, columns=COLUMNS).to_csv(path + ".tmp", sep="\t", index=False, compression="gzip")
    os.replace(path + ".tmp", path)


def load_only(item, name):
    try:
        load(name, item[0])
    except Exception as e:  # noqa: BLE001
        return f"{item[0]}: {e!r}"


def run(a):
    items = elements(a.dataset)
    if a.only:
        items = [it for it in items if it[0] in a.only.split(",")]
    t0 = time.time()
    todo = [it for it in items if not os.path.exists(part_path(a.dataset, it[0]))]
    errors = []
    if a.dataset in DEV and todo:
        with Pool(min(a.load_jobs, len(todo))) as pool:
            errors += [e for e in pool.map(partial(load_only, name=a.dataset), todo, chunksize=1) if e]
    if todo:
        # largest elements first, so the slowest do not start last
        todo.sort(key=lambda it: -len(load(a.dataset, it[0])[1]) if a.dataset in DEV or os.path.exists(
            os.path.join(ROOT, "results", "v3_paper", "cache", a.dataset, f"{it[0]}.pkl")) else 0)
        with Pool(min(a.jobs, len(todo))) as pool:
            for e in pool.imap_unordered(partial(job_saved, name=a.dataset), todo, chunksize=1):
                if e:
                    errors.append(e)
                    print("FAILED", e, flush=True)
    missing = [it[0] for it in items if not os.path.exists(part_path(a.dataset, it[0]))]
    if missing:
        print(f"{a.dataset}: {len(missing)} of {len(items)} elements missing; errors: {errors[:2]}", flush=True)
        raise SystemExit(1)
    if a.only:
        print(f"{a.dataset}: {len(items)} elements done, {time.time() - t0:.0f}s", flush=True)
        return
    os.makedirs(os.path.join(OUT, "diag"), exist_ok=True)
    d = pd.concat([pd.read_csv(part_path(a.dataset, it[0]), sep="\t") for it in items], ignore_index=True)
    g = pd.concat([pd.read_csv(part_path(a.dataset, it[0], "diag"), sep="\t") for it in items], ignore_index=True)
    if len(d):
        d.to_csv(os.path.join(OUT, f"{a.dataset}.tsv.gz"), sep="\t", index=False)
    g.to_csv(os.path.join(OUT, "diag", f"{a.dataset}.tsv.gz"), sep="\t", index=False)
    print(f"{a.dataset}: {len(items)} elements, {len(d)} rows, {len(g)} diagnostics, {time.time() - t0:.0f}s",
          flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run"])
    ap.add_argument("dataset", choices=list(vp.DATASETS) + list(DEV))
    ap.add_argument("--jobs", type=int, default=24)
    ap.add_argument("--load-jobs", type=int, default=6)
    ap.add_argument("--only", default="", help="comma-separated elements (a timing check; no combined output)")
    run(ap.parse_args())
