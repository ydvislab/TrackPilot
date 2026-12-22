"""Time frozen Siraj selection methods on local AlphaGenome matrices, offline.

Run from repository root: python paper/benchmark_efficiency.py
Each (locus, method) gets a fresh, serial, single-BLAS-thread worker. No
upstream inference. Separate the one-time costs from the per-panel costs.
See paper/efficiency_table.py for validation, aggregation and a Markdown table.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
THREADS = ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS")
if __name__ == "__main__":
    for key in THREADS:
        os.environ[key] = "1"
sys.path.insert(0, str(ROOT / "pilot/scripts"))

import argparse
import gc
import hashlib
import json
import platform
import subprocess
import tempfile
import threading
import time
from contextlib import contextmanager

import numpy as np
import pandas as pd
import scipy

import v3_extra
import v3_paper as vp
from trackpilot import TrackPilot, match_tracks, read_predictions
from trackpilot.cli import posterior_table
from trackpilot.report import write_report

METHODS = ("oneround", "pilot", "eig", "eig300")
SCENARIOS = ("all", "hide_exact", "hide_matched")
SEED = 20261214
INTERVAL = 0.001


def rss_reader():
    """Read current process RSS, not the cumulative high-water mark."""
    if sys.platform == "win32":
        import ctypes as ct
        from ctypes import wintypes as wt

        class Counters(ct.Structure):
            _fields_ = [("cb", wt.DWORD), ("faults", wt.DWORD),
                        ("peak", ct.c_size_t), ("rss", ct.c_size_t),
                        ("other", ct.c_size_t * 6)]

        get = ct.WinDLL("psapi", use_last_error=True).GetProcessMemoryInfo
        get.argtypes = [wt.HANDLE, ct.POINTER(Counters), wt.DWORD]
        get.restype = wt.BOOL

        def rss():
            info = Counters()
            info.cb = ct.sizeof(info)
            if not get(wt.HANDLE(-1), ct.byref(info), info.cb):
                raise ct.WinError(ct.get_last_error())
            return info.rss
        return rss
    if sys.platform.startswith("linux"):
        page = os.sysconf("SC_PAGE_SIZE")
        return lambda: int(Path("/proc/self/statm").read_text().split()[1]) * page
    import psutil  # optional dependency on other platforms
    proc = psutil.Process()
    return lambda: proc.memory_info().rss


@contextmanager
def measure(row, stage, rss):
    """Include endpoints in RSS sampling. Do not time thread startup/join."""
    done = threading.Event()
    samples = [rss()]

    def sample():
        while not done.wait(INTERVAL):
            samples.append(rss())

    sampler = threading.Thread(target=sample, daemon=True)
    sampler.start()
    start = time.perf_counter_ns()
    try:
        yield
    finally:
        elapsed = (time.perf_counter_ns() - start) / 1e6
        samples.append(rss())
        done.set()
        sampler.join()
        row[stage + "_ms"] = elapsed
        row[stage + "_peak_mib"] = max(samples) / 2**20
        row[stage + "_start_mib"] = samples[0] / 2**20
        row[stage + "_samples"] = len(samples)


def split(index, rep):
    pool = np.random.default_rng([0, rep]).choice(len(index), len(index) // 2, replace=False)
    test = np.ones(len(index), dtype=bool)
    test[pool] = False
    return index[pool], test


def select(tp, y, pool, method, k):
    if method in ("eig", "eig300"):
        return v3_extra.eig_order(tp, y, pool, k, top_n=100 if method == "eig" else 300, grid=96)[0]
    if method not in ("pilot", "oneround"):
        raise ValueError(method)
    return tp.suggest(k, pool, oracle=y if method == "pilot" else None)


def prepare(X, meta, lab, scenario):
    """Same label order and biosample rules as tests/paper_data.py, one scenario only."""
    lab = lab[lab.key.isin(X.index)]
    matrix = X.loc[lab.key]
    y = pd.Series(lab.effect.to_numpy(float), index=matrix.index)
    if not y.index.is_unique or not np.isfinite(y).all():
        raise ValueError("Expected one finite assay readout per variant")
    matched = match_tracks(meta, lab.model_biosample_keywords.iloc[0].split(";"))
    related = match_tracks(meta, biosamples=lab.related_biosamples.iloc[0].split(";")) & ~matched
    if not (matched.any() and related.any()):
        raise ValueError("Siraj benchmark requires both matched and related tracks")
    anchor, exclude = {"all": (matched, None), "hide_exact": (related, matched),
                       "hide_matched": (None, matched | related)}[scenario]
    return TrackPilot(matrix, anchor, exclude, **vp.V3), y


def one_job(unit, method, k, repeats, tmp):
    rss = rss_reader()
    vpath, pdir, version, _, _ = vp.DATASETS["siraj"]
    v = vp.variants(vpath)
    labs = v[v.pred_element == unit]
    if labs.cell_type.nunique() != 2:
        raise ValueError(f"Missing Siraj assay for {unit}")
    src = ROOT / "pilot" / pdir / f"{unit}__{version}.tsv.gz"
    common = dict(unit=unit, method=method, k=k, rounds=1 if method == "oneround" else k,
                  input_bytes=src.stat().st_size)
    gc.collect()
    with measure(common, "read", rss):
        X, meta = read_predictions(src)
    common["input_tracks"] = X.shape[1]
    rows = []
    for cell, lab in labs.groupby("cell_type", sort=True):
        for scenario in SCENARIOS:
            setup = dict(common, cell=cell, scenario=scenario)
            gc.collect()
            with measure(setup, "prepare", rss):
                tp, y = prepare(X, meta, lab, scenario)
            setup.update(variants=len(y), tracks=len(tp.tracks))
            for rep in range(repeats):
                pool, test = split(y.index, rep)
                if len(pool) < k:
                    raise ValueError("Budget exceeds the measurement pool")
                row = dict(setup, repeat=rep, pool_size=len(pool),
                           pool_hash=hashlib.sha256("\n".join(pool).encode()).hexdigest()[:16])
                with measure(row, "select", rss):
                    panel = select(tp, y, pool, method, k)
                if len(set(panel)) != k or not set(panel).issubset(pool):
                    raise ValueError("Selection escaped the pool or duplicated a variant")
                measured = y.loc[panel]
                with measure(row, "predict", rss):
                    fit = tp.fit(measured)
                    pred = fit.predict()
                with measure(row, "report", rss):
                    post = posterior_table(tp, fit, meta)
                    out = pd.concat([pred, measured.rename("measured")], axis=1)
                    write_report(str(tmp / "report.html"), tp, fit, post, out)
                row["rho"] = vp.score(pred, y.to_numpy(), test)
                row["default"] = vp.score(tp.prior_prediction(), y.to_numpy(), test)
                rows.append(row)
                del fit, post, out, pred
            del tp, y
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "pilot/results/efficiency")
    p.add_argument("--loci", type=int, default=5)
    p.add_argument("--repeats", type=int, default=5)
    p.add_argument("-k", type=int, choices=vp.KS, default=8)
    p.add_argument("--worker", nargs=2, help=argparse.SUPPRESS)
    a = p.parse_args()
    if a.worker:
        unit, method = a.worker
        with tempfile.TemporaryDirectory(dir=a.out.parent) as tmp:
            df = one_job(unit, method, a.k, a.repeats, Path(tmp))
            df.to_csv(Path(tmp) / "part.tsv", index=False, sep="\t")
            os.replace(Path(tmp) / "part.tsv", a.out)
        return
    units = sorted(vp.test_units("siraj"))
    if not (1 <= a.loci <= len(units) and 1 <= a.repeats <= 20):
        p.error("Use 1 to 63 test loci and 1 to 20 repeats")
    rng = np.random.default_rng(SEED)
    chosen = rng.choice(units, a.loci, replace=False).tolist()
    jobs = [(u, str(m)) for u in chosen for m in rng.permutation(METHODS)]
    a.out.mkdir(parents=True, exist_ok=True)
    sources = [Path(__file__), Path(vp.__file__), Path(v3_extra.__file__),
               ROOT / "tests/paper_data.py", ROOT / "docs/internal/v3_split.tsv",
               *[ROOT / f"src/trackpilot/{n}.py" for n in ("core", "io", "cli", "report")]]
    cpu = platform.processor()
    if sys.platform == "win32":
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as key:
            cpu = winreg.QueryValueEx(key, "ProcessorNameString")[0]
    config = dict(loci=chosen, methods=METHODS, seed=SEED, k=a.k, repeats=a.repeats,
                  order=jobs, rss_interval_ms=INTERVAL * 1000, threads=1,
                  cpu=cpu, os=platform.platform(), python=platform.python_version(),
                  numpy=np.__version__, scipy=scipy.__version__, pandas=pd.__version__,
                  source_sha256={str(s.resolve().relative_to(ROOT).as_posix()):
                                 hashlib.sha256(s.read_bytes()).hexdigest() for s in sources})
    meta = a.out / "run.json"
    body = json.dumps(config, indent=2, ensure_ascii=False)
    if meta.exists() and meta.read_text(encoding="utf8") != body:
        p.error("Run configuration changed. Use a new --out directory.")
    meta.write_text(body, encoding="utf8")
    parts = []
    for i, (unit, method) in enumerate(jobs, 1):
        part = a.out / f"part_{i:03}.tsv"
        print(f"[{i}/{len(jobs)}] {unit} {method}", flush=True)
        if not part.exists():
            subprocess.run([sys.executable, str(Path(__file__).resolve()), "--worker", unit, method,
                            "-k", str(a.k), "--repeats", str(a.repeats), "--out", str(part)], check=True)
        parts.append(pd.read_csv(part, sep="\t"))
    pd.concat(parts, ignore_index=True).to_csv(a.out / "timings.tsv", index=False, sep="\t")
    print("Completed:", a.out)


if __name__ == "__main__":
    main()
