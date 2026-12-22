"""Efficiency of TrackPilot (docs/TrackPilot-TODO.md, item 07): what one region costs to run, stage by stage, next to
the accuracy already measured for the same panel rules. Post hoc and descriptive: nothing is re-scored for accuracy,
which is read from results/v3/summary.tsv (v3_paper.py and v3_extra.py, the same pools).

Inputs: the AlphaGenome 1 prediction tables and labels of the held-out units of v3_paper.py (Kircher, Siraj, neuron),
read only. Not timed, because they are not part of a TrackPilot run: the upstream model inference that wrote the
prediction tables (AlphaGenome scoring: docs/internal/ag2_speed.txt), network time, and any language service.

Part 1, algorithm: one process, BLAS threads fixed (--threads, default 1), time.perf_counter; with --cpu the process
and every command of part 3 run on one logical CPU (on a hybrid CPU, an unpinned long run drifted to the efficiency
cores and took about 1.8 times as long as the short commands, which start on performance cores). Per element, pool split
r (the pools of v3_paper.py: a random half of the labelled variants, seed [0, r]) and scenario (all / hide_exact /
hide_matched, as in paper_data.scenarios):
  read      pandas.read_csv of the whole prediction table
  pivot     long table to variants x tracks (trackpilot.io.read_predictions), anchor and related tracks
            (match_tracks), rows of the labelled variants (as in paper_data.load)
  setup     TrackPilot(...): usable-track filter, track families, asinh transform, residual components
  select    the panel up to k = 16, timed at every choice: each rule is greedy, so the time at the k-th choice is
            the time of a k-variant panel (the time stamp is taken when the rule's posterior update after that
            choice returns; the rule's code is unchanged)
              disc_oneshot   tp.suggest(k, pool)                          the tool's default: whole panel in one round
              disc_seq       tp.suggest(k, pool, oracle=y)                the same criterion, one variant per round
              eig100_seq     v3_extra.eig_order(top_n=100, grid=96)       expected information gain, sequential
              eig300_seq     the same over 300 hypotheses (Siraj and Kircher, as in v3_extra.py)
  fit       at k = 2, 4, 8, 16 on the default panel: the fit and every column of `trackpilot predict`, the posterior
            table and the summary (the cost does not depend on which rule chose the k variants)
  check     the applicability check of `trackpilot predict` (200 permutations)
  report    the files of `trackpilot predict`: predictions TSV, posterior TSV and HTML report
Part 2, memory: the stages once more per element (pool 0, scenario all, k = 8) under tracemalloc; per stage the peak
  of the traced Python and NumPy allocations held at that point. Not traced: C buffers of the CSV parser and the
  Arrow memory of text columns (pandas >= 3 with pyarrow), so the peaks of read and pivot are far below the real
  ones; the real memory is the peak RSS of the whole commands (part 3).
Part 3, user waiting time: whole commands in fresh processes (`python -c` running trackpilot.cli as __main__, the
  code of `python -m trackpilot.cli`), wall clock and the process's peak working set (peak RSS), on a few elements
  per dataset (smallest, middle and largest prediction file among the timed ones, and IRF4, the README's example)
  and on examples/: `--version` (start-up and imports only), `suggest -k 8` (one round) and `predict` with
  --posterior and --report, each repeated; and once the sequential loop of `suggest -k 1 --measured`, k = 8 calls,
  whose panel is checked against disc_seq (and the one-round panel against disc_oneshot) on the same file.

usage (from the repository root):
  python pilot/scripts/benchmark.py run --data /path/to/pilot [--cpu 2] [--repeats 3] [--max-elements 17]
                                        [--out results/benchmark]
  python pilot/scripts/benchmark.py table [--out results/benchmark]     rebuild the tables from the records alone
Outputs, in --out: records.tsv.gz (one row per measurement), run_info.json (hardware, versions, settings, background
load), and from these two and results/v3/summary.tsv: accuracy_cost.tsv (one row per dataset, scenario, panel rule
and k), stages.tsv and commands.tsv (the stage and command breakdowns). Notes: docs/internal/benchmark_zh.md.
"""
import os
import sys


def _threads():
    for i, a in enumerate(sys.argv):
        if a == "--threads" and i + 1 < len(sys.argv):
            return sys.argv[i + 1]
        if a.startswith("--threads="):
            return a.split("=", 1)[1]
    return "1"


THREAD_VARS = ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]
THREADS = _threads()
for _v in THREAD_VARS:            # before NumPy is imported, here and in every command of part 3
    os.environ[_v] = THREADS

import argparse  # noqa: E402
import ctypes  # noqa: E402
import gc  # noqa: E402
import json  # noqa: E402
import platform  # noqa: E402
import re  # noqa: E402
import shutil  # noqa: E402
import subprocess  # noqa: E402
import tempfile  # noqa: E402
import time  # noqa: E402
import tracemalloc  # noqa: E402
from contextlib import contextmanager  # noqa: E402
from datetime import datetime  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SRC = os.path.join(REPO, "src")
sys.path[:0] = [SRC, os.path.join(REPO, "tests"), HERE]
import paper_data  # noqa: E402
import trackpilot  # noqa: E402
import v3_extra  # noqa: E402
import v3_paper as vp  # noqa: E402
from trackpilot import TrackPilot, match_tracks, read_predictions  # noqa: E402
from trackpilot.cli import posterior_table, summary  # noqa: E402
from trackpilot.core import SIGNAL_P, V3  # noqa: E402
from trackpilot.io import split_list  # noqa: E402
from trackpilot.report import write_report  # noqa: E402

DATASETS = ["kircher", "siraj", "neuron"]   # AlphaGenome 1 test sets with one-round, sequential and EIG accuracy
KMAX = 16
TIME_KS = [2, 4, 8, 16]     # budgets of the table (k = 8 is the default)
K_CLI = 8                   # the default panel size of `trackpilot suggest`
N_PERM = 200                # permutations of the applicability check in `trackpilot predict`
EIG_GRID = 96
README_ELEMENT = ("kircher", "IRF4")   # README: "about 5 s for a 1,353-variant element with 1,018 tracks"
# panel rules: selection, criterion, EIG candidate cut-off (hypotheses kept), method name in results/v3/summary.tsv
METHODS = {
    "disc_oneshot": ("one-shot", "disagreement", "", "oneround"),
    "disc_seq": ("sequential", "disagreement", "", "pilot"),
    "eig100_seq": ("sequential", "expected information gain", "100", "eig"),
    "eig300_seq": ("sequential", "expected information gain", "300", "eig300"),
}
ACCURACY = os.path.join(REPO, "results", "v3", "summary.tsv")
RECORD_COLS = ["part", "dataset", "element", "unit", "repeat", "scenario", "method", "stage", "k", "metric", "value",
               "n_variants", "n_tracks", "n_hypotheses", "n_pool", "file_mb"]
clock = time.perf_counter

# part 3: one command in a fresh process; the process's peak working set (peak RSS) is printed on exit
CHILD = r'''
import os, runpy, sys
sys.argv = ["trackpilot"] + sys.argv[1:]
try:
    runpy.run_module("trackpilot.cli", run_name="__main__", alter_sys=True)
finally:
    if os.name == "nt":
        import ctypes
        from ctypes import wintypes
        class PMC(ctypes.Structure):
            _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + [(n, ctypes.c_size_t) for n in (
                "PeakWorkingSetSize", "WorkingSetSize", "QuotaPeakPagedPoolUsage", "QuotaPagedPoolUsage",
                "QuotaPeakNonPagedPoolUsage", "QuotaNonPagedPoolUsage", "PagefileUsage", "PeakPagefileUsage")]
        k32, psapi = ctypes.WinDLL("kernel32"), ctypes.WinDLL("psapi")
        k32.GetCurrentProcess.restype = wintypes.HANDLE
        psapi.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(PMC), wintypes.DWORD]
        c = PMC()
        c.cb = ctypes.sizeof(PMC)
        psapi.GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(c), c.cb)
        peak = c.PeakWorkingSetSize
    else:
        import resource
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    sys.stderr.write(f"\nBENCH_PEAK_BYTES={peak}\n")
'''


# ---- machine ------------------------------------------------------------------------------------------------------
def cpu_times():
    """(idle, total) CPU time of the whole machine, for the background load over a part of the run."""
    if os.name == "nt":
        from ctypes import wintypes
        idle, kern, user = wintypes.FILETIME(), wintypes.FILETIME(), wintypes.FILETIME()
        ctypes.WinDLL("kernel32").GetSystemTimes(ctypes.byref(idle), ctypes.byref(kern), ctypes.byref(user))
        val = lambda t: (t.dwHighDateTime << 32) | t.dwLowDateTime   # noqa: E731
        return val(idle), val(kern) + val(user)      # kernel time includes idle time
    try:
        with open("/proc/stat") as f:
            v = [int(x) for x in f.readline().split()[1:]]
        return v[3] + v[4], sum(v)
    except OSError:
        return None


def efficiency_classes():
    """Windows: the efficiency class of each logical CPU (higher is the faster core type; on Intel hybrid CPUs the
    performance cores are 1 and the efficiency cores 0), from GetSystemCpuSetInformation; None elsewhere."""
    if os.name != "nt":
        return None
    try:
        k32, n = ctypes.WinDLL("kernel32"), ctypes.c_ulong(0)
        k32.GetSystemCpuSetInformation(None, 0, ctypes.byref(n), None, 0)
        buf = (ctypes.c_ubyte * n.value)()
        if not k32.GetSystemCpuSetInformation(buf, n, ctypes.byref(n), None, 0):
            return None
        raw, out, off = bytes(buf), {}, 0
        while off < n.value:                 # SYSTEM_CPU_SET_INFORMATION: Size, Type, Id, Group, LogicalProcessorIndex,
            size = int.from_bytes(raw[off:off + 4], "little")     # CoreIndex, LastLevelCacheIndex, NumaNodeIndex,
            out[raw[off + 14]] = raw[off + 18]                     # EfficiencyClass (byte offsets 14 and 18)
            off += size
        return out
    except (OSError, AttributeError):
        return None


def pin(cpu):
    """Run this process, and the commands it starts (they inherit it), on one logical CPU."""
    if os.name == "nt":
        from ctypes import wintypes
        k32 = ctypes.WinDLL("kernel32")
        k32.GetCurrentProcess.restype = wintypes.HANDLE
        k32.SetProcessAffinityMask.argtypes = [wintypes.HANDLE, ctypes.c_size_t]
        if not k32.SetProcessAffinityMask(k32.GetCurrentProcess(), 1 << cpu):
            raise OSError(f"cannot pin to logical CPU {cpu}")
    else:
        os.sched_setaffinity(0, {cpu})


def busy_share(a, b):
    if a is None or b is None or b[1] == a[1]:
        return None
    return round(1 - (b[0] - a[0]) / (b[1] - a[1]), 4)


def hardware():
    cpu, ram = platform.processor(), None
    if os.name == "nt":
        import winreg
        try:
            with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as k:
                cpu = winreg.QueryValueEx(k, "ProcessorNameString")[0].strip()
        except OSError:
            pass

        class MS(ctypes.Structure):
            _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong)] + [
                (n, ctypes.c_ulonglong) for n in ("ullTotalPhys", "ullAvailPhys", "ullTotalPageFile",
                                                 "ullAvailPageFile", "ullTotalVirtual", "ullAvailVirtual",
                                                 "ullAvailExtendedVirtual")]
        m = MS()
        m.dwLength = ctypes.sizeof(MS)
        if ctypes.WinDLL("kernel32").GlobalMemoryStatusEx(ctypes.byref(m)):
            ram = m.ullTotalPhys
    else:
        try:
            with open("/proc/cpuinfo") as f:
                cpu = next((ln.split(":", 1)[1].strip() for ln in f if ln.startswith("model name")), cpu)
            ram = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
        except (OSError, ValueError):
            pass
    blas = ""
    try:
        b = np.show_config(mode="dicts")["Build Dependencies"]["blas"]
        blas = f"{b.get('name', '')} {b.get('version', '')}".strip()
    except Exception:  # noqa: BLE001
        pass
    import scipy
    return dict(cpu=cpu, logical_cpus=os.cpu_count(), ram_gb=round(ram / 2**30, 1) if ram else None,
                os=platform.platform(), python=platform.python_version(), numpy=np.__version__,
                pandas=pd.__version__, scipy=scipy.__version__, blas=blas)


def git_state():
    try:
        head = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO, capture_output=True, text=True,
                              check=True).stdout.strip()
        dirty = subprocess.run(["git", "status", "--porcelain", "--", "src", "pilot/scripts"], cwd=REPO,
                               capture_output=True, text=True, check=True).stdout.strip()
        return head, bool(dirty)
    except (OSError, subprocess.CalledProcessError):
        return "", None


# ---- inputs -------------------------------------------------------------------------------------------------------
def element_input(name, element):
    vpath, pdir, version, _, _ = vp.DATASETS[name]
    v = paper_data.variants(vpath)
    lab = v[v.element == element]
    path = os.path.join(paper_data.ROOT, pdir, f"{lab.pred_element.iloc[0]}__{version}.tsv.gz")
    return lab, path


def pick_elements(name, max_elements):
    """The held-out elements of v3_paper.py; above max_elements, evenly spaced ones in order of file size."""
    items = vp.elements(name)
    if not max_elements or len(items) <= max_elements:
        return items
    size = [os.path.getsize(element_input(name, e)[1]) for e, _ in items]
    order = sorted(range(len(items)), key=lambda i: (size[i], items[i][0]))
    pick = sorted(set(np.linspace(0, len(items) - 1, max_elements).round().astype(int)))
    return [items[order[i]] for i in pick]


def scenario_models(X, matched, related):
    """paper_data.scenarios, one constructor at a time so that each is timed."""
    out = [("all", lambda: TrackPilot(X, matched if matched.any() else None, **V3))]
    if matched.any():
        out.append(("hide_matched", lambda: TrackPilot(X, None, matched | related, **V3)))
    if matched.any() and related.any():
        out.append(("hide_exact", lambda: TrackPilot(X, related, matched, **V3)))
    return out


def rules(name):
    r = {"disc_oneshot": lambda tp, pool, y: (tp.suggest(KMAX, pool), None),
         "disc_seq": lambda tp, pool, y: (tp.suggest(KMAX, pool, oracle=y), None),
         "eig100_seq": lambda tp, pool, y: v3_extra.eig_order(tp, y, pool, KMAX, top_n=100, grid=EIG_GRID)}
    if name in v3_extra.EIG300:
        r["eig300_seq"] = lambda tp, pool, y: v3_extra.eig_order(tp, y, pool, KMAX, top_n=300, grid=EIG_GRID)
    return r


def timed_rule(tp, rule, pool, y):
    """Run a panel rule; the times since its start at which each choice was made (see the module docstring)."""
    marks, orig = [], tp._posterior

    def posterior(*a, **kw):
        r = orig(*a, **kw)
        marks.append(clock())
        return r

    tp._posterior = posterior
    try:
        t0 = clock()
        panel, cover = rule(tp, pool, y)
    finally:
        del tp._posterior
    if len(marks) != len(panel):
        raise RuntimeError(f"{len(marks)} posterior updates for {len(panel)} choices")
    return panel, [m - t0 for m in marks], cover


# ---- part 1 and 2: stages in one process --------------------------------------------------------------------------
class Stages:
    """Times (or, with trace=True, the traced memory peak of) each stage, as records."""

    def __init__(self, rows, trace=False, **ids):
        self.rows, self.trace, self.ids = rows, trace, ids

    def add(self, **kw):
        r = {**self.ids, **kw}
        self.rows.append({c: r.get(c, "") for c in RECORD_COLS})

    @contextmanager
    def __call__(self, stage, **kw):
        if self.trace:
            tracemalloc.reset_peak()
        t = clock()
        yield
        dt = clock() - t
        if self.trace:
            self.add(stage=stage, metric="traced_peak_mb", value=tracemalloc.get_traced_memory()[1] / 2**20, **kw)
        else:
            self.add(stage=stage, metric="seconds", value=dt, **kw)


def predict_stages(st, tp, meta, y, work, **kw):
    """`trackpilot predict` on the labels y, in three timed parts (fit, check, report)."""
    with st("fit", **kw):
        fit = tp.fit(y)
        pred, prior = fit.predict(), tp.prior_prediction()
        cols = [fit.predict_no_offset(), fit.predict_map(), prior, y.rename("measured")]
        post = posterior_table(tp, fit, meta)
        summary(tp, fit, post)
    with st("check", **kw):
        p = tp.signal_check(y, n_perm=N_PERM)
    with st("report", **kw):
        fallback = p > SIGNAL_P
        checked = (prior if fallback else pred).rename("prediction_checked")
        out = pd.concat([pred, checked] + cols, axis=1)
        out["checked_source"] = "default_ranking_score" if fallback else "posterior_average"
        out.index.name = "variant_id"
        out.to_csv(os.path.join(work, "predictions.tsv"), sep="\t", float_format="%.6g")
        post.to_csv(os.path.join(work, "tracks.tsv"), sep="\t", index=False, float_format="%.6g")
        write_report(os.path.join(work, "report.html"), tp, fit, post, out)


def element_run(name, element, unit, rep, work, rows, trace=False):
    """Every stage for one element and pool split (trace: memory pass, scenario all, k = 8 only)."""
    lab, path = element_input(name, element)
    st = Stages(rows, trace, part="memory" if trace else "algorithm", dataset=name, element=element, unit=unit,
                repeat=rep, file_mb=round(os.path.getsize(path) / 2**20, 2))
    with st("read"):
        df = pd.read_csv(path, sep="\t", low_memory=False)
    with st("pivot"):
        X, meta = read_predictions(df)
        lab = lab[lab.key.isin(X.index)]
        X = X.loc[lab.key]
        matched = match_tracks(meta, [k for k in lab.model_biosample_keywords.iloc[0].split(";") if k])
        rel = lab.related_biosamples.iloc[0] if "related_biosamples" in lab else ""
        related = match_tracks(meta, biosamples=[k for k in str(rel).split(";") if k]) & ~matched
        y = pd.Series(lab.effect.to_numpy(float), index=X.index)
    del df
    n = len(y)
    pool = np.random.default_rng([0, rep]).choice(n, int(0.5 * n), replace=False)
    pool_ids = y.index[pool]
    st.ids.update(n_variants=n, n_pool=len(pool))
    for scen, make in scenario_models(X, matched, related)[:1 if trace else None]:
        with st("setup", scenario=scen):
            tp = make()
        st.ids.update(n_tracks=len(tp.tracks), n_hypotheses=len(tp.hypotheses))
        default = None
        for method, rule in rules(name).items():
            if trace:
                with st("select", scenario=scen, method=method, k=KMAX):
                    panel, _ = rule(tp, pool_ids, y)
            else:
                panel, marks, cover = timed_rule(tp, rule, pool_ids, y)
                for k, t in enumerate(marks, 1):
                    st.add(stage="select", scenario=scen, method=method, k=k, metric="seconds", value=t)
                if cover:
                    st.add(stage="select", scenario=scen, method=method, k=1, metric="cover_first", value=cover[0])
            if method == "disc_oneshot":
                default = panel
        for k in ([K_CLI] if trace else TIME_KS):
            predict_stages(st, tp, meta, y.loc[default[:k]], work, scenario=scen, method="disc_oneshot", k=k)
        del st.ids["n_tracks"], st.ids["n_hypotheses"]


def part_inproc(elements, repeats, work, rows):
    first = True
    for name, items in elements.items():
        for element, unit in items:
            t0 = clock()
            if first:                                # warm-up (imports, caches), not recorded
                element_run(name, element, unit, 0, work, [])
                first = False
            for rep in range(repeats):
                gc.collect()
                element_run(name, element, unit, rep, work, rows)
            gc.collect()
            tracemalloc.start()
            try:
                element_run(name, element, unit, 0, work, rows, trace=True)
            finally:
                tracemalloc.stop()
            print(f"  {name} {element}: {clock() - t0:.1f}s", flush=True)


# ---- part 3: whole commands ---------------------------------------------------------------------------------------
def child_env():
    env = dict(os.environ)
    env.pop("ALPHAGENOME_API_KEY", None)               # not needed by suggest / predict
    env["PYTHONPATH"] = SRC + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    for v in THREAD_VARS:
        env[v] = THREADS
    return env


def command(args, env):
    t = clock()
    r = subprocess.run([sys.executable, "-c", CHILD, *args], env=env, capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    wall = clock() - t
    m = re.search(r"BENCH_PEAK_BYTES=(\d+)", r.stderr)
    if r.returncode != 0 or not m:
        raise RuntimeError(f"command failed ({r.returncode}): trackpilot {' '.join(args)}\n{r.stderr[-2000:]}")
    return wall, int(m.group(1)) / 2**20


def write_labels(y, path):
    y.rename("effect").rename_axis("variant_id").to_frame().to_csv(path, sep="\t")


def cli_element(name, element, unit, path, lab, work, env, repeats, rows):
    """suggest and predict at k = 8, repeated; the sequential loop once; panels checked against the package."""
    head = pd.read_csv(path, sep="\t", usecols=["variant_id"]).variant_id.unique()
    if lab is None:                                  # examples/: all measured variants, no anchor, no pool
        keywords, y = "", pd.read_csv(os.path.join(REPO, "examples", "example_measurements.tsv"), sep="\t")
        y = y.set_index("variant_id").effect.astype(float)
        pool_ids = None
    else:
        keywords = lab.model_biosample_keywords.iloc[0]
        lab = lab[lab.key.isin(set(head))]
        y = pd.Series(lab.effect.to_numpy(float), index=lab.key.to_numpy())
        pool_ids = y.index[np.random.default_rng([0, 0]).choice(len(y), int(0.5 * len(y)), replace=False)]
    d = os.path.join(work, "cli")
    os.makedirs(d, exist_ok=True)
    f = {x: os.path.join(d, x) for x in ["pool.txt", "panel.tsv", "measured.tsv", "pred.tsv", "post.tsv",
                                         "report.html", "step.tsv", "seq.tsv"]}
    common = ["--anchor", keywords] if keywords else []
    if pool_ids is not None:
        pd.Series(pool_ids).to_csv(f["pool.txt"], index=False, header=False)
        common += ["--pool", f["pool.txt"]]
    ids = dict(part="cli", dataset=name, element=element, unit=unit, scenario="all",
               file_mb=round(os.path.getsize(path) / 2**20, 2), n_variants=len(head),
               n_pool=len(pool_ids) if pool_ids is not None else len(head))

    def add(**kw):
        r = {**ids, **kw}
        rows.append({c: r.get(c, "") for c in RECORD_COLS})

    panel = None
    for rep in range(repeats):
        wall, peak = command(["suggest", path, "-k", str(K_CLI), *common, "-o", f["panel.tsv"]], env)
        add(repeat=rep, method="disc_oneshot", stage="suggest", k=K_CLI, metric="seconds", value=wall)
        add(repeat=rep, method="disc_oneshot", stage="suggest", k=K_CLI, metric="peak_mb", value=peak)
        panel = pd.read_csv(f["panel.tsv"], sep="\t").variant_id.astype(str).tolist()
        write_labels(y.loc[panel], f["measured.tsv"])
        wall, peak = command(["predict", path, f["measured.tsv"], *(common[:2] if keywords else []), "-o", f["pred.tsv"],
                              "--posterior", f["post.tsv"], "--report", f["report.html"]], env)
        add(repeat=rep, method="disc_oneshot", stage="predict", k=K_CLI, metric="seconds", value=wall)
        add(repeat=rep, method="disc_oneshot", stage="predict", k=K_CLI, metric="peak_mb", value=peak)
    seq = []
    for step in range(1, K_CLI + 1):
        meas = ["--measured", f["seq.tsv"]] if seq else []
        wall, peak = command(["suggest", path, "-k", "1", *common, *meas, "-o", f["step.tsv"]], env)
        add(repeat=0, method="disc_seq", stage="suggest_step", k=step, metric="seconds", value=wall)
        add(repeat=0, method="disc_seq", stage="suggest_step", k=step, metric="peak_mb", value=peak)
        seq += pd.read_csv(f["step.tsv"], sep="\t").variant_id.astype(str).tolist()
        write_labels(y.loc[seq], f["seq.tsv"])
    # the same panels from the package on the same file (untimed)
    X, meta = read_predictions(path)
    anchor = match_tracks(meta, split_list(keywords))
    tp = TrackPilot(X, anchor if anchor.any() else None)
    add(repeat=0, method="disc_oneshot", stage="panel_check", k=K_CLI, metric="same_panel",
        value=int(panel == tp.suggest(K_CLI, pool_ids)))
    add(repeat=0, method="disc_seq", stage="panel_check", k=K_CLI, metric="same_panel",
        value=int(seq == tp.suggest(K_CLI, pool_ids, oracle=y)))
    shutil.rmtree(d, ignore_errors=True)


def part_cli(elements, repeats, work, rows):
    env = child_env()
    which = subprocess.run([sys.executable, "-c", "import trackpilot; print(trackpilot.__file__)"], env=env,
                           capture_output=True, text=True, check=True).stdout.strip()
    for rep in range(repeats):
        wall, peak = command(["--version"], env)
        for metric, value in [("seconds", wall), ("peak_mb", peak)]:
            rows.append({c: dict(part="cli", dataset="none", stage="version", repeat=rep, metric=metric,
                                 value=value).get(c, "") for c in RECORD_COLS})
    picks = [("example", "example", "example", os.path.join(REPO, "examples", "example_predictions.tsv.gz"), None)]
    for name, items in elements.items():
        sized = sorted(items, key=lambda it: (os.path.getsize(element_input(name, it[0])[1]), it[0]))
        chosen = [sized[i] for i in sorted({0, len(sized) // 2, len(sized) - 1})]
        if name == README_ELEMENT[0] and README_ELEMENT[1] in dict(items):
            chosen.append((README_ELEMENT[1], dict(items)[README_ELEMENT[1]]))
        for element, unit in dict.fromkeys(chosen):
            lab, path = element_input(name, element)
            picks.append((name, element, unit, path, lab))
    for name, element, unit, path, lab in picks:
        t0 = clock()
        cli_element(name, element, unit, path, lab, work, env, repeats, rows)
        print(f"  cli {name} {element}: {clock() - t0:.1f}s", flush=True)
    return which


# ---- run ----------------------------------------------------------------------------------------------------------
def run(a):
    if not os.path.isdir(a.data):
        raise SystemExit(f"--data {a.data}: not a directory (the local pilot/ with data/ and predictions/)")
    paper_data.ROOT = a.data                    # read only: element lists, labels and prediction tables
    if a.cpu is not None:
        pin(a.cpu)
    datasets = [d for d in a.datasets.split(",") if d]
    if trackpilot.__file__ is None or not os.path.abspath(trackpilot.__file__).startswith(SRC):
        raise SystemExit(f"trackpilot imported from {trackpilot.__file__}, not from {SRC}")
    elements = {d: pick_elements(d, a.max_elements) for d in datasets}
    os.makedirs(a.out, exist_ok=True)
    work = tempfile.mkdtemp(prefix="trackpilot_benchmark_")
    rows, info = [], dict(started=datetime.now().astimezone().isoformat(timespec="seconds"))
    head, dirty = git_state()
    eff = efficiency_classes()
    hw = hardware()
    if eff:
        hw["logical_cpus_by_efficiency_class"] = {str(c): sum(v == c for v in eff.values())
                                                  for c in sorted(set(eff.values()))}
    info.update(hardware=hw, cpu=dict(pinned_logical_cpu=a.cpu,
                                      efficiency_class=eff.get(a.cpu) if eff and a.cpu is not None else None),
                trackpilot=dict(version=trackpilot.__version__, git_head=head,
                                                     uncommitted_changes_in_src_or_scripts=dirty),
                settings=dict(threads=THREADS, thread_variables=THREAD_VARS, repeats=a.repeats, kmax=KMAX,
                              time_ks=TIME_KS, k_cli=K_CLI, check_permutations=N_PERM, eig_top_n=[100, 300],
                              eig_grid=EIG_GRID, eig300_datasets=sorted(v3_extra.EIG300), max_elements=a.max_elements,
                              pools="random half of the labelled variants, seed [0, repeat] (v3_paper.py)",
                              elements={d: [e for e, _ in items] for d, items in elements.items()}),
                note=a.note)
    try:
        c0, t0 = cpu_times(), clock()
        if not a.skip_inproc:
            print("part 1-2: stages in one process", flush=True)
            part_inproc(elements, a.repeats, work, rows)
        c1, t1 = cpu_times(), clock()
        which = ""
        if not a.skip_cli:
            print("part 3: whole commands", flush=True)
            which = part_cli(elements, a.repeats, work, rows)
        c2, t2 = cpu_times(), clock()
    finally:
        shutil.rmtree(work, ignore_errors=True)
    info["trackpilot"]["commands_import"] = ("src/trackpilot of this checkout" if which.startswith(SRC) else
                                             "not this checkout" if which else "")
    info["machine_busy_share"] = dict(stages=busy_share(c0, c1), commands=busy_share(c1, c2),
                                      one_busy_thread=round(1 / (os.cpu_count() or 1), 4))
    info["wall_seconds"] = dict(stages=round(t1 - t0, 1), commands=round(t2 - t1, 1))
    pd.DataFrame(rows, columns=RECORD_COLS).to_csv(os.path.join(a.out, "records.tsv.gz"), sep="\t", index=False,
                                                   float_format="%.6g")
    with open(os.path.join(a.out, "run_info.json"), "w", encoding="utf-8") as f:
        json.dump(info, f, indent=1, ensure_ascii=False)
    print(f"wrote {len(rows)} records to {a.out}", flush=True)
    table(a)


# ---- tables from the records --------------------------------------------------------------------------------------
def q(x, p):
    return float(np.quantile(x, p)) if len(x) else np.nan


def table(a):
    text = ["part", "dataset", "element", "unit", "scenario", "method", "stage", "metric"]
    r = pd.read_csv(os.path.join(a.out, "records.tsv.gz"), sep="\t", dtype={c: str for c in text})
    r[text] = r[text].fillna("")
    alg = r[(r.part == "algorithm") & (r.metric == "seconds")]
    run_key = ["dataset", "element", "repeat", "scenario"]
    once = alg[alg.stage.isin(["read", "pivot"])].pivot_table(index=["dataset", "element", "repeat"],
                                                              columns="stage", values="value")
    setup = alg[alg.stage == "setup"].set_index(run_key).value.rename("setup")
    sel = alg[alg.stage == "select"].set_index(run_key + ["method", "k"]).value.rename("select")
    pk = alg[alg.stage.isin(["fit", "check", "report"])].pivot_table(index=run_key + ["k"], columns="stage",
                                                                    values="value")
    # (columns by name: DataFrame.select and DataFrame.pivot are methods)
    t = sel.reset_index()
    t = t[t["k"].isin(TIME_KS)]
    t = t.join(setup, on=run_key).join(pk, on=run_key + ["k"]).join(once, on=["dataset", "element", "repeat"])
    base = t[t["method"] == "disc_oneshot"].set_index(run_key + ["k"])["select"].rename("select_disc")
    t = t.join(base, on=run_key + ["k"])
    t["ratio"] = t["select"] / t["select_disc"]
    t["algorithm"] = t["select"] + t["fit"] + t["check"]
    t["io"] = t["read"] + t["pivot"] + t["report"]
    t["inproc_total"] = t["io"] + t["setup"] + t["algorithm"]
    size = (alg[alg.stage == "select"].drop_duplicates(run_key).groupby(["dataset", "scenario"])
            [["n_variants", "n_tracks"]].median())
    # spread over the repeats of one element: (max - min) / median of the selection time, then the median over elements
    rng_rel = (t.groupby(["dataset", "scenario", "method", "k", "element"])["select"]
               .agg(lambda x: (x.max() - x.min()) / x.median() if len(x) > 1 else np.nan)
               .groupby(["dataset", "scenario", "method", "k"]).median())
    cover = (r[(r.part == "algorithm") & (r.metric == "cover_first")]
             .groupby(["dataset", "scenario", "method"]).value.median())

    cli = r[r.part == "cli"]
    wall = cli[cli.metric == "seconds"]
    one = wall[wall.stage.isin(["suggest", "predict"])].pivot_table(index=["dataset", "element", "repeat"],
                                                                     columns="stage", values="value")
    one_wait = (one.suggest + one.predict).rename("wait").reset_index()
    pred_med = one.predict.groupby(["dataset", "element"]).median()
    seq = wall[wall.stage == "suggest_step"].groupby(["dataset", "element"]).value.sum()
    seq_wait = (seq + pred_med.reindex(seq.index)).rename("wait").reset_index()
    peak = cli[cli.metric == "peak_mb"]

    acc = pd.read_csv(ACCURACY, sep="\t")
    rows = []
    for (ds, scen, method, k), g in t.groupby(["dataset", "scenario", "method", "k"]):
        selection, criterion, cut, acc_name = METHODS[method]
        ar = acc[(acc.dataset == ds) & (acc.scenario == scen) & (acc.method == acc_name) & (acc.k == k)]
        ar = ar.iloc[0] if len(ar) else None
        row = dict(dataset=ds, scenario=scen, method=method, selection=selection, criterion=criterion,
                   eig_candidates=cut, eig_mass_kept_first=cover.get((ds, scen, method), np.nan),
                   k=int(k), measurements=int(k),
                   feedback_rounds=1 if selection == "one-shot" else int(k),
                   commands=2 if selection == "one-shot" else int(k) + 1,
                   units=ar.units if ar is not None else np.nan, rho=ar.rho if ar is not None else np.nan,
                   gain_vs_default=ar.vs_default if ar is not None else np.nan,
                   gain_lo=ar.vs_default_lo if ar is not None else np.nan,
                   gain_hi=ar.vs_default_hi if ar is not None else np.nan,
                   drops_gt_005=ar.harm005 if ar is not None else np.nan,
                   drop_rate=ar.harm005 / ar.units if ar is not None else np.nan,
                   timing_runs=len(g), timing_elements=g.element.nunique(),
                   variants_median=size.loc[(ds, scen), "n_variants"], tracks_median=size.loc[(ds, scen), "n_tracks"],
                   select_ms_median=1e3 * g["select"].median(), select_ms_p25=1e3 * q(g["select"], 0.25),
                   select_ms_p75=1e3 * q(g["select"], 0.75),
                   select_repeat_range_rel=rng_rel.get((ds, scen, method, k), np.nan),
                   select_vs_disc_oneshot=g["ratio"].median(),
                   algorithm_ms_median=1e3 * g["algorithm"].median(),
                   algorithm_ms_p25=1e3 * q(g["algorithm"], 0.25), algorithm_ms_p75=1e3 * q(g["algorithm"], 0.75),
                   setup_ms_median=1e3 * g["setup"].median(), io_ms_median=1e3 * g["io"].median(),
                   inproc_total_ms_median=1e3 * g["inproc_total"].median())
        w = None
        if scen == "all" and k == K_CLI and method in ("disc_oneshot", "disc_seq"):
            w = (one_wait if method == "disc_oneshot" else seq_wait)
            w = w[w.dataset == ds].wait
        row.update(wait_s_median=w.median() if w is not None and len(w) else np.nan,
                   wait_s_p25=q(w, 0.25) if w is not None else np.nan,
                   wait_s_p75=q(w, 0.75) if w is not None else np.nan,
                   wait_runs=len(w) if w is not None else 0,
                   command_peak_mb_max=peak[peak.dataset == ds].value.max() if w is not None and len(w) else np.nan)
        rows.append(row)
    order = {m: i for i, m in enumerate(METHODS)}
    out = pd.DataFrame(rows)
    out = out.sort_values(["dataset", "scenario", "k", "method"], key=lambda s: s.map(order) if s.name == "method"
                          else s).reset_index(drop=True)
    out.to_csv(os.path.join(a.out, "accuracy_cost.tsv"), sep="\t", index=False, float_format="%.4g")

    # stage breakdown at the default budget (scenario all), with the traced memory peak
    mem = r[(r.part == "memory") & (r.metric == "traced_peak_mb")]
    st = []
    for ds in sorted(alg.dataset.unique()):
        a_ds = alg[(alg.dataset == ds) & ((alg.scenario == "all") | alg.stage.isin(["read", "pivot"]))]
        m_ds = mem[mem.dataset == ds]
        for stage, method, k in ([("read", "", ""), ("pivot", "", ""), ("setup", "", "")]
                                 + [("select", m, K_CLI) for m in METHODS]
                                 + [("fit", "disc_oneshot", K_CLI), ("check", "disc_oneshot", K_CLI),
                                    ("report", "disc_oneshot", K_CLI)]):
            g = a_ds[a_ds.stage == stage]
            if method:
                g = g[g.method == method]
            if k != "":
                g = g[g.k == k]
            if not len(g):
                continue
            mm = m_ds[m_ds.stage == stage]
            if method and stage == "select":
                mm = mm[mm.method == method]
            st.append(dict(dataset=ds, stage=stage, method=method, k=k, runs=len(g),
                           ms_median=1e3 * g.value.median(), ms_p25=1e3 * q(g.value, 0.25),
                           ms_p75=1e3 * q(g.value, 0.75), ms_min=1e3 * g.value.min(), ms_max=1e3 * g.value.max(),
                           traced_peak_mb_median=mm.value.median() if len(mm) else np.nan,
                           traced_peak_mb_max=mm.value.max() if len(mm) else np.nan))
    pd.DataFrame(st).to_csv(os.path.join(a.out, "stages.tsv"), sep="\t", index=False, float_format="%.4g")

    # whole commands per element; next to them the in-process read and pivot of the same element
    rp = (once["read"] + once["pivot"]).groupby(["dataset", "element"]).median()
    cm = []
    for (ds, el, stage), g in wall.groupby(["dataset", "element", "stage"], sort=False):
        p = peak[(peak.dataset == ds) & (peak.element == el) & (peak.stage == stage)].value
        sz = cli[(cli.dataset == ds) & (cli.element == el)].iloc[0]
        row = dict(dataset=ds, element=el, command=stage, runs=len(g), variants=sz.n_variants, file_mb=sz.file_mb,
                   s_median=g.value.median(), s_p25=q(g.value, 0.25), s_p75=q(g.value, 0.75), s_sum=g.value.sum(),
                   peak_mb_median=p.median(), peak_mb_max=p.max())
        if (ds, el) in rp.index:
            row["inproc_read_pivot_s_median"] = rp.loc[(ds, el)]
        cm.append(row)
    chk = cli[cli.metric == "same_panel"]
    for _, c in chk.iterrows():
        cm.append(dict(dataset=c.dataset, element=c.element, command=f"panel_check_{c.method}", runs=1,
                       s_median=np.nan, same_panel=int(c.value)))
    pd.DataFrame(cm).to_csv(os.path.join(a.out, "commands.tsv"), sep="\t", index=False, float_format="%.4g")
    print(f"wrote {a.out}/accuracy_cost.tsv ({len(out)} rows), stages.tsv, commands.tsv", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    rn = sub.add_parser("run", help="measure, then build the tables")
    rn.add_argument("--data", default=paper_data.ROOT, help="the local pilot/ directory (data/, predictions/); read only")
    rn.add_argument("--datasets", default=",".join(DATASETS))
    rn.add_argument("--repeats", type=int, default=3, help="pool splits per element (and repeats of each command)")
    rn.add_argument("--max-elements", type=int, default=17, help="elements per dataset (0: all held-out elements; "
                    "17 keeps every Kircher test experiment)")
    rn.add_argument("--threads", default=THREADS, help="BLAS threads (default 1)")
    rn.add_argument("--cpu", type=int, default=None, help="pin the run and its commands to this logical CPU (on a "
                    "hybrid CPU, unpinned long runs can drift to the slower efficiency cores while short commands "
                    "start on performance cores)")
    rn.add_argument("--note", default="", help="free text kept in run_info.json (e.g. other jobs on the machine)")
    rn.add_argument("--skip-inproc", action="store_true")
    rn.add_argument("--skip-cli", action="store_true")
    rn.add_argument("--out", default=os.path.join(REPO, "results", "benchmark"))
    rn.set_defaults(func=run)
    tb = sub.add_parser("table", help="rebuild accuracy_cost.tsv, stages.tsv and commands.tsv from the records")
    tb.add_argument("--out", default=os.path.join(REPO, "results", "benchmark"))
    tb.set_defaults(func=table)
    a = ap.parse_args()
    a.func(a)
