"""The optional run record (--record run.json): enough to rerun a suggest or predict and check that it matches.

It holds the package and library versions, every effective parameter (the command-line options with their defaults
written out, and the model's fixed settings), the random seed, a summary and SHA-256 of each input, the output paths
with the SHA-256 of the tables, and the command that reproduces the run. It holds no environment variable, API key
or other credential: the commands that write it take none.
"""
from __future__ import annotations

import hashlib
import inspect
import json
import os
import platform
import shlex
from datetime import datetime, timezone

from . import __version__

# command-line options recorded for each command, in the order of the reproducible command
OPTIONS = {
    "suggest": ["anchor", "anchor_biosamples", "exclude", "outputs", "anchor_prior", "k", "pool", "measured", "out",
                "record"],
    "predict": ["anchor", "anchor_biosamples", "exclude", "outputs", "anchor_prior", "column", "check_p", "out",
                "posterior", "report", "record"],
}
FLAGS = {"k": "-k", "out": "-o"}
OPTIONAL = {"anchor", "anchor_biosamples", "exclude", "pool", "measured", "out", "posterior", "report", "record"}


def sha256(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def file_info(path):
    """Path, size and SHA-256 of a file (None when there is no file)."""
    if not path or not os.path.isfile(path):
        return None
    return dict(path=str(path), bytes=os.path.getsize(path), sha256=sha256(path))


def effective_options(a, command, column=None):
    """The command-line options of a run with every default written out (the label column as actually used)."""
    opts = {}
    for k in OPTIONS[command]:
        v = getattr(a, k, None)
        if k == "column":
            v = column or v
        opts[k] = v
    return opts


def command_line(a, command, column=None):
    """argv that reproduces the run: the inputs, then every option that is set (defaults written out)."""
    argv = ["trackpilot", command, a.predictions] + ([a.labels] if command == "predict" else [])
    for k, v in effective_options(a, command, column).items():
        if v is None or (k in OPTIONAL and v == ""):
            continue
        argv += [FLAGS.get(k, "--" + k.replace("_", "-")), repr(v) if isinstance(v, float) else str(v)]
    return argv


def model_settings():
    """The fixed settings of the model and of the applicability check (not command-line options)."""
    from .core import TrackPilot
    init = {k: p.default for k, p in inspect.signature(TrackPilot.__init__).parameters.items()
            if p.default is not inspect.Parameter.empty}
    check = {k: p.default for k, p in inspect.signature(TrackPilot.signal_check).parameters.items()
             if p.default is not inspect.Parameter.empty}
    return init, check


def build_record(a, command, inputs, outputs, results=None, column=None, note=""):
    """The run record as a dict (inputs: {role: summary dict}, outputs: {role: path})."""
    import numpy
    import pandas
    import scipy
    init, check = model_settings()
    for k in ("anchor", "exclude", "anchor_prior"):     # the masks come from the options, recorded with them
        init.pop(k, None)
    argv = command_line(a, command, column)
    rec = dict(
        trackpilot=__version__,
        created=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        python=platform.python_version(),
        platform=platform.platform(),
        packages=dict(numpy=numpy.__version__, pandas=pandas.__version__, scipy=scipy.__version__),
        command=command,
        working_directory=os.getcwd(),
        parameters=effective_options(a, command, column),
        model=init,
        random=(dict(applicability_check=dict(seed=check.get("seed"), permutations=check.get("n_perm")))
                if command == "predict" else
                dict(note="suggest uses no random numbers: the same inputs give the same panel")),
        inputs={k: _input(v) for k, v in inputs.items() if v},
        outputs={k: dict(path=p, **({"sha256": sha256(p)} if os.path.isfile(p) and not p.endswith(
            (".html", ".json")) else {})) for k, p in outputs.items() if p},
        results=results or {},
        argv=argv,
        reproduce=shlex.join(argv),
        credentials="none recorded: no environment variable, API key or token is read or written by this command",
    )
    if note:
        rec["note"] = note
    return rec


def _input(summary):
    """An input's summary with its size and SHA-256 (the file as it was read)."""
    out = {k: v for k, v in summary.items() if not k.startswith("_")}
    info = file_info(summary.get("file"))
    return dict(out, **info) if info else out


def write_record(path, rec):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(_plain(rec), f, indent=2, ensure_ascii=False)
        f.write("\n")


def _plain(x):
    """JSON-safe copy (numpy scalars, tuples, NaN)."""
    if isinstance(x, dict):
        return {str(k): _plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    if hasattr(x, "item") and not isinstance(x, (str, bytes)):
        x = x.item()
    if isinstance(x, float) and x != x:
        return None
    return x


def read_record(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)

