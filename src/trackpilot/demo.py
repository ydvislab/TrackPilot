"""trackpilot demo: the bundled synthetic example, end to end and offline (no API key, no download).

The example (written by examples/make_example.py) is a region of 600 substitutions with 120 tracks of 12 biosamples,
and synthetic measured effects for every variant. The demo copies the two files into a folder, checks them, chooses a
pilot panel of 8 variants, takes the panel's effects from the example's labels (a stand-in for the laboratory: the
example already holds a label for every variant), and writes the predictions, the posterior over tracks, an HTML
report and a run record. It prints each step as the command that does it, so the same steps run by hand on other
files. It refuses to write into a folder that already holds files, unless overwrite=True.
"""
from __future__ import annotations

import os
import shlex
import shutil
import sys
from importlib import resources
from pathlib import Path

import pandas as pd

PREDICTIONS = "example_predictions.tsv.gz"
MEASUREMENTS = "example_measurements.tsv"
OUTPUTS = ["panel.tsv", "measured.tsv", "predictions.tsv", "tracks.tsv", "report.html", "run.json"]
NOTE = ("Demo run: the measured effects of the panel were copied from the example's synthetic labels "
        "(example_measurements.tsv), not measured in a laboratory.")


def example_files():
    """Paths of the bundled example: (predictions, measurements)."""
    root = resources.files("trackpilot") / "examples"
    return Path(str(root / PREDICTIONS)), Path(str(root / MEASUREMENTS))


def measured_for(panel, measurements, out):
    """The labels of the panel's variants, taken from a table that already holds them (the demo's stand-in for
    measuring them)."""
    p = pd.read_csv(panel, sep="\t")
    m = pd.read_csv(measurements, sep="\t")
    m[m.variant_id.isin(p.variant_id)].to_csv(out, sep="\t", index=False)


def _step(n, text, argv=None):
    print(f"\n[{n}/4] {text}", flush=True)
    if argv:
        print("  $ " + shlex.join(argv), flush=True)


def run_demo(out="trackpilot-demo", overwrite=False):
    from .cli import build_parser, main
    if os.path.exists(out) and not os.path.isdir(out):
        print(f"trackpilot demo: {out} is a file, not a folder; nothing was changed.\nnext step: choose a folder "
              "with -o", file=sys.stderr)
        raise SystemExit(1)
    held = sorted(os.listdir(out)) if os.path.isdir(out) else []
    if held and not overwrite:
        print(f"trackpilot demo: the folder {out} already holds files ({', '.join(held[:4])}"
              f"{', ...' if len(held) > 4 else ''}); nothing was changed.\nnext step: choose another folder with -o, "
              "or add --overwrite to replace the demo's files there (other files are kept)", file=sys.stderr)
        raise SystemExit(1)
    os.makedirs(out, exist_ok=True)
    j = lambda name: out.rstrip("/\\") + "/" + name  # noqa: E731   (forward slashes work on every system)
    pred, meas = example_files()
    shutil.copyfile(pred, j(PREDICTIONS))
    shutil.copyfile(meas, j(MEASUREMENTS))
    print(f"TrackPilot demo in {out}/ (offline; the commands below run inside that folder)\n"
          f"inputs: {PREDICTIONS} (predicted effects of 600 variants on 120 tracks) and {MEASUREMENTS} (synthetic "
          "measured effects of every variant)", flush=True)

    _step(1, "check the inputs", ["trackpilot", "validate", PREDICTIONS, MEASUREMENTS])
    main(["validate", j(PREDICTIONS), j(MEASUREMENTS)])
    sys.stdout.flush()

    _step(2, "choose the 8 variants to measure", ["trackpilot", "suggest", PREDICTIONS, "-k", "8", "-o", "panel.tsv"])
    main(["suggest", j(PREDICTIONS), "-k", "8", "-o", j("panel.tsv")])

    _step(3, "measure them. DEMO ONLY: the example already holds synthetic labels for every variant, so their values "
          f"are copied from {MEASUREMENTS} into measured.tsv. With your own data, measure the variants of panel.tsv "
          "and write variant_id and effect to measured.tsv.")
    measured_for(j("panel.tsv"), j(MEASUREMENTS), j("measured.tsv"))

    argv = ["predict", PREDICTIONS, "measured.tsv", "-o", "predictions.tsv", "--posterior", "tracks.tsv", "--report",
            "report.html", "--record", "run.json"]
    _step(4, "predict every variant from the measured ones", ["trackpilot"] + argv)
    a = build_parser().parse_args([argv[0]] + [j(x) if x.endswith((".tsv", ".gz", ".html", ".json")) else x
                                               for x in argv[1:]])
    a.note = NOTE
    a.func(a)
    sys.stderr.flush()

    print(f"""
Done. In {out}/:
  report.html      open it in a browser and start with "Read this first"
  predictions.tsv  one row per variant; the report says which column to read and in which unit
  tracks.tsv       the posterior weight of every track
  run.json         the run record: versions, parameters, inputs, and the command that reruns it

With your own files, the same steps are:
  trackpilot validate PREDICTIONS LABELS --anchor "your cell type"
  trackpilot suggest PREDICTIONS -k 8 --anchor "your cell type" -o panel.tsv
  (measure the variants of panel.tsv; write variant_id and effect to measured.tsv)
  trackpilot predict PREDICTIONS measured.tsv --anchor "your cell type" -o predictions.tsv --posterior tracks.tsv \\
      --report report.html --record run.json""", flush=True)
