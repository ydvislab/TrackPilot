"""trackpilot demo: offline, from the files installed with the package, the same numbers as the README's commands,
and never silently overwriting an earlier run."""
import hashlib
import os
import subprocess
import sys

import pandas as pd
import pytest

import trackpilot
from trackpilot.cli import main
from trackpilot.demo import MEASUREMENTS, NOTE, OUTPUTS, PREDICTIONS, example_files

GOLDEN = os.path.join(os.path.dirname(__file__), "data", "compat")


def digest(folder):
    return {f: hashlib.sha256((folder / f).read_bytes()).hexdigest() for f in sorted(os.listdir(folder))}


@pytest.fixture(scope="module")
def demo(tmp_path_factory):
    out = tmp_path_factory.mktemp("demo") / "trackpilot-demo"
    main(["demo", "-o", str(out)])
    return out


def test_example_files_are_installed_with_the_package():
    pred, meas = example_files()
    assert pred.is_file() and meas.is_file()
    assert os.path.basename(os.path.dirname(pred)) == "examples"
    assert os.path.basename(os.path.dirname(os.path.dirname(pred))) == "trackpilot"


def test_demo_writes_every_file(demo):
    assert sorted(os.listdir(demo)) == sorted([PREDICTIONS, MEASUREMENTS] + OUTPUTS)
    report = (demo / "report.html").read_text(encoding="utf-8")
    assert "Read this first" in report and "Demo run" in report


def test_demo_runs_without_an_api_key(tmp_path):
    """In a separate process with no AlphaGenome variable and an empty home folder (so no key file either)."""
    env = {k: v for k, v in os.environ.items() if "ALPHAGENOME" not in k.upper()}
    env.update(HOME=str(tmp_path), USERPROFILE=str(tmp_path))
    here = os.path.dirname(os.path.dirname(os.path.abspath(trackpilot.__file__)))   # this package, however run
    env["PYTHONPATH"] = os.pathsep.join([here] + [p for p in env.get("PYTHONPATH", "").split(os.pathsep) if p])
    run = subprocess.run([sys.executable, "-m", "trackpilot.cli", "demo", "-o", "d"], cwd=tmp_path, env=env,
                         capture_output=True, text=True, timeout=600)
    assert run.returncode == 0, run.stderr
    assert (tmp_path / "d" / "report.html").is_file() and "Done." in run.stdout


@pytest.mark.parametrize("ours, golden", [("panel.tsv", "panel_default.tsv"), ("predictions.tsv", "pred_default.tsv"),
                                          ("tracks.tsv", "post_default.tsv")])
def test_demo_gives_the_readme_numbers(demo, ours, golden):
    from test_compat import assert_same_table
    assert_same_table(str(demo / ours), os.path.join(GOLDEN, golden))


def test_demo_marks_the_reused_labels(demo):
    measured = pd.read_csv(demo / "measured.tsv", sep="\t")
    panel = pd.read_csv(demo / "panel.tsv", sep="\t")
    labels = pd.read_csv(demo / MEASUREMENTS, sep="\t").set_index("variant_id")
    assert sorted(measured.variant_id) == sorted(panel.variant_id)
    assert (measured.set_index("variant_id").effect == labels.effect.loc[measured.variant_id]).all()
    import json
    assert json.loads((demo / "run.json").read_text(encoding="utf-8"))["note"] == NOTE


def test_rerun_does_not_overwrite(demo, capsys):
    before = digest(demo)
    with pytest.raises(SystemExit) as ex:
        main(["demo", "-o", str(demo)])
    assert ex.value.code == 1
    err = capsys.readouterr().err
    assert "already holds files" in err and "nothing was changed" in err and "--overwrite" in err
    assert digest(demo) == before


def test_overwrite_keeps_other_files(tmp_path):
    out = tmp_path / "d"
    out.mkdir()
    (out / "mine.txt").write_text("keep me")
    main(["demo", "-o", str(out), "--overwrite"])
    assert (out / "mine.txt").read_text() == "keep me" and (out / "report.html").is_file()
    (tmp_path / "file").write_text("")
    with pytest.raises(SystemExit):
        main(["demo", "-o", str(tmp_path / "file")])
