"""trackpilot ask: one sentence, in Chinese or English, to a structured intent (intent.py), checked against the files and
the list of operations read from the argparse parser (dispatch.py).

Covered: the list of operations is the parser's; synonyms; Chinese and English requests with the same meaning; paths
with spaces; missing pieces; unknown options; ambiguous requests (several candidate files are listed, none is
picked); the four acceptance examples of the plan (section 04); and, on the example files, the plain command and the
ask route give the same effective arguments and the same output files, also the same as trackpilot 0.1.0.
"""
import builtins
import hashlib
import json
import os
import shlex
import shutil
import subprocess

import pandas as pd
import pytest

import trackpilot.cli as cli
from trackpilot.cli import build_parser, main
from trackpilot.core import SIGNAL_P
from trackpilot.demo import example_files
from trackpilot.dispatch import ROLE_DEST, resolve
from trackpilot.intent import parse
from trackpilot.operations import operations

PRED, MEAS = map(str, example_files())
GOLDEN = os.path.join(os.path.dirname(__file__), "data", "compat")


# ---- helpers and fixtures -------------------------------------------------------------------------------------------
def plan(text, root=None):
    return resolve(parse(text), root)


def ask(capsys, text, *flags):
    """Run `trackpilot ask` as the command line does; returns (exit status, stdout, stderr)."""
    code = 0
    try:
        main(["ask", *flags, text])
    except SystemExit as e:
        code = e.code
    out = capsys.readouterr()
    return code, out.out, out.err


def digest(folder):
    return {str(p.relative_to(folder)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(folder.rglob("*")) if p.is_file()}


def namespace(argv):
    return {k: v for k, v in vars(build_parser().parse_args(argv)).items() if k not in ("func", "parser")}


@pytest.fixture(scope="module")
def small(tmp_path_factory):
    """scores.tsv (150 variants of the example, long TSV) and measured.csv (their labels, comma-separated)."""
    d = tmp_path_factory.mktemp("small")
    p = pd.read_csv(PRED, sep="\t")
    keep = p.variant_id.drop_duplicates().iloc[:150]
    p[p.variant_id.isin(keep)].to_csv(d / "scores.tsv", sep="\t", index=False)
    lab = pd.read_csv(MEAS, sep="\t")
    lab[lab.variant_id.isin(keep)].to_csv(d / "measured.csv", index=False)
    return d


@pytest.fixture
def here(tmp_path, monkeypatch, small):
    """The current folder: a copy of scores.tsv and measured.csv."""
    for f in os.listdir(small):
        shutil.copyfile(small / f, tmp_path / f)
    monkeypatch.chdir(tmp_path)
    return tmp_path


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    """Two predict runs on the example, each with a report and a run record: one that passes the applicability check
    and one that falls back to the default (labels of pure noise)."""
    import numpy as np
    d = tmp_path_factory.mktemp("runs")
    main(["suggest", PRED, "-k", "8", "-o", str(d / "panel.tsv")])
    ids = pd.read_csv(d / "panel.tsv", sep="\t").variant_id
    lab = pd.read_csv(MEAS, sep="\t").set_index("variant_id").loc[ids].reset_index()
    lab.to_csv(d / "measured.tsv", sep="\t", index=False)
    noise = pd.DataFrame(dict(variant_id=ids, effect=np.round(np.random.default_rng(0).normal(size=len(ids)), 4)))
    noise.to_csv(d / "noise.tsv", sep="\t", index=False)
    for name, labels in [("normal", d / "measured.tsv"), ("fallback", d / "noise.tsv")]:
        (d / name).mkdir()
        main(["predict", PRED, str(labels), "-o", str(d / name / "predictions.tsv"), "--report",
              str(d / name / "report.html"), "--record", str(d / name / "run.json")])
    return d


# ---- one list of operations, from the parser ------------------------------------------------------------------------
def test_operations_are_read_from_the_parser():
    ops = operations()
    assert {"validate", "suggest", "predict", "demo", "score-alphagenome", "ask"} <= set(ops)
    k = ops["suggest"].option("-k")
    assert (k.dest, k.kind, k.default, k.required) == ("k", "int", 8, False)
    c = ops["predict"].option("--check-p")
    assert (c.kind, c.default) == ("float", SIGNAL_P)
    assert [o.dest for o in ops["predict"].positionals] == ["predictions", "labels"]
    assert [o.dest for o in ops["predict"].required] == ["predictions", "labels"]
    assert not ops["validate"].option("labels").required
    assert ops["score-alphagenome"].option("--model").choices == (1, 2)
    assert ops["demo"].option("--overwrite").kind == "flag"
    for cmd, argv in [("validate", ["p"]), ("suggest", ["p"]), ("predict", ["p", "l"])]:
        parsed = namespace([cmd] + argv)
        for o in ops[cmd].options:
            if not o.positional:
                assert parsed[o.dest] == o.default, (cmd, o.dest)


def test_ask_has_no_defaults_of_its_own(monkeypatch, here):
    """Change a default in the parser: the operation list and the arguments ask resolves follow it."""
    real = cli.build_parser

    def changed():
        ap = real()
        sub = next(a for a in ap._actions if a.__class__.__name__ == "_SubParsersAction")
        next(a for a in sub.choices["suggest"]._actions if a.dest == "k").default = 5
        return ap
    monkeypatch.setattr(cli, "build_parser", changed)
    assert operations()["suggest"].option("k").default == 5
    p = plan("用 scores.tsv 选要测的变异")
    assert p.status == "ready" and p.effective()["k"] == 5 and "-k" not in p.argv


def test_every_role_fills_an_option_of_its_command():
    ops = operations()
    for cmd, roles in ROLE_DEST.items():
        for role, dest in roles.items():
            assert ops[cmd].option(dest) is not None, (cmd, role, dest)


# ---- the intent: synonyms, both languages --------------------------------------------------------------------------
@pytest.mark.parametrize("text, action", [
    ("检查 a.tsv", "validate"), ("核对 a.tsv 和 b.tsv", "validate"), ("校验一下 a.tsv", "validate"),
    ("a.tsv 和 b.tsv 能不能一起用", "validate"), ("检查当前目录的预测表和测量表能否对应", "validate"),
    ("check a.tsv", "validate"), ("validate a.tsv b.tsv", "validate"), ("verify a.tsv and b.tsv", "validate"),
    ("do the ids of a.tsv and b.tsv match", "validate"),
    ("用 a.tsv 选 8 个要测的变异", "suggest"), ("从 a.tsv 挑 8 个变异", "suggest"), ("a.tsv 里该测哪些变异", "suggest"),
    ("suggest 8 variants from a.tsv", "suggest"), ("which variants should I measure in a.tsv", "suggest"),
    ("pick 8 variants to measure from a.tsv", "suggest"),
    ("用 a.tsv 和 b.tsv 预测所有变异", "predict"), ("a.tsv 和 b.tsv 做预测", "predict"),
    ("predict a.tsv with b.tsv", "predict"), ("calibrate a.tsv to b.tsv", "predict"),
    ("这里有两个预测文件，帮我做分析", "analyze"), ("analyse a.tsv", "analyze"), ("a.tsv b.tsv", "analyze"),
    ("--check-p 是什么意思", "explain_option"), ("-k 有什么用", "explain_option"), ("锚点先验默认是多少", "explain_option"),
    ("what does --exclude do", "explain_option"), ("explain --anchor", "explain_option"),
    ("what is the default threshold", "explain_option"), ("predict 有哪些参数", "explain_option"),
    ("解释 checked_source", "explain_report"), ("what does prediction_checked mean", "explain_report"),
    ("解释上一次报告", "explain_report"), ("explain the last report", "explain_report"),
    ("你能做什么", "help"), ("help", "help"),
    ("用 AlphaGenome 给 chr11:5227000-5228000 打分", "unsupported"), ("run the demo", "unsupported"),
    ("Show the command only", None), ("今天天气怎么样", None),
])
def test_synonyms(text, action):
    assert parse(text).action == action


@pytest.mark.parametrize("text, k", [("选 8 个要测的变异", "8"), ("选八个变异", "8"), ("选十二个变异", "12"),
                                     ("挑 3 个位点", "3"), ("pick eight variants", "8"), ("suggest 12 more variants", "12"),
                                     ("suggest, k=10", "10"), ("suggest -k 6", "6"), ("面板大小 16 选变异", "16"),
                                     ("-k 12个变异", "12")])
def test_panel_size_in_words(text, k):
    assert parse(text).options["k"][0] == k


@pytest.mark.parametrize("text", ["锚点 K562", "锚定 K562", "细胞类型是 K562", "K562 细胞", "在 K562细胞里", "anchor K562",
                                  "in K562 cells", "cell type K562", "--anchor K562", "--anchor=K562"])
def test_anchor_in_words(text):
    assert parse(f"用 a.tsv 选 8 个变异，{text}").options["anchor"][0] == "K562"


def test_quoted_keywords_keep_their_separators():
    it = parse('suggest from a.tsv, anchor "liver;hepatocyte", exclude dermis, output types CAGE,DNASE')
    assert it.options["anchor"][0] == "liver;hepatocyte"
    assert it.options["exclude"][0] == "dermis" and it.options["outputs"][0] == "CAGE,DNASE"


def test_numbers_like_k562_are_not_panel_sizes():
    assert "k" not in parse("用 a.tsv 选变异，锚点 K562").options


@pytest.mark.parametrize("zh, en", [
    ("帮我检查 scores.tsv 和 measured.csv 能不能一起用", "check whether scores.tsv and measured.csv can be used together"),
    ("用 scores.tsv 选 8 个要测的变异，锚点 lung，排除 dermis，保存到 panel.tsv",
     "choose 8 variants to measure from scores.tsv, anchor lung, exclude dermis, save to panel.tsv"),
    ("用 scores.tsv 和 measured.csv 预测所有变异，结果写到 pred.tsv，后验写到 post.tsv，报告写到 report.html，运行记录 run.json",
     "predict scores.tsv with measured.csv, write the predictions to pred.tsv, the posterior to post.tsv, the report "
     "to report.html and the run record to run.json"),
    ("用 scores.tsv 再选 4 个变异，已经测了 measured.csv", "suggest 4 more variants from scores.tsv, already measured "
     "measured.csv"),
    ("--check-p 是什么意思", "what does --check-p mean"),
])
def test_chinese_and_english_give_the_same_command(here, zh, en):
    a, b = plan(zh), plan(en)
    assert a.status == b.status and a.status in ("ready", "answer")
    assert a.argv == b.argv and a.help_commands == b.help_commands
    assert parse(zh).lang == "zh" and parse(en).lang == "en"


def test_roles_from_the_words_next_to_each_file(here):
    p = plan("用 scores.tsv 和 measured.csv 预测所有变异，结果写到 pred.tsv，后验写到 post.tsv，报告写到 report.html，运行记录 run.json")
    assert p.argv == ["predict", "scores.tsv", "measured.csv", "-o", "pred.tsv", "--posterior", "post.tsv",
                      "--report", "report.html", "--record", "run.json"]
    p = plan("suggest 4 more variants from scores.tsv, already measured measured.csv")
    assert p.argv == ["suggest", "scores.tsv", "-k", "4", "--measured", "measured.csv"]


def test_parse_reads_no_file(monkeypatch):
    """intent.py only turns text into a structure: it opens, lists and tests no file. (The list of operations is read
    from the argparse parser first; building that parser is the standard library's business, not parse's.)"""
    import traceback
    ops = operations()
    calls = []

    def refuse(name):
        def call(*a, **k):
            calls.append(f"{name}{a[:1]} from\n" + "".join(traceback.format_stack(limit=8)[:-1]))
            raise AssertionError(f"intent.parse touched the file system ({name})")
        return call
    with monkeypatch.context() as m:              # undone before pytest reports, which needs the file system
        for mod, name in [(builtins, "open"), (os, "listdir"), (os.path, "exists"), (os.path, "isfile")]:
            m.setattr(mod, name, refuse(name))
        try:
            it = parse("用 'my scores.tsv' 和 measured.csv 预测所有变异，锚点 K562，保存到 out.tsv", ops)
        except AssertionError:
            it = None
    assert not calls, "\n".join(calls)
    assert it.action == "predict" and [f.text for f in it.files] == ["my scores.tsv", "measured.csv", "out.tsv"]
    assert it.to_dict()["options"]["anchor"][0] == "K562"


# ---- paths with spaces ---------------------------------------------------------------------------------------------
@pytest.mark.parametrize("quoted", ['"my scores.tsv"', "'my scores.tsv'", "“my scores.tsv”", "「my scores.tsv」"])
def test_quoted_path_with_spaces(here, quoted):
    os.rename("scores.tsv", "my scores.tsv")
    p = plan(f"检查 {quoted} 和 measured.csv")
    assert p.argv == ["validate", "my scores.tsv", "measured.csv"]
    assert p.command_line == "trackpilot validate 'my scores.tsv' measured.csv"
    assert shlex.split(p.command_line)[1:] == p.argv          # the printed command reruns the same arguments


def test_unquoted_path_with_spaces_is_found(here):
    os.rename("scores.tsv", "my scores.tsv")
    assert plan("check my scores.tsv against measured.csv").argv == ["validate", "my scores.tsv", "measured.csv"]


def test_folder_and_output_with_spaces(here):
    os.makedirs("my data")
    os.rename("scores.tsv", "my data/scores 1.tsv")
    p = plan('用 "my data/scores 1.tsv" 选 8 个要测的变异，保存到 "my panel.tsv"')
    assert p.argv == ["suggest", "my data/scores 1.tsv", "-k", "8", "-o", "my panel.tsv"]
    assert namespace(shlex.split(p.command_line)[1:]) == p.effective()


def test_names_glued_to_chinese_text(here):
    assert plan("检查scores.tsv和measured.csv").argv == ["validate", "scores.tsv", "measured.csv"]


# ---- missing pieces: ask only for them -----------------------------------------------------------------------------
def test_predict_without_labels_asks_for_them_only(here):
    os.remove("measured.csv")
    p = plan("用 scores.tsv 预测所有变异")
    assert p.status == "ask" and [q.field for q in p.questions] == ["labels"] and p.command_line == ""


def test_found_labels_are_used_when_they_are_the_only_ones(here):
    p = plan("用 scores.tsv 预测所有变异")
    assert p.argv == ["predict", "scores.tsv", "measured.csv"] and any("measured.csv" in n for n in p.notes)


def test_report_without_a_name_asks_for_the_name(here):
    p = plan("用 scores.tsv 和 measured.csv 预测，并生成报告")
    assert p.status == "ask" and [q.field for q in p.questions] == ["report"] and p.command == "predict"


def test_a_named_file_that_is_missing_is_never_replaced(here):
    p = plan("检查 nothere.tsv")
    assert p.status == "ask" and [q.field for q in p.questions] == ["file"]
    assert "scores.tsv" in p.questions[0].options and p.argv == []


def test_no_prediction_file_at_all(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    p = plan("帮我选 8 个要测的变异")
    assert p.status == "ask" and [q.field for q in p.questions] == ["predictions"] and not p.questions[0].options


def test_flag_without_value(here):
    p = plan("suggest from scores.tsv --anchor")
    assert p.status == "error" and any("--anchor" in x for x in p.problems)


# ---- unknown options ------------------------------------------------------------------------------------------------
def test_unknown_option(here, capsys):
    code, out, _ = ask(capsys, "用 scores.tsv 和 measured.csv 预测 --foo 3")
    assert code == 2 and "--foo" in out and "--check-p" in out and "trackpilot predict scores.tsv" not in out
    assert sorted(os.listdir(here)) == ["measured.csv", "scores.tsv"]


@pytest.mark.parametrize("text, words", [
    ("用 scores.tsv 选 8 个变异 --check-p 0.2", ["--check-p", "predict"]),
    ("predict scores.tsv measured.csv --model 2", ["--model", "score-alphagenome"]),
    ("suggest from scores.tsv -k abc", ["-k", "abc"]),
    ("suggest from scores.tsv -k 2.5", ["-k", "2.5"]),
    ("predict scores.tsv measured.csv --chek-p 0.2", ["--chek-p", "--check-p"]),
])
def test_options_that_do_not_fit(here, text, words):
    p = plan(text)
    assert p.status == "error" and p.argv == []
    assert all(any(w in x for x in p.problems) for w in words), p.problems


def test_explaining_an_unknown_option(capsys):
    code, out, _ = ask(capsys, "--chek-p 是什么意思")
    assert code == 2 and "--chek-p" in out and "--check-p" in out


# ---- ambiguous input: list the candidates, pick none ----------------------------------------------------------------
def test_several_prediction_files_are_listed_not_picked(here):
    shutil.copyfile("scores.tsv", "b_scores.tsv")
    p = plan("用预测表选 8 个要测的变异")
    assert p.status == "ask" and p.argv == []
    assert [q.field for q in p.questions] == ["predictions"] and p.questions[0].options == ["b_scores.tsv", "scores.tsv"]


def test_several_label_files_are_listed_not_picked(here):
    shutil.copyfile("measured.csv", "measured2.csv")
    p = plan("用 scores.tsv 预测所有变异")
    assert p.status == "ask" and p.questions[0].field == "labels"
    assert p.questions[0].options == ["measured.csv", "measured2.csv"] and p.argv == []


def test_two_prediction_files_in_one_check(here):
    shutil.copyfile("scores.tsv", "b_scores.tsv")
    p = plan("检查 scores.tsv 和 b_scores.tsv")
    assert p.status == "ask" and p.questions[0].options == ["scores.tsv", "b_scores.tsv"]


def test_suggest_and_predict_in_one_request_asks_the_goal(here):
    p = plan("用 scores.tsv 选变异并预测")
    assert p.status == "ask" and p.questions[0].field == "goal" and p.command is None


def test_analysis_with_measurements_is_predict(here):
    p = plan("帮我分析 scores.tsv 和 measured.csv")
    assert p.argv == ["predict", "scores.tsv", "measured.csv"] and p.notes


# ---- the four acceptance examples of the plan -----------------------------------------------------------------------
def test_acceptance_1_check_two_tables(here, capsys):
    """帮我检查 scores.tsv 和 measured.csv 能不能一起用: the check command of the two tables and how their fields match."""
    before = digest(here)
    code, out, _ = ask(capsys, "帮我检查 scores.tsv 和 measured.csv 能不能一起用")
    assert code == 0
    assert "trackpilot validate scores.tsv measured.csv" in out
    assert "ID 列 variant_id" in out and "分数列 raw_score" in out and "效应列 effect" in out
    assert "对应关系：150 个测量变异中 150 个在预测表里" in out and "0 个错误" in out
    assert digest(here) == before                      # shown, not run: nothing written


def test_acceptance_2_two_prediction_files(here, capsys):
    """这里有两个预测文件，帮我做分析: first ask which file and what the analysis is for."""
    os.remove("measured.csv")
    shutil.copyfile("scores.tsv", "other scores.tsv")
    code, out, _ = ask(capsys, "这里有两个预测文件，帮我做分析")
    assert code == 2
    assert "分析目标是什么" in out and "用哪个预测表" in out
    assert "other scores.tsv" in out and "scores.tsv" in out
    assert "trackpilot suggest" in out and "标准命令" not in out          # the goals are offered, no command is chosen
    p = plan("这里有两个预测文件，帮我做分析")
    assert {q.field for q in p.questions} == {"goal", "predictions"} and p.argv == []


@pytest.mark.parametrize("case, source", [("normal", "posterior_average"), ("fallback", "default_ranking_score")])
def test_acceptance_3_explains_the_report(here, runs, capsys, case, source):
    """解释上一次报告里的 checked_source: cites the state in the real report and explains the score's source."""
    shutil.copytree(runs / case, here / case)
    record = json.loads((runs / case / "run.json").read_text(encoding="utf-8"))
    assert record["results"]["checked_source"] == source
    code, out, _ = ask(capsys, "解释上一次报告里的 checked_source")
    assert code == 0
    assert f"{case}/report.html 里 checked_source = {source}" in out
    assert f"P = {record['results']['applicability_check_p']:.3f}" in out
    assert ("标准化轨道单位" in out) == (source == "default_ranking_score")
    assert "依据的文件：" in out and f"{case}/report.html" in out


def test_acceptance_3_without_a_report_asks_for_the_file(here, capsys):
    code, out, _ = ask(capsys, "解释上一次报告里的 checked_source")
    assert code == 2 and "没有找到 TrackPilot 报告" in out and "解释 trackpilot-demo/report.html" in out


def test_acceptance_3_with_two_reports_lists_both(here, runs, capsys):
    for case in ("normal", "fallback"):
        shutil.copytree(runs / case, here / case)
    code, out, _ = ask(capsys, "explain checked_source in the last report")
    assert code == 2 and "fallback/report.html" in out and "normal/report.html" in out
    assert "checked_source = " not in out
    code, out, _ = ask(capsys, "explain checked_source in fallback/report.html")
    assert code == 0 and "checked_source = default_ranking_score" in out


@pytest.mark.parametrize("name", ["predictions.tsv", "run.json"])
def test_the_state_from_the_table_or_the_record(here, runs, name):
    shutil.copytree(runs / "normal", here / "normal")
    p = plan(f"解释 normal/{name} 里的 checked_source")
    assert p.status == "answer" and "checked_source = posterior_average" in p.answer


def test_acceptance_4_show_the_command_only(here, capsys):
    """Show the command only: without anything to do, ask for the request; with a request, print only its command."""
    code, out, _ = ask(capsys, "Show the command only")
    assert code == 2 and "does not say what to do" in out and "trackpilot ask --preview" in out
    code, out, _ = ask(capsys, "Show the command only: check scores.tsv and measured.csv")
    assert code == 0 and out.strip() == "trackpilot validate scores.tsv measured.csv"
    code, out, _ = ask(capsys, "检查 scores.tsv 和 measured.csv", "--preview")
    assert code == 0 and out.strip() == "trackpilot validate scores.tsv measured.csv"
    code, out, _ = ask(capsys, "只显示命令：用 scores.tsv 选 8 个变异，保存到 panel.tsv", "--run")   # the sentence wins
    assert code == 0 and out.strip() == "trackpilot suggest scores.tsv -k 8 -o panel.tsv"
    assert not os.path.exists("panel.tsv")


# ---- explaining an option -------------------------------------------------------------------------------------------
def test_explaining_an_option_uses_the_parser(capsys):
    code, out, _ = ask(capsys, "--check-p 是什么意思")
    assert code == 0 and "默认值：0.5" in out and "trackpilot predict --help" in out
    o = operations()["predict"].option("--check-p")
    assert o.help in out
    code, out, _ = ask(capsys, "what is the default of the anchor prior?")
    assert code == 0 and "default: 0.95" in out and "validate, suggest, predict" in out


def test_the_help_command_shows_the_option(capsys):
    with pytest.raises(SystemExit):
        main(["predict", "--help"])
    assert "--check-p" in capsys.readouterr().out


def test_column_glossary_without_a_report(here):
    p = plan("prediction_no_offset 是什么")
    assert p.status == "answer" and "正负号" in p.answer


# ---- the plain command and the ask route: same arguments, same outputs ----------------------------------------------
@pytest.fixture
def example(tmp_path, monkeypatch):
    """Two folders with the example files: one for the plain commands, one for ask."""
    for d in ("plain", "ask", "printed"):
        (tmp_path / d).mkdir()
        shutil.copyfile(PRED, tmp_path / d / "example_predictions.tsv.gz")
        shutil.copyfile(MEAS, tmp_path / d / "example_measurements.tsv")
    return tmp_path


def test_plain_cli_and_ask_give_the_same_outputs(example, monkeypatch, capsys):
    from test_compat import assert_same_table, measured_for
    suggest_plain = ["suggest", "example_predictions.tsv.gz", "-k", "8", "--anchor", "lung", "--exclude", "dermis",
                     "-o", "panel.tsv"]
    predict_plain = ["predict", "example_predictions.tsv.gz", "measured.tsv", "--anchor", "lung", "--exclude",
                     "dermis", "-o", "pred.tsv", "--posterior", "post.tsv"]
    zh = "用 example_predictions.tsv.gz 选 8 个要测的变异，锚点 lung，排除 dermis，保存到 panel.tsv"
    en = ("predict example_predictions.tsv.gz with measured.tsv, anchor lung, exclude dermis, save to pred.tsv, "
          "write the posterior to post.tsv")

    monkeypatch.chdir(example / "plain")
    main(suggest_plain)
    measured_for("panel.tsv", "example_measurements.tsv", "measured.tsv")
    main(predict_plain)

    monkeypatch.chdir(example / "ask")
    printed = []
    for text in (zh, en):
        p = plan(text)
        assert p.status == "ready"
        assert p.effective() == namespace(suggest_plain if p.command == "suggest" else predict_plain)
        printed.append(p.command_line)
        code, out, err = ask(capsys, text, "--run")
        assert code == 0 and p.command_line in err
        if p.command == "suggest":
            measured_for("panel.tsv", "example_measurements.tsv", "measured.tsv")

    monkeypatch.chdir(example / "printed")               # the printed commands, run without ask
    main(shlex.split(printed[0])[1:])
    measured_for("panel.tsv", "example_measurements.tsv", "measured.tsv")
    main(shlex.split(printed[1])[1:])

    for f in ("panel.tsv", "pred.tsv", "post.tsv"):
        same = {(example / d / f).read_bytes() for d in ("plain", "ask", "printed")}
        assert len(same) == 1, f
    for ours, golden in [("panel.tsv", "panel_anchor.tsv"), ("pred.tsv", "pred_anchor.tsv"),
                         ("post.tsv", "post_anchor.tsv")]:        # and the same numbers as trackpilot 0.1.0
        assert_same_table(str(example / "ask" / ours), os.path.join(GOLDEN, golden))


def test_validate_through_ask_prints_what_validate_prints(example, monkeypatch, capsys):
    monkeypatch.chdir(example / "plain")
    main(["validate", "example_predictions.tsv.gz", "example_measurements.tsv"])
    plain = capsys.readouterr().out
    code, out, err = ask(capsys, "检查 example_predictions.tsv.gz 和 example_measurements.tsv 能不能一起用", "--run")
    assert code == 0 and out == plain and "trackpilot validate" in err


def test_show_and_preview_write_nothing(example, monkeypatch, capsys):
    monkeypatch.chdir(example / "ask")
    before = digest(example / "ask")
    text = "用 example_predictions.tsv.gz 选 8 个要测的变异，保存到 panel.tsv，运行记录 run.json"
    for flags in ((), ("--preview",)):
        code, out, _ = ask(capsys, text, *flags)
        assert code == 0 and "trackpilot suggest example_predictions.tsv.gz -k 8 -o panel.tsv --record run.json" in out
    assert digest(example / "ask") == before


def test_run_never_goes_through_a_shell(example, monkeypatch, capsys):
    """ask calls the Python entry point; no shell text is built or run."""
    def refuse(*a, **k):
        raise AssertionError("a shell or a subprocess was used")
    for name in ("run", "Popen", "call", "check_call", "check_output"):
        monkeypatch.setattr(subprocess, name, refuse)
    monkeypatch.setattr(os, "system", refuse)
    monkeypatch.chdir(example / "ask")
    code, _, _ = ask(capsys, "pick 8 variants to measure from example_predictions.tsv.gz, save to panel.tsv", "--run")
    assert code == 0 and os.path.isfile("panel.tsv")
    import trackpilot.dispatch
    import trackpilot.intent
    for mod in (trackpilot.intent, trackpilot.dispatch):
        src = open(mod.__file__, encoding="utf-8").read()
        assert "subprocess" not in src and "os.system" not in src and "shell=True" not in src


def test_requests_ask_cannot_run(capsys):
    code, out, _ = ask(capsys, "用 AlphaGenome 给 chr11:5227000-5228000 打分")
    assert code == 2 and "trackpilot score-alphagenome --help" in out
    code, out, _ = ask(capsys, "run the demo")
    assert code == 2 and "trackpilot demo" in out
