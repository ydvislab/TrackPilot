"""trackpilot ask, step 2: check an intent against the files and the list of operations, then show or run the command.

resolve() turns an Intent (intent.py) into a Plan: the subcommand, its argv and the arguments argparse parses from that
argv (so every default is the parser's own), or the questions to answer first, or the answer to a question about an
option or a report. Nothing here builds or runs shell text: the standard command it prints is the argv quoted for
copying, and running it (--run) calls the function the command itself calls (cli.validate_cmd, cli.suggest,
cli.predict) with the same parsed arguments, so `trackpilot ask --run "..."` and the printed command do the same.

When a file, a column or the goal is not clear, the plan asks only for that. With several candidate files it lists them
and picks none.
"""
from __future__ import annotations

import contextlib
import html
import io
import json
import os
import re
import shlex
import sys
import time
from dataclasses import dataclass, field

import pandas as pd

from .intent import COLUMNS, INPUT_ROLES, OUTPUT_ROLES, Intent, parse
from .io import label_column, separator, split_list
from .operations import operations

TARGETS = ("validate", "suggest", "predict")
DATA_FILE = re.compile(r"\.(?:tsv|csv|txt|tab)(?:\.(?:gz|bz2|zip|xz|zst))?$", re.I)
# which argument of each command a file of each role fills (every dest is checked against the parser by the tests)
ROLE_DEST = {
    "validate": {"predictions": "predictions", "labels": "labels", "measured": "labels", "unmatched": "unmatched"},
    "suggest": {"predictions": "predictions", "labels": "measured", "measured": "measured", "pool": "pool",
                "out": "out", "record": "record"},
    "predict": {"predictions": "predictions", "labels": "labels", "measured": "labels", "out": "out",
                "posterior": "posterior", "report": "report", "record": "record"},
}
ROLE_NAMES = {"predictions": ("预测表", "prediction table"), "labels": ("测量表", "measurement table"),
              "measured": ("已测变异的测量表", "table of the variants already measured"),
              "pool": ("可测变异列表", "pool of variants that can be measured"),
              "out": ("输出文件", "output file"), "posterior": ("后验表", "posterior table"),
              "report": ("HTML 报告", "HTML report"), "record": ("运行记录", "run record"),
              "unmatched": ("未匹配 ID 列表", "file of unmatched ids")}
GOALS = {"validate": ("检查输入文件，不运行分析", "check the input files, without running anything"),
         "suggest": ("选出要测量的变异", "choose the variants to measure"),
         "predict": ("用测量值预测所有变异", "predict every variant from the measured ones")}
OUT_TEXT = {("suggest", "out"): ("选出的变异（面板）", "the chosen variants (the panel)"),
            ("predict", "out"): ("每个变异的预测", "the predictions for every variant"),
            ("predict", "posterior"): ("每条轨道的后验权重", "the posterior weight of every track"),
            ("predict", "report"): ("HTML 报告", "the HTML report"),
            ("suggest", "record"): ("运行记录（JSON）", "the run record (JSON)"),
            ("predict", "record"): ("运行记录（JSON）", "the run record (JSON)"),
            ("validate", "unmatched"): ("预测表里找不到的测量变异 ID", "the measured variant ids not in the predictions")}
KINDS = {"str": ("文本", "text"), "int": ("整数", "whole number"), "float": ("数字", "number"),
         "flag": ("开关，不带值", "switch, no value"), "list": ("一个或多个值", "one or more values")}
GLOSSARY = {
    "prediction": ("所有轨道按你的测量值校准后的后验平均，是推荐使用的输出，单位与测量值相同。",
                   "the posterior average over every track, each calibrated to your measurements: the recommended "
                   "output, on the scale of your measurements."),
    "prediction_checked": ("通过适用性检查时等于 prediction；没通过时回退为不用测量值的默认排序分数。checked_source 说明是哪一种。",
                           "prediction when the applicability check passes, else the label-free default ranking score; "
                           "checked_source says which."),
    "checked_source": ("说明 prediction_checked 取自哪里：posterior_average（后验平均）或 default_ranking_score（默认排序分数）。",
                       "says where prediction_checked comes from: posterior_average or default_ranking_score."),
    "prediction_no_offset": ("去掉拟合截距后的 prediction，用它的正负号判断效应方向。",
                             "prediction without the fitted intercepts: use its sign to call effect directions."),
    "prediction_map": ("后验概率最大的单条轨道的校准预测。", "the calibrated prediction of the single most probable track."),
    "prior_prediction": ("不用测量值的默认分数：有锚点时是匹配轨道的平均，否则是所有轨道的平均；单位是标准化轨道单位，只能用来排序。",
                         "the label-free default: the mean of the anchor's tracks, else of all tracks; standardised "
                         "track units, a ranking score."),
}


def _(lang, zh, en):
    return zh if lang == "zh" else en


@dataclass
class Question:
    field: str                         # what is missing: a role, "goal", "file", "request", "report"
    text: str
    options: list = field(default_factory=list)


@dataclass
class Plan:
    intent: Intent
    status: str = "ask"                # ready (a command), answer, ask (questions first) or error (nothing to run)
    command: str | None = None
    argv: list = field(default_factory=list)          # after "trackpilot"
    args: object = None                               # the argparse.Namespace of argv
    given: list = field(default_factory=list)         # dests the request states
    questions: list = field(default_factory=list)
    problems: list = field(default_factory=list)
    notes: list = field(default_factory=list)
    answer: str = ""
    help_commands: list = field(default_factory=list)   # explain: the commands whose --help holds the answer
    sources: list = field(default_factory=list)         # explain_report: the files read

    @property
    def command_line(self):
        """The standard command: copy it to run the same thing without ask."""
        return shlex.join(["trackpilot"] + self.argv) if self.argv else ""

    def effective(self):
        """Every argument of the command as argparse sets it (stated ones and the parser's defaults)."""
        if self.args is None:
            return {}
        return {k: v for k, v in vars(self.args).items() if k not in ("func", "parser")}


# ---- files ---------------------------------------------------------------------------------------------------------
def _join(root, name):
    if not root or root == "." or os.path.isabs(name):
        return name
    return root.rstrip("/\\") + "/" + name


def _header(path):
    """The column names of a table, read from its first lines (None when it cannot be read)."""
    try:
        cols = [str(c) for c in pd.read_csv(path, sep=separator(path), nrows=5).columns]
    except Exception:     # noqa: BLE001 - an unreadable file has no role
        return None
    if len(cols) == 1:    # perhaps another separator (labels are read with the separator detected)
        try:
            cols = [str(c) for c in pd.read_csv(path, sep=None, engine="python", nrows=5).columns]
        except Exception:   # noqa: BLE001
            pass
    return cols


def sniff(path):
    """What a table looks like from its header: predictions, labels, pool, output (a table TrackPilot wrote) or None."""
    cols = _header(path)
    if not cols:
        return None
    s = set(cols)
    if "checked_source" in s or {"hypothesis", "weight"} <= s or {"order", "variant_id"} <= s:
        return "output"
    if "raw_score" in s or "track_name" in s:
        return "predictions"
    if "variant_id" in s and ("effect" in s or len(cols) <= 3):
        return "labels"
    if len(cols) >= 4:
        return "predictions"            # a wide table: variant ids, then one column per track
    if len(cols) == 1:
        return "pool"
    return None


def candidates(root, role, exclude=()):
    """The files of a folder that look like `role` (sorted by name; the caller never takes the first of several)."""
    folder = root or "."
    try:
        names = sorted(os.listdir(folder))
    except OSError:
        return []
    out = []
    for n in names:
        p = _join(root, n)
        if n.startswith(".") or not DATA_FILE.search(n) or not os.path.isfile(p) or p in exclude:
            continue
        if sniff(p) == role:
            out.append(p)
    return out


def _existing(ref, root):
    for name in [ref.text] + list(ref.readings):
        p = _join(root, name)
        if os.path.exists(p):
            return p
    return None


def _root(it, root):
    root = root or "."
    for f in it.folders:
        p = _join(root, f.rstrip("/\\") or f)
        if os.path.isdir(p):
            return p
    return root


# ---- resolve -------------------------------------------------------------------------------------------------------
def resolve(it: Intent, root=None, ops=None) -> Plan:
    """The plan for an intent: a command and its arguments, questions, problems, or an answer."""
    ops = ops or operations()
    plan = Plan(it)
    root = _root(it, root)
    lang = it.lang
    if it.action == "explain_option":
        return _explain_option(plan, ops)
    if it.action == "explain_report":
        return _explain_report(plan, root)
    if it.action == "help":
        plan.status, plan.answer = "answer", _help_text(lang, ops)
        return plan
    if it.action == "unsupported":
        plan.status = "error"
        if re.search(r"示例|\bdemo\b", it.text, re.I):
            plan.problems.append(_(lang, "ask 不运行示例。运行示例请直接用：trackpilot demo（说明见 trackpilot demo --help）",
                                   "ask does not run the example. Run it with: trackpilot demo (see trackpilot demo "
                                   "--help)"))
        else:
            plan.problems.append(_(lang, "ask 不运行 trackpilot score-alphagenome：它调用外部服务，需要你自己的 API "
                                   "密钥。请直接运行该命令，说明见 trackpilot score-alphagenome --help",
                                   "ask does not run trackpilot score-alphagenome: it calls an external service with "
                                   "your own API key. Run that command directly; see trackpilot score-alphagenome "
                                   "--help"))
        return plan
    if it.action is None:
        if it.preview:
            text = _(lang, "只能展示已经明确的命令，但这句话没有说要做什么。请把要做的事写进请求，例如：\n"
                     "  trackpilot ask --preview \"检查 scores.tsv 和 measured.tsv\"",
                     "Only a command that is already clear can be shown, and this request does not say what to do. "
                     "Add it to the request, e.g.:\n  trackpilot ask --preview \"check scores.tsv and measured.tsv\"")
        else:
            text = _(lang, "没有看懂这个请求。", "This request was not understood.") + "\n" + _help_text(lang, ops)
        plan.questions.append(Question("request", text))
        return plan
    return _analysis(plan, ops, root)


def _analysis(plan, ops, root):
    it, lang = plan.intent, plan.intent.lang
    inputs, outputs, unknown, missing = {}, {}, [], []
    for ref in it.files:
        if ref.role in OUTPUT_ROLES:
            outputs.setdefault(ref.role, []).append(_join(root, ref.text))
            continue
        path = _existing(ref, root)
        if path is None:
            missing.append(ref)
            continue
        role = ref.role
        if role is None:
            kind = sniff(path)
            role = kind if kind in INPUT_ROLES else None
        if role is None:
            unknown.append(path)
        else:
            inputs.setdefault(role, []).append(path)

    cmd = it.action
    has_labels = bool(inputs.get("labels") or inputs.get("measured") or "labels" in it.roles)
    if cmd == "analyze":
        if len(it.goals) < 2 and has_labels:
            cmd = "predict"
            plan.notes.append(_(lang, "请求里有测量表，所以理解为预测（trackpilot predict）；如果是要在已测变异之外再选变异，"
                                "请写“再选 8 个变异”。",
                                "a measurement table is given, so this is read as predict; to choose more variants "
                                "besides the measured ones, say \"suggest 8 more variants\"."))
        else:
            cmd = None
            plan.questions.append(Question("goal", _(lang, "分析目标是什么？", "What is the goal of the analysis?"), [
                _(lang, "选出要测量的变异（trackpilot suggest）：例如“用 FILE 选 8 个要测的变异”",
                  "choose the variants to measure (trackpilot suggest): e.g. \"choose 8 variants to measure from "
                  "FILE\""),
                _(lang, "用测量值预测所有变异（trackpilot predict，需要测量表）：例如“用 FILE 和 measured.tsv 预测所有变异”",
                  "predict every variant from measured ones (trackpilot predict, needs a measurement table): e.g. "
                  "\"predict FILE with measured.tsv\"")]))

    unnamed_missing = [ref for ref in missing if ref.role is None]
    for ref in missing:
        role = ref.role or "file"
        near = candidates(root, ref.role) if ref.role in INPUT_ROLES else _data_files(root)
        plan.questions.append(Question(role, _(lang, f"找不到文件 {ref.text}（在 {root} 下）。请写出正确的文件名或路径"
                                               + ("；这里有：" if near else "。"),
                                               f"{ref.text} was not found (in {root}). Give the right name or path"
                                               + ("; here there are:" if near else ".")), near))

    # the inputs each command needs, in the order of its arguments
    need = ["predictions"]
    if cmd == "predict" or cmd == "validate" and has_labels or cmd is None and has_labels:
        need.append("labels")
    used = [p for ps in inputs.values() for p in ps] + [p for ps in outputs.values() for p in ps]
    chosen = {}
    for role in need:
        have = inputs.get(role, []) + (inputs.get("measured", []) if role == "labels" else [])
        if not have and unknown:
            have = [unknown.pop(0)]       # a file the request names, in the order of the command's arguments
            plan.notes.append(_(lang, f"{have[0]} 的内容看不出是哪种表，按它在请求里的顺序当作{ROLE_NAMES[role][0]}。",
                                f"{have[0]} does not show what it holds; taken as the {ROLE_NAMES[role][1]} from its "
                                f"place in the request."))
        if len(have) == 1:
            chosen[role] = have[0]
            continue
        if len(have) > 1:
            plan.questions.append(Question(role, _(lang, f"请求里有 {len(have)} 个文件像{ROLE_NAMES[role][0]}，用哪一个？",
                                                   f"{len(have)} files in the request look like a "
                                                   f"{ROLE_NAMES[role][1]}; which one?"), have))
            continue
        if any(ref.role == role for ref in missing) or unnamed_missing:
            continue                      # a file the request names is not found: never put another in its place
        found = candidates(root, role, exclude=used)
        if len(found) == 1:
            chosen[role] = found[0]
            plan.notes.append(_(lang, f"请求没有写{ROLE_NAMES[role][0]}的文件名；{found[0]} 是{_where(root, lang)}唯一的"
                                f"{ROLE_NAMES[role][0]}，所以用它。",
                                f"the request names no {ROLE_NAMES[role][1]}; {found[0]} is the only one "
                                f"{_where(root, 'en')}, so it is used."))
        elif found:
            n = it.counts.get(role)
            said = (_(lang, f"（请求里说有 {n} 个）", f" (the request says {n})") if n and n != len(found) else "")
            plan.questions.append(Question(role, _(lang, f"用哪个{ROLE_NAMES[role][0]}？{_where(root, lang)}有 "
                                                   f"{len(found)} 个候选{said}，请在请求里写出文件名：",
                                                   f"Which {ROLE_NAMES[role][1]}? There are {len(found)} candidates "
                                                   f"{_where(root, 'en')}{said}; name one in the request:"), found))
        else:
            plan.questions.append(Question(role, _(lang, f"缺少{ROLE_NAMES[role][0]}：{_where(root, lang)}没有找到，请在请求里"
                                                   "写出文件名或路径。",
                                                   f"No {ROLE_NAMES[role][1]} is given or found {_where(root, 'en')}: "
                                                   "name the file in the request.")))
    if cmd is None:
        return plan

    op = ops[cmd]
    values, given = {}, []
    roles = ROLE_DEST[cmd]
    for role, path in chosen.items():
        values[roles[role]] = path
    for role, paths in list(inputs.items()) + list(outputs.items()):
        if role in chosen or role == "measured" and "labels" in chosen and cmd != "suggest":
            continue
        dest = roles.get(role)
        if dest is None or dest in values:
            if not (role == "labels" and "labels" in chosen):
                plan.notes.append(_(lang, f"trackpilot {cmd} 不用{ROLE_NAMES[role][0]}，已忽略：{', '.join(paths)}",
                                    f"trackpilot {cmd} takes no {ROLE_NAMES[role][1]}; ignored: {', '.join(paths)}"))
            continue
        if len(paths) > 1:
            plan.questions.append(Question(role, _(lang, f"{ROLE_NAMES[role][0]}写哪一个？", f"Which "
                                                   f"{ROLE_NAMES[role][1]}?"), paths))
            continue
        values[dest] = paths[0]
    for path in unknown:
        plan.notes.append(_(lang, f"{path} 的内容看不出是哪种表，没有使用。", f"{path} does not show what it holds; not used."))
    for want in it.wants:
        if want in roles and roles[want] not in values:
            plan.questions.append(Question(want, _(lang, f"{ROLE_NAMES[want][0]}写到哪个文件？请在请求里写出文件名，例如"
                                                   f"“{ROLE_NAMES[want][0]}写到 {_example(want)}”。",
                                                   f"Which file should the {ROLE_NAMES[want][1]} be written to? Name "
                                                   f"it in the request, e.g. \"{want} to {_example(want)}\".")))

    for dest, (v, by, flag) in it.options.items():
        o = op.option(dest)
        if o is None:
            if by in ("flag", "service"):              # a flag, or the language service: refused, never ignored
                others = [c for c, x in ops.items() if x.option(dest) and c != cmd]
                plan.problems.append(_(lang, f"{flag} 不是 trackpilot {cmd} 的选项"
                                       + (f"（它属于 {', '.join(others)}）" if others else ""),
                                       f"{flag} is not an option of trackpilot {cmd}"
                                       + (f" (it belongs to {', '.join(others)})" if others else "")))
            else:
                plan.notes.append(_(lang, f"请求里的“{v}”像是 {dest} 的值，但 trackpilot {cmd} 没有这个选项，已忽略。",
                                    f"\"{v}\" looks like a value of {dest}, which trackpilot {cmd} does not have; "
                                    "ignored."))
            continue
        if o.kind != "flag":
            try:
                o.convert(v)
            except ValueError as e:
                plan.problems.append(_(lang, f"{o.name} 需要{KINDS[o.kind][0]}，请求里是 {v!r}（{e}）",
                                       f"{o.name} takes a {KINDS[o.kind][1]}; the request has {v!r} ({e})"))
                continue
        values[dest] = v
    for flag in it.unknown:
        close = _close(flag, [f for o in op.options for f in o.flags])
        plan.problems.append(_(lang, f"未知选项 {flag}：trackpilot {cmd} 没有这个选项"
                               + (f"，是不是 {' 或 '.join(close)}？" if close else "。")
                               + f"可用选项：{', '.join(o.name for o in op.options if not o.positional)}",
                               f"unknown option {flag}: trackpilot {cmd} has no such option"
                               + (f"; did you mean {' or '.join(close)}?" if close else ".")
                               + f" Its options: {', '.join(o.name for o in op.options if not o.positional)}"))
    for flag in it.missing_values:
        plan.problems.append(_(lang, f"{flag} 后面缺少值", f"{flag} needs a value"))
    ins = {os.path.normcase(os.path.abspath(str(values[d]))) for d in ("predictions", "labels", "measured", "pool")
           if d in values}
    for d in ("out", "posterior", "unmatched", "report", "record"):     # never write over an input table
        if d not in values:
            continue
        path = str(values[d])
        if os.path.normcase(os.path.abspath(path)) in ins or d in ("out", "posterior") and os.path.isfile(path) and \
                sniff(path) in ("predictions", "labels"):
            plan.problems.append(_(lang, f"{path} 是输入表，不能作为输出（会被覆盖）：请给输出另起一个文件名",
                                   f"{path} is an input table and would be overwritten as an output: give the output "
                                   "another name"))
    plan.command = cmd
    if plan.problems:
        plan.status = "error"
        return plan
    if plan.questions:
        return plan
    argv = [cmd] + [values[o.dest] for o in op.positionals if o.dest in values]
    for o in op.options:
        if o.positional or o.dest not in values:
            continue
        v = values[o.dest]
        if o.kind == "flag":
            argv.append(o.flag)
        elif str(v).startswith("-") and o.flag.startswith("--"):
            argv.append(f"{o.flag}={v}")
        else:
            argv += [o.flag, str(v)]
    from .cli import build_parser
    err = io.StringIO()
    try:
        with contextlib.redirect_stderr(err):
            plan.args = build_parser().parse_args(argv)
    except SystemExit:
        plan.status = "error"
        plan.problems.append(err.getvalue().strip().splitlines()[-1] if err.getvalue().strip() else "argparse error")
        return plan
    plan.argv, plan.given, plan.status = argv, list(values), "ready"
    return plan


def _where(root, lang):
    if not root or root == ".":
        return _(lang, "当前目录", "in the current folder")
    return _(lang, f"{root} 文件夹", f"in the folder {root}")


def _example(role):
    return {"report": "report.html", "record": "run.json", "posterior": "tracks.tsv"}.get(role, "out.tsv")


def _data_files(root):
    try:
        return [_join(root, n) for n in sorted(os.listdir(root or ".")) if DATA_FILE.search(n)]
    except OSError:
        return []


def _close(word, names):
    import difflib
    return difflib.get_close_matches(word, names, n=2, cutoff=0.6)


# ---- explaining an option -------------------------------------------------------------------------------------------
def _default_text(o, lang):
    if o.required:
        return _(lang, "必填", "required")
    v = o.default
    if v is None:
        return _(lang, "无（不填时由命令决定）", "none (the command decides when it is not given)")
    if v is False:
        return _(lang, "关", "off")
    if v == "":
        return _(lang, "空（不使用）", "empty (not used)")
    return str(v)


def _option_text(op_names, o, lang):
    flags = " / ".join(o.flags) if o.flags else o.dest.upper()
    where = ", ".join(op_names)
    lines = [f"{flags}  (trackpilot {where})"]
    if o.help:
        lines.append(f"  {o.help}")
    meta = _(lang, f"  类型：{KINDS[o.kind][0]}；默认值：{_default_text(o, lang)}",
             f"  type: {KINDS[o.kind][1]}; default: {_default_text(o, lang)}")
    if o.choices:
        meta += _(lang, f"；可选：{', '.join(map(str, o.choices))}", f"; choices: {', '.join(map(str, o.choices))}")
    lines.append(meta)
    return "\n".join(lines)


def _explain_option(plan, ops):
    it, lang = plan.intent, plan.intent.lang
    cmds = [c for c in it.commands if c in ops] or [c for c in ops if c != "ask"]
    blocks = []
    topics = [t for t in it.topics if t not in COLUMNS]
    for t in topics:
        hits = [(c, ops[c].option(t)) for c in cmds if ops[c].option(t)]
        if not hits and it.commands:                # the option exists, but not in the command named
            others = [c for c in ops if ops[c].option(t)]
            if others:
                plan.problems.append(_(lang, f"{t} 不是 trackpilot {', '.join(it.commands)} 的选项；"
                                       f"它属于 {', '.join(others)}。",
                                       f"{t} is not an option of trackpilot {', '.join(it.commands)}; it belongs to "
                                       f"{', '.join(others)}."))
                continue
        if not hits:
            flags = sorted({f for op in ops.values() for o in op.options for f in o.flags})
            close = _close(t, flags)
            plan.problems.append(_(lang, f"没有哪个命令有 {t} 这个选项" + (f"，是不是 {' 或 '.join(close)}？" if close
                                                                     else "。"),
                                   f"no command has the option {t}" + (f"; did you mean {' or '.join(close)}?" if close
                                                                     else ".")))
            continue
        groups = {}
        for c, o in hits:                           # the same option in several commands is shown once
            groups.setdefault((o.flags, o.help, o.kind, repr(o.default), o.required), (o, []))[1].append(c)
        for o, names in groups.values():
            blocks.append(_option_text(names, o, lang))
            plan.help_commands += [c for c in names if c not in plan.help_commands]
    if not topics:
        for c in (it.commands or [c for c in TARGETS]):
            op = ops[c]
            lines = [f"trackpilot {c}: {op.help}"]
            for o in op.options:
                lines.append(f"  {o.name:<22} {KINDS[o.kind][0 if lang == 'zh' else 1]}, "
                             + _(lang, "默认 ", "default ") + _default_text(o, lang))
            blocks.append("\n".join(lines))
            plan.help_commands.append(c)
    if plan.problems and not blocks:
        plan.status = "error"
        return plan
    plan.status = "answer"
    plan.answer = "\n\n".join(blocks)
    return plan


def _help_text(lang, ops):
    ex = _(lang, """ask 把一句话（中文或英文）对应到 trackpilot 的命令。能做的事和例子：
  检查文件      trackpilot ask "帮我检查 scores.tsv 和 measured.csv 能不能一起用"
  选要测的变异  trackpilot ask "用 scores.tsv 选 8 个要测的变异，锚点 K562，保存到 panel.tsv"
  预测          trackpilot ask "用 scores.tsv 和 measured.tsv 预测所有变异，报告写到 report.html"
  参数说明      trackpilot ask "--check-p 是什么意思"
  解释报告      trackpilot ask "解释上一次报告里的 checked_source"
默认只显示标准命令和输入输出摘要；--preview 只显示命令；--run 显示后运行。""",
           """ask maps one sentence (Chinese or English) to a trackpilot command. What it does, with examples:
  check files       trackpilot ask "check whether scores.tsv and measured.csv can be used together"
  choose variants   trackpilot ask "choose 8 variants to measure from scores.tsv, anchor K562, save to panel.tsv"
  predict           trackpilot ask "predict scores.tsv with measured.tsv, write the report to report.html"
  explain options   trackpilot ask "what does --check-p mean"
  explain a report  trackpilot ask "explain checked_source in the last report"
By default it shows the standard command and what goes in and out; --preview shows the command only; --run runs it.""")
    cmds = "\n".join(f"  trackpilot {c:<18} {ops[c].help}" for c in ops if c != "ask")
    return ex + "\n" + _(lang, "命令：\n", "Commands:\n") + cmds


# ---- explaining a report --------------------------------------------------------------------------------------------
def report_kind(path):
    """'report' (a TrackPilot HTML report), 'predictions' (a predict output with checked_source), 'record' (a run
    record of predict), or None."""
    low = path.lower()
    try:
        if re.search(r"\.html?$", low):
            with open(path, encoding="utf-8", errors="replace") as f:
                return "report" if "<title>TrackPilot report</title>" in f.read(4096) else None
        if low.endswith(".json"):
            with open(path, encoding="utf-8") as f:
                rec = json.load(f)
            return "record" if isinstance(rec, dict) and rec.get("trackpilot") and rec.get("command") == "predict" \
                else None
        if DATA_FILE.search(low):
            return "predictions" if "checked_source" in (_header(path) or []) else None
    except (OSError, ValueError):
        return None
    return None


def find_reports(root):
    """Reports in a folder and the folders right under it: HTML reports, else predict outputs, else run records."""
    root = root or "."
    folders = [root]
    try:
        folders += [_join(root, d) for d in sorted(os.listdir(root)) if os.path.isdir(_join(root, d))
                    and not d.startswith(".")]
    except OSError:
        pass
    found = {"report": [], "predictions": [], "record": []}
    for d in folders:
        try:
            names = sorted(os.listdir(d))
        except OSError:
            continue
        for n in names:
            p = _join(d, n) if d != root else _join(root, n)
            if os.path.isfile(p):
                k = report_kind(p)
                if k:
                    found[k].append(p)
    for k in ("report", "predictions", "record"):
        if found[k]:
            return found[k]
    return []


def report_state(path):
    """What a report, a predictions table or a run record says about checked_source and the applicability check."""
    kind = report_kind(path)
    st = dict(file=path, kind=kind)
    if kind == "report":
        with open(path, encoding="utf-8") as f:
            text = f.read()
        m = re.search(r"<code>checked_source</code> = <code>(\w+)</code>", text)
        if m:
            st["checked_source"] = m.group(1)
        m = re.search(r"Applicability check: P = ([0-9.]+)</b> with (\d+) measured variants \(threshold ([^;]+);", text)
        if m:
            st.update(p=float(m.group(1)), n_measured=int(m.group(2)), threshold=float(m.group(3)))
        m = re.search(r"<th>Measurements</th><td><code>(.*?)</code>, column <code>(.*?)</code>", text)
        if m:
            st.update(labels=html.unescape(m.group(1)), column=html.unescape(m.group(2)))
        m = re.search(r"<pre>(.*?)</pre>", text, re.S)
        if m:
            st["reproduce"] = html.unescape(m.group(1))
    elif kind == "record":
        with open(path, encoding="utf-8") as f:
            rec = json.load(f)
        r = rec.get("results", {})
        st.update(checked_source=r.get("checked_source"), p=r.get("applicability_check_p"),
                  threshold=r.get("check_p"), n_measured=r.get("n_measured"),
                  column=(rec.get("parameters") or {}).get("column"), reproduce=rec.get("reproduce"))
    elif kind == "predictions":
        df = pd.read_csv(path, sep=separator(path))
        values = sorted(set(df.checked_source.astype(str)))
        st["checked_source"] = values[0] if len(values) == 1 else ", ".join(values)
        if "measured" in df:
            st["n_measured"] = int(df.measured.notna().sum())
    return st


def _state_text(st, lang):
    src, p, t, m = st.get("checked_source"), st.get("p"), st.get("threshold"), st.get("n_measured")
    unit = _(lang, f"（测量列 {st['column']}）" if st.get("column") else "",
             f" (measurement column {st['column']})" if st.get("column") else "")
    if p is not None and t is not None:
        check_zh = f"适用性检查的 P = {p:.3f}（阈值 {t:g}" + (f"，{m} 个测量变异" if m is not None else "") + "）"
        check_en = f"the applicability check gave P = {p:.3f} (threshold {t:g}" + (
            f", {m} measured variants" if m is not None else "") + ")"
    else:
        check_zh, check_en = "适用性检查", "the applicability check"
    head = _(lang, f"{st['file']} 里 checked_source = {src}。", f"In {st['file']}, checked_source = {src}.")
    if src == "posterior_average":
        body = _(lang, f"{check_zh}，不大于阈值：测量值与轨道的吻合好于打乱后的测量值。所以 prediction_checked 就是 prediction，"
                 f"即所有轨道按你的测量值校准后的后验平均，单位与你的测量值相同{unit}。这说明有些轨道在这些变异上跟得上你的实验，"
                 "但它不是准确率：要估计未测变异的准确率，需要再测一些不在面板里的变异来比较。",
                 f"{check_en[0].upper() + check_en[1:]}, not above the threshold: the measurements fit the tracks "
                 f"better than shuffled measurements. So prediction_checked is prediction, the posterior average of all "
                 f"tracks calibrated to your measurements, on the scale of your measurements{unit}. This is evidence "
                 "that some tracks follow your assay on these variants, not an accuracy: to estimate that, measure a "
                 "few more variants outside the panel and compare.")
    elif src == "default_ranking_score":
        body = _(lang, f"{check_zh}，大于阈值：测量值与轨道的吻合并不比打乱后的测量值好。所以 prediction_checked 回退为不用测量值"
                 "的默认分数（prior_prediction：有锚点时是匹配轨道的平均，否则是所有轨道的平均），单位是标准化轨道单位，只能用来"
                 "给变异排序，不是校准后的效应大小。prediction 仍是后验平均，但这次检查没有证据表明它比默认分数好。测量变异少时"
                 "（例如 8 个）P 偏大很常见，回退更多表示“证据还不够”，而不是“没有信号”。",
                 f"{check_en[0].upper() + check_en[1:]}, above the threshold: the measurements fit the tracks no "
                 "better than shuffled measurements. So prediction_checked falls back to the label-free default "
                 "(prior_prediction: the mean of the anchor's tracks, else of all tracks), in standardised track "
                 "units: a ranking score, not a calibrated effect size. prediction still holds the posterior average, "
                 "but the check gives no evidence that it beats the default. With few measured variants (such as 8) "
                 "a large P is common: a fallback then means \"not enough evidence yet\" rather than \"no signal\".")
    else:
        body = _(lang, "这份文件没有写出 checked_source 的状态。", "This file does not state checked_source.")
    return head + body


def _explain_report(plan, root):
    it, lang = plan.intent, plan.intent.lang
    columns = [t for t in it.topics if t in COLUMNS]
    glossary = [f"{c}: {GLOSSARY[c][0 if lang == 'zh' else 1]}" for c in columns
                if c not in ("checked_source", "prediction_checked")]
    needs_state = not columns or any(c in ("checked_source", "prediction_checked") for c in columns)
    if not needs_state:
        plan.status, plan.answer = "answer", "\n".join(glossary)
        return plan
    named = []
    for ref in it.files:
        p = _existing(ref, root)
        if p is None:
            plan.questions.append(Question("report", _(lang, f"找不到 {ref.text}。请写出报告（report.html）、预测结果表"
                                                       "（含 checked_source 列）或运行记录（run.json）的文件名：",
                                                       f"{ref.text} was not found. Name the report (report.html), "
                                                       "the predictions table (with checked_source) or the run record "
                                                       "(run.json):"), find_reports(root)))
            return plan
        if report_kind(p) is None:
            plan.questions.append(Question("report", _(lang, f"{p} 不是 TrackPilot 的报告、预测结果表或运行记录。请换一个文件：",
                                                       f"{p} is not a TrackPilot report, predictions table or run "
                                                       "record. Name another file:"), find_reports(root)))
            return plan
        named.append(p)
    found = named or find_reports(root)
    general = _(lang, "checked_source 说明 prediction_checked 取自哪里：posterior_average 表示适用性检查通过，用后验平均；"
                "default_ranking_score 表示没通过，回退为默认排序分数（标准化轨道单位，不是效应大小）。",
                "checked_source says where prediction_checked comes from: posterior_average when the applicability "
                "check passes (the posterior average), default_ranking_score when it does not (the label-free default, "
                "a ranking score in standardised track units, not an effect size).")
    if not found:
        plan.questions.append(Question("report", general + "\n" + _(
            lang, f"{_where(root, lang)}及其子文件夹里没有找到 TrackPilot 报告。要解释哪一份？请在请求里写出文件名，例如"
            "“解释 trackpilot-demo/report.html 里的 checked_source”。",
            f"No TrackPilot report was found {_where(root, 'en')} or the folders in it. Which one should be explained? "
            "Name it in the request, e.g. \"explain checked_source in trackpilot-demo/report.html\".")))
        return plan
    if len(found) > 1:
        dated = sorted(found, key=lambda p: -os.path.getmtime(p))
        opts = [f"{p}  ({time.strftime('%Y-%m-%d %H:%M', time.localtime(os.path.getmtime(p)))})" for p in dated]
        plan.questions.append(Question("report", _(lang, f"找到 {len(found)} 份报告，要解释哪一份？请在请求里写出文件名"
                                                   "（按修改时间从新到旧）：",
                                                   f"{len(found)} reports were found; which one should be explained? "
                                                   "Name it in the request (newest first):"), opts))
        return plan
    st = report_state(found[0])
    plan.sources = [found[0]]
    lines = [_state_text(st, lang)] + glossary
    if st.get("reproduce"):
        lines.append(_(lang, f"生成它的命令（来自报告的运行记录）：\n  {st['reproduce']}",
                       f"The command that made it (from the report's run record):\n  {st['reproduce']}"))
    plan.status, plan.answer = "answer", "\n".join(lines)
    return plan


# ---- showing and running --------------------------------------------------------------------------------------------
def _validate_summary(plan, lang):
    """The field mapping that trackpilot validate finds (reads the files; writes nothing)."""
    from .validation import validate
    a = plan.args
    rep = validate(a.predictions, a.labels, column=a.column, anchor=a.anchor, anchor_biosamples=a.anchor_biosamples,
                   exclude=a.exclude, outputs=split_list(a.outputs), anchor_prior=a.anchor_prior)
    p, lab, m = rep.predictions, rep.labels, rep.matching
    lines = []
    if p.get("format") == "long":
        cols = _(lang, "ID 列 variant_id，轨道列 output_type|track_name|track_strand，分数列 raw_score",
                 "ids: variant_id; tracks: output_type|track_name|track_strand; scores: raw_score")
    elif p.get("format") == "wide":
        cols = _(lang, f"ID 列 {p.get('id_column')}（第一列），其余 {p.get('score_columns')} 列各是一条轨道的分数",
                 f"ids: {p.get('id_column')} (the first column); scores: the other {p.get('score_columns')} columns, "
                 "one per track")
    else:
        cols = ""
    if p:
        kind = {"long": _(lang, "长表", "long table"), "wide": _(lang, "宽表", "wide table")}.get(p.get("format"), "")
        sep = {"tab": _(lang, "制表符分隔", "tab-separated"),
               "comma": _(lang, "逗号分隔", "comma-separated")}.get(p.get("separator"), "")
        size = (_(lang, f"；{p['n_variants']} 个变异 × {p['n_tracks']} 条轨道（{p['n_tracks_usable']} 条可用）",
                  f"; {p['n_variants']} variants x {p['n_tracks']} tracks ({p['n_tracks_usable']} usable)")
                if "n_variants" in p else "")
        lines.append(_(lang, "预测表 ", "predictions ") + p["file"] + _(lang, "：", ": ")
                     + _(lang, "，", ", ").join(x for x in [kind, sep, p.get("compression", "")] if x)
                     + (_(lang, "；", "; ") + cols if cols else "") + size)
    if lab:
        if "column" in lab:
            lines.append(_(lang, f"测量表 {lab['file']}：效应列 {lab['column']}（{lab['column_reason']}）；读入 "
                           f"{lab['rows_read']} 行，{lab['n_values']} 行有值",
                           f"labels {lab['file']}: effect column {lab['column']} ({lab['column_reason']}); "
                           f"{lab['rows_read']} rows read, {lab['n_values']} with a value"))
        else:
            lines.append(_(lang, "测量表 ", "labels ") + lab["file"])
    if m:
        lines.append(_(lang, f"对应关系：{m['n_labels']} 个测量变异中 {m['n_matched']} 个在预测表里，{m['n_unmatched']} 个"
                       f"找不到；{m['n_valid']} 个有效测量",
                       f"matching: {m['n_matched']} of {m['n_labels']} measured variants are in the predictions, "
                       f"{m['n_unmatched']} not found; {m['n_valid']} valid measurements"))
    if rep.anchor:
        lines.append(_(lang, "基线：", "baseline: ") + rep.anchor["baseline"])
    lines.append(_(lang, f"检查结果：{len(rep.errors)} 个错误，{len(rep.warnings)} 个警告",
                   f"result: {len(rep.errors)} error(s), {len(rep.warnings)} warning(s)"))
    for i in rep.errors + rep.warnings:
        lines.append("  " + i.text().replace("\n", "\n  "))
    return lines


def _input_summary(plan, lang):
    """What each input file looks like from its first lines (suggest, predict)."""
    a, lines = plan.args, []
    rows = [("predictions", a.predictions)]
    if plan.command == "predict":
        rows.append(("labels", a.labels))
    elif getattr(a, "measured", ""):
        rows.append(("measured", a.measured))
    if getattr(a, "pool", ""):
        rows.append(("pool", a.pool))
    for role, path in rows:
        name = ROLE_NAMES[role][0 if lang == "zh" else 1]
        if not os.path.isfile(path):
            lines.append(f"{name} {path}" + _(lang, "：文件不存在", ": file not found"))
            continue
        cols = _header(path) or []
        size = os.path.getsize(path)
        if role == "predictions":
            what = (_(lang, "长表（variant_id、track_name、raw_score）", "long table (variant_id, track_name, raw_score)")
                    if "raw_score" in cols else
                    _(lang, f"宽表（第一列 {cols[0] if cols else '?'} 为 ID，其余 {max(len(cols) - 1, 0)} 列为轨道）",
                      f"wide table (ids in {cols[0] if cols else '?'}, {max(len(cols) - 1, 0)} track columns)"))
        elif role in ("labels", "measured") and len(cols) >= 2:
            col, why = label_column(cols, getattr(a, "column", None))
            what = _(lang, f"效应列 {col}（{why}）", f"effect column {col} ({why})")
        else:
            what = _(lang, "每行一个变异 ID", "one variant id per line")
        lines.append(f"{name} {path}" + _(lang, f"：{what}；{size:,} 字节", f": {what}; {size:,} bytes"))
    return lines


def _output_summary(plan, lang):
    a, lines = plan.args, []
    for dest in ("out", "posterior", "report", "record", "unmatched"):
        if not hasattr(a, dest) or (plan.command, dest) not in OUT_TEXT:
            continue
        path = getattr(a, dest)
        what = OUT_TEXT[(plan.command, dest)][0 if lang == "zh" else 1]
        if path:
            exists = _(lang, "（已存在，运行时会被覆盖）", " (exists: running replaces it)") if os.path.exists(path) else ""
            lines.append(f"{path}" + _(lang, "：", ": ") + f"{what}{exists}")
        elif dest == "out":
            lines.append(_(lang, f"{what}：打印到屏幕（标准输出）；要写文件，请在请求里加“保存到 FILE”",
                           f"{what}: printed to the screen (stdout); to write a file, add \"save to FILE\""))
    if not lines:
        lines.append(_(lang, "无：validate 只读文件，不写文件", "none: validate reads the files and writes nothing"))
    return lines


def _value_text(v, lang):
    if v is None:
        return _(lang, "无", "none")
    if v == "":
        return _(lang, "空", "empty")
    if v is True or v is False:
        return _(lang, "开", "on") if v else _(lang, "关", "off")
    return str(v)


def render(plan: Plan, mode="show") -> str:
    """The text ask prints: mode "show" (the command and a summary), "preview" (the command only) or "run"."""
    lang = plan.intent.lang
    out = []
    if plan.status == "ready":
        if mode == "preview":
            return plan.command_line
        out.append(_(lang, f"理解为：{GOALS[plan.command][0]}（trackpilot {plan.command}）",
                     f"Understood as: {GOALS[plan.command][1]} (trackpilot {plan.command})"))
        out.append(_(lang, "标准命令（复制后可直接运行，不需要 ask）：", "Standard command (copy it to run the same without "
                     "ask):"))
        out.append("  " + plan.command_line)
        if mode == "run":
            out += [_(lang, "提示：", "Note: ") + n for n in plan.notes]
            return "\n".join(out)
        out.append(_(lang, "输入：", "Inputs:"))
        summary = _validate_summary(plan, lang) if plan.command == "validate" else _input_summary(plan, lang)
        out += ["  " + s for s in summary]
        out.append(_(lang, "输出：", "Outputs:"))
        out += ["  " + s for s in _output_summary(plan, lang)]
        op = operations()[plan.command]
        out.append(_(lang, f"参数（* 来自你的请求，其余是 trackpilot {plan.command} 的默认值）：",
                     f"Arguments (* from your request; the others are the defaults of trackpilot {plan.command}):"))
        eff = plan.effective()
        for o in op.options:
            mark = "*" if o.dest in plan.given else " "
            out.append(f"  {mark} {o.name:<20} {_value_text(eff.get(o.dest), lang)}")
        out += [_(lang, "提示：", "Note: ") + n for n in plan.notes]
        out.append(_(lang, "没有运行任何命令，也没有写任何文件。要运行：加 --run，或直接运行上面的标准命令。",
                     "Nothing was run and no file was written. To run it: add --run, or run the standard command "
                     "above."))
        return "\n".join(out)
    if plan.status == "answer":
        out.append(plan.answer)
        if plan.help_commands:
            out.append(_(lang, "完整说明：", "Full help: ") + "; ".join(f"trackpilot {c} --help"
                                                                for c in plan.help_commands))
        if plan.sources:
            out.append(_(lang, "依据的文件：", "Read from: ") + ", ".join(plan.sources))
        out += [_(lang, "提示：", "Note: ") + p for p in plan.problems + plan.notes]
        return "\n".join(out)
    if plan.problems:
        out.append(_(lang, "无法确定要运行的命令，没有运行任何命令：", "The request cannot be run as it is; nothing was run:"))
        out += ["  - " + p for p in plan.problems]
    if plan.questions:
        if plan.command and plan.status == "ask":
            out.append(_(lang, f"理解为：{GOALS[plan.command][0]}（trackpilot {plan.command}），但还缺信息，没有运行任何命令：",
                         f"Understood as: {GOALS[plan.command][1]} (trackpilot {plan.command}), but something is "
                         "missing; nothing was run:"))
        elif plan.intent.action not in (None,):
            out.append(_(lang, "还缺信息，没有运行任何命令：", "Something is missing; nothing was run:"))
        for i, q in enumerate(plan.questions, 1):
            out.append(f"  {i}. {q.text}" if len(plan.questions) > 1 or plan.intent.action else q.text)
            out += [f"       - {o}" for o in q.options]
        if plan.intent.action:
            out.append(_(lang, "补上缺的信息后再问一次（一句话写全）。", "Ask again with the missing piece in the sentence."))
    out += [_(lang, "提示：", "Note: ") + n for n in plan.notes]
    return "\n".join(out)


def execute(plan: Plan) -> int:
    """Run the command: the function trackpilot <command> calls, with the same parsed arguments."""
    try:
        plan.args.func(plan.args)
    except SystemExit as e:
        return e.code if isinstance(e.code, int) else 1
    return 0


def _service_configured():
    from .config import ConfigError, load_config
    try:
        return load_config() is not None
    except ConfigError:
        return False


def ask(text, mode="show", root=None, llm=False) -> int:
    """trackpilot ask: show (default), preview or run the command one sentence asks for. Returns the exit status:
    0 when shown, answered or run without error, 2 when something must be added first or the request cannot be run,
    3 when the language service (llm=True) could not be used, else the command's own status.

    With llm=True the sentence is read by the configured language service (llm.py) instead of the local rules; its
    reading goes through the same checks. If the service cannot be used, nothing is run: ask says why and shows the
    local rules' reading of the request."""
    it = parse(text)
    plan = failure = None
    if llm:
        from .llm import plan_with_service
        plan, failure = plan_with_service(text, it, root)
    if plan is None:
        plan = resolve(it, root)
        if not llm and it.action is None and _service_configured():
            plan.notes.append(_(it.lang, "本地规则没有看懂这句话。已经配置了语言服务，可以加 --llm 让它来理解：只发送这句话（文件名换成代号）"
                                "和参数定义，理解结果同样经过核对。",
                                "the local rules did not understand this request. A language service is configured: "
                                "add --llm to let it read the request (only the sentence, with file names replaced by "
                                "aliases, and the option definitions are sent; its reading is checked the same way)."))
    if plan.intent.preview:
        mode = "preview"            # the sentence itself asks for the command only (it wins over --run)
    elif plan.intent.run and mode == "show":
        mode = "run"                # --run written inside the sentence
    if failure is not None:
        lang = it.lang
        print(_(lang, "语言服务不可用：", "The language service could not be used: ") + failure.text(lang), flush=True)
        print(_(lang, "没有运行任何命令。下面是本地规则对这句话的理解，只供参考，没有运行：",
                "Nothing was run. This is how the local rules read the request, for reference only; it was not run:"),
              flush=True)
        text = render(plan, "preview" if mode == "preview" else "show")
        if plan.status == "ready" and mode != "preview":
            text = text.rsplit("\n", 1)[0] + "\n" + _(lang, "要运行：直接运行上面的标准命令，或去掉 --llm 再问一次。",
                                                    "To run it: run the standard command above, or ask again without "
                                                    "--llm.")
        print(text, flush=True)
        return 3
    stream = sys.stderr if mode == "run" and plan.status == "ready" else sys.stdout
    print(render(plan, mode), file=stream, flush=True)
    if plan.status == "answer":
        return 0
    if plan.status != "ready":
        return 2
    return execute(plan) if mode == "run" else 0
