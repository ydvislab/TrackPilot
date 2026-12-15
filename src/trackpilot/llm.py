"""trackpilot ask --llm: the optional language service, used only when the request says --llm.

The service only reads the sentence: it returns a structured intent (JSON), which goes through the same checks as the
local rules (dispatch.resolve and the argparse parser), so it can name only operations, options and files that exist
and never runs anything itself. What is sent: the request with every file and folder name replaced by an alias
(FILE1, FOLDER1, ...) and the definitions of the options. Tables, measured values, reports and real paths stay on this
computer. The key is read from the environment variable named in the configuration (config.py), sent only in the
Authorization header, and never printed, logged or written.

Protocol: OpenAI-compatible chat completions (POST <url>/chat/completions), which hosted services and local servers
(e.g. Ollama, vLLM) offer. Standard library only: the base install gains no dependency.

When the service cannot be reached, refuses the key, times out or answers with something unusable, nothing is run:
ask says why and shows what the local rules make of the request. It never switches to another service or file.
"""
from __future__ import annotations

import json
import os
import re
import socket
import time
import urllib.error
import urllib.request
from urllib.parse import urlparse

from .config import LOCAL_HOSTS, ConfigError, load_config
from .intent import COLUMNS, INPUT_ROLES, OUTPUT_ROLES, WANTS, FileRef, Intent, parse
from .operations import operations

ACTIONS = ("validate", "suggest", "predict", "analyze", "explain_option", "explain_report", "help", "unsupported")
ROLES = INPUT_ROLES + OUTPUT_ROLES
TARGETS = ("validate", "suggest", "predict")
FILE_ARGS = set(ROLES)                               # arguments whose value is a file: given as files, not options
NOT_OPTIONS = {"run", "preview", "func", "parser", "request"}

RULES = """You turn one request about the TrackPilot command-line tool into JSON. You never run anything.
The request may be in Chinese or English (or both). File names in it were replaced by aliases FILE1, FILE2, ...;
folder names by FOLDER1, FOLDER2, ... The tool, not you, writes every message the user sees, in the user's language:
answer with one JSON object and nothing else, with these keys:
  "action": one of validate, suggest, predict, analyze, explain_option, explain_report, help, unsupported.
     validate: check the input files without running an analysis. suggest: choose the variants to measure.
     predict: predict every variant from measured ones. analyze: an analysis whose goal the request does not state.
     explain_option: a question about an option. explain_report: a question about a report or one of its columns.
     help: what the tool can do. unsupported: anything else (scoring regions with AlphaGenome, the demo, other tasks).
  "goals": for analyze, the goals the request mentions: a subset of ["suggest", "predict"].
  "files": [{"alias": "FILE1", "role": ROLE}, ...] for every file alias in the request. ROLE is one of
     predictions (the table of model scores), labels (the measured effects), measured (variants already measured,
     for choosing a further round), pool (the variants that can be measured), out (the main output file),
     posterior (the table of track weights), report (the HTML report), record (the JSON run record),
     unmatched (where validate writes the ids it cannot match), or null when the request does not say.
  "options": {DEST: VALUE} for the options the request states, DEST from the list at the end. Leave out the rest.
  "topics": for a question, the option DESTs or report columns it is about.
  "commands": for a question about options, the commands it names (validate, suggest, predict).
  "wants": outputs the request asks for without a file name: any of "report", "record", "posterior".
  "preview": true when the request asks only to see the command, not to run it.
Use only the aliases, actions, roles and DESTs given here; never invent a file, an option or a value. When something
is unclear, leave it out: the tool asks the user for it. Write numbers as digits (八个, eight -> 8)."""

TERMS = [   # (role or DEST, Chinese words, English words)
    ("predictions", "预测表、分数表、打分结果、模型预测", "predictions, scores, score table"),
    ("labels", "测量表、测量值、实验结果、效应值、标签", "measurements, measured effects, labels"),
    ("measured", "已经测过的、上一轮测的（为再选一轮）", "already measured, the first round (to choose more)"),
    ("pool", "候选、可以测的变异", "pool, candidates, the variants that can be measured"),
    ("out", "保存到、输出到、结果写到、面板写到", "save to, write to, output"),
    ("posterior", "后验表、轨道权重", "posterior, track weights"),
    ("report", "报告", "report"),
    ("record", "运行记录", "run record"),
    ("k", "选几个、挑 N 个、N 个变异", "N variants, a panel of N"),
    ("anchor", "锚点、细胞类型、细胞系", "anchor, cell type, cell line"),
    ("exclude", "排除、去掉", "exclude, leave out"),
    ("check_p", "检验阈值、P 值阈值", "check threshold, P threshold"),
]

EXAMPLES = [   # (the request as sent, the answer); test_llm checks that each answer passes the tool's checks
    ("帮我检查 FILE1 和 FILE2 能不能一起用",
     {"action": "validate", "files": [{"alias": "FILE1", "role": "predictions"},
                                      {"alias": "FILE2", "role": "labels"}]}),
    ("pick eight variants to measure from FILE1 for K562 cells and save the panel to FILE2",
     {"action": "suggest", "files": [{"alias": "FILE1", "role": "predictions"}, {"alias": "FILE2", "role": "out"}],
      "options": {"k": 8, "anchor": "K562"}}),
    ("第一轮测了 FILE2，再从 FILE1 里挑 5 个，不要 dermis 的轨道",
     {"action": "suggest", "files": [{"alias": "FILE1", "role": "predictions"},
                                     {"alias": "FILE2", "role": "measured"}],
      "options": {"k": 5, "exclude": "dermis"}}),
    ("use FILE1 and the measurements in FILE2 to predict every variant, with a report",
     {"action": "predict", "files": [{"alias": "FILE1", "role": "predictions"},
                                     {"alias": "FILE2", "role": "labels"}], "wants": ["report"]}),
    ("用 FILE1 和 FILE2 预测所有变异，结果写到 FILE3，只给我命令",
     {"action": "predict", "files": [{"alias": "FILE1", "role": "predictions"}, {"alias": "FILE2", "role": "labels"},
                                     {"alias": "FILE3", "role": "out"}], "preview": True}),
    ("帮我分析一下 FILE1", {"action": "analyze", "files": [{"alias": "FILE1", "role": "predictions"}]}),
    ("predict 的检验阈值是什么意思", {"action": "explain_option", "topics": ["check_p"], "commands": ["predict"]}),
    ("what does checked_source mean in FILE1",
     {"action": "explain_report", "files": [{"alias": "FILE1", "role": "report"}], "topics": ["checked_source"]}),
    ("score chr11:5227000-5228000 with AlphaGenome", {"action": "unsupported"}),
]


def system_prompt(ops=None):
    """The system message: the rules, the words for each role and option, worked examples, and the commands and their
    options as the parser defines them (so the service sees the options of this version of TrackPilot)."""
    terms = "\n".join(f"  {k}: {zh} / {en}" for k, zh, en in TERMS)
    examples = "\n".join(f"  {json.dumps({'request': r}, ensure_ascii=False)}\n  -> {json.dumps(a, ensure_ascii=False)}"
                         for r, a in EXAMPLES)
    return (RULES + "\n\nWords for the roles and options, Chinese / English:\n" + terms
            + "\n\nExamples (request -> answer):\n" + examples
            + "\n\nCommands, the file roles each takes, and their options:\n"
            + json.dumps(option_table(ops), ensure_ascii=False, default=str))


class ServiceError(Exception):
    """The language service could not be used. kind: config, key, auth, timeout, network, http or response."""

    def __init__(self, kind, zh, en):
        super().__init__(en)
        self.kind, self.zh, self.en = kind, zh, en

    def text(self, lang):
        return self.zh if lang == "zh" else self.en


def _scrub(text, key):
    return text.replace(key, "***") if key else text


# ---- the request ---------------------------------------------------------------------------------------------------
def option_table(ops=None):
    """What the service is told about each command: its options (not the file arguments), as the parser defines them."""
    ops = ops or operations()
    out = {}
    for c in TARGETS:
        op = ops[c]
        rows = []
        for o in op.options:
            if o.positional or o.dest in FILE_ARGS or o.dest in NOT_OPTIONS:
                continue
            row = dict(dest=o.dest, flag=o.flag, type=o.kind, default=o.default, help=o.help)
            if o.choices:
                row["choices"] = list(o.choices)
            rows.append(row)
        out[c] = dict(help=op.help, files=sorted(r for r, d in _role_dest(c).items()), options=rows)
    return out


def _role_dest(cmd):
    from .dispatch import ROLE_DEST
    return ROLE_DEST[cmd]


TOKEN = re.compile(r"(?<![A-Za-z0-9_.+\-~@/\\:])[A-Za-z0-9_.+\-~@/\\:]+")


def _pathlike(tok):
    """A word that may name a file or a folder the local rules did not take as one: it is sent as an alias too."""
    if "://" in tok:
        return True
    if "/" in tok or "\\" in tok:
        return bool(re.match(r"[A-Za-z]:|[/\\~.]", tok) or tok[-1] in "/\\" or "." in re.split(r"[/\\]", tok)[-1])
    return bool(re.fullmatch(r"[A-Za-z0-9_+\-~@][A-Za-z0-9_.+\-~@]*\.[A-Za-z][A-Za-z0-9]{1,7}", tok))


def _replace(text, name, alias):
    rx = re.compile(rf"(?<![A-Za-z0-9_.\-/\\]){re.escape(name)}(?![A-Za-z0-9_\-/\\]|\.[A-Za-z0-9])")
    return rx.sub(alias, text)


def build_request(text, local, root=None, ops=None):
    """The messages to send, the files by alias ({"FILE1": FileRef, ...}, in the order of the sentence) and the
    request as sent. Every file and folder name is replaced by an alias; nothing else about the files is sent."""
    from .dispatch import _join, _root
    base = _root(local, root)

    def name(ref):                        # the reading of the name that exists (as dispatch takes it), else the name
        for n in [ref.text, *ref.readings]:
            if n and os.path.exists(_join(base, n)):
                return n
        return ref.text
    refs = list(local.files)
    known = {n for r in refs for n in [r.text, *r.readings] if n} | set(local.folders)
    for m in TOKEN.finditer(text):                    # names the local rules did not read as files: aliased too
        tok = m.group(0).rstrip(".:")
        if tok and _pathlike(tok) and not any(tok in n for n in known):
            refs.append(FileRef(tok, by="alias"))
            known.add(tok)

    def first(ref):
        at = [text.find(n) for n in [ref.text, *ref.readings] if n and n in text]
        return min(at) if at else len(text)
    refs.sort(key=first)                             # FILE1 is the first file of the sentence
    files = {f"FILE{i}": r for i, r in enumerate(refs, 1)}
    pairs = [(name(r), a) for a, r in files.items()]
    pairs += [(f, f"FOLDER{i}") for i, f in enumerate(local.folders, 1)]
    sent = text
    for name, alias in sorted(pairs, key=lambda p: len(p[0]), reverse=True):
        sent = _replace(sent, name, alias)
    system = system_prompt(ops)
    user = json.dumps({"request": sent, "files": list(files)}, ensure_ascii=False)
    return [{"role": "system", "content": system}, {"role": "user", "content": user}], files, sent


# ---- the service ---------------------------------------------------------------------------------------------------
def chat(llm, messages):
    """POST <url>/chat/completions; returns (the answer's text, seconds). ServiceError on any failure."""
    key = ""
    if llm["key_env"]:
        key = os.environ.get(llm["key_env"], "")
        if not key:
            raise ServiceError("key", f"环境变量 {llm['key_env']} 没有设置。先在终端里设置它；密钥只从这个变量读取，不写进任何文件。",
                               f"the environment variable {llm['key_env']} is not set. Set it in the shell first; the "
                               "key is read only from there and never written to a file.")
    body = json.dumps({"model": llm["model"], "messages": messages, "temperature": 0}).encode("utf-8")
    headers = {"Content-Type": "application/json"}
    if key:
        headers["Authorization"] = f"Bearer {key}"
    url = llm["url"] + "/chat/completions"
    req = urllib.request.Request(url, data=body, headers=headers, method="POST")
    host = urlparse(url).hostname or url
    local = host in LOCAL_HOSTS
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({})) if local else urllib.request.build_opener()
    t0 = time.time()
    try:
        with opener.open(req, timeout=llm["timeout"]) as r:
            raw = r.read()
    except urllib.error.HTTPError as e:
        code = e.code
        if code in (401, 403):
            raise ServiceError("auth", f"服务拒绝了密钥（HTTP {code}）：检查环境变量 {llm['key_env'] or '（未设置）'} 里的密钥是否属于 "
                               f"{host}。", f"the service refused the key (HTTP {code}): check that the key in "
                               f"{llm['key_env'] or '(none)'} belongs to {host}.") from None
        if code == 404:
            raise ServiceError("http", f"服务地址不对（HTTP 404）：{url} 不存在。OpenAI 兼容服务的地址通常以 /v1 结尾。",
                               f"wrong service address (HTTP 404): {url} does not exist. OpenAI-compatible addresses "
                               "usually end in /v1.") from None
        if code == 429:
            raise ServiceError("http", "服务说请求太多或额度已用完（HTTP 429），请稍后再试。",
                               "the service reports too many requests or no quota left (HTTP 429); try later.") \
                from None
        raise ServiceError("http", f"服务返回错误 HTTP {code}。", f"the service answered with HTTP {code}.") from None
    except (TimeoutError, socket.timeout):
        raise ServiceError("timeout", f"服务在 {llm['timeout']:g} 秒内没有回答（超时）。可以稍后再试，或用 "
                           "trackpilot config init --overwrite --timeout 加大等待时间。",
                           f"the service did not answer within {llm['timeout']:g} s (timeout). Try later, or raise it "
                           "with trackpilot config init --overwrite --timeout.") from None
    except urllib.error.URLError as e:
        if isinstance(e.reason, (TimeoutError, socket.timeout)):
            raise ServiceError("timeout", f"服务在 {llm['timeout']:g} 秒内没有回答（超时）。",
                               f"the service did not answer within {llm['timeout']:g} s (timeout).") from None
        reason = _scrub(str(e.reason), key)
        raise ServiceError("network", f"连不上 {host}（{reason}）：检查网络和服务地址。",
                           f"cannot reach {host} ({reason}): check the network and the address.") from None
    except OSError as e:
        reason = _scrub(str(e), key)
        raise ServiceError("network", f"连不上 {host}（{reason}）。", f"cannot reach {host} ({reason}).") from None
    seconds = time.time() - t0
    try:
        content = json.loads(raw.decode("utf-8"))["choices"][0]["message"]["content"]
        if not isinstance(content, str):
            raise TypeError
    except (ValueError, KeyError, IndexError, TypeError, UnicodeDecodeError):
        raise ServiceError("response", "服务的回答不是 OpenAI 兼容的对话格式（choices[0].message.content）。",
                           "the answer is not an OpenAI-compatible chat completion (choices[0].message.content).") \
            from None
    return content, seconds


def check_connection(llm):
    """trackpilot config check: one short request; returns (seconds, the start of the answer)."""
    content, seconds = chat(llm, [{"role": "user", "content": "Reply with the single word OK."}])
    return seconds, content.strip()[:60]


def read_answer(content):
    """The JSON object in the service's answer (code fences and text around it are dropped)."""
    a, b = content.find("{"), content.rfind("}")
    try:
        obj = json.loads(content[a:b + 1]) if a >= 0 and b > a else None
    except ValueError:
        obj = None
    if not isinstance(obj, dict):
        raise ServiceError("response", "服务没有按要求回答一个 JSON 对象。", "the service did not answer with a JSON object.")
    return obj


# ---- the answer, checked -------------------------------------------------------------------------------------------
def to_intent(obj, local, files, ops=None):
    """The service's answer as an Intent (as the local rules make one), and the problems that refuse it outright."""
    ops = ops or operations()
    lang = local.lang
    problems = []

    def say(zh, en):
        problems.append(zh if lang == "zh" else en)

    it = Intent(text=local.text, lang=lang, roles=list(local.roles), counts=dict(local.counts),
                folders=list(local.folders), run=local.run)     # running is asked only by the user, never the service
    action = obj.get("action")
    if action not in ACTIONS:
        say(f"语言服务给出的操作 {action!r} 不是 ask 能做的操作（{', '.join(ACTIONS)}），已拒绝。",
            f"the service answered with the operation {action!r}, which ask does not have ({', '.join(ACTIONS)}); "
            "refused.")
    else:
        it.action = action
    it.goals = [g for g in (obj.get("goals") or []) if g in ("suggest", "predict")]

    given = {}
    for f in obj.get("files") or []:
        if not isinstance(f, dict):
            continue
        alias, role = f.get("alias"), f.get("role")
        if alias not in files:
            say(f"语言服务提到了请求里没有的文件 {alias!r}，已拒绝：ask 只用你写出的文件。",
                f"the service named the file {alias!r}, which is not in the request; refused: ask uses only the files "
                "you name.")
            continue
        if role is not None and role not in ROLES:
            say(f"语言服务给 {alias} 的角色 {role!r} 不存在，已拒绝。", f"the service gave {alias} the role {role!r}, which "
                "does not exist; refused.")
            continue
        given[alias] = role

    dest_flag, flag_dest = {}, {}
    for op in ops.values():
        for o in op.options:
            dest_flag.setdefault(o.dest, o.flag or o.dest)
            for fl in o.flags:
                flag_dest.setdefault(fl, o.dest)

    for key, value in (obj.get("options") or {}).items():
        dest = flag_dest.get(key, key)
        if dest in ("preview",):
            it.preview = it.preview or bool(value)
            continue
        if dest in NOT_OPTIONS:
            continue                                         # never "run": only the user asks to run
        if isinstance(value, str) and value in files:        # a file given as an option value
            if dest in FILE_ARGS:
                given[value] = dest
                continue
            say(f"语言服务把文件 {value} 当成了 {dest} 的值，已拒绝。", f"the service gave the file {value} as the value of "
                f"{dest}; refused.")
            continue
        if dest in FILE_ARGS:
            say(f"语言服务给 {dest} 的值 {value!r} 不是请求里的文件，已拒绝。", f"the service gave {dest} the value {value!r}, "
                "which is not a file of the request; refused.")
            continue
        if dest not in dest_flag:
            it.unknown.append("--" + str(dest).replace("_", "-"))
            continue
        if value is None or value is False:
            continue
        if isinstance(value, list):
            value = ";".join(map(str, value))
        it.options[dest] = (value if value is True else str(value), "service", dest_flag[dest])

    for alias, ref in files.items():          # the files of the request (in its order), with the service's roles
        if ref.by == "alias" and alias not in given:
            continue                          # a word that looked like a name, which the service did not take as a file
        role = given[alias] if given.get(alias) is not None else ref.role
        it.files.append(FileRef(ref.text, role, ref.quoted, "service" if alias in given else ref.by,
                                list(ref.readings)))
    known = set(dest_flag) | set(flag_dest) | set(COLUMNS)
    it.topics = [t for t in (obj.get("topics") or []) if isinstance(t, str) and t in known]
    it.commands = [c for c in (obj.get("commands") or []) if c in TARGETS] or list(local.commands)
    it.wants = [w for w in (obj.get("wants") or []) if w in WANTS]
    it.preview = it.preview or local.preview or bool(obj.get("preview"))
    return it, problems


def plan_with_service(text, local, root=None, cfg=None, ops=None):
    """(plan, None) from the service's answer, or (None, ServiceError) when the service could not be used."""
    from .dispatch import Plan, resolve
    ops = ops or operations()
    try:
        cfg = cfg or load_config()
    except ConfigError as e:
        return None, ServiceError("config", f"语言服务的配置不能用：{e}", f"the language-service configuration cannot be "
                                  f"used: {e}")
    if cfg is None:
        return None, ServiceError("config", "还没有配置语言服务。先运行 trackpilot config init --url 地址 --model 模型名"
                                  "（见 trackpilot config init --help）。",
                                  "no language service is configured. Run trackpilot config init --url ADDRESS --model "
                                  "NAME first (see trackpilot config init --help).")
    llm = cfg["llm"]
    messages, files, sent = build_request(text, local, root, ops)
    try:
        content, seconds = chat(llm, messages)
        obj = read_answer(content)
    except ServiceError as e:
        return None, e
    it, problems = to_intent(obj, local, files, ops)
    plan = Plan(it, status="error", problems=problems) if problems else resolve(it, root, ops)
    names = "，".join(f"{a} = {r.text}" for a, r in files.items())
    names_en = ", ".join(f"{a} = {r.text}" for a, r in files.items())
    plan.notes.insert(0, (f"这句话由语言服务（{llm['model']}，{seconds:.1f} 秒）解析，结果和本地规则一样经过核对。发送的只有参数定义和这句话："
                          f"“{sent}”" + (f"（{names}，真实文件名没有发送）" if files else "") + "。")
                      if local.lang == "zh" else
                      (f"read by the language service ({llm['model']}, {seconds:.1f} s) and checked as the local "
                       f"rules' reading is. Only the option definitions and this sentence were sent: \"{sent}\""
                       + (f" ({names_en}; the real file names were not sent)" if files else "") + "."))
    return plan, None


def main(argv=None):
    """python -m trackpilot.llm "request": print what trackpilot ask --llm would send for it. Nothing is sent."""
    import sys
    text = " ".join(sys.argv[1:] if argv is None else argv).strip()
    if not text:
        print('usage: python -m trackpilot.llm "the request" (prints what ask --llm would send; sends nothing)')
        return 2
    messages, files, sent = build_request(text, parse(text))
    print("# Nothing was sent. trackpilot ask --llm would send these two messages (and the model name):")
    for m in messages:
        print(f"\n--- {m['role']} ---\n{m['content']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
