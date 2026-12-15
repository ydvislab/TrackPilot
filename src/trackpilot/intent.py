"""trackpilot ask, step 1: one sentence, in Chinese or English, to a structured intent (local rules, no language service).

parse(text) reads the text only: it opens no file and runs nothing. It returns an Intent that says what the sentence
asks for (the action), the files it names and the role the sentence gives each, the options it states, the topic of a
question, and whether only the command should be shown. dispatch.py checks the intent against the files and against
the list of operations (operations.py, read from the argparse parser) and calls the existing Python entry points.

Actions: validate, suggest, predict, analyze (an analysis whose goal the sentence does not state), explain_option,
explain_report, help, unsupported, or None when nothing is recognised. The rules cover frequent fixed expressions;
anything else is left out of the intent rather than guessed.
"""
from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field

from .operations import all_flags, operations

CJK = "\u3400-\u9fff\uf900-\ufaff"
HAS_CJK = re.compile(f"[{CJK}]")
PH = re.compile("\ue000(\\d+)\ue001")                     # a quoted text, taken out of the sentence
FILE_MARK = "\ue002"                                       # where a file name was
EXT = r"\.(?:tsv|csv|txt|tab|html?|json)(?:\.(?:gz|bz2|zip|xz|zst))?"
NOT_PATH = "\\s\"“”‘’「」『』，。；、！？：（）【】《》<>|*?,;=()\ue000\ue001\ue002"
FILE_RE = re.compile(f"[^{NOT_PATH}]+?{EXT}(?![A-Za-z0-9_])", re.I)
ASCII_TAIL = re.compile(f"[A-Za-z0-9_.+\\-~@/\\\\:]*{EXT}$", re.I)
QUOTED = re.compile("\"([^\"]*)\"|“([^”]*)”|‘([^’]*)’|「([^」]*)」|『([^』]*)』|`([^`]*)`"
                    "|(?<![A-Za-z0-9])'([^']+)'(?![A-Za-z0-9])")
FLAG_RE = re.compile(r"(?<![A-Za-z0-9_\-])(--?[A-Za-z][A-Za-z0-9_\-]*)(?:=(\S+))?")
NEXT_TOKEN = re.compile("\\s*(\ue000\\d+\ue001|[^\\s，。；、！？：（）\ue002]+)")
CLAUSE = re.compile(r"[，。；;,!?！？\n]")
VALUE = "\ue000\\d+\ue001|[A-Za-z0-9_][A-Za-z0-9_.+\\-;,/|:\\\\]*"
ASCII_VALUE = "\ue000\\d+\ue001|[A-Za-z0-9_][A-Za-z0-9_.+\\-]*"
NUMBER = r"-?\d+(?:\.\d+)?(?:[eE]-?\d+)?"
NUM_CN = r"\d+|[一二两三四五六七八九十]{1,3}"
EN_NUMBERS = dict(one=1, two=2, three=3, four=4, five=5, six=6, seven=7, eight=8, nine=9, ten=10, eleven=11,
                  twelve=12, fifteen=15, sixteen=16, twenty=20)
NUM_EN = r"\d+|" + "|".join(EN_NUMBERS)
CN_DIGITS = dict(zip("零一二两三四五六七八九", [0, 1, 2, 2, 3, 4, 5, 6, 7, 8, 9]))
SAID = r"(?:是|为|用|设为|设成|取|=|:|：|\bis\b|\bof\b|\bto\b)?"

INPUT_ROLES = ("predictions", "labels", "measured", "pool")
OUTPUT_ROLES = ("out", "posterior", "report", "record", "unmatched")
FILE_DESTS = set(INPUT_ROLES[2:] + OUTPUT_ROLES)           # options whose value is a file

# words next to a file name that say its role (the nearest one counts; a longer one wins a tie)
ROLE_WORDS = [
    ("measured", r"已经测(?:过|了|量)?的?|已测(?:量)?的?|已有的?测量|第一轮|上一轮|already measured|first[- ]round|"
                 r"previous round|measured so far"),
    ("pool", r"候选池|候选变异|候选|可测的|能测的|只能测|\bpool\b|candidates?"),
    ("unmatched", r"没匹配上?的?|未匹配的?|匹配不上的?|找不到的|unmatched(?: ids)?"),
    ("posterior", r"后验|轨道权重|权重表|posterior|track weights"),
    ("report", r"报告|\breport\b"),
    ("record", r"运行记录|记录|\brecord\b"),
    ("out", r"保存到|保存为|保存成|保存在|存到|存为|写到|写入|写成|输出到|输出为|输出成|导出到|导出为|放到|"
            r"\bsaved? (?:it |them |the \w+ )?(?:to|as|in)\b|\bwrite (?:it |them |the \w+ )?(?:to|into)\b|"
            r"\boutput (?:to|as)\b|\binto\b"),
    ("predictions", r"预测表|预测文件|预测矩阵|预测分数|预测数据|预测值|评分表|分数表|分数文件|"
                    r"\bpredictions?(?: file| table| matrix)?\b|predicted effects|\bscores?(?: file| table)?\b"),
    ("labels", r"测量表|测量文件|测量值|测量结果|测量数据|实测值?|实验数据|实验结果|标签文件|标签|效应表|"
               r"\bmeasurements?(?: file| table)?\b|\bmeasured(?: effects| values| file| table)?\b|"
               r"\blabels?(?: file| table)?\b|\beffects? file\b"),
]
ROLE_RE = [(role, re.compile(rx, re.I)) for role, rx in ROLE_WORDS]

CHECK = re.compile(r"检查|核对|校验|验证|检验|能不能用|能否使用|可不可以用|能不能一起用|能否一起用|能否对应|能不能对应|"
                   r"对得上|对不上|对应关系|\bcheck\b|\bvalidate\b|\bverify\b|\bvalidation\b|can (?:i|we) use|"
                   r"be used together|work together|ids? match|\bmatch(?:es)?\b", re.I)
SUGGEST = re.compile(r"(?:选|挑|推荐|找出)[^，。；,;]{0,12}?(?:变异|位点|突变)|测哪些|该测哪|要测哪|测什么|面板|下一轮|"
                     r"再选|再挑|\bsuggest\b|\bpanel\b|which variants (?:to|should|do)|"
                     r"\b(?:choose|pick|select|propose|find)\b[^,;.]{0,24}?\bvariants?\b|what (?:to|should i) measure|"
                     r"next round|more variants", re.I)
PREDICT = re.compile(r"预测(?!表|文件|矩阵|分数|数据|值|结果)|后验|校准|生成报告|出报告|做报告|写报告|\bpredict\b|"
                     r"\bposterior\b|\bcalibrat|\bfit\b|\b(?:make|generate|write|create) (?:a |an |the |an html )?report",
                     re.I)
ANALYZE = re.compile(r"分析|跑一下|跑一遍|运行 ?trackpilot|帮我做|处理一下|\banaly[sz]e\b|\banalysis\b|"
                     r"\brun trackpilot\b", re.I)
EXPLAIN = re.compile(r"是什么|什么意思|啥意思|什么用|有什么用|有啥用|怎么用|如何用|如何使用|怎么设|含义|意思|默认值?|"
                     r"解释|说明|是指|指什么|代表什么|为什么|怎么理解|怎么看|看哪|哪一列|哪列|有哪些|"
                     r"\bwhat(?:'s| is| are| does| do)\b|\bexplain\b|\bmeaning\b|\bmeans?\b|\bdefault\b|"
                     r"how (?:do i|to|should i) (?:use|set|read)|\bwhy\b|which column|what options|[?？]\s*$", re.I)
OPTION_LIST = re.compile(r"参数|选项|\boptions\b|\bflags\b|\barguments\b", re.I)
REPORT_WORDS = re.compile(r"上一次的?报告|上次的?报告|最近的?报告|报告里|报告中|报告上|报告说|这份报告|"
                          r"\b(?:this|the|last|previous|latest|my) report\b|\bin the report\b", re.I)
HELP = re.compile(r"你能做什么|能做什么|可以做什么|帮助|用法|\bhelp\b|\busage\b|what can you do", re.I)
UNSUPPORTED = re.compile(r"alphagenome|score-alphagenome|打分|\bISM\b|in.silico|chr[0-9XYM]+:\d|\bregion\b|"
                         r"\bscore (?:a |the )?region|示例|\bdemo\b", re.I)
PREVIEW = re.compile(r"只(?:显示|展示|看|要|给|输出)(?:一下)?(?:标准)?命令|命令就行|给我命令|只预览|预览|不要运行|别运行|"
                     r"先不(?:要)?运行|不运行|\bdry[- ]?run\b|\bpreview\b|command only|only the command|"
                     r"just the command|show (?:me )?the command|don'?t run|do not run|without running", re.I)
WANTS = {
    "report": re.compile(r"生成报告|出报告|做报告|写报告|附上报告|带上?报告|和报告|并报告|"
                         r"\b(?:make|generate|write|create|with|and) (?:a |an |the |an html )?report\b", re.I),
    "record": re.compile(r"运行记录|记录下来|保存记录|record the run|keep a record|with a record|run record", re.I),
    "posterior": re.compile(r"后验表|轨道权重表|保存后验|写出后验|posterior table|track weights|save the posterior|"
                            r"write the posterior", re.I),
}
ROLE_COUNT = re.compile(rf"({NUM_CN}|{NUM_EN})\s*个?\s*(?:different\s+)?(预测|测量|prediction|measurement)", re.I)

COLUMNS = ("checked_source", "prediction_checked", "prediction_no_offset", "prediction_map", "prior_prediction")
# words that name an option in a question, besides the option's own name (from the parser)
TOPIC_WORDS = {
    "anchor_prior": ["锚点先验", "先验", "anchor prior"],
    "anchor_biosamples": ["锚点样本", "anchor biosamples"],
    "anchor": ["锚点", "锚定", "anchor"],
    "exclude": ["排除"],
    "outputs": ["输出类型", "output types"],
    "k": ["面板大小", "panel size"],
    "check_p": ["适用性检查阈值", "检查阈值", "阈值", "适用性检查", "threshold", "applicability check", "check p"],
    "column": ["标签列", "测量列", "效应列", "label column"],
    "pool": ["候选池"],
    "posterior": ["后验"],
    "record": ["运行记录"],
    "unmatched": ["未匹配"],
    "overwrite": ["覆盖"],
    "preview": ["预览"],
}
NOT_TOPICS = {"out", "run", "labels", "predictions", "request", "measured", "report", "record", "model", "func"}

OPTION_WORDS = {      # options stated in words: dest -> patterns whose group 1 is the value
    "anchor_prior": [rf"(?:锚点先验|anchor[ -]prior)\s*{SAID}\s*({NUMBER})"],
    "anchor_biosamples": [rf"(?:锚点样本|anchor[ -]biosamples?)\s*{SAID}\s*({VALUE})"],
    "anchor": [rf"(?:锚点|锚定|细胞类型|细胞系|\banchor|\bcell[ -]type|\bcell[ -]line)(?!\s*(?:先验|样本|prior|-prior|"
               rf"biosample))\s*{SAID}\s*({VALUE})",
               rf"\b(?:in|for)\s+({ASCII_VALUE})\s+cells?\b",
               rf"({ASCII_VALUE})\s*细胞(?!类型|系)"],
    "exclude": [rf"(?:排除|去掉|去除|剔除|\bexclude|\bexcluding|\bleave out|\bleaving out)\s*(?:掉|the\s+)?({VALUE})"],
    "outputs": [rf"(?:输出类型|\boutput types?)\s*(?:只用|用|是|为|=|:|：|of)?\s*({VALUE})"],
    "column": [rf"(?:标签列|测量列|效应列|列名|\blabel column|\beffect column|\bcolumn)\s*(?:是|为|用|=|:|：|\bis\b|"
               rf"\bnamed\b)?\s*({VALUE})",
               rf"(?:用|使用|取|\buse|\busing)\s*(?:the\s+)?({ASCII_VALUE})\s*(?:列|这一列|这列|\bcolumn\b)"],
    "check_p": [rf"(?:适用性检查阈值|检查阈值|阈值|\bcheck[- ]p|\bthreshold)\s*{SAID}\s*({NUMBER})"],
    "k": [rf"(?:选|挑|推荐|测|再选|再挑)\s*({NUM_CN})\s*个",
          rf"(?<![A-Za-z0-9])k\s*(?:=|:|：|是|为|取|\s)\s*(\d+)(?![\d.])",
          rf"(?:面板大小|\bpanel size)\s*{SAID}\s*({NUM_CN})",
          rf"({NUM_CN})\s*个\s*(?:要测(?:量)?的|待测的?|需要测(?:量)?的|新的?|更多的?|候选)?\s*(?:变异|位点|突变)",
          rf"\b({NUM_EN})\s+(?:more\s+|new\s+)?variants?\b",
          rf"\bpanel of\s+({NUM_EN})\b"],
}
FOLDER_WORDS = [rf"(?:在|从)\s*({VALUE})\s*(?:文件夹|目录|里|中|下)",
                rf"({VALUE})\s*(?:文件夹|目录)",
                rf"\b(?:folder|directory|dir)\s+({VALUE})",
                rf"\b(?:in|from)\s+(?:the\s+)?({VALUE})\s+(?:folder|directory)\b",
                rf"({VALUE})\s*(?:里|中)(?:的|面)"]


@dataclass
class FileRef:
    """A file named in the sentence. `readings` are other ways to read it (a name with spaces written without quotes,
    or a name glued to Chinese text); dispatch takes the first that exists."""
    text: str
    role: str | None = None            # predictions, labels, measured, pool, out, posterior, report, record, unmatched
    quoted: bool = False
    by: str = ""                        # "flag" when given with an option (-o x.tsv), "words" when a word says the role
    readings: list = field(default_factory=list)


@dataclass
class Intent:
    text: str
    lang: str                                              # "zh" or "en", for the answer
    action: str | None = None
    goals: list = field(default_factory=list)              # analyze: the goals the sentence mentions (both = unclear)
    files: list = field(default_factory=list)              # FileRef
    roles: list = field(default_factory=list)              # input roles named without a file ("the prediction file")
    counts: dict = field(default_factory=dict)             # role -> how many the sentence says ("two prediction files")
    options: dict = field(default_factory=dict)            # dest -> (value as written, "flag" or "words", flag)
    unknown: list = field(default_factory=list)            # flags that no command has
    flags: list = field(default_factory=list)              # every known flag written in the sentence
    missing_values: list = field(default_factory=list)     # flags given without their value
    wants: list = field(default_factory=list)              # outputs asked for without a file name (report, record)
    topics: list = field(default_factory=list)             # explain: option dests, flags or column names
    commands: list = field(default_factory=list)           # command names the sentence names
    folders: list = field(default_factory=list)            # folders the sentence names (dispatch keeps an existing one)
    preview: bool = False                                  # show the command only
    run: bool = False                                      # --run written inside the sentence

    def to_dict(self):
        return asdict(self)


def _cn_int(s):
    s = s.strip().lower()
    if s.isdigit():
        return int(s)
    if s in EN_NUMBERS:
        return EN_NUMBERS[s]
    if "十" in s:
        a, _, b = s.partition("十")
        return (CN_DIGITS.get(a, 1) if a else 1) * 10 + (CN_DIGITS.get(b, 0) if b else 0)
    return CN_DIGITS.get(s) if len(s) == 1 else None


def _unquote(s, quoted):
    """A matched value: the quoted text it stands for, else the value without trailing punctuation."""
    m = PH.fullmatch(s)
    if m:
        return quoted[int(m.group(1))], True
    return s.rstrip(".,;:。，"), False


def _blank(text, spans, mark=" "):
    """The text with the spans replaced (the same length is not kept; spans are processed from the end)."""
    for a, b in sorted(spans, reverse=True):
        text = text[:a] + mark + text[b:]
    return text


def _readings(chunk, before):
    """The name as written, then other readings: a longer name glued to Chinese text, or one with spaces."""
    tail = ASCII_TAIL.search(chunk)
    stem = tail.group(0) if tail else ""
    ext = re.search(EXT + "$", chunk, re.I)
    if tail and len(stem) > (ext.end() - ext.start()) and len(stem) < len(chunk):
        primary = stem
        others = [chunk[i:] for i in range(len(chunk) - len(stem) - 1, -1, -1)]
    else:
        primary = chunk
        stop = ext.start() if ext else len(chunk)
        others = [chunk[i:] for i in range(1, stop)] if HAS_CJK.search(chunk) else []
    words = []
    for w in reversed(re.split(r"[ \t]+", before)[:-1] if before.endswith((" ", "\t")) else []):
        if not w or CLAUSE.search(w) or HAS_CJK.search(w) or re.search(EXT + "$", w, re.I) or "\ue000" in w:
            break
        words.insert(0, w)
        if len(words) == 3:
            break
    spaced = [" ".join(words[-n:] + [primary]) for n in range(1, len(words) + 1)]
    return primary, others + spaced


def _fits(role, name):
    """A report is an HTML file and a run record a JSON file; other roles take any name."""
    if role == "report":
        return bool(re.search(r"\.html?$", name, re.I))
    if role == "record":
        return name.lower().endswith(".json")
    return True


def _role_of(left, right, name):
    """The role the words next to a file give it: the nearest word on the left, else on the right."""
    hits = []
    for role, rx in ROLE_RE:
        for m in rx.finditer(left):
            hits.append((len(left) - m.end(), -(m.end() - m.start()), role))
    if not hits:
        hits = [(m.start(), -(m.end() - m.start()), role) for role, rx in ROLE_RE for m in rx.finditer(right)]
    hits = sorted(h for h in hits if _fits(h[2], name))
    if not hits:
        return None
    role = hits[0][2]
    if role == "out":                           # "write the posterior to ..." names a more specific output
        specific = [r for _, _, r in hits if r in OUTPUT_ROLES and r != "out"]
        if specific:
            role = specific[0]
    return role


def _topic_words(ops):
    """{word: dest} for the option names in a question: each option's dest and long flag, and TOPIC_WORDS."""
    words = {}
    for op in ops.values():
        for o in op.options:
            if o.dest in NOT_TOPICS or len(o.dest) < 4 and o.dest != "k":
                continue
            for w in {o.dest.replace("_", "-"), o.dest.replace("_", " ")}:
                words.setdefault(w, o.dest)
    for dest, ws in TOPIC_WORDS.items():
        for w in ws:
            words[w] = dest
    return words


def _find_topics(text, ops):
    """Option dests named in the text (longest names first, each span used once) and column names."""
    found, spans = [], []
    low = text.lower()
    for w, dest in sorted(_topic_words(ops).items(), key=lambda kv: -len(kv[0])):
        rx = re.escape(w) if HAS_CJK.search(w) else rf"(?<![A-Za-z0-9_\-]){re.escape(w)}(?![A-Za-z0-9_\-])"
        for m in re.finditer(rx, low):
            if any(a < m.end() and m.start() < b for a, b in spans):
                continue
            spans.append((m.start(), m.end()))
            if dest not in found:
                found.append(dest)
    columns = [c for c in COLUMNS if re.search(rf"(?<![A-Za-z0-9_]){c}(?![A-Za-z0-9_])", low)]
    return found, columns


def parse(text, ops=None) -> Intent:
    """The intent of one request (a sentence in Chinese or English). Reads no file."""
    ops = ops or operations()
    flags = all_flags(ops)
    it = Intent(text=text, lang="zh" if HAS_CJK.search(text) else "en")

    # 1. quoted texts (file names with spaces, keywords) become placeholders
    quoted = []

    def keep(m):
        quoted.append(next(g for g in m.groups() if g is not None))
        return f"\ue000{len(quoted) - 1}\ue001"
    work = QUOTED.sub(keep, text)

    # 2. options written as flags (--anchor K562, -k 12, -o "my panel.tsv")
    spans = []
    for m in FLAG_RE.finditer(work):
        flag, value, end = m.group(1), m.group(2), m.end()
        if flag not in flags:
            it.unknown.append(flag)
            spans.append((m.start(), m.end()))
            continue
        dest, takes = flags[flag]
        it.flags.append(flag)
        if takes and value is None:
            n = NEXT_TOKEN.match(work, m.end())
            if n and not FLAG_RE.fullmatch(n.group(1)):
                value, end = n.group(1), n.end()
                cjk = HAS_CJK.search(value)
                if cjk and not re.search(EXT + "$", value, re.I):      # "-k 12个变异", "--check-p 是什么"
                    value = value[:cjk.start()] or None
                    end = n.start(1) + len(value or "")
        spans.append((m.start(), end))
        if dest == "preview":
            it.preview = True
        elif dest == "run":
            it.run = True
        elif takes and value is None:
            it.missing_values.append(flag)
        elif dest in FILE_DESTS:
            v, q = _unquote(value, quoted)
            it.files.append(FileRef(v, dest, q, "flag", []))
        else:
            v = _unquote(value, quoted)[0] if takes else True
            it.options[dest] = (v, "flag", flag)
    work = _blank(work, spans)

    # 3. file names: quoted ones, then names with a known ending
    found = []                                      # (start, end, FileRef)
    for m in PH.finditer(work):
        q = quoted[int(m.group(1))]
        if re.search(EXT + "$", q.strip(), re.I):
            found.append((m.start(), m.end(), FileRef(q.strip(), None, True, "", [])))
    for m in FILE_RE.finditer(work):
        chunk = m.group(0)
        if any(a <= m.start() < b for a, b, _ in found):
            continue
        name = re.sub(EXT + "$", "", chunk, flags=re.I)
        if not name.strip(".") or name.endswith(("/", "\\")):
            continue
        primary, others = _readings(chunk, work[:m.start()])
        start = m.end() - len(primary) if chunk.endswith(primary) else m.start()   # keep "检查" of "检查a.tsv"
        found.append((start, m.end(), FileRef(primary, None, False, "", others)))
    found.sort(key=lambda x: x[0])
    for i, (a, b, ref) in enumerate(found):
        left = work[found[i - 1][1] if i else 0:a]
        cut = list(CLAUSE.finditer(left))
        left = (left[cut[-1].end():] if cut else left)[-40:]
        right = work[b:found[i + 1][0] if i + 1 < len(found) else len(work)]
        stop = CLAUSE.search(right)
        right = (right[:stop.start()] if stop else right)[:16]
        role = _role_of(left, right, ref.text)
        if role in (None, "out") and re.search(r"\.html?$", ref.text, re.I):
            role = "report"
        elif role in (None, "out") and ref.text.lower().endswith(".json"):
            role = "record"
        ref.role, ref.by = role, "words" if role else ""
        it.files.append(ref)
    clean = _blank(work, [(a, b) for a, b, _ in found], f" {FILE_MARK} ")
    plain = PH.sub(" ", clean)                      # without quoted texts: the words of the request

    # 4. roles named without a file, and how many
    for role in ("predictions", "labels"):
        rx = dict(ROLE_RE)[role]
        if rx.search(plain):
            it.roles.append(role)
    for m in ROLE_COUNT.finditer(plain):
        n = _cn_int(m.group(1))
        role = "predictions" if m.group(2).lower() in ("预测", "prediction") else "labels"
        if n:
            it.counts[role] = n
    for out, rx in WANTS.items():
        if rx.search(plain) and not any(f.role == out for f in it.files):
            it.wants.append(out)

    # 5. options stated in words (a flag for the same option wins)
    for dest, patterns in OPTION_WORDS.items():
        if dest in it.options:
            continue
        for p in patterns:
            m = re.search(p, clean, re.I if dest != "k" else 0)
            if not m:
                continue
            v, _ = _unquote(m.group(1), quoted)
            if dest == "k":
                n = _cn_int(v)
                if n is None:
                    continue
                v = str(n)
            if v:
                it.options[dest] = (v, "words", "")
                break
    for p in FOLDER_WORDS:
        for m in re.finditer(p, clean, re.I):
            v, _ = _unquote(m.group(1), quoted)
            if v and v not in it.folders and not re.search(EXT + "$", v, re.I):
                it.folders.append(v)
    for m in re.finditer(r"(?<!\S)([A-Za-z0-9_.\-~]+[/\\])(?!\S)", clean):
        if m.group(1) not in it.folders:
            it.folders.append(m.group(1))

    # 6. what is asked
    topics, columns = _find_topics(plain, ops)
    it.topics = list(dict.fromkeys(it.unknown + it.flags + topics + columns))
    it.commands = [c for c in ops if c != "ask" and
                   re.search(rf"(?<![A-Za-z0-9_\-]){re.escape(c)}(?![A-Za-z0-9_\-])", plain, re.I)]
    it.preview = it.preview or bool(PREVIEW.search(plain))
    asks = bool(EXPLAIN.search(plain))
    check, suggest, predict = CHECK.search(plain), SUGGEST.search(plain), PREDICT.search(plain)
    data = [f for f in it.files if f.role not in ("report", "record")]
    analysis = bool((check or suggest or predict) and (data or it.roles))
    report_file = len(data) < len(it.files)
    if columns or asks and (REPORT_WORDS.search(plain) or report_file) and not analysis:
        it.action = "explain_report"
    elif asks and (it.topics or OPTION_LIST.search(plain)) and not analysis:
        it.action = "explain_option"
    elif HELP.search(plain) and not it.files:
        it.action = "help"
    elif check:
        it.action = "validate"
    elif suggest and predict:
        it.action, it.goals = "analyze", ["suggest", "predict"]
    elif suggest:
        it.action = "suggest"
    elif predict:
        it.action = "predict"
    elif ANALYZE.search(plain):
        it.action = "analyze"
    elif UNSUPPORTED.search(plain) or it.commands and set(it.commands) & {"score-alphagenome", "demo"}:
        it.action = "unsupported"
    elif it.files or it.roles:
        it.action = "analyze"
    return it
