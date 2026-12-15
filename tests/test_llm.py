"""trackpilot ask --llm and trackpilot config, against a mock language service on this computer (no real service).

The service only reads the sentence; what it answers goes through the same checks as the local rules. Covered:
correct mapping (the same command as the local rules, and --run gives the same files as the plain command); a
reasonable follow-up question; refusing operations, options and files that do not exist; protection against running
the wrong thing (invalid values, an input table as an output, "run" from the service). Privacy: only aliases leave
this computer (no file name, folder listing or file content), and the key appears only in the Authorization header,
never in output, the configuration, a run record or a report. Failures (no configuration, key not set, refused key,
timeout, no connection, an unusable answer) run nothing and show the local rules' reading.
"""
import hashlib
import json
import os
import shlex
import shutil
import socket
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import pandas as pd
import pytest

import trackpilot.dispatch
from trackpilot.cli import main
from trackpilot.config import load_config
from trackpilot.demo import example_files
from trackpilot.dispatch import resolve
from trackpilot.intent import parse
from trackpilot.llm import build_request, plan_with_service

PRED, MEAS = map(str, example_files())
KEY_ENV = "TRACKPILOT_TEST_LLM_KEY"
SECRET = "sk-test-not-a-real-key-7f3a9c"           # a made-up test value


# ---- the mock service ------------------------------------------------------------------------------------------------
class Service:
    """An OpenAI-compatible chat-completions endpoint on 127.0.0.1 that answers what the test says."""

    def __init__(self):
        self.requests = []
        self.answer({"action": "help"})
        svc = self

        class Handler(BaseHTTPRequestHandler):
            def do_POST(self):
                body = self.rfile.read(int(self.headers.get("Content-Length", 0)))
                svc.requests.append(dict(path=self.path, headers=dict(self.headers), body=body.decode("utf-8")))
                time.sleep(svc.delay)
                try:
                    self.send_response(svc.status)
                    self.send_header("Content-Type", "application/json")
                    self.send_header("Content-Length", str(len(svc.body)))
                    self.end_headers()
                    self.wfile.write(svc.body)
                except OSError:                      # the client gave up (timeout test)
                    pass

            def log_message(self, *a):
                pass

        self.server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        threading.Thread(target=self.server.serve_forever, daemon=True).start()
        self.url = f"http://127.0.0.1:{self.server.server_port}/v1"

    def answer(self, obj=None, content=None, status=200, raw=None, delay=0.0):
        if content is None:
            content = "```json\n" + json.dumps(obj) + "\n```"           # fenced, as chat models often answer
        self.status, self.delay = status, delay
        self.body = raw if raw is not None else json.dumps(
            {"choices": [{"message": {"role": "assistant", "content": content}}]}).encode("utf-8")

    def sent(self):
        """The user message of the last request: the request (with aliases) and the list of aliases."""
        return json.loads(json.loads(self.requests[-1]["body"])["messages"][-1]["content"])


@pytest.fixture(scope="module")
def service():
    s = Service()
    yield s
    s.server.shutdown()
    s.server.server_close()


@pytest.fixture
def cfg_path(tmp_path, monkeypatch):
    p = tmp_path / "cfg" / "config.json"
    monkeypatch.setenv("TRACKPILOT_CONFIG", str(p))
    return p


@pytest.fixture
def configured(cfg_path, service, monkeypatch, capsys):
    service.requests.clear()
    main(["config", "init", "--url", service.url, "--model", "mock-model", "--key-env", KEY_ENV, "--timeout", "5"])
    monkeypatch.setenv(KEY_ENV, SECRET)
    capsys.readouterr()
    return service


@pytest.fixture(scope="module")
def small(tmp_path_factory):
    d = tmp_path_factory.mktemp("small")
    p = pd.read_csv(PRED, sep="\t")
    keep = p.variant_id.drop_duplicates().iloc[:150]
    p[p.variant_id.isin(keep)].to_csv(d / "scores.tsv", sep="\t", index=False)
    lab = pd.read_csv(MEAS, sep="\t")
    lab[lab.variant_id.isin(keep)].to_csv(d / "measured.csv", index=False)
    return d


@pytest.fixture
def here(tmp_path, monkeypatch, small):
    d = tmp_path / "work"
    d.mkdir()
    for f in os.listdir(small):
        shutil.copyfile(small / f, d / f)
    monkeypatch.chdir(d)
    return d


@pytest.fixture
def no_run(monkeypatch):
    """ask may not run any command in this test (dispatch.execute is the only way it runs one)."""
    def refuse(plan):
        raise AssertionError(f"ran {plan.command_line}")
    monkeypatch.setattr(trackpilot.dispatch, "execute", refuse)


def ask(capsys, text, *flags):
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


def files(*pairs):
    return [{"alias": a, "role": r} for a, r in pairs]


CHECK_ZH = "帮我检查 scores.tsv 和 measured.csv 能不能一起用"
VALIDATE = {"action": "validate", "files": files(("FILE1", "predictions"), ("FILE2", "labels"))}


# ---- 1. correct mapping ----------------------------------------------------------------------------------------------
def test_mapping_gives_the_local_rules_command(configured, here, capsys):
    configured.answer(VALIDATE)
    code, out, err = ask(capsys, CHECK_ZH, "--llm")
    assert code == 0, out + err
    assert "trackpilot validate scores.tsv measured.csv" in out
    assert "语言服务（mock-model" in out and "真实文件名没有发送" in out
    p_llm, failure = plan_with_service(CHECK_ZH, parse(CHECK_ZH))
    assert failure is None and p_llm.status == "ready"
    p_local = resolve(parse(CHECK_ZH))
    assert p_llm.command_line == p_local.command_line and p_llm.effective() == p_local.effective()


def test_mapping_with_options_runs_like_the_plain_command(configured, here, capsys):
    text = "pick eight variants from scores.tsv for the next round, anchored on K562, and save them to panel.tsv"
    configured.answer({"action": "suggest", "files": files(("FILE1", "predictions"), ("FILE2", "out")),
                       "options": {"k": 8, "anchor": "K562"}})
    code, out, err = ask(capsys, text, "--llm", "--run")
    assert code == 0, out + err
    assert "trackpilot suggest scores.tsv --anchor K562 -k 8 -o panel.tsv" in err
    main(["suggest", "scores.tsv", "--anchor", "K562", "-k", "8", "-o", "plain.tsv"])
    assert (here / "panel.tsv").read_bytes() == (here / "plain.tsv").read_bytes()


def test_the_service_may_give_flags_and_lists(configured, here, capsys):
    configured.answer({"action": "suggest", "files": files(("FILE1", "predictions")),
                       "options": {"-k": "8", "--exclude": ["dermis", "lung"]}})
    code, out, _ = ask(capsys, "从 scores.tsv 选 8 个变异，排除 dermis 和 lung", "--llm", "--preview")
    argv = shlex.split(out.strip().splitlines()[-1])
    assert code == 0 and argv[:3] == ["trackpilot", "suggest", "scores.tsv"]
    assert sorted(zip(argv[3::2], argv[4::2])) == [("--exclude", "dermis;lung"), ("-k", "8")]


def test_a_question_is_answered_from_the_parser(configured, capsys):
    configured.answer({"action": "explain_option", "topics": ["anchor"]})
    code, out, _ = ask(capsys, "那个锚点参数到底是干嘛的", "--llm")
    assert code == 0 and "--anchor" in out and "trackpilot suggest --help" in out


# ---- 2. reasonable follow-up questions -------------------------------------------------------------------------------
def test_an_unclear_goal_is_asked_not_guessed(configured, here, capsys):
    configured.answer({"action": "analyze", "files": files(("FILE1", "predictions"))})
    before = digest(here)
    code, out, _ = ask(capsys, "用 scores.tsv 做一下分析", "--llm", "--run")
    assert code == 2 and "分析目标是什么" in out and "trackpilot suggest" in out and "trackpilot predict" in out
    assert digest(here) == before


def test_two_candidates_are_listed_none_is_picked(configured, here, capsys):
    shutil.copyfile(here / "measured.csv", here / "measured_round2.csv")
    configured.answer({"action": "predict", "files": files(("FILE1", "predictions"))})
    before = digest(here)
    code, out, _ = ask(capsys, "predict every variant from scores.tsv", "--llm", "--run")
    assert code == 2 and "measured.csv" in out and "measured_round2.csv" in out
    assert digest(here) == before


# ---- 3. operations, options and files that do not exist are refused -------------------------------------------------
@pytest.mark.parametrize("answer, says", [
    ({"action": "delete_files", "files": files(("FILE1", "predictions"))}, "delete_files"),
    ({"action": "score-alphagenome"}, "score-alphagenome"),
    ({"action": "validate", "files": files(("FILE1", "predictions"), ("FILE9", "labels"))}, "FILE9"),
    ({"action": "validate", "files": [{"alias": "/etc/passwd", "role": "labels"}]}, "/etc/passwd"),
    ({"action": "validate", "files": files(("FILE1", "secrets"))}, "secrets"),
    ({"action": "suggest", "files": files(("FILE1", "predictions")), "options": {"out": "../elsewhere/x.tsv"}},
     "../elsewhere/x.tsv"),
    ({"action": "suggest", "files": files(("FILE1", "predictions")), "options": {"anchor": "FILE1"}}, "FILE1"),
])
def test_what_does_not_exist_is_refused(configured, here, capsys, answer, says):
    configured.answer(answer)
    before = digest(here)
    code, out, _ = ask(capsys, "用 scores.tsv 选 8 个变异", "--llm", "--run")
    assert code == 2 and "已拒绝" in out and says in out and "没有运行任何命令" in out
    assert digest(here) == before


@pytest.mark.parametrize("options, says", [
    ({"shell": "rm -rf /"}, "--shell"),
    ({"check_p": 0.1}, "--check-p 不是 trackpilot suggest 的选项（它属于 predict）"),   # an option of another command
])
def test_unknown_options_are_refused(configured, here, capsys, options, says):
    configured.answer({"action": "suggest", "files": files(("FILE1", "predictions")), "options": options})
    before = digest(here)
    code, out, _ = ask(capsys, "用 scores.tsv 选 8 个变异", "--llm", "--run")
    assert code == 2 and says in out and "没有运行任何命令" in out
    assert digest(here) == before


# ---- 4. protection against running the wrong thing ------------------------------------------------------------------
def test_an_invalid_value_runs_nothing(configured, here, capsys):
    configured.answer({"action": "suggest", "files": files(("FILE1", "predictions")), "options": {"k": "eight"}})
    before = digest(here)
    code, out, _ = ask(capsys, "pick eight variants from scores.tsv", "--llm", "--run")
    assert code == 2 and "-k" in out and "'eight'" in out
    assert digest(here) == before


def test_an_input_table_is_never_written_over(configured, here, capsys):
    shutil.copyfile(here / "measured.csv", here / "old.csv")
    configured.answer({"action": "predict", "files": files(("FILE1", "predictions"), ("FILE2", "labels"),
                                                           ("FILE3", "out"))})
    before = digest(here)
    code, out, _ = ask(capsys, "用 scores.tsv 和 measured.csv 预测所有变异，结果写到 old.csv", "--llm", "--run")
    assert code == 2 and "old.csv 是输入表" in out
    assert digest(here) == before


def test_only_the_user_asks_to_run(configured, here, capsys, no_run):
    configured.answer({**VALIDATE, "options": {"run": True}, "run": True})
    code, out, _ = ask(capsys, CHECK_ZH, "--llm")
    assert code == 0 and "没有运行任何命令" in out


def test_preview_from_the_service_wins_over_run(configured, here, capsys):
    configured.answer({**VALIDATE, "preview": True})
    before = digest(here)
    code, out, _ = ask(capsys, CHECK_ZH, "--llm", "--run")
    assert code == 0 and out.strip() == "trackpilot validate scores.tsv measured.csv"
    assert digest(here) == before


# ---- privacy and the key ---------------------------------------------------------------------------------------------
def test_only_aliases_and_option_definitions_are_sent(configured, here, capsys):
    (here / "secret_patient_ids.tsv").write_text("variant_id\nPATIENT-0001\n")
    configured.answer(VALIDATE)
    ask(capsys, CHECK_ZH, "--llm")
    req = configured.requests[-1]
    assert req["path"] == "/v1/chat/completions"
    body = json.loads(req["body"])
    assert body["model"] == "mock-model" and body["temperature"] == 0
    assert configured.sent() == {"request": "帮我检查 FILE1 和 FILE2 能不能一起用", "files": ["FILE1", "FILE2"]}
    one_id = pd.read_csv(here / "scores.tsv", sep="\t").variant_id.iloc[0]
    for private in ("scores.tsv", "measured.csv", "secret_patient_ids", "PATIENT-0001", one_id, str(here), SECRET):
        assert private not in req["body"], private
    system = body["messages"][0]["content"]
    assert '"dest": "anchor"' in system and '"check_p"' in system         # the option definitions


def test_names_with_spaces_and_folders_are_aliased(here):
    (here / "data").mkdir()
    shutil.copyfile(here / "scores.tsv", here / "data" / "my scores.tsv")
    text = 'predict "data/my scores.tsv" with measured.csv, report to out/report.html'
    _, refs, sent = build_request(text, parse(text))
    assert sent == 'predict "FILE1" with FILE2, report to FILE3'
    assert [r.text for r in refs.values()] == ["data/my scores.tsv", "measured.csv", "out/report.html"]
    text = "check patient 12 scores.tsv against /srv/lab/x.parquet in data/"
    shutil.copyfile(here / "scores.tsv", here / "data" / "patient 12 scores.tsv")
    _, refs, sent = build_request(text, parse(text))
    assert "patient" not in sent and "/srv/lab" not in sent and "data/" not in sent


def test_the_key_is_only_in_the_header(configured, here, capsys, tmp_path):
    configured.answer({"action": "predict", "files": files(("FILE1", "predictions"), ("FILE2", "labels"),
                                                           ("FILE3", "report"), ("FILE4", "record"))})
    pd.read_csv(here / "measured.csv").iloc[:8].to_csv(here / "m8.csv", index=False)     # 8 measured: quick
    code, out, err = ask(capsys, "用 scores.tsv 和 m8.csv 预测所有变异，报告写到 r.html，运行记录写到 run.json",
                         "--llm", "--run")
    assert code == 0, out + err
    assert configured.requests[-1]["headers"]["Authorization"] == f"Bearer {SECRET}"
    for text in (out, err, (here / "r.html").read_text(encoding="utf-8"), (here / "run.json").read_text(),
                 os.environ["TRACKPILOT_CONFIG"] and open(os.environ["TRACKPILOT_CONFIG"]).read()):
        assert SECRET not in text
    assert json.loads((here / "run.json").read_text())["reproduce"].startswith("trackpilot predict scores.tsv")


def test_without_llm_nothing_is_sent(configured, here, capsys):
    code, out, _ = ask(capsys, CHECK_ZH)
    assert code == 0 and "trackpilot validate scores.tsv measured.csv" in out and configured.requests == []
    code, out, _ = ask(capsys, "嗯……那个，弄一下吧")
    assert code == 2 and "--llm" in out and configured.requests == []       # only a hint


# ---- failures: nothing is run, the local reading is shown ------------------------------------------------------------
def _closed_port():
    s = socket.socket()
    s.bind(("127.0.0.1", 0))
    port = s.getsockname()[1]
    s.close()
    return port


@pytest.mark.parametrize("case", ["auth", "timeout", "not json", "not a chat answer", "http 500", "no connection",
                                  "key not set", "no configuration", "broken configuration"])
def test_failures_run_nothing(configured, here, capsys, monkeypatch, no_run, case):
    if case == "auth":
        configured.answer(status=401, raw=b'{"error": "invalid api key"}')
    elif case == "timeout":
        cfg = json.loads(open(os.environ["TRACKPILOT_CONFIG"]).read())
        cfg["llm"]["timeout"] = 0.3
        open(os.environ["TRACKPILOT_CONFIG"], "w").write(json.dumps(cfg))
        configured.answer(VALIDATE, delay=1.0)
    elif case == "not json":
        configured.answer(content="You probably want to validate the two files.")
    elif case == "not a chat answer":
        configured.answer(raw=b"<html>gateway</html>")
    elif case == "http 500":
        configured.answer(status=500, raw=b"{}")
    elif case == "no connection":
        main(["config", "init", "--overwrite", "--url", f"http://127.0.0.1:{_closed_port()}/v1", "--model", "m",
              "--key-env", KEY_ENV, "--timeout", "5"])
    elif case == "key not set":
        monkeypatch.delenv(KEY_ENV)
    elif case == "no configuration":
        os.remove(os.environ["TRACKPILOT_CONFIG"])
    else:
        open(os.environ["TRACKPILOT_CONFIG"], "w").write("{not json")
    capsys.readouterr()
    n = len(configured.requests)
    before = digest(here)
    code, out, err = ask(capsys, CHECK_ZH, "--llm", "--run")
    assert code == 3, out + err
    assert out.startswith("语言服务不可用：") and "没有运行任何命令" in out
    assert "trackpilot validate scores.tsv measured.csv" in out            # the local reading, shown, not run
    assert digest(here) == before
    assert SECRET not in out + err
    words = {"auth": "拒绝了密钥", "timeout": "超时", "not json": "JSON", "not a chat answer": "OpenAI 兼容",
             "http 500": "HTTP 500", "no connection": "连不上", "key not set": KEY_ENV,
             "no configuration": "config init", "broken configuration": "config init --overwrite"}
    assert words[case] in out
    if case in ("key not set", "no configuration", "broken configuration"):
        assert len(configured.requests) == n                               # nothing was sent


# ---- trackpilot config -----------------------------------------------------------------------------------------------
def test_config_holds_the_variable_name_never_the_key(cfg_path, capsys, monkeypatch):
    monkeypatch.setenv(KEY_ENV, SECRET)
    main(["config", "init", "--url", "https://llm.example.org/v1/", "--model", "m1", "--key-env", KEY_ENV])
    out = capsys.readouterr().out
    saved = json.loads(cfg_path.read_text())
    assert saved == {"llm": {"url": "https://llm.example.org/v1", "model": "m1", "key_env": KEY_ENV,
                             "timeout": 30.0}}
    assert SECRET not in cfg_path.read_text() + out
    main(["config", "show"])
    out = capsys.readouterr().out
    assert f"{KEY_ENV} (set)" in out and SECRET not in out
    monkeypatch.delenv(KEY_ENV)
    main(["config", "show"])
    assert f"{KEY_ENV} (not set)" in capsys.readouterr().out


def test_config_default_variable_and_no_key(cfg_path, capsys):
    main(["config", "init", "--url", "https://llm.example.org/v1", "--model", "m1"])
    assert load_config()["llm"]["key_env"] == "TRACKPILOT_LLM_API_KEY"
    main(["config", "init", "--overwrite", "--url", "http://localhost:11434/v1", "--model", "qwen", "--no-key"])
    assert load_config()["llm"]["key_env"] == ""
    assert "none (no key is sent)" in capsys.readouterr().out


@pytest.mark.parametrize("argv, says", [
    (["--url", "https://x.org/v1", "--model", "m", "--key-env", "ALPHAGENOME_API_KEY"], "AlphaGenome"),
    (["--url", "https://x.org/v1", "--model", "m", "--key-env", SECRET], "NAME of an environment variable"),
    (["--url", "http://llm.example.org/v1", "--model", "m"], "clear text"),
    (["--url", "llm.example.org", "--model", "m"], "https://"),
    (["--url", "https://x.org/v1"], "--model"),
    (["--url", "https://x.org/v1", "--model", "m", "--timeout", "0"], "timeout"),
    (["--url", "https://x.org/v1", "--model", "m", "--key-env", "K", "--no-key"], "not both"),
])
def test_config_refuses(cfg_path, capsys, argv, says):
    with pytest.raises(SystemExit) as e:
        main(["config", "init", *argv])
    assert e.value.code == 1 and says in capsys.readouterr().err
    assert not cfg_path.exists()


def test_config_never_replaces_without_overwrite(cfg_path, capsys):
    main(["config", "init", "--url", "https://x.org/v1", "--model", "m"])
    with pytest.raises(SystemExit):
        main(["config", "init", "--url", "https://y.org/v1", "--model", "n"])
    assert "--overwrite" in capsys.readouterr().err and load_config()["llm"]["model"] == "m"
    with pytest.raises(SystemExit):
        main(["config", "show", "--model", "n"])
    assert "only go with trackpilot config init" in capsys.readouterr().err


def test_config_check(configured, capsys, monkeypatch):
    configured.answer(content="OK")
    main(["config", "check"])
    out = capsys.readouterr().out
    assert out.startswith("connection OK") and "'OK'" in out
    assert configured.requests[-1]["headers"]["Authorization"] == f"Bearer {SECRET}"
    configured.answer(status=401, raw=b"{}")
    with pytest.raises(SystemExit) as e:
        main(["config", "check"])
    out = capsys.readouterr()
    assert e.value.code == 3 and "connection failed (auth)" in out.err and SECRET not in out.out + out.err
    os.remove(os.environ["TRACKPILOT_CONFIG"])
    with pytest.raises(SystemExit) as e:
        main(["config", "check"])
    assert e.value.code == 1 and "config init" in capsys.readouterr().err


def test_base_install_needs_nothing_new():
    import trackpilot.config
    import trackpilot.llm
    for mod in (trackpilot.config, trackpilot.llm):
        src = open(mod.__file__, encoding="utf-8").read()
        for lib in ("requests", "httpx", "openai", "anthropic", "subprocess", "ALPHAGENOME_API_KEY\")"):
            assert f"import {lib}" not in src
        assert "os.environ.get(\"ALPHAGENOME" not in src


# ---- the prompt: its examples, Chinese and English, and the document that shows it ------------------------------------
def test_every_example_of_the_prompt_passes_the_checks():
    import re
    from trackpilot.intent import FileRef
    from trackpilot.llm import EXAMPLES, TARGETS, TERMS, to_intent
    from trackpilot.operations import operations
    ops = operations()
    langs = set()
    for request, answer in EXAMPLES:
        local = parse(request)
        langs.add(local.lang)
        refs = {a: FileRef(a) for a in re.findall(r"FILE\d+", request)}
        it, problems = to_intent(answer, local, refs)
        assert problems == [] and it.action == answer["action"], request
        assert sorted(f.text for f in it.files) == sorted(f["alias"] for f in answer.get("files", [])), request
        if it.action in TARGETS:
            assert all(ops[it.action].option(d) for d in it.options), request
        assert len(it.topics) == len(answer.get("topics", [])), request
    assert langs == {"zh", "en"}
    assert {k for k, _, _ in TERMS} <= {o.dest for c in TARGETS for o in ops[c].options}


def test_the_request_can_be_seen_without_sending(capsys):
    from trackpilot.llm import main as show
    assert show(["帮我检查", "scores.tsv", "和", "measured.csv", "能不能一起用"]) == 0
    out = capsys.readouterr().out
    assert out.startswith("# Nothing was sent.") and '"request": "帮我检查 FILE1 和 FILE2 能不能一起用"' in out
    assert "measured.csv" not in out and "锚点" in out and '"dest": "check_p"' in out


def test_the_document_shows_the_prompt_as_sent():
    from trackpilot.llm import system_prompt
    doc = open(os.path.join(os.path.dirname(__file__), "..", "docs", "ask_llm.md"), encoding="utf-8").read()
    fixed = system_prompt().split("\n\nCommands, the file roles each takes")[0]
    assert fixed in doc, "docs/ask_llm.md is out of step with the prompt: run python docs/ask_llm.py"
