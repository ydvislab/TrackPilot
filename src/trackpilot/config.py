"""trackpilot config: the optional language service that `trackpilot ask --llm` uses (one JSON file, never a key).

The file holds the service address, the model name, the timeout and the NAME of the environment variable that holds the
key, never the key itself. The variable is read when a request is sent and its value is never printed, logged or
written. It cannot be ALPHAGENOME_API_KEY: the language service and the scoring service are kept apart.

Where the file lives: $TRACKPILOT_CONFIG if set, else %APPDATA%\\trackpilot\\config.json on Windows and
$XDG_CONFIG_HOME/trackpilot/config.json (default ~/.config/trackpilot/config.json) elsewhere.
"""
from __future__ import annotations

import json
import os
from urllib.parse import urlparse

CONFIG_ENV = "TRACKPILOT_CONFIG"
DEFAULT_KEY_ENV = "TRACKPILOT_LLM_API_KEY"
FORBIDDEN_KEY_ENV = ("ALPHAGENOME_API_KEY",)
DEFAULT_TIMEOUT = 30.0
LOCAL_HOSTS = ("localhost", "127.0.0.1", "::1")


class ConfigError(ValueError):
    """A configuration that cannot be used; the message says what to do."""


def config_path():
    p = os.environ.get(CONFIG_ENV)
    if p:
        return p
    if os.name == "nt":
        base = os.environ.get("APPDATA") or os.path.expanduser("~")
    else:
        base = os.environ.get("XDG_CONFIG_HOME") or os.path.join(os.path.expanduser("~"), ".config")
    return os.path.join(base, "trackpilot", "config.json")


def check_llm(llm):
    """The language-service settings, checked; ConfigError says what is wrong."""
    url = str(llm.get("url") or "").strip().rstrip("/")
    model = str(llm.get("model") or "").strip()
    key_env = str(llm.get("key_env") or "").strip()
    try:
        timeout = float(llm.get("timeout", DEFAULT_TIMEOUT))
    except (TypeError, ValueError):
        raise ConfigError(f"timeout must be a number of seconds, not {llm.get('timeout')!r}") from None
    u = urlparse(url)
    if u.scheme not in ("http", "https") or not u.netloc:
        raise ConfigError(f"the service address must start with https:// (or http:// for a server on this computer), "
                          f"e.g. https://api.example.com/v1; got {url!r}")
    if not model:
        raise ConfigError("give the model name with --model")
    if key_env in FORBIDDEN_KEY_ENV:
        raise ConfigError(f"{key_env} is the key of the AlphaGenome scoring service; give the language service a "
                          f"variable of its own, e.g. --key-env {DEFAULT_KEY_ENV}")
    if key_env and not key_env.replace("_", "").isalnum():
        raise ConfigError(f"--key-env takes the NAME of an environment variable (letters, digits, _), not {key_env!r}; "
                          "never put the key itself in the configuration")
    if u.scheme == "http" and key_env and u.hostname not in LOCAL_HOSTS:
        raise ConfigError(f"{url} is not encrypted, so the key would be sent in clear text: use https://, or --no-key "
                          "for a server that needs none")
    if not 0 < timeout <= 600:
        raise ConfigError(f"timeout must be between 0 and 600 seconds, not {timeout}")
    return dict(url=url, model=model, key_env=key_env, timeout=timeout)


def load_config(path=None):
    """The configuration, or None when there is none. ConfigError when the file cannot be used."""
    path = path or config_path()
    if not os.path.exists(path):
        return None
    try:
        with open(path, encoding="utf-8") as f:
            cfg = json.load(f)
    except (OSError, ValueError) as e:
        raise ConfigError(f"{path} cannot be read ({e}); write it again with trackpilot config init --overwrite") \
            from None
    if not isinstance(cfg, dict) or not isinstance(cfg.get("llm"), dict):
        raise ConfigError(f"{path} has no language service; write it with trackpilot config init")
    cfg["llm"] = check_llm(cfg["llm"])
    return cfg


def save_config(llm, path=None, overwrite=False):
    """Write the settings (checked first); returns the path. Refuses to replace a file unless overwrite."""
    path = path or config_path()
    llm = check_llm(llm)
    if os.path.exists(path) and not overwrite:
        raise ConfigError(f"{path} already exists; add --overwrite to replace it (trackpilot config show prints it)")
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump({"llm": llm}, f, indent=2)
        f.write("\n")
    return path


def key_state(llm):
    """How the key variable stands, without its value: "none needed", "set" or "not set"."""
    if not llm["key_env"]:
        return "none needed"
    return "set" if os.environ.get(llm["key_env"]) else "not set"
