"""The list of operations: every subcommand of the trackpilot command with its options, read from the argparse parser.

`trackpilot ask` (intent.py, dispatch.py) knows the commands only through this list, so it has no option, type or
default of its own: change an option in cli.build_parser() and ask follows. Each option records its flags, its type,
its default, whether it is required and its help text, as argparse holds them.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass


@dataclass(frozen=True)
class Option:
    dest: str                    # the attribute name in the parsed arguments
    flags: tuple                 # e.g. ("-o", "--out"); () for a positional argument
    kind: str                    # "str", "int", "float", "flag" (no value) or "list" (one or more values)
    default: object
    required: bool
    help: str = ""
    choices: tuple | None = None
    metavar: str | None = None

    @property
    def positional(self):
        return not self.flags

    @property
    def flag(self):
        """The flag a standard command line uses: the first one argparse lists (-k, -o, --anchor, ...)."""
        return self.flags[0] if self.flags else ""

    @property
    def name(self):
        """How the option is named in messages: its long flag, or the positional argument's name."""
        long = [f for f in self.flags if f.startswith("--")]
        return long[0] if long else (self.flags[0] if self.flags else self.dest.upper())

    @property
    def takes_value(self):
        return self.kind != "flag"

    def convert(self, value):
        """The value as argparse would store it; ValueError when the type is wrong or not a choice."""
        if self.kind == "int":
            out = int(value)
        elif self.kind == "float":
            out = float(value)
        else:
            out = value
        if self.choices is not None and out not in self.choices:
            raise ValueError(f"not one of {', '.join(map(str, self.choices))}")
        return out


@dataclass(frozen=True)
class Operation:
    name: str                    # the subcommand
    help: str
    options: tuple               # positional arguments first, in order, then the options

    def option(self, key):
        """The option with this dest or flag (None if the command has none)."""
        for o in self.options:
            if key == o.dest or key in o.flags:
                return o
        return None

    @property
    def positionals(self):
        return [o for o in self.options if o.positional]

    @property
    def required(self):
        return [o for o in self.options if o.required]


def _kind(act):
    if act.nargs == 0:
        return "flag"
    if act.nargs in ("+", "*") or isinstance(act.nargs, int) and act.nargs > 1:
        return "list"
    if act.type is int:
        return "int"
    if act.type is float:
        return "float"
    return "str"


def _option(act):
    positional = not act.option_strings
    required = act.nargs not in ("?", "*") if positional else bool(act.required)
    return Option(dest=act.dest, flags=tuple(act.option_strings), kind=_kind(act), default=act.default,
                  required=required, help=act.help or "", choices=tuple(act.choices) if act.choices else None,
                  metavar=act.metavar if isinstance(act.metavar, str) else None)


def operations(parser=None):
    """{subcommand: Operation} read from the parser (default: trackpilot.cli.build_parser())."""
    if parser is None:
        from .cli import build_parser
        parser = build_parser()
    out = {}
    for act in parser._actions:                      # the subcommands are the choices of the subparsers action
        if not isinstance(act, argparse._SubParsersAction):
            continue
        helps = {c.dest: c.help or "" for c in act._choices_actions}
        for name, sub in act.choices.items():
            opts = [_option(a) for a in sub._actions if a.default is not argparse.SUPPRESS]   # not --help
            opts.sort(key=lambda o: not o.positional)                                         # stable: keeps order
            out[name] = Operation(name, helps.get(name, ""), tuple(opts))
    return out


def all_flags(ops=None):
    """{flag: (dest, takes a value)} over every command (a flag means the same in every command that has it)."""
    out = {}
    for op in (ops or operations()).values():
        for o in op.options:
            for f in o.flags:
                out.setdefault(f, (o.dest, o.takes_value))
    return out
