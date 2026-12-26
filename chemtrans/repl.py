"""The interactive shell around `chemtrans.query`.

One query per line; a line ending in `\\` continues on the next. Lines
beginning with `.` are commands rather than queries -- `.tables`,
`.schema`, `.shelf`, `.json`, `.help`, `.quit` -- which is how a shelf of
substrates gets set without inventing SQL for it.

The loop is pure I/O: it holds the shelf, rebuilds the database when the
shelf changes, and prints what `query` returns. Nothing here parses or
evaluates, and nothing here knows which tables exist.
"""
from __future__ import annotations

import json
import sys
from collections.abc import Callable, Mapping, Sequence
from typing import Any, TextIO

from .query import (
    QueryError,
    QueryTable,
    query_database,
    query_schema,
    render_table,
    run_query,
)

BANNER = (
    "chemtrans query shell. One query per line, `\\` continues a line.\n"
    "Rows are template applications -- graph-level hypotheses, not "
    "established reactions.\n"
    "`.help` for commands, `.quit` to leave."
)

HELP = """\
  SELECT ... FROM <table> [WHERE ...] [GROUP BY ...] [ORDER BY ...]
                          [LIMIT n [OFFSET n]]
  .tables              the tables and their columns
  .schema [table]      one table's columns
  .shelf [SMILES ...]  show or set the substrates `discoveries` explores
  .json [on|off]       print results as JSON instead of a table
  .help                this
  .quit                leave (Ctrl-D does the same)
No joins, no subqueries, no writes: the catalogue is read-only."""


class Shell:
    """The shell's state: the shelf, the output format, and the database.

    `build` is handed in rather than imported so that this module stays
    clear of the library, as every other module below the package root does.
    """

    def __init__(self,
                 build: Callable[[Sequence[str]], Mapping[str, QueryTable]],
                 out: TextIO,
                 shelf: Sequence[str] = ()):
        self.build = build
        self.out = out
        self.shelf: list[str] = list(shelf)
        self.as_json = False
        self.tables = build(self.shelf)

    def say(self, text: str) -> None:
        self.out.write(text if text.endswith("\n") else text + "\n")

    # -- commands

    def command(self, line: str) -> bool:
        """Run a dot-command. Returns False to end the session."""
        word, _, rest = line[1:].strip().partition(" ")
        rest = rest.strip()
        word = word.lower()
        if word in ("quit", "exit", "q"):
            return False
        if word in ("help", "h", "?"):
            self.say(HELP)
        elif word == "tables":
            for entry in query_schema(self.tables):
                self.say(f"{entry['table']}: {', '.join(entry['columns'])}")
        elif word == "schema":
            self.schema(rest)
        elif word == "shelf":
            self.set_shelf(rest)
        elif word == "json":
            self.set_json(rest)
        else:
            self.say(f"Unknown command {('.' + word)!r}. `.help` lists them.")
        return True

    def schema(self, name: str) -> None:
        entries = query_schema(self.tables)
        if name:
            entries = [e for e in entries if e["table"] == name.lower()]
            if not entries:
                self.say(f"No table named {name!r}.")
                return
        for entry in entries:
            self.say(entry["table"])
            for column in entry["columns"]:
                self.say(f"  {column}")

    def set_shelf(self, rest: str) -> None:
        """Set the substrates, or show them. Rebuilds the database, which
        discards the cached `discoveries` -- the old rows were for the old
        shelf and silently keeping them would be a lie."""
        if not rest:
            self.say("shelf: " + (" ".join(self.shelf) or "(empty)"))
            return
        self.shelf = rest.split()
        self.tables = self.build(self.shelf)
        self.say(f"shelf: {' '.join(self.shelf)} "
                 f"({len(self.shelf)} substrate"
                 f"{'s' if len(self.shelf) != 1 else ''})")

    def set_json(self, rest: str) -> None:
        if rest.lower() in ("on", "true", ""):
            self.as_json = True
        elif rest.lower() in ("off", "false"):
            self.as_json = False
        else:
            self.say(f"Expected `.json on` or `.json off`, not {rest!r}.")
            return
        self.say(f"json: {'on' if self.as_json else 'off'}")

    # -- queries

    def query(self, sql: str) -> None:
        """Run one query. A bad query, or a refused enumeration, prints its
        message and leaves the session alone: in a shell an error is an
        answer, not a crash."""
        try:
            result = run_query(sql, self.tables)
        except (QueryError, ValueError) as exc:
            self.say(f"error: {exc}")
            return
        if self.as_json:
            self.say(json.dumps(result.to_dict(), indent=2))
        else:
            self.out.write(render_table(result))

    def feed(self, line: str) -> bool:
        """One complete line of input. Returns False to end the session."""
        stripped = line.strip()
        if not stripped:
            return True
        if stripped.startswith("."):
            return self.command(stripped)
        self.query(stripped)
        return True


def run_shell(build: Callable[[Sequence[str]], Mapping[str, QueryTable]],
              *,
              shelf: Sequence[str] = (),
              stdin: TextIO | None = None,
              out: TextIO | None = None,
              prompt: bool = True) -> Shell:
    """Read, evaluate, print, loop. Returns the shell, for a caller that
    wants its final state.

    Input is read line by line rather than with `input()` so the loop works
    the same on a pipe as on a terminal. Ctrl-C abandons the line in hand;
    Ctrl-D ends the session.
    """
    stdin = stdin if stdin is not None else sys.stdin
    out = out if out is not None else sys.stdout
    shell = Shell(build, out, shelf)
    if prompt:
        shell.say(BANNER)
    pending = ""
    while True:
        if prompt:
            out.write("... " if pending else "chemtrans> ")
            out.flush()
        try:
            line = stdin.readline()
        except KeyboardInterrupt:        # Ctrl-C: drop the line, keep going
            pending = ""
            out.write("\n")
            continue
        if not line:                     # EOF
            if prompt:
                out.write("\n")
            return shell
        if line.rstrip("\n").endswith("\\"):
            pending += line.rstrip("\n")[:-1] + " "
            continue
        if not shell.feed(pending + line):
            return shell
        pending = ""


def shell_database(shelf: Sequence[str],
                   sweep: Sequence[str] = (),
                   **explore_options: Any) -> Mapping[str, QueryTable]:
    """The shipped library as a database: every family, the catalogued
    reactions, the decoys, and `discoveries` over `shelf`.

    `sweep` names the families `discoveries` explores with, as
    `library.templates_for` takes them; empty is the organic set, which is
    what `chemtrans explore` defaults to. The `templates` table lists every
    family either way, whether the engine loads it or not -- so a query can
    name a template the `discoveries` table was never given, and
    `--family` is how a caller closes that gap.

    The library is imported from the package root, not from `library`,
    because only `__init__` imports the library -- the same reason
    `cli.explore` does.
    """
    from . import ChemTransEngine, library
    families = {"organic": library.standard_templates()}
    families.update({name: library.group(name) for name in library.groups()})
    return query_database(
        families,
        known_reactions=library.KNOWN_REACTIONS,
        decoys=library.DECOYS,
        engine=ChemTransEngine(library.templates_for(sweep)),
        shelf=shelf,
        explore_options=explore_options,
    )
