from __future__ import annotations

import argparse
import json
import sys
from functools import partial

from .discovery import explore, render_report, triage_report
from .engine import ChemTransEngine


def main():
    parser = argparse.ArgumentParser(prog="chemtrans")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("parse", help="Parse and canonicalize SMILES")
    p.add_argument("smiles", nargs="+")
    e = sub.add_parser("explore", help="Apply the standard library to a shelf "
                                       "of substrates and rank what comes out "
                                       "for review")
    e.add_argument("smiles", nargs="+")
    e.add_argument("--family", action="append", default=[], metavar="NAME",
                   help="a reaction family to sweep with, repeatable; "
                        "'organic' is the default set and 'all' is every "
                        "family the library ships. `chemtrans query \"SELECT "
                        "DISTINCT family FROM templates\"` lists them")
    e.add_argument("--max-reactants", type=int, default=2)
    e.add_argument("--max-combinations", type=int, default=20000,
                   help="refuse rather than truncate above this many "
                        "reactant combinations")
    e.add_argument("--min-score", type=float, default=0.0,
                   help="keep findings meeting at least this fraction of the "
                        "triage criteria (0 to 1)")
    e.add_argument("--limit", type=int, default=20,
                   help="findings to list; the report states the full count "
                        "either way")
    e.add_argument("--json", action="store_true",
                   help="emit the report as JSON instead of text")
    q = sub.add_parser("query", help="run one SQL-like query over the "
                                     "library and, with --shelf, over what "
                                     "it can make of those substrates")
    q.add_argument("sql")
    q.add_argument("--shelf", nargs="*", default=[], metavar="SMILES",
                   help="substrates the `discoveries` table explores")
    q.add_argument("--family", action="append", default=[], metavar="NAME",
                   help="a reaction family the `discoveries` table sweeps "
                        "with, repeatable; 'organic' is the default set and "
                        "'all' is every family. The `templates` table lists "
                        "every family either way")
    q.add_argument("--json", action="store_true",
                   help="emit the rows as JSON instead of a table")
    r = sub.add_parser("repl", help="interactive query shell")
    r.add_argument("--shelf", nargs="*", default=[], metavar="SMILES",
                   help="substrates to start with; `.shelf` changes them")
    r.add_argument("--family", action="append", default=[], metavar="NAME",
                   help="a reaction family the `discoveries` table sweeps "
                        "with, repeatable; 'organic' is the default set and "
                        "'all' is every family. The `templates` table lists "
                        "every family either way")

    args = parser.parse_args()
    if args.command == "parse":
        engine = ChemTransEngine()
        print(json.dumps([engine.molecule(s).to_dict() for s in args.smiles], indent=2))
    elif args.command == "explore":
        # The shipped library, not a bare engine: a shelf explored with no
        # templates finds nothing, which reads like a result. Imported from
        # the package root because only __init__ imports library.py.
        from . import library
        try:
            engine = ChemTransEngine(library.templates_for(args.family))
            found = explore(engine, args.smiles,
                            max_reactants=args.max_reactants,
                            max_combinations=args.max_combinations)
            report = triage_report(found, min_score=args.min_score,
                                   limit=args.limit)
        except KeyError as exc:
            # An unknown family. `library.group` lists the real ones in the
            # message; KeyError renders it with quotes around it, which
            # args[0] drops.
            sys.exit(f"chemtrans explore: {exc.args[0]}")
        except ValueError as exc:
            # A refused bound or a bad argument. The message names the size
            # and what to change, so print it rather than a traceback.
            sys.exit(f"chemtrans explore: {exc}")
        if args.json:
            print(json.dumps(report, indent=2))
        else:
            print(render_report(report), end="")
    elif args.command == "query":
        # Same import reason as above: the shell's database is the shipped
        # library, and the library is reached through the package root.
        from .query import QueryError, render_table, run_query
        from .repl import shell_database
        try:
            result = run_query(args.sql,
                               shell_database(args.shelf, args.family))
        except KeyError as exc:
            # An unknown family, named in `library.group`'s message.
            sys.exit(f"chemtrans query: {exc.args[0]}")
        except (QueryError, ValueError) as exc:
            # A typo in the query, or an enumeration `explore` refused: the
            # message names what to change, so print it without a traceback.
            sys.exit(f"chemtrans query: {exc}")
        if args.json:
            print(json.dumps(result.to_dict(), indent=2))
        else:
            print(render_table(result), end="")
    elif args.command == "repl":
        from .repl import run_shell, shell_database
        run_shell(partial(shell_database, sweep=args.family),
                  shelf=args.shelf,
                  prompt=sys.stdin.isatty())


if __name__ == "__main__":
    main()
