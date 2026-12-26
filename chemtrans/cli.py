from __future__ import annotations

import argparse
import json
import sys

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
    args = parser.parse_args()
    if args.command == "parse":
        engine = ChemTransEngine()
        print(json.dumps([engine.molecule(s).to_dict() for s in args.smiles], indent=2))
    elif args.command == "explore":
        # The shipped library, not a bare engine: a shelf explored with no
        # templates finds nothing, which reads like a result. Imported from
        # the package root because only __init__ imports library.py.
        from . import default_engine
        try:
            found = explore(default_engine(), args.smiles,
                            max_reactants=args.max_reactants,
                            max_combinations=args.max_combinations)
            report = triage_report(found, min_score=args.min_score,
                                   limit=args.limit)
        except ValueError as exc:
            # A refused bound or a bad argument. The message names the size
            # and what to change, so print it rather than a traceback.
            sys.exit(f"chemtrans explore: {exc}")
        if args.json:
            print(json.dumps(report, indent=2))
        else:
            print(render_report(report), end="")


if __name__ == "__main__":
    main()
