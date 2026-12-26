from __future__ import annotations

import argparse
import json

from .engine import ChemTransEngine


def main():
    parser = argparse.ArgumentParser(prog="chemtrans")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("parse", help="Parse and canonicalize SMILES")
    p.add_argument("smiles", nargs="+")
    args = parser.parse_args()
    engine = ChemTransEngine()
    if args.command == "parse":
        print(json.dumps([engine.molecule(s).to_dict() for s in args.smiles], indent=2))
