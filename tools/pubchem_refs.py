#!/usr/bin/env python3
"""Keep `chemtrans/pubchem.py` in step with the molecules `library.py` names.

A molecule enters the library as a SMILES string inside a `KnownReaction` or
a `Shelf`. This finds those strings with `ast`, not a regex, so a string
that merely looks like a molecule elsewhere is ignored and a molecule that
is not a literal is reported. It then reads and rewrites the `_REFS` table in
`chemtrans/pubchem.py` the same way: `ast` locates the assignment and only
its lines are replaced, so the rest of the file is untouched.

    python tools/pubchem_refs.py check             # offline; exit 1 on drift
    python tools/pubchem_refs.py write             # add new rows, drop stale
    python tools/pubchem_refs.py write --cid CCO=702 --source web
    python tools/pubchem_refs.py resolve [--verify]  # needs network

`write` fills the InChIKey from RDKit and leaves every CID it was not given
empty. `--cid` records a CID the caller has confirmed against a source that
lists it beside the same InChIKey; the tool cannot check that offline.
`resolve` asks PUG REST for the CID of each InChIKey and keeps an answer only
if it is exactly one; `--verify` asks the other way round for the CIDs
already recorded. Neither network path has been run against the live service
from the environment this was written in.
"""

from __future__ import annotations

import argparse
import ast
import json
import sys
import time
import urllib.error
import urllib.request
from collections.abc import Callable
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LIBRARY = ROOT / "chemtrans" / "library.py"
TABLE = ROOT / "chemtrans" / "pubchem.py"

REST = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

#: Where `library.py` keeps molecules, as call -> (positional indexes,
#: keyword names) of the tuples that hold them.
FIELDS: dict[str, tuple[tuple[int, ...], tuple[str, ...]]] = {
    "KnownReaction": ((1, 2), ("reactants", "products")),
    "Shelf": ((1,), ("substrates",)),
}

Row = tuple[str, int | None, str]


def _rdkit():
    from rdkit import Chem, RDLogger
    from rdkit.Chem import inchi

    RDLogger.DisableLog("rdApp.*")  # "not removing hydrogen atom" for [H][H]

    return Chem, inchi


def canonical(smiles: str) -> str | None:
    """RDKit's canonical SMILES, or None if it does not parse."""
    chem, _ = _rdkit()
    mol = chem.MolFromSmiles(smiles)
    return None if mol is None else chem.MolToSmiles(mol)


def inchikey(smiles: str) -> str | None:
    chem, inchi = _rdkit()
    mol = chem.MolFromSmiles(smiles)
    return None if mol is None else (inchi.MolToInchiKey(mol) or None)


def named_molecules(source: str) -> tuple[dict[str, list[int]], list[str]]:
    """Every molecule `library.py` names: canonical SMILES -> line numbers.

    Also returns problems: a molecule slot holding something that is not a
    string literal, or a string RDKit cannot parse. A problem is reported
    with its line, never skipped.
    """
    found: dict[str, list[int]] = {}
    problems: list[str] = []
    for node in ast.walk(ast.parse(source)):
        if not (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)):
            continue
        spec = FIELDS.get(node.func.id)
        if spec is None:
            continue
        positions, names = spec
        slots = [node.args[i] for i in positions if i < len(node.args)]
        slots += [k.value for k in node.keywords if k.arg in names]
        for slot in slots:
            items = slot.elts if isinstance(slot, ast.Tuple | ast.List) else [slot]
            for item in items:
                if not (isinstance(item, ast.Constant) and isinstance(item.value, str)):
                    problems.append(
                        f"library.py:{item.lineno}: {node.func.id} holds "
                        f"{ast.unparse(item)!r}, not a string literal"
                    )
                    continue
                smiles = canonical(item.value)
                if smiles is None:
                    problems.append(f"library.py:{item.lineno}: {item.value!r} is not a molecule")
                    continue
                found.setdefault(smiles, []).append(item.lineno)
    return found, problems


def table_node(tree: ast.Module) -> ast.AnnAssign | ast.Assign:
    """The `_REFS` assignment."""
    for node in tree.body:
        if isinstance(node, ast.AnnAssign):
            targets: list[ast.expr] = [node.target]
        elif isinstance(node, ast.Assign):
            targets = node.targets
        else:
            continue
        if any(isinstance(t, ast.Name) and t.id == "_REFS" for t in targets):
            return node
    raise SystemExit("pubchem.py has no `_REFS` assignment")


def read_table(source: str) -> dict[str, Row]:
    node = table_node(ast.parse(source))
    assert node.value is not None
    return ast.literal_eval(node.value)


def render(table: dict[str, Row]) -> str:
    """The `_REFS` assignment, rows in SMILES order."""
    lines = ["_REFS: dict[str, tuple[str, int | None, str]] = {"]
    for smiles, (key, cid, source) in sorted(table.items()):
        row = f"({json.dumps(key)}, {cid!r}, {json.dumps(source)})"
        lines.append(f"    {json.dumps(smiles)}: {row},")
    lines.append("}")
    return "\n".join(lines) + "\n"


def splice(source: str, table: dict[str, Row]) -> str:
    """`source` with only the `_REFS` lines replaced."""
    node = table_node(ast.parse(source))
    lines = source.splitlines(keepends=True)
    assert node.end_lineno is not None
    lines[node.lineno - 1 : node.end_lineno] = [render(table)]
    return "".join(lines)


def check(library_source: str, table_source: str) -> list[str]:
    """Every way the table can disagree with the library. Empty is clean."""
    named, problems = named_molecules(library_source)
    table = read_table(table_source)
    for smiles in sorted(named.keys() - table.keys()):
        problems.append(f"missing: {smiles} (library.py:{named[smiles][0]})")
    for smiles in sorted(table.keys() - named.keys()):
        problems.append(f"stale: {smiles} is no longer named in library.py")
    seen: dict[int, str] = {}
    for smiles, (key, cid, source) in sorted(table.items()):
        if smiles in named and key != inchikey(smiles):
            problems.append(f"inchikey: {smiles} has {key}, RDKit gives {inchikey(smiles)}")
        if canonical(smiles) != smiles:
            problems.append(f"canonical: {smiles!r} is not RDKit's canonical form")
        if cid is None:
            if source:
                problems.append(f"source: {smiles} has a source and no CID")
            continue
        if not (isinstance(cid, int) and cid > 0):
            problems.append(f"cid: {smiles} has {cid!r}")
        if source not in ("pug", "web"):
            problems.append(f"source: {smiles} has CID {cid} from {source!r}")
        if cid in seen:
            problems.append(f"cid: {cid} is on both {seen[cid]} and {smiles}")
        seen[cid] = smiles
    return problems


def rebuild(
    library_source: str,
    table_source: str,
    cids: dict[str, tuple[int, str]],
) -> dict[str, Row]:
    """The table `write` produces: current rows kept, new ones empty."""
    named, problems = named_molecules(library_source)
    if problems:
        raise SystemExit("\n".join(problems))
    old = read_table(table_source)
    table: dict[str, Row] = {}
    for smiles in named:
        _, cid, source = old.get(smiles, ("", None, ""))
        if smiles in cids:
            cid, source = cids[smiles]
        key = inchikey(smiles)
        assert key is not None
        table[smiles] = (key, cid, source)
    return table


def fetch(url: str) -> list[str]:
    """Lines of a PUG REST text reply; a 404 (no match) is an empty list."""
    request = urllib.request.Request(url, headers={"User-Agent": "chemtrans-pubchem-refs"})
    time.sleep(0.25)  # PubChem asks for at most five requests a second
    try:
        with urllib.request.urlopen(request, timeout=20) as reply:
            return reply.read().decode().split()
    except urllib.error.HTTPError as error:
        if error.code == 404:
            return []
        raise


def resolve(
    table: dict[str, Row],
    get: Callable[[str], list[str]] = fetch,
    verify: bool = False,
) -> tuple[dict[str, Row], list[str]]:
    """Fill missing CIDs from PUG REST; with `verify`, check the recorded ones.

    A CID is taken only when the InChIKey returns exactly one. Several is
    a question for a person, so it is reported and left empty. A recorded
    CID that PubChem files under a different InChIKey is reported, never
    changed.
    """
    out = dict(table)
    notes: list[str] = []
    for smiles, (key, cid, _) in sorted(table.items()):
        if cid is None:
            found = get(f"{REST}/compound/inchikey/{key}/cids/TXT")
            if len(found) == 1 and found[0].isdigit():
                out[smiles] = (key, int(found[0]), "pug")
            else:
                notes.append(f"{smiles}: {len(found)} CIDs for {key}, left empty")
        elif verify:
            reply = get(f"{REST}/compound/cid/{cid}/property/InChIKey/TXT")
            if reply != [key]:
                notes.append(f"{smiles}: CID {cid} is {reply}, table has {key}")
    return out, notes


def _parse_cids(items: list[str], source: str) -> dict[str, tuple[int, str]]:
    cids: dict[str, tuple[int, str]] = {}
    for item in items:
        smiles, _, number = item.rpartition("=")
        canon = canonical(smiles)
        if canon is None or not number.isdigit():
            raise SystemExit(f"--cid wants SMILES=CID, got {item!r}")
        cids[canon] = (int(number), source)
    return cids


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("check", help="offline; exit 1 if the table and library differ")
    write = sub.add_parser("write", help="add rows for new molecules, drop stale ones")
    write.add_argument("--cid", action="append", default=[], metavar="SMILES=CID")
    write.add_argument("--source", choices=["web", "pug"], default="web")
    res = sub.add_parser("resolve", help="fill CIDs from PUG REST (network)")
    res.add_argument("--verify", action="store_true", help="also check recorded CIDs")
    args = parser.parse_args(argv)

    library_source = LIBRARY.read_text()
    table_source = TABLE.read_text()
    if args.command == "check":
        problems = check(library_source, table_source)
        print("\n".join(problems) or f"ok: {len(read_table(table_source))} molecules")
        return 1 if problems else 0
    if args.command == "write":
        table = rebuild(library_source, table_source, _parse_cids(args.cid, args.source))
    else:
        table, notes = resolve(read_table(table_source), verify=args.verify)
        print("\n".join(notes))
    TABLE.write_text(splice(table_source, table))
    problems = check(library_source, TABLE.read_text())
    print("\n".join(problems) or f"wrote {len(table)} rows")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
