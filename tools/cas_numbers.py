#!/usr/bin/env python3
"""Keep `chemtrans/cas.py` in step with the molecules `library.py` names.

Molecules are found with `ast` (see `pubchem_refs.named_molecules`), and only
the `_CAS` assignment is rewritten.

    python tools/cas_numbers.py check          # offline; exit 1 on drift
    python tools/cas_numbers.py write DIR      # DIR: chemicals/Identifiers
"""

from __future__ import annotations

import ast
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from tools.pubchem_refs import LIBRARY, inchikey, named_molecules

TABLE = LIBRARY.with_name("cas.py")

#: Searched in order; the first number found wins. The large PubChem dump is
#: last: it files extra numbers under fructose and glucose.
DATABASES = (
    "chemical identifiers example user db.tsv",
    "chemical identifiers pubchem small.tsv",
    "Inorganic db.tsv",
    "Anion db.tsv",
    "Cation db.tsv",
    "chemical identifiers pubchem large.tsv",
)


def valid(number: str) -> bool:
    """CAS format and check digit: 64-17-5 passes, 64-17-4 does not."""
    parts = number.split("-")
    if [len(p) for p in parts[1:]] != [2, 1] or not 2 <= len(parts[0]) <= 7:
        return False
    if not "".join(parts).isdigit():
        return False
    body = parts[0] + parts[1]
    return sum(i * int(d) for i, d in enumerate(reversed(body), 1)) % 10 == int(parts[2])


def table_node(source: str) -> ast.AnnAssign:
    for node in ast.parse(source).body:
        if isinstance(node, ast.AnnAssign) and getattr(node.target, "id", "") == "_CAS":
            return node
    raise SystemExit("cas.py has no `_CAS` assignment")


def read_table(source: str) -> dict[str, str | None]:
    value = table_node(source).value
    assert value is not None
    return ast.literal_eval(value)


def splice(source: str, table: dict[str, str | None]) -> str:
    """`source` with only the `_CAS` lines replaced."""
    node = table_node(source)
    rows = [
        f"    {json.dumps(s)}: {'None' if n is None else json.dumps(n)},"
        for s, n in sorted(table.items())
    ]
    text = "\n".join(["_CAS: dict[str, str | None] = {", *rows, "}"]) + "\n"
    lines = source.splitlines(keepends=True)
    assert node.end_lineno is not None
    lines[node.lineno - 1 : node.end_lineno] = [text]
    return "".join(lines)


def lookup(directory: Path, keys: set[str]) -> dict[str, str]:
    """InChIKey -> CAS. Columns: CID, CAS, ..., InChIKey in the seventh."""
    found: dict[str, str] = {}
    for name in DATABASES:
        with (directory / name).open(encoding="utf-8") as handle:
            for line in handle:
                row = line.rstrip("\n").split("\t")
                if len(row) > 6 and row[6] in keys and valid(row[1]):
                    found.setdefault(row[6], row[1])
    return found


def check(library_source: str, table_source: str) -> list[str]:
    named, problems = named_molecules(library_source)
    table = read_table(table_source)
    problems += [f"missing: {s}" for s in sorted(named.keys() - table.keys())]
    problems += [f"stale: {s}" for s in sorted(table.keys() - named.keys())]
    problems += [
        f"invalid: {s} has {n!r}" for s, n in table.items() if n is not None and not valid(n)
    ]
    return problems


def main(argv: list[str]) -> int:
    library = LIBRARY.read_text()
    if len(argv) == 2 and argv[0] == "write":
        named, problems = named_molecules(library)
        if problems:
            raise SystemExit("\n".join(problems))
        keys = {s: inchikey(s) for s in named}
        found = lookup(Path(argv[1]), {k for k in keys.values() if k})
        table = {s: found.get(k or "") for s, k in keys.items()}
        TABLE.write_text(splice(TABLE.read_text(), table))
    elif argv != ["check"]:
        raise SystemExit(__doc__)
    problems = check(library, TABLE.read_text())
    table = read_table(TABLE.read_text())
    known = sum(n is not None for n in table.values())
    print("\n".join(problems) or f"ok: {known}/{len(table)} molecules have a CAS number")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
