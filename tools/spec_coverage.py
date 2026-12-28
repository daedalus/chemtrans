#!/usr/bin/env python3
"""Which of the engine's behaviours have a formal model, and which do not.

A `specs/` directory is easy to mistake for coverage. This says plainly what
is modelled: one line per module, the spec that covers it or `-`, and a note
on what the model does and does not reach.

`--strict` exits non-zero if a module claims a model that is not there, which
is the failure mode that matters: a spec deleted or renamed while the table
still advertises it.

    python tools/spec_coverage.py [--strict]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SPECS = ROOT / "specs"

#: module -> (spec module or None, what the model covers / why there is none).
#: Hand-maintained: a model follows the code, so adding one means adding its
#: row here. See AGENTS.md "Workflow: change the search".
COVERAGE: dict[str, tuple[str | None, str]] = {
    "engine.py": (
        "Retrosynthesis",
        "synthesize's control structure: FIFO queue, node budget, the order "
        "of the four checks after a pop, the multiset visited key, the no-op "
        "guard, and a frontier that may repeat a molecule. Chemistry is "
        "abstracted away entirely; predict, diagnose and analyze are not "
        "modelled. The rule set is abstract too, so whether a rule came "
        "from a reverse_smarts or a disconnection_smarts is invisible "
        "here: that distinction is chemical, and the round trip in "
        "tests/test_disconnections.py is what checks it.",
    ),
    "chemistry.py": (
        None,
        "The validators are RDKit calls and arithmetic over element counts. "
        "What they would need is a model of RDKit, so they are covered by "
        "the decoy templates in library.DECOYS instead -- each one is a "
        "check shown failing on a known input.",
    ),
    "discovery.py": (
        None,
        "GAP. explore's two enumerations have properties worth stating "
        "formally: each refuses rather than truncates, dedup discards "
        "reactant order, and a no-op application is discarded. Two of the "
        "three are checked only by the metamorphic properties in "
        "tools/fuzzkit. The per-template pass adds one a model would state "
        "well: a template is reachable from a shelf that fills every one of "
        "its reactant positions, whatever its arity -- which is a claim "
        "about coverage, not about chemistry, and is checked today only by "
        "replaying KNOWN_REACTIONS through explore.",
    ),
    "oxidation.py": (
        None,
        "GAP. The state-pairing heuristic in analyze_redox (reactant states "
        "paired with product states in sorted order) is a bounded, finite "
        "piece of combinatorics and the most model-shaped code in the "
        "package after the search loop.",
    ),
    "dilution.py": (None, "Closed-form arithmetic; nothing to model."),
    "supercritical.py": (None, "Closed-form arithmetic; nothing to model."),
    "thermo.py": (None, "Arithmetic over supplied constants; nothing to model."),
    "pka.py": (
        None,
        "A table of measured values plus Henderson-Hasselbalch and a pKa "
        "difference; nothing to model. tests/test_pka.py pins the table, "
        "the bounds and the refusals.",
    ),
    "conditions.py": (
        None,
        "Typed fields and unit conversion. The invariant worth stating is "
        "'absent means unknown, never ambient', which is a parsing rule, not "
        "a state machine; the module's own tests pin it.",
    ),
    "yields.py": (
        None,
        "Closed-form equilibrium arithmetic (Kx = Kp * P**-dn). Checked "
        "against published equilibrium curves, which a model cannot do.",
    ),
    "catalysis.py": (
        None,
        "GAP. turn_over iterates a cycle over a molecule pool, which is a "
        "state machine with a termination question, like the search loop.",
    ),
    "chelation.py": (
        None,
        "GAP. Mostly graph predicates, but choosing which cycles count as "
        "chelate rings is finite combinatorics over a donor set, and the "
        "rule got it wrong twice: FastFindRings returned macrocycles, then a "
        "covering rule dropped the middle ring of any chain of four donors. "
        "A model would state 'one ring per neighbouring donor pair, and no "
        "others'. The fuzz mutator "
        "polydentate_chelate_rings_are_the_small_ones checks that over "
        "generated chains instead.",
    ),
    "organic.py": (
        None,
        "Substructure matching against a curated pattern list, plus one "
        "formula. Nothing to model: the patterns are data and the matcher is "
        "RDKit's.",
    ),
    "sense.py": (
        None,
        "Substructure matching against a curated motif list, plus one atom "
        "property. Nothing to model: no state, and the matcher is RDKit's. "
        "The property worth stating -- that no curated product is flagged "
        "and every listed motif has a flagged example and a look-alike "
        "that passes -- is checked by tests/test_sense.py.",
    ),
    "inorganic.py": (
        None,
        "Table lookups and electron bookkeeping per atom. The VSEPR table is "
        "data; the lone-pair count is arithmetic over one atom's bonds.",
    ),
    "query.py": (
        None,
        "A recursive-descent parser over a one-page grammar and a filter "
        "over dicts. The property worth stating -- that a query reports no "
        "row the underlying table does not hold -- is checked by "
        "tests/test_query.py against the library and against explore; "
        "nothing here has state to model.",
    ),
    "repl.py": (None, "A read-eval-print loop over query.py; I/O only."),
    "resonance.py": (None, "Canonicalization; covered by the idempotence property."),
    "library.py": (None, "Data and accessors."),
    "pubchem.py": (None, "A lookup table and two URL builders; no search to model."),
    "cas.py": (None, "A lookup table; no search to model."),
    "models.py": (None, "Dataclasses."),
    "cli.py": (None, "Argument parsing."),
}


def report(modules: list[str], present: set[str]) -> list[str]:
    """Print the table; return what the table claims and cannot show."""
    problems: list[str] = []
    width = max(len(m) for m in modules)
    for module in modules:
        spec, note = COVERAGE.get(
            module, (None, "NOT LISTED in tools/spec_coverage.py"))
        if module not in COVERAGE:
            problems.append(f"{module}: not listed")
        elif spec and spec not in present:
            problems.append(f"{module}: claims specs/{spec}.tla, which is not there")
        print(f"{module:<{width}}  {spec or '-':<16}  {note}")
    return problems


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strict", action="store_true",
                        help="fail if a claimed spec is missing")
    args = parser.parse_args(argv)

    modules = sorted(p.name for p in (ROOT / "chemtrans").glob("*.py")
                     if p.name != "__init__.py")
    problems = report(modules, {p.stem for p in SPECS.glob("*.tla")})

    models = [p for p in SPECS.glob("MCRetrosynthesis*.cfg")
              if "_decoy" not in p.name]
    decoys = list(SPECS.glob("*_decoy.cfg"))
    modelled = sum(1 for spec, _ in COVERAGE.values() if spec)
    print(f"\n{modelled}/{len(modules)} modules modelled; "
          f"{len(models)} model cfgs, {len(decoys)} decoy cfgs")

    for problem in problems:
        print(f"MISSING {problem}", file=sys.stderr)
    return 1 if args.strict and problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
