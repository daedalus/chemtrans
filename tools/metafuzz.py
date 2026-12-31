#!/usr/bin/env python3
"""Fuzz the fuzzer: plant a defect and check the properties report it.

`tools/fuzz.py` runs the properties against the real engine, where passing
is the good outcome. This runs them against an engine broken on purpose,
where passing is the bad one.

    python tools/metafuzz.py                  # every sabotage
    python tools/metafuzz.py --only top_k_overrun
    python tools/metafuzz.py --survey         # which property notices what

Each sabotage names the mutators that must catch it. For each of those, two
runs over the same seeds: the sound engine, which must stay clean, and the
sabotaged one, which must produce at least one failure. The first run is
what makes the second mean anything -- a property that fails on a sound
engine is not discriminating, it is broken.

`--survey` drops the expectations and runs every mutator against every
sabotage, which is how the gaps in `FINDINGS.md` were found. It is slow.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tools.fuzz import run_case
from tools.fuzzkit import ALL_MUTATORS
from tools.fuzzkit.sabotage import SABOTAGES


def noticing_seeds(mutator: str, sabotage_name: str, seeds: range,
                   limit: int = 1) -> list[int]:
    """Seeds on which `mutator` reports the planted defect, up to `limit`.

    Stops at `limit` because one case is enough to prove the property can
    fail, and the sabotaged engine is the slow half of the run.
    """
    sabotage = SABOTAGES[sabotage_name]
    found: list[int] = []
    with sabotage.plant():
        for seed in seeds:
            if run_case(mutator, seed):
                found.append(seed)
                if len(found) >= limit:
                    break
    return found


def clean_seeds(mutator: str, seeds: range) -> list[tuple[int, str]]:
    """Cases the mutator fails on the sound engine: there must be none."""
    return [(seed, problem) for seed in seeds
            if (problem := run_case(mutator, seed))]


def check(sabotage_name: str) -> int:
    """One sabotage against every property that must catch it."""
    sabotage = SABOTAGES[sabotage_name]
    seeds = range(sabotage.seeds)
    failures = 0
    for mutator in sabotage.caught_by:
        unsound = clean_seeds(mutator, seeds)
        if unsound:
            seed, problem = unsound[0]
            print(f"FAIL {sabotage_name} -> {mutator}: fails on the sound "
                  f"engine at seed {seed}\n     {problem}")
            failures += 1
            continue
        noticed = noticing_seeds(mutator, sabotage_name, seeds)
        if not noticed:
            print(f"FAIL {sabotage_name} -> {mutator}: unnoticed over "
                  f"{sabotage.seeds} seeds"
                  + (f"\n     note: {sabotage.note}" if sabotage.note else ""))
            failures += 1
        else:
            print(f"ok   {sabotage_name} -> {mutator}: caught at seed "
                  f"{noticed[0]}")
    return failures


def survey(seeds: int) -> None:
    """Every mutator against every sabotage, expectations ignored."""
    for name, sabotage in SABOTAGES.items():
        caught = []
        for mutator in sorted(ALL_MUTATORS):
            if noticing_seeds(mutator, name, range(seeds)):
                caught.append(mutator)
        expected = set(sabotage.caught_by)
        extra = [m for m in caught if m not in expected]
        missing = sorted(expected - set(caught))
        print(f"{name}:")
        print(f"  caught by   {', '.join(caught) or 'NOTHING'}")
        if extra:
            print(f"  also caught by (not declared) {', '.join(extra)}")
        if missing:
            print(f"  declared but silent over {seeds} seeds: "
                  f"{', '.join(missing)}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", action="append", default=[],
                        metavar="SABOTAGE", help="run only these sabotages")
    parser.add_argument("--survey", action="store_true",
                        help="run every mutator against every sabotage")
    parser.add_argument("--seeds", type=int, default=40,
                        help="seeds per pair in --survey (default 40)")
    parser.add_argument("--list", action="store_true",
                        help="list the sabotages and exit")
    args = parser.parse_args(argv)

    if args.list:
        for name, sabotage in SABOTAGES.items():
            print(f"{name}: caught by {', '.join(sabotage.caught_by)}")
        return 0

    unknown = [n for n in args.only if n not in SABOTAGES]
    if unknown:
        parser.error(f"unknown sabotages: {', '.join(unknown)}")

    if args.survey:
        survey(args.seeds)
        return 0

    failures = sum(check(name) for name in (args.only or SABOTAGES))
    print(f"\n{failures} undetected sabotages")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
