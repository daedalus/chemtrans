#!/usr/bin/env python3
"""Run the metamorphic and regression mutators on random cases.

    python tools/fuzz.py                      # every mutator, 20 cases each
    python tools/fuzz.py --cases 200          # longer campaign
    python tools/fuzz.py --only route_connectivity
    python tools/fuzz.py --replay route_connectivity:12345

A failure prints the mutator and the case seed; those two rebuild the case
exactly, which is what `--replay` takes.
"""
from __future__ import annotations

import argparse
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tools.fuzzkit import ALL_MUTATORS


def run_case(name: str, case_seed: int) -> str | None:
    """One case: the seed alone decides the inputs."""
    rng = random.Random(case_seed)
    try:
        return ALL_MUTATORS[name](rng)()
    except Exception as exc:
        return f"raised {type(exc).__name__}: {exc}"


def run_campaign(names: list[str], cases: int, seed: int) -> int:
    """Every chosen mutator over `cases` random cases each.

    Case seeds are drawn from the campaign seed, so a whole campaign is
    reproducible from --seed and a single case from --replay.
    """
    failures = 0
    for name in names:
        seeds = random.Random(f"{seed}:{name}").sample(range(10**9), cases)
        problems = 0
        for case_seed in seeds:
            problem = run_case(name, case_seed)
            if problem:
                problems += 1
                failures += 1
                print(f"FAIL {name}:{case_seed}\n     {problem}")
        print(f"{'fail' if problems else 'ok  '} {name}: "
              f"{cases - problems}/{cases} cases passed")
    return failures


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases", type=int, default=20,
                        help="cases per mutator (default 20)")
    parser.add_argument("--seed", type=int, default=0,
                        help="campaign seed; case seeds derive from it")
    parser.add_argument("--only", action="append", default=[],
                        metavar="MUTATOR", help="run only these mutators")
    parser.add_argument("--replay", metavar="MUTATOR:SEED",
                        help="re-run one saved case")
    parser.add_argument("--list", action="store_true",
                        help="list the mutators and exit")
    args = parser.parse_args(argv)

    if args.list:
        for name in sorted(ALL_MUTATORS):
            print(name)
        return 0

    if args.replay:
        name, _, seed = args.replay.partition(":")
        if name not in ALL_MUTATORS:
            parser.error(f"unknown mutator {name!r}")
        problem = run_case(name, int(seed))
        print(f"{name}:{seed} -> {problem or 'ok'}")
        return 1 if problem else 0

    unknown = [n for n in args.only if n not in ALL_MUTATORS]
    if unknown:
        parser.error(f"unknown mutators: {', '.join(unknown)}")

    failures = run_campaign(args.only or sorted(ALL_MUTATORS), args.cases, args.seed)
    print(f"\n{failures} failing cases")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
