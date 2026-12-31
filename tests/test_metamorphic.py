"""The fuzzer's properties, pinned to fixed seeds so CI runs them.

`tools/fuzz.py` is the campaign runner -- long, random, run by hand or on a
schedule. This file is the part that runs on every commit: the same
mutators, a handful of seeds each, so a regression in one of the properties
fails a normal test run rather than waiting for someone to fuzz.

The last three tests are this file's own control: a mutator that raises must
be reported as a failure rather than quietly passing, and two properties are
run against a deliberately broken engine and must report the breakage.
`tests/test_metafuzz.py` does that for every property, from the catalogue in
`tools/fuzzkit/sabotage.py`; these two stay because they plant their defect
with `monkeypatch` inside the case rather than around it.
"""
import random

import pytest

pytest.importorskip("rdkit")

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tools.fuzz import run_case
from tools.fuzzkit import ALL_MUTATORS

#: Fixed, not random: a flaky test that depends on the clock is worse than
#: no test. `tools/fuzz.py --seed N` is where new ground gets covered.
SEEDS = [1, 7, 13, 1009, 65537]

CASES = [(name, seed) for name in sorted(ALL_MUTATORS) for seed in SEEDS]


@pytest.mark.parametrize("name, seed", CASES,
                         ids=[f"{n}:{s}" for n, s in CASES])
def test_mutator_case(name, seed):
    problem = run_case(name, seed)
    assert problem is None, f"{name}:{seed} -- {problem}"


def test_every_mutator_runs():
    """A mutator that stopped being registered would silently stop testing
    anything, and the parametrization above would shrink without failing."""
    assert len(ALL_MUTATORS) >= 11
    assert set(CASES) == {(n, s) for n in ALL_MUTATORS for s in SEEDS}


# --------------------------------------------------------------------------
# The fuzzer's own control
# --------------------------------------------------------------------------

def test_order_invariance_notices_a_quietly_truncated_enumeration(monkeypatch):
    """`explore` promises to refuse rather than truncate. Make it truncate
    and the order-invariance property must say so.

    Dropping the last combination makes the findings depend on the order the
    substrates arrived in -- the exact failure mode the property exists to
    catch. Run against several seeds because not every substrate set has a
    finding in its last combination; at least one must notice.
    """
    from itertools import product as real_product

    import chemtrans.discovery as discovery

    def truncated(*args, **kwargs):
        combinations = list(real_product(*args, **kwargs))
        return iter(combinations[:-1])

    monkeypatch.setattr(discovery, "_tuples", truncated)

    noticed = [seed for seed in range(40)
               if ALL_MUTATORS["explore_order_invariance"](random.Random(seed))()]
    assert noticed, "a truncating explore went unnoticed by every seed"


def test_a_raising_mutator_is_reported_as_a_failure():
    """A crash inside a check must come back as a problem string. Without
    this, an exception in a property would read as a passing case."""
    ALL_MUTATORS["_control_raises"] = lambda rng: _raise
    try:
        problem = run_case("_control_raises", 1)
    finally:
        del ALL_MUTATORS["_control_raises"]

    assert problem is not None
    assert "ZeroDivisionError" in problem


def _raise():
    return 1 / 0


def test_triage_stability_notices_a_missing_tie_break(monkeypatch):
    """`triage` breaks ties on confidence and then the deduplication key. Take
    the tie-break away and the order follows whatever order the findings
    arrived in, which the property must say.

    The planted defect is the real ranking reordered to match its input and
    then sorted by score alone: Python's sort is stable, so equal scores keep
    the input order. Several seeds, because a run whose findings all score
    differently has no tie to break.
    """
    import tools.fuzzkit.mutators as mutators
    from chemtrans import triage as real_triage

    def score_only(discoveries, **kwargs):
        ranked = {t.discovery.key: t for t in real_triage(discoveries, **kwargs)}
        in_input_order = [ranked[d.key] for d in discoveries
                          if d.key in ranked]
        in_input_order.sort(key=lambda t: t.score, reverse=True)
        return in_input_order

    monkeypatch.setattr(mutators, "triage", score_only)

    noticed = [
        seed for seed in range(40)
        if ALL_MUTATORS["triage_is_a_stable_order_over_findings"](
            random.Random(seed))()
    ]
    assert noticed, "an unstable reading order went unnoticed by every seed"
