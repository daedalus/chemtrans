"""The fuzzer's properties, each against a defect planted on purpose.

`tests/test_metamorphic.py` runs the properties against the real engine,
where passing is the good outcome, and hand-rolls that control for two of
them. This file is that control for all of them: `tools/fuzzkit/sabotage.py`
breaks one thing at a time and names the properties that must report it.

An oracle that cannot fail is not an oracle, and three of these could not
fail when they were first run this way -- not because the properties were
wrong but because the cases never reached them. What that cost is written up
in `FINDINGS.md`.
"""
import pytest

pytest.importorskip("rdkit")

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tools.fuzzkit import ALL_MUTATORS
from tools.fuzzkit.sabotage import SABOTAGES
from tools.metafuzz import clean_seeds, noticing_seeds

#: One case per (sabotage, property that must catch it).
PAIRS = [(name, mutator)
         for name, sabotage in SABOTAGES.items()
         for mutator in sabotage.caught_by]


@pytest.mark.parametrize("name, mutator", PAIRS,
                         ids=[f"{n}:{m}" for n, m in PAIRS])
def test_the_property_catches_the_planted_defect(name, mutator):
    """The control first: the property must pass on the sound engine over
    the same seeds. A property that fails on both engines discriminates
    nothing, and asserting only the catch would not tell the difference.
    """
    seeds = range(SABOTAGES[name].seeds)

    unsound = clean_seeds(mutator, seeds)
    assert not unsound, (f"{mutator} fails on the sound engine: "
                         f"{unsound[0]}")

    caught = noticing_seeds(mutator, name, seeds)
    assert caught, (f"{mutator} did not notice {name} over "
                    f"{SABOTAGES[name].seeds} seeds"
                    + (f" -- {SABOTAGES[name].note}"
                       if SABOTAGES[name].note else ""))


@pytest.mark.parametrize("name", list(SABOTAGES), ids=list(SABOTAGES))
def test_a_sabotage_patches_and_puts_back(name):
    """The patch must reach something and must leave nothing behind.

    A patch that reaches nothing makes the property look like it cannot
    fail; a patch that leaks breaks every test after it, in a way that reads
    as a bug in the engine rather than in the fuzzer. Both are checked over
    the same snapshot of the modules a sabotage may touch.
    """
    import chemtrans.chemistry as chemistry
    import chemtrans.discovery as discovery
    import chemtrans.engine as engine_mod
    import tools.fuzzkit.mutators as mutators

    modules = (chemistry, discovery, engine_mod, mutators)

    def snapshot():
        return {m.__name__: dict(vars(m)) for m in modules} | {
            "synthesize": engine_mod.ChemTransEngine.synthesize,
            "predict": engine_mod.ChemTransEngine.predict,
            "identity": discovery.Discovery.identity,
        }

    before = snapshot()
    with SABOTAGES[name].plant():
        during = snapshot()
    after = snapshot()

    assert during != before, f"{name} patched nothing"
    assert after == before, f"{name} did not put everything back"


def test_every_property_is_covered_or_declared():
    """A property no sabotage attacks is a property nothing proves can
    fail. Adding one means adding the defect it catches."""
    attacked = {m for s in SABOTAGES.values() for m in s.caught_by}
    uncovered = sorted(set(ALL_MUTATORS) - attacked)
    assert uncovered == sorted(UNCOVERED), (
        f"properties with no planted defect: {uncovered}")


#: Properties no sabotage attacks, and why. Every one is a regression
#: mutator carrying its own control -- it asserts in the same check that the
#: sound input still reacts -- or `inert_substrates_yield_nothing`, which is
#: itself the control for every "explore found something" case. The defect
#: that proves a regression mutator can fail is the historical bug it was
#: written for, in the commit its docstring names.
UNCOVERED = [
    "a_defined_stereocentre_does_not_stop_a_template",
    "carbonic_acid_is_neither_a_carboxylic_acid_nor_an_alcohol",
    "carbonyl_templates_skip_acid_derivatives",
    "fumarase_takes_only_a_dicarboxylic_alkene",
    "halide_templates_skip_acyl_halides",
    "inert_substrates_yield_nothing",
    "multi_molecule_reverse_arity",
    "no2_reduction_takes_only_no2_and_a_bare_oxygen_atom",
    "no_op_templates_are_discarded",
    "ozone_templates_take_a_bare_oxygen_atom_and_nothing_else",
    "polydentate_chelate_rings_are_the_small_ones",
    "reactant_count_is_checked_before_matching",
]
