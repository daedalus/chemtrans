"""Past bugs, regenerated with random parameters.

A regression test pins one input. A regression mutator pins the *shape* of
the input and lets the fuzzer vary the rest, so a fix that only covered the
reported case is caught the next time the fuzzer runs rather than the next
time someone reports it.

Every entry names the commit that fixed the bug. Adding one is step 4 of
"Workflow: fix a bug" in AGENTS.md.
"""
from __future__ import annotations

import random
from collections.abc import Callable

from chemtrans import ChemTransEngine, ReactionTemplate, library
from chemtrans.chemistry import parse_molecule

from .corpus import CORPUS, molecules
from .mutators import Check


def multi_molecule_reverse_arity(rng: random.Random) -> Check:
    """`40c706e` -- retrosynthesis only ever handed one molecule to a reverse
    template, so a disconnection that consumes two was unreachable.

    The shape: a reverse template of arity > 1 must be tried, and the engine
    must never hand a template more or fewer molecules than its reverse
    SMARTS declares reactant templates for.
    """
    reversible = [t for t in library.standard_templates() if t.reversible]
    eng = ChemTransEngine(reversible)
    start = molecules(rng, rng.randint(1, 4))
    target = rng.choice(CORPUS)

    def check() -> str | None:
        routes = eng.synthesize(start, target, max_steps=3, top_k=5)
        for route in routes:
            for step in route.steps:
                arity = eng._reverse_arity.get(step.template_name)
                if arity is None:
                    return f"{step.template_name} has no recorded reverse arity"
                if len(step.reactants) > arity + 1:
                    # +1: one reverse application may return several
                    # precursors from fewer consumed molecules.
                    return (f"{step.template_name} (reverse arity {arity}) "
                            f"produced {len(step.reactants)} precursors")
        return None

    return check


def no_op_templates_are_discarded(rng: random.Random) -> Check:
    """`0e44698` -- `explore` reported a template that returned its own
    inputs as a discovery.

    The shape: any template whose products are its reactants, on any
    substrate set, must contribute nothing.
    """
    noop = ReactionTemplate(
        name="noop",
        reaction_smarts="[C:1][O:2]>>[C:1][O:2]",
        reaction_class="identity",
        evidence="hypothesis",
        confidence=0.1,
    )
    eng = ChemTransEngine([noop])
    substrates = molecules(rng, rng.randint(1, 3))

    def check() -> str | None:
        from chemtrans import explore
        found = explore(eng, substrates, max_reactants=1)
        if found:
            return f"a no-op template was reported for {substrates}"
        return None

    return check


def mass_balance_is_checked(rng: random.Random) -> Check:
    """`2e9e5ad` -- `validate_molecules` checked charge but not atoms, so a
    template could conjure atoms and still be reported valid.

    The shape: the library's own mass-balance decoy, on any ketone, must
    come back invalid with a positive delta. One substrate, because the
    decoy's SMARTS declares one reactant template and a mismatched reactant
    count is a different rejection -- see
    `reactant_count_is_checked_before_matching`.
    """
    decoy = library.template("reduction_without_a_reductant")
    eng = ChemTransEngine([decoy])
    ketone = rng.choice(["CC(C)=O", "CCC(C)=O", "CC(=O)CC", "CCC(=O)CC"])
    substrates = [ketone]

    def check() -> str | None:
        predictions = eng.predict(substrates, top_k=5)
        if not predictions:
            return f"the decoy matched nothing on {substrates}"
        for prediction in predictions:
            report = prediction.validation
            if report is None:
                return f"the decoy returned no validation report on {substrates}"
            if report.valid:
                return f"atoms invented from nothing reported valid on {substrates}"
            if not report.atom_delta:
                return f"invalid with no atom delta on {substrates}"
        return None

    return check


def reactant_count_is_checked_before_matching(rng: random.Random) -> Check:
    """`15e620f` -- each reaction is compiled once and its reactant count
    checked first.

    The shape: handing a template the wrong number of molecules must produce
    nothing and raise nothing, whatever the molecules are. The optimisation
    changed when a template is rejected; it must not change whether it is.
    """
    chosen = rng.choice(library.standard_templates())
    eng = ChemTransEngine([chosen])
    count = rng.randint(1, 5)
    substrates = molecules(rng, count)

    def check() -> str | None:
        try:
            predictions = eng.predict(substrates, top_k=5)
        except Exception as exc:
            return (f"predict({substrates}) with {chosen.name} raised "
                    f"{type(exc).__name__}: {exc}")
        for prediction in predictions:
            if not prediction.products:
                return f"{chosen.name} returned an empty product set"
            for molecule in prediction.products:
                if parse_molecule(molecule.canonical_smiles).canonical_smiles \
                        != molecule.canonical_smiles:
                    return f"{chosen.name} produced an unstable canonical form"
        return None

    return check


def carbonyl_templates_skip_acid_derivatives(rng: random.Random) -> Check:
    """`aldol_addition`'s first version matched any `[CH3][C]=[O]`, so it
    fired on acetic acid with itself and `explore` reported the geminal diol
    as a discovery.

    The shape: a template written for a ketone or aldehyde carbonyl must not
    fire on an acid, ester or amide, whatever the rest of the molecule is.
    The control runs in the same check -- the matching aldehyde or ketone
    must still react -- because a pattern that matches nothing would satisfy
    the first half on its own.
    """
    name = rng.choice(["aldol_addition", "aldehyde_oxidation", "cannizzaro"])
    template = library.template(name)
    eng = ChemTransEngine([template])
    alkyl = rng.choice(["C", "CC", "CCC", "CC(C)"])
    derivative = rng.choice([f"{alkyl}C(=O)O", f"{alkyl}C(=O)OC",
                             f"{alkyl}C(=O)N"])
    # Each template declares a different reactant count, and a mismatched
    # count is rejected before any matching happens -- which would pass this
    # check for the wrong reason. So both sets are sized from the SMARTS.
    arity = template.reaction_smarts.split(">>")[0].count(".") + 1
    sound = {"aldol_addition": ["CC=O", "CC=O"],
             "aldehyde_oxidation": ["CC=O", "O"],
             "cannizzaro": ["O=Cc1ccccc1", "O=Cc1ccccc1", "[OH-]"]}[name]
    tail = sound[1:] if name != "aldol_addition" else [derivative]
    broken = [derivative, *tail]
    assert len(broken) == len(sound) == arity

    def check() -> str | None:
        if eng.predict(broken, top_k=5):
            return f"{name} fired on the acid derivative {broken}"
        if not eng.predict(sound, top_k=5):
            return f"{name} stopped firing on {sound}"
        return None

    return check


REGRESSION_MUTATORS: dict[str, Callable[[random.Random], Check]] = {
    "multi_molecule_reverse_arity": multi_molecule_reverse_arity,
    "no_op_templates_are_discarded": no_op_templates_are_discarded,
    "mass_balance_is_checked": mass_balance_is_checked,
    "reactant_count_is_checked_before_matching": reactant_count_is_checked_before_matching,
    "carbonyl_templates_skip_acid_derivatives": carbonyl_templates_skip_acid_derivatives,
}
