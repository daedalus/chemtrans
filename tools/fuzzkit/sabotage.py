"""Defects planted in the engine, and which property must notice each.

The fuzzer's properties are oracles, and an oracle that cannot fail is not
an oracle. `tests/test_metamorphic.py` already ran two of them against a
planted defect; this is that control for the rest, and the thing
`tools/metafuzz.py` runs.

A sabotage breaks one thing the properties claim to catch -- a budget that
stops bounding, a canonical form that stops being canonical, a validation
report that lies -- and names the mutators that must report it. A sabotage
no mutator notices is a gap: either nothing covers that behaviour, or what
covers it is vacuous on the cases the generator produces. Both have
happened here; `FINDINGS.md` records the numbers.

Patches go on the name the caller looks up, not the name it was defined
under: `engine.py` does `from .chemistry import validate_molecules`, so
patching `chemistry.validate_molecules` alone leaves `predict` untouched
and the sabotage silently does nothing. Each entry below patches every
binding, and `tools/metafuzz.py` checks that the sound build passes the same
seeds -- a patch that reaches nothing would otherwise read as a property
that cannot fail.

What is *not* sabotaged: the chemistry. A wrong product is not something
these properties claim to catch, and planting one would test nothing.
"""
from __future__ import annotations

import contextlib
import itertools
from collections.abc import Callable, Iterator
from contextlib import AbstractContextManager
from dataclasses import dataclass

import chemtrans.chemistry as chemistry
import chemtrans.discovery as discovery
import chemtrans.engine as engine_mod


@contextlib.contextmanager
def _patched(*targets: tuple[object, str, object]) -> Iterator[None]:
    """Set each (object, attribute, value), then put it all back.

    An attribute the module does not have is an error rather than a skip: a
    renamed binding is exactly how a sabotage stops reaching the code it
    means to break.
    """
    saved = [(obj, name, getattr(obj, name)) for obj, name, _ in targets]
    for obj, name, value in targets:
        setattr(obj, name, value)
    try:
        yield
    finally:
        for obj, name, value in saved:
            setattr(obj, name, value)


def _validation_always_valid() -> AbstractContextManager[None]:
    """`valid` forced true, whatever the checks say.

    The failing checks stay in the report, so this is the derived field
    disagreeing with what it is derived from -- the shape a broken template
    takes when it reaches a caller unannounced.
    """
    real = chemistry.validate_molecules

    def fake(*args, **kwargs):
        report = real(*args, **kwargs)
        report.valid = True
        return report

    return _patched((chemistry, "validate_molecules", fake),
                    (engine_mod, "validate_molecules", fake))


def _atom_accounting_off() -> AbstractContextManager[None]:
    """The expected atom inventory dropped, so atoms may appear unremarked.

    This is `2e9e5ad` put back: charge checked, atoms not.
    """
    real = chemistry.validate_molecules

    def fake(*args, **kwargs):
        kwargs = dict(kwargs)
        kwargs.pop("expected_atoms", None)
        return real(*args, **kwargs)

    return _patched((chemistry, "validate_molecules", fake),
                    (engine_mod, "validate_molecules", fake))


def _canonicalization_unstable() -> AbstractContextManager[None]:
    """The input SMILES kept as the canonical one.

    Every identity in the codebase is a canonical SMILES compared with `==`,
    so a form that is not a fixed point makes visited keys, deduplication
    and starting-material lookup miss matches.
    """
    real = chemistry.parse_molecule

    def fake(smiles, *args, **kwargs):
        molecule = real(smiles, *args, **kwargs)
        molecule.canonical_smiles = smiles
        return molecule

    return _patched((chemistry, "parse_molecule", fake),
                    (engine_mod, "parse_molecule", fake),
                    (discovery, "parse_molecule", fake))


def _max_nodes_ignored() -> AbstractContextManager[None]:
    """The node budget spent as if it were unlimited.

    A budget that bounds nothing shows up as a tighter budget finding more
    routes than a generous one, which is the monotonicity half of
    `budgets_bound_what_they_say`.
    """
    real = engine_mod.ChemTransEngine.synthesize

    def fake(self, starting_materials, target, max_steps=5, top_k=10,
             max_nodes=500):
        return real(self, starting_materials, target, max_steps=max_steps,
                    top_k=top_k, max_nodes=10 ** 6)

    return _patched((engine_mod.ChemTransEngine, "synthesize", fake))


def _top_k_overrun() -> AbstractContextManager[None]:
    """Three routes more than asked for, from both searches."""
    real_synthesize = engine_mod.ChemTransEngine.synthesize
    real_predict = engine_mod.ChemTransEngine.predict

    def fake_synthesize(self, starting_materials, target, max_steps=5,
                        top_k=10, max_nodes=500):
        return real_synthesize(self, starting_materials, target,
                               max_steps=max_steps, top_k=top_k + 3,
                               max_nodes=max_nodes)

    def fake_predict(self, reactants, top_k=20, failures=None):
        return real_predict(self, reactants, top_k=top_k + 3,
                            failures=failures)

    return _patched((engine_mod.ChemTransEngine, "synthesize", fake_synthesize),
                    (engine_mod.ChemTransEngine, "predict", fake_predict))


def _route_steps_reversed() -> AbstractContextManager[None]:
    """A route's steps handed back in the order they were discovered.

    `synthesize` searches backwards and reverses its steps at the end; drop
    that and every multi-step route consumes what a later step makes. One
    step is unaffected, which is why this sabotage went unnoticed while the
    generator produced no route longer than one step.
    """
    real = engine_mod.ChemTransEngine.synthesize

    def fake(self, *args, **kwargs):
        routes = real(self, *args, **kwargs)
        for route in routes:
            route.steps.reverse()
        return routes

    return _patched((engine_mod.ChemTransEngine, "synthesize", fake))


def _search_nondeterministic() -> AbstractContextManager[None]:
    """Routes reversed on every other call.

    A shuffle was the first version and it was flaky: a search with two
    routes comes back in the same order half the time, so the property
    noticed on some seeds and not others. Alternating reverse makes the
    difference certain wherever there is more than one route to order,
    which is what the property is about.
    """
    real = engine_mod.ChemTransEngine.synthesize
    calls = itertools.count()

    def fake(self, *args, **kwargs):
        routes = real(self, *args, **kwargs)
        if next(calls) % 2:
            routes.reverse()
        return routes

    return _patched((engine_mod.ChemTransEngine, "synthesize", fake))


def _explore_truncates() -> AbstractContextManager[None]:
    """The last reactant combination dropped.

    `explore` promises to refuse a bound it would exceed rather than
    truncate; truncating makes the findings depend on the order the
    substrates arrived in.
    """
    from itertools import product as real_product

    def truncated(*args, **kwargs):
        return iter(list(real_product(*args, **kwargs))[:-1])

    return _patched((discovery, "_tuples", truncated))


def _discovery_key_drops_products() -> AbstractContextManager[None]:
    """The deduplication key cut down to template and reactants.

    Two templates' worth of different products on one reactant set then
    collapse into one finding, and the triage counts stop accounting for
    what was found.
    """
    real = discovery.Discovery.identity

    def fake(self, unify_resonance: bool = False) -> tuple:
        return real(self, unify_resonance)[:2]

    return _patched((discovery.Discovery, "identity", fake))


def _triage_tie_break_dropped() -> AbstractContextManager[None]:
    """Ties broken by the order the findings arrived in.

    The real ranking, reordered to match its input and then sorted by score
    alone: Python's sort is stable, so equal scores keep the input order.
    """
    import tools.fuzzkit.mutators as mutators
    from chemtrans import triage as real_triage

    def score_only(discoveries, **kwargs):
        ranked = {t.discovery.key: t for t in real_triage(discoveries, **kwargs)}
        in_input_order = [ranked[d.key] for d in discoveries if d.key in ranked]
        in_input_order.sort(key=lambda t: t.score, reverse=True)
        return in_input_order

    return _patched((mutators, "triage", score_only))


@dataclass(frozen=True)
class Sabotage:
    """One planted defect and the properties that must report it.

    `caught_by` is every mutator that must notice -- each is asserted
    separately, so a property that stops discriminating fails on its own
    name rather than hiding behind another that still works. `seeds` is how
    many cases one of them may need: a property reports a defect only on a
    case that reaches it, and some reach it rarely.
    """
    plant: Callable[[], AbstractContextManager[None]]
    caught_by: tuple[str, ...]
    seeds: int = 40
    note: str = ""


#: Every sabotage, by name.
SABOTAGES: dict[str, Sabotage] = {
    "validation_always_valid": Sabotage(
        _validation_always_valid,
        ("mass_balance_is_checked",
         "validation_reports_agree_with_themselves"),
    ),
    "atom_accounting_off": Sabotage(
        _atom_accounting_off,
        ("mass_balance_is_checked",),
        note="explore's own filter drops the unbalanced findings instead of "
             "reporting them, so only the decoy mutator sees this",
    ),
    "canonicalization_unstable": Sabotage(
        _canonicalization_unstable,
        ("canonicalization_is_idempotent",),
    ),
    "max_nodes_ignored": Sabotage(
        _max_nodes_ignored,
        ("budgets_bound_what_they_say",),
    ),
    "top_k_overrun": Sabotage(
        _top_k_overrun,
        ("budgets_bound_what_they_say",),
    ),
    "route_steps_reversed": Sabotage(
        _route_steps_reversed,
        ("route_connectivity",),
        seeds=120,
        note="needs a route of more than one step, which the generator "
             "produces in roughly one case in fifteen",
    ),
    "search_nondeterministic": Sabotage(
        _search_nondeterministic,
        ("search_is_deterministic",),
    ),
    "explore_truncates": Sabotage(
        _explore_truncates,
        ("explore_order_invariance",),
    ),
    "discovery_key_drops_products": Sabotage(
        _discovery_key_drops_products,
        ("explore_reports_every_distinct_application",),
        note="nothing caught this until that property was written: every "
             "other one compares explore against itself, so both sides lost "
             "the products together",
    ),
    "triage_tie_break_dropped": Sabotage(
        _triage_tie_break_dropped,
        ("triage_is_a_stable_order_over_findings",),
    ),
}

__all__ = ["SABOTAGES", "Sabotage"]
