"""Multi-molecule reverse templates in the retrosynthesis search.

A reverse template of arity 1 is handed the molecule being expanded. Above
that it needs several molecules at once, because reversing a reaction that
produced two things consumes both. `synthesize` assembles those tuples from
the frontier.

The semantics worth knowing, all pinned below:

- every tuple contains the molecule being expanded, so a step always does
  something about it;
- repetition is allowed, which is what makes a two-equivalent disconnection
  reachable from a frontier holding one copy;
- in that case only one frontier entry is consumed, because the step that
  makes one equivalent makes both -- the search plans connectivity, not
  stoichiometry;
- orderings are tried, since a reaction SMARTS matches its reactant
  templates positionally;
- arity above `MAX_REVERSE_ARITY` is skipped, as a brake on the search.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate, template
from chemtrans.chemistry import parse_molecule


def mol(smiles):
    return parse_molecule(smiles)


# --------------------------------------------------------------------------
# Building the reactant tuples
# --------------------------------------------------------------------------

def test_arity_one_is_just_the_molecule_being_expanded():
    engine = ChemTransEngine()
    current = mol("CCO")
    frontier = [current, mol("CC(=O)O")]
    assert list(engine._reverse_reactant_sets(frontier, current, 1)) == [(current,)]


def test_arity_two_always_includes_the_molecule_being_expanded():
    engine = ChemTransEngine()
    current = mol("N")
    frontier = [current, mol("CCO"), mol("CC(=O)O")]
    tuples = list(engine._reverse_reactant_sets(frontier, current, 2))
    assert tuples
    for candidate in tuples:
        assert len(candidate) == 2
        assert any(m.canonical_smiles == "N" for m in candidate)


def test_two_equivalents_of_one_molecule_are_offered():
    """The Haber case: a lone ammonia on the frontier must still be able to
    feed a disconnection that consumes two."""
    engine = ChemTransEngine()
    current = mol("N")
    tuples = list(engine._reverse_reactant_sets([current], current, 2))
    assert [tuple(m.canonical_smiles for m in c) for c in tuples] == [("N", "N")]


def test_both_orderings_of_a_mixed_pair_are_offered():
    """A reaction SMARTS matches reactant templates by position, so a pair of
    distinct molecules has to be tried each way round."""
    engine = ChemTransEngine()
    current = mol("N")
    tuples = {
        tuple(m.canonical_smiles for m in c)
        for c in engine._reverse_reactant_sets([current, mol("CCO")], current, 2)
    }
    assert ("N", "CCO") in tuples
    assert ("CCO", "N") in tuples
    assert ("N", "N") in tuples
    # Never a tuple without the molecule being expanded.
    assert ("CCO", "CCO") not in tuples


def test_duplicate_frontier_entries_do_not_duplicate_candidates():
    """The pool is by distinct molecule, so a frontier holding the same
    species twice does not multiply the work."""
    engine = ChemTransEngine()
    current = mol("N")
    one = list(engine._reverse_reactant_sets([current], current, 2))
    two = list(engine._reverse_reactant_sets([current, mol("N")], current, 2))
    assert len(one) == len(two) == 1


# --------------------------------------------------------------------------
# Consuming from the frontier
# --------------------------------------------------------------------------

def test_consuming_removes_one_entry_per_molecule():
    engine = ChemTransEngine()
    a, b = mol("CCO"), mol("CC(=O)O")
    assert [m.canonical_smiles for m in engine._without([a, b], [a])] == ["CC(=O)O"]
    assert engine._without([a, b], [a, b]) == []


def test_surplus_equivalents_consume_nothing_extra():
    """Two equivalents requested, one on the frontier: the frontier entry is
    resolved and the surplus is left implicit rather than going unresolved
    forever."""
    engine = ChemTransEngine()
    ammonia = mol("N")
    remaining = engine._without([ammonia, mol("CCO")], [ammonia, mol("N")])
    assert [m.canonical_smiles for m in remaining] == ["CCO"]


def test_consuming_a_repeated_molecule_takes_one_copy_each_time():
    engine = ChemTransEngine()
    ammonia = mol("N")
    remaining = engine._without([ammonia, mol("N"), mol("CCO")],
                                [ammonia, mol("N")])
    assert [m.canonical_smiles for m in remaining] == ["CCO"]


def test_regression_consuming_keeps_frontier_order_and_takes_the_first_match():
    """Removal matches on canonical SMILES, one occurrence per consumed
    molecule, the first matching entry in frontier order; the rest keep their
    order and identity."""
    engine = ChemTransEngine()
    first, second = mol("N"), mol("[NH3]")
    assert first.canonical_smiles == second.canonical_smiles == "N"
    frontier = [first, mol("CCO"), second, mol("CC(=O)O")]

    remaining = engine._without(frontier, [second, mol("CCO")])
    assert [m.canonical_smiles for m in remaining] == ["N", "CC(=O)O"]
    assert remaining[0] is second
    assert engine._without(frontier, []) == frontier


# --------------------------------------------------------------------------
# The arity brake
# --------------------------------------------------------------------------

def test_arity_is_cached_at_registration():
    engine = ChemTransEngine([ReactionTemplate(
        name="t",
        reaction_smarts="[C:1]=[C:2]>>[C:1][C:2]",
        reversible=True,
        reverse_smarts="[C:1][C:2].[C:3][C:4]>>[C:1]=[C:2].[C:3]=[C:4]",
    )])
    assert engine._reverse_arity["t"] == 2


def test_reverse_templates_above_the_arity_cap_are_skipped():
    """A five-reactant reverse template is not attempted: candidate tuples
    grow as pool**arity, so the search declines rather than crawling."""
    wide = "." .join(f"[C:{i}][C:{i + 10}]" for i in range(1, 6))
    products = "." .join(f"[C:{i}]=[C:{i + 10}]" for i in range(1, 6))
    engine = ChemTransEngine([ReactionTemplate(
        name="too_wide",
        reaction_smarts="[C:1]=[C:2]>>[C:1][C:2]",
        reversible=True,
        reverse_smarts=f"{wide}>>{products}",
    )])
    assert engine._reverse_arity["too_wide"] == 5
    assert engine._reverse_arity["too_wide"] > engine.MAX_REVERSE_ARITY
    assert engine.synthesize(
        starting_materials=["C=C"], target="CC", max_steps=2
    ) == []


# --------------------------------------------------------------------------
# Arity 1 is untouched
# --------------------------------------------------------------------------

def test_unimolecular_disconnections_are_unaffected():
    """The ordinary case still behaves exactly as before: one ester, one
    disconnection, both fragments resolved."""
    engine = ChemTransEngine([template("fischer_esterification")])
    routes = engine.synthesize(
        starting_materials=["CC(=O)O", "CCO"], target="CCOC(C)=O", max_steps=3
    )
    assert len(routes) == 1
    assert len(routes[0].steps) == 1
    assert [m.canonical_smiles for m in routes[0].steps[0].products] == ["CCOC(C)=O"]
