"""The Haber-Bosch process: an equilibrium, modelled by a template with no
concept of equilibrium.

    N2 + 3 H2  <->  2 NH3        dH = -92 kJ/mol, 4 mol -> 2 mol

The chemistry that matters here is entirely in the things a reaction SMARTS
cannot hold:

- It is an *equilibrium*, not a conversion. Single-pass conversion is on the
  order of 15%, and the process works industrially by recycling unreacted
  syngas, not by driving the reaction to completion.
- It is run against itself. The reaction is exothermic, so low temperature
  favours ammonia at equilibrium, but the N#N bond is about 941 kJ/mol and
  needs high temperature to break at any useful rate. Haber-Bosch is the
  compromise: ~400-500 C with an iron catalyst, accepting a worse equilibrium
  to get a usable rate.
- Four moles become two, so pressure shifts it towards ammonia, hence the
  ~200 atm.

Since this file was written, `chemtrans/thermo.py` has been added, and it
computes the equilibrium from tabulated data: dG = -32.8 kJ/mol and
K = 5.4e5 at 298 K, collapsing to K = 3e-4 at plant temperature. That is a
separate calculation a caller can run, not something the template or
`predict` consults -- the engine's own reports are unchanged, and the tests
below still hold. The last test shows the two used together.

None of temperature, pressure, catalyst, equilibrium position or rate has any
representation here. The engine applies the graph edit and reports a product,
the same way it would for a reaction that goes to completion unaided.

This reaction also exercises a bimolecular disconnection: reversing it
consumes two ammonia molecules at once. `synthesize` assembles reactant tuples
up to a reverse template's arity, so that is reachable.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate
from chemtrans.chemistry import atom_inventory, parse_molecule


N2 = "N#N"
H2 = "[H][H]"
NH3 = "N"


HABER = ReactionTemplate(
    name="haber_bosch",
    reaction_smarts="[N:1]#[N:2].[H:3][H:4].[H:5][H:6].[H:7][H:8]"
                    ">>[N:1]([H:3])([H:4])[H:5].[N:2]([H:6])([H:7])[H:8]",
    reaction_class="synthesis",
    evidence="literature",
    confidence=0.6,
    notes="Equilibrium. Iron catalyst, ~400-500 C, ~200 atm, ~15% single-pass "
          "conversion with recycle. None of that is represented.",
)

AMMONIA_DECOMPOSITION = ReactionTemplate(
    name="ammonia_decomposition",
    # The reverse direction. Ammonia's hydrogens are implicit, so they cannot
    # be mapped across; the H2 molecules are created unmapped instead.
    reaction_smarts="[NH3:1].[NH3:2]>>[N:1]#[N:2].[H][H].[H][H].[H][H]",
    reaction_class="decomposition",
    evidence="literature",
    confidence=0.6,
    notes="Same equilibrium read right to left.",
)


# --------------------------------------------------------------------------
# Representation and the forward reaction
# --------------------------------------------------------------------------

def test_dinitrogen_is_just_a_triple_bond_here():
    """N#N is the strongest bond in common chemistry at about 941 kJ/mol, and
    breaking it is the entire difficulty of the process. To the engine it is
    one bond order like any other; there are no bond energies anywhere."""
    n2 = parse_molecule(N2)
    assert n2.formula == "N2"
    assert n2.atom_count == 2
    assert n2.formal_charge == 0


def test_forward_reaction():
    """N2 + 3 H2 -> 2 NH3."""
    engine = ChemTransEngine([HABER])
    predictions = engine.predict([N2, H2, H2, H2])
    assert predictions
    products = predictions[0].products
    assert [m.formula for m in products] == ["H3N", "H3N"]
    assert all(m.canonical_smiles == "N" for m in products)


def test_forward_reaction_balances_and_conserves_charge():
    engine = ChemTransEngine([HABER])
    prediction = engine.predict([N2, H2, H2, H2])[0]
    assert prediction.validation.net_charge == 0
    assert prediction.validation.checks["charge_conserved"] is True
    assert prediction.validation.valid

    left = atom_inventory([parse_molecule(s) for s in [N2, H2, H2, H2]])
    right = atom_inventory([parse_molecule(NH3), parse_molecule(NH3)])
    assert left == right == {"N": 2, "H": 6}


def test_reverse_reaction():
    """2 NH3 -> N2 + 3 H2."""
    engine = ChemTransEngine([AMMONIA_DECOMPOSITION])
    predictions = engine.predict([NH3, NH3])
    assert predictions
    assert sorted(m.formula for m in predictions[0].products) == \
        ["H2", "H2", "H2", "N2"]


# --------------------------------------------------------------------------
# No equilibrium, no rate, no conditions
# --------------------------------------------------------------------------

def test_both_directions_are_reported_identically():
    """The forward and reverse templates each fire on their own feed and
    produce an equally valid report. Nothing in the engine distinguishes
    them: no equilibrium constant, no free energy, nothing to say which
    direction is favoured or that the answer depends on temperature and
    pressure. `chemtrans.thermo` can say all of that, but `predict` does
    not consult it.

    Confidence is a bookkeeping number the template author chose, not a
    thermodynamic quantity, so it cannot carry that information either.
    """
    forward = ChemTransEngine([HABER]).predict([N2, H2, H2, H2])[0]
    reverse = ChemTransEngine([AMMONIA_DECOMPOSITION]).predict([NH3, NH3])[0]

    assert forward.validation.valid and reverse.validation.valid
    assert forward.confidence == reverse.confidence == 0.6
    assert forward.conditions == reverse.conditions == {}


def test_products_are_reported_as_though_conversion_were_complete():
    """Single-pass conversion is roughly 15%; the process depends on
    recycling what did not react. The engine reports the products with no
    notion of extent, yield or leftover feed."""
    prediction = ChemTransEngine([HABER]).predict([N2, H2, H2, H2])[0]
    products = [m.canonical_smiles for m in prediction.products]
    assert products == ["N", "N"]
    assert N2 not in products and H2 not in products


def test_mole_change_is_visible_but_means_nothing_to_the_engine():
    """Four molecules in, two out, which is why pressure drives the process.
    The counts are right there in the result and the engine draws nothing
    from them, having no representation of pressure."""
    engine = ChemTransEngine([HABER])
    reactants = [N2, H2, H2, H2]
    prediction = engine.predict(reactants)[0]
    assert len(reactants) == 4
    assert len(prediction.products) == 2
    assert prediction.conditions == {}


def test_the_temperature_tradeoff_is_unrepresentable():
    """Low temperature favours ammonia at equilibrium; high temperature is
    needed for rate. A template cannot hold either side of that, so the
    conditions the whole process is designed around stay empty unless a
    curator supplies them by hand. (The thermodynamic half is computable
    now -- see the last test in this file -- but not from the template.)"""
    assert HABER.conditions == {}
    curated = ReactionTemplate(
        name="haber_with_curated_conditions",
        reaction_smarts=HABER.reaction_smarts,
        evidence="literature",
        confidence=0.6,
        conditions={"temperature_C": "400-500", "pressure_atm": 200,
                    "catalyst": "promoted iron"},
    )
    prediction = ChemTransEngine([curated]).predict([N2, H2, H2, H2])[0]
    # Conditions are carried through untouched, never inferred or checked.
    assert prediction.conditions == {"temperature_C": "400-500",
                                     "pressure_atm": 200,
                                     "catalyst": "promoted iron"}


# --------------------------------------------------------------------------
# Limits this reaction exposes
# --------------------------------------------------------------------------

def test_hydrogen_mapping_works_one_way_only():
    """An asymmetry worth naming. The forward template can map hydrogens
    because H2's atoms must be graph nodes. The reverse cannot, because
    ammonia's hydrogens are implicit, so it has to create H2 unmapped
    instead. The same limitation bites in one direction and not the other.
    """
    mapped_reverse = ReactionTemplate(
        name="ammonia_decomposition_mapped_hydrogens",
        reaction_smarts="[N:1]([H:3])([H:4])[H:5].[N:2]([H:6])([H:7])[H:8]"
                        ">>[N:1]#[N:2].[H:3][H:4].[H:5][H:6].[H:7][H:8]",
        evidence="hypothesis",
        confidence=0.1,
    )
    assert ChemTransEngine([mapped_reverse]).predict([NH3, NH3]) == []
    # while the forward direction, mapping H2's hydrogens, is fine
    assert ChemTransEngine([HABER]).predict([N2, H2, H2, H2])


HABER_REVERSIBLE = ReactionTemplate(
    name="haber_reversible",
    reaction_smarts=HABER.reaction_smarts,
    reversible=True,
    reverse_smarts=AMMONIA_DECOMPOSITION.reaction_smarts,  # arity 2
    evidence="literature",
    confidence=0.6,
)


def test_retrosynthesis_uses_a_bimolecular_reverse_template():
    """The disconnection consumes two ammonia molecules.

    `synthesize` assembles reactant tuples up to the reverse template's
    arity, so a reverse rule needing two molecules is reachable. The search
    starts from a single ammonia, which is enough: two equivalents are drawn
    from the one frontier entry, because the step that makes one makes both.
    """
    engine = ChemTransEngine([HABER_REVERSIBLE])
    routes = engine.synthesize(
        starting_materials=[N2, H2], target=NH3, max_steps=3
    )
    assert routes
    route = routes[0]
    assert route.complete
    assert len(route.steps) == 1

    step = route.steps[0]
    assert step.template_name == "haber_reversible"
    # Both ammonia molecules are recorded as products of the step.
    assert [m.canonical_smiles for m in step.products] == ["N", "N"]
    assert sorted(m.formula for m in step.reactants) == ["H2", "H2", "H2", "N2"]
    assert {m.canonical_smiles for m in route.starting_materials} == {N2, H2}


def test_bimolecular_disconnection_still_needs_its_starting_materials():
    """The capability does not weaken completeness: without hydrogen there
    is no route, because the frontier still has to resolve to the declared
    starting materials."""
    engine = ChemTransEngine([HABER_REVERSIBLE])
    assert engine.synthesize(
        starting_materials=[N2], target=NH3, max_steps=3
    ) == []


# --------------------------------------------------------------------------
# The two halves together
# --------------------------------------------------------------------------

def test_the_template_and_the_thermodynamics_answer_different_questions():
    """What the engine is for, and what it is not for.

    The template says ammonia is the structural consequence of the atoms
    supplied. The thermodynamics says that consequence is strongly
    favoured cold and hopeless hot, and that compressing the gas buys back
    part of what heating costs. Neither displaces the other, and the
    engine still does not consult the table.
    """
    from chemtrans import le_chatelier, reaction_thermodynamics

    prediction = ChemTransEngine([HABER]).predict([N2, H2, H2, H2])[0]
    assert [m.canonical_smiles for m in prediction.products] == ["N", "N"]
    assert prediction.conditions == {}          # still empty

    cold = reaction_thermodynamics([("N#N", 1), ("[H][H]", 3)], [("N", 2)])
    hot = reaction_thermodynamics([("N#N", 1), ("[H][H]", 3)], [("N", 2)],
                                  temperature=700.0)
    assert cold.equilibrium_constant > 1e5      # favoured, and far too slow
    assert hot.equilibrium_constant < 1e-3      # fast, and barely favoured

    shift = le_chatelier([("N#N", 1), ("[H][H]", 3)], [("N", 2)])
    assert shift["compression_shifts"] == "right"
