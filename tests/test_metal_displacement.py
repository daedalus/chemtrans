"""Single replacement, and the activity series the engine does not have.

`library.group("metal_displacement")` ships four reactions:

    Zn + Cu(II)      ->  Zn(II) + Cu
    Fe + Cu(II)      ->  Fe(II) + Cu
    Cu + 2 Ag(I)     ->  Cu(II) + 2 Ag
    2 Al + 2 Fe(III) ->  2 Al(III) + 2 Fe      (thermite)

All four are written as net ionic equations: the anion is a spectator and is
left out, so each product set carries the reactants' charge rather than
being neutral. Charge conservation still holds, which is the point -- these
are the clearest cases in the library of a balanced equation at non-zero
total charge, and the number of electrons that moved is readable straight
off it.

**What the engine does not know is which way round they go.** Nothing in
this package holds an activity series or a table of reduction potentials.
The direction is curation: a template for copper displacing zinc would be
registered, applied and validated exactly as happily as the real one, and
the test at the end of this file demonstrates that rather than claiming
otherwise. `chemtrans.thermo.cell_potential` will answer the question, but
only from potentials the caller supplies.

Thermite is here as chemistry, not as a procedure. It ignites to molten iron
at around 2500 C; the library supplies no conditions for it and this file
asserts none.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate, analyze_redox, library

ZINC, IRON, COPPER, ALUMINIUM, SILVER = "[Zn]", "[Fe]", "[Cu]", "[Al]", "[Ag]"
COPPER_II, SILVER_I, IRON_III = "[Cu+2]", "[Ag+]", "[Fe+3]"
ZINC_II, IRON_II, ALUMINIUM_III = "[Zn+2]", "[Fe+2]", "[Al+3]"


def engine_for(name: str) -> ChemTransEngine:
    return ChemTransEngine([library.template(name)])


def prediction_for(name: str, reactants: list[str]):
    predictions = engine_for(name).predict(reactants, top_k=10)
    assert predictions, f"{name} matched nothing on {reactants}"
    return predictions[0]


def products_of(name: str, reactants: list[str]) -> list[str]:
    return sorted(m.canonical_smiles
                  for m in prediction_for(name, reactants).products)


# --------------------------------------------------------------------------
# The four displacements
# --------------------------------------------------------------------------

def test_the_family_is_four_displacements():
    assert [t.name for t in library.group("metal_displacement")] == [
        "zinc_displaces_copper", "iron_displaces_copper",
        "copper_displaces_silver", "thermite"]


@pytest.mark.parametrize("name,reactants,expected", [
    ("zinc_displaces_copper", [ZINC, COPPER_II], [COPPER, ZINC_II]),
    ("iron_displaces_copper", [IRON, COPPER_II], [COPPER, IRON_II]),
    ("copper_displaces_silver", [COPPER, SILVER_I, SILVER_I],
     [SILVER, SILVER, "[Cu+2]"]),
    ("thermite", [ALUMINIUM, ALUMINIUM, IRON_III, IRON_III],
     [ALUMINIUM_III, ALUMINIUM_III, IRON, IRON]),
])
def test_each_displacement_gives_the_expected_species(name, reactants, expected):
    assert products_of(name, reactants) == sorted(expected)


@pytest.mark.parametrize("name,reactants,charge,electrons", [
    ("zinc_displaces_copper", [ZINC, COPPER_II], 2, 2),
    ("iron_displaces_copper", [IRON, COPPER_II], 2, 2),
    ("copper_displaces_silver", [COPPER, SILVER_I, SILVER_I], 2, 2),
    ("thermite", [ALUMINIUM, ALUMINIUM, IRON_III, IRON_III], 6, 6),
])
def test_each_displacement_balances_charge_and_moves_the_electrons_it_should(
        name, reactants, charge, electrons):
    """The equation is net ionic, so the total is not zero -- it is the same
    non-zero total on both sides, and `analyze_redox` counts the electrons
    from the oxidation states rather than from the charge."""
    prediction = prediction_for(name, reactants)
    assert prediction.validation.net_charge == charge
    assert prediction.validation.checks["charge_conserved"] is True
    assert prediction.validation.atom_delta == {}
    assert prediction.validation.valid

    report = analyze_redox(reactants,
                           [m.canonical_smiles for m in prediction.products])
    assert report.is_redox
    assert report.electrons == electrons


def test_iron_goes_to_two_with_copper_and_to_zero_from_three():
    """Both iron templates are curated choices about oxidation state. With
    copper(II) the product is iron(II); in thermite iron(III) is reduced all
    the way to the metal. Nothing derives either."""
    assert IRON_II in products_of("iron_displaces_copper", [IRON, COPPER_II])
    assert IRON in products_of("thermite",
                               [ALUMINIUM, ALUMINIUM, IRON_III, IRON_III])


def test_thermite_carries_its_hazard_in_conditions_and_notes():
    thermite = library.template("thermite")
    assert thermite.conditions["hazard"].startswith("molten iron")
    assert "not a procedure" in thermite.notes.lower()


# --------------------------------------------------------------------------
# What the engine cannot say
# --------------------------------------------------------------------------

def test_the_reverse_displacement_is_accepted_just_as_readily():
    """Copper does not displace zinc. The template for it registers, fires,
    balances charge and mass, and comes back valid: the activity series is
    nowhere in this package, so nothing can reject it.

    This is the control for the whole family -- the four shipped templates
    are right because a person curated them, not because the engine checked.
    """
    backwards = ChemTransEngine([ReactionTemplate(
        name="copper_displaces_zinc",
        reaction_smarts="[Cu:1].[Zn+2:2]>>[Cu+2:1].[Zn+0:2]",
        reaction_class="redox",
        evidence="hypothesis",
        confidence=0.1,
        notes="Runs the wrong way: Cu(II)/Cu sits above Zn(II)/Zn, so this "
              "is uphill by 1.10 V. Kept here as a witness, not shipped.",
    )])
    prediction = backwards.predict([COPPER, ZINC_II], top_k=1)[0]

    assert sorted(m.canonical_smiles for m in prediction.products) == \
        sorted([ZINC, "[Cu+2]"])
    assert prediction.validation.valid
    assert prediction.validation.net_charge == 2
    assert analyze_redox([COPPER, ZINC_II], [ZINC, "[Cu+2]"]).electrons == 2


def test_there_is_no_table_of_reduction_potentials_to_consult():
    """The potentials on these templates are prose in `conditions`, and
    nothing reads them. `cell_potential` restates a free energy the caller
    supplied as a voltage; it cannot look one up, and the thermochemical
    table has no entry for an aqueous metal ion."""
    from chemtrans import thermo_data
    from chemtrans.thermo import ThermoDataUnknown

    assert library.template("zinc_displaces_copper") \
        .conditions["cell_potential_V"] == "+1.10"

    with pytest.raises(ThermoDataUnknown):
        thermo_data("[Cu+2]", phase="aq")


def test_a_lattice_is_not_a_molecular_graph():
    """Thermite runs between two solids. Written as free ions with the oxide
    left out, the equation balances -- and says nothing about the solid state
    the reaction actually happens in, which is why the iron oxide's oxygens
    appear nowhere."""
    products = products_of("thermite",
                           [ALUMINIUM, ALUMINIUM, IRON_III, IRON_III])
    assert not any("O" in s for s in products)
    assert "spectator" in library.template("thermite").notes
