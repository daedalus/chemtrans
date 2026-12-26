"""Single replacement, and the activity series the engine does not have.

`library.group("metal_displacement")` ships three reactions:

    Zn + Cu(II)      ->  Zn(II) + Cu
    Fe + Cu(II)      ->  Fe(II) + Cu
    Cu + 2 Ag(I)     ->  Cu(II) + 2 Ag

Aluminothermic reduction belongs to the same chemistry and is in
`library.group("metallurgy")` as `thermite`, written with the oxide rather
than net ionic.

All three are written as net ionic equations: the anion is a spectator and is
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
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate, analyze_redox, library

ZINC, IRON, COPPER, SILVER = "[Zn]", "[Fe]", "[Cu]", "[Ag]"
COPPER_II, SILVER_I = "[Cu+2]", "[Ag+]"
ZINC_II, IRON_II = "[Zn+2]", "[Fe+2]"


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
# The three displacements
# --------------------------------------------------------------------------

def test_the_family_is_three_displacements():
    assert [t.name for t in library.group("metal_displacement")] == [
        "zinc_displaces_copper", "iron_displaces_copper",
        "copper_displaces_silver"]


@pytest.mark.parametrize("name,reactants,expected", [
    ("zinc_displaces_copper", [ZINC, COPPER_II], [COPPER, ZINC_II]),
    ("iron_displaces_copper", [IRON, COPPER_II], [COPPER, IRON_II]),
    ("copper_displaces_silver", [COPPER, SILVER_I, SILVER_I],
     [SILVER, SILVER, "[Cu+2]"]),
])
def test_each_displacement_gives_the_expected_species(name, reactants, expected):
    assert products_of(name, reactants) == sorted(expected)


@pytest.mark.parametrize("name,reactants,charge,electrons", [
    ("zinc_displaces_copper", [ZINC, COPPER_II], 2, 2),
    ("iron_displaces_copper", [IRON, COPPER_II], 2, 2),
    ("copper_displaces_silver", [COPPER, SILVER_I, SILVER_I], 2, 2),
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


def test_iron_stops_at_two_with_copper():
    """Which oxidation state the metal lands in is a curated choice. With
    copper(II) the product is iron(II); nothing derives that, and iron(III)
    is just as writable."""
    assert IRON_II in products_of("iron_displaces_copper", [IRON, COPPER_II])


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


def test_the_spectator_anion_is_nowhere_in_the_equation():
    """Silver nitrate's nitrate is on neither side: written net ionic, the
    counter-ion is simply absent, which is also why the product set carries
    charge. Nothing here says what the solution it came from contained."""
    products = products_of("copper_displaces_silver",
                           [COPPER, SILVER_I, SILVER_I])
    assert not any("N" in s or "O" in s for s in products)
    assert "N" not in library.template("copper_displaces_silver") \
        .reaction_smarts
