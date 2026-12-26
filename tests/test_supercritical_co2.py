"""Supercritical CO2: the fluid, and what CO2 does as a reagent in it.

    fluid       304.13 K, 73.8 bar, and density set by pressure alone
    acids       H2CO3   ROCO2H   R2NCO2H   HOCO3H
    carbonates  epoxide + CO2        2 ROH + CO2
    reduced     HCO2R   HCONR2       with H2 over ruthenium
    arene       phenoxide + CO2 -> salicylate

The two halves do not meet. `supercritical.py` knows the pressure and no
chemistry; the templates are graph edits and fire the same at 1 bar as at
200. A test below says so rather than leaving the gap to be discovered.

Densities and fugacity coefficients were checked against the Span-Wagner
reference equation of state, not asserted from memory; the tolerances here
are the errors that measurement found.
"""

import math

import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, co2_saturation_pressure, co2_state, library
from chemtrans.chemistry import parse_molecule
from chemtrans.supercritical import (
    CRITICAL_PRESSURE,
    CRITICAL_TEMPERATURE,
    MAX_PRESSURE,
    MAX_TEMPERATURE,
    TRIPLE_PRESSURE,
    TRIPLE_TEMPERATURE,
)

CO2, WATER, HYDROGEN = "O=C=O", "O", "[H][H]"
METHANOL, ETHANOL = "CO", "CCO"
HYDROGEN_PEROXIDE = "OO"
DIMETHYLAMINE, ETHYLAMINE = "CNC", "CCN"
PROPYLENE_OXIDE = "CC1CO1"
PHENOXIDE = "[O-]c1ccccc1"

#: (template, reactants, products)
CASES = [
    ("carbonic_acid_formation", [CO2, WATER], ["OC(=O)O"]),
    ("alkylcarbonic_acid_formation", [CO2, METHANOL], ["COC(=O)O"]),
    ("carbamic_acid_formation", [CO2, DIMETHYLAMINE], ["CN(C)C(=O)O"]),
    ("peroxycarbonic_acid_formation", [CO2, HYDROGEN_PEROXIDE], ["OOC(=O)O"]),
    ("epoxide_carbonation", [CO2, PROPYLENE_OXIDE], ["CC1COC(=O)O1"]),
    ("dialkyl_carbonate_formation", [CO2, METHANOL, METHANOL], ["COC(=O)OC", WATER]),
    ("co2_hydrogenation_to_formate_ester", [CO2, HYDROGEN, METHANOL], ["COC=O", WATER]),
    ("co2_hydrogenation_to_formamide", [CO2, HYDROGEN, DIMETHYLAMINE], ["CN(C)C=O", WATER]),
    ("kolbe_schmitt_carboxylation", [CO2, PHENOXIDE], ["[O-]C(=O)c1ccccc1O"]),
]


def canonical(smiles):
    return sorted(parse_molecule(s).canonical_smiles for s in smiles)


def predict(name, reactants):
    return ChemTransEngine([library.template(name)]).predict(reactants, top_k=20)


# ==========================================================================
# Every template
# ==========================================================================


@pytest.mark.parametrize("name,reactants,products", CASES, ids=[c[0] for c in CASES])
def test_every_template_gives_its_products_and_balances(name, reactants, products):
    """One outcome, every atom and charge kept."""
    out = predict(name, reactants)
    assert [sorted(m.canonical_smiles for m in p.products) for p in out] == [canonical(products)]
    assert out[0].validation.valid
    assert out[0].validation.atom_delta == {}
    assert any("hypothesis" in w for w in out[0].warnings)


def test_no_template_is_left_out_of_the_cases():
    assert [c[0] for c in CASES] == [t.name for t in library.group("supercritical_co2")]


@pytest.mark.parametrize(
    "name,accepted,refused",
    [
        # An acid and a phenol are not alcohols: both would give a mixed
        # anhydride or an aryl carbonate, which is not this reaction.
        ("alkylcarbonic_acid_formation", [CO2, ETHANOL], [CO2, "CC(=O)O"]),
        ("alkylcarbonic_acid_formation", [CO2, ETHANOL], [CO2, "Oc1ccccc1"]),
        # An amide nitrogen does not take CO2, and is the scope decoy
        # `carbamic_acid_any_nh`; a hydrazine's would be attacked at either
        # nitrogen. A tertiary amine has no N-H to lose.
        ("carbamic_acid_formation", [CO2, ETHYLAMINE], [CO2, "CC(=O)NC"]),
        ("carbamic_acid_formation", [CO2, ETHYLAMINE], [CO2, "CNN"]),
        ("carbamic_acid_formation", [CO2, ETHYLAMINE], [CO2, "CN(C)C"]),
        # Three-membered only: an oxetane gives a six-ring carbonate by a
        # route this does not write.
        ("epoxide_carbonation", [CO2, PROPYLENE_OXIDE], [CO2, "C1COC1"]),
        # Kolbe-Schmitt is run on the salt. Phenol itself does not fire,
        # which is the template saying the phenoxide is the nucleophile.
        ("kolbe_schmitt_carboxylation", [CO2, PHENOXIDE], [CO2, "Oc1ccccc1"]),
    ],
    ids=lambda x: x if isinstance(x, str) else "+".join(x),
)
def test_a_near_miss_substrate_is_refused(name, accepted, refused):
    """Control first. These are restrictions a curator wrote, not selectivity
    the engine derived."""
    assert predict(name, accepted)
    assert predict(name, refused) == []


@pytest.mark.parametrize(
    "name,product,shelf",
    [
        ("carbonic_acid_formation", "OC(=O)O", [CO2, WATER]),
        ("alkylcarbonic_acid_formation", "COC(=O)O", [CO2, METHANOL]),
        ("carbamic_acid_formation", "CN(C)C(=O)O", [CO2, DIMETHYLAMINE]),
    ],
    ids=lambda x: x if isinstance(x, str) else "+".join(x),
)
def test_the_three_equilibria_disconnect_back_to_co2(name, product, shelf):
    """Each of the three additions reverts when the pressure is let down, so
    each carries a reverse that takes one molecule and `synthesize` can use
    it. What neither direction says is where the equilibrium lies."""
    template = library.template(name)
    assert template.reversible and template.reverse_smarts
    engine = ChemTransEngine([template])
    assert engine._reverse_arity[name] == 1
    assert engine._reverse_arity[name] <= engine.MAX_REVERSE_ARITY

    [route] = engine.synthesize(shelf, product, max_steps=1)
    assert route.complete
    assert [s.template_name for s in route.steps] == [name]
    assert canonical(m.canonical_smiles for m in route.starting_materials) == canonical(shelf)


def test_the_peracid_hands_the_alkene_to_the_organic_set():
    """CO2 and H2O2 make peroxycarbonic acid, and `epoxidation` -- written
    for performic acid and matching any peracid -- takes it from there. Two
    templates, not one, because the oxidant is a species and not a step."""
    [made] = predict("peroxycarbonic_acid_formation", [CO2, HYDROGEN_PEROXIDE])
    [peracid] = [m.canonical_smiles for m in made.products]

    engine = ChemTransEngine([library.template("epoxidation")])
    [epoxidation] = engine.predict(["C=C", peracid], top_k=5)
    assert sorted(m.canonical_smiles for m in epoxidation.products) == canonical(
        ["C1CO1", "OC(=O)O"]
    )
    assert epoxidation.validation.valid


# ==========================================================================
# The fluid
# ==========================================================================


def test_the_critical_point_is_where_the_phases_stop_differing():
    """Below it, pressure crosses a boiling line; at or above it there is
    none to cross."""
    assert co2_saturation_pressure(CRITICAL_TEMPERATURE) == pytest.approx(CRITICAL_PRESSURE)
    assert co2_saturation_pressure(TRIPLE_TEMPERATURE) == pytest.approx(TRIPLE_PRESSURE, rel=1e-3)
    # 298.15 K: 64.3 bar, the figure a cylinder of liquid CO2 sits at.
    assert co2_saturation_pressure(298.15) == pytest.approx(64.3, abs=0.2)

    with pytest.raises(ValueError, match="coexist only"):
        co2_saturation_pressure(CRITICAL_TEMPERATURE + 1)
    with pytest.raises(ValueError, match="coexist only"):
        co2_saturation_pressure(TRIPLE_TEMPERATURE - 1)


@pytest.mark.parametrize(
    "temperature,pressure,phase",
    [
        (250, 10, "gas"),
        (250, 50, "liquid"),
        (320, 50, "gas"),
        (320, 100, "supercritical"),
        (CRITICAL_TEMPERATURE, CRITICAL_PRESSURE, "supercritical"),
    ],
)
def test_the_phase_is_read_off_the_two_lines(temperature, pressure, phase):
    assert co2_state(temperature, pressure).phase == phase


def test_density_against_the_reference_equation():
    """Span-Wagner at 313.15 K gives 277 kg/m3 at 80 bar and 840 at 200: the
    span that makes the fluid a tunable solvent, from gas-like to nearly
    liquid on pressure alone. The tolerance is this equation's measured
    error, 16% in the flagged band near the critical point and 10% away."""
    near = co2_state(313.15, 80)
    assert near.density == pytest.approx(277, rel=0.16)
    assert near.warnings and "critical" in near.warnings[0]

    far = co2_state(313.15, 200)
    assert far.density == pytest.approx(840, rel=0.10)
    assert far.warnings == []

    densities = [co2_state(313.15, p).density for p in (74, 80, 100, 150, 200, 300)]
    assert densities == sorted(densities)


def test_fugacity_falls_away_from_the_ideal_gas_and_returns_to_it():
    """At 200 bar and 313 K the fugacity is about a third of the pressure,
    which is why a pressure recorded on a template is not an activity. At one
    bar the fluid is ideal to within a per cent."""
    dense = co2_state(313.15, 200)
    assert dense.fugacity_bar == pytest.approx(dense.fugacity_coefficient * 200)
    assert 0.33 < dense.fugacity_coefficient < 0.37

    thin = co2_state(313.15, 1)
    assert thin.fugacity_coefficient == pytest.approx(1.0, abs=0.01)
    assert thin.compressibility == pytest.approx(1.0, abs=0.01)


def test_the_concentration_matches_the_density_it_came_from():
    state = co2_state(320, 150)
    assert state.concentration == pytest.approx(state.density / 44.0098, rel=1e-9)
    assert state.to_dict()["phase"] == "supercritical"
    assert state.limitations


@pytest.mark.parametrize(
    "arguments,message",
    [
        ((TRIPLE_TEMPERATURE - 1, 10), "triple"),
        ((MAX_TEMPERATURE + 1, 10), "triple"),
        ((300, 0), "Pressure"),
        ((300, MAX_PRESSURE + 1), "Pressure"),
        ((300, math.nan), "Pressure"),
        ((220, 500), "solid"),
    ],
)
def test_what_is_refused_rather_than_extrapolated(arguments, message):
    """A solid, a temperature below the triple point, and anything past the
    range the errors above were measured over."""
    with pytest.raises(ValueError, match=message):
        co2_state(*arguments)


# ==========================================================================
# What the two halves cannot say
# ==========================================================================


def test_no_template_knows_the_pressure():
    """The fluid is the point of this family and no template represents it.
    Every one of them is a graph edit that fires the same whether CO2 is a
    gas at one bar or supercritical at two hundred, and nothing in a
    prediction says which. The conditions a few of them carry are a
    curator's citation, as everywhere else in the library."""
    for name, reactants, _ in CASES:
        [prediction] = predict(name, reactants)
        # The notes say in prose what the fluid is for; the match does not
        # read any of it, and a prediction carries the conditions verbatim.
        assert prediction.conditions == library.template(name).conditions

    # The one pressure in the family is Kolbe-Schmitt's, and it is a figure
    # from the process rather than anything the template reads.
    pressures = {
        name: library.template(name).conditions.get("pressure_bar") for name, _, _ in CASES
    }
    assert {k: v for k, v in pressures.items() if v} == {
        "kolbe_schmitt_carboxylation": "~100"
    }
    assert co2_state(398.15, 100).phase == "supercritical"


def test_the_fluid_knows_no_chemistry():
    """`co2_state` is pure CO2 and says nothing about what dissolves in it.
    Adding methanol as a cosolvent -- which the carbonate and formate ester
    templates both require -- moves the critical point, and by how much is
    not represented: the state returned is still the pure fluid's."""
    with_cosolvent = co2_state(313.15, 200)
    assert with_cosolvent.density == co2_state(313.15, 200).density
    assert any("cosolvent" in limit for limit in with_cosolvent.limitations)
