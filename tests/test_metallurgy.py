"""Metallurgy: ore to metal, by fire, by solution and by carbonyl.

    roast       2 ZnS + 3 O2 -> 2 ZnO + 2 SO2
    smelt       ZnO + C -> Zn + CO          Fe2O3 + 3 CO -> 2 Fe + 3 CO2
    displace    Fe2O3 + 2 Al -> Al2O3 + 2 Fe          Cu2+ + Fe -> Cu + Fe2+
    refine      Ni + 4 CO <-> Ni(CO)4

What this family adds over the rest of the suite is the released metal atom.
RDKit gives lead and aluminium implicit hydrogens and leaves iron, zinc and
copper alone, so a template that forgets `[H0:]` is right for some metals
and makes a hydride of others. That is `lead_smelting_implicit_hydrogen` in
`library.DECOYS`, caught in `tests/test_decoys.py`.

What is not here. The solid: a lattice has no SMILES, so an oxide is one
covalent formula unit and a metal is one atom. Alloys, phases and heat
treatment are therefore out of reach. Nor does any template know whether its
reductant is strong enough; the thermodynamics section below asks that of
`chemtrans.thermo`, which the engine does not consult.
"""

import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library, reaction_thermodynamics
from chemtrans.chemistry import parse_molecule
from chemtrans.oxidation import analyze_redox

CARBON = "[C]"
CO = "[C-]#[O+]"
CO2 = "O=C=O"
O2 = "O=O"
SO2 = "O=S=O"
HEMATITE = "O=[Fe]O[Fe]=O"
ALUMINA = "O=[Al]O[Al]=O"
SILICATE = "O=[Si]([O-])[O-]"
AURATE = "N#C[Au-]C#N"
ZINCATE = "N#C[Zn-2](C#N)(C#N)C#N"
NICKEL_CARBONYL = "[O+]#[C-]->[Ni](<-[C-]#[O+])(<-[C-]#[O+])<-[C-]#[O+]"

#: (template, reactants, products, oxidized, reduced, electrons)
CASES = [
    ("sulfide_roasting", ["S=[Zn]"] * 2 + [O2] * 3, ["O=[Zn]"] * 2 + [SO2] * 2, ["S"], ["O"], 12),
    ("sulfide_roasting", ["S=[Pb]"] * 2 + [O2] * 3, ["O=[Pb]"] * 2 + [SO2] * 2, ["S"], ["O"], 12),
    ("limestone_calcination", ["[Ca+2]", "[O-]C(=O)[O-]"], ["O=[Ca]", CO2], [], [], None),
    ("slag_formation", ["O=[Ca]", "O=[Si]=O"], ["[Ca+2]", SILICATE], [], [], None),
    ("boudouard", [CO2, CARBON], [CO] * 2, ["C"], ["C"], 2),
    ("iron_ore_reduction", [HEMATITE] + [CO] * 3, ["[Fe]"] * 2 + [CO2] * 3, ["C"], ["Fe"], 6),
    ("carbothermic_reduction", ["O=[Zn]", CARBON], ["[Zn]", CO], ["C"], ["Zn"], 2),
    ("carbothermic_reduction", ["O=[Pb]", CARBON], ["[Pb]", CO], ["C"], ["Pb"], 2),
    ("oxide_reduction_by_co", ["O=[Zn]", CO], ["[Zn]", CO2], ["C"], ["Zn"], 2),
    ("oxide_reduction_by_co", ["O=[Pb]", CO], ["[Pb]", CO2], ["C"], ["Pb"], 2),
    ("matte_converting", ["[Cu]S[Cu]", O2], ["[Cu]"] * 2 + [SO2], ["S"], ["Cu", "O"], 6),
    ("thermite", [HEMATITE] + ["[Al]"] * 2, ["[Fe]"] * 2 + [ALUMINA], ["Al"], ["Fe"], 6),
    ("hall_heroult", [ALUMINA] * 2 + [CARBON] * 3, ["[Al]"] * 4 + [CO2] * 3, ["C"], ["Al"], 12),
    (
        "kroll_reduction",
        ["Cl[Ti](Cl)(Cl)Cl"] + ["[Mg]"] * 2,
        ["[Ti]"] + ["Cl[Mg]Cl"] * 2,
        ["Mg"],
        ["Ti"],
        4,
    ),
    ("copper_cementation", ["[Cu+2]", "[Fe]"], ["[Cu]", "[Fe+2]"], ["Fe"], ["Cu"], 2),
    (
        "gold_zinc_precipitation",
        [AURATE] * 2 + ["[Zn]"],
        ["[Au]"] * 2 + [ZINCATE],
        ["Zn"],
        ["Au"],
        2,
    ),
    ("mond_carbonylation", ["[Ni]"] + [CO] * 4, [NICKEL_CARBONYL], [], [], None),
    ("mond_decomposition", [NICKEL_CARBONYL], ["[Ni]"] + [CO] * 4, [], [], None),
]
IDS = [f"{case[0]}:{case[1][0]}" for case in CASES]


def canonical(smiles):
    return sorted(parse_molecule(s).canonical_smiles for s in smiles)


def predict(template_name, reactants):
    engine = ChemTransEngine([library.template(template_name)])
    return engine.predict(reactants)


# --------------------------------------------------------------------------
# Every template, on every metal it names
# --------------------------------------------------------------------------


@pytest.mark.parametrize("name,reactants,products,oxidized,reduced,electrons", CASES, ids=IDS)
def test_every_template_gives_its_products_and_balances(
    name, reactants, products, oxidized, reduced, electrons
):
    """The metal comes out as a bare atom, nothing is created or lost, and
    the redox centres are the ones the textbook names."""
    predictions = predict(name, reactants)
    assert len(predictions) == 1
    prediction = predictions[0]

    assert canonical(m.canonical_smiles for m in prediction.products) == canonical(products)
    assert prediction.validation.valid
    assert prediction.validation.atom_delta == {}
    assert any("hypothesis" in w for w in prediction.warnings)

    redox = analyze_redox(reactants, products)
    assert (redox.oxidized, redox.reduced, redox.electrons) == (oxidized, reduced, electrons)


def test_no_template_is_left_out_of_the_cases():
    assert {case[0] for case in CASES} == {t.name for t in library.group("metallurgy")}


# --------------------------------------------------------------------------
# What the templates refuse
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    "name,partner",
    [
        ("boudouard", CO2),
        ("carbothermic_reduction", "O=[Zn]"),
    ],
)
def test_carbon_is_not_methane(name, partner):
    """Control first: carbon fires. A bare C in SMARTS would match methane
    too, and methane would then lose its hydrogens with only a warning."""
    assert predict(name, [partner, CARBON])
    assert predict(name, [partner, "C"]) == []


def test_cementation_needs_the_ion_and_the_metal():
    """Copper metal with iron(II) is the reverse, and does not match. That is
    how the SMARTS is written, not a potential the engine looked up."""
    assert predict("copper_cementation", ["[Cu+2]", "[Fe]"])
    assert predict("copper_cementation", ["[Cu]", "[Fe+2]"]) == []


# --------------------------------------------------------------------------
# Sequences
# --------------------------------------------------------------------------


def test_roast_then_reduce():
    """Sphalerite to zinc: the roast's oxide is what the smelter takes."""
    roasted = predict("sulfide_roasting", ["S=[Zn]"] * 2 + [O2] * 3)[0]
    oxide = next(m.canonical_smiles for m in roasted.products if "Zn" in m.formula)
    smelted = predict("carbothermic_reduction", [oxide, CARBON])[0]
    assert "[Zn]" in {m.canonical_smiles for m in smelted.products}


def test_the_mond_process_is_found_backwards():
    """The one reversible template: nickel carbonyl disconnects to nickel and
    carbon monoxide."""
    engine = ChemTransEngine([library.template("mond_carbonylation")])
    routes = engine.synthesize(["[Ni]", CO], NICKEL_CARBONYL, max_steps=1)
    assert len(routes) == 1
    assert routes[0].complete
    assert [s.template_name for s in routes[0].steps] == ["mond_carbonylation"]


# --------------------------------------------------------------------------
# Is the reductant strong enough? A question for thermo, not the engine
# --------------------------------------------------------------------------


def carbon_reduction(oxide, metal, temperature):
    """M2O3 + 3 C -> 2 M + 3 CO."""
    return reaction_thermodynamics(
        [(oxide, 1, "s"), (CARBON, 3, "s")],
        [(metal, 2, "s"), (CO, 3, "g")],
        temperature=temperature,
    )


def test_carbon_reduces_iron_oxide_at_furnace_heat_but_not_alumina():
    """The Ellingham argument. Iron(III) oxide crosses over near 900 K and
    alumina near 2300 K, so at 1500 K one is smelted with coke and the other
    is not. Both are far extrapolations of 298 K data, and the report says so.
    """
    assert not carbon_reduction(HEMATITE, "[Fe]", 800.0).spontaneous
    assert carbon_reduction(HEMATITE, "[Fe]", 1000.0).spontaneous

    alumina = carbon_reduction(ALUMINA, "[Al]", 1500.0)
    assert not alumina.spontaneous
    assert any("temperature-independent" in w for w in alumina.warnings)
    assert carbon_reduction(ALUMINA, "[Al]", 2400.0).spontaneous


def test_thermite_enthalpy():
    """-851.5 kJ/mol, the difference of the two oxides' enthalpies."""
    report = reaction_thermodynamics(
        [(HEMATITE, 1, "s"), ("[Al]", 2, "s")], [(ALUMINA, 1, "s"), ("[Fe]", 2, "s")]
    )
    assert report.delta_h == pytest.approx(-851.5, abs=0.1)
    assert report.spontaneous
