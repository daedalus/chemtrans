"""Rare earths: ore to separated metal, and the +2 and +4 reagents.

    ore         LnFCO3 -> LnOF + CO2          Ln3+ + 3 OH- -> Ln(OH)3
    separate    Ce(III) -> CeO2               Eu(III) -> Eu(II)       extraction
    metal       oxalate -> Ln2O3 -> LnF3 -> Ln
    reagents    SmI2, Ce(IV), and CeCl3 beside borohydride

What this family adds is chemistry that depends on which element it is. The
exceptions to +3 (cerium up, samarium, europium and ytterbium down) are lists
in the SMARTS, and the tests below check the lists, not a reason for them.

What is not here. Selectivity between neighbours, which is the hard part of
the industry, has no representation: extraction takes every element alike.
Nor do f electrons, so nothing about magnets or phosphors; nor the thorium
that comes with monazite.
"""

import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, analyze_chelation, library
from chemtrans.chemistry import parse_molecule
from chemtrans.oxidation import analyze_redox, oxidation_states

RARE_EARTHS = [
    "Sc",
    "Y",
    "La",
    "Ce",
    "Pr",
    "Nd",
    "Sm",
    "Eu",
    "Gd",
    "Tb",
    "Dy",
    "Ho",
    "Er",
    "Tm",
    "Yb",
    "Lu",
]

WATER, H2, O2, HF, PROTON = "O", "[H][H]", "O=O", "F", "[H+]"
CO, CO2 = "[C-]#[O+]", "O=C=O"
HYDROXIDE, FLUORIDE, CARBONATE = "[OH-]", "[F-]", "[O-]C(=O)[O-]"
OXALATE = "[O-]C(=O)C(=O)[O-]"
EXTRACTANT = "CCCCC(CC)COP(=O)(O)OCC(CC)CCCC"  # D2EHPA
EDTA = "[O-]C(=O)CN(CC(=O)[O-])CCN(CC(=O)[O-])CC(=O)[O-]"
SMI2 = "I[Sm]I"


def ion(m, charge=3):
    return f"[{m}+{charge}]"


def oxide(m):
    return f"O=[{m}]O[{m}]=O"


def hydroxide(m):
    return f"O[{m}](O)O"


def fluoride(m):
    return f"F[{m}](F)F"


def extracted(m):
    arm = "OP(=O)(OCC(CC)CCCC)OCC(CC)CCCC"
    return f"[{m}]({arm})({arm}){arm}"


def chelate(m):
    return f"[{m}-]12345OC(=O)CN->1(CC(=O)O2)CCN->3(CC(=O)O4)CC(=O)O5"


#: (template, reactants, products, oxidized, reduced, electrons)
CASES = [
    ("bastnasite_roasting", [ion("Ce"), FLUORIDE, CARBONATE], ["O=[Ce]F", CO2], [], [], None),
    (
        "rare_earth_hydroxide_precipitation",
        [ion("Nd")] + [HYDROXIDE] * 3,
        [hydroxide("Nd")],
        [],
        [],
        None,
    ),
    (
        "cerium_air_oxidation",
        [hydroxide("Ce")] * 4 + [O2],
        ["O=[Ce]=O"] * 4 + [WATER] * 6,
        ["Ce"],
        ["O"],
        4,
    ),
    (
        "europium_zinc_reduction",
        [ion("Eu")] * 2 + ["[Zn]"],
        [ion("Eu", 2)] * 2 + ["[Zn+2]"],
        ["Zn"],
        ["Eu"],
        2,
    ),
    (
        "rare_earth_solvent_extraction",
        [ion("Nd")] + [EXTRACTANT] * 3,
        [extracted("Nd")] + [PROTON] * 3,
        [],
        [],
        None,
    ),
    (
        "rare_earth_oxalate_calcination",
        [ion("Nd")] * 2 + [OXALATE] * 3,
        [oxide("Nd")] + [CO] * 3 + [CO2] * 3,
        ["C"],
        ["C"],
        3,
    ),
    (
        "rare_earth_oxide_fluorination",
        [oxide("Nd")] + [HF] * 6,
        [fluoride("Nd")] * 2 + [WATER] * 3,
        [],
        [],
        None,
    ),
    (
        "calciothermic_reduction",
        [fluoride("Nd")] * 2 + ["[Ca]"] * 3,
        ["[Nd]"] * 2 + ["F[Ca]F"] * 3,
        ["Ca"],
        ["Nd"],
        6,
    ),
    (
        "lanthanothermic_reduction",
        [oxide("Sm")] + ["[La]"] * 2,
        ["[Sm]"] * 2 + [oxide("La")],
        ["La"],
        ["Sm"],
        6,
    ),
    (
        "rare_earth_metal_hydrolysis",
        ["[La]"] * 2 + [WATER] * 6,
        [hydroxide("La")] * 2 + [H2] * 3,
        ["La"],
        ["H"],
        6,
    ),
    ("rare_earth_edta_complexation", [ion("Gd"), EDTA], [chelate("Gd")], [], [], None),
    ("samarium_diiodide_formation", ["[Sm]", "ICCI"], [SMI2, "C=C"], ["Sm"], ["C"], 2),
    (
        "samarium_pinacol_coupling",
        ["CC(C)=O"] * 2 + [SMI2] * 2 + [WATER] * 2,
        ["CC(C)(O)C(C)(C)O"] + ["O[Sm](I)I"] * 2,
        ["Sm"],
        ["C"],
        2,
    ),
    (
        "cerimetric_iron_oxidation",
        [ion("Ce", 4), "[Fe+2]"],
        [ion("Ce"), "[Fe+3]"],
        ["Fe"],
        ["Ce"],
        1,
    ),
    (
        "ceric_hydroquinone_oxidation",
        ["Oc1ccc(O)cc1"] + [ion("Ce", 4)] * 2,
        ["O=C1C=CC(=O)C=C1"] + [ion("Ce")] * 2 + [PROTON] * 2,
        ["C"],
        ["Ce"],
        2,
    ),
    (
        "luche_reduction",
        ["O=C1C=CCCC1", "[BH4-]", WATER],
        ["OC1C=CCCC1", "[BH3-]O"],
        ["H"],
        ["C"],
        2,
    ),
]


def canonical(smiles):
    return sorted(parse_molecule(s).canonical_smiles for s in smiles)


def predict(name, reactants):
    return ChemTransEngine([library.template(name)]).predict(reactants, top_k=20)


def products_of(name, reactants):
    return [sorted(m.canonical_smiles for m in p.products) for p in predict(name, reactants)]


def elements_accepted(name, reactants_for):
    return [m for m in RARE_EARTHS if predict(name, reactants_for(m))]


# ==========================================================================
# Every template
# ==========================================================================


@pytest.mark.parametrize(
    "name,reactants,products,oxidized,reduced,electrons", CASES, ids=[c[0] for c in CASES]
)
def test_every_template_gives_its_products_and_balances(
    name, reactants, products, oxidized, reduced, electrons
):
    """One outcome, every atom and charge kept, and the redox centres the
    textbook names."""
    out = predict(name, reactants)
    assert products_of(name, reactants) == [canonical(products)]
    assert out[0].validation.valid
    assert out[0].validation.atom_delta == {}
    assert any("hypothesis" in w for w in out[0].warnings)

    redox = analyze_redox(reactants, products)
    assert (redox.oxidized, redox.reduced, redox.electrons) == (oxidized, reduced, electrons)


def test_no_template_is_left_out_of_the_cases():
    assert [c[0] for c in CASES] == [t.name for t in library.group("rare_earths")]


# ==========================================================================
# Which elements each template takes
# ==========================================================================


@pytest.mark.parametrize(
    "name,reactants_for,left_out",
    [
        # Controls: nothing left out, so the exclusions further down come
        # from the templates and not from how an element is written.
        ("bastnasite_roasting", lambda m: [ion(m), FLUORIDE, CARBONATE], ""),
        ("rare_earth_hydroxide_precipitation", lambda m: [ion(m)] + [HYDROXIDE] * 3, ""),
        ("rare_earth_oxide_fluorination", lambda m: [oxide(m)] + [HF] * 6, ""),
        ("rare_earth_solvent_extraction", lambda m: [ion(m)] + [EXTRACTANT] * 3, ""),
        ("rare_earth_edta_complexation", lambda m: [ion(m), EDTA], ""),
        # CeO2, Pr6O11 and Tb4O7 form instead of M2O3.
        ("rare_earth_oxalate_calcination", lambda m: [ion(m)] * 2 + [OXALATE] * 3, "Ce Pr Tb"),
        # Calcium stops at the difluoride, or the metal boils off.
        ("calciothermic_reduction", lambda m: [fluoride(m)] * 2 + ["[Ca]"] * 3, "Sm Eu Tm Yb"),
        ("rare_earth_metal_hydrolysis", lambda m: [f"[{m}]"] * 2 + [WATER] * 6, "Sc Eu"),
    ],
)
def test_the_elements_a_template_is_written_for(name, reactants_for, left_out):
    expected = [m for m in RARE_EARTHS if m not in left_out.split()]
    assert elements_accepted(name, reactants_for) == expected


def test_what_calcium_leaves_lanthanum_takes():
    """Between them the two reductions reach every metal, each by one."""
    calcium = elements_accepted(
        "calciothermic_reduction", lambda m: [fluoride(m)] * 2 + ["[Ca]"] * 3
    )
    lanthanum = elements_accepted("lanthanothermic_reduction", lambda m: [oxide(m)] + ["[La]"] * 2)
    assert lanthanum == ["Sm", "Eu", "Tm", "Yb"]
    assert sorted(calcium + lanthanum) == sorted(RARE_EARTHS)


@pytest.mark.parametrize("metal", RARE_EARTHS)
def test_every_trivalent_ion_reads_as_plus_three(metal):
    """The electronegativity table covers each, bare or bonded."""
    for smiles in (ion(metal), hydroxide(metal), fluoride(metal), chelate(metal)):
        states = [a.state for a in oxidation_states(smiles) if a.symbol == metal]
        assert states == [3], smiles


# ==========================================================================
# What the patterns tell apart
# ==========================================================================


@pytest.mark.parametrize(
    "name,accepted,refused",
    [
        # Only cerium is taken to +4 by air, only europium to +2 by zinc.
        (
            "cerium_air_oxidation",
            [hydroxide("Ce")] * 4 + [O2],
            [hydroxide("Nd")] * 4 + [O2],
        ),
        ("europium_zinc_reduction", [ion("Eu")] * 2 + ["[Zn]"], [ion("Nd")] * 2 + ["[Zn]"]),
        # A dialkyl phosphoric acid, not phosphoric acid.
        (
            "rare_earth_solvent_extraction",
            [ion("Nd")] + [EXTRACTANT] * 3,
            [ion("Nd")] + ["OP(=O)(O)O"] * 3,
        ),
        # A ketone, not an ester.
        (
            "samarium_pinacol_coupling",
            ["CC(C)=O"] * 2 + [SMI2] * 2 + [WATER] * 2,
            ["COC(C)=O"] * 2 + [SMI2] * 2 + [WATER] * 2,
        ),
        # An enone, not a saturated ketone.
        (
            "luche_reduction",
            ["CC(=O)C=C", "[BH4-]", WATER],
            ["CC(=O)CC", "[BH4-]", WATER],
        ),
    ],
)
def test_a_near_miss_substrate_is_refused(name, accepted, refused):
    """Control first. These are restrictions a curator wrote, not selectivity
    the engine derived."""
    assert predict(name, accepted)
    assert predict(name, refused) == []


def test_edta_grips_through_six_donors_and_closes_five_rings():
    [prediction] = predict("rare_earth_edta_complexation", [ion("Gd"), EDTA])
    report = analyze_chelation(prediction.products[0])
    assert [x.denticity for x in report.ligands] == [6]
    assert [r.size for r in report.chelate_rings] == [5] * 5


# ==========================================================================
# A sequence
# ==========================================================================


def test_neodymium_oxalate_to_metal():
    """Each step takes the neodymium compound the one before gave."""

    def step(name, reactants):
        [prediction] = predict(name, reactants)
        return next(m.canonical_smiles for m in prediction.products if "Nd" in m.formula)

    made = step("rare_earth_oxalate_calcination", [ion("Nd")] * 2 + [OXALATE] * 3)
    made = step("rare_earth_oxide_fluorination", [made] + [HF] * 6)
    made = step("calciothermic_reduction", [made] * 2 + ["[Ca]"] * 3)
    assert made == "[Nd]"


# ==========================================================================
# What the templates cannot say
# ==========================================================================


def test_extraction_does_not_separate_neighbours():
    """Praseodymium and neodymium are extracted with the same confidence. A plant
    needs many stages to part them, and nothing here knows it."""
    pr, nd = (
        predict("rare_earth_solvent_extraction", [ion(m)] + [EXTRACTANT] * 3)[0]
        for m in ("Pr", "Nd")
    )
    assert pr.validation.valid and nd.validation.valid
    assert pr.confidence == nd.confidence


def test_the_luche_template_does_not_need_its_cerium():
    """It fires on borohydride alone. Without cerium real borohydride also
    adds 1,4; the only trace of that is free text."""
    luche = library.template("luche_reduction")
    assert "CeCl3" in luche.conditions["additive"]
    [prediction] = predict(luche.name, ["O=C1C=CCCC1", "[BH4-]", WATER])
    assert not any("Ce" in m.formula for m in prediction.products)
    assert prediction.validation.valid
