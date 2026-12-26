"""Precious metals: gold, silver, platinum and palladium out of ore and scrap.

    leach       2 Au + 4 CN- + O2 + 2 H2O -> 2 [Au(CN)2]- + H2O2 + 2 OH-
    dissolve    Au + NO3- + 4 H+ + 4 Cl- -> [AuCl4]- + NO + 2 H2O
    recover     [AuCl4]- + 3 Fe2+ -> Au + 4 Cl- + 3 Fe3+
    part        Ag + NO3- + 2 H+ -> Ag+ + NO2 + H2O

What this family adds is aqua regia that balances. `gold_chloride` pins the
version that does not: its template has no oxidant and fails the charge
check. Supplying nitrate, protons and chloride as separate ions closes both
the charge and the atoms.

What is not here. Selectivity: refining dissolves one metal and leaves its
neighbour, and these templates do so only because the SMARTS names one
element. No potential is consulted. Nor is there an ore, an alloy, or any
separation that is not a reaction, such as adsorption on carbon.

Safety note: cyanide, chlorine, nitrosyl chloride and NO2 are toxic, and acid
turns cyanide into HCN gas. Nothing here is a procedure.
"""

from collections import Counter

import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import parse_molecule
from chemtrans.oxidation import analyze_redox

CYANIDE = "[C-]#N"
O2 = "O=O"
WATER = "O"
PEROXIDE = "OO"
HYDROXIDE = "[OH-]"
PROTON = "[H+]"
CHLORIDE = "[Cl-]"
CL2 = "ClCl"
NITRATE = "O=[N+]([O-])[O-]"
THIOSULFATE = "O=S([O-])([O-])=S"
AURATE = "N#C[Au-]C#N"
ARGENTATE = "N#C[Ag-]C#N"
ZINCATE = "N#C[Zn-2](C#N)(C#N)C#N"
AUCL4 = "Cl[Au-](Cl)(Cl)Cl"
PTCL6 = "Cl[Pt-2](Cl)(Cl)(Cl)(Cl)Cl"
PDCL4 = "Cl[Pd-2](Cl)(Cl)Cl"
AQUA_REGIA = [NITRATE] + [PROTON] * 4 + [CHLORIDE] * 4

#: (template, reactants, products, oxidized, reduced, electrons)
CASES = [
    (
        "cyanide_leach_oxygen",
        ["[Au]"] * 2 + [CYANIDE] * 4 + [O2] + [WATER] * 2,
        [AURATE] * 2 + [PEROXIDE] + [HYDROXIDE] * 2,
        ["Au"],
        ["O"],
        2,
    ),
    (
        "cyanide_leach_oxygen",
        ["[Ag]"] * 2 + [CYANIDE] * 4 + [O2] + [WATER] * 2,
        [ARGENTATE] * 2 + [PEROXIDE] + [HYDROXIDE] * 2,
        ["Ag"],
        ["O"],
        2,
    ),
    (
        "cyanide_leach_peroxide",
        ["[Au]"] * 2 + [CYANIDE] * 4 + [PEROXIDE],
        [AURATE] * 2 + [HYDROXIDE] * 2,
        ["Au"],
        ["O"],
        2,
    ),
    (
        "cyanide_leach_peroxide",
        ["[Ag]"] * 2 + [CYANIDE] * 4 + [PEROXIDE],
        [ARGENTATE] * 2 + [HYDROXIDE] * 2,
        ["Ag"],
        ["O"],
        2,
    ),
    (
        "silver_sulfide_cyanidation",
        ["[Ag]S[Ag]"] + [CYANIDE] * 4,
        [ARGENTATE] * 2 + ["[S-2]"],
        [],
        [],
        None,
    ),
    (
        "silver_zinc_precipitation",
        [ARGENTATE] * 2 + ["[Zn]"],
        ["[Ag]"] * 2 + [ZINCATE],
        ["Zn"],
        ["Ag"],
        2,
    ),
    (
        "cyanide_peroxide_detoxification",
        [CYANIDE, PEROXIDE],
        ["N#C[O-]", WATER],
        ["C"],
        ["O"],
        2,
    ),
    (
        "silver_chloride_thiosulfate_leach",
        ["Cl[Ag]"] + [THIOSULFATE] * 2,
        ["O=S(=O)([O-])S[Ag-]SS(=O)(=O)[O-]", CHLORIDE],
        [],
        [],
        None,
    ),
    (
        "aqua_regia_dissolution",
        ["[Au]", *AQUA_REGIA],
        [AUCL4, "[N]=O"] + [WATER] * 2,
        ["Au"],
        ["N"],
        3,
    ),
    (
        "gold_chlorination",
        ["[Au]"] * 2 + [CL2] * 3 + [CHLORIDE] * 2,
        [AUCL4] * 2,
        ["Au"],
        ["Cl"],
        6,
    ),
    (
        "platinum_chlorination",
        ["[Pt]"] + [CL2] * 2 + [CHLORIDE] * 2,
        [PTCL6],
        ["Pt"],
        ["Cl"],
        4,
    ),
    ("palladium_chlorination", ["[Pd]", CL2] + [CHLORIDE] * 2, [PDCL4], ["Pd"], ["Cl"], 2),
    (
        "gold_ferrous_reduction",
        [AUCL4] + ["[Fe+2]"] * 3,
        ["[Au]"] + [CHLORIDE] * 4 + ["[Fe+3]"] * 3,
        ["Fe"],
        ["Au"],
        3,
    ),
    (
        "platinum_zinc_cementation",
        [PTCL6] + ["[Zn]"] * 2,
        ["[Pt]"] + [CHLORIDE] * 6 + ["[Zn+2]"] * 2,
        ["Zn"],
        ["Pt"],
        4,
    ),
    (
        "palladium_zinc_cementation",
        [PDCL4, "[Zn]"],
        ["[Pd]"] + [CHLORIDE] * 4 + ["[Zn+2]"],
        ["Zn"],
        ["Pd"],
        2,
    ),
    (
        "palladium_ammine_formation",
        [PDCL4, "N", "N"],
        ["[NH3]->[Pd](Cl)(Cl)<-[NH3]"] + [CHLORIDE] * 2,
        [],
        [],
        None,
    ),
    (
        "nitric_acid_parting",
        ["[Ag]", NITRATE] + [PROTON] * 2,
        ["[Ag+]", "O=[N+][O-]", WATER],
        ["Ag"],
        ["N"],
        1,
    ),
    (
        "silver_copper_cementation",
        ["[Ag+]"] * 2 + ["[Cu]"],
        ["[Ag]"] * 2 + ["[Cu+2]"],
        ["Cu"],
        ["Ag"],
        2,
    ),
    (
        "silver_chloride_zinc_reduction",
        ["Cl[Ag]"] * 2 + ["[Zn]"],
        ["[Ag]"] * 2 + [CHLORIDE] * 2 + ["[Zn+2]"],
        ["Zn"],
        ["Ag"],
        2,
    ),
    ("miller_chlorination", ["[Ag]"] * 2 + [CL2], ["Cl[Ag]"] * 2, ["Ag"], ["Cl"], 2),
]
IDS = [f"{case[0]}:{case[1][0]}" for case in CASES]


def canonical(smiles):
    return sorted(parse_molecule(s).canonical_smiles for s in smiles)


def predict(template_name, reactants):
    engine = ChemTransEngine([library.template(template_name)])
    return engine.predict(reactants)


def products_of(template_name, reactants):
    """The one product set a template gives, as canonical SMILES."""
    predictions = predict(template_name, reactants)
    assert len(predictions) == 1
    assert predictions[0].validation.valid
    return [m.canonical_smiles for m in predictions[0].products]


# --------------------------------------------------------------------------
# Every template, on every metal it names
# --------------------------------------------------------------------------


@pytest.mark.parametrize("name,reactants,products,oxidized,reduced,electrons", CASES, ids=IDS)
def test_every_template_gives_its_products_and_balances(
    name, reactants, products, oxidized, reduced, electrons
):
    """Atoms and charge both close, and the redox centres are the ones the
    textbook names."""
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
    assert {case[0] for case in CASES} == {t.name for t in library.group("precious_metals")}


# --------------------------------------------------------------------------
# What the templates refuse
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    "name,metal,refused,rest",
    [
        ("nitric_acid_parting", "[Ag]", "[Au]", [NITRATE, PROTON, PROTON]),
        ("aqua_regia_dissolution", "[Au]", "[Ag]", AQUA_REGIA),
        ("gold_ferrous_reduction", AUCL4, PDCL4, ["[Fe+2]"] * 3),
        ("cyanide_peroxide_detoxification", CYANIDE, AURATE, [PEROXIDE]),
    ],
)
def test_selectivity_is_only_what_the_smarts_names(name, metal, refused, rest):
    """Control first: the named species fires. The refusal is the way the
    SMARTS is written, not a potential the engine looked up."""
    assert predict(name, [metal, *rest])
    assert predict(name, [refused, *rest]) == []


def test_thiosulfate_matches_one_drawing_only():
    """A limitation: the same ion with its charge on sulfur does not fire."""
    other_drawing = "O=S(=O)([O-])[S-]"
    assert parse_molecule(other_drawing).formula == parse_molecule(THIOSULFATE).formula
    name = "silver_chloride_thiosulfate_leach"
    assert predict(name, ["Cl[Ag]", THIOSULFATE, THIOSULFATE])
    assert predict(name, ["Cl[Ag]", other_drawing, other_drawing]) == []


# --------------------------------------------------------------------------
# Sequences
# --------------------------------------------------------------------------


def test_the_two_leach_stages_sum_to_the_elsner_equation():
    """4 Au + 8 CN- + O2 + 2 H2O -> 4 [Au(CN)2]- + 4 OH-. The peroxide the
    first stage makes is the one the second consumes."""
    first_in = ["[Au]"] * 2 + [CYANIDE] * 4 + [O2] + [WATER] * 2
    second_in = ["[Au]"] * 2 + [CYANIDE] * 4 + [PEROXIDE]
    net = Counter(products_of("cyanide_leach_oxygen", first_in))
    net.update(products_of("cyanide_leach_peroxide", second_in))
    net.subtract(canonical(first_in + second_in))

    elsner = Counter(canonical([AURATE] * 4 + [HYDROXIDE] * 4))
    elsner.subtract(canonical(["[Au]"] * 4 + [CYANIDE] * 8 + [O2] + [WATER] * 2))
    assert {s: n for s, n in net.items() if n} == dict(elsner)


@pytest.mark.parametrize(
    "metal,precipitation",
    [("Au", "gold_zinc_precipitation"), ("Ag", "silver_zinc_precipitation")],
)
def test_leach_then_merrill_crowe_returns_the_metal(metal, precipitation):
    """The leach's own complex is what the zinc step takes. Gold's zinc step
    lives in `metallurgy`."""
    leached = products_of(
        "cyanide_leach_oxygen", [f"[{metal}]"] * 2 + [CYANIDE] * 4 + [O2] + [WATER] * 2
    )
    complexes = [s for s in leached if metal in s]
    assert products_of(precipitation, [*complexes, "[Zn]"]).count(f"[{metal}]") == 2


@pytest.mark.parametrize(
    "metal,dissolve,reagents,recover,reductant",
    [
        ("Au", "aqua_regia_dissolution", AQUA_REGIA, "gold_ferrous_reduction", ["[Fe+2]"] * 3),
        (
            "Pt",
            "platinum_chlorination",
            [CL2] * 2 + [CHLORIDE] * 2,
            "platinum_zinc_cementation",
            ["[Zn]"] * 2,
        ),
        (
            "Pd",
            "palladium_chlorination",
            [CL2] + [CHLORIDE] * 2,
            "palladium_zinc_cementation",
            ["[Zn]"],
        ),
    ],
)
def test_dissolve_then_recover_returns_the_metal(metal, dissolve, reagents, recover, reductant):
    dissolved = products_of(dissolve, [f"[{metal}]", *reagents])
    chloro_complex = next(s for s in dissolved if metal in s)
    assert f"[{metal}]" in products_of(recover, [chloro_complex, *reductant])


def test_part_precipitate_and_reduce_silver():
    """Parting, then the chloride from `basic_chemistry`, then zinc."""
    parted = products_of("nitric_acid_parting", ["[Ag]", NITRATE, PROTON, PROTON])
    assert "[Ag+]" in parted
    (chloride,) = products_of("silver_chloride_precipitation", ["[Ag+]", CHLORIDE])
    reduced = products_of("silver_chloride_zinc_reduction", [chloride, chloride, "[Zn]"])
    assert reduced.count("[Ag]") == 2


# --------------------------------------------------------------------------
# Against the unbalanced version
# --------------------------------------------------------------------------


def test_aqua_regia_closes_the_charge_that_complexation_leaves_open():
    """Both give [AuCl4]-. Control first: the balanced one passes the check
    the one without an oxidant fails."""
    balanced = predict("aqua_regia_dissolution", ["[Au]", *AQUA_REGIA])[0]
    unbalanced = predict("gold_chloride_complexation", ["[Au]"] + ["Cl"] * 4)[0]
    assert balanced.validation.checks["charge_conserved"] is True
    assert unbalanced.validation.checks["charge_conserved"] is False
