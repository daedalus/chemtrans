"""Fertilizer production: natural gas, air, water, sulfur and rock to N and P.

    feed        CH4 + H2O  ->  CO + 3 H2
    urea        2 NH3 + CO2  ->  NH4(+) + carbamate(-)  ->  urea + H2O
    nitrate     4 NH3 + 5 O2  ->  4 NO + 6 H2O;  HNO3 + NH3  ->  NH4NO3
    sulfate     2 NH3 + H2SO4  ->  (NH4)2SO4
    phosphate   rock + acid  ->  H3PO4 or a superphosphate;  + NH3  ->  MAP, DAP

The steps between these belong to `haber_process`, `fischer_tropsch`,
`contact_process` and `birkeland_eyde`, and the routes below borrow them.

What is not here. Salts come out as separate ions, and phosphate rock is bare
PO4(3-): calcium, gypsum and fluorapatite's fluoride are absent, so the HF
that acidulation releases is too. No conditions, conversion or recycle, no
hazard (ammonium nitrate can detonate), and no nutrient grade.
"""

import pytest

pytest.importorskip("rdkit")

from collections import Counter

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import atom_inventory, parse_molecule

METHANE, WATER, N2, O2, H2 = "C", "O", "N#N", "O=O", "[H][H]"
CO, CO2, AMMONIA, AMMONIUM = "[C-]#[O+]", "O=C=O", "N", "[NH4+]"
NO, NO2, NITRIC, NITRATE = "[N]=O", "O=[N+][O-]", "O=[N+]([O-])O", "O=[N+]([O-])[O-]"
SULFUR, SO2, SO3 = "[S]", "O=S=O", "O=S(=O)=O"
SULFURIC, SULFATE = "O=S(=O)(O)O", "O=S(=O)([O-])[O-]"
OLEUM = "O=S(=O)(O)OS(=O)(=O)O"
CARBAMATE, UREA = "NC(=O)[O-]", "NC(N)=O"
ROCK, PHOSPHORIC = "O=P([O-])([O-])[O-]", "O=P(O)(O)O"
H2PO4, HPO4 = "O=P([O-])(O)O", "O=P([O-])([O-])O"

#: (template, reactants, products), one row per template of the family.
STEPS = [
    ("steam_methane_reforming", (METHANE, WATER), (CO, H2, H2, H2)),
    ("ammonia_oxidation", (AMMONIA,) * 4 + (O2,) * 5, (NO,) * 4 + (WATER,) * 6),
    ("ammonium_nitrate_formation", (AMMONIA, NITRIC), (AMMONIUM, NITRATE)),
    ("ammonium_sulfate_formation", (AMMONIA, AMMONIA, SULFURIC), (AMMONIUM, AMMONIUM, SULFATE)),
    ("ammonium_carbamate_formation", (AMMONIA, AMMONIA, CO2), (CARBAMATE, AMMONIUM)),
    ("carbamate_dehydration", (CARBAMATE, AMMONIUM), (UREA, WATER)),
    (
        "wet_process_phosphoric_acid",
        (ROCK, ROCK, SULFURIC, SULFURIC, SULFURIC),
        (PHOSPHORIC, PHOSPHORIC, SULFATE, SULFATE, SULFATE),
    ),
    ("single_superphosphate_formation", (ROCK, SULFURIC), (H2PO4, SULFATE)),
    ("triple_superphosphate_formation", (ROCK, PHOSPHORIC, PHOSPHORIC), (H2PO4,) * 3),
    ("monoammonium_phosphate_formation", (AMMONIA, PHOSPHORIC), (AMMONIUM, H2PO4)),
    ("diammonium_phosphate_formation", (AMMONIA, H2PO4), (AMMONIUM, HPO4)),
]

#: The steps the routes borrow from other families.
HABER = ("haber_bosch", (N2, H2, H2, H2), (AMMONIA, AMMONIA))
SHIFT = ("water_gas_shift", (CO, WATER), (CO2, H2))
NO_OXIDATION = ("no_oxidation", (NO, NO, O2), (NO2, NO2))
NO2_ABSORPTION = (
    "no2_disproportionation",
    (NO2, NO2, NO2, WATER),
    (NITRIC, NITRIC, NO),
)
BURN = ("sulfur_combustion", (SULFUR, O2), (SO2,))
SO2_OXIDATION = ("so2_catalytic_oxidation", (SO2, SO2, O2), (SO3, SO3))
OLEUM_FORMATION = ("oleum_formation", (SO3, SULFURIC), (OLEUM,))
OLEUM_DILUTION = ("oleum_dilution", (OLEUM, WATER), (SULFURIC, SULFURIC))

STEP = {s[0]: s for s in STEPS}


def predictions_of(name, reactants):
    return ChemTransEngine([library.template(name)]).predict(list(reactants), top_k=20)


def products_of(name, reactants):
    return [sorted(m.canonical_smiles for m in p.products) for p in predictions_of(name, reactants)]


def atoms(pool):
    return atom_inventory([parse_molecule(s) for s in pool.elements()])


def run(route, feed):
    """Run (times, step) rows from a pool; a step may only consume what is
    there. The order and the counts are the caller's, not the engine's."""
    pool = Counter(feed)
    for times, (name, reactants, products) in route:
        assert sorted(products) in products_of(name, reactants), name
        for _ in range(times):
            pool.subtract(reactants)
            assert min(pool.values()) >= 0, f"{name} ran out of a reactant"
            pool.update(products)
    assert atoms(Counter(feed)) == atoms(+pool)
    return +pool


# ==========================================================================
# Every step
# ==========================================================================


@pytest.mark.parametrize("name,reactants,products", STEPS, ids=[s[0] for s in STEPS])
def test_every_step_gives_exactly_its_products(name, reactants, products):
    """One outcome, every atom kept, the reactants' charge kept."""
    out = predictions_of(name, reactants)
    assert [sorted(m.canonical_smiles for m in p.products) for p in out] == [sorted(products)]
    assert out[0].validation.valid
    assert out[0].validation.atom_delta == {}


def test_every_template_of_the_family_is_exercised():
    assert sorted(s[0] for s in STEPS) == sorted(t.name for t in library.group("fertilizer"))


# ==========================================================================
# The routes, borrowing from the other families
# ==========================================================================


def test_methane_and_nitrogen_to_urea():
    """CH4 + N2 + H2O -> urea + H2. One methane reformed and shifted gives
    the CO2 and one H2 more than its ammonia needs. On paper only: a plant
    burns methane for heat and takes its nitrogen from air."""
    route = [
        (1, STEP["steam_methane_reforming"]),
        (1, SHIFT),
        (1, HABER),
        (1, STEP["ammonium_carbamate_formation"]),
        (1, STEP["carbamate_dehydration"]),
    ]
    made = run(route, {METHANE: 1, N2: 1, WATER: 2})
    assert made == Counter({UREA: 1, H2: 1, WATER: 1})


def test_ammonia_to_ammonium_nitrate():
    """Half the ammonia is oxidised to the acid that neutralizes the other
    half. The NO that absorption returns is left over here; a plant
    reoxidises it."""
    route = [
        (1, STEP["ammonia_oxidation"]),
        (2, NO_OXIDATION),
        (1, NO2_ABSORPTION),
        (2, STEP["ammonium_nitrate_formation"]),
    ]
    made = run(route, {AMMONIA: 6, O2: 7})
    assert made == Counter({AMMONIUM: 2, NITRATE: 2, WATER: 5, NO: 1, NO2: 1})


def test_sulfur_and_rock_to_diammonium_phosphate():
    """Sulfuric acid by way of oleum, seeded with the acid that absorbs the
    SO3 and returned at the end."""
    route = [
        (4, BURN),
        (2, SO2_OXIDATION),
        (4, OLEUM_FORMATION),
        (4, OLEUM_DILUTION),
        (1, STEP["wet_process_phosphoric_acid"]),
        (2, STEP["monoammonium_phosphate_formation"]),
        (2, STEP["diammonium_phosphate_formation"]),
    ]
    feed = {SULFUR: 4, O2: 6, SULFURIC: 4, WATER: 4, ROCK: 2, AMMONIA: 4}
    made = run(route, feed)
    assert made == Counter({AMMONIUM: 4, HPO4: 2, SULFATE: 3, SULFURIC: 5})


# ==========================================================================
# What the patterns tell apart
# ==========================================================================


@pytest.mark.parametrize(
    "name,accepted,refused",
    [
        # Each ammoniation takes one protonation state, so MAP comes first.
        ("monoammonium_phosphate_formation", (AMMONIA, PHOSPHORIC), (AMMONIA, H2PO4)),
        ("diammonium_phosphate_formation", (AMMONIA, H2PO4), (AMMONIA, HPO4)),
        # Carbamate, not any carboxylate.
        ("carbamate_dehydration", (CARBAMATE, AMMONIUM), ("CC(=O)[O-]", AMMONIUM)),
        # Ammonia, not any amine.
        ("ammonium_nitrate_formation", (AMMONIA, NITRIC), ("CN", NITRIC)),
    ],
)
def test_a_near_miss_substrate_is_refused(name, accepted, refused):
    """Control first. These are restrictions a curator wrote into the
    SMARTS, not selectivity the engine derived."""
    assert products_of(name, accepted)
    assert products_of(name, refused) == []


# ==========================================================================
# What the templates cannot say
# ==========================================================================


def test_rock_written_with_its_calcium_is_rejected():
    """Ca3(PO4)2 as one dotted SMILES is one reactant to the engine. The
    template matches a phosphate inside it and drops the rest, and the charge
    check rejects the result. Control first: the bare ion is accepted."""
    name = "single_superphosphate_formation"
    assert predictions_of(name, (ROCK, SULFURIC))[0].validation.valid

    calcium_phosphate = ".".join(["[Ca+2]"] * 3 + [ROCK] * 2)
    report = predictions_of(name, (calcium_phosphate, SULFURIC))[0].validation
    assert report.checks["charge_conserved"] is False
    assert not report.valid


def test_nothing_chooses_between_urea_and_the_nitrate_route():
    """Ammonia goes to every product here, and an engine holding the family
    gives each on request. Price, energy and hazard are not weighed."""
    engine = ChemTransEngine(library.group("fertilizer"))
    for name in (
        "ammonium_carbamate_formation",
        "ammonia_oxidation",
        "ammonium_sulfate_formation",
        "monoammonium_phosphate_formation",
    ):
        out = engine.predict(list(STEP[name][1]))
        assert [p.template_name for p in out] == [name]
        assert out[0].validation.valid


def test_the_detonation_hazard_is_only_free_text():
    """The template's notes say it; the prediction's validation does not."""
    nitrate = library.template("ammonium_nitrate_formation")
    assert "detonate" in nitrate.notes
    report = predictions_of(nitrate.name, (AMMONIA, NITRIC))[0].validation
    assert report.valid
    assert report.warnings == [] and report.errors == []
