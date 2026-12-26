"""Syngas: char and methane to CO and H2, and those to methanol.

    char       C + H2O  ->  CO + H2;  C + 2 H2  ->  CH4
               2 C + O2  ->  2 CO;    C + O2  ->  CO2
    methane    CH4 + CO2  ->  2 CO + 2 H2;  2 CH4 + O2  ->  2 CO + 4 H2
    ratio      CO2 + H2  ->  CO + H2O
    use        CO + 2 H2  ->  CH3OH

The shift, methanation and chain growth belong to `fischer_tropsch`, Boudouard
to `metallurgy` and steam reforming to `fertilizer`; the routes borrow them.

What is not here. No equilibrium, so no gas composition or H2:CO ratio. No
heat balance between the steps that need heat and those that give it, no
catalyst, and no nitrogen, tar, sulfur or ash in the gas.
"""

import pytest

pytest.importorskip("rdkit")

from collections import Counter

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import atom_inventory, parse_molecule

CARBON, METHANE, WATER, O2, H2 = "[C]", "C", "O", "O=O", "[H][H]"
CO, CO2, METHANOL = "[C-]#[O+]", "O=C=O", "CO"
CELLOBIOSE = "OC[C@H]1O[C@@H](O[C@H]2[C@H](O)[C@@H](O)[C@H](O)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@@H]1O"
LEVOGLUCOSAN = "O[C@@H]1[C@@H](O)[C@@H]2OC[C@@H](O2)[C@H]1O"
GLUCOPYRANOSE = "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O"

#: (template, reactants, products), one row per template of the family.
STEPS = [
    ("carbon_steam_gasification", (CARBON, WATER), (CO, H2)),
    ("carbon_hydrogasification", (CARBON, H2, H2), (METHANE,)),
    ("carbon_partial_oxidation", (CARBON, CARBON, O2), (CO, CO)),
    ("carbon_combustion", (CARBON, O2), (CO2,)),
    ("methane_dry_reforming", (METHANE, CO2), (CO, CO, H2, H2)),
    ("methane_partial_oxidation", (METHANE, METHANE, O2), (CO,) * 2 + (H2,) * 4),
    ("reverse_water_gas_shift", (CO2, H2), (CO, WATER)),
    ("methanol_synthesis", (CO, H2, H2), (METHANOL,)),
]

#: The steps the routes borrow from other families.
SHIFT = ("water_gas_shift", (CO, WATER), (CO2, H2))
BOUDOUARD = ("boudouard", (CO2, CARBON), (CO, CO))
STEAM_REFORMING = ("steam_methane_reforming", (METHANE, WATER), (CO, H2, H2, H2))
TAR = ("cellulose_transglycosylation", (CELLOBIOSE,), (LEVOGLUCOSAN, GLUCOPYRANOSE))
CHAR = ("levoglucosan_charring", (LEVOGLUCOSAN,), (CARBON,) * 6 + (WATER,) * 5)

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
    """One outcome, every atom kept, and a neutral total although CO is
    written with charges."""
    out = predictions_of(name, reactants)
    assert [sorted(m.canonical_smiles for m in p.products) for p in out] == [sorted(products)]
    assert out[0].validation.valid
    assert out[0].validation.atom_delta == {}
    assert out[0].validation.net_charge == 0


def test_every_template_of_the_family_is_exercised():
    assert sorted(s[0] for s in STEPS) == sorted(t.name for t in library.group("syngas"))


# ==========================================================================
# Routes, borrowing from the other families
# ==========================================================================


def test_cellobiose_to_methanol_by_way_of_char():
    """Tar, char, water gas, a shift for the H2:CO ratio of 2, methanol. The
    glucose half is left over. On paper only: heat and yields are absent."""
    route = [
        (1, TAR),
        (1, CHAR),
        (6, STEP["carbon_steam_gasification"]),
        (2, SHIFT),
        (4, STEP["methanol_synthesis"]),
    ]
    made = run(route, {CELLOBIOSE: 1, WATER: 3})
    assert made == Counter({METHANOL: 4, CO2: 2, GLUCOPYRANOSE: 1})


def test_gasifying_char_with_oxygen_and_its_own_carbon_dioxide():
    """Burn one carbon, then reduce the CO2 over another: the same overall
    as partial oxidation."""
    by_way_of_co2 = run([(1, STEP["carbon_combustion"]), (1, BOUDOUARD)], {CARBON: 2, O2: 1})
    direct = run([(1, STEP["carbon_partial_oxidation"])], {CARBON: 2, O2: 1})
    assert by_way_of_co2 == direct == Counter({CO: 2})


def test_dry_reforming_is_steam_reforming_plus_the_reverse_shift():
    """The water is returned, so only its catalytic amount is fed."""
    route = [(1, STEAM_REFORMING), (1, STEP["reverse_water_gas_shift"])]
    in_two = run(route, {METHANE: 1, CO2: 1, WATER: 1})
    direct = run([(1, STEP["methane_dry_reforming"])], {METHANE: 1, CO2: 1})
    assert in_two - Counter({WATER: 1}) == direct == Counter({CO: 2, H2: 2})


# ==========================================================================
# What the patterns tell apart
# ==========================================================================


@pytest.mark.parametrize(
    "name,accepted,refused",
    [
        # Bare carbon, not methane: a bare C in SMARTS would match both.
        ("carbon_steam_gasification", (CARBON, WATER), (METHANE, WATER)),
        ("carbon_combustion", (CARBON, O2), (METHANE, O2)),
        # Methane, not any alkane.
        ("methane_dry_reforming", (METHANE, CO2), ("CC", CO2)),
        # The shift takes CO, its reverse takes CO2.
        ("reverse_water_gas_shift", (CO2, H2), (CO, H2)),
    ],
)
def test_a_near_miss_substrate_is_refused(name, accepted, refused):
    """Control first."""
    assert products_of(name, accepted)
    assert products_of(name, refused) == []


# ==========================================================================
# What the templates cannot say
# ==========================================================================


def test_the_shift_runs_both_ways_and_nothing_picks_one():
    """Forward then back returns the feed. Which way a reactor goes is set by
    an equilibrium constant that is not here."""
    there_and_back = [(1, SHIFT), (1, STEP["reverse_water_gas_shift"])]
    assert run(there_and_back, {CO: 1, WATER: 1}) == Counter({CO: 1, WATER: 1})
