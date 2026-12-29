"""Hydrogen: made without a reformer, carried, and spent.

    made        CH4 -> C + 2 H2        Na and Al in water
    carried     MgH2   CaH2   BH4-   NH3BH3   methylcyclohexane   HCOOH
    spent       2 H2 + O2 -> 2 H2O     Fe2O3 + 3 H2      CO2 + 4 H2

The thread is hydrogen's own oxidation state. Bonded to a metal or to boron
it is H(-1), bonded to oxygen or nitrogen H(+1), and as H2 it is H(0). So a
store discharges either by oxidizing its hydride or by letting a hydridic and
a protic hydrogen meet, and `oxidation.py` tells those apart from the
definition rather than from the shortcut rule that hydrogen is +1.

What is not here. Reforming is elsewhere and not repeated: `fertilizer` has
steam methane reforming, `syngas` the gasification and partial oxidation
routes, `electrolysis` and `chlor_alkali` the two cells. Nothing in the
family carries an energy cost, so a store that takes more heat to discharge
than its gas is worth reads like any other, and nothing says a stored
kilogram of hydrogen needs a tank, a catalyst or a week.
"""

import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import parse_molecule
from chemtrans.oxidation import analyze_redox, oxidation_states

WATER, H2, O2 = "O", "[H][H]", "O=O"
D2, D2O = "[2H][2H]", "[2H]O[2H]"
HYDROXIDE, PROTON = "[OH-]", "[H+]"
CARBON, CO2, METHANE = "[C]", "O=C=O", "C"
TOLUENE, METHYLCYCLOHEXANE = "Cc1ccccc1", "CC1CCCCC1"
FORMIC_ACID = "OC=O"
MAGNESIUM_HYDRIDE, CALCIUM_HYDRIDE = "[MgH2]", "[CaH2]"
BOROHYDRIDE, METABORATE = "[BH4-]", "O=[B-]=O"
AMMONIA_BORANE, AMINOBORANE = "[NH3+][BH3-]", "[NH2+]=[BH2-]"
ALUMINATE = "O[Al-](O)(O)O"
HEMATITE, IRON = "O=[Fe]O[Fe]=O", "[Fe]"

#: (template, reactants, products, oxidized, reduced, electrons)
CASES = [
    ("methane_pyrolysis", [METHANE], [CARBON] + [H2] * 2, ["C"], ["H"], 4),
    (
        "sodium_water_hydrogen",
        ["[Na]"] * 2 + [WATER] * 2,
        ["[Na+]"] * 2 + [HYDROXIDE] * 2 + [H2],
        ["Na"],
        ["H"],
        2,
    ),
    (
        "aluminium_caustic_hydrolysis",
        ["[Al]"] * 2 + [HYDROXIDE] * 2 + [WATER] * 6,
        [ALUMINATE] * 2 + [H2] * 3,
        ["Al"],
        ["H"],
        6,
    ),
    ("magnesium_hydride_formation", ["[Mg]", H2], [MAGNESIUM_HYDRIDE], ["Mg"], ["H"], 2),
    ("magnesium_hydride_release", [MAGNESIUM_HYDRIDE], ["[Mg]", H2], ["H"], ["Mg"], 2),
    (
        "calcium_hydride_hydrolysis",
        [CALCIUM_HYDRIDE] + [WATER] * 2,
        ["O[Ca]O"] + [H2] * 2,
        ["H"],
        ["H"],
        2,
    ),
    (
        "borohydride_hydrolysis",
        [BOROHYDRIDE] + [WATER] * 2,
        [METABORATE] + [H2] * 4,
        ["H"],
        ["H"],
        4,
    ),
    # No redox centre reported: both hydrogens end up in the one H2, which
    # `analyze_redox` calls internally compensated. See the test below.
    ("ammonia_borane_dehydrogenation", [AMMONIA_BORANE], [AMINOBORANE, H2], [], [], None),
    (
        "toluene_hydrogenation",
        [TOLUENE] + [H2] * 3,
        [METHYLCYCLOHEXANE],
        ["H"],
        ["C"],
        6,
    ),
    (
        "methylcyclohexane_dehydrogenation",
        [METHYLCYCLOHEXANE],
        [TOLUENE] + [H2] * 3,
        ["C"],
        ["H"],
        6,
    ),
    ("co2_hydrogenation_to_formic_acid", [CO2, H2], [FORMIC_ACID], ["H"], ["C"], 2),
    ("formic_acid_dehydrogenation", [FORMIC_ACID], [CO2, H2], ["C"], ["H"], 2),
    ("hydrogen_oxidation", [H2] * 2 + [O2], [WATER] * 2, ["H"], ["O"], 4),
    ("deuterium_combustion", [D2] * 2 + [O2], [D2O] * 2, ["H"], ["O"], 4),
    (
        "iron_oxide_hydrogen_reduction",
        [HEMATITE] + [H2] * 3,
        [IRON] * 2 + [WATER] * 3,
        ["H"],
        ["Fe"],
        6,
    ),
    ("co2_methanation", [CO2] + [H2] * 4, [METHANE] + [WATER] * 2, ["H"], ["C"], 8),
]


def canonical(smiles):
    return sorted(parse_molecule(s).canonical_smiles for s in smiles)


def predict(name, reactants):
    return ChemTransEngine([library.template(name)]).predict(reactants, top_k=20)


def products_of(name, reactants):
    return [sorted(m.canonical_smiles for m in p.products) for p in predict(name, reactants)]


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
    assert [c[0] for c in CASES] == [t.name for t in library.group("hydrogen")]


# ==========================================================================
# Hydrogen's three oxidation states
# ==========================================================================


@pytest.mark.parametrize(
    "smiles,states",
    [
        # Hydride: bonded to something less electronegative than itself.
        (MAGNESIUM_HYDRIDE, [-1, -1]),
        (CALCIUM_HYDRIDE, [-1, -1]),
        (BOROHYDRIDE, [-1, -1, -1, -1]),
        # Elemental: a homonuclear bond is split evenly.
        (H2, [0, 0]),
        # Protic: bonded to something more electronegative.
        (WATER, [1, 1]),
        (HYDROXIDE, [1]),
        ("N", [1, 1, 1]),
        (METHANE, [1, 1, 1, 1]),
        # Both at once, which is what makes ammonia borane release H2 at all:
        # three protic N-H and three hydridic B-H in one molecule.
        (AMMONIA_BORANE, [-1, -1, -1, 1, 1, 1]),
        (AMINOBORANE, [-1, -1, 1, 1]),
    ],
    ids=lambda x: str(x),
)
def test_what_oxidation_state_a_hydrogen_has(smiles, states):
    """From the definition, not from the rule that hydrogen is +1. Boron
    (2.04) and hydrogen (2.20) are a near-tie the ordering resolves the
    conventional way; see `oxidation.PHOSPHINE_NOTE` for the pair it does
    not."""
    assert sorted(a.state for a in oxidation_states(smiles) if a.symbol == "H") == states


def test_a_store_discharges_by_oxidation_or_by_meeting_a_proton():
    """The two ways out, told apart by the bookkeeping alone.

    The metal hydride is oxidized: its H(-1) goes to H(0) and the magnesium
    takes the electrons back. The hydrolyses are a comproportionation
    instead, hydride meeting proton, with no outside oxidant -- every one of
    their four hydrogens moves, and half the gas is the water's.
    """
    oxidized = analyze_redox([MAGNESIUM_HYDRIDE], ["[Mg]", H2])
    assert (oxidized.oxidized, oxidized.reduced) == (["H"], ["Mg"])

    for store, water, products in (
        (CALCIUM_HYDRIDE, 2, ["O[Ca]O"] + [H2] * 2),
        (BOROHYDRIDE, 2, [METABORATE] + [H2] * 4),
    ):
        met = analyze_redox([store] + [WATER] * water, products)
        assert (met.oxidized, met.reduced) == (["H"], ["H"])


# ==========================================================================
# What the patterns tell apart
# ==========================================================================


@pytest.mark.parametrize(
    "name,accepted,refused",
    [
        # Sodium, not the rest of group 1: the template names the element.
        ("sodium_water_hydrogen", ["[Na]"] * 2 + [WATER] * 2, ["[K]"] * 2 + [WATER] * 2),
        # A substituted ring. Benzene's hydrogenation stores nothing, and
        # cyclohexane to benzene is `naphthene_dehydrogenation`.
        ("toluene_hydrogenation", [TOLUENE] + [H2] * 3, ["c1ccccc1"] + [H2] * 3),
        ("methylcyclohexane_dehydrogenation", [METHYLCYCLOHEXANE], ["C1CCCCC1"]),
        # Borohydride, not aluminium hydride.
        ("borohydride_hydrolysis", [BOROHYDRIDE] + [WATER] * 2, ["[AlH4-]"] + [WATER] * 2),
        # An N-H is required, so the amine boranes that have none do not fire
        # -- which is right, since the protic hydrogen is what leaves.
        ("ammonia_borane_dehydrogenation", [AMMONIA_BORANE], ["C[N+](C)(C)[BH3-]"]),
        # Methane, not a longer alkane: pyrolysis is written for the one
        # carbon it can take to a bare atom.
        ("methane_pyrolysis", [METHANE], ["CC"]),
    ],
)
def test_a_near_miss_substrate_is_refused(name, accepted, refused):
    """Control first. These are restrictions a curator wrote, not selectivity
    the engine derived."""
    assert predict(name, accepted)
    assert predict(name, refused) == []


# ==========================================================================
# Charging and discharging
# ==========================================================================


@pytest.mark.parametrize(
    "charge,discharge,store,carrier",
    [
        ("magnesium_hydride_formation", "magnesium_hydride_release", "[Mg]", MAGNESIUM_HYDRIDE),
        (
            "toluene_hydrogenation",
            "methylcyclohexane_dehydrogenation",
            TOLUENE,
            METHYLCYCLOHEXANE,
        ),
        (
            "co2_hydrogenation_to_formic_acid",
            "formic_acid_dehydrogenation",
            CO2,
            FORMIC_ACID,
        ),
    ],
)
def test_a_cycle_returns_what_it_started_from(charge, discharge, store, carrier):
    """Charge the store, discharge it, and the empty form comes back with its
    hydrogen as gas again. Nothing is consumed, which is the point of a
    carrier and is also why neither direction says what it costs."""
    hydrogens = len(oxidation_states(carrier)) - len(oxidation_states(store))
    [charged] = predict(charge, [store] + [H2] * (hydrogens // 2))
    assert [m.canonical_smiles for m in charged.products] == canonical([carrier])

    [discharged] = predict(discharge, [carrier])
    assert sorted(m.canonical_smiles for m in discharged.products) == canonical(
        [store] + [H2] * (hydrogens // 2)
    )


@pytest.mark.parametrize(
    "name",
    ["magnesium_hydride_formation", "toluene_hydrogenation", "co2_hydrogenation_to_formic_acid"],
)
def test_the_reversible_stores_disconnect_within_the_arity_bound(name):
    """Each reverse takes one molecule, so `synthesize` can use it."""
    template = library.template(name)
    assert template.reversible and template.reverse_smarts
    engine = ChemTransEngine([template])
    assert engine._reverse_arity[name] == 1
    assert engine._reverse_arity[name] <= engine.MAX_REVERSE_ARITY


# ==========================================================================
# What the templates cannot say
# ==========================================================================


def test_the_aminoborane_release_reads_as_no_redox_at_all():
    """Ammonia borane's protic and hydridic hydrogens leave as one H2, so
    both ends of the change sit in the same product molecule and
    `analyze_redox` reports it internally compensated rather than a redox
    reaction. The hydrolyses are the same comproportionation and are
    reported as redox, because their hydrogens are written into two H2
    molecules instead of one. That difference is in the mapping, not in the
    chemistry."""
    report = analyze_redox([AMMONIA_BORANE], [AMINOBORANE, H2])
    assert report.internally_compensated == ["H"]
    assert (report.oxidized, report.reduced, report.electrons) == ([], [], None)

    hydrolysis = analyze_redox([CALCIUM_HYDRIDE] + [WATER] * 2, ["O[Ca]O"] + [H2] * 2)
    assert hydrolysis.internally_compensated == []
    assert (hydrolysis.oxidized, hydrolysis.reduced) == (["H"], ["H"])


def test_a_one_shot_store_looks_like_a_rechargeable_one():
    """Calcium hydride is spent once its gas is out: getting it back means
    making the hydride again from the metal. The magnesium store really does
    recharge. Nothing in either template marks the difference -- only
    `reversible` does, and it is a curator's flag."""
    assert library.template("magnesium_hydride_formation").reversible
    assert not library.template("calcium_hydride_hydrolysis").reversible
    spent = predict("calcium_hydride_hydrolysis", [CALCIUM_HYDRIDE] + [WATER] * 2)
    assert spent[0].validation.valid
    assert all("hypothesis" in " ".join(p.warnings) for p in spent)


def test_the_carriers_are_ranked_by_a_number_a_curator_chose():
    """Confidence does not track how much hydrogen a store holds, how fast it
    gives it up, or whether the cycle closes. Ammonia borane holds the most
    by mass of any of them and is ranked below the toluene cycle."""
    borane = library.template("ammonia_borane_dehydrogenation")
    arene = library.template("methylcyclohexane_dehydrogenation")
    assert borane.confidence < arene.confidence
    assert borane.evidence == arene.evidence == "literature"
