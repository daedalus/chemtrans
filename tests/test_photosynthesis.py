"""Photosynthesis: water oxidation, photophosphorylation, the Calvin cycle.

    light   2 H2O + 2 PQ  ->  O2 + 2 PQH2
            ADP + Pi  ->  ATP + H2O

    fix     RuBP + CO2 + H2O  ->  2 PGA
    reduce  PGA + ATP  ->  BPG + ADP,   BPG + [2H]  ->  G3P + Pi
    regenerate  5 G3P  ->  3 RuBP, through C4, C5, C6 and C7 sugars

    net:  3 CO2 + 9 ATP + 6 [2H] + 5 H2O  ->  G3P + 9 ADP + 8 Pi

NADPH + H+ is carried as H2, as in `tests/test_krebs_cycle.py`. Sugars are
written open-chain and phosphates as free acids; plastoquinone is truncated
to p-benzoquinone.

What is not here. The photon: water oxidation is written as though it were
an ordinary redox step. The proton gradient, so nothing ties ATP synthesis
to it. The electron transport between plastoquinol and NADPH, so the light
half and the carbon half share no reductant and the overall equation is the
reader's. Starch, sucrose and the photorespiratory salvage pathway.
"""

import pytest

pytest.importorskip("rdkit")

from collections import Counter

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import atom_inventory, parse_molecule

WATER, CO2, O2, H2 = "O", "O=C=O", "O=O", "[H][H]"
QUINONE, QUINOL = "O=C1C=CC(=O)C=C1", "Oc1ccc(O)cc1"
PI = "O=P(O)(O)O"
ATP = "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O"
ADP = "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O"

PGA = "O=C(O)[C@H](O)COP(=O)(O)O"
BPG = "O=C(OP(=O)(O)O)[C@H](O)COP(=O)(O)O"
G3P = "O=C[C@H](O)COP(=O)(O)O"
DHAP = "O=C(CO)COP(=O)(O)O"
E4P = "O=C[C@H](O)[C@H](O)COP(=O)(O)O"
R5P = "O=C[C@H](O)[C@H](O)[C@H](O)COP(=O)(O)O"
RU5P = "O=C(CO)[C@H](O)[C@H](O)COP(=O)(O)O"
XU5P = "O=C(CO)[C@@H](O)[C@H](O)COP(=O)(O)O"
RUBP = "O=C(COP(=O)(O)O)[C@H](O)[C@H](O)COP(=O)(O)O"
F6P = "O=C(CO)[C@@H](O)[C@H](O)[C@H](O)COP(=O)(O)O"
FBP = "O=C(COP(=O)(O)O)[C@@H](O)[C@H](O)[C@H](O)COP(=O)(O)O"
S7P = "O=C(CO)[C@@H](O)[C@H](O)[C@H](O)[C@H](O)COP(=O)(O)O"
SBP = "O=C(COP(=O)(O)O)[C@@H](O)[C@H](O)[C@H](O)[C@H](O)COP(=O)(O)O"
PHOSPHOGLYCOLATE = "O=C(O)COP(=O)(O)O"

#: Three turns: (template, times, reactants, products).
CALVIN_CYCLE = [
    ("rubisco_carboxylation", 3, (RUBP, CO2, WATER), (PGA, PGA)),
    ("phosphoglycerate_kinase", 6, (PGA, ATP), (BPG, ADP)),
    ("glyceraldehyde_phosphate_dehydrogenase", 6, (BPG, H2), (G3P, PI)),
    ("triose_phosphate_isomerase", 2, (G3P,), (DHAP,)),
    ("calvin_aldolase", 1, (DHAP, G3P), (FBP,)),
    ("calvin_bisphosphatase", 1, (FBP, WATER), (F6P, PI)),
    ("transketolase", 1, (F6P, G3P), (XU5P, E4P)),
    ("calvin_aldolase", 1, (DHAP, E4P), (SBP,)),
    ("calvin_bisphosphatase", 1, (SBP, WATER), (S7P, PI)),
    ("transketolase", 1, (S7P, G3P), (XU5P, R5P)),
    ("ribose_phosphate_isomerase", 1, (R5P,), (RU5P,)),
    ("ribulose_phosphate_epimerase", 2, (XU5P,), (RU5P,)),
    ("phosphoribulokinase", 3, (RU5P, ATP), (RUBP, ADP)),
]

OTHER_STEPS = [
    ("photosystem_ii_water_oxidation", 1, (WATER, WATER, QUINONE, QUINONE), (O2, QUINOL, QUINOL)),
    ("atp_synthase", 1, (ADP, PI), (ATP, WATER)),
    ("rubisco_oxygenation", 1, (RUBP, O2), (PGA, PHOSPHOGLYCOLATE)),
]


def canonical(smiles):
    return sorted(parse_molecule(s).canonical_smiles for s in smiles)


def predictions_of(name, reactants):
    return ChemTransEngine([library.template(name)]).predict(list(reactants), top_k=20)


def products_of(name, reactants):
    return [sorted(m.canonical_smiles for m in p.products) for p in predictions_of(name, reactants)]


# ==========================================================================
# Every step
# ==========================================================================


@pytest.mark.parametrize(
    "name,times,reactants,products",
    CALVIN_CYCLE + OTHER_STEPS,
    ids=[f"{s[0]}:{i}" for i, s in enumerate(CALVIN_CYCLE + OTHER_STEPS)],
)
def test_every_step_gives_exactly_its_products(name, times, reactants, products):
    """Exact stereoisomers, one outcome, every atom kept."""
    out = predictions_of(name, reactants)
    assert [sorted(m.canonical_smiles for m in p.products) for p in out] == [canonical(products)]
    assert out[0].validation.valid
    assert out[0].validation.atom_delta == {}


def test_every_template_of_the_family_is_exercised():
    assert {s[0] for s in CALVIN_CYCLE + OTHER_STEPS} == {
        t.name for t in library.group("photosynthesis")
    }


# ==========================================================================
# The cycle
# ==========================================================================


def test_three_turns_fix_three_co2_and_return_the_rubp():
    """Run the cycle from a pool. Each step may only consume what is there,
    so an intermediate with the wrong stereochemistry stops it. The step
    list and the counts are this test's: the engine holds unrelated
    templates and cannot state the net reaction."""
    feed = Counter({CO2: 3, ATP: 9, H2: 6, WATER: 5})
    pool = feed + Counter({RUBP: 3})
    for name, times, reactants, products in CALVIN_CYCLE:
        assert canonical(products) in products_of(name, reactants)
        for _ in range(times):
            pool.subtract(reactants)
            assert min(pool.values()) >= 0, f"{name} ran out of a reactant"
            pool.update(products)

    net = Counter({G3P: 1, ADP: 9, PI: 8})
    assert +pool == net + Counter({RUBP: 3})
    assert atom_inventory([parse_molecule(s) for s in feed.elements()]) == atom_inventory(
        [parse_molecule(s) for s in net.elements()]
    )


# ==========================================================================
# What the patterns tell apart
# ==========================================================================


@pytest.mark.parametrize(
    "name,accepted,refused",
    [
        # The C3 epimers: one is a transketolase donor, the other PRK's substrate.
        ("transketolase", (XU5P, R5P), (RU5P, R5P)),
        ("phosphoribulokinase", (RU5P, ATP), (XU5P, ATP)),
        ("ribulose_phosphate_epimerase", (XU5P,), (RU5P,)),
        # ADP is not a phosphate donor, and ATP is not phosphorylated further.
        ("phosphoglycerate_kinase", (PGA, ATP), (PGA, ADP)),
        ("atp_synthase", (ADP, PI), (ATP, PI)),
        # The bisphosphates differ only in chain length.
        ("rubisco_carboxylation", (RUBP, CO2, WATER), (FBP, CO2, WATER)),
        ("calvin_bisphosphatase", (FBP, WATER), (RUBP, WATER)),
        ("ribose_phosphate_isomerase", (R5P,), (E4P,)),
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


def test_the_photon_is_only_free_text():
    """Water oxidation by a quinone is uphill in the dark, and the prediction
    is reported valid without mentioning light."""
    psii = library.template("photosystem_ii_water_oxidation")
    assert psii.conditions["photons_per_o2"] == "4"
    prediction = predictions_of(psii.name, (WATER, WATER, QUINONE, QUINONE))[0]
    assert prediction.validation.valid
    said = prediction.validation.warnings + prediction.validation.errors
    assert not any("photon" in m or "light" in m for m in said)


def test_nothing_chooses_between_carboxylation_and_oxygenation():
    """RuBisCO does both on the same substrate at a ratio set by CO2, O2 and
    temperature. Each template fires on its own and carries no ratio."""
    assert products_of("rubisco_carboxylation", (RUBP, CO2, WATER))
    assert products_of("rubisco_oxygenation", (RUBP, O2))


def test_the_light_half_does_not_supply_the_reductant():
    """Water oxidation ends at the quinol; the reduction of BPG asks for H2.
    No template in the family makes the H2 surrogate."""
    made = {m for _, _, _, products in CALVIN_CYCLE + OTHER_STEPS for m in products}
    assert QUINOL in made
    assert H2 not in made
    assert products_of("glyceraldehyde_phosphate_dehydrogenase", (BPG, H2))
    assert products_of("glyceraldehyde_phosphate_dehydrogenase", (BPG, QUINOL)) == []
