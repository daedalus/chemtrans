"""Wood pyrolysis: cellulose, xylan and lignin fragments to char, tar and gas.

    cellulose   cellobiose  ->  levoglucosan + glucose;  levoglucosan  ->  C + H2O
    sugars      ring  ->  open chain  ->  furfural, HMF or glycolaldehyde
    lignin      beta-O-4 dimer  ->  guaiacol + aryl ketone
    methoxyl    guaiacol + H2  ->  catechol + CH4, or phenol + CH3OH
    vapours     2 CH3COOH  ->  acetone + CO2 + H2O;  RCHO  ->  RH + CO

Acetic acid itself comes from acetylated xylan by `ester_hydrolysis`, in the
standard set. What the gas and char go on to make is `tests/test_syngas.py`.

What is not here. The polymers are stood in for by dimers, and char is bare
carbon. No temperature, heating rate or ash, so no split between char, tar and
gas. Radicals are absent: H2 stands in for the hydrogen they abstract.
"""

import pytest

pytest.importorskip("rdkit")

from collections import Counter

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import atom_inventory, parse_molecule

WATER, H2, CARBON = "O", "[H][H]", "[C]"
CO, CO2, METHANE, METHANOL = "[C-]#[O+]", "O=C=O", "C", "CO"
CELLOBIOSE = "OC[C@H]1O[C@@H](O[C@H]2[C@H](O)[C@@H](O)[C@H](O)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@@H]1O"
XYLOBIOSE = "O[C@@H]1CO[C@@H](O[C@@H]2CO[C@@H](O)[C@H](O)[C@H]2O)[C@H](O)[C@H]1O"
ACETYL_XYLOBIOSE = "CC(=O)O[C@@H]1CO[C@@H](O[C@@H]2CO[C@@H](O)[C@H](O)[C@H]2O)[C@H](O)[C@H]1O"
#: 1,6-anhydro-beta-D-glucopyranose, written independently of the template.
LEVOGLUCOSAN = "C1[C@@H]2[C@H]([C@@H]([C@H]([C@H](O1)O2)O)O)O"
GLUCOPYRANOSE = "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O"
XYLOPYRANOSE = "O[C@@H]1CO[C@@H](O)[C@H](O)[C@H]1O"
GLUCOSE = "OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O"
XYLOSE = "OC[C@@H](O)[C@H](O)[C@@H](O)C=O"
ERYTHROSE = "OC[C@@H](O)[C@@H](O)C=O"
GLYCOLALDEHYDE, FURFURAL, HMF = "O=CCO", "O=Cc1ccco1", "O=Cc1ccc(CO)o1"
FURAN = "c1ccoc1"
LIGNIN_DIMER = "COc1cc([C@H](O)[C@@H](CO)Oc2ccccc2OC)ccc1O"
ARYL_KETONE = "COc1cc(C(=O)CCO)ccc1O"
GUAIACOL, CATECHOL, PHENOL = "COc1ccccc1O", "Oc1ccccc1O", "Oc1ccccc1"
ACETIC, ACETONE = "CC(=O)O", "CC(C)=O"

#: (template, reactants, products), one row per template of the family.
STEPS = [
    ("cellulose_transglycosylation", (CELLOBIOSE,), (LEVOGLUCOSAN, GLUCOPYRANOSE)),
    ("glycoside_hydrolysis", (XYLOBIOSE, WATER), (XYLOPYRANOSE,) * 2),
    ("pyranose_ring_opening", (GLUCOPYRANOSE,), (GLUCOSE,)),
    ("sugar_retro_aldol", (GLUCOSE,), (GLYCOLALDEHYDE, ERYTHROSE)),
    ("pentose_to_furfural", (XYLOSE,), (FURFURAL,) + (WATER,) * 3),
    ("hexose_to_hmf", (GLUCOSE,), (HMF,) + (WATER,) * 3),
    ("levoglucosan_charring", (LEVOGLUCOSAN,), (CARBON,) * 6 + (WATER,) * 5),
    ("lignin_beta_ether_cleavage", (LIGNIN_DIMER,), (ARYL_KETONE, GUAIACOL)),
    ("methoxyarene_demethylation", (GUAIACOL, H2), (CATECHOL, METHANE)),
    ("methoxyarene_demethoxylation", (GUAIACOL, H2), (PHENOL, METHANOL)),
    ("acetic_acid_ketonization", (ACETIC, ACETIC), (ACETONE, CO2, WATER)),
    ("aldehyde_decarbonylation", (FURFURAL,), (FURAN, CO)),
]

STEP = {s[0]: s for s in STEPS}


def canonical(smiles):
    return parse_molecule(smiles).canonical_smiles


def predictions_of(name, reactants):
    return ChemTransEngine([library.template(name)]).predict(list(reactants), top_k=20)


def products_of(name, reactants):
    return [sorted(m.canonical_smiles for m in p.products) for p in predictions_of(name, reactants)]


def atoms(pool):
    return atom_inventory([parse_molecule(s) for s in pool.elements()])


def pooled(species):
    """A Counter keyed by canonical SMILES."""
    pool = Counter()
    for smiles, count in species.items():
        pool[canonical(smiles)] += count
    return pool


def run(route, feed):
    """Run (times, step) rows from a pool; a step may only consume what is
    there. The order and the counts are the caller's, not the engine's."""
    pool = pooled(feed)
    for times, (name, reactants, products) in route:
        made = [canonical(s) for s in products]
        assert sorted(made) in products_of(name, reactants), name
        for _ in range(times):
            pool.subtract(canonical(s) for s in reactants)
            assert min(pool.values()) >= 0, f"{name} ran out of a reactant"
            pool.update(made)
    assert atoms(pooled(feed)) == atoms(+pool)
    return +pool


# ==========================================================================
# Every step
# ==========================================================================


@pytest.mark.parametrize("name,reactants,products", STEPS, ids=[s[0] for s in STEPS])
def test_every_step_gives_exactly_its_products(name, reactants, products):
    """One outcome, stereochemistry included, and every atom kept."""
    out = predictions_of(name, reactants)
    assert [sorted(m.canonical_smiles for m in p.products) for p in out] == [
        sorted(canonical(s) for s in products)
    ]
    assert out[0].validation.valid
    assert out[0].validation.atom_delta == {}


def test_every_template_of_the_family_is_exercised():
    assert sorted(s[0] for s in STEPS) == sorted(t.name for t in library.group("wood_pyrolysis"))


# ==========================================================================
# Routes
# ==========================================================================


def test_acetylated_xylan_to_furfural_and_acetone():
    """Wood vinegar and furfural from one feed. The acetyl group comes off by
    the standard set's `ester_hydrolysis`."""
    route = [
        (2, ("ester_hydrolysis", (ACETYL_XYLOBIOSE, WATER), (ACETIC, XYLOBIOSE))),
        (2, STEP["glycoside_hydrolysis"]),
        (4, ("pyranose_ring_opening", (XYLOPYRANOSE,), (XYLOSE,))),
        (4, STEP["pentose_to_furfural"]),
        (1, STEP["acetic_acid_ketonization"]),
    ]
    made = run(route, {ACETYL_XYLOBIOSE: 2, WATER: 4})
    assert made == pooled({FURFURAL: 4, ACETONE: 1, CO2: 1, WATER: 13})


def test_glucose_to_methanol_and_carbon_monoxide():
    """Two retro-aldols cut six carbons into three glycolaldehydes, and each
    loses CO."""
    route = [
        (1, STEP["pyranose_ring_opening"]),
        (1, STEP["sugar_retro_aldol"]),
        (1, ("sugar_retro_aldol", (ERYTHROSE,), (GLYCOLALDEHYDE,) * 2)),
        (3, ("aldehyde_decarbonylation", (GLYCOLALDEHYDE,), (METHANOL, CO))),
    ]
    assert run(route, {GLUCOPYRANOSE: 1}) == pooled({METHANOL: 3, CO: 3})


# ==========================================================================
# What the patterns tell apart
# ==========================================================================


@pytest.mark.parametrize(
    "name,accepted,refused",
    [
        # Xylan has no CH2OH to close the 1,6 bridge with.
        ("cellulose_transglycosylation", (CELLOBIOSE,), (XYLOBIOSE,)),
        # Levoglucosan's anomeric oxygens are both in rings.
        ("glycoside_hydrolysis", (CELLOBIOSE, WATER), (LEVOGLUCOSAN, WATER)),
        # A glycoside has no free anomeric OH, so it cannot open.
        ("pyranose_ring_opening", (GLUCOPYRANOSE,), (LEVOGLUCOSAN,)),
        ("pentose_to_furfural", (XYLOSE,), (GLUCOSE,)),
        ("hexose_to_hmf", (GLUCOSE,), (XYLOSE,)),
        # The ring form has no aldehyde.
        ("sugar_retro_aldol", (GLUCOSE,), (GLUCOPYRANOSE,)),
        # A methyl ether on an aromatic ring only.
        ("methoxyarene_demethylation", (GUAIACOL, H2), ("CCOC", H2)),
    ],
)
def test_a_near_miss_substrate_is_refused(name, accepted, refused):
    """Control first. These are restrictions a curator wrote into the
    SMARTS, not selectivity the engine derived."""
    assert products_of(name, accepted)
    assert products_of(name, refused) == []


def test_a_longer_chain_is_cut_at_either_linkage():
    """The pattern matches a linkage, not cellobiose. Cellotriose has two,
    and nothing prefers one."""
    cellotriose = (
        "OC[C@H]1O[C@@H](O[C@H]2[C@H](O)[C@@H](O)[C@H](O[C@H]3[C@H](O)"
        "[C@@H](O)[C@H](O)O[C@@H]3CO)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@@H]1O"
    )
    out = predictions_of("cellulose_transglycosylation", (cellotriose,))
    assert len(out) == 2
    assert all(p.validation.valid for p in out)
    assert (
        sum(canonical(LEVOGLUCOSAN) in {m.canonical_smiles for m in p.products} for p in out) == 1
    )


# ==========================================================================
# What the templates cannot say
# ==========================================================================


def test_nothing_chooses_between_competing_fates():
    """Open-chain glucose dehydrates, fragments or loses CO, and guaiacol
    gives methane or methanol. In a reactor temperature and ash decide; here
    every outcome is returned."""
    engine = ChemTransEngine(library.group("wood_pyrolysis"))
    assert {p.template_name for p in engine.predict([GLUCOSE], top_k=20)} == {
        "hexose_to_hmf",
        "sugar_retro_aldol",
        "aldehyde_decarbonylation",
    }
    assert {p.template_name for p in engine.predict([GUAIACOL, H2], top_k=20)} == {
        "methoxyarene_demethylation",
        "methoxyarene_demethoxylation",
    }


def test_charring_is_the_limit_and_says_so_only_in_its_notes():
    """All six carbons become char, which no real run does. The validation
    report has nothing to say about a yield."""
    charring = library.template("levoglucosan_charring")
    assert "not a yield" in charring.notes
    report = predictions_of(charring.name, (LEVOGLUCOSAN,))[0].validation
    assert report.valid
    assert report.warnings == [] and report.errors == []
