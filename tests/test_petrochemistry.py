"""Petrochemistry: a refinery, from crude fractions to blendstock.

    crack       C6H14 -> C3H6 + C3H8        C4H10 + H2 -> 2 C2H6
    reform      C6H12 -> C6H6 + 3 H2        C7H16 -> C7H8 + 4 H2
    rearrange   n-C4H10 -> i-C4H10          i-C4H10 + i-C4H8 -> C8H18
    clean up    C4H4S + 4 H2 -> C4H10 + H2S     2 H2S + SO2 -> 3 S + 2 H2O

What this family adds over the rest of the suite is the hydrocarbon chain,
and with it a limitation the other families do not have: a refinery feed is
a mixture over a carbon-number range, while a SMARTS matches one motif. Half
these templates are written out atom by atom and fire on one chain length
only; the cracking two are generic and fire at every internal position at
once.

The ring is the trap. `[CH2:1][CH2:2][CH2:3]` matches a cycloalkane as
readily as a chain, and breaking one ring bond leaves a single molecule, so
a template that writes two products duplicates its atoms. That is
`catalytic_cracking_ring_blind` in `library.DECOYS`, caught in
`tests/test_decoys.py`; the shipped templates carry `;!R`.

What is not here. Conditions: a reformer and an alkylation unit differ by
400 C and the templates do not. Mixtures: no cut, no boiling range, no
product slate. Mechanism: carbenium ions, acid sites, coking and
regeneration are all absent, and nothing ranks a cut by the octane it would
make. Hazards: HF alkylation and H2S carry the same generic caveat as an
esterification.
"""

import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import parse_molecule
from chemtrans.oxidation import analyze_redox

H2 = "[H][H]"
ETHANE = "CC"
PROPANE = "CCC"
BUTANE = "CCCC"
HEXANE = "CCCCCC"
HEPTANE = "CCCCCCC"
CYCLOHEXANE = "C1CCCCC1"
ISOBUTANE = "CC(C)C"
ISOBUTENE = "CC(C)=C"
METHANOL = "CO"
MTBE = "COC(C)(C)C"
THIOPHENE = "c1ccsc1"
HYDROGEN_SULFIDE = "S"
SULFUR_DIOXIDE = "O=S=O"

#: (template, reactants, products, oxidized, reduced, electrons)
CASES = [
    ("steam_cracking", [ETHANE], ["C=C", H2], ["C"], ["H"], 2),
    ("paraffin_dehydrogenation", [PROPANE], ["C=CC", H2], ["C"], ["H"], 2),
    ("catalytic_cracking", [HEXANE], ["C=CC", PROPANE], ["C"], ["C"], 1),
    ("hydrocracking", [BUTANE, H2], [ETHANE, ETHANE], ["H"], ["C"], 2),
    ("naphthene_dehydrogenation", [CYCLOHEXANE], ["c1ccccc1"] + [H2] * 3, ["C"], ["H"], 6),
    ("dehydrocyclization", [HEPTANE], ["Cc1ccccc1"] + [H2] * 4, ["C"], ["H"], 8),
    ("alkane_isomerization", [BUTANE], [ISOBUTANE], [], [], None),
    ("refinery_alkylation", [ISOBUTANE, ISOBUTENE], ["CC(C)CC(C)(C)C"], [], [], None),
    ("olefin_dimerization", ["C=C", "C=C"], ["C=CCC"], [], [], None),
    ("mtbe_etherification", [ISOBUTENE, METHANOL], [MTBE], [], [], None),
    ("thiol_hydrodesulfurization", ["CCS", H2], [ETHANE, HYDROGEN_SULFIDE], ["H"], ["C"], 2),
    (
        "thiophene_hydrodesulfurization",
        [THIOPHENE] + [H2] * 4,
        [BUTANE, HYDROGEN_SULFIDE],
        ["H"],
        ["C"],
        8,
    ),
    (
        "claus_process",
        [HYDROGEN_SULFIDE, HYDROGEN_SULFIDE, SULFUR_DIOXIDE],
        ["[S]"] * 3 + ["O"] * 2,
        ["S"],
        ["S"],
        4,
    ),
]
IDS = [f"{case[0]}:{case[1][0]}" for case in CASES]


def canonical(smiles):
    return sorted(parse_molecule(s).canonical_smiles for s in smiles)


def predict(template_name, reactants, top_k=10):
    engine = ChemTransEngine([library.template(template_name)])
    return engine.predict(reactants, top_k=top_k)


# --------------------------------------------------------------------------
# Every template, on the feed it is written for
# --------------------------------------------------------------------------


@pytest.mark.parametrize("name,reactants,products,oxidized,reduced,electrons", CASES, ids=IDS)
def test_every_template_gives_its_products_and_balances(
    name, reactants, products, oxidized, reduced, electrons
):
    """The products are what the process makes, nothing is created or lost,
    and the redox centres are the ones the textbook names. The first
    prediction is the one asserted; the cracking templates match at several
    positions and the rest match at one."""
    predictions = predict(name, reactants)
    assert predictions
    prediction = predictions[0]

    assert canonical(m.canonical_smiles for m in prediction.products) == canonical(products)
    assert prediction.validation.valid
    assert prediction.validation.atom_delta == {}
    assert any("hypothesis" in w for w in prediction.warnings)

    redox = analyze_redox(reactants, products)
    assert (redox.oxidized, redox.reduced, redox.electrons) == (oxidized, reduced, electrons)


def test_no_template_is_left_out_of_the_cases():
    assert {case[0] for case in CASES} == {t.name for t in library.group("petrochemistry")}


# --------------------------------------------------------------------------
# What the templates refuse: chain length, and the ring
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    "name,extra",
    [
        ("catalytic_cracking", []),
        ("hydrocracking", [H2]),
    ],
)
def test_cracking_does_not_open_a_ring(name, extra):
    """Control first: the chain cracks. `;!R` is what keeps the ring out, and
    without it the engine breaks a ring bond and writes one molecule as two --
    the `catalytic_cracking_ring_blind` decoy."""
    assert predict(name, [HEXANE] + extra)
    assert predict(name, [CYCLOHEXANE] + extra) == []


@pytest.mark.parametrize(
    "name,feed,other",
    [
        ("steam_cracking", ETHANE, PROPANE),
        ("dehydrocyclization", HEPTANE, HEXANE),
        ("alkane_isomerization", BUTANE, PROPANE),
        ("naphthene_dehydrogenation", CYCLOHEXANE, "CC1CCCCC1"),
        ("thiophene_hydrodesulfurization", THIOPHENE, "Cc1ccsc1"),
    ],
)
def test_a_written_out_chain_fires_on_that_feed_only(name, feed, other):
    """Control first: the feed the template was written for fires. A
    neighbouring one does not, and in four of these five cases the real
    process handles it anyway -- methylcyclohexane aromatizes, a substituted
    dibenzothiophene is what a 10 ppm sulfur limit is actually about. The
    refusal is the SMARTS being specific, not chemistry.
    """
    reactants = [H2] * 4 if name.endswith("desulfurization") else []
    assert predict(name, [feed] + reactants)
    assert predict(name, [other] + reactants) == []


def test_cracking_cuts_at_every_internal_position():
    """The generic template, which is the other failure mode: n-heptane gives
    three cuts at once and nothing says which a riser would favour."""
    products = {
        tuple(canonical(m.canonical_smiles for m in p.products))
        for p in predict("catalytic_cracking", [HEPTANE])
    }
    assert products == {("C=CC", BUTANE), ("C=CCC", PROPANE), ("C=CCCC", ETHANE)}


# --------------------------------------------------------------------------
# Sequences, and the one reversible template
# --------------------------------------------------------------------------


def test_crack_then_alkylate():
    """The gas the cracker makes is the alkylation feed: isobutane and
    isobutene out of the C4 cut combine into octane-100 reference fuel."""
    isobutane = predict("alkane_isomerization", [BUTANE])[0]
    assert ISOBUTANE in {m.canonical_smiles for m in isobutane.products}

    alkylate = predict("refinery_alkylation", [ISOBUTANE, ISOBUTENE])[0]
    assert [m.canonical_smiles for m in alkylate.products] == ["CC(C)CC(C)(C)C"]


def test_reform_then_desulfurize_gives_the_hydrogen_the_hydrotreater_spends():
    """A reformer's hydrogen is what hydrotreating runs on. The engine does
    not connect the two -- this test does the bookkeeping by hand."""
    made = sum(
        1
        for m in predict("naphthene_dehydrogenation", [CYCLOHEXANE])[0].products
        if m.canonical_smiles == H2
    )
    assert made == 3

    treated = predict("thiophene_hydrodesulfurization", [THIOPHENE] + [H2] * 4)[0]
    assert canonical(m.canonical_smiles for m in treated.products) == canonical(
        [BUTANE, HYDROGEN_SULFIDE]
    )


def test_mtbe_is_found_backwards():
    """The one reversible template: MTBE disconnects to isobutene and
    methanol, which is the cracking an MTBE unit runs when the isobutene is
    what is wanted."""
    engine = ChemTransEngine([library.template("mtbe_etherification")])
    routes = engine.synthesize([ISOBUTENE, METHANOL], MTBE, max_steps=1)

    assert len(routes) == 1
    assert routes[0].complete
    assert [s.template_name for s in routes[0].steps] == ["mtbe_etherification"]
