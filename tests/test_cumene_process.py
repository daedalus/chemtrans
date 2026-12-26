"""The cumene process: benzene and propene to phenol and acetone.

Almost all the world's phenol is made this way, and the acetone is a
co-product rather than waste -- the route only pays if both sell, which is
why a phenol plant's economics track the acetone price. Three steps:

    benzene + propene            ->  cumene
    cumene + O2                  ->  cumene hydroperoxide
    cumene hydroperoxide         ->  phenol + acetone

Each is one `ReactionTemplate` in `library.group("cumene_process")`, and the
tests below run them in sequence: the product of one step is parsed back and
handed to the next, so the chain is checked rather than asserted.

What this does not establish. The second step is a radical chain written as a
single graph edit -- no initiation, no chain carriers, no selectivity for the
tertiary benzylic C-H beyond the SMARTS being written for that carbon. The
third is an aryl migration to electron-deficient oxygen followed by
hydrolysis, also collapsed into one edit. Nothing here says the steps run,
and the hydroperoxide is shock-sensitive: this is not a procedure.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate, library

BENZENE = "c1ccccc1"
PROPENE = "C=CC"
OXYGEN = "O=O"
CUMENE = "CC(C)c1ccccc1"
HYDROPEROXIDE = "CC(C)(OO)c1ccccc1"
PHENOL = "Oc1ccccc1"
ACETONE = "CC(C)=O"


def engine_for(name: str) -> ChemTransEngine:
    """One step's engine. `template()` hands out a fresh copy, which matters
    because ReactionTemplate is mutable."""
    return ChemTransEngine([library.template(name)])


def products_of(name: str, reactants: list[str]) -> list[str]:
    predictions = engine_for(name).predict(reactants, top_k=10)
    assert predictions, f"{name} matched nothing on {reactants}"
    return sorted(m.canonical_smiles for m in predictions[0].products)


# --------------------------------------------------------------------------
# The three steps
# --------------------------------------------------------------------------

def test_the_family_is_three_steps():
    names = [t.name for t in library.group("cumene_process")]
    assert names == ["cumene_alkylation", "cumene_autoxidation",
                     "hock_cleavage"]


def test_alkylation_gives_cumene_and_not_the_linear_isomer():
    """Markovnikov: the ring ends up on the middle carbon. The SMARTS fixes
    that, so this test checks the template was written the way it was
    intended, not that the engine derived the regiochemistry."""
    assert products_of("cumene_alkylation", [BENZENE, PROPENE]) == [CUMENE]
    assert "CCCc1ccccc1" not in products_of("cumene_alkylation",
                                           [BENZENE, PROPENE])


def test_autoxidation_attacks_the_tertiary_benzylic_carbon():
    assert products_of("cumene_autoxidation", [CUMENE, OXYGEN]) == [HYDROPEROXIDE]


def test_cleavage_gives_phenol_and_acetone():
    assert products_of("hock_cleavage", [HYDROPEROXIDE]) == sorted(
        [ACETONE, PHENOL])


# --------------------------------------------------------------------------
# The chain: each step's own product feeds the next
# --------------------------------------------------------------------------

def test_the_three_steps_chain_from_benzene_to_phenol():
    """Nothing is re-typed between steps: what comes out of one engine goes
    into the next, so a template that produced the right molecule written
    differently would fail here."""
    cumene = products_of("cumene_alkylation", [BENZENE, PROPENE])
    assert cumene == [CUMENE]

    hydroperoxide = products_of("cumene_autoxidation", cumene + [OXYGEN])
    assert hydroperoxide == [HYDROPEROXIDE]

    cleaved = products_of("hock_cleavage", hydroperoxide)
    assert cleaved == sorted([ACETONE, PHENOL])


def test_every_step_balances_and_conserves_charge():
    """All three are neutral and carry every atom across, which is unusual
    for this library: no spectator or leaving group is left out."""
    for name, reactants in [("cumene_alkylation", [BENZENE, PROPENE]),
                            ("cumene_autoxidation", [CUMENE, OXYGEN]),
                            ("hock_cleavage", [HYDROPEROXIDE])]:
        prediction = engine_for(name).predict(reactants, top_k=1)[0]
        assert prediction.validation.valid, name
        assert prediction.validation.net_charge == 0, name
        assert prediction.validation.atom_delta == {}, name


# --------------------------------------------------------------------------
# What the templates do not know
# --------------------------------------------------------------------------

def test_alkylation_offers_every_free_ring_position():
    """No directing effects: on toluene the template fires at each
    inequivalent CH, and the engine has no way to prefer para. Real
    Friedel-Crafts alkylation is also polyalkylating, which is why cumene
    plants run benzene in large excess -- none of that is represented."""
    predictions = engine_for("cumene_alkylation").predict(["Cc1ccccc1", PROPENE],
                                                         top_k=10)
    found = {tuple(sorted(m.canonical_smiles for m in p.products))
             for p in predictions}
    assert len(found) > 1


def test_autoxidation_does_not_require_a_benzylic_position():
    """The SMARTS asks for an aromatic neighbour, so it does refuse plain
    isobutane -- but it asks for nothing about the radical chain, and would
    fire just as readily on a substrate where autoxidation stops at the
    alcohol."""
    assert engine_for("cumene_autoxidation").predict(["CC(C)C", OXYGEN]) == []


def test_the_hydroperoxide_route_is_not_the_only_graph_edit_available():
    """A competing template that cleaves the same hydroperoxide to
    acetophenone and methanol balances and sanitizes exactly as well. The
    engine cannot tell it apart from the real rearrangement: both are graph
    edits, and only the curation says which one happens.
    """
    rival = ChemTransEngine([ReactionTemplate(
        name="hydroperoxide_cleavage_to_acetophenone",
        reaction_smarts="[c:1][C:2]([CH3:3])([CH3:4])[O:5][OH:6]"
                        ">>[c:1][C:2](=[O:5])[CH3:3].[CH3:4][OH:6]",
        reaction_class="rearrangement",
        evidence="hypothesis",
        confidence=0.1,
        notes="Not what the cumene process does; kept here to show the "
              "engine accepts it just the same.",
    )])
    prediction = rival.predict([HYDROPEROXIDE], top_k=1)[0]

    assert sorted(m.canonical_smiles for m in prediction.products) == \
        sorted(["CC(=O)c1ccccc1", "CO"])
    assert prediction.validation.valid
    assert prediction.validation.atom_delta == {}


def test_the_family_carries_conditions_that_no_code_reads():
    """Temperatures and catalysts are recorded on the templates as
    documentation. `predict` copies them into the prediction and nothing
    checks them against anything."""
    conditions = {t.name: t.conditions for t in library.group("cumene_process")}
    assert conditions["cumene_alkylation"]["catalyst"].startswith("zeolite")
    assert "temperature_C" in conditions["cumene_autoxidation"]

    prediction = engine_for("hock_cleavage").predict([HYDROPEROXIDE], top_k=1)[0]
    assert prediction.conditions["catalyst"] == "H2SO4 (dilute)"
