"""The general-purpose organic templates, beyond the catalogue replay.

`KNOWN_REACTIONS` records one reaction per template and
`tests/test_library.py` replays every entry, so the products and the
validation of each shipped template are already checked there. This file
covers what a replay cannot express:

  - the retro-aldol, which is the only reverse disconnection in the library
    that carries every atom back;
  - where a template fires and should not, which is a property of the SMARTS
    rather than of any one recorded reaction;
  - the two deliberate imbalances, and what validation says about them.

The templates these tests reach for are the second organic batch --
`grignard_addition` through `decarboxylation` -- but nothing here is
specific to when they were added.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, analyze_redox, library
from chemtrans.library import default_engine, standard_templates


def engine_for(name: str) -> ChemTransEngine:
    return ChemTransEngine([library.template(name)])


def products_of(name: str, reactants: list[str]) -> list[list[str]]:
    """Every distinct product set, so an over-matching template shows up."""
    return [sorted(m.canonical_smiles for m in p.products)
            for p in engine_for(name).predict(reactants, top_k=20)]


# --------------------------------------------------------------------------
# The retro-aldol
# --------------------------------------------------------------------------

def test_the_aldol_disconnects_back_to_one_starting_material():
    """Acetaldehyde with itself, found backwards: the only route in the
    library where the target's every atom comes from the one reagent."""
    routes = engine_for("aldol_addition").synthesize(
        ["CC=O"], "CC(O)CC=O", max_steps=2, top_k=5)

    assert routes
    best = routes[0]
    assert best.complete
    assert [s.template_name for s in best.steps] == ["aldol_addition"]
    assert sorted(m.canonical_smiles for m in best.steps[0].reactants) == \
        ["CC=O", "CC=O"]
    assert [m.canonical_smiles for m in best.starting_materials] == ["CC=O"]


def test_the_retro_aldol_is_the_forward_reaction_run_backwards():
    """Forward then backward on the same two molecules. If the two SMARTS
    ever disagree about which bond is made, this fails."""
    forward = products_of("aldol_addition", ["CC=O", "CC=O"])
    assert ["CC(O)CC=O"] in forward

    routes = engine_for("aldol_addition").synthesize(
        ["CC=O"], "CC(O)CC=O", max_steps=1, top_k=1)
    assert [m.canonical_smiles for m in routes[0].steps[0].products] == \
        ["CC(O)CC=O"]


# --------------------------------------------------------------------------
# Where the SMARTS draws its line
# --------------------------------------------------------------------------

def test_regression_the_aldol_does_not_fire_on_carboxylic_acids():
    """Acetic acid has a methyl next to a C=O, so a naive `[CH3][C]=[O]`
    matched it and the aldol fired on acetic acid with itself to give a
    geminal diol -- which `explore` duly reported as a discovery. The
    carbonyl carbon is now written as what it is not: an acid, ester or
    amide carbon.

    The control is in the same test: the aldehyde and the ketone still
    match. A pattern that rejected everything would satisfy the first half
    alone.
    """
    assert products_of("aldol_addition", ["CC(=O)O", "CC(=O)O"]) == []
    assert products_of("aldol_addition", ["CC(=O)OC", "CC(=O)OC"]) == []
    assert products_of("aldol_addition", ["CC(=O)N", "CC(=O)N"]) == []

    assert ["CC(O)CC=O"] in products_of("aldol_addition", ["CC=O", "CC=O"])
    assert products_of("aldol_addition", ["CC(C)=O", "CC(C)=O"])


def test_regression_the_aldehyde_oxidation_does_not_fire_on_formic_acid():
    """Same pattern, same reason: formic acid is an aldehyde-looking carbon
    with an OH on it, and oxidising it to "carbonic acid" is not what the
    template is for. Acetaldehyde, the control, still oxidises."""
    assert products_of("aldehyde_oxidation", ["OC=O", "O"]) == []
    assert products_of("aldehyde_oxidation", ["CC=O", "O"]) == [["CC(=O)O"]]


def test_the_snar_template_fires_on_an_unactivated_ring():
    """Fluorobenzene does not undergo SNAr: without electron-withdrawing
    groups the Meisenheimer intermediate has nothing to stabilise it. The
    template cannot ask for activation, so it fires anyway, and the notes
    say so.

    Recorded as the limitation it is. If the template is ever tightened to
    require a nitro group, this test should be updated rather than deleted.
    """
    assert products_of("snar_methoxylation", ["Fc1ccccc1", "CO"]) == \
        [["COc1ccccc1", "F"]]
    assert "unactivated" in library.template("snar_methoxylation").notes


def test_aromatic_substitution_offers_every_free_position():
    """No directing effects anywhere in the library: on toluene, bromination
    returns several distinct product sets and the engine has no basis for
    preferring the ortho and para ones a real reaction gives."""
    found = products_of("aromatic_bromination", ["Cc1ccccc1", "BrBr"])
    assert len(found) > 1
    assert ["Br", "Cc1ccc(Br)cc1"] in found      # para, undistinguished


def test_decarboxylation_is_written_for_aliphatic_acids_only():
    """`[C][C](=[O])[OH]` asks for an aliphatic neighbour, so benzoic acid
    does not match even though it decarboxylates. A limit of the SMARTS, not
    a chemical claim."""
    assert products_of("decarboxylation", ["OC(=O)c1ccccc1"]) == []
    assert products_of("decarboxylation", ["CC(=O)O"]) == [["C", "O=C=O"]]


# --------------------------------------------------------------------------
# The deliberate imbalances
# --------------------------------------------------------------------------

def test_the_oxidations_are_short_two_hydrogens_on_purpose():
    """Neither oxidation writes its oxidant, so both lose two hydrogens.
    That is a warning and not an error -- an omitted spectator is curation --
    and the prediction is still valid."""
    for name, reactants in [("aldehyde_oxidation", ["CC=O", "O"]),
                            ("primary_alcohol_oxidation", ["CCO"])]:
        prediction = engine_for(name).predict(reactants, top_k=1)[0]
        assert prediction.validation.atom_delta == {"H": -2}, name
        assert prediction.validation.checks["atoms_conserved"] is False, name
        assert prediction.validation.checks["no_atoms_created"] is True, name
        assert prediction.validation.valid, name


def test_the_two_oxidation_templates_are_consecutive_steps():
    """`primary_alcohol_oxidation` stops at the aldehyde by construction;
    `aldehyde_oxidation` is the step it stops short of. Run one after the
    other and ethanol reaches acetic acid."""
    aldehyde = products_of("primary_alcohol_oxidation", ["CCO"])[0]
    assert aldehyde == ["CC=O"]
    assert products_of("aldehyde_oxidation", aldehyde + ["O"]) == [["CC(=O)O"]]


def test_the_cannizzaro_is_a_disproportionation_of_carbon():
    """One aldehyde carbon is oxidised to the carboxylate and the other
    reduced to the alcohol, so the element's totals cancel. `analyze_redox`
    reports the element as disproportionated and counts two electrons; the
    template itself only edits the graph."""
    report = analyze_redox(["O=Cc1ccccc1", "O=Cc1ccccc1", "[OH-]"],
                           ["O=C([O-])c1ccccc1", "OCc1ccccc1"])

    assert report.is_redox
    assert report.disproportionated == ["C"]
    assert report.electrons == 2


def test_the_michael_adduct_keeps_the_nucleophile_s_charge():
    """The product is the enolate, not the ketone: the proton that would
    neutralise it has to come from somewhere, and a template that invents
    one is a decoy."""
    prediction = engine_for("michael_addition").predict(
        ["C=CC=O", "[C-]#N"], top_k=1)[0]

    assert [m.canonical_smiles for m in prediction.products] == ["N#CCC=C[O-]"]
    assert prediction.validation.net_charge == -1
    assert prediction.validation.valid


def test_the_grignard_stops_at_the_alkoxide():
    """Same reasoning from the other direction: the alcohol needs a proton
    the reaction has not been given, so the template stops where the
    chemistry does, at the magnesium alkoxide."""
    products = products_of("grignard_addition", ["CC=O", "C[Mg]Br"])
    assert products == [["CC(C)[O][Mg][Br]"]]
    assert "CC(C)O" not in products[0]


# --------------------------------------------------------------------------
# The set as a whole
# --------------------------------------------------------------------------

def test_the_organic_set_covers_the_main_reaction_classes():
    """A coverage question, answered from the templates rather than from
    prose: every class named here has at least one template."""
    classes = {t.reaction_class for t in standard_templates()}
    for wanted in ["addition", "condensation", "substitution", "oxidation",
                   "reduction", "hydrolysis", "elimination", "cycloaddition",
                   "cross_coupling", "acid_base",
                   "electrophilic_aromatic_substitution"]:
        assert wanted in classes, wanted


def test_the_default_engine_still_loads_every_shipped_template():
    """The organic set grew; `default_engine()` is still exactly it."""
    assert {t.name for t in default_engine().templates} == \
        {t.name for t in standard_templates()}
    assert len(standard_templates()) >= 30
