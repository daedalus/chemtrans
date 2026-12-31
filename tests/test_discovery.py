"""The reaction discovery module.

`explore` is forward search where `synthesize` is backward search: it applies
the library to every combination of a set of substrates and reports what
comes out. The tests below pin the enumeration semantics, the filtering, and
-- at the end -- the limit of what filtering can do.
"""
import json
import pathlib
import subprocess
import sys

import pytest

pytest.importorskip("rdkit")

from chemtrans import (
    KNOWN_REACTIONS,
    TRIAGE_CRITERIA,
    ChemTransEngine,
    ReactionTemplate,
    default_engine,
    explore,
    find_gaps,
    render_report,
    summarize,
    template,
    triage,
    triage_report,
)
from chemtrans import library as shipped_library

# All four ship in the package; imported rather than restated so the two
# cannot drift apart. BAD_REDUCTION produces two hydrogens from nowhere and
# is registered as a decoy, which is why it is reachable by name at all.
ESTERIFICATION = template("fischer_esterification")

# The imine template as it shipped until it was fixed: a bare `[C]=[O]`, so it
# matches an acid's, an ester's and an amide's carbonyl as well as an
# aldehyde's. Kept here and not shipped, because it is the package's worked
# example of a finding that passes every conservation check and is still
# wrong. The shipped `imine_formation` takes aldehydes and ketones only
# (`tests/test_library.py`).
IMINE_FORMATION = ReactionTemplate(
    name="imine_formation",
    reaction_smarts="[C:1]=[O:2].[NH2:3][C:4]>>[C:1]=[N:3][C:4].[OH2:2]",
    reaction_class="condensation",
    evidence="literature", confidence=0.5)

DEHYDRATION = template("alcohol_dehydration")

# The right answer to acetic acid + methylamine, written here rather than
# shipped: the imine template's wrong answer needs something to be compared
# with.
AMIDE_FORMATION = ReactionTemplate(
    name="amide_formation",
    reaction_smarts="[C:1](=[O:2])[OH:3].[NH2:4][C:5]"
                    ">>[C:1](=[O:2])[N:4][C:5].[OH2:3]",
    reaction_class="condensation",
    evidence="literature", confidence=0.5)

PARAFFIN_DEHYDROGENATION = template("paraffin_dehydrogenation")

BAD_REDUCTION = template("reduction_without_a_reductant")

ACETIC_ACID = "CC(=O)O"
ETHANOL = "CCO"
ACETALDEHYDE = "CC=O"
METHYLAMINE = "CN"
METHANOL = "CO"
#: As `tests/test_sugars.py` writes them: open-chain D-glucose and the
#: pyranose. Used here only for a carbonyl with many hydroxyls beside it.
GLUCOSE = "OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O"
GLUCOPYRANOSE = "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O"


def library():
    return ChemTransEngine([ESTERIFICATION, IMINE_FORMATION])


# ==========================================================================
# What it finds
# ==========================================================================

def test_explore_finds_what_a_substrate_set_can_make():
    found = explore(library(), [ACETIC_ACID, ETHANOL], max_reactants=2)
    assert found
    products = {tuple(sorted(m.canonical_smiles for m in d.products))
                for d in found}
    assert ("CCOC(C)=O", "O") in products        # ethyl acetate + water


def test_a_molecule_can_react_with_another_copy_of_itself():
    """Combinations allow repetition, so self-reaction is reachable: two
    acetic acids give the anhydride. A chemist scanning a shelf by hand
    tends to miss these."""
    found = explore(library(), [ACETIC_ACID], max_reactants=2)
    products = {tuple(sorted(m.canonical_smiles for m in d.products))
                for d in found}
    assert ("CC(=O)OC(C)=O", "O") in products


def test_orderings_are_tried_but_reported_once():
    """A reaction SMARTS matches its reactant templates positionally, so
    both orderings have to be attempted. The caller should still see one
    finding, not two."""
    found = explore(library(), [ACETIC_ACID, ETHANOL], max_reactants=2)
    keys = [d.key for d in found]
    assert len(keys) == len(set(keys))
    esterifications = [d for d in found
                       if d.template_name == "fischer_esterification"
                       and {m.canonical_smiles for m in d.reactants} ==
                       {ACETIC_ACID, "CCO"}]
    assert len(esterifications) == 1


def test_single_reactant_templates_are_found_at_max_reactants_one():
    found = explore(ChemTransEngine([DEHYDRATION]), [ETHANOL], max_reactants=1)
    assert found
    assert found[0].template_name == "alcohol_dehydration"
    assert sorted(m.canonical_smiles for m in found[0].products) == ["C=C", "O"]


def test_a_template_that_does_nothing_is_not_a_discovery():
    """An application returning its own inputs is discarded, the same guard
    the retrosynthesis search applies."""
    noop = ReactionTemplate(
        name="noop", reaction_smarts="[C:1][O:2]>>[C:1][O:2]",
        evidence="hypothesis", confidence=0.2)
    assert explore(ChemTransEngine([noop]), [ETHANOL], max_reactants=1) == []


# ==========================================================================
# Reach: a template of any arity, from a shelf that holds its reactants
# ==========================================================================

def test_every_known_reaction_is_reachable_from_its_own_shelf():
    """The reachability claim, checked against the data the library already
    records rather than against a hand-picked shelf.

    `explore` enumerates combinations up to `max_reactants`, so before the
    per-template enumeration a template consuming three molecules could not
    be reached at the default of two: `nitrile_hydrolysis` and `cannizzaro`
    were invisible to discovery however the shelf was written, and raising
    `max_reactants` to reach them costs `len(shelf) ** 3`.
    """
    engine = ChemTransEngine(shipped_library.all_templates())
    unreachable = [
        known.template_name for known in KNOWN_REACTIONS
        if known.template_name not in
        {d.template_name for d in explore(engine, list(known.reactants))}
    ]
    assert unreachable == []


def test_a_ten_reactant_template_is_reached_from_a_four_substrate_shelf():
    """Aqua regia: gold, nitrate, four protons and four chlorides, ten
    reactant templates over a pool of four distinct molecules. Enumerating
    the pool to depth ten is 1,398,100 combinations and is refused; matching
    each reactant pattern against the shelf first leaves one candidate.
    """
    shelf = ["[Au]", "[N+](=O)([O-])[O-]", "[H+]", "[Cl-]"]
    engine = ChemTransEngine([template("aqua_regia_dissolution")])

    found = explore(engine, shelf)
    assert [d.template_name for d in found] == ["aqua_regia_dissolution"]
    assert sorted(m.canonical_smiles for m in found[0].products) == \
        ["O", "O", "[Cl][Au-]([Cl])([Cl])[Cl]", "[N]=O"]

    # The exhaustive route to the same finding, refused for its size.
    with pytest.raises(ValueError, match="1398100 combinations"):
        explore(engine, shelf, max_reactants=10)


def test_the_per_template_enumeration_can_be_turned_off():
    """`guided=False` is the old enumeration exactly: combinations of the
    pool up to `max_reactants` and nothing else. Kept because it is the
    honest answer to "what does a flat sweep of this shelf find?", and
    because the two together pin what the per-template pass adds."""
    engine = default_engine()
    shelf = ["CC#N", "O"]

    assert "nitrile_hydrolysis" in \
        {d.template_name for d in explore(engine, shelf)}
    assert "nitrile_hydrolysis" not in \
        {d.template_name for d in explore(engine, shelf, guided=False)}


def test_a_template_no_substrate_matches_costs_nothing():
    """The cheap check before the expensive one: a reactant pattern with no
    match on the shelf rules the template out before any reaction runs, so a
    library full of templates the shelf cannot feed is not a bound problem.
    """
    engine = ChemTransEngine([template("aqua_regia_dissolution")])
    assert explore(engine, ["CCO", "CC(=O)O"]) == []


def test_the_per_template_enumeration_refuses_rather_than_truncating():
    """The same contract as the flat sweep, counted separately because the
    two enumerations have different sizes: four hydroxy aldehydes fill all
    three of the acetal's positions, which is 64 candidates where the flat
    sweep of the same shelf is 20 combinations. A budget between the two is
    refused with the size rather than quietly dropping candidates."""
    engine = ChemTransEngine([template("acetal_formation")])
    shelf = ["OCC=O", "OCCC=O", "OCCCC=O", "CC(O)C=O"]

    with pytest.raises(ValueError) as excinfo:
        explore(engine, shelf, max_combinations=40)
    message = str(excinfo.value)
    assert "64 candidate reactant sets" in message
    assert "max_combinations" in message
    assert "guided=False" in message

    # Under the same budget, the flat sweep alone is 20 and runs.
    assert explore(engine, shelf, max_combinations=40, guided=False) == []
    assert explore(engine, shelf, max_combinations=200)


def test_regression_guided_bound_is_checked_before_expanding(monkeypatch):
    """The per-template product can be enormous; its budget is checked from
    the position sizes before any candidate tuple is built."""
    import chemtrans.discovery as discovery_module

    def refuse(*args, **kwargs):
        raise AssertionError("the guided product was expanded despite its size")

    monkeypatch.setattr(discovery_module, "_tuples", refuse)
    engine = ChemTransEngine([template("acetal_formation")])
    shelf = ["OCC=O", "OCCC=O", "OCCCC=O", "CC(O)C=O"]
    with pytest.raises(ValueError, match="64 candidate reactant sets"):
        explore(engine, shelf, max_combinations=40)


# ==========================================================================
# Filtering
# ==========================================================================

def test_invalid_applications_are_filtered_out_by_default():
    """The mass balance and charge checks do the work: a reduction with no
    reductant conjures two hydrogens and never reaches the caller."""
    engine = ChemTransEngine([BAD_REDUCTION])
    assert explore(engine, ["CC(C)=O"], max_reactants=1) == []

    unfiltered = explore(engine, ["CC(C)=O"], max_reactants=1,
                         require_valid=False)
    assert unfiltered
    assert not unfiltered[0].validation.valid
    assert unfiltered[0].validation.atom_delta == {"H": 2}


def test_require_valid_false_is_how_you_find_a_broken_template():
    """Which is the point of the switch: the filtered view is for using a
    library, the unfiltered view is for debugging one."""
    engine = ChemTransEngine([ESTERIFICATION, BAD_REDUCTION])
    valid_only = explore(engine, [ACETIC_ACID, ETHANOL, "CC(C)=O"],
                         max_reactants=2)
    everything = explore(engine, [ACETIC_ACID, ETHANOL, "CC(C)=O"],
                         max_reactants=2, require_valid=False)
    assert len(everything) > len(valid_only)
    assert all(d.validation.valid for d in valid_only)
    assert any(not d.validation.valid for d in everything)
    assert {d.template_name for d in valid_only} == {"fischer_esterification"}


# ==========================================================================
# Novelty is bookkeeping, not chemistry
# ==========================================================================

def test_novelty_is_measured_against_the_declared_known_set():
    found = explore(library(), [ACETIC_ACID, ETHANOL], max_reactants=2,
                    known=[ACETIC_ACID, ETHANOL, "CCOC(C)=O", "O",
                           "CC(=O)OC(C)=O", "CCOCC"])
    assert found
    assert all(not d.novel for d in found)       # everything was already known


def test_by_default_the_substrates_are_what_is_known():
    """So a transformation that merely shuffles the inputs is not reported
    as a find."""
    found = explore(library(), [ACETIC_ACID, ETHANOL], max_reactants=2)
    assert any(d.novel for d in found)
    ester = next(d for d in found
                 if "CCOC(C)=O" in {m.canonical_smiles for m in d.products})
    assert ester.novel


def test_novel_only_drops_the_rest():
    substrates = [ACETIC_ACID, ETHANOL]
    known = [ACETIC_ACID, ETHANOL, "CCOC(C)=O", "O", "CC(=O)OC(C)=O"]
    assert explore(library(), substrates, max_reactants=2, known=known,
                   novel_only=True) == []
    assert explore(library(), substrates, max_reactants=2, known=known)


# ==========================================================================
# Bounds
# ==========================================================================

def test_the_enumeration_refuses_rather_than_truncating():
    """An answer to "is there anything here?" that stopped early without
    saying so would be worse than no answer."""
    with pytest.raises(ValueError) as excinfo:
        explore(library(), [ACETIC_ACID, ETHANOL, ACETALDEHYDE, METHYLAMINE],
                max_reactants=3, max_combinations=10)
    message = str(excinfo.value)
    assert "84 combinations" in message          # 4 + 16 + 64
    assert "max_combinations" in message


def test_duplicate_substrates_are_collapsed_before_counting():
    """The same molecule given twice, or spelled two ways, is one
    substrate."""
    found = explore(library(), [ETHANOL, "OCC", ACETIC_ACID],
                    max_reactants=2, max_combinations=6)
    assert found                                  # 2 + 4 = 6, within budget


@pytest.mark.parametrize("kwargs", [
    {"max_reactants": 0}, {"per_combination": 0},
])
def test_nonsensical_bounds_are_rejected(kwargs):
    with pytest.raises(ValueError):
        explore(library(), [ETHANOL], **kwargs)


def test_an_empty_substrate_list_finds_nothing():
    assert explore(library(), [], max_reactants=2) == []


# ==========================================================================
# Reporting
# ==========================================================================

def test_summarize_counts_without_overclaiming():
    found = explore(library(), [ACETIC_ACID, ETHANOL], max_reactants=2)
    report = summarize(found)
    assert report["total"] == len(found)
    assert report["novel"] == sum(1 for d in found if d.novel)
    assert sum(report["by_template"].values()) == len(found)
    assert "CCOC(C)=O" in report["products"]
    assert any("not evidence that the reaction occurs" in l
               for l in report["limitations"])
    assert any("not chemically novel" in l for l in report["limitations"])


def test_a_discovery_serializes():
    found = explore(library(), [ACETIC_ACID, ETHANOL], max_reactants=2)
    as_dict = found[0].to_dict()
    assert as_dict["template_name"]
    assert as_dict["validation"]["valid"] is True
    assert as_dict["validation"]["atom_delta"] == {}
    assert isinstance(as_dict["products"], list)
    assert any("graph-level hypothesis" in w for w in as_dict["warnings"])


def test_find_gaps_reports_what_the_library_cannot_reach():
    gaps = find_gaps(library(), [
        ([ACETIC_ACID, ETHANOL], "CCOC(C)=O"),      # reachable
        ([ACETIC_ACID, ETHANOL], "c1ccccc1"),       # not
    ])
    assert gaps[0]["reachable"] is True
    assert gaps[0]["templates"] == ["fischer_esterification"]
    assert gaps[1]["reachable"] is False
    assert gaps[1]["templates"] == []


# ==========================================================================
# The limit of filtering
# ==========================================================================

def test_filtering_removes_broken_bookkeeping_not_bad_chemistry():
    """The honest boundary of this module.

    The loose imine template matches any C=O, including the carbonyl of a
    carboxylic acid, so exploring acetic acid with methylamine "discovers"
    an imine from a reaction that in fact gives an amide. Charge is
    conserved, every atom is accounted for, and validation is content. The
    filter removes results that break conservation laws; it cannot remove
    results that obey them and are still wrong.
    """
    found = explore(library(), [ACETIC_ACID, METHYLAMINE], max_reactants=2)
    suspect = [d for d in found if d.template_name == "imine_formation"
               and ACETIC_ACID in {m.canonical_smiles for m in d.reactants}]
    assert suspect                                # it is reported
    assert suspect[0].validation.valid            # and it passes every check
    assert suspect[0].validation.atom_delta == {}
    assert suspect[0].validation.net_charge == 0
    # The only thing warning the reader is the standing caveat.
    assert any("graph-level hypothesis" in w for w in suspect[0].warnings)


# ==========================================================================
# Triage: a reading order, not a verdict
# ==========================================================================

# A shelf entry with an unspecified substituent. A template cannot conjure a
# wildcard -- that is an atom appearing, which fails validation outright --
# so the only wildcard triage ever sees came in with a substrate.
WILDCARD_ALCOHOL = "*CCO"


def test_triage_ranks_the_clean_novel_finding_first():
    found = explore(library(), [ACETIC_ACID, ETHANOL], max_reactants=2)
    ranked = triage(found)
    assert ranked
    assert ranked[0].score == 1.0
    assert ranked[0].unmet == []
    assert "CCOC(C)=O" in {m.canonical_smiles
                           for m in ranked[0].discovery.products}
    # Descending, so the list reads top to bottom.
    assert [t.score for t in ranked] == sorted((t.score for t in ranked),
                                               reverse=True)


def test_the_score_is_the_fraction_of_criteria_met():
    """And `met` plus `unmet` names every one of them, so the arithmetic is
    visible rather than asserted."""
    found = explore(library(), [ACETIC_ACID, ETHANOL, METHYLAMINE],
                    max_reactants=2)
    for item in triage(found):
        assert sorted(item.met + item.unmet) == sorted(TRIAGE_CRITERIA)
        assert item.score == len(item.met) / len(TRIAGE_CRITERIA)


def test_a_hypothesis_template_ranks_below_a_literature_one():
    """The control: the same reaction, the same products, one curated
    difference. Nothing else may move the rank."""
    literature = ReactionTemplate(
        name="cited", reaction_smarts=ESTERIFICATION.reaction_smarts,
        reaction_class="condensation", evidence="literature", confidence=0.6)
    guess = ReactionTemplate(
        name="guessed", reaction_smarts=ESTERIFICATION.reaction_smarts,
        reaction_class="condensation", evidence="hypothesis", confidence=0.6)
    found = explore(ChemTransEngine([literature, guess]),
                    [ACETIC_ACID, ETHANOL], max_reactants=2)
    ranked = {t.discovery.template_name: t for t in triage(found)}
    assert ranked["cited"].score > ranked["guessed"].score
    assert "curated_transformation" in ranked["cited"].met
    assert "curated_transformation" in ranked["guessed"].unmet


def test_a_wildcard_product_loses_exactly_one_criterion():
    """Underspecification is scored once. The accompanying criteria are
    asserted unchanged, so a later rewrite of the warning text cannot
    quietly charge for it twice."""
    found = explore(library(), [ACETIC_ACID, WILDCARD_ALCOHOL],
                    max_reactants=2)
    item = next(t for t in triage(found)
                if any("*" in m.canonical_smiles
                       for m in t.discovery.products))
    assert "fully_specified" in item.unmet
    assert "atoms_accounted" in item.met
    assert "novel_product" in item.met


def test_invalid_findings_are_dropped_rather_than_ranked_low():
    """A result that breaks conservation of matter is not worth reading
    whatever else is true of it. The control is the same run filtered: the
    valid findings survive triage unchanged."""
    engine = ChemTransEngine([ESTERIFICATION, BAD_REDUCTION])
    substrates = [ACETIC_ACID, ETHANOL, "CC(C)=O"]
    everything = explore(engine, substrates, max_reactants=2,
                         require_valid=False)
    assert any(not d.validation.valid for d in everything)
    ranked = triage(everything)
    assert ranked
    assert all(t.discovery.validation.valid for t in ranked)
    assert {t.discovery.key for t in ranked} == {
        d.key for d in explore(engine, substrates, max_reactants=2)}


def test_min_score_keeps_only_the_findings_that_meet_enough():
    # DEHYDRATION drops water, so its findings lose `atoms_accounted` and
    # score below 1.0; without it every finding here is perfect and the
    # filter would have nothing to remove.
    found = explore(ChemTransEngine([ESTERIFICATION, DEHYDRATION]),
                    [ACETIC_ACID, ETHANOL], max_reactants=2)
    perfect = triage(found, min_score=1.0)
    assert perfect
    assert all(t.score == 1.0 for t in perfect)
    assert len(perfect) < len(triage(found))
    assert triage(found, min_score=0.0) == triage(found)


@pytest.mark.parametrize("min_score", [-0.1, 1.1])
def test_a_nonsensical_min_score_is_rejected(min_score):
    with pytest.raises(ValueError):
        triage([], min_score=min_score)


def test_triage_of_nothing_is_nothing():
    assert triage([]) == []


def test_the_order_is_stable_across_runs():
    """Ties on score are broken by confidence and then the deduplication
    key, so a report does not reshuffle between runs."""
    found = explore(library(), [ACETIC_ACID, ETHANOL, METHYLAMINE],
                    max_reactants=2)
    once = [t.discovery.key for t in triage(found)]
    twice = [t.discovery.key for t in triage(list(reversed(found)))]
    assert once == twice


# ==========================================================================
# The sense check
# ==========================================================================

def test_an_unstable_product_costs_one_criterion():
    """`paraffin_dehydrogenation` is written for alkanes and matches ethanol,
    giving vinyl alcohol. It balances and cites literature, so before the
    sense check it scored 1.0. It is an enol, so it now scores 6/7 -- one
    criterion short of all seven."""
    found = explore(ChemTransEngine([PARAFFIN_DEHYDROGENATION]), [ETHANOL],
                    max_reactants=1)
    (item,) = triage(found)
    assert {m.canonical_smiles for m in item.discovery.products} == {
        "C=CO", "[H][H]"}
    assert item.unmet == ["stable_products"]
    assert item.score == pytest.approx(6 / 7)
    assert item.concerns == {"C=CO": ["enol"]}


def test_a_finding_with_stable_products_has_no_concerns():
    found = explore(library(), [ACETIC_ACID, ETHANOL], max_reactants=2)
    ranked = triage(found)
    assert any("stable_products" in t.met for t in ranked)
    for item in ranked:
        if "stable_products" in item.met:
            assert item.concerns == {}


def test_only_products_are_judged_not_reactants():
    """The shelf is the caller's. An enol on the shelf is not a concern; an
    enol the library makes is. This template turns the enol into the
    aldehyde: the reactant is the unstable one, the product is fine, and the
    finding meets every criterion that does not depend on literature."""
    tautomerisation = ReactionTemplate(
        name="keto_enol_tautomerisation",
        reaction_smarts="[CH2:1]=[CH:2][OH:3]>>[CH3:1][CH:2]=[O:3]",
        reaction_class="tautomerisation",
        evidence="literature", confidence=0.5)
    found = explore(ChemTransEngine([tautomerisation]), ["C=CO"],
                    max_reactants=1)
    (item,) = triage(found)
    assert [m.canonical_smiles for m in item.discovery.reactants] == ["C=CO"]
    assert [m.canonical_smiles for m in item.discovery.products] == ["CC=O"]
    assert item.concerns == {}
    assert "stable_products" in item.met


def test_concerns_survive_serialisation_and_rendering():
    found = explore(ChemTransEngine([PARAFFIN_DEHYDROGENATION]), [ETHANOL],
                    max_reactants=1)
    report = triage_report(found)
    assert report["findings"][0]["concerns"] == {"C=CO": ["enol"]}
    assert json.loads(json.dumps(report))["findings"][0]["concerns"]
    assert "concern: C=CO enol" in render_report(report)


def test_the_criterion_is_described_and_counted():
    assert "stable_products" in TRIAGE_CRITERIA
    found = explore(library(), [ACETIC_ACID, ETHANOL], max_reactants=2)
    report = triage_report(found)
    assert report["met_counts"]["stable_products"] == sum(
        1 for t in triage(found) if "stable_products" in t.met)


# ==========================================================================
# What triage cannot do
# ==========================================================================

def test_the_imine_from_an_acid_is_caught_by_its_imidic_acid():
    """The loose imine template matches any C=O, including a carboxylic acid's, so
    acetic acid and methylamine give the imine (wrong) and the amide (right).
    The wrong one is an imidic acid, a motif that collapses to the amide, so
    the sense check ranks it below the amide. Both once scored 1.0."""
    engine = ChemTransEngine([IMINE_FORMATION, AMIDE_FORMATION])
    ranked = {t.discovery.template_name: t
              for t in triage(explore(engine, [ACETIC_ACID, METHYLAMINE],
                                      max_reactants=2))}
    assert ranked["amide_formation"].score == 1.0
    assert ranked["imine_formation"].unmet == ["stable_products"]
    assert ranked["imine_formation"].concerns == {"CN=C(C)O": ["imidic_acid"]}


def test_the_wrong_reaction_scores_as_high_as_the_right_one():
    """The boundary, and the reason the word "breakthrough" is not used
    anywhere in this module. This template moves the methyl group from the
    amine onto the acid's oxygen, giving methyl acetate and ammonia. It
    balances and every product is stable, so it meets every criterion --
    as the amide does. Triage orders reading; it does not know which one is
    chemistry, and the sense check only sees unstable products."""
    engine = ChemTransEngine([AMIDE_FORMATION, ReactionTemplate(
        name="methyl_transfer_to_acid",
        reaction_smarts="[C:1](=[O:2])[OH:3].[NH2:4][CH3:5]"
                        ">>[C:1](=[O:2])[O:3][CH3:5].[NH3:4]",
        reaction_class="substitution",
        evidence="literature", confidence=0.5)])
    found = explore(engine, [ACETIC_ACID, METHYLAMINE], max_reactants=2)
    ranked = {t.discovery.template_name: t.score for t in triage(found)}
    assert ranked["methyl_transfer_to_acid"] == ranked["amide_formation"] == 1.0
    wrong = next(d for d in found
                 if d.template_name == "methyl_transfer_to_acid")
    assert "COC(C)=O" in {m.canonical_smiles for m in wrong.products}


# ==========================================================================
# Reporting
# ==========================================================================

def test_undistinguished_regiochemistry_is_a_criterion_and_a_control():
    """The criterion that gives the score something to say.

    Four of the other six are met by 98% or more of any real sweep, and two
    of those by every finding, so on the cross-shelf union 74% of findings
    scored 1.0 and the score ordered almost nothing. This one splits them:
    a reactant set the template had one way to act on, against one it had
    25 ways to act on because a sugar has five hydroxyls and the library
    has no regioselectivity.

    Both halves are here. A template with one way to act must still meet
    it, or the criterion would just be a tax on three-reactant templates.
    """
    engine = ChemTransEngine([shipped_library.template("acetal_formation")])
    many = explore(engine, ["CC=O", GLUCOSE, GLUCOPYRANOSE], max_reactants=2)
    assert len({t.discovery.outcomes for t in triage(many)}) > 1
    ambiguous = [t for t in triage(many) if t.discovery.outcomes > 1]
    assert ambiguous
    for item in ambiguous:
        assert "unambiguous_outcome" in item.unmet

    # The control: one carbonyl, one alcohol, one way to act.
    one = explore(engine, ["CC=O", "CO"], max_reactants=2)
    assert one
    for item in triage(one):
        assert item.discovery.outcomes == 1
        assert "unambiguous_outcome" in item.met


def test_the_criterion_moves_an_ambiguous_finding_below_a_clean_one():
    """What the criterion is for. Two findings that meet every other
    criterion are no longer tied: the one whose reactant set gave a single
    product is read first."""
    engine = ChemTransEngine([shipped_library.template("acetal_formation")])
    found = explore(engine, ["CC=O", "CO", GLUCOPYRANOSE], max_reactants=2)
    ranked = triage(found)
    clean = [t for t in ranked if t.discovery.outcomes == 1]
    ambiguous = [t for t in ranked if t.discovery.outcomes > 1]
    assert clean and ambiguous
    assert min(t.score for t in clean) > max(t.score for t in ambiguous)
    assert ranked.index(clean[0]) < ranked.index(ambiguous[0])


def test_a_hand_built_discovery_counts_as_unambiguous():
    """`outcomes` defaults to 1, so a `Discovery` made outside `explore` --
    every one in these tests, and anything a caller builds -- is not
    penalised for a count nobody recorded."""
    found = explore(ChemTransEngine([ESTERIFICATION]),
                    [ACETIC_ACID, ETHANOL], max_reactants=2)
    assert all(d.outcomes == 1 for d in found)
    assert all("unambiguous_outcome" in t.met for t in triage(found))
    assert found[0].to_dict()["outcomes"] == 1


def test_the_report_carries_its_counts_criteria_and_limitations():
    found = explore(library(), [ACETIC_ACID, ETHANOL], max_reactants=2)
    report = triage_report(found)
    assert report["total"] == len(found)
    assert report["ranked"] == len(triage(found))
    assert report["criteria"] == dict(TRIAGE_CRITERIA)
    assert report["met_counts"]["novel_product"] == \
        sum(1 for t in triage(found) if t.discovery.novel)
    assert report["limitations"]
    # The claim the whole module turns on, stated in the artifact itself.
    assert any("not evidence that the reaction occurs" in text
               for text in report["limitations"])


def test_a_shortened_list_states_the_full_count():
    """`explore` refuses to truncate because a silent stop misleads. A
    report may shorten its list, but only while saying so and reporting how
    many there were."""
    found = explore(ChemTransEngine([ESTERIFICATION, IMINE_FORMATION,
                                     DEHYDRATION]),
                    [ACETIC_ACID, ETHANOL, METHYLAMINE], max_reactants=2)
    report = triage_report(found, limit=2)
    assert len(report["findings"]) == 2
    assert report["truncated"] is True
    assert report["ranked"] > 2
    assert triage_report(found, limit=None)["truncated"] is False
    assert len(triage_report(found, limit=None)["findings"]) == report["ranked"]


def test_the_listing_collapses_one_reactant_set_s_regiochemical_variants():
    """A template with no regioselectivity returns one product per hydroxyl
    it could have attacked. On the cross-shelf union `acetal_formation`
    returned 240 findings over 56 reactant sets -- 25 of them from one set,
    differing only in which of a sugar's hydroxyls reacted -- and filled
    46% of the top score band with them.

    They are distinct molecules, so `explore` is right to return them and
    still refuses to truncate. The listing collapses them to one entry per
    reactant set and says how many there were, which is what `limit`
    already does: shorten, but state the full count beside it.
    """
    engine = ChemTransEngine([shipped_library.template("acetal_formation")])
    found = explore(engine, ["CC=O", GLUCOSE, GLUCOPYRANOSE], max_reactants=2)
    sets = {tuple(sorted(m.canonical_smiles for m in d.reactants))
            for d in found}
    assert len(found) > len(sets)              # the premise: variants exist

    report = triage_report(found, limit=None)
    assert report["total"] == len(found)       # nothing dropped from the count
    assert report["ranked"] == len(triage(found))
    assert len(report["findings"]) == len(sets)
    assert sum(f["variants"] for f in report["findings"]) == report["ranked"]
    assert max(f["variants"] for f in report["findings"]) > 1
    assert report["grouped_variants"] is True


def test_the_listing_keeps_distinct_reactant_sets_apart():
    """The control. Collapsing by reactant set must not collapse two
    different reactant sets of the same template, which are two findings
    however alike their products look."""
    engine = ChemTransEngine([ESTERIFICATION])
    found = explore(engine, [ACETIC_ACID, ETHANOL, METHANOL],
                    max_reactants=2)
    report = triage_report(found, limit=None)
    assert len(report["findings"]) == len(found) > 1
    assert all(f["variants"] == 1 for f in report["findings"])


def test_the_ungrouped_listing_is_still_available_unchanged():
    """`group_variants=False` is what the report did before: one entry per
    finding, in rank order."""
    engine = ChemTransEngine([shipped_library.template("acetal_formation")])
    found = explore(engine, ["CC=O", GLUCOSE, GLUCOPYRANOSE], max_reactants=2)
    flat = triage_report(found, limit=None, group_variants=False)
    assert len(flat["findings"]) == flat["ranked"] == len(found)
    assert flat["grouped_variants"] is False
    assert all("variants" not in f for f in flat["findings"])
    # Grouping picks representatives out of the flat listing and keeps
    # triage's order: the grouped equations are a subsequence of the flat
    # ones, so nothing is reordered on the way.
    grouped = triage_report(found, limit=None)
    flat_eq = [f["discovery"]["products"] for f in flat["findings"]]
    grouped_eq = [f["discovery"]["products"] for f in grouped["findings"]]
    assert len(grouped_eq) < len(flat_eq)
    it = iter(flat_eq)
    assert all(any(x == y for y in it) for x in grouped_eq)


def test_invalid_findings_are_counted_not_hidden():
    engine = ChemTransEngine([ESTERIFICATION, BAD_REDUCTION])
    found = explore(engine, [ACETIC_ACID, ETHANOL, "CC(C)=O"],
                    max_reactants=2, require_valid=False)
    report = triage_report(found)
    assert report["set_aside_invalid"] > 0
    assert report["ranked"] + report["set_aside_invalid"] == report["total"]


def test_the_report_is_json_serializable():
    """It is the CLI's output and is meant to be passed around."""
    found = explore(library(), [ACETIC_ACID, ETHANOL], max_reactants=2)
    assert json.loads(json.dumps(triage_report(found)))["ranked"] >= 1


def test_a_nonsensical_limit_is_rejected():
    with pytest.raises(ValueError):
        triage_report([], limit=0)


def test_the_rendered_report_leads_with_the_limitations():
    found = explore(library(), [ACETIC_ACID, ETHANOL], max_reactants=2)
    report = triage_report(found)
    text = render_report(report)
    assert text.index("Limitations") < text.index("Findings, in reading order")
    for limitation in report["limitations"]:
        assert limitation in text
    # Each finding readable as a reaction, with what it failed on.
    assert "CC(=O)O + CCO -> CCOC(C)=O + O" in text
    assert "unmet:" in text
    assert text.endswith("\n")


def test_the_rendered_report_says_nothing_was_found_without_pretending():
    text = render_report(triage_report([]))
    assert "0 findings, 0 ranked" in text
    assert "Limitations" in text


# ==========================================================================
# The CLI
# ==========================================================================

def run_cli(*args):
    return subprocess.run([sys.executable, "-m", "chemtrans.cli", *args],
                          cwd=pathlib.Path(__file__).resolve().parent.parent,
                          capture_output=True, text=True, check=False)


def test_the_cli_explores_a_shelf_and_reports():
    result = run_cli("explore", ACETIC_ACID, ETHANOL, "--limit", "3")
    assert result.returncode == 0, result.stderr
    assert "chemtrans triage report" in result.stdout
    assert "Limitations" in result.stdout
    assert "not evidence that the reaction occurs" in result.stdout


def test_the_cli_emits_json_on_request():
    result = run_cli("explore", ACETIC_ACID, ETHANOL, "--json")
    assert result.returncode == 0, result.stderr
    report = json.loads(result.stdout)
    assert report["ranked"] >= 1
    assert report["limitations"]


def test_the_cli_uses_the_shipped_library():
    """Not a bare engine: a shelf explored with no templates finds nothing,
    which reads like a result rather than a misconfiguration."""
    result = run_cli("explore", ACETIC_ACID, ETHANOL, "--json")
    assert json.loads(result.stdout)["total"] > 0


def test_the_cli_sweeps_the_families_it_is_given():
    """Without `--family` the sweep is the organic set, which is 33 of the
    248 templates the library ships; the families hold the other 215 and
    were unreachable from the command line entirely."""
    shelf = ["[Au]", "[N+](=O)([O-])[O-]", "[H+]", "[Cl-]"]

    default = run_cli("explore", *shelf, "--json")
    assert json.loads(default.stdout)["total"] == 0

    family = run_cli("explore", *shelf, "--family", "precious_metals",
                     "--json")
    assert family.returncode == 0, family.stderr
    found = json.loads(family.stdout)
    assert "aqua_regia_dissolution" in \
        {f["discovery"]["template_name"] for f in found["findings"]}


def test_the_cli_names_the_families_when_given_one_that_does_not_exist():
    result = run_cli("explore", ETHANOL, "--family", "not_a_family")
    assert result.returncode != 0
    assert "No reaction family named 'not_a_family'" in result.stderr
    assert "precious_metals" in result.stderr        # it lists the real ones
    assert "Traceback" not in result.stderr


def test_the_cli_refuses_an_enumeration_it_cannot_finish():
    """`explore`'s refusal reaches the user rather than being swallowed."""
    result = run_cli("explore", ACETIC_ACID, ETHANOL, ACETALDEHYDE,
                     METHYLAMINE, "--max-reactants", "3",
                     "--max-combinations", "10")
    assert result.returncode != 0
    assert "84 combinations" in result.stderr        # 4 + 16 + 64
    assert "Traceback" not in result.stderr          # a message, not a crash
    assert result.stdout == ""


# ==========================================================================
# pKa: which way a proton transfer goes
# ==========================================================================

def _salt_findings(shelf):
    engine = ChemTransEngine([
        shipped_library.template("ammonium_carboxylate_formation"),
        shipped_library.template("amide_formation"),
    ])
    return {(t.discovery.template_name, tuple(sorted(
        m.canonical_smiles for m in t.discovery.reactants))): t
        for t in triage(explore(engine, shelf, max_reactants=2))}


def test_a_proton_transfer_carries_its_pka_verdict():
    found = _salt_findings([ACETIC_ACID, "N", "O=C([O-])O"])

    favoured = found[("ammonium_carboxylate_formation",
                      ("CC(=O)O", "N"))]
    disfavoured = found[("ammonium_carboxylate_formation",
                         ("N", "O=C([O-])O"))]
    assert favoured.transfer.favoured is True
    assert disfavoured.transfer.favoured is False


def test_the_verdict_does_not_change_the_score_or_the_criteria():
    """The six criteria and the score are untouched: a seventh would rescale
    every finding, and most findings are not proton transfers."""
    found = _salt_findings([ACETIC_ACID, "N", "O=C([O-])O"])
    disfavoured = found[("ammonium_carboxylate_formation",
                         ("N", "O=C([O-])O"))]

    assert disfavoured.score == 1.0
    assert disfavoured.unmet == []


def test_a_disfavoured_transfer_ranks_below_an_equal_scoring_favoured_one():
    engine = ChemTransEngine([
        shipped_library.template("ammonium_carboxylate_formation")])
    ranked = triage(explore(engine, [ACETIC_ACID, "N", "O=C([O-])O"],
                            max_reactants=2))

    scores = {t.score for t in ranked}
    verdicts = [t.transfer.favoured for t in ranked]
    assert scores == {1.0}
    assert verdicts == sorted(verdicts, reverse=True)
    assert verdicts[-1] is False


def test_a_finding_that_is_not_a_transfer_has_no_verdict():
    found = _salt_findings([ACETIC_ACID, "CN"])

    amide = found[("amide_formation", ("CC(=O)O", "CN"))]
    assert amide.transfer is None


def test_the_verdict_survives_serialisation_and_rendering():
    engine = ChemTransEngine([
        shipped_library.template("ammonium_carboxylate_formation"),
        shipped_library.template("amide_formation")])
    report = triage_report(explore(
        engine, [ACETIC_ACID, "N", "CN", "O=C([O-])O"], max_reactants=2))

    by_template = {}
    for f in report["findings"]:
        by_template.setdefault(f["discovery"]["template_name"], []).append(f)
    assert all(f["proton_transfer"] is None
               for f in by_template["amide_formation"])
    deltas = {f["proton_transfer"]["delta_pka"]
              for f in by_template["ammonium_carboxylate_formation"]}
    assert -1.08 in deltas
    json.loads(json.dumps(report))
    text = render_report(report)
    assert "proton transfer: disfavoured" in text
    assert "proton transfer: favoured" in text


def test_findings_that_take_a_bare_proton_carry_a_verdict_unless_they_leave_the_pair():
    """`amine_protonation` and `carboxylate_protonation` end at BH+;
    `bicarbonate_acidification` ends at water and carbon dioxide, which is
    not a proton transfer and gets no verdict."""
    engine = ChemTransEngine([
        shipped_library.template("amine_protonation"),
        shipped_library.template("carboxylate_protonation"),
        shipped_library.template("bicarbonate_acidification"),
    ])
    found = {t.discovery.template_name: t for t in triage(explore(
        engine, ["CN", "O=C([O-])O", "[H+]"], max_reactants=2))}

    assert found["amine_protonation"].transfer.favoured is True
    assert found["carboxylate_protonation"].transfer.favoured is True
    assert found["bicarbonate_acidification"].transfer is None
