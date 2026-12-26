"""The reaction discovery module.

`explore` is forward search where `synthesize` is backward search: it applies
the library to every combination of a set of substrates and reports what
comes out. The tests below pin the enumeration semantics, the filtering, and
-- at the end -- the limit of what filtering can do.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import (
    ChemTransEngine, Discovery, ReactionTemplate, explore, find_gaps, summarize,
)
from chemtrans.chemistry import parse_molecule

ESTERIFICATION = ReactionTemplate(
    name="fischer_esterification",
    reaction_smarts="[C:1](=[O:2])[OH:3].[OH1:4][C:5]"
                    ">>[C:1](=[O:2])[O:4][C:5].[OH2:3]",
    reaction_class="condensation",
    evidence="literature", confidence=0.6)

IMINE_FORMATION = ReactionTemplate(
    name="imine_formation",
    reaction_smarts="[C:1]=[O:2].[NH2:3][C:4]>>[C:1]=[N:3][C:4].[OH2:2]",
    reaction_class="condensation",
    evidence="literature", confidence=0.5)

DEHYDRATION = ReactionTemplate(
    name="alcohol_dehydration",
    reaction_smarts="[CH3:1][CH2:2][OH:3]>>[CH2:1]=[CH2:2].[OH2:3]",
    reaction_class="elimination",
    evidence="literature", confidence=0.4)

# Produces two hydrogens from nowhere; rejected by the mass balance check.
BAD_REDUCTION = ReactionTemplate(
    name="reduction_without_a_reductant",
    reaction_smarts="[C:1][C:2](=[O:3])[C:4]>>[C:1][CH1:2]([OH:3])[C:4]",
    reaction_class="reduction",
    evidence="hypothesis", confidence=0.3)

ACETIC_ACID = "CC(=O)O"
ETHANOL = "CCO"
ACETALDEHYDE = "CC=O"
METHYLAMINE = "CN"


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

    The imine template matches any C=O, including the carbonyl of a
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
