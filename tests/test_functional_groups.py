"""Functional group perception: what it finds, and what a match is worth.

Every expected group here was read back off RDKit rather than asserted from
memory, and each case that refuses to answer runs the answerable version
beside it -- a pattern that matched nothing would satisfy half of these
tests on its own.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import (
    GROUP_PATTERNS,
    GroupMatch,
    OrganicProfile,
    analyze_groups,
    degree_of_unsaturation,
    functional_groups,
    group_names,
    has_group,
)

ETHANOL = "CCO"
ETHYL_ACETATE = "CC(=O)OCC"
ACETIC_ACID = "CC(=O)O"
ACETAMIDE = "CC(=O)N"
BENZALDEHYDE = "O=Cc1ccccc1"
PHENOL = "Oc1ccccc1"
NITROBENZENE = "O=[N+]([O-])c1ccccc1"


# --------------------------------------------------------------------------
# What is found
# --------------------------------------------------------------------------

@pytest.mark.parametrize("smiles,expected", [
    (ETHANOL, ("alcohol",)),
    (ETHYL_ACETATE, ("ester", "carbonyl", "ether")),
    (ACETIC_ACID, ("carboxylic_acid", "carbonyl")),
    (ACETAMIDE, ("amide", "carbonyl")),
    (BENZALDEHYDE, ("aldehyde", "carbonyl", "aromatic_ring")),
    (PHENOL, ("phenol", "aromatic_ring")),
    (NITROBENZENE, ("nitro", "aromatic_ring")),
    ("CC#N", ("nitrile",)),
    ("C1CO1", ("ether", "epoxide")),
    ("C[Mg]Br", ("organometallic",)),
    ("CCS", ("thiol",)),
    ("CN", ("primary_amine",)),
    ("CNC", ("secondary_amine",)),
])
def test_the_groups_found_are_the_groups_present(smiles, expected):
    assert group_names(smiles) == expected


def test_groups_overlap_and_the_overlap_is_reported():
    """An ester is a carbonyl and has a C-O-C, so all three are returned and
    the profile says so rather than leaving a caller to wonder why three
    groups came back for one molecule."""
    profile = analyze_groups(ETHYL_ACETATE)
    assert set(profile.names) == {"ester", "carbonyl", "ether"}
    assert any("overlap" in w for w in profile.warnings)


def test_a_group_is_counted_once_per_occurrence():
    """Two esters in a diester, one in a monoester. `count` reports matches,
    which for a symmetric molecule is the number of groups and not the number
    of patterns."""
    assert analyze_groups(ETHYL_ACETATE).count("ester") == 1
    assert analyze_groups("CCOC(=O)CCC(=O)OCC").count("ester") == 2
    assert analyze_groups(ETHANOL).count("ester") == 0


def test_matches_carry_the_atoms_they_matched():
    """So a caller can highlight or edit them. The indices are into the
    molecule as parsed."""
    matches = functional_groups(ACETIC_ACID)
    acid = next(m for m in matches if m.name == "carboxylic_acid")
    assert len(acid.atom_indices) == 3
    assert acid.smarts == "[CX3](=O)[OX2H1]"


def test_the_amide_nitrogen_is_not_also_an_amine():
    """An N-H next to a carbonyl is an amide. Reporting it as a primary amine
    as well is an overlap that misleads, so the amine patterns exclude it --
    while methylamine, the control, is still an amine."""
    assert "primary_amine" not in group_names(ACETAMIDE)
    assert "secondary_amine" not in group_names("CNC(C)=O")
    assert group_names("CN") == ("primary_amine",)


def test_the_acid_hydroxyl_is_not_also_an_alcohol():
    """`alcohol` asks for an sp3 carbon, so acetic acid's OH and phenol's do
    not match it. Ethanol still does."""
    assert "alcohol" not in group_names(ACETIC_ACID)
    assert "alcohol" not in group_names(PHENOL)
    assert group_names(ETHANOL) == ("alcohol",)


def test_an_unknown_group_name_is_an_error_not_a_false():
    """A typo and an absence are different answers."""
    assert has_group(ETHANOL, "alcohol") is True
    assert has_group(ETHANOL, "ester") is False
    with pytest.raises(KeyError) as caught:
        has_group(ETHANOL, "alcohol_group")
    assert "alcohol" in str(caught.value)


def test_every_shipped_pattern_is_valid_smarts():
    """Compiling is what proves it: an unparseable pattern raises here rather
    than silently matching nothing for every molecule."""
    from chemtrans.organic import _pattern

    assert GROUP_PATTERNS
    for group in GROUP_PATTERNS:
        assert _pattern(group.smarts) is not None


def test_pattern_names_are_unique():
    names = [g.name for g in GROUP_PATTERNS]
    assert len(names) == len(set(names))


# --------------------------------------------------------------------------
# Degree of unsaturation
# --------------------------------------------------------------------------

@pytest.mark.parametrize("smiles,expected", [
    ("CC", 0),
    ("CCO", 0),
    ("C=C", 1),
    ("CC#C", 2),
    ("C1CCCCC1", 1),
    ("c1ccccc1", 4),
    (BENZALDEHYDE, 5),
    (ETHYL_ACETATE, 1),
    ("CCCl", 0),
    ("CC#N", 2),
])
def test_unsaturation_counts_rings_and_pi_bonds(smiles, expected):
    assert degree_of_unsaturation(smiles) == expected


def test_benzene_cannot_be_told_from_its_four_unsaturations():
    """Three pi bonds and a ring come to the same 4 as any other
    arrangement. The formula counts; it does not distribute."""
    assert degree_of_unsaturation("c1ccccc1") == 4
    assert degree_of_unsaturation("C1=CC=CC=C1") == 4
    assert degree_of_unsaturation("C#CCCC#C") == 4       # acyclic, same count


@pytest.mark.parametrize("smiles", [
    "CCS",                      # sulfur: divalent here, six-coordinate elsewhere
    "OP(=O)(O)O",               # phosphorus, likewise
    NITROBENZENE,               # charged
    "[Na+]",                    # a metal, and charged
])
def test_unsaturation_declines_rather_than_guessing(smiles):
    """The count assumes a valence per element. Where it cannot, it returns
    None -- and the profile says why -- rather than a confident wrong
    number. The control is every case in the table above."""
    assert degree_of_unsaturation(smiles) is None
    assert any("unsaturation" in w for w in analyze_groups(smiles).warnings)


# --------------------------------------------------------------------------
# What a match does not establish
# --------------------------------------------------------------------------

def test_a_molecule_with_no_carbon_says_so():
    profile = analyze_groups("OS(=O)(=O)O")
    assert profile.carbon_count == 0
    assert any("No carbon" in w for w in profile.warnings)
    assert any("inorganic" in w for w in profile.warnings)


def test_carbon_count_is_not_a_verdict_on_being_organic():
    """Carbon dioxide has carbon and is conventionally inorganic. This module
    reports the count and does not adjudicate -- and finds no group in it at
    all, because the carbonyl pattern asks for a three-coordinate carbon and
    CO2's is two-coordinate."""
    profile = analyze_groups("O=C=O")
    assert profile.carbon_count == 1
    assert profile.names == ()
    assert analyze_groups("CC(C)=O").names == ("ketone", "carbonyl")


def test_regression_names_keeps_first_seen_order_without_repeats():
    """`names` deduplicates in one pass; the result must stay in the order
    each name first appears, not in set or sorted order."""
    names = ["ester", "carbonyl", "ester", "ether", "carbonyl", "ester"]
    matches = tuple(GroupMatch(name=name, atom_indices=(i,), smarts="")
                     for i, name in enumerate(names))
    profile = OrganicProfile(matches=matches, carbon_count=0,
                              degree_of_unsaturation=None,
                              warnings=[], limitations=[])
    assert profile.names == ("ester", "carbonyl", "ether")


def test_an_enol_does_not_report_a_ketone():
    """Tautomers match as drawn, and nothing here interconverts them. The
    limitation is recorded in the report."""
    assert "ketone" not in group_names("C=C(O)C")
    assert group_names("CC(C)=O") == ("ketone", "carbonyl")
    assert any("Tautomer" in limit for limit in analyze_groups("C=C(O)C").limitations)


def test_the_report_says_a_match_is_not_a_prediction():
    limitations = analyze_groups(ETHYL_ACETATE).limitations
    assert any("graph pattern" in limit for limit in limitations)
    assert any("curated list" in limit for limit in limitations)
