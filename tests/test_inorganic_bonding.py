"""Bond polarity, coordination and VSEPR shape.

Shapes here are the ones a first inorganic course asks for, checked against
the electron bookkeeping the module does rather than against a hard-coded
answer per molecule: water comes out bent because two bonds and two lone
pairs make four domains, not because "O" is in a table of bent things.

Each refusal -- the d-block centres, the expanded octets, the lattice that
is not a molecule -- runs beside a case that does answer.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import (
    IONIC_DIFFERENCE,
    VSEPR_SHAPES,
    analyze_geometry,
    bond_character,
    classify_bonds,
    coordination_number,
    vsepr_shape,
)
from chemtrans.oxidation import ElectronegativityUnknown

# --------------------------------------------------------------------------
# Bond polarity
# --------------------------------------------------------------------------

@pytest.mark.parametrize("first,second,character", [
    ("Na", "Cl", "ionic"),
    ("K", "F", "ionic"),
    ("Ca", "O", "ionic"),
    ("H", "O", "polar_covalent"),
    ("C", "O", "polar_covalent"),
    ("C", "Cl", "polar_covalent"),
    ("C", "H", "nonpolar_covalent"),
    ("C", "C", "nonpolar_covalent"),
    ("C", "S", "nonpolar_covalent"),
])
def test_bonds_are_classified_by_electronegativity_difference(
        first, second, character):
    assert bond_character(first, second).character == character


def test_the_classification_is_a_cut_through_a_continuum():
    """The three names come from two thresholds on one number, and
    `ionic_percent` is the underlying curve. A bond just either side of the
    ionic threshold differs by a few percent of ionic character, not by
    kind."""
    assert bond_character("Na", "Cl").difference >= IONIC_DIFFERENCE
    assert 50 < bond_character("Na", "Cl").ionic_percent < 80
    assert bond_character("C", "C").ionic_percent == 0.0
    assert bond_character("C", "C").difference == 0.0


def test_polarity_is_symmetric_in_its_arguments():
    assert bond_character("Na", "Cl").difference == \
        bond_character("Cl", "Na").difference


def test_an_element_outside_the_table_is_an_error():
    """The same refusal `chemtrans.oxidation` makes, for the same reason: a
    guessed electronegativity gives a confident wrong answer."""
    with pytest.raises(ElectronegativityUnknown):
        bond_character("C", "Og")


def test_the_bonds_of_a_molecule_include_its_implicit_hydrogens():
    """A C-H or an O-H is usually the most polar bond in an organic
    molecule; leaving the implicit ones out would make the answer
    misleading."""
    bonds = classify_bonds("CCO")
    assert len(bonds) == 8                         # C-C, C-O, 5 C-H, 1 O-H
    assert sum(1 for b in bonds if b.second == "H") == 6
    assert any(b.character == "polar_covalent" and {b.first, b.second} == {"O", "H"}
               for b in bonds)


def test_a_lattice_written_as_ions_has_no_bonds_at_all():
    """Sodium chloride is not a molecule. Written as two ions it has no bond
    between them, so the answer is an empty tuple -- not an ionic bond, and
    not an error. The pair of elements still has an answer, asked directly.
    """
    assert classify_bonds("[Na+].[Cl-]") == ()
    assert bond_character("Na", "Cl").character == "ionic"
    assert classify_bonds("ClCl")                  # the control: a real bond


# --------------------------------------------------------------------------
# Coordination
# --------------------------------------------------------------------------

@pytest.mark.parametrize("smiles,index,expected", [
    ("CCO", 1, 4),                       # carbon, two hydrogens implicit
    ("O", 0, 2),
    ("Cl[Au-](Cl)(Cl)Cl", 1, 4),
    ("O=C=O", 1, 2),                     # double bonds count once each
    ("[NH4+]", 0, 4),
])
def test_coordination_counts_neighbours_not_bond_orders(smiles, index, expected):
    assert coordination_number(smiles, index) == expected


def test_coordination_counts_coordinate_bonds():
    """Dative bonds are bonds. The ammine complex's nitrogen donates, and the
    metal's count includes it."""
    ammine = "[NH3]->[Ni]"
    assert coordination_number(ammine, 1) >= 1
    assert analyze_geometry(ammine, 1).coordinate_bonds == 1


def test_a_donor_has_spent_the_pair_it_donated():
    """Ammonia keeps one lone pair; ammonia bound to a metal has none,
    because the pair it gave away is in the bond. Counting the dative bond as
    a single bond would leave an odd electron and call the nitrogen a
    radical."""
    assert analyze_geometry("N", 0).lone_pairs == 1

    donor = analyze_geometry("[NH3]->[Ni]", 0)
    assert donor.lone_pairs == 0
    assert donor.bonding_domains == 4
    assert donor.shape == "tetrahedral"
    assert donor.warnings == []


def test_an_atom_index_out_of_range_is_an_error():
    with pytest.raises(IndexError):
        coordination_number("CCO", 9)
    with pytest.raises(IndexError):
        analyze_geometry("CCO", 9)


# --------------------------------------------------------------------------
# VSEPR
# --------------------------------------------------------------------------

@pytest.mark.parametrize("smiles,index,domains,lone_pairs,shape", [
    ("O", 0, 2, 2, "bent"),
    ("N", 0, 3, 1, "trigonal pyramidal"),
    ("C", 0, 4, 0, "tetrahedral"),
    ("O=C=O", 1, 2, 0, "linear"),
    ("O=S=O", 1, 2, 1, "bent"),
    ("[NH4+]", 0, 4, 0, "tetrahedral"),
    ("[BH4-]", 0, 4, 0, "tetrahedral"),
    ("FS(F)(F)(F)(F)F", 1, 6, 0, "octahedral"),
    ("F[Xe](F)(F)F", 1, 4, 2, "square planar"),
    ("O=[N+]([O-])[O-]", 1, 3, 0, "trigonal planar"),
    ("c1ccccc1", 0, 3, 0, "trigonal planar"),
])
def test_the_shape_follows_from_the_domain_count(
        smiles, index, domains, lone_pairs, shape):
    report = analyze_geometry(smiles, index)
    assert report.bonding_domains == domains
    assert report.lone_pairs == lone_pairs
    assert report.steric_number == domains + lone_pairs
    assert report.shape == shape


def test_charge_is_part_of_the_electron_count():
    """Ammonium has no lone pair and ammonia has one; the difference is the
    formal charge, which the count subtracts."""
    assert analyze_geometry("N", 0).lone_pairs == 1
    assert analyze_geometry("[NH4+]", 0).lone_pairs == 0


def test_the_table_can_be_asked_directly():
    """A VSEPR question is a question about VSEPR, not about a molecule."""
    assert vsepr_shape(4, 2) == "square planar"
    assert vsepr_shape(2, 0) == "linear"
    assert vsepr_shape(6, 3) is None               # no accepted name
    assert (4, 2) in VSEPR_SHAPES
    with pytest.raises(ValueError):
        vsepr_shape(-1, 0)


def test_a_transition_metal_centre_is_refused_not_guessed():
    """VSEPR has no account of d-block geometry: ligand field effects decide
    it. The coordination number is still reported, and the main-group case
    beside it still answers in full."""
    gold = analyze_geometry("Cl[Au-](Cl)(Cl)Cl", 1)
    assert gold.bonding_domains == 4
    assert gold.lone_pairs is None
    assert gold.shape is None
    assert any("d- or f-block" in w for w in gold.warnings)

    carbon = analyze_geometry("C", 0)
    assert carbon.shape == "tetrahedral"
    assert carbon.warnings == []


def test_a_radical_centre_says_so():
    """Nitric oxide's nitrogen has an odd electron, so the lone pair count
    rounds down and the report warns rather than pretending to a shape."""
    report = analyze_geometry("[N]=O", 0)
    assert any("radical" in w for w in report.warnings)


def test_expanded_octets_are_counted_as_written():
    """Phosphorus pentachloride and phosphate both come out with no lone
    pairs, which is the arithmetic rather than a special case. A structure
    that overfills a valence shell cannot get this far -- RDKit refuses to
    build it -- so nothing here has to cope with a negative remainder."""
    from rdkit import Chem

    pentachloride = analyze_geometry("ClP(Cl)(Cl)(Cl)Cl", 1)
    assert pentachloride.bonding_domains == 5
    assert pentachloride.lone_pairs == 0
    assert pentachloride.shape == "trigonal bipyramidal"

    phosphate = analyze_geometry("OP(=O)(O)O", 1)
    assert phosphate.bonding_domains == 4
    assert phosphate.lone_pairs == 0
    assert phosphate.shape == "tetrahedral"

    assert Chem.MolFromSmiles("F[P+](F)(F)(F)(F)F") is None


def test_the_report_states_what_vsepr_does_not_give():
    limitations = analyze_geometry("O", 0).limitations
    assert any("no precise angles" in limit or "precise angles" in limit
               for limit in limitations)
    assert any("drawn to be counted" in limit for limit in limitations)
