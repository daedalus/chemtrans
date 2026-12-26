"""Unit tests for `validate_molecules`, including the charge check."""
import pytest

pytest.importorskip("rdkit")

from chemtrans.chemistry import (
    atom_inventory,
    parse_molecule,
    validate_molecules,
)
from chemtrans.models import Molecule


def mols(*smiles):
    return [parse_molecule(s) for s in smiles]


# --------------------------------------------------------------------------
# Without an expected charge
# --------------------------------------------------------------------------

def test_no_charge_check_without_an_expectation():
    """A product set on its own says nothing about what its charge should
    have been, so no charge check is performed and none is reported."""
    report = validate_molecules(mols("CC(=O)[O-]"))
    assert report.valid
    assert "charge_conserved" not in report.checks
    assert report.checks == {"rdkit_parse_and_sanitize": True}


def test_net_charge_is_reported_even_when_unchecked():
    assert validate_molecules(mols("CC(=O)[O-]")).net_charge == -1
    assert validate_molecules(mols("[Na+]", "[Cl-]")).net_charge == 0
    assert validate_molecules(mols("CCO")).net_charge == 0


# --------------------------------------------------------------------------
# With an expected charge
# --------------------------------------------------------------------------

@pytest.mark.parametrize(
    "smiles,expected",
    [(("CCO",), 0), (("CC(=O)[O-]",), -1), (("[Na+]", "[Cl-]"), 0),
     (("Cl[Au-](Cl)(Cl)Cl",), -1)],
)
def test_matching_charge_passes(smiles, expected):
    report = validate_molecules(mols(*smiles), expected_charge=expected)
    assert report.valid
    assert report.checks["charge_conserved"] is True
    assert report.errors == []


def test_mismatched_charge_fails_with_a_specific_error():
    report = validate_molecules(mols("Cl[Au-](Cl)(Cl)Cl"), expected_charge=0)
    assert not report.valid
    assert report.checks["rdkit_parse_and_sanitize"] is True
    assert report.checks["charge_conserved"] is False
    assert report.net_charge == -1
    assert len(report.errors) == 1
    error = report.errors[0]
    assert "-1" in error and "+0" in error
    assert "unaccounted for" in error


def test_error_names_the_size_and_direction_of_the_shortfall():
    report = validate_molecules(mols("[Na+]", "[Na+]"), expected_charge=0)
    assert "+2" in report.errors[0]


def test_zero_is_a_real_expectation_not_an_absent_one():
    """expected_charge=0 must trigger the check; only None skips it."""
    report = validate_molecules(mols("[Na+]"), expected_charge=0)
    assert "charge_conserved" in report.checks
    assert not report.valid


# --------------------------------------------------------------------------
# Degenerate input
# --------------------------------------------------------------------------

def test_unsanitizable_molecule_makes_the_charge_total_unknown():
    """If a molecule cannot be parsed the total cannot be computed, so
    net_charge is None and no charge verdict is claimed."""
    broken = Molecule(input_smiles="!!bogus!!", canonical_smiles="!!bogus!!")
    report = validate_molecules([broken], expected_charge=0)
    assert not report.valid
    assert report.net_charge is None
    assert "charge_conserved" not in report.checks
    assert report.errors and "!!bogus!!" in report.errors[0]


def test_one_bad_molecule_among_good_ones_still_voids_the_total():
    broken = Molecule(input_smiles="!!bogus!!", canonical_smiles="!!bogus!!")
    report = validate_molecules(mols("CCO") + [broken], expected_charge=0)
    assert report.net_charge is None
    assert not report.valid


def test_empty_set_has_zero_charge():
    report = validate_molecules([], expected_charge=0)
    assert report.valid
    assert report.net_charge == 0


def test_wildcard_atoms_warn_without_invalidating():
    report = validate_molecules(mols("*CCO"), expected_charge=0)
    assert report.valid
    assert any("Wildcard" in w for w in report.warnings)


# ==========================================================================
# Mass balance
# ==========================================================================

def test_without_expected_atoms_nothing_is_checked():
    """A product set on its own says nothing about which atoms it should
    have contained, so the check is opt-in, as the charge check is."""
    report = validate_molecules([parse_molecule("CCO")])
    assert report.atom_delta is None
    assert "atoms_conserved" not in report.checks
    assert report.valid


def test_a_balanced_set_conserves_atoms():
    reactants = [parse_molecule("CC(=O)O"), parse_molecule("CCO")]
    products = [parse_molecule("CCOC(C)=O"), parse_molecule("O")]
    report = validate_molecules(
        products, expected_atoms=atom_inventory(reactants))
    assert report.valid
    assert report.atom_delta == {}
    assert report.checks["atoms_conserved"] is True
    assert report.checks["no_atoms_created"] is True


def test_atoms_appearing_is_an_error():
    """Nothing justifies matter being created."""
    report = validate_molecules(
        [parse_molecule("N=O"), parse_molecule("N=O")],
        expected_atoms=atom_inventory([parse_molecule("N#N"),
                                       parse_molecule("O=O")]))
    assert not report.valid
    assert report.atom_delta == {"H": 2}
    assert report.checks["no_atoms_created"] is False
    assert any("no reactant supplied" in e for e in report.errors)
    assert report.warnings == [] or all(
        "unaccounted" not in w for w in report.warnings)


def test_atoms_going_missing_is_only_a_warning():
    """A template that omits a spectator or leaving group -- here the
    halide of a Williamson ether synthesis -- is ordinary curation, not a
    defect, so the report stays valid and says so in a warning."""
    reactants = [parse_molecule("CC[O-]"), parse_molecule("CI")]
    report = validate_molecules(
        [parse_molecule("CCOC")], expected_atoms=atom_inventory(reactants))
    assert report.valid                       # not an error
    assert report.checks["atoms_conserved"] is False
    assert report.checks["no_atoms_created"] is True
    assert report.atom_delta == {"I": -1}
    assert any("unaccounted for" in w for w in report.warnings)
    assert report.errors == []


def test_atoms_can_be_both_gained_and_lost():
    reactants = [parse_molecule("CI")]       # CH3I
    report = validate_molecules(
        [parse_molecule("CO")],              # CH3OH: loses I, gains O and H
        expected_atoms=atom_inventory(reactants))
    assert report.atom_delta == {"H": 1, "I": -1, "O": 1}
    assert not report.valid                   # the gain is fatal
    assert any("unaccounted for" in w for w in report.warnings)
    assert any("no reactant supplied" in e for e in report.errors)


def test_the_delta_is_unknown_when_sanitization_fails():
    """As with charge, a set that will not sanitize cannot be counted, so
    no mass-balance verdict is claimed rather than a wrong one."""
    broken = Molecule(input_smiles="!!bogus!!", canonical_smiles="!!bogus!!")
    report = validate_molecules(
        [broken], expected_atoms=atom_inventory([parse_molecule("CCO")]))
    assert not report.valid
    assert report.atom_delta is None
    assert "atoms_conserved" not in report.checks
    assert "no_atoms_created" not in report.checks


def test_mass_balance_is_necessary_not_sufficient():
    """Conserving every atom says nothing about whether the arrangement is
    chemically sensible; the gold chloride case still passes."""
    reactants = [parse_molecule("CCO")]      # ethanol
    report = validate_molecules(
        [parse_molecule("COC")],             # dimethyl ether, also C2H6O
        expected_atoms=atom_inventory(reactants))
    assert report.atom_delta == {}
    assert report.valid
    # Every atom accounted for, and the "transformation" is still nonsense.
    assert parse_molecule("CCO").canonical_smiles != \
        parse_molecule("COC").canonical_smiles
