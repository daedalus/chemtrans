"""Perceiving the rings that coordinate bonds close.

"Chelate" means precisely the formation of a ring, and RDKit's ring
perception ignores dative bonds -- so the defining feature of the thing was
invisible to anything that asked about rings. Ethylenediamine on nickel is
five atoms joined by five bonds, one cycle by Euler's formula, and
`NumRings()` said zero.

The tests below cover the perception that fixes it, and, at the end, the
thing it still cannot do: the chelate effect is thermodynamics, not
topology.
"""
import pytest

pytest.importorskip("rdkit")

from rdkit import Chem

from chemtrans.chelation import (
    FAVOURED_RING_SIZES,
    NON_METALS,
    analyze_chelation,
    chelate_rings,
    denticity,
    is_chelated,
)

NI_ETHYLENEDIAMINE = "C1C[NH2]->[Ni+2]<-[NH2]1"
CU_GLYCINATE = "[Cu+2]1<-NCC(=O)O1"
MONODENTATE = "N->[Cu+2]"
FREE_LIGAND = "NCCN"


# ==========================================================================
# The ring is found
# ==========================================================================

def test_the_chelate_ring_is_perceived():
    """What RDKit would not see unaided."""
    report = analyze_chelation(NI_ETHYLENEDIAMINE)
    assert report.covalent_ring_count == 0        # what RDKit saw alone
    assert len(report.chelate_rings) == 1         # what counting dative buys
    ring = report.chelate_rings[0]
    assert ring.size == 5
    assert ring.dative_bonds == 2
    assert ring.acceptor_symbol == "Ni"
    assert ring.acceptor_is_metal
    assert ring.donor_symbols == ("N", "N")
    assert report.is_chelated


def test_a_ring_closed_by_one_coordinate_bond_counts():
    """Glycinate binds through nitrogen and a carboxylate oxygen; only one
    of those is drawn as dative, and the ring is a chelate ring all the
    same."""
    report = analyze_chelation(CU_GLYCINATE)
    assert report.covalent_ring_count == 0
    ring = report.chelate_rings[0]
    assert ring.size == 5
    assert ring.dative_bonds == 1
    assert ring.acceptor_symbol == "Cu"


def test_the_callers_molecule_is_not_modified():
    """Perception runs on a copy, because `FastFindRings` writes its
    findings into whatever molecule it is given."""
    mol = Chem.MolFromSmiles(NI_ETHYLENEDIAMINE)
    before = Chem.MolToSmiles(mol)
    analyze_chelation(mol and NI_ETHYLENEDIAMINE)
    after = Chem.MolFromSmiles(NI_ETHYLENEDIAMINE)
    assert Chem.MolToSmiles(after) == before
    assert after.GetRingInfo().NumRings() == 0
    assert sum(1 for b in after.GetBonds()
               if b.GetBondType() == Chem.BondType.DATIVE) == 2


# ==========================================================================
# What is not a chelate
# ==========================================================================

def test_a_monodentate_ligand_closes_no_ring():
    """One donor cannot make a ring, and the report says why rather than
    reporting nothing."""
    report = analyze_chelation(MONODENTATE)
    assert report.chelate_rings == ()
    assert not report.is_chelated
    assert report.denticity                      # a bond is still recorded
    assert any("monodentate as drawn" in w for w in report.warnings)


def test_a_free_ligand_is_not_chelated():
    report = analyze_chelation(FREE_LIGAND)
    assert not report.is_chelated
    assert report.denticity == {}
    assert report.warnings == []                 # nothing odd to report


@pytest.mark.parametrize("smiles", ["C1CCCCC1", "C1CNCCN1"])
def test_ordinary_rings_are_unaffected(smiles):
    """The control. Perception was never broken in general; it simply did
    not count coordinate bonds, and still counts everything else the same."""
    report = analyze_chelation(smiles)
    assert report.covalent_ring_count == 1
    assert len(report.rings) == 1
    assert report.chelate_rings == ()            # no dative bond involved
    assert not report.is_chelated


def test_an_ionic_complex_has_no_ring_to_find():
    """The limitation that perception cannot touch: coordination has to be
    drawn. Written as separate ions there are no metal-ligand bonds, so
    there is no ring and nothing says the metal is bound rather than
    merely present."""
    report = analyze_chelation("[Ni+2].NCCN")
    assert not report.is_chelated
    assert report.denticity == {}
    assert any("has to be drawn" in l for l in report.limitations)


# ==========================================================================
# Denticity and ring size
# ==========================================================================

def test_denticity_counts_donors_at_the_centre():
    assert sum(denticity(NI_ETHYLENEDIAMINE).values()) == 2
    assert sum(denticity(MONODENTATE).values()) == 1
    assert denticity(FREE_LIGAND) == {}


def test_denticity_is_of_the_centre_not_of_one_ligand():
    """Two monodentate ligands and one bidentate ligand both give two, and
    the docstring says so: the distinction between them is the ring, which
    is what `is_chelated` reports."""
    two_monodentate = analyze_chelation("N->[Cu+2]<-N")
    assert sum(two_monodentate.denticity.values()) == 2
    assert not two_monodentate.is_chelated
    assert is_chelated(NI_ETHYLENEDIAMINE)


def test_favoured_ring_sizes_are_context_not_a_verdict():
    """Five- and six-membered chelates are what forms in practice. An
    unusual size is remarked on and still reported."""
    assert FAVOURED_RING_SIZES == (5, 6)
    ring = chelate_rings(NI_ETHYLENEDIAMINE)[0]
    assert ring.favoured_size


def test_a_ring_serializes():
    data = chelate_rings(NI_ETHYLENEDIAMINE)[0].to_dict()
    assert data["size"] == 5
    assert data["acceptor_symbol"] == "Ni"
    assert data["acceptor_is_metal"] is True
    assert data["donor_symbols"] == ["N", "N"]


def test_a_dative_bond_onto_a_non_metal_is_not_called_a_metal():
    """A coordinate bond can end on boron, and calling that a metal centre
    would be wrong. The acceptor is reported either way; only the metal
    claim is withheld."""
    report = analyze_chelation("C[NH2]->[B-](F)(F)F")
    assert report.denticity                      # the bond is recorded
    assert not report.is_chelated                # and closes no ring
    nickel = analyze_chelation(NI_ETHYLENEDIAMINE).chelate_rings[0]
    assert nickel.acceptor_is_metal
    assert "B" in NON_METALS                     # so no metal claim is made


# ==========================================================================
# The boundary
# ==========================================================================

def test_the_chelate_effect_is_not_claimed():
    """The honest limit. Finding the ring is topology. Why a bidentate
    ligand binds orders of magnitude more tightly than two monodentate
    ones is largely entropic -- one ligand displacing two raises the
    particle count -- and nothing in this package computes it.
    """
    report = analyze_chelation(NI_ETHYLENEDIAMINE)
    assert report.is_chelated
    assert any("largely entropic and is not computed" in l
               for l in report.limitations)
    assert not hasattr(report, "stability_constant")
    assert not hasattr(report, "binding_energy")


def test_the_ring_set_is_not_claimed_to_be_unique():
    assert any("need not be" in l
               for l in analyze_chelation(NI_ETHYLENEDIAMINE).limitations)


def test_fast_find_rings_is_what_does_the_work():
    """Pins the actual cause, which is not the one first assumed.

    Coordinate bonds do not need disguising as ordinary bonds: the ring
    finder that runs during sanitization simply leaves them out, and
    `FastFindRings` does not. Calling it on the molecule as parsed, with
    its dative bonds untouched, already finds the ring.
    """
    mol = Chem.MolFromSmiles(NI_ETHYLENEDIAMINE)
    assert mol.GetRingInfo().NumRings() == 0
    probe = Chem.Mol(mol)
    Chem.FastFindRings(probe)
    assert probe.GetRingInfo().NumRings() == 1
    assert sum(1 for b in probe.GetBonds()
               if b.GetBondType() == Chem.BondType.DATIVE) == 2
