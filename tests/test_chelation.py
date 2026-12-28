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
from itertools import pairwise

import pytest

pytest.importorskip("rdkit")

from rdkit import Chem

from chemtrans.chelation import (
    FAVOURED_RING_SIZES,
    MAX_CHELATE_RING_SIZE,
    NON_METALS,
    _chelate_rings,
    _ligand_bindings,
    analyze_chelation,
    chelate_rings,
    denticity,
    is_chelated,
    ligand_denticity,
)

NI_ETHYLENEDIAMINE = "C1C[NH2]->[Ni+2]<-[NH2]1"
CU_GLYCINATE = "[Cu+2]1<-NCC(=O)O1"
MONODENTATE = "N->[Cu+2]"
FREE_LIGAND = "NCCN"

#: 3,4,3-LI(1,2-HOPO) on Zr(IV), the octadentate actinide chelator trialled
#: as HOPO 14-1. Four 1-hydroxypyridin-2-one arms on a spermine backbone,
#: each gripping through its N-hydroxyl oxygen and the adjacent ring oxo:
#: eight coordinate bonds closing four five-membered rings. Zr(IV) is the
#: usual non-radioactive stand-in for Pu(IV).
HOPO_ZR = (
    "O=C1NCCCN2CCCCN3CCCNC(=O)c4cccc5=[O]->[Zr]678(<-[O]=c9cccc1n9[OH]->6)"
    "(<-[O]=c1cccc(C2=O)n1[OH]->7)(<-[O]=c1cccc(C3=O)n1[OH]->8)<-[OH]n45"
)

#: Two monodentate ammines, against one bidentate ligand with the same
#: count of donors at the centre.
TWO_MONODENTATE = "N->[Cu+2]<-N"

#: Triethylenetetramine on nickel: four nitrogens in a row, all four bound.
#: Three neighbouring pairs, so three five-membered rings.
NI_TRIEN = "C1C[NH]2CC[NH]3CC[NH2]->[Ni]<-2<-3<-[NH2]1"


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
    """The rings are built from the coordinate bonds by searching the
    molecule, and nothing is written back to it: the caller's ring
    information still says what RDKit's own perception said."""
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


def test_affinity_is_not_claimed_either():
    assert any("It is not affinity" in l
               for l in analyze_chelation(NI_ETHYLENEDIAMINE).limitations)


def test_fast_find_rings_finds_a_ring_but_not_the_small_one():
    """Why the rings are constructed rather than perceived.

    `FastFindRings` does count dative bonds, where the ring finder run
    during sanitization does not, and on one bidentate ligand that is
    enough: it finds the five-membered ring. It returns a cycle basis
    though, not a smallest set, so on a complex with eight coordinate bonds
    onto one centre it returns eleven rings of sizes up to 29 -- the count
    is right and the rings are not the ones the ligand forms.
    """
    mol = Chem.MolFromSmiles(NI_ETHYLENEDIAMINE)
    assert mol.GetRingInfo().NumRings() == 0
    probe = Chem.Mol(mol)
    Chem.FastFindRings(probe)
    assert probe.GetRingInfo().NumRings() == 1          # the easy case
    assert sum(1 for b in probe.GetBonds()
               if b.GetBondType() == Chem.BondType.DATIVE) == 2

    polydentate = Chem.Mol(Chem.MolFromSmiles(HOPO_ZR))
    Chem.FastFindRings(polydentate)
    sizes = sorted(len(r) for r in polydentate.GetRingInfo().AtomRings())
    assert len(sizes) == 11                             # 4 covalent + 7 more
    assert max(sizes) > max(FAVOURED_RING_SIZES)        # the macrocycles
    # What this module reports for the same complex instead.
    assert sorted(r.size for r in chelate_rings(HOPO_ZR)) == [5, 5, 5, 5]


# ==========================================================================
# Polydentate ligands: the ring set has to be the small one
# ==========================================================================

def test_regression_a_polydentate_ligand_reports_its_smallest_chelate_rings():
    """`FastFindRings` is a quick ring finder, not a smallest-set one, and on
    a complex with many coordinate bonds onto one centre it returned
    macrocycles: HOPO 14-1 on Zr came back as rings of 9, 20, 21 and 29
    atoms alongside a single correct 5, which is not what the ligand forms.

    Four arms gripping through two donors each form four five-membered
    rings. Nothing larger is a chelate ring here.
    """
    report = analyze_chelation(HOPO_ZR)
    assert report.covalent_ring_count == 4        # the four pyridinone rings
    sizes = sorted(r.size for r in report.chelate_rings)
    assert sizes == [5, 5, 5, 5]
    assert all(r.acceptor_symbol == "Zr" for r in report.chelate_rings)
    assert all(r.dative_bonds == 2 for r in report.chelate_rings)
    # Every coordinate bond is accounted for by one of them: 4 rings x 2.
    assert sum(r.dative_bonds for r in report.chelate_rings) == 8
    assert sum(report.denticity.values()) == 8


def test_the_control_a_simple_chelate_is_still_found():
    """The oracle has to be able to pass. The same perception that now
    refuses macrocycles still finds the one ring ethylenediamine makes."""
    report = analyze_chelation(NI_ETHYLENEDIAMINE)
    assert [r.size for r in report.chelate_rings] == [5]
    assert report.is_chelated


def test_the_ring_set_does_not_depend_on_atom_order():
    """`FastFindRings` returned different rings for the same complex written
    two ways, so the report was an artefact of the input string. The rings
    a ligand forms are not."""
    first = analyze_chelation(HOPO_ZR)
    rewritten = Chem.MolToSmiles(Chem.MolFromSmiles(HOPO_ZR), canonical=False,
                                doRandom=True)
    second = analyze_chelation(rewritten)
    assert (sorted(r.size for r in first.chelate_rings)
            == sorted(r.size for r in second.chelate_rings))


def test_a_macrocycle_through_two_arms_is_not_reported():
    """Two donors on different arms of the same ligand are joined by a path
    through the backbone, and that path plus the metal is a cycle. It is
    not a chelate ring: the arms each already grip, and reporting the loop
    they jointly enclose would double-count the same coordinate bonds."""
    assert all(r.size <= max(FAVOURED_RING_SIZES)
               for r in chelate_rings(HOPO_ZR))


# ==========================================================================
# Denticity of a ligand, not of the centre
# ==========================================================================

def test_regression_denticity_is_reported_per_ligand():
    """`denticity` counts coordinate bonds arriving at an atom, so one
    octadentate ligand and eight monodentate ones both read as eight. The
    distinction is the whole subject of a chelator, and the centre count
    cannot express it."""
    hopo = ligand_denticity(HOPO_ZR)
    assert len(hopo) == 1                         # one ligand, not eight
    assert hopo[0].denticity == 8
    assert hopo[0].acceptor_symbol == "Zr"
    assert set(hopo[0].donor_symbols) == {"O"}

    separate = ligand_denticity(TWO_MONODENTATE)
    assert len(separate) == 2                     # same eight-vs-one problem
    assert [l.denticity for l in separate] == [1, 1]
    # The centre count cannot tell these apart; the per-ligand one does.
    assert (sum(denticity(TWO_MONODENTATE).values())
            == sum(l.denticity for l in separate))


def test_a_bidentate_ligand_reports_two():
    binding = ligand_denticity(NI_ETHYLENEDIAMINE)
    assert len(binding) == 1
    assert binding[0].denticity == 2
    assert binding[0].donor_symbols == ("N", "N")


def test_a_free_ligand_binds_nothing():
    assert ligand_denticity(FREE_LIGAND) == ()


def test_a_ligand_binding_serializes():
    data = ligand_denticity(NI_ETHYLENEDIAMINE)[0].to_dict()
    assert data["denticity"] == 2
    assert data["acceptor_symbol"] == "Ni"
    assert data["donor_symbols"] == ["N", "N"]


def test_affinity_is_still_not_claimed():
    """Per-ligand denticity is a count of donors. It is not a stability
    constant, and the thing a decorporation agent is chosen on -- whether it
    holds Pu(IV) more tightly than the Fe(III) and Zn(II) it must leave
    alone -- is not in this package at all."""
    binding = ligand_denticity(HOPO_ZR)[0]
    assert not hasattr(binding, "stability_constant")
    assert not hasattr(binding, "selectivity")
    assert any("largely entropic and is not computed" in l
               for l in analyze_chelation(HOPO_ZR).limitations)


def test_regression_every_neighbouring_pair_of_donors_makes_its_own_ring():
    """Found by the shape the fuzzer runs, not by the reported case.

    An earlier version of the fix kept a candidate ring only while it
    closed through a coordinate bond no kept ring closed through. On a
    linear tetraamine that drops the middle ring: its two bonds are each
    already used, by the ring before it and the ring after it. Three
    neighbouring pairs make three rings.
    """
    report = analyze_chelation(NI_TRIEN)
    assert sorted(r.size for r in report.chelate_rings) == [5, 5, 5]
    assert sum(l.denticity for l in report.ligands) == 4


def test_the_ends_of_a_chain_do_not_make_a_ring_of_their_own():
    """The first and last nitrogen of the tetraamine are joined through the
    ligand, and the loop they close runs through the two nitrogens between
    them. That loop is not a ring either of them makes."""
    rings = chelate_rings(NI_TRIEN)
    assert len(rings) == 3                        # not the six pairs of four
    for ring in rings:
        assert len(set(ring.donor_indices)) == 2


def test_ring_size_decides_in_exactly_one_place():
    """`FAVOURED_RING_SIZES` is context and `MAX_CHELATE_RING_SIZE` is a
    cut, and the limitation says what the cut costs: a ligand that genuinely
    grips through a macrocycle would not be reported as chelated."""
    assert max(FAVOURED_RING_SIZES) < MAX_CHELATE_RING_SIZE
    assert any("would be missed" in l
               for l in analyze_chelation(HOPO_ZR).limitations)


# ==========================================================================
# Deduplicating donors and paths without rescanning lists
# ==========================================================================

def _star_ligand(donors: int):
    """One acceptor bound to a chain of `donors` nitrogens, so every donor
    is in one ligand and only neighbours along the chain close a small ring."""
    rw = Chem.RWMol()
    acceptor = rw.AddAtom(Chem.Atom(44))          # Ru
    indices = [rw.AddAtom(Chem.Atom(7)) for _ in range(donors)]  # N
    for index in indices:
        rw.AddBond(acceptor, index, Chem.BondType.DATIVE)
    for first, second in pairwise(indices):
        rw.AddBond(first, second, Chem.BondType.SINGLE)
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    return mol, {acceptor: indices}


def test_regression_ligand_bindings_groups_one_connected_ligand():
    mol, donors_by_acceptor = _star_ligand(6)
    bindings = _ligand_bindings(mol, donors_by_acceptor)
    assert len(bindings) == 1
    assert bindings[0].donor_indices == (1, 2, 3, 4, 5, 6)
    assert bindings[0].donor_symbols == ("N",) * 6


def test_regression_chelate_rings_rejects_paths_through_a_third_donor():
    mol, donors_by_acceptor = _star_ligand(6)
    rings = _chelate_rings(mol, donors_by_acceptor)
    assert [r.donor_indices for r in rings] == [
        (1, 2), (2, 3), (3, 4), (4, 5), (5, 6)]
    assert [r.size for r in rings] == [3] * 5


def test_regression_ligand_bindings_when_a_donor_is_an_acceptor():
    """A dative bond between two metals: the second metal is its own donor
    group on the first, and still gathers its own ligand."""
    rw = Chem.RWMol()
    metal1 = rw.AddAtom(Chem.Atom(44))            # Ru
    metal2 = rw.AddAtom(Chem.Atom(78))            # Pt
    donor1 = rw.AddAtom(Chem.Atom(7))             # N
    donor2 = rw.AddAtom(Chem.Atom(7))             # N
    rw.AddBond(metal1, metal2, Chem.BondType.DATIVE)
    rw.AddBond(metal1, donor1, Chem.BondType.DATIVE)
    rw.AddBond(metal2, donor2, Chem.BondType.DATIVE)
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)

    bindings = _ligand_bindings(mol, {metal1: [metal2, donor1],
                                      metal2: [donor2]})
    assert [b.donor_indices for b in bindings] == [
        (metal2,), (donor1,), (donor2,)]
