"""Metal chelation: ligands, coordinate bonds, and the chelate ring.

Chelation is where this engine's graph model meets a kind of bonding it was
not built for. The news is mixed, and better than expected in places:

- **Coordinate bonds exist.** RDKit's SMILES extension writes them as `->`,
  and a chelation template can form them, so complexation is expressible as
  a graph edit rather than being wholly out of reach.
- **Chelate rings can be written**, with ring-closure notation, and the
  result conserves mass and charge.
- **But RDKit does not perceive the ring.** A bidentate chelate has as many
  bonds as atoms -- one cycle by any count -- and RDKit reports no rings and
  no ring bonds, because dative bonds are left out of ring perception.
  `chemtrans/chelation.py` was added to find them; what it does not supply
  is the chelate effect, which is the ring's thermodynamic consequence and
  not a topological fact.
- **An ionic complex is indistinguishable from a mixture.** Writing
  `[Ca+2].[EDTA4-]` gives the same atoms and the same charge as the free ion
  and the free ligand sitting in the same beaker, and nothing in the record
  says the metal is bound rather than merely present.
- **Denticity, stability constants and pH dependence have no
  representation** at all, and they are most of what a coordination chemist
  needs to know.

Charge conservation on complexation is covered in `tests/test_gold_chloride.py`
and not repeated here.
"""
import pytest

pytest.importorskip("rdkit")

from rdkit import Chem

from chemtrans import ChemTransEngine, ReactionTemplate
from chemtrans.chemistry import atom_inventory, parse_molecule

EDTA_ACID = "OC(=O)CN(CC(=O)O)CCN(CC(=O)O)CC(=O)O"
EDTA_4MINUS = "[O-]C(=O)CN(CC(=O)[O-])CCN(CC(=O)[O-])CC(=O)[O-]"
ETHYLENEDIAMINE = "NCCN"
GLYCINATE = "[O-]C(=O)CN"
ACETYLACETONATE = "CC(=O)[CH-]C(C)=O"
CITRATE_3MINUS = "[O-]C(=O)CC(O)(CC(=O)[O-])C(=O)[O-]"
AMMONIA = "N"

COMPLEXATION = ReactionTemplate(
    name="ammine_complexation",
    reaction_smarts="[NH3:1].[Cu+2:2]>>[NH3:1]->[Cu+2:2]",
    reaction_class="complexation",
    evidence="literature", confidence=0.6,
    conditions={"medium": "aqueous", "log_K": "4.1"})

CHELATION = ReactionTemplate(
    name="ethylenediamine_chelation",
    # The ring closure is what makes this a chelate rather than two separate
    # coordinate bonds. Reusing map number 5 twice instead would duplicate
    # the metal; see the mass-balance test below.
    reaction_smarts="[NH2:1][CH2:2][CH2:3][NH2:4].[Ni+2:5]"
                    ">>[N:1]1[CH2:2][CH2:3][N:4]->[Ni+2:5]<-1",
    reaction_class="complexation",
    evidence="literature", confidence=0.6,
    conditions={"denticity": "2", "log_K1": "7.5"})


# ==========================================================================
# Ligands, metals and coordinate bonds
# ==========================================================================

@pytest.mark.parametrize("name,smiles,formula", [
    ("EDTA, free acid", EDTA_ACID, "C10H16N2O8"),
    ("EDTA tetraanion", EDTA_4MINUS, "C10H12N2O8-4"),
    ("ethylenediamine", ETHYLENEDIAMINE, "C2H8N2"),
    ("glycinate", GLYCINATE, "C2H4NO2-"),
    ("acetylacetonate", ACETYLACETONATE, "C5H7O2-"),
    ("citrate trianion", CITRATE_3MINUS, "C6H5O7-3"),
])
def test_common_chelating_ligands_are_representable(name, smiles, formula):
    assert parse_molecule(smiles).formula == formula


@pytest.mark.parametrize("ion,charge", [
    ("[Ca+2]", 2), ("[Fe+3]", 3), ("[Pb+2]", 2), ("[Mg+2]", 2),
    ("[Cu+2]", 2), ("[Ni+2]", 2),
])
def test_metal_ions_carry_their_charge(ion, charge):
    assert parse_molecule(ion).formal_charge == charge


def test_coordinate_bonds_are_representable():
    """RDKit's dative bond notation, which is more than the graph model
    strictly promised."""
    complexed = parse_molecule("N->[Cu+2]")
    assert complexed.formal_charge == 2
    bonds = [b.GetBondType() for b in
             Chem.MolFromSmiles("N->[Cu+2]").GetBonds()]
    assert Chem.BondType.DATIVE in bonds


def test_monodentate_complexation_runs_and_balances():
    out = ChemTransEngine([COMPLEXATION]).predict([AMMONIA, "[Cu+2]"], top_k=3)
    assert out
    report = out[0].validation
    assert report.valid
    assert report.atom_delta == {}
    assert report.net_charge == 2


def test_bidentate_chelation_runs_and_balances():
    out = ChemTransEngine([CHELATION]).predict(
        [ETHYLENEDIAMINE, "[Ni+2]"], top_k=3)
    assert out
    report = out[0].validation
    assert report.valid
    assert report.atom_delta == {}
    assert atom_inventory(list(out[0].products)) == atom_inventory(
        [parse_molecule(ETHYLENEDIAMINE), parse_molecule("[Ni+2]")])


# ==========================================================================
# The chelate ring is not a ring
# ==========================================================================

def test_rdkit_alone_does_not_perceive_the_chelate_ring():
    """Kept as the statement of what had to be worked around, since this is
    RDKit's behaviour rather than something the package fixed in place.

    The product has five atoms and five bonds, which is one cycle by Euler's
    count, and the ring-closure notation says so explicitly. RDKit reports no
    rings and marks no bond as ring-bonded, because dative bonds are left out
    of ring perception.
    """
    chelate = Chem.MolFromSmiles("C1C[NH2]->[Ni+2]<-[NH2]1")
    assert chelate.GetNumAtoms() == 5
    assert chelate.GetNumBonds() == 5          # one cycle
    assert chelate.GetRingInfo().NumRings() == 0
    assert not any(b.IsInRing() for b in chelate.GetBonds())
    dative = [b for b in chelate.GetBonds()
              if b.GetBondType() == Chem.BondType.DATIVE]
    assert len(dative) == 2
    assert not any(b.IsInRing() for b in dative)


def test_the_package_does_perceive_it():
    """What `chemtrans/chelation.py` adds: the same molecule, with
    coordinate bonds counted."""
    from chemtrans.chelation import analyze_chelation

    report = analyze_chelation("C1C[NH2]->[Ni+2]<-[NH2]1")
    assert report.covalent_ring_count == 0     # what RDKit saw
    assert len(report.chelate_rings) == 1      # what counting dative buys
    assert report.chelate_rings[0].size == 5
    assert report.chelate_rings[0].acceptor_symbol == "Ni"
    assert report.is_chelated


@pytest.mark.parametrize("smiles", ["C1CCCCC1", "C1CNCCN1"])
def test_ring_perception_works_normally_on_covalent_rings(smiles):
    """The control: ring perception is not broken in general, it simply does
    not count coordinate bonds."""
    mol = Chem.MolFromSmiles(smiles)
    assert mol.GetRingInfo().NumRings() == 1
    assert all(b.IsInRing() for b in mol.GetBonds())


def test_reusing_a_map_number_duplicates_the_metal():
    """Caught by the mass-balance check.

    The obvious way to write a bidentate chelate -- naming the metal twice in
    the product so that both nitrogens bond to it -- silently produces two
    nickel atoms from one. Before mass balance was checked this passed as
    valid, with a fabricated metal centre in the product.
    """
    duplicating = ReactionTemplate(
        name="chelation_duplicating_the_metal",
        reaction_smarts="[NH2:1][CH2:2][CH2:3][NH2:4].[Ni+2:5]"
                        ">>[N:1]([CH2:2][CH2:3][N:4]->[Ni+2:5])->[Ni+2:5]",
        evidence="literature", confidence=0.6)
    prediction = ChemTransEngine([duplicating]).predict(
        [ETHYLENEDIAMINE, "[Ni+2]"], top_k=1)[0]
    report = prediction.validation
    assert not report.valid
    assert report.atom_delta == {"Ni": 1}
    assert report.checks["no_atoms_created"] is False
    assert report.net_charge == 4              # two dications, not one


# ==========================================================================
# A complex is not distinguishable from a mixture
# ==========================================================================

def test_an_ionic_complex_has_the_same_content_as_its_free_components():
    """`[Ca+2].[EDTA4-]` is a record of two species, not a statement that
    they are bound. Chelated calcium and free calcium beside free ligand are
    the same thing here, which is the difference between a sequestered metal
    and a toxic one."""
    as_complex = parse_molecule(f"[Ca+2].{EDTA_4MINUS}")
    calcium = parse_molecule("[Ca+2]")
    ligand = parse_molecule(EDTA_4MINUS)
    assert atom_inventory([as_complex]) == atom_inventory([calcium, ligand])
    assert as_complex.formal_charge == \
        calcium.formal_charge + ligand.formal_charge
    # No coordinate bond anywhere in it.
    mol = Chem.MolFromSmiles(as_complex.canonical_smiles)
    assert Chem.BondType.DATIVE not in [b.GetBondType() for b in mol.GetBonds()]


def test_denticity_is_not_counted_anywhere():
    """EDTA is hexadentate and ammonia monodentate. Six ammonias bring the
    same six donor atoms to a metal and bind some orders of magnitude less
    tightly -- the chelate effect, which is largely entropic. Nothing counts
    donors, and nothing could use the count."""
    edta = parse_molecule(EDTA_4MINUS)
    six_ammonia = [parse_molecule(AMMONIA) for _ in range(6)]
    assert edta.formula == "C10H12N2O8-4"
    assert sum(1 for _ in six_ammonia) == 6
    # Denticity survives only as free text, and only where someone wrote it.
    assert CHELATION.conditions["denticity"] == "2"
    assert "denticity" not in COMPLEXATION.conditions


def test_stability_constants_are_free_text():
    """log K is the number that decides whether a chelator works. It sits in
    `conditions`, unvalidated and unread; `confidence` is about the template,
    not the complex."""
    assert CHELATION.conditions["log_K1"] == "7.5"
    out = ChemTransEngine([CHELATION]).predict(
        [ETHYLENEDIAMINE, "[Ni+2]"], top_k=1)[0]
    assert not hasattr(out, "log_K")
    assert not hasattr(out, "stability")
    assert out.confidence == 0.6               # a curation score, not log K


def test_protonation_states_are_separate_unlinked_molecules():
    """EDTA's chelating power is strongly pH-dependent, because only the
    deprotonated carboxylates coordinate. Each protonation state is its own
    molecule here and nothing relates them, so there is no way to ask what
    the ligand does at a given pH."""
    acid = parse_molecule(EDTA_ACID)
    tetraanion = parse_molecule(EDTA_4MINUS)
    assert acid.formal_charge == 0
    assert tetraanion.formal_charge == -4
    assert acid.canonical_smiles != tetraanion.canonical_smiles
    assert atom_inventory([acid]) != atom_inventory([tetraanion])
    assert "pH" not in COMPLEXATION.conditions
