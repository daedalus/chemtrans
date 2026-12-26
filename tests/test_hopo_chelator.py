"""Building 3,4,3-LI(1,2-HOPO), and what is still not known about it once
it is built.

The ligand trialled as HOPO 14-1 is an oral actinide chelator: four
1-hydroxypyridin-2-one arms amide-coupled to a spermine backbone, gripping
a tetravalent metal through eight oxygens. It is a good test of this
package's reach in both directions, because the two halves of it fail
differently.

- **The synthesis is in reach.** Four amide couplings onto a polyamine is
  exactly the graph edit `active_ester_aminolysis` makes, and running it
  four times over spermine gives C34H38N8O12 -- the ligand, atom for atom.
  The disconnection runs backwards too.
- **The coordination is describable.** `chemtrans/chelation.py` reports the
  four five-membered chelate rings and an octadentate ligand once the
  complex is drawn.
- **Whether any of it works is not.** No conditions, no yields, no
  protecting-group strategy -- the published route carries benzyl groups
  this template knows nothing about -- and, for the chelation, no affinity
  and no selectivity. A decorporation agent is chosen on holding Pu(IV)
  more tightly than the Fe(III) and Zn(II) it must leave alone, and that
  quantity has no representation anywhere in this package.
"""
import pytest

pytest.importorskip("rdkit")

from rdkit import Chem

from chemtrans import ChemTransEngine, library, template
from chemtrans.chelation import analyze_chelation, ligand_denticity
from chemtrans.chemistry import parse_molecule

#: The 1,2-HOPO arm as its succinimidyl ester. The published route uses a
#: benzyl-protected thiazolide instead; the activated ester is the same
#: disconnection with a leaving group RDKit can write.
HOPO_ARM = "O=C(ON1C(=O)CCC1=O)c1cccc(=O)n1O"
N_HYDROXYSUCCINIMIDE = "O=C1CCC(=O)N1O"
SPERMINE = "NCCCNCCCCNCCCN"

#: 3,4,3-LI(1,2-HOPO) itself, as the four couplings assemble it.
HOPO_14_1 = ("O=C(NCCCN(CCCCN(CCCNC(=O)c1cccc(=O)n1O)C(=O)c1cccc(=O)n1O)"
             "C(=O)c1cccc(=O)n1O)c1cccc(=O)n1O")

#: The bite of one arm: the ring oxo and the N-hydroxyl oxygen next to it.
BITE = "[OX1]=[c;r6]:[n;r6]-[OX2H1]"

COUPLING = template("active_ester_aminolysis")


def engine() -> ChemTransEngine:
    return ChemTransEngine([template("active_ester_aminolysis")])


def couple(current: list[str]) -> list[str]:
    """One more arm onto everything in `current`."""
    grown = set()
    for substrate in current:
        for prediction in engine().predict([HOPO_ARM, substrate], top_k=20):
            for molecule in prediction.products:
                if molecule.canonical_smiles != N_HYDROXYSUCCINIMIDE:
                    grown.add(molecule.canonical_smiles)
    return sorted(grown)


def on_zirconium(ligand: str) -> str:
    """The ligand with every arm's bite bound to one Zr(IV).

    Zr(IV) is the usual non-radioactive stand-in for Pu(IV): same charge,
    similar radius, and it can be handled on a bench.
    """
    mol = Chem.MolFromSmiles(ligand)
    editable = Chem.RWMol(mol)
    metal = editable.AddAtom(Chem.Atom("Zr"))
    for oxo, _carbon, _nitrogen, hydroxyl in mol.GetSubstructMatches(
            Chem.MolFromSmarts(BITE)):
        editable.AddBond(oxo, metal, Chem.BondType.DATIVE)
        editable.AddBond(hydroxyl, metal, Chem.BondType.DATIVE)
    complexed = editable.GetMol()
    Chem.SanitizeMol(complexed)
    return Chem.MolToSmiles(complexed)


# ==========================================================================
# The couplings
# ==========================================================================

def test_one_arm_goes_on_and_the_leaving_group_comes_off():
    predictions = engine().predict([HOPO_ARM, SPERMINE], top_k=20)
    assert predictions
    for prediction in predictions:
        products = {m.canonical_smiles for m in prediction.products}
        assert N_HYDROXYSUCCINIMIDE in products
        # Nothing invented and nothing lost: the ester's oxygen leaves with
        # the succinimide, which is why this needs no water.
        assert prediction.validation.valid
        assert prediction.validation.atom_delta == {}


def test_both_amines_of_spermine_react():
    """A terminal NH2 gives the secondary amide, an internal NH the
    tertiary one. The template produces both and says nothing about which
    the flask gives: `notes` is explicit that the order and the statistics
    are not modelled."""
    products = couple([SPERMINE])
    assert len(products) == 2
    assert any("NC(=O)" in p or p.startswith("NCCCNCCCCNCCCNC(=O)")
               for p in products)
    assert "order or the statistics" in COUPLING.notes


def test_four_couplings_assemble_the_ligand():
    """The end to end check: spermine plus four arms is the drug's ligand,
    atom for atom. The route is not a claim that it runs -- see the
    protecting groups it ignores, below."""
    current = [SPERMINE]
    for _ in range(4):
        current = couple(current)
    assert HOPO_14_1 in current
    assembled = parse_molecule(HOPO_14_1)
    assert assembled.formula == "C34H38N8O12"
    assert assembled.formal_charge == 0


def test_an_amide_is_not_acylated_twice():
    """The amine pattern excludes a nitrogen already bearing an acyl group,
    so growing the chain terminates at the fourth arm instead of running
    away over the amides it has just made."""
    current = [SPERMINE]
    for _ in range(5):
        current = couple(current)
    assert all(parse_molecule(p).formula == "C34H38N8O12" for p in current)


# ==========================================================================
# The disconnection
# ==========================================================================

def test_the_amide_disconnects_back_to_spermine_and_the_arm():
    mono = "NCCCNCCCCNCCCNC(=O)c1cccc(=O)n1O"
    routes = engine().synthesize([HOPO_ARM, SPERMINE], mono,
                                 max_steps=2, top_k=5)
    assert routes
    step = routes[0].steps[0]
    assert step.template_name == "active_ester_aminolysis"
    reactants = {m.canonical_smiles for m in step.reactants}
    assert reactants == {HOPO_ARM, SPERMINE}
    assert any("requires expert review" in w for w in routes[0].warnings)


def test_the_reverse_does_not_claim_to_know_the_reagent():
    """The disconnection writes the acyl half back as the succinimidyl
    ester, and those atoms are not in the amide. Run forwards that is a
    reagent out of nowhere, which is why it also ships as a decoy."""
    assert COUPLING.reversible
    assert "ON1C(=O)CCC1=O" in COUPLING.reverse_smarts
    caught = {d.name: d for d in library.DECOYS}
    assert caught["amide_activation_run_forwards"].caught_by == "no_atoms_created"


def test_the_reverse_arity_stays_within_the_engine_bound():
    built = engine()
    arity = built._reverse_arity["active_ester_aminolysis"]
    assert arity == 1
    assert arity <= ChemTransEngine.MAX_REVERSE_ARITY


# ==========================================================================
# What the assembled ligand does, and what is still unknown
# ==========================================================================

def test_the_assembled_ligand_is_octadentate_on_zirconium():
    complexed = on_zirconium(HOPO_14_1)
    report = analyze_chelation(complexed)
    assert sorted(r.size for r in report.chelate_rings) == [5, 5, 5, 5]
    assert sum(report.denticity.values()) == 8
    binding = ligand_denticity(complexed)
    assert len(binding) == 1              # one ligand, not eight
    assert binding[0].denticity == 8
    assert binding[0].acceptor_symbol == "Zr"


def test_the_free_ligand_is_not_a_complex():
    """The limitation that neither half of this can get around: the metal
    has to be drawn. The ligand on its own is four pyridinone rings and no
    chelate ring at all."""
    report = analyze_chelation(HOPO_14_1)
    assert report.covalent_ring_count == 4
    assert report.chelate_rings == ()
    assert not report.is_chelated


def test_the_route_does_not_claim_the_chemistry_runs():
    """What the template says it leaves out, in its own words. The real
    route protects the hydroxypyridinone oxygens as benzyl ethers and
    removes them at the end; nothing here represents a protecting group,
    so the arms are coupled bare."""
    assert COUPLING.evidence == "literature"
    assert COUPLING.confidence < 1.0
    for absent in ("Activation", "base and solvent"):
        assert absent in COUPLING.notes
    assert not COUPLING.conditions           # none are inferred, ever


def test_affinity_and_selectivity_are_absent():
    """The question a decorporation agent is actually chosen on. Eight
    donors is a count; whether they hold Pu(IV) over Fe(III) is not here,
    and the report says so rather than leaving it to be assumed."""
    report = analyze_chelation(on_zirconium(HOPO_14_1))
    assert any("not affinity" in l for l in report.limitations)
    assert any("largely entropic and is not computed" in l
               for l in report.limitations)
