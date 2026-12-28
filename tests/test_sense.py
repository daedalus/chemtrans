"""The chemical sense check: motifs that do not survive as drawn.

Each motif is tested twice (Rule 10): a molecule that must be flagged, and
the nearest look-alike that must not. A check that cannot fail is not a
check, and one that flags the look-alike is a filter on SMILES text.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import KNOWN_REACTIONS
from chemtrans.chemistry import parse_molecule
from chemtrans.sense import UNSTABLE_MOTIFS, unstable_motifs

# molecule, the one motif it must trigger
FLAGGED = [
    ("C=CO", "enol"),                 # vinyl alcohol -> acetaldehyde
    ("CC(O)O", "gem_diol"),           # acetaldehyde hydrate -> loses water
    ("CN=C(C)O", "imidic_acid"),      # N-methylacetimidic acid -> the amide
    ("[CH2]", "carbon_radical"),      # methylene
]

# What each flagged molecule looks like when it is fine. Every one shares
# atoms with its partner above, so a pattern that is too loose flags it.
CONTROLS = [
    "CC=O",                # the aldehyde the enol collapses to
    "CNC(C)=O",            # the amide the imidic acid collapses to
    "CC(O)=CC(C)=O",       # 1,3-diketone enol: stabilised by the carbonyl
    "Oc1ccccc1",           # phenol: an aromatic enol, stable
    "OC(O)C(Cl)(Cl)Cl",    # chloral hydrate: a gem-diol that isolates
    "OCCO",                # a diol, hydroxyls on different carbons
    "OC1OC(CO)C(O)C(O)C1O",  # a hemiacetal ring (sugar); one OH on the anomeric C
    "[N]=O",               # nitric oxide: a stable radical, not carbon
    "[Cu]",                # a metal atom: RDKit reports radical electrons
    "O=C=O",
    "O",
]


@pytest.mark.parametrize(("smiles", "motif"), FLAGGED)
def test_each_motif_is_flagged(smiles, motif):
    assert unstable_motifs(smiles) == (motif,)


@pytest.mark.parametrize("smiles", CONTROLS)
def test_the_look_alike_is_not_flagged(smiles):
    assert unstable_motifs(smiles) == ()


def test_every_motif_has_an_example_here():
    """A motif added to the table without a flagged example and a control
    would be untested."""
    assert {m for _, m in FLAGGED} == {m.name for m in UNSTABLE_MOTIFS}


def test_no_curated_product_is_flagged():
    """`KNOWN_REACTIONS` are reactions the library is meant to produce. If
    the check flagged one, it would be arguing with the curation."""
    for known in KNOWN_REACTIONS:
        for product in known.products:
            assert unstable_motifs(product) == (), (known.template_name,
                                                    product)


def test_a_molecule_object_is_accepted_as_well_as_smiles():
    assert unstable_motifs(parse_molecule("C=CO")) == ("enol",)


def test_names_come_back_in_table_order_without_repeats():
    # Two enol matches, one name.
    assert unstable_motifs("OC=CC=CO") == ("enol",)
    # An enol and a gem-diol in one molecule: both reported, in
    # `UNSTABLE_MOTIFS` order rather than the order the atoms are written.
    assert unstable_motifs("OC(O)C(O)=C") == ("enol", "gem_diol")


def test_carbonic_acid_is_not_flagged():
    """The library ships carbonic, alkylcarbonic and carbamic acid templates
    on purpose: they are real species in solution, though not isolable. The
    check does not argue with that. Recorded so the omission is a decision."""
    for smiles in ("OC(O)=O", "COC(=O)O", "CNC(=O)O"):
        assert unstable_motifs(smiles) == ()


def test_an_unparseable_smiles_is_refused_not_passed():
    with pytest.raises(ValueError):
        unstable_motifs("not a molecule")
    with pytest.raises(ValueError):
        unstable_motifs("")


def test_discovery_dict_flags_unstable_products():
    from chemtrans import ChemTransEngine, explore, library

    engine = ChemTransEngine(library.templates_for(["all"]))
    found = explore(engine, ["CCO"])
    flagged = {s: n for d in found for s, n in d.to_dict()["unstable"].items()}
    assert flagged == {"C=CO": ["enol"]}
    clean = [d for d in found if d.template_name == "primary_alcohol_oxidation"]
    assert clean and clean[0].to_dict()["unstable"] == {}


def test_discoveries_table_has_a_product_unstable_column():
    from chemtrans.query import run_query
    from chemtrans.repl import shell_database

    db = shell_database(["CC(=O)O", "CCO"])
    rows = run_query("SELECT products, product_unstable FROM discoveries "
                     "WHERE products = 'CCOC(C)=O + O'", db).rows
    assert rows and rows[0]["product_unstable"] == "- + -"


def test_route_dict_flags_an_unstable_intermediate():
    from types import SimpleNamespace as NS

    from chemtrans.models import _route_unstable

    enol, ester = parse_molecule("C=CO"), parse_molecule("CC(=O)OC")
    route = NS(target=ester, starting_materials=[enol],
               steps=[NS(products=[enol]), NS(products=[ester])])
    assert _route_unstable(route) == {"C=CO": ["enol"]}
