import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate


def test_parse_canonical_smiles():
    engine = ChemTransEngine()
    mol = engine.molecule("CCO")
    assert mol.canonical_smiles
    assert mol.formula == "C2H6O"
    assert mol.atom_count == 3


def test_forward_template_execution():
    # A graph-edit smoke test only; deliberately not presented as a real reaction.
    engine = ChemTransEngine([ReactionTemplate(
        name="illustrative_bond_order_change",
        reaction_smarts="[C:1]=[C:2]>>[C:1]-[C:2]",
        reaction_class="illustrative",
        confidence=0.1,
        evidence="hypothesis",
    )])
    result = engine.predict(["C=C"])
    assert result
    assert result[0].products[0].canonical_smiles == "CC"


def test_wrong_reactant_arity_returns_no_products():
    engine = ChemTransEngine([ReactionTemplate(
        name="two_input_rule",
        reaction_smarts="[C:1].[O:2]>>[C:1][O:2]",
    )])
    assert engine.predict(["C"]) == []
