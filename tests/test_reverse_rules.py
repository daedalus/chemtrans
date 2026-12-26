"""Reverse rules for the condensations: `imine_formation` and
`acetal_formation`.

The oracle is the round trip `tests/test_sugars.py` uses for the glycoside:
run the forward reaction, apply `reverse_smarts` to the product, require the
forward reactants back. Each reverse also has a control that it leaves alone
what it should not touch, asserted after the sound input passes.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import execute_reaction, parse_molecule

#: template -> a forward input whose product the reverse must undo.
FORWARD_INPUTS = {
    "imine_formation": ["CC(C)=O", "CN"],
    "acetal_formation": ["CC=O", "CO", "CO"],
}


def canonical(smiles_or_molecules):
    return sorted((parse_molecule(m) if isinstance(m, str) else m)
                  .canonical_smiles for m in smiles_or_molecules)


def back_from(template, smiles):
    return [canonical(s) for s in execute_reaction(
        template.reverse_smarts, [parse_molecule(smiles)], max_products=50)]


def product_of(name, reactants):
    out = ChemTransEngine([library.template(name)]).predict(reactants, top_k=1)
    assert out, f"{name} did not fire on {reactants}"
    return out[0].products[0]


@pytest.mark.parametrize("name", sorted(FORWARD_INPUTS))
def test_the_reverse_gives_back_the_forward_reactants(name):
    template = library.template(name)
    reactants = FORWARD_INPUTS[name]
    product = product_of(name, reactants)

    assert template.reversible
    assert canonical(reactants) in [
        canonical(s) for s in execute_reaction(
            template.reverse_smarts, [product], max_products=50)]


@pytest.mark.parametrize("name,smiles", [
    ("imine_formation", "CC(=O)NC"),      # amide
    ("imine_formation", "CN=C=O"),        # isocyanate
    ("acetal_formation", "CC(=O)OC"),     # ester
    ("acetal_formation", "COC(OC)OC"),    # orthoester
    ("acetal_formation", "C1OCCO1"),      # cyclic: would cut the diol C-C
    ("acetal_formation", "COC1OC(CO)C(O)C(O)C1O"),  # glycoside
])
def test_the_reverse_leaves_what_it_did_not_make_alone(name, smiles):
    """Control first: the sound input of the same template disconnects."""
    template = library.template(name)
    sound = {"imine_formation": "CC=NC", "acetal_formation": "CC(OC)OC"}[name]

    assert back_from(template, sound)
    assert back_from(template, smiles) == []


def test_the_acetal_reverse_is_not_a_cyclic_deprotection_claim():
    """Both halves of the claim in the SMARTS comment: the acyclic ketal
    deprotects, and the diol's ethylene glycol is not split into two
    methanols."""
    template = library.template("acetal_formation")

    assert ["CC(C)=O", "CO", "CO"] in [
        sorted(x) for x in back_from(template, "CC(C)(OC)OC")]
    assert back_from(template, "CC1OCCO1") == []


def test_acetal_and_imine_targets_are_reachable_backwards():
    for name, target in [("imine_formation", "CC=NC"),
                         ("acetal_formation", "COC(C)OC")]:
        reactants = {"imine_formation": ["CC=O", "CN"],
                     "acetal_formation": ["CC=O", "CO"]}[name]
        engine = ChemTransEngine([library.template(name)])
        routes = engine.synthesize(starting_materials=reactants,
                                   target=target, max_steps=2)

        assert routes, f"no route to {target}"
        assert [(s.template_name, s.rule) for s in routes[0].steps] == \
            [(name, "reverse")]
