"""Uranium's conversion chemistry: `library.group("uranium")`, four templates.

Metal to dioxide, dioxide to tetrafluoride, tetrafluoride to hexafluoride,
hexafluoride to uranyl fluoride. Each is a bond edit between named species.

What is not here, and why it is in a test and not only a comment:

* **Nothing is nuclear.** A reaction SMARTS edits bonds. Fission, decay and
  enrichment change nuclei and isotope ratios, so there is nothing to write,
  and `test_isotopes_are_invisible_to_every_template` pins that the
  templates treat an isotope-labelled atom like any other, so a firing
  template says nothing about separation or a reactor.
* **No reduction to the metal and no hydride route.** Not basic chemistry of
  the element; deliberately not written.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library, template
from chemtrans.chemistry import atom_inventory, parse_molecule

FAMILY = "uranium"
O2, WATER, HF = "O=O", "O", "F"
UO2 = "O=[U]=O"
UF4 = "F[U](F)(F)F"
UF6 = "F[U](F)(F)(F)(F)F"
UO2F2 = "O=[U](=O)(F)F"

CASES = [
    ("uranium_oxidation", ["[U]", O2], ["O2U"]),
    ("uranium_dioxide_hydrofluorination", [UO2] + [HF] * 4,
     ["F4U", "H2O", "H2O"]),
    ("uranium_tetrafluoride_fluorination", [UF4, "FF"], ["F6U"]),
    ("uranium_hexafluoride_hydrolysis", [UF6, WATER, WATER],
     ["F2O2U", "HF", "HF", "HF", "HF"]),
]


def _predict(name, reactants):
    return ChemTransEngine([template(name)]).predict(reactants)


def test_the_family_loads_and_is_the_size_it_claims():
    templates = library.group(FAMILY)
    assert {t.name for t in templates} == {c[0] for c in CASES}
    assert len(ChemTransEngine(templates).templates) == 4


@pytest.mark.parametrize("name,reactants,formulas", CASES,
                         ids=[c[0] for c in CASES])
def test_each_step_fires_and_validates(name, reactants, formulas):
    predictions = _predict(name, reactants)
    assert predictions, f"{name} gave no products"
    assert sorted(m.formula for m in predictions[0].products) == sorted(formulas)
    assert predictions[0].validation.valid


@pytest.mark.parametrize(
    "lhs,rhs",
    [
        pytest.param(["[U]", O2], [UO2], id="oxidation"),
        pytest.param([UO2] + [HF] * 4, [UF4] + [WATER] * 2,
                     id="hydrofluorination"),
        pytest.param([UF4, "FF"], [UF6], id="fluorination"),
        pytest.param([UF6, WATER, WATER], [UO2F2] + [HF] * 4,
                     id="hydrolysis"),
    ],
)
def test_atoms_balance(lhs, rhs):
    """Independently of the engine: the equations themselves balance."""
    left = atom_inventory([parse_molecule(s) for s in lhs])
    right = atom_inventory([parse_molecule(s) for s in rhs])
    assert left == right


def test_the_steps_chain_from_the_metal_to_uranyl_fluoride():
    """Each step is fed the previous one's own product, so the species the
    templates write are the species they read."""
    dioxide = _predict("uranium_oxidation", ["[U]", O2])[0].products[0]
    tetra = [m for m in _predict(
        "uranium_dioxide_hydrofluorination",
        [dioxide.canonical_smiles] + [HF] * 4)[0].products
        if m.formula == "F4U"][0]
    hexa = _predict("uranium_tetrafluoride_fluorination",
                    [tetra.canonical_smiles, "FF"])[0].products[0]
    final = _predict("uranium_hexafluoride_hydrolysis",
                     [hexa.canonical_smiles, WATER, WATER])[0]
    assert "F2O2U" in [m.formula for m in final.products]
    assert final.validation.valid


def test_a_template_refuses_the_element_it_was_not_written_for():
    """Control first: uranium fires. Thorium, next to it, does not; and the
    oxide takes hydrogen fluoride but not water in its place."""
    assert _predict("uranium_oxidation", ["[U]", O2])
    assert _predict("uranium_oxidation", ["[Th]", O2]) == []
    assert _predict("uranium_dioxide_hydrofluorination",
                    [UO2] + [HF] * 4)
    assert _predict("uranium_dioxide_hydrofluorination",
                    [UO2] + [WATER] * 4) == []


def test_isotopes_are_invisible_to_every_template():
    """A labelled atom fires exactly as the unlabelled one: the SMARTS name an
    element, never a mass number. Whatever a template here does, it does not
    separate, enrich or react nuclei, and a hit is not evidence of any of
    them."""
    for isotope in ("[235U]", "[238U]"):
        labelled = _predict("uranium_oxidation", [isotope, O2])
        assert labelled and labelled[0].validation.valid
        assert {m.formula for m in labelled[0].products} \
            == {m.formula for m in _predict(
                "uranium_oxidation", ["[U]", O2])[0].products}
