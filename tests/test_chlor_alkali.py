"""Chlor-alkali: electrolysis of brine, and what happens if you mix the
products.

Two templates ship in `library.group("chlor_alkali")`:

    2 NaCl + 2 H2O  ->  2 NaOH + Cl2 + H2        (membrane cell)
    Cl2 + 2 NaOH    ->  NaCl + NaOCl + H2O       (cold alkali)

The second is the first running backwards in the worst way. Chlorine and
hydroxide react, so a cell that does not keep them apart makes bleach
instead of chlorine and caustic soda; the membrane is the entire engineering
problem of the process, and no template can represent it.

Distinct from `library.group("electrolysis")`, which is water alone: there
the anode product is oxygen, here chloride outcompetes water at the anode.
Why it does -- overpotential, not thermodynamics -- is outside anything this
package computes, and the templates simply encode the outcome.

The hydrogen in the cell equation is created unmapped, the same compromise
`water_electrolysis` documents: water's hydrogens are implicit, so they
cannot be carried across an arrow.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, analyze_redox, library

SODIUM = "[Na+]"
CHLORIDE = "[Cl-]"
HYDROXIDE = "[OH-]"
WATER = "O"
CHLORINE = "ClCl"
HYDROGEN = "[H][H]"
HYPOCHLORITE = "[O-]Cl"

BRINE = [SODIUM, CHLORIDE, SODIUM, CHLORIDE, WATER, WATER]


def engine_for(name: str) -> ChemTransEngine:
    return ChemTransEngine([library.template(name)])


def products_of(name: str, reactants: list[str]) -> list[str]:
    predictions = engine_for(name).predict(reactants, top_k=10)
    assert predictions, f"{name} matched nothing on {reactants}"
    return sorted(m.canonical_smiles for m in predictions[0].products)


# --------------------------------------------------------------------------
# The cell
# --------------------------------------------------------------------------

def test_the_family_is_the_cell_and_its_failure_mode():
    assert [t.name for t in library.group("chlor_alkali")] == [
        "brine_electrolysis", "hypochlorite_formation"]


def test_the_cell_gives_chlorine_caustic_soda_and_hydrogen():
    assert products_of("brine_electrolysis", BRINE) == sorted(
        [CHLORINE, HYDROGEN, SODIUM, SODIUM, HYDROXIDE, HYDROXIDE])


def test_the_cell_equation_is_neutral_and_balances():
    """Both sodiums are carried as spectators, so unlike the Solvay net ionic
    steps this one has nothing left out."""
    prediction = engine_for("brine_electrolysis").predict(BRINE, top_k=1)[0]
    assert prediction.validation.net_charge == 0
    assert prediction.validation.atom_delta == {}
    assert prediction.validation.valid


def test_the_cell_is_a_two_electron_redox_of_chloride_and_hydrogen():
    """Chloride to chlorine at the anode, water's hydrogen to H2 at the
    cathode. `analyze_redox` sees both from the equation alone; the template
    knows nothing of either."""
    report = analyze_redox(BRINE, products_of("brine_electrolysis", BRINE))

    assert report.is_redox
    assert report.oxidized == ["Cl"]
    assert report.reduced == ["H"]
    assert report.electrons == 2


def test_the_anode_product_is_chlorine_not_oxygen():
    """The difference from `water_electrolysis`, and the one the template
    encodes rather than derives: an engine with both families loaded will
    happily report either."""
    both = ChemTransEngine([library.template("brine_electrolysis"),
                            library.template("water_electrolysis")])
    products = {m.canonical_smiles
                for p in both.predict(BRINE, top_k=20) for m in p.products}
    assert CHLORINE in products

    water_only = ChemTransEngine([library.template("water_electrolysis")])
    oxygen = {m.canonical_smiles
              for p in water_only.predict([WATER, WATER], top_k=5)
              for m in p.products}
    assert "O=O" in oxygen


# --------------------------------------------------------------------------
# Mixing the products
# --------------------------------------------------------------------------

def test_chlorine_and_hydroxide_give_bleach():
    assert products_of("hypochlorite_formation",
                       [CHLORINE, HYDROXIDE, HYDROXIDE]) == sorted(
                           [WATER, CHLORIDE, HYPOCHLORITE])


def test_bleach_formation_is_a_disproportionation():
    """One chlorine goes to -1 and the other to +1. The totals cancel, which
    is why `analyze_redox` reports the element in all three lists and counts
    one electron moved."""
    report = analyze_redox([CHLORINE, HYDROXIDE, HYDROXIDE],
                           [CHLORIDE, HYPOCHLORITE, WATER])

    assert report.is_redox
    assert report.disproportionated == ["Cl"]
    assert report.electrons == 1


def test_the_cell_products_feed_the_failure_mode():
    """What a leaking membrane does, run through the engine: the chlorine and
    the hydroxide the cell just made are handed straight back to the second
    template."""
    cell = products_of("brine_electrolysis", BRINE)
    assert CHLORINE in cell and cell.count(HYDROXIDE) == 2

    bleach = products_of("hypochlorite_formation",
                         [CHLORINE, HYDROXIDE, HYDROXIDE])
    assert HYPOCHLORITE in bleach


def test_nothing_warns_that_bleach_plus_acid_gives_chlorine_back():
    """The hazard is recorded in the template's notes and reaches a caller
    only as a prediction warning. There is no field for a hazard, and
    `conditions` is prose that no code reads: a caller who ignores the notes
    is told nothing.
    """
    template = library.template("hypochlorite_formation")
    assert "acid" in template.notes

    prediction = engine_for("hypochlorite_formation").predict(
        [CHLORINE, HYDROXIDE, HYDROXIDE], top_k=1)[0]
    assert any("acid" in w for w in prediction.warnings)
    assert prediction.conditions["temperature_C"] == "cold"


def test_hot_alkali_giving_chlorate_is_not_expressed():
    """Above about 40 C the same reagents give chlorate, not hypochlorite.
    The library has one template for the cold outcome and no way to make the
    temperature select between them."""
    names = {t.name for t in library.all_templates()}
    assert "chlorate_formation" not in names
    assert "hypochlorite_formation" in names
