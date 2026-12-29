"""Deuterium and tritium: hydrogen isotopes, not new elements.

Most hydrogen and element templates name `H`, which RDKit matches for `D`
and `T`, and the isotope label survives on the product. The exception is
heavy-water electrolysis: `[2H]O[2H]` and `[3H]O[3H]` carry their hydrogen
atoms explicitly in the graph where `O` has implicit hydrogens, so
`water_electrolysis` refuses them and `electrolysis` has isotope-specific
templates for the two heavy waters.

Nothing here is nuclear. Tritium decay to 3He is a change of element and
cannot be written; `tests/test_helium.py` pins that the validators only see
the element H, not the isotope.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library, template

D2, T2 = "[2H][2H]", "[3H][3H]"
D2O, T2O = "[2H]O[2H]", "[3H]O[3H]"
H2O = "O"
O2 = "O=O"


def products_of(name, reactants):
    predictions = ChemTransEngine([template(name)]).predict(reactants, top_k=5)
    assert predictions
    assert predictions[0].validation.valid
    return sorted(m.canonical_smiles for m in predictions[0].products)


# ==========================================================================
# The isotope-blind templates already carry D and T
# ==========================================================================


@pytest.mark.parametrize(
    ("heavy", "water"),
    [(D2, D2O), (T2, T2O)],
    ids=["deuterium", "tritium"],
)
def test_hydrogen_oxidation_keeps_the_isotope_label(heavy, water):
    assert products_of("hydrogen_oxidation", [heavy, heavy, O2]) == \
        sorted([water, water])


@pytest.mark.parametrize(
    ("heavy", "hydrogen_halide"),
    [(D2, "[2H]Cl"), (T2, "[3H]Cl")],
    ids=["deuterium", "tritium"],
)
def test_hydrogen_chlorine_combustion_keeps_the_isotope_label(
        heavy, hydrogen_halide):
    assert products_of("hydrogen_chlorine_combustion", [heavy, "ClCl"]) == \
        sorted([hydrogen_halide, hydrogen_halide])


@pytest.mark.parametrize(
    ("heavy", "hydrogen_bromide"),
    [(D2, "[2H]Br"), (T2, "[3H]Br")],
    ids=["deuterium", "tritium"],
)
def test_hydrogen_bromine_combustion_keeps_the_isotope_label(
        heavy, hydrogen_bromide):
    assert products_of("hydrogen_bromine_combustion", [heavy, "BrBr"]) == \
        sorted([hydrogen_bromide, hydrogen_bromide])


@pytest.mark.parametrize(
    ("heavy", "sulfide"),
    [(D2, "[2H]S[2H]"), (T2, "[3H]S[3H]")],
    ids=["deuterium", "tritium"],
)
def test_hydrogen_sulfide_formation_keeps_the_isotope_label(heavy, sulfide):
    assert products_of("hydrogen_sulfide_formation", [heavy, "[S]"]) == [sulfide]


@pytest.mark.parametrize(
    ("proton", "gas"),
    [("[2H+]", D2), ("[3H+]", T2)],
    ids=["deuterium", "tritium"],
)
def test_acid_displacement_keeps_the_isotope_label(proton, gas):
    assert products_of("magnesium_acid_displacement",
                        ["[Mg]", proton, proton]) == sorted(["[Mg+2]", gas])


# ==========================================================================
# Heavy-water electrolysis needs its own templates
# ==========================================================================


@pytest.mark.parametrize(
    ("name", "water", "gas"),
    [
        ("deuterium_oxide_electrolysis", D2O, D2),
        ("tritium_oxide_electrolysis", T2O, T2),
    ],
)
def test_heavy_water_electrolysis_maps_the_explicit_isotopes(
        name, water, gas):
    assert products_of(name, [water, water]) == sorted([O2, gas, gas])


def test_heavy_water_needs_its_own_template():
    """Control first: ordinary water electrolysis works on H2O. It returns
    nothing for D2O/T2O because their isotope atoms are explicit, which is
    what the two heavy-water templates are for."""
    assert products_of("water_electrolysis", [H2O, H2O]) == \
        sorted([O2, "[H][H]", "[H][H]"])

    water_engine = ChemTransEngine([template("water_electrolysis")])
    assert water_engine.predict([D2O, D2O]) == []
    assert water_engine.predict([T2O, T2O]) == []

    deuterium_engine = ChemTransEngine([template("deuterium_oxide_electrolysis")])
    assert deuterium_engine.predict([T2O, T2O]) == []
    tritium_engine = ChemTransEngine([template("tritium_oxide_electrolysis")])
    assert tritium_engine.predict([D2O, D2O]) == []


def test_mixed_water_is_not_written():
    """HDO (`[2H]O`) is a real species and is deliberately outside the two
    pure-isotope electrolysis templates."""
    mixed = "[2H]O"
    assert ChemTransEngine([template("deuterium_oxide_electrolysis")]).predict(
        [mixed, mixed]) == []
    assert ChemTransEngine([template("tritium_oxide_electrolysis")]).predict(
        [mixed, mixed]) == []


def test_the_isotope_templates_are_in_the_electrolysis_family():
    names = {t.name for t in library.group("electrolysis")}
    assert names == {"water_electrolysis", "deuterium_oxide_electrolysis",
                      "tritium_oxide_electrolysis"}


# ==========================================================================
# Deuterium combustion has an isotope-specific template
# ==========================================================================


def test_deuterium_combustion_maps_the_explicit_isotopes():
    assert products_of("deuterium_combustion", [D2, D2, O2]) == sorted([D2O, D2O])


def test_deuterium_combustion_is_deuterium_only():
    """Control first: it fires on D2. It refuses H2 and T2, which the
    isotope-blind hydrogen_oxidation accepts, so the two are not the same
    template."""
    deuterium = ChemTransEngine([template("deuterium_combustion")])
    assert deuterium.predict([D2, D2, O2])

    assert deuterium.predict(["[H][H]", "[H][H]", O2]) == []
    assert deuterium.predict([T2, T2, O2]) == []
    assert deuterium.predict([D2, "[H][H]", O2]) == []
    assert ChemTransEngine([template("hydrogen_oxidation")]).predict(
        [T2, T2, O2])


def test_deuterium_combustion_repeats_hydrogen_oxidation():
    """The two give the same products for D2, so a library holding both
    reports the reaction twice. Pinned so that it is a known cost."""
    both = ChemTransEngine([template("hydrogen_oxidation"), template("deuterium_combustion")])
    found = both.predict([D2, D2, O2], top_k=5)
    assert sorted(p.template_name for p in found) == ["deuterium_combustion", "hydrogen_oxidation"]
    assert len({tuple(sorted(m.canonical_smiles for m in p.products))
                for p in found}) == 1
