"""The introductory set, and what an introductory template still cannot say.

`library.group("basic_chemistry")` holds twelve templates in three parts:
general chemistry (combustion, precipitation, displacement, two acid-base
steps), Bronsted base chemistry (alkoxide, E2) and the core organic
transformations the shipped organic set was missing (aldol, Grignard,
nitration, SNAr, acid reduction).

Enolate formation belongs in the second part and is not here: it ships in
`standard_templates()`, so a family copy would be two templates under one
name. It is still exercised below, as the shipped template it is.

Two things in here are worth more than the per-step checks.

**Net ionic equations change what charge conservation means.** Five of these
templates take bare ions, so the conserved quantity is the reactants' charge,
not zero -- hydroxide in, -1 out. `test_net_ionic_steps_conserve_the_charge_
they_started_with` pins that, because a reader who expects neutrality will
read the -1 as a bug.

**A template that fires is not a reaction that goes.** SNAr is the clearest
case the library has. `nucleophilic_aromatic_substitution` applies to
chlorobenzene and methoxide and produces anisole: it balances, it conserves
charge, every species sanitizes. The reaction does not go. Without an
electron-withdrawing group ortho or para to the halide there is nothing to
stabilize the Meisenheimer complex, and chlorobenzene with methoxide is
inert under any condition short of the 300+ C that switches the mechanism to
benzyne. Nothing in a reaction SMARTS carries activation -- it is an
electronic fact about a substituent somewhere else on the ring -- so the
engine reports the dead reaction and the live one identically. That is the
same class of gap as the contact process's operability (see
tests/test_contact_process.py), arrived at from the other direction.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library, template
from chemtrans.chemistry import atom_inventory, parse_molecule

METHANE = "C"
O2 = "O=O"
WATER = "O"
PROTON = "[H+]"
HYDROXIDE = "[OH-]"
HYDRIDE = "[H-]"
HYDROGEN = "[H][H]"
CARBONATE = "[O-]C(=O)[O-]"
CO2 = "O=C=O"
ZINC = "[Zn]"
HCL = "Cl"
ETHANOL = "CCO"
ETHYL_BROMIDE = "CCBr"
ACETONE = "CC(C)=O"
ACETALDEHYDE = "CC=O"
BENZENE = "c1ccccc1"
NITRONIUM = "[N+](=O)=O"
CHLOROBENZENE = "Clc1ccccc1"
METHOXIDE = "C[O-]"
ACETIC_ACID = "CC(=O)O"

FAMILY = "basic_chemistry"


# --------------------------------------------------------------------------
# Representation
# --------------------------------------------------------------------------

def test_the_family_loads_and_is_the_size_it_claims():
    templates = library.group(FAMILY)
    assert len(templates) == 12
    assert len(ChemTransEngine(templates).templates) == 12
    # Not a copy of the shipped one.
    assert "enolate_formation" not in {t.name for t in templates}


@pytest.mark.parametrize(
    "smiles,formula",
    [(METHANE, "CH4"), (O2, "O2"), (CARBONATE, "CO3-2"), (CO2, "CO2"),
     (ZINC, "Zn"), (NITRONIUM, "NO2+"), (METHOXIDE, "CH3O-"),
     (HYDRIDE, "H-"), (HYDROXIDE, "HO-"), (PROTON, "H+")],
)
def test_species_are_representable(smiles, formula):
    """The bare ions these templates take parse as single atoms or small
    anions; RDKit needs no coaxing for any of them."""
    assert parse_molecule(smiles).formula == formula


def test_bare_Cl_is_hydrogen_chloride_not_chloride():
    """The same trap `[S]` versus `S` sets in the contact process, and the
    reason `metal_acid_displacement` matches [ClH1] and writes [ClH0]:
    `Cl` in SMILES is HCl, because the valence fills with implicit hydrogen.
    """
    assert parse_molecule("Cl").formula == "HCl"
    assert parse_molecule("[Cl-]").formula == "Cl-"
    assert parse_molecule("[Cl]").formula == "Cl"


# --------------------------------------------------------------------------
# Every template fires, balances and validates
# --------------------------------------------------------------------------

@pytest.mark.parametrize(
    "name,reactants,formulas",
    [
        # --- general chemistry
        pytest.param("methane_combustion", [METHANE, O2, O2],
                     ["CO2", "H2O", "H2O"], id="methane_combustion"),
        pytest.param("silver_chloride_precipitation", ["[Ag+]", "[Cl-]"],
                     ["AgCl"], id="silver_chloride_precipitation"),
        pytest.param("metal_acid_displacement", [ZINC, HCL, HCL],
                     ["Cl2Zn", "H2"], id="metal_acid_displacement"),
        pytest.param("carbonate_acidification", [CARBONATE, PROTON, PROTON],
                     ["CO2", "H2O"], id="carbonate_acidification"),
        pytest.param("mineral_acid_neutralization", [PROTON, HYDROXIDE],
                     ["H2O"], id="mineral_acid_neutralization"),
        # --- Bronsted base
        pytest.param("alkoxide_formation", [ETHANOL, HYDRIDE],
                     ["C2H5O-", "H2"], id="alkoxide_formation"),
        pytest.param("e2_dehydrohalogenation", [ETHYL_BROMIDE, HYDROXIDE],
                     ["Br-", "C2H4", "H2O"], id="e2_dehydrohalogenation"),
        # --- core organic
        pytest.param("aldol_addition", [ACETALDEHYDE, ACETALDEHYDE],
                     ["C4H8O2"], id="aldol_addition"),
        pytest.param("grignard_addition", ["C[Mg]Br", ACETALDEHYDE],
                     ["C3H7BrMgO"], id="grignard_addition"),
        pytest.param("aromatic_nitration", [BENZENE, NITRONIUM],
                     ["C6H5NO2", "H+"], id="aromatic_nitration"),
        pytest.param("nucleophilic_aromatic_substitution",
                     [CHLOROBENZENE, METHOXIDE], ["C7H8O", "Cl-"],
                     id="nucleophilic_aromatic_substitution"),
        pytest.param("carboxylic_acid_reduction",
                     [ACETIC_ACID, HYDROGEN, HYDROGEN], ["C2H6O", "H2O"],
                     id="carboxylic_acid_reduction"),
    ],
)
def test_each_step_fires_and_validates(name, reactants, formulas):
    predictions = ChemTransEngine([template(name)]).predict(reactants)
    assert predictions, f"{name} gave no products"
    assert sorted(m.formula for m in predictions[0].products) == sorted(formulas)
    assert predictions[0].validation.valid


@pytest.mark.parametrize(
    "lhs,rhs,expected",
    [
        pytest.param([METHANE, O2, O2], [CO2, WATER, WATER],
                     {"C": 1, "H": 4, "O": 4}, id="methane_combustion"),
        pytest.param([ZINC, HCL, HCL], ["[Cl][Zn][Cl]", HYDROGEN],
                     {"Zn": 1, "Cl": 2, "H": 2}, id="metal_acid_displacement"),
        pytest.param([CARBONATE, PROTON, PROTON], [WATER, CO2],
                     {"C": 1, "H": 2, "O": 3}, id="carbonate_acidification"),
        pytest.param([ETHANOL, HYDRIDE], ["CC[O-]", HYDROGEN],
                     {"C": 2, "H": 7, "O": 1}, id="alkoxide_formation"),
        pytest.param([ETHYL_BROMIDE, HYDROXIDE], ["C=C", WATER, "[Br-]"],
                     {"C": 2, "H": 6, "O": 1, "Br": 1},
                     id="e2_dehydrohalogenation"),
        pytest.param([ACETALDEHYDE, ACETALDEHYDE], ["CC(O)CC=O"],
                     {"C": 4, "H": 8, "O": 2}, id="aldol_addition"),
        pytest.param([ACETIC_ACID, HYDROGEN, HYDROGEN], [ETHANOL, WATER],
                     {"C": 2, "H": 8, "O": 2},
                     id="carboxylic_acid_reduction"),
    ],
)
def test_atoms_balance(lhs, rhs, expected):
    """Independently of the engine: the equations themselves balance."""
    left = atom_inventory([parse_molecule(s) for s in lhs])
    right = atom_inventory([parse_molecule(s) for s in rhs])
    assert left == right == expected


# --------------------------------------------------------------------------
# Net ionic equations
# --------------------------------------------------------------------------

@pytest.mark.parametrize(
    "name,reactants,charge",
    [
        pytest.param("silver_chloride_precipitation", ["[Ag+]", "[Cl-]"], 0,
                     id="cation_and_anion_cancel"),
        pytest.param("carbonate_acidification",
                     [CARBONATE, PROTON, PROTON], 0, id="minus_two_plus_two"),
        pytest.param("mineral_acid_neutralization", [PROTON, HYDROXIDE], 0,
                     id="proton_and_hydroxide"),
        pytest.param("alkoxide_formation", [ETHANOL, HYDRIDE], -1,
                     id="hydride_in_alkoxide_out"),
        pytest.param("e2_dehydrohalogenation", [ETHYL_BROMIDE, HYDROXIDE], -1,
                     id="hydroxide_in_bromide_out"),
        pytest.param("aromatic_nitration", [BENZENE, NITRONIUM], +1,
                     id="nitronium_in_proton_out"),
    ],
)
def test_net_ionic_steps_conserve_the_charge_they_started_with(
        name, reactants, charge):
    """The conserved quantity is the reactants' charge, which for most of
    these is not zero. An ion in, an ion out: E2 on ethyl bromide with
    hydroxide leaves bromide, and the -1 is the hydroxide's charge kept, not
    a dropped counter-ion.
    """
    prediction = ChemTransEngine([template(name)]).predict(reactants)[0]
    assert prediction.validation.net_charge == charge
    assert prediction.validation.checks["charge_conserved"] is True
    assert prediction.validation.valid


# --------------------------------------------------------------------------
# Why the templates are written with explicit +0
# --------------------------------------------------------------------------

def test_dropping_the_explicit_plus_zero_fails_at_sanitization_and_is_silent():
    """Four of these templates were first written without it, and all four
    failed the same way: a mapped atom carries its reactant's charge into the
    product, so the water of a hydroxide deprotonation comes out as [OH2-].

    `predict` shows nothing at all for this -- the product is built and then
    discarded -- which is indistinguishable from the template not matching.
    `diagnose` is what tells the two apart, and the note on each template
    saying the +0 is required is what keeps the next curator from retyping
    the bug.
    """
    from chemtrans import ReactionTemplate

    without = ReactionTemplate(
        name="enolate_formation_keeping_the_charge",
        reaction_smarts="[CH3:1][C:2]=[O:3].[OH-:4]"
                        ">>[CH2-:1][C:2]=[O:3].[OH2:4]",
        evidence="hypothesis", confidence=0.1)

    report = ChemTransEngine([without]).diagnose([ACETONE, HYDROXIDE])
    assert report["predictions"] == []
    assert report["matched_nothing"] is False          # it matched; it failed
    assert report["failures"]
    assert report["failures"][0]["stage"] == "product_sanitization"
    assert "[OH2-]" in " ".join(report["failures"][0]["raw_smiles"])

    # The shipped version differs only in the +0, and works.
    assert ChemTransEngine([template("enolate_formation")]).predict(
        [ACETONE, HYDROXIDE])


# --------------------------------------------------------------------------
# What these templates cannot say
# --------------------------------------------------------------------------

def test_snar_fires_on_a_substrate_the_reaction_does_not_touch():
    """Chlorobenzene and methoxide: every check the engine has, passed, for a
    reaction that does not happen. Activation by an electron-withdrawing
    group is an electronic property of a substituent elsewhere on the ring,
    and no reaction SMARTS can carry it, so the template cannot be written to
    require it.

    The confidence of 0.4 is a curator's number, and it is the only thing in
    the package that marks this apart from chemistry that works.
    """
    shipped = template("nucleophilic_aromatic_substitution")
    prediction = ChemTransEngine([shipped]).predict(
        [CHLOROBENZENE, METHOXIDE])[0]

    assert [m.canonical_smiles for m in prediction.products] == \
        ["COc1ccccc1", "[Cl-]"]
    assert prediction.validation.valid
    assert prediction.validation.errors == []
    assert shipped.confidence == 0.4

    # And it fires identically on the activated substrate, where it is real.
    activated = ChemTransEngine([shipped]).predict(
        ["Clc1ccc([N+](=O)[O-])cc1", METHOXIDE])[0]
    assert activated.confidence == prediction.confidence


def test_nitration_treats_every_ring_hydrogen_as_equivalent():
    """Directing effects are absent. Toluene nitrates ortho and para; the
    template offers the meta product on the same terms, because all it sees
    is an aromatic CH."""
    products = {m.canonical_smiles
                for p in ChemTransEngine([template("aromatic_nitration")])
                .predict(["Cc1ccccc1", NITRONIUM], top_k=20)
                for m in p.products}

    assert "Cc1ccccc1[N+](=O)[O-]" in products        # ortho, favoured
    assert "Cc1ccc([N+](=O)[O-])cc1" in products      # para, favoured
    assert "Cc1cccc([N+](=O)[O-])c1" in products      # meta, minor in reality


def test_the_grignard_ignores_the_protic_group_that_would_destroy_it():
    """A Grignard reagent is quenched by any OH before it adds to anything.
    The template has no concept of that and adds to the carbonyl of a
    hydroxy aldehyde as readily as to acetaldehyde's."""
    engine = ChemTransEngine([template("grignard_addition")])

    assert engine.predict(["C[Mg]Br", "OCCC=O"])


def test_enolate_formation_ships_in_the_standard_set_not_in_this_family():
    """It belongs to the Bronsted part of this family and is deliberately
    absent from it: `standard_templates()` carries it, so a family copy would
    be two templates under one name. The shipped one takes a methyl ketone
    and hydroxide, and conserves the hydroxide's charge like the rest of the
    net ionic set above.
    """
    assert "enolate_formation" in {t.name for t in library.standard_templates()}
    assert "enolate_formation" not in {t.name for t in library.group(FAMILY)}

    prediction = ChemTransEngine(
        [template("enolate_formation")]).predict([ACETONE, HYDROXIDE])[0]
    assert prediction.validation.net_charge == -1
    assert prediction.validation.valid


def test_the_family_stays_out_of_the_default_engine():
    """Hydroxide, nitronium and bare silver have no business in a sweep over
    organic substrates, which is why this is a family and not an addition to
    the standard set."""
    default = {t.name for t in library.default_engine().templates}
    assert not default & {t.name for t in library.group(FAMILY)}
