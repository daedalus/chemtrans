"""Ozone: the Chapman cycle, its catalytic destruction, and ozonolysis.

One molecule, two unrelated bodies of chemistry, and both of them stress the
engine in the same place -- charge.

    O + O2  ->  O3                    formation (needs a third body)
    O3  ->  O2 + O                    photolysis (needs a photon)
    O3 + O  ->  2 O2                  recombination, closing the cycle

    NO + O3  ->  NO2 + O2             depletion, step 1
    NO2 + O  ->  NO + O2              depletion, step 2 -- the NO comes back

    C=C + O3  ->  1,2,4-trioxolane    ozonolysis, step 1
    trioxolane + Me2S  ->  2 C=O + DMSO    reductive workup

Ozone is neutral but has no neutral SMILES: it is written `O=[O+][O-]`, and
every template that consumes it has to say what becomes of both charges.
Forget and the result is either a valence error or a cation, which is the
`ozonolysis_charges_dropped` decoy. Atomic oxygen has the complementary
trap: `[O]` written back without `[OH0:]` picks up two implicit hydrogens
and the product is water, which is `ozone_photolysis_implicit_hydrogen`.
Both are in `library.DECOYS` and caught in `tests/test_decoys.py`.

What is not here. The photon: `O3 -> O2 + O` is written as though it were
thermal, and nothing distinguishes the wavelengths that give O(1D) from
those that give O(3P). The third body M that makes formation stick. The
Criegee mechanism: the molozonide, its retro-[3+2] and the recombination
are collapsed into one step, so the carbonyl oxide never appears. And the
catalytic cycle is a cycle only to the reader -- the engine applies two
templates and has no concept that the second returns the first's reagent.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import atom_inventory, parse_molecule

OZONE = "O=[O+][O-]"
OXYGEN_ATOM = "[O]"
DIOXYGEN = "O=O"
NITRIC_OXIDE = "[N]=O"
NITROGEN_DIOXIDE = "O=[N+][O-]"
BUT_2_ENE = "CC=CC"
ETHENE = "C=C"
DIMETHYL_SULFIDE = "CSC"


def products_of(template_name, reactants):
    """The first product set one family template gives, with its report."""
    engine = ChemTransEngine([library.template(template_name)])
    predictions = engine.predict(reactants, top_k=1)
    assert predictions, f"{template_name} matched nothing on {reactants}"
    return predictions[0]


# --------------------------------------------------------------------------
# Ozone itself
# --------------------------------------------------------------------------

def test_ozone_is_neutral_and_charge_separated():
    """Both facts matter: the charges cancel, so a template that drops one
    of them produces an ion from neutral reactants."""
    ozone = parse_molecule(OZONE)
    assert ozone.formula == "O3"
    assert ozone.formal_charge == 0
    assert "+" in ozone.canonical_smiles and "-" in ozone.canonical_smiles


def test_the_bent_structure_is_not_captured():
    """O3 is bent at 117 degrees with two equivalent bonds of order 1.5. The
    SMILES writes one single and one double bond and no angle at all, so the
    two terminal oxygens are distinguishable here and equivalent in reality.
    `chemtrans.resonance` is where that question belongs."""
    ozone = parse_molecule(OZONE)
    other_form = parse_molecule("[O-][O+]=O")
    assert ozone.canonical_smiles == other_form.canonical_smiles   # same graph
    assert ozone.atom_count == 3                                   # no geometry


# --------------------------------------------------------------------------
# The Chapman cycle
# --------------------------------------------------------------------------

def test_formation_from_an_oxygen_atom():
    """O + O2 -> O3."""
    prediction = products_of("ozone_formation", [DIOXYGEN, OXYGEN_ATOM])
    assert [m.formula for m in prediction.products] == ["O3"]
    assert prediction.validation.valid
    assert prediction.validation.net_charge == 0


def test_formation_needs_the_atom_and_will_not_take_two_o2():
    """3 O2 -> 2 O3 is the overall balance, and it is not this template: the
    template consumes an oxygen atom, and the photolysis that supplies it is
    a separate step. A SMARTS fixes its reactant count when it is written."""
    engine = ChemTransEngine([library.template("ozone_formation")])
    assert engine.predict([DIOXYGEN, DIOXYGEN]) == []


def test_photolysis_returns_the_atom_without_hydrogenating_it():
    """O3 -> O2 + O, with the atom still an atom. `[OH0+0:]` is what keeps it
    one: the decoy that omits it yields water instead."""
    prediction = products_of("ozone_photolysis", [OZONE])
    assert sorted(m.formula for m in prediction.products) == ["O", "O2"]
    assert prediction.validation.atom_delta == {}
    assert prediction.validation.valid


def test_recombination_closes_the_cycle():
    """O3 + O -> 2 O2."""
    prediction = products_of("ozone_recombination", [OZONE, OXYGEN_ATOM])
    assert [m.formula for m in prediction.products] == ["O2", "O2"]
    assert prediction.validation.valid


def test_the_cycle_conserves_oxygen_at_every_step():
    """Four oxygens go round it, and no step gains or loses one."""
    steps = [
        ("ozone_formation", [DIOXYGEN, OXYGEN_ATOM]),
        ("ozone_photolysis", [OZONE]),
        ("ozone_recombination", [OZONE, OXYGEN_ATOM]),
    ]
    for name, reactants in steps:
        prediction = products_of(name, reactants)
        left = atom_inventory([parse_molecule(s) for s in reactants])
        right = atom_inventory(list(prediction.products))
        assert left == right, name
        assert prediction.validation.checks["atoms_conserved"] is True


def test_the_cycle_is_a_null_cycle_and_the_engine_cannot_see_it():
    """Formation then photolysis returns the starting materials exactly: the
    Chapman cycle converts nothing, it absorbs ultraviolet. The engine runs
    the two steps as unrelated template applications -- it has no concept of
    a cycle, and the energy that is the entire point is not in the result.
    """
    formed = products_of("ozone_formation", [DIOXYGEN, OXYGEN_ATOM])
    split = products_of("ozone_photolysis",
                        [m.canonical_smiles for m in formed.products])

    start = atom_inventory([parse_molecule(s) for s in [DIOXYGEN, OXYGEN_ATOM]])
    assert atom_inventory(list(split.products)) == start
    assert sorted(m.formula for m in split.products) == ["O", "O2"]
    # The photon appears only as free text. Nothing reports that one was
    # absorbed, which is the entire function of the cycle.
    assert split.conditions == {"wavelength_nm": "<320", "phase": "gas"}


# --------------------------------------------------------------------------
# Catalytic depletion: two steps that return their reagent
# --------------------------------------------------------------------------

def test_nitric_oxide_destroys_ozone():
    """NO + O3 -> NO2 + O2. The NO is the same radical birkeland_eyde makes:
    one family's product is another's catalyst, and `[NH0:]` is needed in
    both for the same reason."""
    prediction = products_of("no_ozone_depletion", [NITRIC_OXIDE, OZONE])
    assert sorted(m.formula for m in prediction.products) == ["NO2", "O2"]
    assert prediction.validation.valid
    assert prediction.validation.net_charge == 0        # NO2 is charge-separated


def test_the_second_step_returns_the_nitric_oxide():
    """NO2 + O -> NO + O2, which is what makes the pair catalytic: one NO
    destroys many ozone molecules, and that is why trace NOx matters."""
    prediction = products_of("no2_reduction_by_oxygen_atom",
                             [NITROGEN_DIOXIDE, OXYGEN_ATOM])
    assert sorted(m.formula for m in prediction.products) == ["NO", "O2"]
    assert prediction.validation.valid


@pytest.mark.parametrize("name,sound", [
    ("ozone_formation", [DIOXYGEN, OXYGEN_ATOM]),
    ("ozone_recombination", [OZONE, OXYGEN_ATOM]),
])
@pytest.mark.parametrize("label,partner", [
    ("water for the oxygen atom", "O"),
    ("hydroxide for the oxygen atom", "[OH-]"),
    ("a metal hydroxide for the oxygen atom", "[Na]O"),
    ("the hydroxyl radical for the oxygen atom", "[OH]"),
])
def test_regression_ozone_templates_take_a_bare_oxygen_atom_and_nothing_else(
        name, sound, label, partner):
    """`[O:3]` and `[O:4]` matched any oxygen, so water gave ozone with two
    hydrogens gone, flagged only by `atoms_conserved`. A discovery run over
    the redox shelf found it. The atom is `[OX0H0+0]`: no neighbour, no
    hydrogen, no charge. Control first: the free oxygen atom still reacts.
    """
    engine = ChemTransEngine([library.template(name)])
    assert engine.predict(sound), f"control: {name} no longer fires on {sound}"

    assert engine.predict([sound[0], partner]) == [], f"{name} accepted {label}"


def test_regression_ozone_formation_does_not_take_ozone_for_dioxygen():
    """`[O:1]=[O:2]` also matched ozone's own terminal O and charged O, so
    ozone + an oxygen atom gave `[O-][O+]=[O+][O-]`, a balanced, neutral
    O4 that no check flags and that is not a species. Dioxygen is two
    neutral oxygens with one neighbour each. Control: O2 + O still gives O3.
    """
    engine = ChemTransEngine([library.template("ozone_formation")])
    assert engine.predict([DIOXYGEN, OXYGEN_ATOM])

    assert engine.predict([OZONE, OXYGEN_ATOM]) == []


@pytest.mark.parametrize("label,reactants", [
    ("nitric acid for NO2", ["O[N+](=O)[O-]", OXYGEN_ATOM]),
    ("nitrate for NO2", ["O=[N+]([O-])[O-]", OXYGEN_ATOM]),
    ("nitromethane for NO2", ["C[N+](=O)[O-]", OXYGEN_ATOM]),
    ("water for the oxygen atom", [NITROGEN_DIOXIDE, "O"]),
    ("nitric acid and water", ["O[N+](=O)[O-]", "O"]),
    ("a metal hydroxide for the oxygen atom", [NITROGEN_DIOXIDE, "[Na]O"]),
    ("hydroxide for the oxygen atom", [NITROGEN_DIOXIDE, "[OH-]"]),
])
def test_regression_no2_reduction_takes_only_no2_and_a_free_oxygen_atom(
        label, reactants):
    """`[O]=[N+][O-]` is any nitrogen with a double and a single oxygen, so
    nitric acid, nitrate and nitro compounds matched, and `[O]` is any
    oxygen, so water and hydroxide supplied the atom. A discovery run over
    nitric acid, water and a metal hydroxide returned nitrous acid and O2
    with hydrogens gone, flagged only by `atoms_accounted`. NO2 is the
    two-coordinate nitrogen; the oxygen atom has no neighbour and no hydrogen.
    Control first: NO2 and a free oxygen atom still react.
    """
    sound = [NITROGEN_DIOXIDE, OXYGEN_ATOM]
    engine = ChemTransEngine([library.template("no2_reduction_by_oxygen_atom")])
    assert engine.predict(sound), "control: the template no longer fires on NO2 + O"

    assert engine.predict(reactants) == [], f"accepted {label}"


def test_turnover_is_not_visible_to_the_engine():
    """Run both steps and the NO comes back, so the pair consumes O3 and O
    and nothing else. The engine reports two independent predictions and has
    no notion of a catalyst: `chemtrans.catalysis` is where turnover is
    counted, and it is not consulted here.
    """
    first = products_of("no_ozone_depletion", [NITRIC_OXIDE, OZONE])
    nitrogen_dioxide = [m for m in first.products if m.formula == "NO2"]
    assert len(nitrogen_dioxide) == 1

    second = products_of("no2_reduction_by_oxygen_atom",
                         [nitrogen_dioxide[0].canonical_smiles, OXYGEN_ATOM])
    returned = [m for m in second.products if m.formula == "NO"]
    assert returned
    assert returned[0].canonical_smiles == parse_molecule(NITRIC_OXIDE).canonical_smiles

    # Net: O3 + O -> 2 O2, with the NO unchanged -- summed here by hand,
    # because nothing in the engine sums steps.
    assert sorted(m.formula for m in first.products
                  if m.formula != "NO2") == ["O2"]
    assert sorted(m.formula for m in second.products
                  if m.formula != "NO") == ["O2"]


# --------------------------------------------------------------------------
# Ozonolysis
# --------------------------------------------------------------------------

def test_ozonide_formation_from_2_butene():
    """2-butene + O3 -> 3,5-dimethyl-1,2,4-trioxolane. Confirmed against
    RDKit, not from memory: the ring is C-O-O-C-O, with the two carbons
    bridged by one oxygen on one side and the peroxide on the other."""
    prediction = products_of("ozonide_formation", [BUT_2_ENE, OZONE])
    assert [m.canonical_smiles for m in prediction.products] == ["CC1OOC(C)O1"]
    assert [m.formula for m in prediction.products] == ["C4H8O3"]
    assert prediction.validation.valid
    assert prediction.validation.atom_delta == {}
    assert prediction.validation.net_charge == 0


def test_the_ozonide_keeps_every_atom_of_both_reactants():
    """Nothing leaves in a cycloaddition, which is what makes this the step
    to write before the cleavage: the third oxygen has somewhere to be."""
    prediction = products_of("ozonide_formation", [BUT_2_ENE, OZONE])
    left = atom_inventory([parse_molecule(BUT_2_ENE), parse_molecule(OZONE)])
    assert left == {"C": 4, "H": 8, "O": 3}
    assert atom_inventory(list(prediction.products)) == left


def test_reductive_cleavage_gives_two_carbonyls_and_the_sulfoxide():
    """The ozonide + Me2S -> 2 acetaldehyde + DMSO. The sulfide is written
    out because the third oxygen has to go somewhere."""
    prediction = products_of("ozonide_reductive_cleavage",
                             ["CC1OOC(C)O1", DIMETHYL_SULFIDE])
    assert sorted(m.canonical_smiles for m in prediction.products) == \
        ["CC=O", "CC=O", "CS(C)=O"]
    assert prediction.validation.valid
    assert prediction.validation.atom_delta == {}


def test_the_two_steps_together_cleave_the_double_bond():
    """2-butene -> two acetaldehydes, which is what ozonolysis is for: the
    C=C is where the molecule comes apart, so the carbonyls locate the
    double bond in the starting material."""
    ozonide = products_of("ozonide_formation", [BUT_2_ENE, OZONE])
    cleaved = products_of("ozonide_reductive_cleavage",
                          [ozonide.products[0].canonical_smiles,
                           DIMETHYL_SULFIDE])
    carbonyls = [m.canonical_smiles for m in cleaved.products
                 if m.formula == "C2H4O"]
    assert carbonyls == ["CC=O", "CC=O"]


def test_a_symmetric_alkene_gives_one_carbonyl_twice():
    """Ethene is the degenerate case: both halves of the ozonide are the
    same, so the cleavage gives formaldehyde twice and the products say
    nothing about which carbon was which."""
    ozonide = products_of("ozonide_formation", [ETHENE, OZONE])
    assert [m.formula for m in ozonide.products] == ["C2H4O3"]

    cleaved = products_of("ozonide_reductive_cleavage",
                          [ozonide.products[0].canonical_smiles,
                           DIMETHYL_SULFIDE])
    assert sorted(m.formula for m in cleaved.products) == \
        ["C2H6OS", "CH2O", "CH2O"]


def test_benzene_is_untouched_for_the_wrong_reason():
    """Ozone does not cleave benzene under ozonolysis conditions, and this
    template leaves it alone -- but only because the SMARTS says aliphatic
    `[C:1]=[C:2]` and benzene's carbons are aromatic. Aromatic stabilization
    is the real reason and is nowhere in the template. A Kekule-written ring
    would be attacked, which is a property of the input string rather than
    of the chemistry.
    """
    engine = ChemTransEngine([library.template("ozonide_formation")])
    assert engine.predict(["c1ccccc1", OZONE]) == []


def test_alkene_stereochemistry_is_discarded():
    """trans-2-butene and 2-butene without stereochemistry give the same
    ozonide here. Real ozonolysis is stereoselective in the ozonide-forming
    step, and the cleavage destroys the alkene's geometry anyway -- but the
    engine is silent for neither reason: it simply does not carry the
    stereocentre through."""
    with_geometry = products_of("ozonide_formation", ["C/C=C/C", OZONE])
    without = products_of("ozonide_formation", [BUT_2_ENE, OZONE])
    assert with_geometry.products[0].canonical_smiles == \
        without.products[0].canonical_smiles
    assert "/" not in with_geometry.products[0].canonical_smiles


# --------------------------------------------------------------------------
# What a match does not say
# --------------------------------------------------------------------------

def test_every_family_template_warns_that_it_is_a_hypothesis():
    """Ozonides are explosive and ozone is acutely toxic. Neither fact is
    expressible in a reaction SMARTS, and the engine attaches the same
    generic caveat to these as to an esterification."""
    cases = [
        ("ozone_formation", [DIOXYGEN, OXYGEN_ATOM]),
        ("ozone_photolysis", [OZONE]),
        ("ozone_recombination", [OZONE, OXYGEN_ATOM]),
        ("no_ozone_depletion", [NITRIC_OXIDE, OZONE]),
        ("no2_reduction_by_oxygen_atom", [NITROGEN_DIOXIDE, OXYGEN_ATOM]),
        ("ozonide_formation", [BUT_2_ENE, OZONE]),
        ("ozonide_reductive_cleavage", ["CC1OOC(C)O1", DIMETHYL_SULFIDE]),
    ]
    assert len(cases) == len(library.group("ozone"))
    for name, reactants in cases:
        prediction = products_of(name, reactants)
        assert any("hypothesis" in w for w in prediction.warnings), name


def test_the_conditions_recorded_are_carried_not_checked():
    """Three of the templates carry `conditions` -- -78 C for the ozonide,
    a wavelength for the photolysis, a third body for the formation. A
    prediction echoes them verbatim and nothing validates or acts on them:
    they document the gap, they do not close it. Warm the ozonide to room
    temperature and the only thing that changes is the free text.
    """
    by_name = {t.name: t for t in library.group("ozone")}
    assert by_name["ozonide_formation"].conditions["temperature_C"] == "-78"
    assert by_name["ozone_photolysis"].conditions["wavelength_nm"] == "<320"
    assert by_name["ozone_formation"].conditions["third_body"] == "required"

    prediction = products_of("ozonide_formation", [BUT_2_ENE, OZONE])
    assert prediction.conditions == by_name["ozonide_formation"].conditions

    warmed = library.template("ozonide_formation")
    warmed.conditions = dict(warmed.conditions, temperature_C="25")
    hotter = ChemTransEngine([warmed]).predict([BUT_2_ENE, OZONE], top_k=1)[0]
    assert hotter.products[0].canonical_smiles == \
        prediction.products[0].canonical_smiles
    assert hotter.confidence == prediction.confidence
    assert hotter.validation.valid is prediction.validation.valid


def test_an_empty_feed_matches_nothing():
    engine = ChemTransEngine(library.group("ozone"))
    assert engine.predict([]) == []


def test_ozone_alone_only_dissociates():
    """One reactant, the whole family loaded: nothing bimolecular can fire,
    and ozone does not react with a second copy of itself here."""
    engine = ChemTransEngine(library.group("ozone"))
    names = {p.template_name for p in engine.predict([OZONE])}
    assert names == {"ozone_photolysis"}
    assert engine.predict([OZONE, OZONE]) == []
