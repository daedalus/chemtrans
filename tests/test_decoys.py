"""The templates curated to be wrong, and the checks that catch them.

The rest of this suite exercises the validators with reactions that *pass*
them, which shows they do not reject good chemistry. It does not show they
reject bad chemistry, and a validator never seen failing is not known to
work.

`library.DECOYS` is the registry of known-wrong templates: each carries the
check that rejects it and the input that exposes it. This file holds two
rules together:

  - every decoy in the registry is exercised here, and must still be caught
    by the check it names;
  - every decoy case runs a curated control through the same check and
    asserts the control passes. A check that fails everything discriminates
    nothing.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, explore, library
from chemtrans.library import DECOYS, Decoy

N2 = "N#N"
PROTON = "[H+]"
WATER = "O"
ACETONE = "CC(C)=O"
METHANE = "C"
O2 = "O=O"
HYDROXIDE = "[OH-]"
N_METHYLACETAMIDE = "CNC(C)=O"
GLUCOSE = "OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O"
OZONE = "O=[O+][O-]"
BUT_2_ENE = "CC=CC"
ACETALDEHYDE = "CC=O"
GRIGNARD = "C[Mg]Br"
ACROLEIN = "C=CC=O"
CYANIDE = "[C-]#N"
LEAD_OXIDE = "O=[Pb]"
CARBON_MONOXIDE = "[C-]#[O+]"
CYCLOHEXANE = "C1CCCCC1"
HEXANE = "CCCCCC"
GLUCOPYRANOSE = "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O"
XYLOSE = "OC[C@@H](O)[C@H](O)[C@@H](O)C=O"
LIGNIN_DIMER = "COc1cc([C@H](O)[C@@H](CO)Oc2ccccc2OC)ccc1O"
TYROSINE = "N[C@@H](Cc1ccc(O)cc1)C(=O)O"
SILVER_AND_NITRIC_ACID = ["[Ag]", "O=[N+]([O-])[O-]", PROTON, PROTON]
BENZENE = "c1ccccc1"
ACETYL_CHLORIDE = "CC(=O)Cl"
ACETIC_ACID = "CC(=O)O"
ETHANOL = "CCO"
CO2 = "O=C=O"
DIMETHYLAMINE = "CNC"
HYDROGEN = "[H][H]"

#: The input each decoy is caught on, as its `counterexample` describes.
TRIGGERS = {
    "ketone_reduction_implicit_hydride": [ACETONE],
    "reduction_without_a_reductant": [ACETONE],
    "amide_activation_run_forwards": [N_METHYLACETAMIDE],
    "anode_half_reaction_missing_electrons": [WATER, WATER],
    "cathode_half_reaction_missing_electrons": [WATER, WATER],
    "nitrogenase_missing_electrons": [N2] + [PROTON] * 8,
    "methane_combustion_water_from_nowhere": [METHANE, O2],
    "enolate_formation_without_a_base": [ACETONE],
    "ozone_photolysis_implicit_hydrogen": [OZONE],
    "ozonolysis_charges_dropped": [BUT_2_ENE, OZONE],
    "lead_smelting_implicit_hydrogen": [LEAD_OXIDE, CARBON_MONOXIDE],
    "silver_parting_implicit_hydrogen": SILVER_AND_NITRIC_ACID,
    "helium_exchange_implicit_hydrogen": ["[He]", "[H][H+]"],
    "glucose_isomerase_attempt": [GLUCOSE],
    "grignard_addition_without_workup": [ACETALDEHYDE, GRIGNARD],
    "michael_addition_losing_the_charge": [ACROLEIN, CYANIDE],
    "displacement_without_electron_balance": ["[Al]", "[Fe+3]"],
    "catalytic_cracking_ring_blind": [CYCLOHEXANE],
    "pyranose_opening_in_two_fragments": [GLUCOPYRANOSE],
    "furan_closure_aromatic_carbons": [XYLOSE],
    "lignin_ketone_implicit_hydrogen": [LIGNIN_DIMER],
    "ammonium_deprotonation_charge_only": ["C[NH3+]", HYDROXIDE],
    "tyrosine_hydroxylase_without_oxygen": [TYROSINE],
    # The scope decoys: the input each wrongly accepts.
    "friedel_crafts_alkylation_any_chloride": [BENZENE, ACETYL_CHLORIDE],
    "acetal_formation_any_carbonyl": [ACETIC_ACID, ETHANOL, ETHANOL],
    # The carbonyl is a real aldehyde here: it is the alcohol slots that
    # take the acid, and the product is ethylidene diacetate.
    "acetal_formation_any_hydroxyl": [ACETALDEHYDE, ACETIC_ACID, ACETIC_ACID],
    "carbamic_acid_any_nh": [CO2, N_METHYLACETAMIDE],
    "amide_formation_any_carboxyl": ["O=C([O-])O", "CN"],
    "no2_reduction_any_nitrogen_and_oxygen": ["O=[N+]([O-])[O-]", "[O]"],
    "ozone_formation_any_oxygen": ["O=[O+][O-]", "[O]"],
    "fumarase_any_alkene": ["C=C", "O"],
    # The connectivity decoy: the input whose graph it writes wrongly.
    "aldose_reduction_fragmenting": [GLUCOSE, HYDROGEN],
}

VALIDATION_DECOYS = [d for d in DECOYS if d.stage == "validation"]
SANITIZATION_DECOYS = [d for d in DECOYS if d.stage == "product_sanitization"]
SCOPE_DECOYS = [d for d in DECOYS if d.stage == "scope"]
CONNECTIVITY_DECOYS = [d for d in DECOYS
                       if d.stage == "product_connectivity"]

#: For a scope decoy: the shipped template that got the same transformation
#: right, and the sound input it must still fire on. The trigger in
#: `TRIGGERS` is the input the decoy wrongly accepts and the shipped
#: template must refuse.
SHIPPED_INSTEAD = {
    "friedel_crafts_alkylation_any_chloride":
        ("friedel_crafts_alkylation", [BENZENE, "CCl"]),
    "acetal_formation_any_carbonyl":
        ("acetal_formation", [ACETALDEHYDE, "CO", "CO"]),
    "acetal_formation_any_hydroxyl":
        ("acetal_formation", [ACETALDEHYDE, "CO", "CO"]),
    "carbamic_acid_any_nh":
        ("carbamic_acid_formation", [CO2, DIMETHYLAMINE]),
    "amide_formation_any_carboxyl":
        ("amide_formation", [ACETIC_ACID, "CN"]),
    "no2_reduction_any_nitrogen_and_oxygen":
        ("no2_reduction_by_oxygen_atom", ["O=[N+][O-]", "[O]"]),
    "ozone_formation_any_oxygen":
        ("ozone_formation", ["O=O", "[O]"]),
    "fumarase_any_alkene":
        ("fumarase", ["OC(=O)/C=C/C(=O)O", "O"]),
}

#: For a connectivity decoy: the shipped template that writes the same
#: transformation correctly. Both run on the decoy's own trigger -- the
#: substrate was never the problem -- and what separates them is how many
#: molecules come back.
WRITTEN_CORRECTLY = {
    "aldose_reduction_fragmenting": "aldose_reduction_to_alditol",
}


def validation_of(template, reactants):
    """What the validators say about one template's first product set."""
    predictions = ChemTransEngine([template]).predict(reactants, top_k=1)
    assert predictions, f"{template.name} matched nothing on {reactants}"
    return predictions[0].validation


# --------------------------------------------------------------------------
# Every decoy is still caught, by the check it names
# --------------------------------------------------------------------------

@pytest.mark.parametrize("entry", VALIDATION_DECOYS,
                         ids=[d.name for d in VALIDATION_DECOYS])
def test_every_decoy_is_still_caught(entry: Decoy):
    """A decoy whose check starts passing is either chemistry that was fixed
    and left recorded as broken, or a validator that has stopped working.
    Both are failures.
    """
    report = validation_of(entry.build(), TRIGGERS[entry.name])

    assert report.checks[entry.caught_by] is False
    assert not report.valid
    # Sanitization is not what catches any of these: every species they
    # produce is a perfectly well-formed molecule.
    assert report.checks["rdkit_parse_and_sanitize"] is True


@pytest.mark.parametrize("entry", SANITIZATION_DECOYS,
                         ids=[d.name for d in SANITIZATION_DECOYS])
def test_every_sanitization_decoy_is_still_refused(entry: Decoy):
    """The other kind. These never reach validation: RDKit refuses the
    product, so `predict` returns nothing and the defect is only visible
    through `diagnose`, which separates "matched and broke" from "matched
    nothing".
    """
    engine = ChemTransEngine([entry.build()])
    reactants = TRIGGERS[entry.name]

    assert engine.predict(reactants) == []
    report = engine.diagnose(reactants)
    assert report["matched_nothing"] is False, "it must still match"
    assert [f["stage"] for f in report["failures"]] == [entry.stage]
    # The unsanitized product is kept, which is how the defect is read off.
    assert report["failures"][0]["raw_smiles"]


@pytest.mark.parametrize("entry", SCOPE_DECOYS,
                         ids=[d.name for d in SCOPE_DECOYS])
def test_every_scope_decoy_is_caught_by_nothing_and_refused_by_the_shipped_one(
        entry: Decoy):
    """The third kind, and the only one no validator rejects.

    Asserted in three parts, because any one alone would pass for the wrong
    reason. The decoy fires on its trigger and **validation is content**:
    that is the defect, and a decoy that failed a check here would belong in
    the registry's other half. The shipped template of the same
    transformation refuses the same input. And the shipped template still
    fires on the sound input, so "refuses everything" does not pass as
    "refuses this".
    """
    wrong = TRIGGERS[entry.name]
    shipped_name, sound = SHIPPED_INSTEAD[entry.name]

    report = validation_of(entry.build(), wrong)
    assert report.valid, "a scope decoy is one nothing catches"
    assert all(report.checks.values())
    assert not report.errors

    shipped = ChemTransEngine([library.template(shipped_name)])
    assert shipped.predict(wrong) == [], \
        f"{shipped_name} still accepts what {entry.name} got wrong"
    assert shipped.predict(sound), f"{shipped_name} stopped firing on {sound}"


@pytest.mark.parametrize("entry", CONNECTIVITY_DECOYS,
                         ids=[d.name for d in CONNECTIVITY_DECOYS])
def test_every_connectivity_decoy_passes_every_check_and_breaks_the_molecule(
        entry: Decoy):
    """The fourth kind: right substrate, wrong graph, and no check cares.

    Conservation cannot see this. Moving a bond creates no atom, destroys
    none and shifts no charge, so a template that cleaves the chain it was
    meant to reduce satisfies all four checks. Both templates run on the
    same input here, because unlike a scope decoy the substrate was never
    the problem -- what differs is that the shipped one returns the molecule
    in one piece.
    """
    trigger = TRIGGERS[entry.name]
    shipped_name = WRITTEN_CORRECTLY[entry.name]

    report = validation_of(entry.build(), trigger)
    assert report.valid, "a connectivity decoy is one nothing catches"
    assert all(report.checks.values())
    assert report.atom_delta == {}

    broken = ChemTransEngine([entry.build()]).predict(trigger, top_k=1)
    whole = ChemTransEngine([library.template(shipped_name)]).predict(
        trigger, top_k=1)
    assert whole, f"{shipped_name} stopped firing on {trigger}"
    assert len(broken[0].products) > len(whole[0].products) == 1, \
        "the decoy fragments and the shipped template does not"
    # The fragments are radicals, which sanitize without complaint.
    assert whole[0].validation.valid


@pytest.mark.parametrize("entry", DECOYS, ids=[d.name for d in DECOYS])
def test_every_decoy_is_covered_and_documented(entry: Decoy):
    """A decoy with no trigger recorded here would be a wrong template
    sitting in the package untested, and one with no counterexample is a
    trap for the next reader: it looks like curated chemistry."""
    assert entry.name in TRIGGERS
    assert len(entry.counterexample) > 40
    assert entry.stage in {"validation", "product_sanitization", "scope",
                           "product_connectivity"}
    if entry.stage == "product_connectivity":
        # Empty for the same reason as a scope decoy: no check fails. The
        # template that writes it correctly is reached through
        # WRITTEN_CORRECTLY.
        assert entry.caught_by == ""
        assert entry.name in WRITTEN_CORRECTLY
    elif entry.stage == "scope":
        # Empty on purpose: nothing catches these, and the shipped template
        # it names in `counterexample` is reached through SHIPPED_INSTEAD.
        assert entry.caught_by == ""
        assert entry.name in SHIPPED_INSTEAD
    else:
        assert entry.caught_by in {"charge_conserved", "no_atoms_created",
                                   "rdkit_parse_and_sanitize"}


def test_the_readme_counts_the_decoys_it_claims():
    """README's decoy paragraph states how many there are and how many fail
    at validation. Three successive merges each added decoys and left those
    numbers describing one side's additions only -- the prose said seven,
    then ten, with eight and eleven in the registry. Nothing caught it,
    because a count in prose is not a checked fact. Now it is one.
    """
    from pathlib import Path

    words = {7: "seven", 8: "eight", 9: "nine", 10: "ten", 11: "eleven",
             12: "twelve", 13: "thirteen", 14: "fourteen", 15: "fifteen",
             16: "sixteen", 17: "seventeen", 18: "eighteen",
             19: "nineteen", 20: "twenty", 21: "twenty-one",
             22: "twenty-two", 23: "twenty-three", 24: "twenty-four",
             25: "twenty-five", 26: "twenty-six", 27: "twenty-seven",
             28: "twenty-eight", 29: "twenty-nine",
             30: "thirty", 31: "thirty-one", 32: "thirty-two",
             33: "thirty-three"}
    readme = (Path(__file__).resolve().parent.parent / "README.md").read_text()

    total = len(DECOYS)
    validation = len(VALIDATION_DECOYS)
    assert f"half: {words[total]} templates curated to be" in readme, \
        f"README does not say there are {total} decoys"
    assert f"other {words[validation]} produce a well-formed product set" in readme, \
        f"README does not say {validation} decoys are caught at validation"
    # These two were prose and drifted: the paragraph said five were caught by
    # nothing while the registry held eight, which is exactly what the first
    # two assertions exist to stop. Checked now for the same reason.
    uncaught = len(SCOPE_DECOYS) + len(CONNECTIVITY_DECOYS)
    assert f"last {words[uncaught]} are caught by nothing" in readme, \
        f"README does not say {uncaught} decoys are caught by nothing"
    assert f"For the {words[len(SCOPE_DECOYS)]} `scope` decoys" in readme, \
        f"README does not say there are {len(SCOPE_DECOYS)} scope decoys"


def test_every_stage_is_represented():
    """Without this the split above is satisfied by a registry that holds
    only one kind, and the other branches never run."""
    assert VALIDATION_DECOYS and SANITIZATION_DECOYS and SCOPE_DECOYS \
        and CONNECTIVITY_DECOYS
    assert len(VALIDATION_DECOYS) + len(SANITIZATION_DECOYS) \
        + len(SCOPE_DECOYS) + len(CONNECTIVITY_DECOYS) == len(DECOYS)


def test_decoys_are_not_shipped():
    """`standard_templates()` must never hand a caller a template the
    library knows is wrong."""
    shipped = {t.name for t in library.standard_templates()}
    assert not shipped & {d.name for d in DECOYS}


def test_decoys_are_fresh_objects():
    """ReactionTemplate is mutable; a shared instance would let one test's
    edit reach another's engine."""
    first, second = library.decoy_templates(), library.decoy_templates()
    first[0].confidence = 0.99
    assert second[0].confidence != 0.99


def test_an_unknown_decoy_says_what_is_known():
    with pytest.raises(KeyError) as caught:
        library.decoy("no_such_decoy")
    assert "nitrogenase_missing_electrons" in str(caught.value)


# --------------------------------------------------------------------------
# The controls: the same checks must accept the sound versions
# --------------------------------------------------------------------------

def test_the_charge_check_passes_its_control():
    """Overall water electrolysis has nothing missing, and the charge check
    accepts it. Without this, the charge cases above are satisfied by a
    check that rejects everything."""
    report = validation_of(library.template("water_electrolysis"),
                           [WATER, WATER])

    assert report.checks["charge_conserved"] is True
    assert report.net_charge == 0
    assert report.valid


def test_the_mass_balance_check_passes_its_control():
    """`ketone_reduction` is the sound version of two of the decoys above:
    the same reduction with the hydrogen source written out. The check that
    rejects them accepts it."""
    report = validation_of(library.template("ketone_reduction"),
                           [ACETONE, "[H][H]"])

    assert report.checks["no_atoms_created"] is True
    assert report.atom_delta == {}
    assert report.valid


def test_the_mass_balance_check_passes_its_combustion_control():
    """`methane_combustion` is the sound version of the decoy above: the same
    equation with the second O2 supplied instead of its oxygens appearing in
    the water. The check that rejects the decoy accepts it."""
    report = validation_of(library.template("methane_combustion"),
                           [METHANE, O2, O2])

    assert report.checks["no_atoms_created"] is True
    assert report.atom_delta == {}
    assert report.valid


def test_the_mass_balance_check_accepts_the_grignard_that_stops_at_the_alkoxide():
    """`grignard_addition_without_workup` runs on to the alcohol and invents
    the proton that frees it. The shipped template stops at the magnesium
    alkoxide, and the same check accepts it."""
    report = validation_of(library.template("grignard_addition"),
                           [GRIGNARD, ACETALDEHYDE])

    assert report.checks["no_atoms_created"] is True
    assert report.atom_delta == {}
    assert report.valid


def test_the_charge_check_passes_its_deprotonation_control():
    """`enolate_formation` is the sound version: the same deprotonation with
    the base written out, so the proton has somewhere to go."""
    report = validation_of(library.template("enolate_formation"),
                           [ACETONE, HYDROXIDE])

    assert report.checks["charge_conserved"] is True
    assert report.net_charge == -1          # the hydroxide's charge, kept
    assert report.valid


def test_the_ozone_controls_pass_their_checks():
    """The sound versions of the two ozone decoys. `ozone_photolysis` is the
    same dissociation with [OH0:] on the oxygen atom, and the two-step route
    via the ozonide is what `ozonolysis_charges_dropped` should have been:
    the first step alone keeps every atom and every charge the decoy loses.
    """
    photolysis = validation_of(library.template("ozone_photolysis"), [OZONE])
    assert photolysis.checks["no_atoms_created"] is True
    assert photolysis.atom_delta == {}
    assert photolysis.valid

    ozonide = validation_of(library.template("ozonide_formation"),
                            [BUT_2_ENE, OZONE])
    assert ozonide.checks["charge_conserved"] is True
    assert ozonide.net_charge == 0
    assert ozonide.valid


def test_the_lead_smelting_control_passes_its_check():
    """`oxide_reduction_by_co` is the same reduction with [H0:] on the
    released metal. The decoy is also run on zinc oxide, where it is sound:
    the defect depends on the metal, so a test on zinc would have missed it.
    """
    smelting = validation_of(library.template("oxide_reduction_by_co"),
                             [LEAD_OXIDE, CARBON_MONOXIDE])
    assert smelting.checks["no_atoms_created"] is True
    assert smelting.atom_delta == {}
    assert smelting.valid

    on_zinc = validation_of(library.template("lead_smelting_implicit_hydrogen"),
                            ["O=[Zn]", CARBON_MONOXIDE])
    assert on_zinc.valid


def test_the_cracking_control_passes_its_check():
    """`catalytic_cracking` is the same beta scission with ;!R on all three
    carbons, so a ring never matches. Run on hexane it balances, and the
    decoy run on hexane balances too: the defect is the ring, not the edit,
    so a test on an acyclic feed would have missed it."""
    cracking = validation_of(library.template("catalytic_cracking"), [HEXANE])
    assert cracking.checks["no_atoms_created"] is True
    assert cracking.atom_delta == {}
    assert cracking.valid

    on_a_chain = validation_of(
        library.template("catalytic_cracking_ring_blind"), [HEXANE])
    assert on_a_chain.valid

    # And the sound template simply does not fire on the ring.
    assert ChemTransEngine(
        [library.template("catalytic_cracking")]).predict([CYCLOHEXANE]) == []


def test_the_silver_parting_control_passes_its_check():
    """`nitric_acid_parting` is the same reaction with [NH0] on the nitrogen
    of NO2, so the radical stays a radical."""
    report = validation_of(library.template("nitric_acid_parting"), SILVER_AND_NITRIC_ACID)

    assert report.checks["no_atoms_created"] is True
    assert report.atom_delta == {}
    assert report.valid


def test_the_helium_exchange_control_passes_its_check():
    """The same reaction with H0 on the released atom leaves it an atom."""
    report = validation_of(library.template("helium_dihydrogen_cation_exchange"),
                           ["[He]", "[H][H+]"])
    assert report.checks["no_atoms_created"] is True
    assert report.valid


def test_sanitization_passes_its_control():
    """`aldose_ketose_isomerization` is the sound version of
    `glucose_isomerase_attempt`: the same aldose-to-ketose edit on the same
    glucose, with the alpha carbon's hydrogen accounted for. The step that
    refuses the decoy accepts it, so the refusal is about the valence and
    not about the molecule being large or stereochemically busy."""
    engine = ChemTransEngine([library.template("aldose_ketose_isomerization")])
    report = engine.diagnose([GLUCOSE])

    assert report["failures"] == []
    assert report["predictions"]
    prediction = report["predictions"][0]
    assert [m.canonical_smiles for m in prediction.products] == \
        ["O=C(CO)[C@@H](O)[C@H](O)[C@H](O)CO"]          # D-fructose
    assert prediction.validation.checks["rdkit_parse_and_sanitize"] is True
    assert prediction.validation.valid
def test_the_charge_check_accepts_the_michael_adduct_enolate():
    """The decoy drops the nucleophile's charge; the shipped template puts it
    on the enolate oxygen, where it belongs, and the charge check accepts a
    product set at net -1."""
    report = validation_of(library.template("michael_addition"),
                           [ACROLEIN, CYANIDE])

    assert report.checks["charge_conserved"] is True
    assert report.net_charge == -1
    assert report.valid


def test_the_charge_check_accepts_the_balanced_displacement():
    """`displacement_without_electron_balance` leaves two electrons
    unaccounted for. `zinc_displaces_copper` moves two, balances, and is
    accepted -- same net ionic shape, same non-zero total on both sides."""
    report = validation_of(library.template("zinc_displaces_copper"),
                           ["[Zn]", "[Cu+2]"])

    assert report.checks["charge_conserved"] is True
    assert report.net_charge == 2
    assert report.valid


@pytest.mark.parametrize(
    "sound,reactant",
    [
        ("pyranose_ring_opening", GLUCOPYRANOSE),
        ("pentose_to_furfural", XYLOSE),
        ("lignin_beta_ether_cleavage", LIGNIN_DIMER),
    ],
)
def test_the_wood_pyrolysis_controls_pass(sound, reactant):
    """The sound version of each of the last three decoys, on the input that
    breaks the decoy."""
    report = validation_of(library.template(sound), [reactant])

    assert report.checks["no_atoms_created"] is True
    assert report.checks["rdkit_parse_and_sanitize"] is True
    assert report.atom_delta == {}
    assert report.valid


def test_discovery_filters_a_decoy_out_but_can_still_show_it():
    """The filter `explore` applies by default is the same check, so a
    broken template contributes nothing to a discovery run -- while
    `require_valid=False` still shows it, which is how a curator finds the
    template instead of wondering why nothing came out.
    """
    engine = ChemTransEngine([library.template("reduction_without_a_reductant")])

    assert explore(engine, [ACETONE], max_reactants=1) == []

    unfiltered = explore(engine, [ACETONE], max_reactants=1, require_valid=False)
    assert unfiltered
    assert unfiltered[0].validation.atom_delta == {"H": 2}
