"""Strong acids and strong bases: the `strong_acid_base` family.

`library.group("strong_acid_base")` holds nine templates: four strong acids
ionizing into water (HCl, HBr and HI as one; nitric; sulfuric for its first
proton; perchloric), hydronium with hydroxide, the three oxoacids with
hydroxide, the alkali and the alkaline-earth hydroxides dissociating, and
carbon dioxide taken up by hydroxide.

Three things in here are worth more than the per-template checks.

**Strong is a list, not a computation.** The SMARTS names the acids and
bases; nothing derives that nitric acid ionizes and acetic acid does not.
Hydrogen fluoride is the sharp case: `hydrohalic_acid_neutralization`
accepts it and `hydrohalic_acid_ionization` does not, and both are right,
because neutralization does not depend on strength and ionization does.

**Ionization writes the proton as hydronium, not as `[H+]`.** The acid's
proton then has a mapped origin and lands on the water that took it. That is
why an ionization has two reactants, and why the hydronium it writes is the
input `hydronium_neutralization` reads: the two-step route and the direct
`acid + hydroxide` route reach the same anion.

**RDKit stores perchloric acid as Cl+3 with three O-.** `OCl(=O)(=O)=O` does
not survive sanitization as written, so the perchloric templates are written
for the form RDKit holds. `test_rdkit_stores_perchloric_acid_as_chlorine_plus_three`
pins it: if RDKit changes, that test fails and the comment in the library is
the thing to update.
"""

import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import parse_molecule

PROTON, HYDROXIDE, HYDRONIUM = "[H+]", "[OH-]", "[OH3+]"
NITRIC, SULFURIC, PERCHLORIC = "O[N+](=O)[O-]", "OS(=O)(=O)O", "OCl(=O)(=O)=O"
PERCHLORATE = "[O-][Cl+3]([O-])([O-])[O-]"

#: (template, reactants, products), the products as RDKit canonicalizes them
#: after running the template, not as written from memory.
CASES = [
    ("hydrohalic_acid_ionization", ["Cl", "O"], ["[Cl-]", HYDRONIUM]),
    ("hydrohalic_acid_ionization", ["Br", "O"], ["[Br-]", HYDRONIUM]),
    ("hydrohalic_acid_ionization", ["I", "O"], ["[I-]", HYDRONIUM]),
    ("nitric_acid_ionization", [NITRIC, "O"], ["O=[N+]([O-])[O-]", HYDRONIUM]),
    ("sulfuric_acid_ionization", [SULFURIC, "O"], ["O=S(=O)([O-])O", HYDRONIUM]),
    ("perchloric_acid_ionization", [PERCHLORIC, "O"], [PERCHLORATE, HYDRONIUM]),
    ("hydronium_neutralization", [HYDRONIUM, HYDROXIDE], ["O", "O"]),
    ("strong_oxoacid_neutralization", [NITRIC, HYDROXIDE], ["O=[N+]([O-])[O-]", "O"]),
    ("strong_oxoacid_neutralization", [SULFURIC, HYDROXIDE], ["O=S(=O)([O-])O", "O"]),
    ("strong_oxoacid_neutralization", ["OS(=O)(=O)[O-]", HYDROXIDE], ["O=S(=O)([O-])[O-]", "O"]),
    ("strong_oxoacid_neutralization", [PERCHLORIC, HYDROXIDE], [PERCHLORATE, "O"]),
    ("alkali_hydroxide_dissociation", ["[Li]O"], ["[Li+]", HYDROXIDE]),
    ("alkali_hydroxide_dissociation", ["[Na]O"], ["[Na+]", HYDROXIDE]),
    ("alkali_hydroxide_dissociation", ["[K]O"], ["[K+]", HYDROXIDE]),
    ("alkali_hydroxide_dissociation", ["[Rb]O"], ["[Rb+]", HYDROXIDE]),
    ("alkali_hydroxide_dissociation", ["[Cs]O"], ["[Cs+]", HYDROXIDE]),
    ("alkaline_earth_hydroxide_dissociation", ["O[Ca]O"], ["[Ca+2]", HYDROXIDE, HYDROXIDE]),
    ("alkaline_earth_hydroxide_dissociation", ["O[Sr]O"], ["[Sr+2]", HYDROXIDE, HYDROXIDE]),
    ("alkaline_earth_hydroxide_dissociation", ["O[Ba]O"], ["[Ba+2]", HYDROXIDE, HYDROXIDE]),
    ("hydroxide_co2_absorption", ["O=C=O", HYDROXIDE], ["O=C([O-])O"]),
]

#: template -> (an input it fires on, inputs it must refuse). The sound input
#: is asserted first: a template that refuses everything refuses these too.
REFUSALS = {
    "hydrohalic_acid_ionization": (
        ["Cl", "O"],
        {
            "hydrogen fluoride": ["F", "O"],
            "alkyl chloride": ["CCl", "O"],
            "chloride ion": ["[Cl-]", "O"],
            "no water to take the proton": ["Cl"],
            "hydroxide for water": ["Cl", HYDROXIDE],
        },
    ),
    "nitric_acid_ionization": (
        [NITRIC, "O"],
        {
            "nitromethane": ["C[N+](=O)[O-]", "O"],
            "methyl nitrate": ["CO[N+](=O)[O-]", "O"],
            "nitrate ion": ["O=[N+]([O-])[O-]", "O"],
            "acetic acid": ["CC(=O)O", "O"],
        },
    ),
    "sulfuric_acid_ionization": (
        [SULFURIC, "O"],
        {
            "hydrogen sulfate": ["OS(=O)(=O)[O-]", "O"],
            "methanesulfonic acid": ["CS(=O)(=O)O", "O"],
            "sulfurous acid": ["OS(=O)O", "O"],
            "phosphoric acid": ["OP(=O)(O)O", "O"],
        },
    ),
    "perchloric_acid_ionization": (
        [PERCHLORIC, "O"],
        {
            "chloric acid": ["OCl(=O)=O", "O"],
            "perchlorate ion": [PERCHLORATE, "O"],
            "hypochlorous acid": ["OCl", "O"],
        },
    ),
    "hydronium_neutralization": (
        [HYDRONIUM, HYDROXIDE],
        {"ammonium": ["[NH4+]", HYDROXIDE], "water for hydronium": ["O", HYDROXIDE]},
    ),
    "strong_oxoacid_neutralization": (
        [NITRIC, HYDROXIDE],
        {
            "methanesulfonic acid": ["CS(=O)(=O)O", HYDROXIDE],
            "acetic acid": ["CC(=O)O", HYDROXIDE],
            "phosphoric acid": ["OP(=O)(O)O", HYDROXIDE],
            "sulfurous acid": ["OS(=O)O", HYDROXIDE],
            "sulfate ion": ["O=S(=O)([O-])[O-]", HYDROXIDE],
            "nitrate ion": ["O=[N+]([O-])[O-]", HYDROXIDE],
            "peroxynitric acid": ["OO[N+](=O)[O-]", HYDROXIDE],
        },
    ),
    "alkali_hydroxide_dissociation": (
        ["[Na]O"],
        {
            "magnesium hydroxide": ["O[Mg]O"],
            "calcium hydroxide": ["O[Ca]O"],
            "sodium chloride": ["[Na]Cl"],
            "sodium ion": ["[Na+]"],
        },
    ),
    "alkaline_earth_hydroxide_dissociation": (
        ["O[Ca]O"],
        {
            "magnesium hydroxide": ["O[Mg]O"],
            "beryllium hydroxide": ["O[Be]O"],
            "sodium hydroxide": ["[Na]O"],
        },
    ),
    "hydroxide_co2_absorption": (
        ["O=C=O", HYDROXIDE],
        {
            "carbonyl sulfide": ["O=C=S", HYDROXIDE],
            "carbon monoxide": ["[C-]#[O+]", HYDROXIDE],
            "water for hydroxide": ["O=C=O", "O"],
        },
    ),
}


def canonical(smiles_list):
    return sorted(parse_molecule(s).canonical_smiles for s in smiles_list)


def run(name, reactants):
    engine = ChemTransEngine([library.template(name)])
    return engine.predict(reactants, top_k=10)


def produced(predictions):
    return {tuple(sorted(m.canonical_smiles for m in p.products)) for p in predictions}


# --------------------------------------------------------------------------
# What each template does
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    "name,reactants,products", CASES, ids=[f"{n}:{'+'.join(r)}" for n, r, _ in CASES]
)
def test_each_template_gives_the_products_recorded_for_it(name, reactants, products):
    predictions = run(name, reactants)

    assert predictions, f"{name} did not fire on {reactants}"
    assert tuple(canonical(products)) in produced(predictions)
    report = predictions[0].validation
    assert report.valid
    assert report.atom_delta == {}


@pytest.mark.parametrize(
    "name,reactants,products", CASES, ids=[f"{n}:{'+'.join(r)}" for n, r, _ in CASES]
)
def test_the_net_charge_is_the_reactants_charge(name, reactants, products):
    """Conserved, and not always zero: hydroxide in means -1 out. An acid
    ionizing and a hydroxide dissociating both come out at 0; neutralization
    and absorption carry the hydroxide's -1 through."""
    from rdkit import Chem

    def total(smiles_list):
        return sum(Chem.GetFormalCharge(Chem.MolFromSmiles(s)) for s in smiles_list)

    report = run(name, reactants)[0].validation
    assert report.net_charge == total(reactants) == total(products)


# --------------------------------------------------------------------------
# What each template leaves alone
# --------------------------------------------------------------------------


@pytest.mark.parametrize("name", sorted(REFUSALS))
def test_each_template_refuses_what_it_was_not_written_for(name):
    sound, refused = REFUSALS[name]

    assert run(name, sound), f"control: {name} no longer fires on {sound}"
    for label, reactants in refused.items():
        assert run(name, reactants) == [], f"{name} accepted the {label}"


def test_every_template_in_the_family_has_a_case_and_a_refusal():
    """A template added without either would be untested chemistry."""
    names = {t.name for t in library.group("strong_acid_base")}

    assert len(names) == 9
    assert names == set(REFUSALS)
    assert names == {name for name, _, _ in CASES}


# --------------------------------------------------------------------------
# Two routes to the same anion
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    "acid,ionization,anion",
    [
        ("Cl", "hydrohalic_acid_ionization", "[Cl-]"),
        (NITRIC, "nitric_acid_ionization", "O=[N+]([O-])[O-]"),
        (SULFURIC, "sulfuric_acid_ionization", "O=S(=O)([O-])O"),
        (PERCHLORIC, "perchloric_acid_ionization", PERCHLORATE),
    ],
)
def test_ionizing_then_neutralizing_is_the_hydronium_the_ionization_wrote(acid, ionization, anion):
    """The `[OH3+]` an ionization writes is the input
    `hydronium_neutralization` reads, and the anion it leaves is the one the
    direct `acid + hydroxide` route gives. Two waters at the end, as the
    spectator-free equation says."""
    ionized = run(ionization, [acid, "O"])[0]
    species = {m.canonical_smiles for m in ionized.products}
    assert species == {anion, HYDRONIUM}

    neutralized = run("hydronium_neutralization", [HYDRONIUM, HYDROXIDE])
    assert produced(neutralized) == {("O", "O")}


@pytest.mark.parametrize(
    "acid,anion",
    [
        (NITRIC, "O=[N+]([O-])[O-]"),
        (SULFURIC, "O=S(=O)([O-])O"),
        (PERCHLORIC, PERCHLORATE),
    ],
)
def test_the_direct_route_leaves_the_same_anion_as_the_ionization(acid, anion):
    direct = run("strong_oxoacid_neutralization", [acid, HYDROXIDE])

    assert produced(direct) == {tuple(sorted(["O", parse_molecule(anion).canonical_smiles]))}


def test_a_hydrohalic_acid_neutralizes_through_the_older_template():
    """`strong_oxoacid_neutralization` leaves HCl to
    `hydrohalic_acid_neutralization`, which is in the `acid_base` family."""
    assert run("strong_oxoacid_neutralization", ["Cl", HYDROXIDE]) == []
    assert produced(run("hydrohalic_acid_neutralization", ["Cl", HYDROXIDE])) == {("O", "[Cl-]")}


# --------------------------------------------------------------------------
# What "strong" means here, and what it does not
# --------------------------------------------------------------------------


def test_hydrogen_fluoride_neutralizes_but_does_not_ionize():
    """Control first: HCl does both. HF is the one hydrogen halide that
    neutralizes without ionizing completely, so the two templates must
    disagree about it, and do."""
    assert run("hydrohalic_acid_ionization", ["Cl", "O"])
    assert run("hydrohalic_acid_neutralization", ["Cl", HYDROXIDE])

    assert run("hydrohalic_acid_ionization", ["F", "O"]) == []
    assert run("hydrohalic_acid_neutralization", ["F", HYDROXIDE])


def test_the_second_proton_of_sulfuric_acid_neutralizes_but_does_not_ionize():
    """Hydrogen sulfate has a pKa near 2 and is not strong. The ionization
    refuses it; the neutralization takes it as the second step of sulfuric
    acid, which is what a titration of H2SO4 with a strong base does."""
    hydrogen_sulfate = "OS(=O)(=O)[O-]"
    assert run("sulfuric_acid_ionization", [SULFURIC, "O"])
    assert run("strong_oxoacid_neutralization", [SULFURIC, HYDROXIDE])

    assert run("sulfuric_acid_ionization", [hydrogen_sulfate, "O"]) == []
    sulfate = run("strong_oxoacid_neutralization", [hydrogen_sulfate, HYDROXIDE])
    assert produced(sulfate) == {("O", "O=S(=O)([O-])[O-]")}


def test_an_acid_with_two_matching_hydroxyls_is_found_once():
    """Both O-H groups of sulfuric acid match, and both give the same
    products. The engine reports the reaction once."""
    assert len(run("sulfuric_acid_ionization", [SULFURIC, "O"])) == 1


def test_a_firing_template_does_not_say_how_strong_the_acid_is():
    """Methyl hydrogen sulfate matches the neutralization and no
    ionization template. The SMARTS says which acids it names; whether the
    acid is strong is the template author's claim, and nothing here checks
    it."""
    methyl_hydrogen_sulfate = "COS(=O)(=O)O"

    matched = run("strong_oxoacid_neutralization", [methyl_hydrogen_sulfate, HYDROXIDE])
    assert produced(matched) == {("COS(=O)(=O)[O-]", "O")}
    assert run("sulfuric_acid_ionization", [methyl_hydrogen_sulfate, "O"]) == []


def test_a_weak_acid_is_matched_by_no_template_of_the_family():
    """Acetic acid takes hydroxide through the organic set and nothing in
    this family: the family does not say the weak acid fails to ionize, only
    that it does not name it."""
    for template in library.group("strong_acid_base"):
        engine = ChemTransEngine([template])
        assert engine.predict(["CC(=O)O", "O"]) == []
        assert engine.predict(["CC(=O)O", HYDROXIDE]) == []
    assert run("acid_base_neutralization", ["CC(=O)O", HYDROXIDE])


def test_rdkit_stores_perchloric_acid_as_chlorine_plus_three():
    """The reason the perchloric templates are not written with chlorine
    double bonds. Control: the sulfur acid keeps its double bonds."""
    assert parse_molecule(SULFURIC).canonical_smiles == "O=S(=O)(O)O"

    assert parse_molecule(PERCHLORIC).canonical_smiles == "[O-][Cl+3]([O-])([O-])O"
    assert (
        parse_molecule(PERCHLORIC).canonical_smiles
        == parse_molecule("O[Cl+3]([O-])([O-])[O-]").canonical_smiles
    )


# --------------------------------------------------------------------------
# The bases
# --------------------------------------------------------------------------


def test_a_metal_hydroxide_dissociates_into_ions_whose_charges_cancel():
    """Unlike the acid-base family's templates, the reactant here is neutral:
    net charge 0 before and after, from +1 and -1 or +2 and two -1."""
    for name, reactant in (
        ("alkali_hydroxide_dissociation", "[Na]O"),
        ("alkaline_earth_hydroxide_dissociation", "O[Ca]O"),
    ):
        report = run(name, [reactant])[0].validation
        assert report.net_charge == 0
        assert report.atom_delta == {}


def test_dissolving_a_hydroxide_gives_the_hydroxide_the_neutralization_reads():
    """Dissociation, then hydronium and the hydroxide it wrote: the chain a
    reader would follow from a base in the bottle to water."""
    ions = run("alkali_hydroxide_dissociation", ["[Na]O"])[0]
    assert HYDROXIDE in {m.canonical_smiles for m in ions.products}

    assert produced(run("hydronium_neutralization", [HYDRONIUM, HYDROXIDE])) == {("O", "O")}


def test_calcium_hydroxide_gives_two_hydroxides_not_one():
    """The two O-H groups are both carried: the products are the dication
    and two separate hydroxide ions."""
    (products,) = produced(run("alkaline_earth_hydroxide_dissociation", ["O[Ca]O"]))

    assert sorted(products) == sorted(["[Ca+2]", HYDROXIDE, HYDROXIDE])


def test_a_hydroxide_absorbs_carbon_dioxide_to_the_bicarbonate_acidification_reads():
    """Absorption, then `bicarbonate_acidification` with a proton: carbon
    dioxide and water out, which is the CO2 that went in. The two templates
    are written independently and agree on the bicarbonate's graph."""
    absorbed = run("hydroxide_co2_absorption", ["O=C=O", HYDROXIDE])[0]
    (bicarbonate,) = [m.canonical_smiles for m in absorbed.products]
    assert bicarbonate == "O=C([O-])O"

    released = run("bicarbonate_acidification", [bicarbonate, PROTON])

    assert produced(released) == {tuple(canonical(["O=C=O", "O"]))}


def test_absorption_stops_at_the_bicarbonate():
    """Bicarbonate to carbonate is a second hydroxide, and in excess base it
    is the step that happens. It is not written, so a second pass over the
    product finds nothing."""
    assert run("hydroxide_co2_absorption", ["O=C([O-])O", HYDROXIDE]) == []


# --------------------------------------------------------------------------
# Where the family sits
# --------------------------------------------------------------------------


def test_the_default_engine_does_not_load_the_family():
    """Bare ions stay out of the sweep an `explore` run makes."""
    shipped = {t.name for t in library.default_engine().templates}

    assert not shipped & {t.name for t in library.group("strong_acid_base")}


def test_all_templates_includes_the_family():
    names = {t.name for t in library.all_templates()}

    assert {t.name for t in library.group("strong_acid_base")} <= names


def test_no_template_of_the_family_claims_a_reverse():
    """Complete ionization is the claim, and a reverse would contradict it.
    Neither a reverse nor a disconnection is carried."""
    for template in library.group("strong_acid_base"):
        assert template.reversible is False, template.name
        assert template.reverse_smarts is None, template.name
        assert template.disconnection_smarts is None, template.name
