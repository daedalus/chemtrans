"""Proton transfer: the `acid_base` family.

`library.group("acid_base")` holds ten templates: phenol and four ammoniums
with hydroxide, an amine and a carboxylate and bicarbonate with a proton, a
hydrogen halide with hydroxide, and a carboxylic acid with an amine.

Two things in here are worth more than the per-template checks.

**The ammonium templates are four because RDKit keeps a bracket atom's
hydrogen count.** `C[NH3+]` carries three explicit hydrogens, so a template
that only drops the charge leaves a neutral nitrogen with four bonds and the
product does not sanitize. Protonation needs no count -- the amine's
hydrogens are implicit -- which is why the two directions are not written
alike. `ammonium_deprotonation_charge_only` is that mistake, kept as a decoy.

**A template that fires is not a proton that moves.** Nothing here carries a
pKa. `ammonium_carboxylate_formation` gives the salt of acetic acid and
aniline as readily as that of acetic acid and methylamine, and aniline is
too weak a base to take the proton from acetic acid. The template reports
both identically; `test_a_firing_template_is_not_a_favoured_transfer` pins
it, as `test_basic_chemistry.py` does for SNAr.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import parse_molecule

PROTON, HYDROXIDE = "[H+]", "[OH-]"

#: (template, reactants, products), the products as RDKit canonicalizes them
#: after running the template, not as written from memory.
CASES = [
    ("phenol_deprotonation", ["Oc1ccccc1", HYDROXIDE], ["[O-]c1ccccc1", "O"]),
    ("ammonium_deprotonation", ["[NH4+]", HYDROXIDE], ["N", "O"]),
    ("primary_ammonium_deprotonation", ["C[NH3+]", HYDROXIDE], ["CN", "O"]),
    ("primary_ammonium_deprotonation", ["[NH3+]CC(=O)[O-]", HYDROXIDE],
     ["NCC(=O)[O-]", "O"]),
    ("secondary_ammonium_deprotonation", ["C[NH2+]C", HYDROXIDE], ["CNC", "O"]),
    ("tertiary_ammonium_deprotonation", ["C[NH+](C)C", HYDROXIDE],
     ["CN(C)C", "O"]),
    ("amine_protonation", ["CN", PROTON], ["C[NH3+]"]),
    ("amine_protonation", ["N", PROTON], ["[NH4+]"]),
    ("amine_protonation", ["CNC", PROTON], ["C[NH2+]C"]),
    ("amine_protonation", ["CN(C)C", PROTON], ["C[NH+](C)C"]),
    ("amine_protonation", ["c1ccccc1N", PROTON], ["[NH3+]c1ccccc1"]),
    ("carboxylate_protonation", ["CC(=O)[O-]", PROTON], ["CC(=O)O"]),
    ("carboxylate_protonation", ["[O-]C([O-])=O", PROTON], ["O=C([O-])O"]),
    ("carboxylate_protonation", ["[NH3+]CC(=O)[O-]", PROTON],
     ["[NH3+]CC(=O)O"]),
    ("hydrohalic_acid_neutralization", ["Cl", HYDROXIDE], ["[Cl-]", "O"]),
    ("hydrohalic_acid_neutralization", ["F", HYDROXIDE], ["[F-]", "O"]),
    ("bicarbonate_acidification", ["OC([O-])=O", PROTON], ["O=C=O", "O"]),
    ("ammonium_carboxylate_formation", ["CC(=O)O", "CN"],
     ["CC(=O)[O-]", "C[NH3+]"]),
    ("ammonium_carboxylate_formation", ["CC(=O)O", "N"],
     ["CC(=O)[O-]", "[NH4+]"]),
]

#: template -> (an input it fires on, inputs it must refuse). The sound input
#: is asserted first: a template that refuses everything refuses these too.
REFUSALS = {
    "phenol_deprotonation": (
        ["Oc1ccccc1", HYDROXIDE],
        {"alcohol": ["CCO", HYDROXIDE],
         "carboxylic acid": ["CC(=O)O", HYDROXIDE]}),
    "ammonium_deprotonation": (
        ["[NH4+]", HYDROXIDE],
        {"alkylammonium": ["C[NH3+]", HYDROXIDE]}),
    "primary_ammonium_deprotonation": (
        ["C[NH3+]", HYDROXIDE],
        {"ammonium": ["[NH4+]", HYDROXIDE],
         "dialkylammonium": ["C[NH2+]C", HYDROXIDE]}),
    "secondary_ammonium_deprotonation": (
        ["C[NH2+]C", HYDROXIDE],
        {"primary": ["C[NH3+]", HYDROXIDE],
         "tertiary": ["C[NH+](C)C", HYDROXIDE]}),
    "tertiary_ammonium_deprotonation": (
        ["C[NH+](C)C", HYDROXIDE],
        {"secondary": ["C[NH2+]C", HYDROXIDE],
         "quaternary": ["C[N+](C)(C)C", HYDROXIDE]}),
    "amine_protonation": (
        ["CN", PROTON],
        {"amide": ["CC(=O)N", PROTON],
         "urea": ["NC(N)=O", PROTON],
         "sulfonamide": ["CS(N)(=O)=O", PROTON],
         "nitro": ["C[N+](=O)[O-]", PROTON],
         "pyridine": ["c1ccncc1", PROTON],
         "ammonium": ["C[NH3+]", PROTON]}),
    "carboxylate_protonation": (
        ["CC(=O)[O-]", PROTON],
        {"phenoxide": ["[O-]c1ccccc1", PROTON],
         "alkoxide": ["C[O-]", PROTON]}),
    "hydrohalic_acid_neutralization": (
        ["Cl", HYDROXIDE],
        {"alkyl halide": ["CCl", HYDROXIDE]}),
    "bicarbonate_acidification": (
        ["OC([O-])=O", PROTON],
        {"carbonic acid": ["OC(O)=O", PROTON]}),
    "ammonium_carboxylate_formation": (
        ["CC(=O)O", "CN"],
        {"amide for a base": ["CC(=O)O", "CC(=O)N"],
         "alcohol for an acid": ["CO", "CN"]}),
}


def canonical(smiles_list):
    return sorted(parse_molecule(s).canonical_smiles for s in smiles_list)


def run(name, reactants):
    engine = ChemTransEngine([library.template(name)])
    return engine.predict(reactants, top_k=10)


# --------------------------------------------------------------------------
# What each template does
# --------------------------------------------------------------------------

@pytest.mark.parametrize("name,reactants,products", CASES,
                         ids=[f"{n}:{'+'.join(r)}" for n, r, _ in CASES])
def test_each_template_gives_the_products_recorded_for_it(
        name, reactants, products):
    predictions = run(name, reactants)

    assert predictions, f"{name} did not fire on {reactants}"
    produced = {tuple(sorted(m.canonical_smiles for m in p.products))
                for p in predictions}
    assert tuple(canonical(products)) in produced
    report = predictions[0].validation
    assert report.valid
    assert report.atom_delta == {}


@pytest.mark.parametrize("name,reactants,products", CASES,
                         ids=[f"{n}:{'+'.join(r)}" for n, r, _ in CASES])
def test_the_net_charge_is_the_reactants_charge_not_zero(
        name, reactants, products):
    """Net ionic: hydroxide in, -1 out; a proton in, +1 out. A reader who
    expects neutrality would take the nonzero total for a bug."""
    from rdkit import Chem

    def total(smiles_list):
        return sum(Chem.GetFormalCharge(Chem.MolFromSmiles(s))
                   for s in smiles_list)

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
    names = {t.name for t in library.group("acid_base")}

    assert names == set(REFUSALS)
    assert names == {name for name, _, _ in CASES}


# --------------------------------------------------------------------------
# The two directions undo each other
# --------------------------------------------------------------------------

@pytest.mark.parametrize("amine,deprotonation", [
    ("N", "ammonium_deprotonation"),
    ("CN", "primary_ammonium_deprotonation"),
    ("CNC", "secondary_ammonium_deprotonation"),
    ("CN(C)C", "tertiary_ammonium_deprotonation"),
])
def test_protonating_an_amine_and_deprotonating_it_gives_the_amine_back(
        amine, deprotonation):
    """Round trip, one degree each. The ammonium that `amine_protonation`
    writes is the input its own conjugate template reads, which is what the
    four hydrogen counts exist to make true."""
    ammonium = run("amine_protonation", [amine, PROTON])[0]
    (cation,) = [m.canonical_smiles for m in ammonium.products]

    back = run(deprotonation, [cation, HYDROXIDE])

    assert back, f"{deprotonation} cannot read {cation}"
    assert tuple(canonical([amine, "O"])) in {
        tuple(sorted(m.canonical_smiles for m in p.products)) for p in back}


def test_a_carboxylate_and_its_acid_are_each_others_round_trip():
    """`acid_base_neutralization` is the organic set's half of this pair."""
    acid = "CC(=O)O"
    neutralized = ChemTransEngine(
        [library.template("acid_base_neutralization")]).predict(
        [acid, HYDROXIDE], top_k=1)[0]
    carboxylate = next(m.canonical_smiles for m in neutralized.products
                       if m.canonical_smiles != "O")

    back = run("carboxylate_protonation", [carboxylate, PROTON])

    assert [m.canonical_smiles for m in back[0].products] == [acid]


def test_an_amino_acid_zwitterion_takes_either_end_separately():
    zwitterion = "[NH3+]CC(=O)[O-]"

    assert run("primary_ammonium_deprotonation", [zwitterion, HYDROXIDE])
    assert run("carboxylate_protonation", [zwitterion, PROTON])
    # The cation form has no carboxylate and the anion form no ammonium.
    assert run("carboxylate_protonation", ["[NH3+]CC(=O)O", PROTON]) == []
    assert run("primary_ammonium_deprotonation",
               ["NCC(=O)[O-]", HYDROXIDE]) == []


# --------------------------------------------------------------------------
# The decoy, and the template that ships instead
# --------------------------------------------------------------------------

def test_the_charge_only_deprotonation_is_refused_by_rdkit_and_the_shipped_one_is_not():
    """Control first: the shipped template runs on the same input."""
    reactants = ["C[NH3+]", HYDROXIDE]
    assert run("primary_ammonium_deprotonation", reactants)

    decoy = library.decoy("ammonium_deprotonation_charge_only")
    engine = ChemTransEngine([decoy.build()])

    assert engine.predict(reactants) == []
    report = engine.diagnose(reactants)
    assert report["matched_nothing"] is False
    assert [f["stage"] for f in report["failures"]] == ["product_sanitization"]


# --------------------------------------------------------------------------
# What the family does not say
# --------------------------------------------------------------------------

def test_a_firing_template_is_not_a_favoured_transfer():
    """Aniline's conjugate acid has a pKa near 4.6 and acetic acid's is near
    4.8: the proton does not move to aniline to any useful degree. The
    template gives the salt as readily as it does for methylamine, whose
    conjugate acid sits near 10.6, because a reaction SMARTS carries no
    pKa."""
    strong = run("ammonium_carboxylate_formation", ["CC(=O)O", "CN"])
    weak = run("ammonium_carboxylate_formation", ["CC(=O)O", "c1ccccc1N"])

    assert strong and weak
    assert strong[0].validation.valid and weak[0].validation.valid
    assert strong[0].warnings == weak[0].warnings


def test_the_salt_and_the_amide_are_separate_templates_on_one_pair():
    """Acetic acid and ammonia: the organic set gives acetamide and water,
    this family gives ammonium acetate. Neither says which happens, or that
    the second is what the first is made from."""
    engine = ChemTransEngine(library.standard_templates()
                             + library.group("acid_base"))

    produced = {tuple(sorted(m.canonical_smiles for m in p.products))
                for p in engine.predict(["CC(=O)O", "N"], top_k=20)}

    assert tuple(canonical(["CC(=O)N", "O"])) in produced
    assert tuple(canonical(["CC(=O)[O-]", "[NH4+]"])) in produced


def test_the_default_engine_does_not_load_the_family():
    """Bare ions stay out of the sweep an `explore` run makes."""
    shipped = {t.name for t in library.default_engine().templates}

    assert not shipped & {t.name for t in library.group("acid_base")}
