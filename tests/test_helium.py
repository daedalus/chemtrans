"""Helium: the gas-phase ions HeH+ and He+, and what they do to other species.

    formation         He + H+  ->  HeH+;  He + H2+  ->  HeH+ + H
    proton transfer   HeH+ + B  ->  He + BH+   (B = H, H2, H2O, NH3, CO2)
    charge transfer   He+ + N2  ->  He + N2+, or He + N+ + N
                      He+ + CO  ->  He + C+ + O

What is not here. No neutral helium compound: none has a bond to write. He2+
is real but RDKit refuses it, pinned below. Electrons, photons and nuclear
decay cannot be written, so nothing says where He+ comes from. No rates, no
energies and no branching ratios.
"""

import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate, library
from chemtrans.oxidation import ElectronegativityUnknown, analyze_redox

HE, HE_ION, HEH = "[He]", "[He+]", "[HeH+]"
PROTON, H_ATOM, H2, H2_ION, H3_ION = "[H+]", "[H]", "[H][H]", "[H][H+]", "[H][H+][H]"
WATER, HYDRONIUM, AMMONIA, AMMONIUM = "O", "[OH3+]", "N", "[NH4+]"
CO, CO2, HCO2_ION = "[C-]#[O+]", "O=C=O", "O=C=[OH+]"
N2, N2_ION = "N#N", "N#[N+]"

#: (template, reactants, products), one row per template of the family.
STEPS = [
    ("helium_protonation", (HE, PROTON), (HEH,)),
    ("helium_dihydrogen_cation_exchange", (HE, H2_ION), (HEH, H_ATOM)),
    ("helium_hydride_hydrogen_exchange", (HEH, H_ATOM), (HE, H2_ION)),
    ("helium_hydride_h3_formation", (HEH, H2), (HE, H3_ION)),
    ("helium_hydride_water_protonation", (HEH, WATER), (HE, HYDRONIUM)),
    ("helium_hydride_ammonia_protonation", (HEH, AMMONIA), (HE, AMMONIUM)),
    ("helium_hydride_co2_protonation", (HEH, CO2), (HE, HCO2_ION)),
    ("helium_ion_n2_charge_transfer", (HE_ION, N2), (HE, N2_ION)),
    ("helium_ion_n2_dissociation", (HE_ION, N2), (HE, "[N+]", "[N]")),
    ("helium_isotope_charge_transfer", ("[3He+]", "[4He]"), ("[3He]", "[4He+]")),
    ("helium_ion_co_dissociation", (HE_ION, CO), (HE, "[C+]", "[O]")),
]


def predictions_of(name, reactants):
    return ChemTransEngine([library.template(name)]).predict(list(reactants), top_k=20)


def products_of(name, reactants):
    return [sorted(m.canonical_smiles for m in p.products) for p in predictions_of(name, reactants)]


@pytest.mark.parametrize("name,reactants,products", STEPS, ids=[s[0] for s in STEPS])
def test_every_step_gives_exactly_its_products(name, reactants, products):
    """One outcome, every atom kept, the reactants' charge kept."""
    out = predictions_of(name, reactants)
    assert [sorted(m.canonical_smiles for m in p.products) for p in out] == [sorted(products)]
    assert out[0].validation.valid
    assert out[0].validation.atom_delta == {}
    assert out[0].validation.net_charge == 1


def test_every_template_of_the_family_is_exercised():
    assert sorted(s[0] for s in STEPS) == sorted(t.name for t in library.group("helium"))


@pytest.mark.parametrize(
    "name,accepted,refused",
    [
        # Neutral helium takes the proton; an ion does not.
        ("helium_protonation", (HE, PROTON), (HE_ION, PROTON)),
        # H2+, not H3+ or H2.
        ("helium_dihydrogen_cation_exchange", (HE, H2_ION), (HE, H3_ION)),
        ("helium_dihydrogen_cation_exchange", (HE, H2_ION), (HE, H2)),
        # H2, not H2+.
        ("helium_hydride_h3_formation", (HEH, H2), (HEH, H2_ION)),
        # Proton transfer needs HeH+, charge transfer needs He+.
        ("helium_hydride_water_protonation", (HEH, WATER), (HE_ION, WATER)),
        ("helium_ion_n2_charge_transfer", (HE_ION, N2), (HEH, N2)),
        ("helium_ion_n2_dissociation", (HE_ION, N2), (HE, N2)),
        ("helium_ion_co_dissociation", (HE_ION, CO), (HEH, CO)),
        # Between isotopes: 3He+ with 3He is no net change.
        ("helium_isotope_charge_transfer", ("[3He+]", HE), ("[3He+]", "[3He]")),
    ],
)
def test_a_near_miss_substrate_is_refused(name, accepted, refused):
    """Control first. These are restrictions written into the SMARTS."""
    assert products_of(name, accepted)
    assert products_of(name, refused) == []


# ==========================================================================
# 3He
# ==========================================================================


@pytest.mark.parametrize(
    "name,reactants,products",
    [
        ("helium_protonation", ("[3He]", PROTON), ("[3HeH+]",)),
        ("helium_hydride_water_protonation", ("[3HeH+]", WATER), ("[3He]", HYDRONIUM)),
        ("helium_ion_n2_charge_transfer", ("[3He+]", N2), ("[3He]", N2_ION)),
    ],
)
def test_the_isotope_label_is_kept(name, reactants, products):
    assert products_of(name, reactants) == [sorted(products)]


def test_the_isotope_exchange_runs_backwards():
    """Running the disconnection forwards gives back the reactants."""
    entry = library.template("helium_isotope_charge_transfer")
    back = ReactionTemplate(name="back", reaction_smarts=entry.reverse_smarts)
    out = ChemTransEngine([back]).predict(["[3He]", "[4He+]"])
    assert [sorted(m.canonical_smiles for m in p.products) for p in out] == [["[3He+]", "[4He]"]]


def test_the_mass_balance_does_not_see_isotopes():
    """The validators count elements. Turning 3He into 4He is transmutation
    and passes; turning tritium into 3He changes the element and is caught."""

    def report(smarts, reactant):
        bad = ReactionTemplate(name="transmutation", reaction_smarts=smarts)
        return ChemTransEngine([bad]).predict([reactant])[0].validation

    assert report("[3He+0:1]>>[4He+0:1]", "[3He]").valid
    decay = report("[3#1+:1]>>[3He+]", "[3H+]")
    assert not decay.valid
    assert decay.checks["no_atoms_created"] is False


# ==========================================================================
# What the templates cannot say
# ==========================================================================


def test_neutral_helium_meets_no_template_of_the_family():
    """Helium with neutral partners gives nothing. Control: with H+ it does."""
    engine = ChemTransEngine(library.group("helium"))
    assert engine.predict([HE, PROTON])
    for partner in (HE, H2, WATER, AMMONIA, CO2, N2, CO):
        assert engine.predict([HE, partner]) == []


def test_the_dihelium_cation_cannot_be_written():
    """He + He+ -> He2+ is real. The template matches and RDKit refuses the
    product, so this is a limit of the representation, not of helium. HeH+
    is the control: a bond to He+ is allowed, a bond to neutral He is not."""
    assert products_of("helium_protonation", (HE, PROTON)) == [[HEH]]

    dihelium = ReactionTemplate(
        name="dihelium_cation_formation",
        reaction_smarts="[He+0;X0:1].[He+;H0;X0:2]>>[He:1][He+:2]",
    )
    engine = ChemTransEngine([dihelium])
    assert engine.predict([HE, HE_ION]) == []
    failures = engine.diagnose([HE, HE_ION])["failures"]
    assert [f["stage"] for f in failures] == ["product_sanitization"]


def test_an_uphill_step_and_its_reverse_validate_alike():
    """He + H2+ is endothermic from the ground state and its reverse is not.
    Both reports say valid and neither warns."""
    for name, reactants, _ in STEPS[1:3]:
        report = predictions_of(name, reactants)[0].validation
        assert report.valid
        assert report.warnings == [] and report.errors == []


def test_both_n2_channels_come_back_without_a_branching_ratio():
    out = ChemTransEngine(library.group("helium")).predict([HE_ION, N2])
    assert {p.template_name for p in out} == {
        "helium_ion_n2_charge_transfer",
        "helium_ion_n2_dissociation",
    }


def test_helium_has_no_oxidation_state_here():
    """No Pauling value exists for helium, so the analysis refuses rather
    than guess. Control: the same call works without helium."""
    assert analyze_redox([H2], [H2]).is_redox is False
    with pytest.raises(ElectronegativityUnknown):
        analyze_redox([HE_ION, N2], [HE, N2_ION])
