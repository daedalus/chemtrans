"""Acid strength: which way a proton goes, and how far.

The `acid_base` templates say a proton *can* move. `chemtrans/pka.py` is the
table that says whether it does, and like `thermo.py` it is a table of
measured values plus the textbook equations: nothing is estimated from a
structure, and a species outside the table raises.

Two documented decoys in the template tests are the reason this module
exists:

- `test_a_firing_template_is_not_a_favoured_transfer` in
  `test_acid_base.py`: acetic acid + aniline versus acetic acid +
  methylamine, which `ammonium_carboxylate_formation` treats alike.
- `test_the_second_proton_of_sulfuric_acid_neutralizes_but_does_not_ionize`
  in `test_strong_acid_base.py`: hydrogen sulfate has pKa near 2, so it is
  not a strong acid but hydroxide still neutralizes it.
"""

import pytest

pytest.importorskip("rdkit")

from chemtrans import (
    HYDRONIUM_PKA,
    MIXED_BELOW,
    WATER_PKA,
    ChemTransEngine,
    PkaBounded,
    PkaData,
    PkaDataUnknown,
    ProtonTransfer,
    fraction_protonated,
    library,
    pka_data,
    pka_table,
    proton_transfer,
)

ACETIC = "CC(=O)O"
ACETATE = "CC(=O)[O-]"
METHYLAMINE = "CN"
ANILINE = "Nc1ccccc1"
HYDROGEN_SULFATE = "OS(=O)(=O)[O-]"
SULFURIC = "OS(=O)(=O)O"
HYDROXIDE = "[OH-]"


# ==========================================================================
# The table
# ==========================================================================


def test_the_table_carries_its_conjugate_pairs_canonicalized():
    table = pka_table()
    assert len(table) == 33
    for key, entry in table.items():
        assert isinstance(entry, PkaData)
        assert key == entry.acid
        assert entry.acid != entry.base
        assert entry.name
        assert entry.bound in ("", "<")
        # Written differently, the same species finds the same entry.
        assert pka_data(key, "acid") is entry
        assert pka_data(entry.base, "base") is entry


def test_a_smiles_is_canonicalized_before_lookup():
    assert pka_data("O=C(O)C") is pka_data(ACETIC)
    assert pka_data("C(O)(=O)C") == pka_data(ACETIC)


@pytest.mark.parametrize(
    ("smiles", "pka", "name"),
    [
        (ACETIC, 4.76, "acetic acid"),
        ("Cl", -1.74, "hydrochloric acid"),
        ("F", 3.17, "hydrofluoric acid"),
        (HYDROGEN_SULFATE, 1.99, "hydrogen sulfate"),
        ("Oc1ccccc1", 9.99, "phenol"),
        (METHYLAMINE, 10.64, "methylammonium"),
        (ANILINE, 4.60, "anilinium"),
        ("[NH4+]", 9.25, "ammonium"),
    ],
)
def test_common_entries_have_the_tabulated_value(smiles, pka, name):
    entry = pka_data(smiles, "acid" if smiles not in (METHYLAMINE, ANILINE) else "base")
    assert entry.pka == pka
    assert entry.name == name


def test_strong_acids_are_bounds_and_weak_ones_are_measured():
    for strong in ("Cl", "Br", "I", SULFURIC):
        entry = pka_data(strong, "acid")
        assert entry.bound == "<"
        assert entry.pka == HYDRONIUM_PKA

    for weak in ("F", HYDROGEN_SULFATE, ACETIC, "[NH4+]"):
        assert pka_data(weak, "acid").bound == ""


def test_water_and_hydronium_use_the_same_convention():
    """The Evans/Williams 55.5 M convention: the two values add to 14."""
    assert round(WATER_PKA + HYDRONIUM_PKA, 10) == 14.0
    assert pka_data("O", "acid").pka == WATER_PKA
    assert pka_data("O", "base").pka == HYDRONIUM_PKA


def test_an_unknown_species_raises_rather_than_guessing():
    with pytest.raises(PkaDataUnknown) as excinfo:
        pka_data("c1ccccc1")
    message = str(excinfo.value)
    assert "measured, not derived from structure" in message
    assert "_RAW_PKA" in message


def test_a_role_mismatch_names_the_role_that_works():
    with pytest.raises(PkaDataUnknown) as excinfo:
        pka_data(ACETATE, "acid")
    message = str(excinfo.value)
    assert "as the base of acetic acid" in message
    assert "role='base'" in message

    with pytest.raises(PkaDataUnknown) as excinfo:
        pka_data(ACETIC, "base")
    message = str(excinfo.value)
    assert "as the acid of acetic acid" in message
    assert "role='acid'" in message


def test_role_must_be_acid_or_base():
    with pytest.raises(ValueError, match="role must be"):
        pka_data(ACETIC, "both")


def test_the_entry_serializes():
    entry = pka_data(ACETIC).to_dict()
    assert entry["acid"] == ACETIC
    assert entry["base"] == ACETATE
    assert entry["pka"] == 4.76
    assert entry["bound"] == ""


# ==========================================================================
# Proton transfer: delta pKa and K
# ==========================================================================


def test_acetic_acid_gives_a_proton_to_methylamine():
    """pKa(acetic acid) 4.76, pKa(methylammonium) 10.64: delta 5.88,
    K = 10 ** 5.88 = 7.6e5."""
    transfer = proton_transfer(ACETIC, METHYLAMINE)
    assert isinstance(transfer, ProtonTransfer)
    assert transfer.acid == ACETIC
    assert transfer.base == METHYLAMINE
    assert transfer.acid_pka == 4.76
    assert transfer.base_pka == 10.64
    assert transfer.delta_pka == pytest.approx(5.88)
    assert transfer.delta_bound == ""
    assert transfer.favoured is True
    assert transfer.equilibrium_constant == pytest.approx(10**5.88, rel=1e-9)
    assert transfer.warnings == []
    assert transfer.limitations == [
        "Aqueous, 25 C, dilute. No solvent, ionic-strength or concentration correction.",
        "Tabulated values only; nothing is estimated from structure.",
        "One entry per site as written. A polyprotic molecule's other sites, "
        "and a second molecule's, are not considered.",
        "Thermodynamics only: says nothing about rate.",
    ]


def test_acetic_acid_does_not_give_a_proton_to_aniline():
    """The decoy from test_acid_base.py, answered: pKa(anilinium) 4.60 is
    below pKa(acetic acid) 4.76, so delta is -0.16 and K is 0.69."""
    transfer = proton_transfer(ACETIC, ANILINE)
    assert transfer.delta_pka == pytest.approx(-0.16)
    assert transfer.favoured is False
    assert transfer.equilibrium_constant == pytest.approx(10**-0.16)
    assert any("both sides are present" in w for w in transfer.warnings)


def test_a_near_neutralation_is_flagged_as_mixed():
    assert abs(proton_transfer(ACETIC, ANILINE).delta_pka) < MIXED_BELOW
    assert proton_transfer(ACETIC, METHYLAMINE).warnings == []


def test_a_strong_acid_is_a_bound_and_so_is_the_verdict():
    transfer = proton_transfer("Cl", METHYLAMINE)
    assert transfer.acid_bound == "<"
    assert transfer.delta_bound == ">"
    assert transfer.delta_pka == pytest.approx(10.64 - HYDRONIUM_PKA)
    assert transfer.favoured is True
    assert transfer.equilibrium_constant is None
    assert any("levelled by water" in w for w in transfer.warnings)


def test_a_weak_acid_against_a_strong_base_is_not_favoured():
    """Acetic acid + chloride would have to make HCl, which water levels:
    the bound says the true delta is even smaller."""
    transfer = proton_transfer(ACETIC, "[Cl-]")
    assert transfer.base_bound == "<"
    assert transfer.delta_bound == "<"
    assert transfer.favoured is False
    assert transfer.equilibrium_constant is None


def test_two_strong_acids_leave_the_sign_open():
    transfer = proton_transfer("Cl", "[Cl-]")
    assert transfer.delta_pka is None
    assert transfer.delta_bound == "?"
    assert transfer.favoured is None
    assert transfer.equilibrium_constant is None


def test_the_water_convention_is_warned_about_and_explains_the_factor():
    """With water written as a reactant, delta pKa includes the 55.5 M
    convention for hydronium: K = 10 ** (pKa(H3O+) - pKa(HA)). Multiply by
    10 ** -pKa(H3O+) (about 55) and the textbook Ka falls out."""
    transfer = proton_transfer(ACETIC, "O")
    assert transfer.favoured is False
    assert any("55.5 M convention" in w for w in transfer.warnings)
    assert transfer.equilibrium_constant == pytest.approx(10 ** (HYDRONIUM_PKA - transfer.acid_pka))
    factor = 10**-HYDRONIUM_PKA
    assert factor == pytest.approx(55.0, rel=0.01)
    assert transfer.equilibrium_constant * factor == pytest.approx(10**-transfer.acid_pka, rel=1e-9)


def test_a_transfer_serializes_with_its_constant():
    payload = proton_transfer(ACETIC, METHYLAMINE).to_dict()
    assert payload["delta_pka"] == pytest.approx(5.88)
    assert payload["equilibrium_constant"] == pytest.approx(10**5.88)
    assert payload["favoured"] is True
    assert "limitations" in payload

    bounded = proton_transfer("Cl", METHYLAMINE).to_dict()
    assert bounded["equilibrium_constant"] is None
    assert bounded["delta_bound"] == ">"


# ==========================================================================
# Henderson-Hasselbalch
# ==========================================================================


def test_at_ph_equal_to_pka_the_acid_is_half_protonated():
    assert fraction_protonated(ACETIC, 4.76) == pytest.approx(0.5)


def test_one_ph_unit_above_and_below_pka():
    assert fraction_protonated(ACETIC, 5.76) == pytest.approx(1 / 11)
    assert fraction_protonated(ACETIC, 3.76) == pytest.approx(10 / 11)


def test_the_fraction_falls_with_ph():
    values = [fraction_protonated(ACETIC, ph) for ph in (2.0, 4.76, 7.0, 10.0)]
    assert values == sorted(values, reverse=True)
    assert fraction_protonated(ACETIC, 7.0) == pytest.approx(1 / (1 + 10 ** (7.0 - 4.76)))


def test_a_strong_acid_has_no_exact_fraction():
    with pytest.raises(PkaBounded) as excinfo:
        fraction_protonated("Cl", 7.0)
    assert "only a bound" in str(excinfo.value)
    assert "pKa <" in str(excinfo.value)


def test_a_strong_acid_bound_is_not_a_number_but_the_weak_end_is():
    """Control for the refusal above: HF has a measured pKa and gives a
    number, and at pH 7 it is almost entirely deprotonated."""
    assert fraction_protonated("F", 3.17) == pytest.approx(0.5)
    assert fraction_protonated("F", 7.0) < 1e-3


def test_an_unknown_species_raises():
    with pytest.raises(PkaDataUnknown):
        fraction_protonated("c1ccccc1", 7.0)


def test_extreme_ph_returns_the_endpoint_rather_than_overflowing():
    assert fraction_protonated(ACETIC, 400.0) == 0.0
    assert fraction_protonated(ACETIC, -400.0) == 1.0


# ==========================================================================
# The documented decoys, now answered
# ==========================================================================


def test_the_aniline_decoy_is_answered_by_its_pka():
    """`test_acid_base.py` pins that the template fires identically on
    aniline and methylamine. The pKa table says why that firing is not a
    verdict: one delta is +5.88, the other -0.16."""
    engine = ChemTransEngine([library.template("ammonium_carboxylate_formation")])
    strong = engine.predict([ACETIC, METHYLAMINE], top_k=10)
    weak = engine.predict([ACETIC, ANILINE], top_k=10)
    assert strong and weak
    assert strong[0].validation.valid and weak[0].validation.valid
    assert strong[0].warnings == weak[0].warnings

    assert proton_transfer(ACETIC, METHYLAMINE).favoured is True
    assert proton_transfer(ACETIC, ANILINE).favoured is False


def test_the_hydrogen_sulfate_decoy_is_answered_by_its_pka():
    """`test_strong_acid_base.py` pins that HSO4- is not strong enough to
    ionize but still neutralizes hydroxide. The table says the same:
    pKa 1.99, so transfer to water is unfavoured, transfer to hydroxide is
    overwhelmingly favoured, and only the first proton of H2SO4 is a bound."""
    first = pka_data(SULFURIC, "acid")
    second = pka_data(HYDROGEN_SULFATE, "acid")
    assert first.bound == "<"
    assert second.bound == ""
    assert second.pka == 1.99

    to_water = proton_transfer(HYDROGEN_SULFATE, "O")
    to_hydroxide = proton_transfer(HYDROGEN_SULFATE, HYDROXIDE)
    assert to_water.favoured is False
    assert to_hydroxide.favoured is True
    assert to_hydroxide.delta_pka == pytest.approx(WATER_PKA - 1.99)

    assert fraction_protonated(HYDROGEN_SULFATE, 1.99) == pytest.approx(0.5)


# --------------------------------------------------------------------------
# Reading a finding: did the reaction move a proton, and which way does it go
# --------------------------------------------------------------------------

from chemtrans import transfer_between  # noqa: E402


def test_a_salt_formation_is_judged_by_its_two_pkas():
    verdict = transfer_between([ACETIC, "N"], [ACETATE, "[NH4+]"])

    assert verdict is not None
    assert verdict.favoured is True
    assert verdict.delta_pka == pytest.approx(4.49)


def test_the_same_reaction_with_a_weaker_acid_is_disfavoured():
    """Bicarbonate (10.33) giving a proton to ammonia (conjugate acid 9.25)."""
    verdict = transfer_between(["O=C([O-])O", "N"],
                               ["O=C([O-])[O-]", "[NH4+]"])

    assert verdict is not None
    assert verdict.favoured is False
    assert verdict.delta_pka == pytest.approx(-1.08)


def test_the_order_of_the_reactants_does_not_matter():
    forward = transfer_between([ACETIC, "CN"], [ACETATE, "C[NH3+]"])
    backward = transfer_between(["CN", ACETIC], ["C[NH3+]", ACETATE])

    assert forward is not None and backward is not None
    assert forward.delta_pka == backward.delta_pka


def test_water_as_a_product_is_part_of_a_transfer():
    verdict = transfer_between([ACETIC, "[OH-]"], [ACETATE, "O"])

    assert verdict is not None and verdict.favoured is True


def test_the_same_pair_making_an_amide_is_not_a_transfer():
    """Control for the cases above: acetic acid and methylamine are both in
    the table, and only the products tell a salt from an amide."""
    assert transfer_between([ACETIC, "CN"], [ACETATE, "C[NH3+]"]) is not None
    assert transfer_between([ACETIC, "CN"], ["CNC(C)=O", "O"]) is None


@pytest.mark.parametrize("reactants,products", [
    ([ACETIC, ACETIC], ["CC(=O)OC(C)=O", "O"]),          # anhydride
    (["O=C([O-])O", "[H+]"], ["O", "O=C=O"]),            # bicarbonate to CO2
    (["CCCC(=O)[O-]", "[H+]"], ["CCCC(=O)O"]),           # base not tabulated
    (["CN", "[H+]"], ["C[NH3+]", "O"]),                  # not BH+ alone
    (["CCCC(=O)O", "N"], ["CCCC(=O)[O-]", "[NH4+]"]),    # acid not tabulated
    (["N"], ["N#N", "[H][H]"]),                          # one reactant
])
def test_what_is_not_a_tabulated_transfer_is_none_not_an_error(
        reactants, products):
    assert transfer_between(reactants, products) is None


# --------------------------------------------------------------------------
# A bare proton is read as hydronium
# --------------------------------------------------------------------------

@pytest.mark.parametrize("base,conjugate_acid,expected_delta", [
    ("CN", "C[NH3+]", 10.64 + 1.74),
    ("N", "[NH4+]", 9.25 + 1.74),
    ("CC(=O)[O-]", "CC(=O)O", 4.76 + 1.74),
    ("O=C([O-])O", "O=C(O)O", 6.35 + 1.74),
    ("[OH-]", "O", 15.74 + 1.74),
])
def test_a_base_taking_a_bare_proton_is_judged_against_hydronium(
        base, conjugate_acid, expected_delta):
    """`amine_protonation`, `carboxylate_protonation` and
    `mineral_acid_neutralization` take `[H+]`, which is not in the table: in
    water it is hydronium, so the finding is judged as B + H3O+, with the
    water implicit on both sides."""
    verdict = transfer_between([base, "[H+]"], [conjugate_acid])

    assert verdict is not None
    assert verdict.favoured is True
    assert verdict.delta_pka == pytest.approx(expected_delta)
    assert verdict.acid == "[OH3+]"


def test_the_bare_proton_verdict_keeps_the_water_convention_warning():
    verdict = transfer_between(["CN", "[H+]"], ["C[NH3+]"])

    assert any("1.74" in w for w in verdict.warnings)


def test_the_order_of_a_bare_proton_does_not_matter():
    assert transfer_between(["[H+]", "CN"], ["C[NH3+]"]) is not None
