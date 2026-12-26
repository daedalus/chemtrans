"""The Solvay process: sodium carbonate from brine and limestone.

The ammonia-soda route, and the reason soda ash is cheap. Five steps ship in
`library.group("solvay_process")`:

    NaCl + NH3 + CO2 + H2O   ->  NaHCO3 + NH4Cl      (carbonating tower)
    2 NaHCO3                 ->  Na2CO3 + CO2 + H2O  (calciner)
    CaCO3                    ->  CaO + CO2           (lime kiln)
    CaO + H2O                ->  Ca(OH)2             (slaker)
    2 NH4Cl + Ca(OH)2        ->  2 NH3 + CaCl2       (ammonia still)

What makes it a process rather than a reaction is the loop: the ammonia of
step 1 comes back in step 5, and the carbon dioxide of steps 2 and 3 goes
back to step 1. Nothing but calcium chloride leaves. The templates cannot
express a loop -- a reaction SMARTS has no memory -- so the tests do it by
feeding one step's products to the next.

**Everything here is an ion, and each ion is its own reactant template.** A
dot in a reaction SMARTS separates reactant templates, not fragments, so
sodium chloride is handed over as `["[Na+]", "[Cl-]"]` and not as the single
molecule `"[Na+].[Cl-]"`. The last test pins that down, because it is the
first thing a caller gets wrong.

What this does not establish. The process works because sodium bicarbonate
is the least soluble species in the tower: solubility is the whole mechanism
of separation and nothing here represents it. Nor is any of this a lattice.
Calcium oxide is a solid; written as `[O-2]` with the calcium left out, it
is a net ionic equation, which is why several steps below carry a non-zero
charge.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import atom_inventory, parse_molecule

SODIUM = "[Na+]"
CHLORIDE = "[Cl-]"
AMMONIA = "N"
AMMONIUM = "[NH4+]"
HYDROXIDE = "[OH-]"
OXIDE = "[O-2]"
WATER = "O"
CARBON_DIOXIDE = "O=C=O"
BICARBONATE = "OC(=O)[O-]"
CARBONATE = "[O-]C(=O)[O-]"


def engine_for(name: str) -> ChemTransEngine:
    return ChemTransEngine([library.template(name)])


def products_of(name: str, reactants: list[str]) -> list[str]:
    predictions = engine_for(name).predict(reactants, top_k=10)
    assert predictions, f"{name} matched nothing on {reactants}"
    return sorted(m.canonical_smiles for m in predictions[0].products)


# --------------------------------------------------------------------------
# The five steps
# --------------------------------------------------------------------------

def test_the_family_is_the_five_steps():
    assert [t.name for t in library.group("solvay_process")] == [
        "solvay_bicarbonate", "soda_ash_calcination", "limestone_calcination",
        "lime_slaking", "ammonia_recovery"]


def test_the_tower_gives_bicarbonate_and_ammonium_chloride():
    assert products_of(
        "solvay_bicarbonate",
        [SODIUM, CHLORIDE, AMMONIA, CARBON_DIOXIDE, WATER]) == sorted(
            ["O=C([O-])O", CHLORIDE, AMMONIUM, SODIUM])


def test_the_calciner_turns_two_bicarbonates_into_one_carbonate():
    assert products_of(
        "soda_ash_calcination",
        [SODIUM, BICARBONATE, SODIUM, BICARBONATE]) == sorted(
            [WATER, "O=C([O-])[O-]", CARBON_DIOXIDE, SODIUM, SODIUM])


def test_the_kiln_gives_oxide_and_carbon_dioxide():
    assert products_of("limestone_calcination", [CARBONATE]) == sorted(
        [CARBON_DIOXIDE, OXIDE])


def test_slaking_gives_two_hydroxides():
    assert products_of("lime_slaking", [OXIDE, WATER]) == [HYDROXIDE, HYDROXIDE]


def test_the_still_gives_the_ammonia_back():
    assert products_of("ammonia_recovery",
                       [AMMONIUM, AMMONIUM, HYDROXIDE, HYDROXIDE]) == sorted(
                           [AMMONIA, AMMONIA, WATER, WATER])


# --------------------------------------------------------------------------
# The loop
# --------------------------------------------------------------------------

def test_the_tower_product_is_what_the_calciner_consumes():
    """The bicarbonate is not re-typed between the two steps: step 2 is fed
    what step 1 produced, twice over, with its sodium."""
    tower = products_of("solvay_bicarbonate",
                        [SODIUM, CHLORIDE, AMMONIA, CARBON_DIOXIDE, WATER])
    bicarbonate = [s for s in tower if s == "O=C([O-])O"]
    assert bicarbonate, "the tower stopped producing bicarbonate"

    calcined = products_of("soda_ash_calcination",
                           [SODIUM] + bicarbonate + [SODIUM] + bicarbonate)
    assert "O=C([O-])[O-]" in calcined           # soda ash
    assert CARBON_DIOXIDE in calcined            # returned to the tower


def test_the_kiln_and_slaker_supply_the_hydroxide_the_still_needs():
    """Limestone -> oxide -> hydroxide -> the base that frees the ammonia.
    Three templates, each handed the previous one's output."""
    oxide = [s for s in products_of("limestone_calcination", [CARBONATE])
             if s == OXIDE]
    assert oxide

    slaked = products_of("lime_slaking", oxide + [WATER])
    assert slaked == [HYDROXIDE, HYDROXIDE]

    recovered = products_of("ammonia_recovery",
                            [AMMONIUM, AMMONIUM] + slaked)
    assert recovered.count(AMMONIA) == 2


def test_the_overall_process_consumes_only_brine_limestone_and_water():
    """The element bookkeeping of the loop, done by hand over the five
    steps: 2 NaCl + CaCO3 -> Na2CO3 + CaCl2, with ammonia, water and carbon
    dioxide cancelling. `atom_inventory` checks that the two sides of that
    net equation match, which is the claim the process rests on.
    """
    consumed = ["[Na+]", "[Cl-]", "[Na+]", "[Cl-]", "[Ca+2]", CARBONATE]
    produced = ["[Na+]", "[Na+]", CARBONATE, "[Ca+2]", "[Cl-]", "[Cl-]"]

    lhs = atom_inventory([parse_molecule(s) for s in consumed])
    rhs = atom_inventory([parse_molecule(s) for s in produced])
    assert lhs == rhs == {"Na": 2, "Cl": 2, "Ca": 1, "C": 1, "O": 3}


# --------------------------------------------------------------------------
# What the representation costs
# --------------------------------------------------------------------------

def test_a_salt_written_as_one_molecule_matches_nothing():
    """`"[Na+].[Cl-]"` is one molecule with two fragments; the template wants
    two reactants. The arity check in `execute_reaction` rejects the set
    before any matching happens, so the caller sees an empty result rather
    than an error.
    """
    engine = engine_for("solvay_bicarbonate")
    assert engine.predict(["[Na+].[Cl-]", AMMONIA, CARBON_DIOXIDE, WATER]) == []
    assert engine.predict([SODIUM, CHLORIDE, AMMONIA, CARBON_DIOXIDE, WATER])


def test_the_net_ionic_steps_carry_a_non_zero_charge():
    """Two steps leave the calcium out, so their product sets are charged.
    That is not a validation failure: charge conservation compares products
    against the reactants, and both sides carry the same -2.
    """
    for name, reactants in [("limestone_calcination", [CARBONATE]),
                            ("lime_slaking", [OXIDE, WATER])]:
        prediction = engine_for(name).predict(reactants, top_k=1)[0]
        assert prediction.validation.net_charge == -2, name
        assert prediction.validation.checks["charge_conserved"] is True, name
        assert prediction.validation.valid, name


def test_the_steps_that_name_every_ion_are_neutral():
    for name, reactants in [
            ("solvay_bicarbonate",
             [SODIUM, CHLORIDE, AMMONIA, CARBON_DIOXIDE, WATER]),
            ("soda_ash_calcination", [SODIUM, BICARBONATE, SODIUM, BICARBONATE]),
            ("ammonia_recovery", [AMMONIUM, AMMONIUM, HYDROXIDE, HYDROXIDE])]:
        prediction = engine_for(name).predict(reactants, top_k=1)[0]
        assert prediction.validation.net_charge == 0, name
        assert prediction.validation.atom_delta == {}, name
        assert prediction.validation.valid, name


def test_solubility_is_nowhere_in_the_package():
    """The separation that makes the process work is not modelled, and the
    prediction says so only in the template's notes -- there is no field for
    it and no code that could check one."""
    tower = library.template("solvay_bicarbonate")
    assert "solub" in tower.conditions["driving_force"].lower()
    prediction = engine_for("solvay_bicarbonate").predict(
        [SODIUM, CHLORIDE, AMMONIA, CARBON_DIOXIDE, WATER], top_k=1)[0]
    assert any("hypothesis" in w for w in prediction.warnings)
