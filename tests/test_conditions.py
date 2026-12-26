"""Reaction conditions, typed and in stated units.

`ReactionTemplate.conditions` was a free-form dict and became a junk
drawer: `temperature_C` as the string "400-500" and also as "450",
`pressure_atm` as both the integer 200 and the string "200", mixed in with
EC numbers, stability constants and the phrase "required, not
represented". Nothing could read it, and nothing could hand a declared
temperature to `reaction_thermodynamics`, which wants kelvin.

Two things are load-bearing in what follows. Absent conditions mean
unknown, never ambient. And a key the converter does not recognise is kept
rather than dropped.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans.conditions import (
    ATM_IN_BAR,
    KELVIN_OFFSET,
    Conditions,
    ConditionsIncomplete,
    from_legacy,
    one_pot,
    outlook,
)
from chemtrans.thermo import STANDARD_TEMPERATURE

HABER_REACTANTS = [("N#N", 1), ("[H][H]", 3)]
HABER_PRODUCTS = [("N", 2)]


# ==========================================================================
# Units live in the field names
# ==========================================================================

def test_a_celsius_value_in_a_kelvin_field_is_rejected():
    """The junk-drawer failure the field names exist to prevent. Minus
    twenty Celsius is a real temperature; -20 K is not."""
    with pytest.raises(ValueError, match="absolute \\(kelvin\\), not Celsius"):
        Conditions(temperature_k=-20)


@pytest.mark.parametrize("bad", [0, -1, (-5, 10)])
def test_temperature_must_be_above_absolute_zero(bad):
    with pytest.raises(ValueError, match="must be above zero"):
        Conditions(temperature_k=bad)


def test_an_inverted_range_is_rejected():
    with pytest.raises(ValueError, match="inverted"):
        Conditions(temperature_k=(500, 400))


def test_pressure_and_time_are_validated_too():
    with pytest.raises(ValueError, match="must be above zero"):
        Conditions(pressure_bar=0)
    with pytest.raises(ValueError, match="time_h must be positive"):
        Conditions(time_h=0)


def test_only_what_was_given_is_reported():
    sparse = Conditions(temperature_k=353.15, solvent="toluene")
    assert sparse.stated == ("temperature_k", "solvent")
    assert sparse.describe() == "353.15 K, toluene"
    assert Conditions().describe() == "conditions not stated"
    assert Conditions().stated == ()


def test_a_range_is_described_as_a_range():
    assert Conditions(temperature_k=(673.15, 773.15)).describe() \
        == "673.15-773.15 K"


# ==========================================================================
# Converting the old dicts
# ==========================================================================

def test_celsius_and_atmospheres_are_converted():
    converted = from_legacy({"temperature_C": "450", "pressure_atm": 200})
    assert converted.temperature_k == 450 + KELVIN_OFFSET
    assert converted.pressure_bar == pytest.approx(200 * ATM_IN_BAR)


def test_a_range_written_as_a_string_is_read_as_a_range():
    """`"400-500"` was unreadable by anything. It is now a pair."""
    converted = from_legacy({"temperature_C": "400-500"})
    assert converted.temperature_span == (673.15, 773.15)


def test_a_negative_value_is_not_mistaken_for_a_range():
    assert from_legacy({"temperature_C": "-78"}).temperature_k \
        == pytest.approx(-78 + KELVIN_OFFSET)
    assert from_legacy({"temperature_C": "-10-5"}).temperature_span \
        == (-10 + KELVIN_OFFSET, 5 + KELVIN_OFFSET)


def test_unrecognised_keys_are_kept_not_dropped():
    """A key the converter does not know is more likely to be real
    information than noise, so it survives and is flagged."""
    converted = from_legacy({"temperature_C": 25, "ec_number": "1.18.6.1",
                             "log_K": "4.1"})
    assert converted.unconverted == {"ec_number": "1.18.6.1", "log_K": "4.1"}
    assert any("kept as given" in w for w in converted.warnings)


def test_medium_is_not_read_as_solvent():
    """"aqueous" does mean water, but making that leap for one key invites
    it for the rest, so it stays unconverted."""
    converted = from_legacy({"medium": "aqueous"})
    assert converted.solvent is None
    assert converted.unconverted == {"medium": "aqueous"}


def test_an_entirely_unreadable_dict_converts_to_nothing_stated():
    converted = from_legacy({"base": "required, not represented"})
    assert converted.stated == ()
    assert converted.unconverted == {"base": "required, not represented"}


def test_kelvin_is_preferred_over_celsius_when_both_appear():
    assert from_legacy({"temperature_K": 300,
                        "temperature_C": 999}).temperature_k == 300


# ==========================================================================
# Conditions doing work
# ==========================================================================

def test_no_temperature_means_no_evaluation():
    """The principle the module turns on. Defaulting to 298.15 K would
    report a number for conditions nobody specified."""
    with pytest.raises(ConditionsIncomplete, match="unknown, not ambient"):
        outlook(HABER_REACTANTS, HABER_PRODUCTS,
                Conditions(solvent="none", pressure_bar=200))


def test_ammonia_synthesis_is_thermodynamically_worse_at_its_own_conditions():
    """The finding worth having conditions for.

    At 298 K ammonia synthesis is favourable. At the ~725 K an ammonia
    plant runs at, dG is positive and K is around 1e-4. That is not bad
    data -- it is the trade the process makes, since the favourable
    temperature is kinetically hopeless. Conditions are where that becomes
    visible.
    """
    industrial = from_legacy({"temperature_C": "400-500",
                              "pressure_atm": 200, "catalyst": "Fe"})
    report = outlook(HABER_REACTANTS, HABER_PRODUCTS, industrial)

    assert report.standard_delta_g < 0          # favourable at 298 K
    assert report.delta_g > 0                   # not at 725 K
    assert not report.favoured
    assert report.worse_than_standard
    assert report.equilibrium_constant < 1e-3
    assert report.standard_equilibrium_constant > 1e5
    assert any("rate is the binding constraint" in w for w in report.warnings)


def test_a_range_is_evaluated_at_its_midpoint_and_says_so():
    report = outlook(HABER_REACTANTS, HABER_PRODUCTS,
                     Conditions(temperature_k=(673.15, 773.15)))
    assert report.temperature_k == pytest.approx(723.15)
    assert any("midpoint" in w for w in report.warnings)


def test_pressure_is_not_applied_here_and_says_where_it_is():
    """dG and K stay standard-state. Pressure genuinely does move a
    gas-phase equilibrium, so the warning points at the function that
    applies it rather than implying it cannot be applied."""
    report = outlook(HABER_REACTANTS, HABER_PRODUCTS,
                     Conditions(temperature_k=723.15, pressure_bar=200))
    assert any("equilibrium_composition" in w for w in report.warnings)
    assert any("200 bar exactly for ideal gases" in w
               for w in report.warnings)
    unpressurised = outlook(HABER_REACTANTS, HABER_PRODUCTS,
                            Conditions(temperature_k=723.15))
    assert report.equilibrium_constant == unpressurised.equilibrium_constant


def test_standard_conditions_are_not_worse_than_standard():
    report = outlook(HABER_REACTANTS, HABER_PRODUCTS,
                     Conditions(temperature_k=STANDARD_TEMPERATURE))
    assert not report.worse_than_standard
    assert report.favoured
    assert report.delta_g == report.standard_delta_g


def test_the_far_extrapolation_warning_still_comes_through():
    report = outlook(HABER_REACTANTS, HABER_PRODUCTS,
                     Conditions(temperature_k=723.15))
    assert any("temperature-independent" in w for w in report.warnings)


# ==========================================================================
# One pot
# ==========================================================================

def test_steps_needing_different_temperatures_cannot_share_a_pot():
    verdict = one_pot([Conditions(temperature_k=(673, 773)),
                       Conditions(temperature_k=298)])
    assert not verdict["compatible"]
    assert verdict["temperature_window"] is None
    assert any("No temperature suits every step" in c
               for c in verdict["conflicts"])


def test_overlapping_steps_give_a_window():
    verdict = one_pot([Conditions(temperature_k=(300, 360)),
                       Conditions(temperature_k=(340, 400))])
    assert verdict["compatible"]
    assert verdict["temperature_window"] == (340, 360)


def test_unstated_steps_are_counted_not_assumed():
    verdict = one_pot([Conditions(temperature_k=350), Conditions()])
    assert verdict["compatible"]
    assert any("Unstated is unknown, not ambient" in n
               for n in verdict["notes"])


def test_incompatible_ph_is_caught():
    verdict = one_pot([Conditions(ph=1.0), Conditions(ph=12.0)])
    assert not verdict["compatible"]
    assert any("not one medium" in c for c in verdict["conflicts"])


def test_an_unusual_ph_is_reported_not_rejected():
    """Concentrated acid really does go below zero."""
    acid = Conditions(ph=-1.0)
    assert acid.ph == -1.0
    assert any("physically real" in w for w in acid.warnings)


# ==========================================================================
# The boundary
# ==========================================================================

def test_passing_the_one_pot_check_is_not_compatibility():
    """The honest limit. The usual reason a sequence cannot be run in one
    pot is reagent incompatibility, which this knows nothing about."""
    verdict = one_pot([Conditions(temperature_k=300),
                       Conditions(temperature_k=300)])
    assert verdict["compatible"]
    assert any("passing this check is not compatibility" in l
               for l in verdict["limitations"])


def test_recording_conditions_is_not_evidence():
    report = outlook(HABER_REACTANTS, HABER_PRODUCTS,
                     Conditions(temperature_k=723.15))
    assert any("says nothing about whether the reaction works" in l
               for l in report.limitations)
    assert any("not inferred" in l for l in report.limitations)
    assert any("no solvent effect is modelled" in l
               for l in report.limitations)


def test_solvent_and_time_are_recorded_and_unused():
    with_solvent = Conditions(temperature_k=353.15, solvent="toluene",
                              time_h=12.0)
    bare = Conditions(temperature_k=353.15)
    assert outlook(HABER_REACTANTS, HABER_PRODUCTS, with_solvent).delta_g \
        == outlook(HABER_REACTANTS, HABER_PRODUCTS, bare).delta_g


def test_conditions_serialize():
    data = from_legacy({"temperature_C": "400-500", "pressure_atm": 200,
                        "ec_number": "1.18.6.1"}).to_dict()
    assert data["temperature_k"] == (673.15, 773.15)
    assert data["unconverted"] == {"ec_number": "1.18.6.1"}
    assert "673.15-773.15 K" in data["description"]


# ==========================================================================
# Migrating what is already in the repository
# ==========================================================================

def test_a_templates_legacy_dict_is_readable():
    from chemtrans.conditions import template_conditions
    from chemtrans.models import ReactionTemplate

    template = ReactionTemplate(
        name="haber",
        reaction_smarts="[N:1]#[N:2].[H][H]>>[N:1].[N:2]",
        conditions={"temperature_C": "400-500", "pressure_atm": 200,
                    "catalyst": "promoted iron"},
    )
    converted = template_conditions(template)
    assert converted.temperature_span == (673.15, 773.15)
    assert converted.catalyst == "promoted iron"
    assert converted.unconverted == {}


def test_a_template_stating_no_conditions_gets_none_invented():
    """The correct answer, not a failure."""
    from chemtrans.conditions import template_conditions
    from chemtrans.library import standard_templates

    for template in standard_templates():
        converted = template_conditions(template)
        assert converted.temperature_k is None
        assert converted.stated == ()


def test_non_conditions_survive_the_migration():
    """Most templates here record EC numbers and stability constants rather
    than conditions. Those are kept, not lost to a tidier type."""
    from chemtrans.conditions import template_conditions
    from chemtrans.models import ReactionTemplate

    enzyme = ReactionTemplate(
        name="citrate_synthase",
        reaction_smarts="[C:1]>>[C:1]",
        conditions={"ec_number": "2.3.3.1", "enzyme": "citrate synthase"},
    )
    converted = template_conditions(enzyme)
    assert converted.stated == ()
    assert converted.unconverted == {"ec_number": "2.3.3.1",
                                     "enzyme": "citrate synthase"}
