"""Thermodynamics and kinetics: whether a reaction goes, and how fast.

Everything else in this package reasons from structure. This cannot: a
standard enthalpy of formation is measured, not derived from a graph. So
`chemtrans/thermo.py` is a table of measurements plus textbook equations,
and the tests below are as much about what it refuses to answer as about
what it computes.

The arithmetic is checked against values with known answers. The strongest
of those is water electrolysis, where the formation data alone reproduces
the measured 1.229 V cell potential to four figures -- which it would not
do if either the table or the equations were wrong.
"""
import math

import pytest

pytest.importorskip("rdkit")

from chemtrans import (
    Kinetics,
    arrhenius_rate,
    cell_potential,
    half_life_first_order,
    le_chatelier,
    reaction_thermodynamics,
    thermo_data,
)
from chemtrans.thermo import ThermoDataUnknown

NITROGEN, HYDROGEN, OXYGEN = "N#N", "[H][H]", "O=O"
AMMONIA, WATER = "N", "O"
NITRIC_OXIDE = "[N]=O"
SO2, SO3 = "O=S=O", "O=S(=O)=O"

HABER = ([(NITROGEN, 1), (HYDROGEN, 3)], [(AMMONIA, 2)])


# ==========================================================================
# Against known answers
# ==========================================================================

def test_the_haber_process_reproduces_the_textbook_numbers():
    report = reaction_thermodynamics(*HABER)
    assert report.delta_h == pytest.approx(-91.8, abs=0.5)      # kJ/mol
    assert report.delta_s == pytest.approx(-198.1, abs=1.0)     # J/mol/K
    assert report.delta_g == pytest.approx(-32.8, abs=0.5)      # kJ/mol
    assert report.equilibrium_constant == pytest.approx(5.4e5, rel=0.1)
    assert report.spontaneous


def test_the_contact_process_reproduces_the_textbook_numbers():
    report = reaction_thermodynamics([(SO2, 2), (OXYGEN, 1)], [(SO3, 2)])
    assert report.delta_h == pytest.approx(-197.8, abs=0.5)
    assert report.delta_g == pytest.approx(-141.7, abs=0.5)
    assert report.spontaneous


def test_water_electrolysis_gives_the_measured_cell_voltage():
    """The strongest check available. 237.1 kJ per mole of hydrogen and
    1.229 V are both measured values, and both fall out of formation
    enthalpies and entropies that were tabulated independently."""
    report = reaction_thermodynamics(
        [(WATER, 2, "l")], [(HYDROGEN, 2), (OXYGEN, 1)])
    assert report.delta_g / 2 == pytest.approx(237.1, abs=0.3)
    assert not report.spontaneous
    # Four electrons for two waters. Negative because the reaction is not
    # spontaneous: the magnitude is the voltage that must be applied.
    assert cell_potential(report, electrons=4) == pytest.approx(-1.229, abs=0.001)


# ==========================================================================
# Haber's compromise, which is the point of having both halves
# ==========================================================================

def test_heating_the_haber_process_destroys_the_equilibrium():
    """Ammonia synthesis is strongly favoured at room temperature and
    hopeless at plant temperature. The constant falls through unity by
    nine orders of magnitude."""
    cold = reaction_thermodynamics(*HABER, temperature=298.15)
    hot = reaction_thermodynamics(*HABER, temperature=700.0)
    assert cold.equilibrium_constant > 1e5
    assert hot.equilibrium_constant < 1e-3
    assert cold.spontaneous and not hot.spontaneous


def test_le_chatelier_explains_why_the_plant_is_hot_and_compressed():
    """The two halves of the compromise, each following rigorously from a
    sign: heat is the wrong direction thermodynamically but the only way
    to get a usable rate, and compression is what buys back the loss."""
    shift = le_chatelier(*HABER)
    assert shift["heating_shifts"] == "left"        # exothermic
    assert shift["compression_shifts"] == "right"   # 4 mol gas -> 2 mol
    assert shift["gas_mole_change"] == -2.0
    assert any("fugacity" in l for l in shift["limitations"])


def test_le_chatelier_reports_no_pressure_effect_when_moles_are_unchanged():
    shift = le_chatelier([(NITROGEN, 1), (OXYGEN, 1)], [(NITRIC_OXIDE, 2)])
    assert shift["compression_shifts"] == "neither"
    assert shift["heating_shifts"] == "right"       # endothermic
    assert shift["gas_mole_change"] == 0.0


# ==========================================================================
# Birkeland-Eyde: why it needs an arc
# ==========================================================================

def test_nitric_oxide_is_impossible_cold_and_merely_bad_hot():
    """The process exists because the equilibrium is hopeless at ordinary
    temperatures and only barely workable in an arc, which is why it lost
    to Haber-Bosch."""
    cold = reaction_thermodynamics(
        [(NITROGEN, 1), (OXYGEN, 1)], [(NITRIC_OXIDE, 2)])
    assert cold.delta_h > 180                       # endothermic
    assert cold.equilibrium_constant < 1e-25

    arc = reaction_thermodynamics(
        [(NITROGEN, 1), (OXYGEN, 1)], [(NITRIC_OXIDE, 2)], temperature=3000.0)
    assert 1e-3 < arc.equilibrium_constant < 1e-1   # percent-level, as built


def test_a_far_extrapolation_says_so():
    """Enthalpy and entropy are tabulated at 298 K and treated as
    constant. At 3000 K that is good for an order of magnitude and no
    more, and the report says which."""
    arc = reaction_thermodynamics(
        [(NITROGEN, 1), (OXYGEN, 1)], [(NITRIC_OXIDE, 2)], temperature=3000.0)
    assert any("temperature-independent" in w for w in arc.warnings)
    assert any("magnitude" in w for w in arc.warnings)
    assert reaction_thermodynamics(*HABER).warnings == []


# ==========================================================================
# Kinetics, and the gap it fills
# ==========================================================================

def test_the_rate_constant_rises_with_temperature():
    kinetics = Kinetics(a_factor=1e13, activation_energy=100.0)
    assert arrhenius_rate(kinetics, 400.0) > arrhenius_rate(kinetics, 300.0)


def test_arrhenius_matches_a_hand_computed_value():
    kinetics = Kinetics(a_factor=1e13, activation_energy=100.0)
    expected = 1e13 * math.exp(-100_000 / (8.314462618 * 500.0))
    assert arrhenius_rate(kinetics, 500.0) == pytest.approx(expected, rel=1e-9)


def test_half_life_is_the_usual_first_order_expression():
    assert half_life_first_order(math.log(2)) == pytest.approx(1.0)


def test_the_quench_is_the_whole_point_of_having_both():
    """Nitric oxide is wildly unstable at room temperature -- the
    equilibrium constant for its decomposition is about 1e30 -- and it
    survives anyway, because the rate is nil. Thermodynamics alone says
    the arc's product cannot exist; thermodynamics plus kinetics says it
    persists if you cool it fast enough, which is what the process does.

    The activation energy here is illustrative, chosen to be the right
    order for an uncatalysed bond-breaking step, not a measured value for
    this reaction.
    """
    decomposition = reaction_thermodynamics(
        [(NITRIC_OXIDE, 2)], [(NITROGEN, 1), (OXYGEN, 1)])
    assert decomposition.spontaneous
    assert decomposition.equilibrium_constant > 1e25

    illustrative = Kinetics(a_factor=1e13, activation_energy=300.0,
                            source="illustrative, not measured")
    cold = half_life_first_order(arrhenius_rate(illustrative, 298.15))
    hot = half_life_first_order(arrhenius_rate(illustrative, 3000.0))
    seconds_in_a_year = 3.156e7
    assert cold / seconds_in_a_year > 1e20        # frozen solid
    assert hot < 1e-6                             # instant
    # And the report never claims otherwise on its own.
    assert any("says nothing about rate" in l
               for l in decomposition.limitations)


# ==========================================================================
# What it refuses
# ==========================================================================

def test_an_untabulated_species_raises_rather_than_guessing():
    """The central design decision. A plausible equilibrium constant for a
    molecule nobody has measured would be the most misleading thing this
    package could emit."""
    with pytest.raises(ThermoDataUnknown) as excinfo:
        reaction_thermodynamics([("c1ccccc1", 1)], [(AMMONIA, 1)])
    message = str(excinfo.value)
    assert "measured, not derived from structure" in message
    assert "_RAW_THERMOCHEMISTRY" in message


def test_the_wrong_phase_raises_and_names_the_right_ones():
    """Liquid and gaseous water differ by the enthalpy of vaporization,
    so a silent fallback would quietly shift every answer."""
    with pytest.raises(ThermoDataUnknown) as excinfo:
        thermo_data(WATER, phase="s")
    assert "available phases" in str(excinfo.value)
    assert thermo_data(WATER, "l").formation_enthalpy != \
        thermo_data(WATER, "g").formation_enthalpy


def test_phase_changes_the_answer():
    liquid = reaction_thermodynamics(
        [(WATER, 2, "l")], [(HYDROGEN, 2), (OXYGEN, 1)])
    vapour = reaction_thermodynamics(
        [(WATER, 2, "g")], [(HYDROGEN, 2), (OXYGEN, 1)])
    assert liquid.delta_g != vapour.delta_g
    assert liquid.delta_g > vapour.delta_g      # condensing costs more to split


@pytest.mark.parametrize("temperature", [0.0, -1.0])
def test_temperature_must_be_above_absolute_zero(temperature):
    with pytest.raises(ValueError):
        reaction_thermodynamics(*HABER, temperature=temperature)


def test_coefficients_must_be_positive_on_both_sides():
    with pytest.raises(ValueError) as excinfo:
        reaction_thermodynamics([(NITROGEN, -1)], [(AMMONIA, 2)])
    assert "correct side" in str(excinfo.value)


def test_an_overwhelming_equilibrium_is_reported_not_crashed():
    """exp() overflows long before the chemistry stops meaning anything."""
    report = reaction_thermodynamics([(SO2, 2), (OXYGEN, 1)], [(SO3, 2)],
                                     temperature=5.0)
    assert math.isinf(report.equilibrium_constant)
    assert any("beyond floating-point range" in w for w in report.warnings)


def test_the_report_states_what_it_is_not():
    report = reaction_thermodynamics(*HABER)
    assert any("not a prediction from structure" in l
               for l in report.limitations)
    assert any("fugacity" in l for l in report.limitations)
    assert any("says nothing about rate" in l for l in report.limitations)
