"""The dilution refrigerator: cooling power, base temperature, phase split.

The arithmetic is checked against the standard 84 n T**2 form and against
itself. Nothing here compares with a real refrigerator, which does worse.
"""

import math

import pytest

from chemtrans import dilution_base_temperature, dilution_cooling_power, he3_phase_split
from chemtrans.dilution import DILUTE_SATURATION, QUADRATIC_LIMIT, TRICRITICAL_TEMPERATURE


def test_a_perfect_exchanger_gives_the_textbook_84():
    report = dilution_cooling_power(1e-3, 0.010)
    assert report.cooling_power == pytest.approx(84 * 1e-3 * 0.010**2)
    assert report.incoming_temperature == 0.010
    assert report.warnings == []
    assert report.limitations


def test_warmer_incoming_he3_costs_cooling_until_none_is_left():
    ideal = dilution_cooling_power(1e-3, 0.010).cooling_power
    assert 0 < dilution_cooling_power(1e-3, 0.010, 0.020).cooling_power < ideal

    # sqrt(95/11) = 2.94 times the mixing temperature is the limit.
    limit = 0.010 * math.sqrt(95 / 11)
    assert dilution_cooling_power(1e-3, 0.010, limit).cooling_power == pytest.approx(0, abs=1e-15)
    past = dilution_cooling_power(1e-3, 0.010, 0.031)
    assert past.cooling_power < 0
    assert any("cannot be held" in w for w in past.warnings)


@pytest.mark.parametrize("load", [0.0, 1e-6, 5e-6])
def test_base_temperature_inverts_cooling_power(load):
    base = dilution_base_temperature(1e-3, load, 0.020)
    back = dilution_cooling_power(1e-3, base.mixing_temperature, 0.020)
    assert back.cooling_power == pytest.approx(load, abs=1e-15)


def test_a_load_beyond_the_flow_is_refused():
    """The most this flow absorbs at 20 mK is 84 n T**2 = 33.6 uW."""
    assert dilution_base_temperature(1e-3, 33e-6, 0.020).mixing_temperature < 0.020
    with pytest.raises(ValueError, match="cannot absorb"):
        dilution_base_temperature(1e-3, 34e-6, 0.020)


def test_the_quadratic_law_is_flagged_when_warm_and_refused_with_one_phase():
    assert dilution_cooling_power(1e-3, QUADRATIC_LIMIT).warnings == []
    assert "low-temperature limits" in dilution_cooling_power(1e-3, 0.1).warnings[0]
    with pytest.raises(ValueError, match="stops separating"):
        dilution_cooling_power(1e-3, TRICRITICAL_TEMPERATURE)


@pytest.mark.parametrize(
    "arguments",
    [
        (0.0, 0.01),
        (-1e-3, 0.01),
        (math.nan, 0.01),
        (1e-3, 0.0),
        (1e-3, math.nan),
        (1e-3, 0.02, 0.01),
    ],
)
def test_unphysical_input_is_refused(arguments):
    with pytest.raises(ValueError):
        dilution_cooling_power(*arguments)


@pytest.mark.parametrize("load", [-1e-6, math.nan, math.inf])
def test_an_unphysical_load_is_refused(load):
    with pytest.raises(ValueError):
        dilution_base_temperature(1e-3, load, 0.02)


@pytest.mark.parametrize("fraction", [0.0, 0.03, DILUTE_SATURATION, 0.25, 0.7, 1.0])
def test_the_split_conserves_both_isotopes(fraction):
    split = he3_phase_split(fraction)
    he3 = split.concentrated + split.dilute * split.dilute_he3_fraction
    he4 = split.dilute * (1 - split.dilute_he3_fraction)
    assert he3 == pytest.approx(fraction)
    assert he4 == pytest.approx(1 - fraction)
    assert split.concentrated >= 0 and split.dilute >= 0


def test_a_lean_mixture_does_not_separate():
    assert he3_phase_split(0.10).concentrated > 0
    assert he3_phase_split(0.05).concentrated == 0
    with pytest.raises(ValueError):
        he3_phase_split(1.1)
