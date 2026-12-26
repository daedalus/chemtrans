"""Yields, and pressure applied rather than merely recorded.

`Conditions` could record 200 bar and then said so in a warning: the
constant stayed the standard-state one, because an ideal-gas yield at that
pressure would be confidently wrong. That was right about fugacity and
wrong to stop there. The pressure dependence of a gas-phase equilibrium is
not a correction -- `Kx = Kp * P**-dn` is exact for ideal gases and follows
from the stoichiometry alone.

Three different numbers get called "yield" and only one is predicted here:
theoretical (arithmetic), equilibrium (thermodynamics), reported
(somebody's experiment). The tests keep them apart.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans.yields import (
    IDEAL_GAS_LIMIT_BAR,
    NoPressureDependence,
    ReportedYield,
    check_reported,
    equilibrium_composition,
    equilibrium_yield,
    limiting_reagent,
    percent_yield,
    pressure_effect,
    theoretical_yield,
)

# N2 + 3 H2 -> 2 NH3, four moles of gas to two
HABER_R = [("N#N", 1), ("[H][H]", 3)]
HABER_P = [("N", 2)]
AMMONIA = "N"

# CO + H2O -> CO2 + H2, two moles of gas to two
WGS_R = [("[C-]#[O+]", 1), ("O", 1)]
WGS_P = [("O=C=O", 1), ("[H][H]", 1)]


# ==========================================================================
# Pressure actually applied
# ==========================================================================

def test_ammonia_equilibrium_reproduces_the_published_curve():
    """The check that mattered before shipping this.

    Equilibrium ammonia mole fraction from a stoichiometric feed at 200
    bar: about 46% at 673 K, 36% at 723 K, 28% at 773 K. Those are the
    figures in the standard tables, and they come out of `Kx = Kp * P**2`
    with no fitting.
    """
    expected = {673.15: 0.46, 723.15: 0.36, 773.15: 0.28}
    for temperature, fraction in expected.items():
        composition = equilibrium_composition(
            HABER_R, HABER_P, temperature=temperature, pressure_bar=200)
        assert composition.mole_fractions[AMMONIA] == pytest.approx(
            fraction, abs=0.02)


def test_pressure_raises_the_ammonia_fraction_monotonically():
    table = pressure_effect(HABER_R, HABER_P, temperature=723.15,
                            pressures=(1, 10, 100, 200, 400))
    fractions = [table[p].mole_fractions[AMMONIA] for p in sorted(table)]
    assert fractions == sorted(fractions)
    assert fractions[0] < 0.01        # hopeless at one bar
    assert fractions[-1] > 0.45       # worth doing at four hundred


def test_the_exponent_is_the_change_in_moles_of_gas():
    composition = equilibrium_composition(HABER_R, HABER_P,
                                          temperature=723.15,
                                          pressure_bar=200)
    assert composition.delta_n == -2
    assert composition.kx == pytest.approx(composition.kp * 200 ** 2)


def test_kp_does_not_move_with_pressure():
    """Only the mole-fraction constant does. Kp is a function of
    temperature alone, and conflating the two is the error this guards."""
    low = equilibrium_composition(HABER_R, HABER_P, temperature=723.15,
                                 pressure_bar=1)
    high = equilibrium_composition(HABER_R, HABER_P, temperature=723.15,
                                   pressure_bar=400)
    assert low.kp == high.kp
    assert high.kx > low.kx


# ==========================================================================
# When pressure cannot matter
# ==========================================================================

def test_a_reaction_with_no_change_in_moles_is_pressure_independent():
    """The water-gas shift is two moles of gas either side."""
    low = equilibrium_composition(WGS_R, WGS_P, temperature=700,
                                  pressure_bar=1)
    high = equilibrium_composition(WGS_R, WGS_P, temperature=700,
                                   pressure_bar=200)
    assert low.delta_n == 0
    assert low.kx == high.kx
    assert low.extent == pytest.approx(high.extent)
    assert any("does not depend on pressure at all" in w
               for w in low.warnings)


def test_tabulating_pressure_for_such_a_reaction_is_refused():
    """Rather than return identical rows, which would imply pressure had
    been weighed and found unimportant for some subtler reason."""
    with pytest.raises(NoPressureDependence, match="nothing to tabulate"):
        pressure_effect(WGS_R, WGS_P, temperature=700)


# ==========================================================================
# Honesty about the ideal gas
# ==========================================================================

def test_high_pressure_is_flagged_as_ideal_gas_only():
    composition = equilibrium_composition(HABER_R, HABER_P,
                                          temperature=723.15,
                                          pressure_bar=200)
    assert any("fugacity corrections stop being negligible" in w
               for w in composition.warnings)
    assert any("cannot quantify" in w for w in composition.warnings)


def test_ordinary_pressure_is_not_flagged():
    composition = equilibrium_composition(HABER_R, HABER_P,
                                          temperature=723.15,
                                          pressure_bar=IDEAL_GAS_LIMIT_BAR)
    assert not any("fugacity" in w for w in composition.warnings)


def test_a_single_equilibrium_is_not_a_process():
    composition = equilibrium_composition(HABER_R, HABER_P,
                                          temperature=723.15,
                                          pressure_bar=200)
    assert any("Removing product as it forms" in l
               for l in composition.limitations)
    assert any("never how long it takes" in l for l in composition.limitations)
    assert any("ideal gas" in l for l in composition.limitations)


@pytest.mark.parametrize("bad", [0, -1])
def test_pressure_must_be_positive(bad):
    with pytest.raises(ValueError, match="pressure_bar must be positive"):
        equilibrium_composition(HABER_R, HABER_P, pressure_bar=bad)


def test_a_feed_missing_a_reactant_is_refused():
    with pytest.raises(ValueError, match="cannot proceed"):
        equilibrium_composition(HABER_R, HABER_P, temperature=723.15,
                                feed={"N#N": 1.0})


def test_a_custom_feed_is_honoured():
    """Excess hydrogen pushes the equilibrium further."""
    stoichiometric = equilibrium_composition(
        HABER_R, HABER_P, temperature=723.15, pressure_bar=200)
    excess = equilibrium_composition(
        HABER_R, HABER_P, temperature=723.15, pressure_bar=200,
        feed={"N#N": 1.0, "[H][H]": 6.0})
    assert excess.conversion > stoichiometric.conversion


# ==========================================================================
# Theoretical yield: arithmetic
# ==========================================================================

def test_the_limiting_reagent_is_found():
    limiter = limiting_reagent(HABER_R, {"N#N": 1.0, "[H][H]": 2.0})
    assert limiter.species == "[H][H]"        # 2/3 < 1/1
    assert limiter.maximum_extent == pytest.approx(2.0 / 3.0)


def test_a_stoichiometric_feed_has_no_single_limiter():
    """Both run out together. The tie is broken by name so the answer is
    reproducible, and either species is equally correct."""
    limiter = limiting_reagent(HABER_R, {"N#N": 1.0, "[H][H]": 3.0})
    assert limiter.maximum_extent == pytest.approx(1.0)


def test_theoretical_yield_is_the_stoichiometric_ceiling():
    assert theoretical_yield(HABER_R, HABER_P,
                             {"N#N": 1.0, "[H][H]": 3.0}) == {AMMONIA: 2.0}
    assert theoretical_yield(HABER_R, HABER_P,
                             {"N#N": 5.0, "[H][H]": 3.0}) == {AMMONIA: 2.0}


def test_percent_yield_is_division():
    assert percent_yield(0.85, 1.0) == 85.0
    with pytest.raises(ValueError, match="theoretical must be positive"):
        percent_yield(1.0, 0.0)
    with pytest.raises(ValueError, match="must not be negative"):
        percent_yield(-1.0, 1.0)


def test_a_yield_over_one_hundred_is_computable_and_means_an_error():
    """The number is returned, because the arithmetic is the arithmetic.
    What it means is in the docstring: impure product or the wrong limiting
    reagent, never an overperforming reaction."""
    assert percent_yield(1.2, 1.0) == pytest.approx(120.0)


# ==========================================================================
# Equilibrium yield, and the inequality between the three
# ==========================================================================

def test_equilibrium_yield_rises_with_pressure():
    low = equilibrium_yield(HABER_R, HABER_P, AMMONIA, 723.15, 1)
    high = equilibrium_yield(HABER_R, HABER_P, AMMONIA, 723.15, 200)
    assert low < 1.0 < high < 100.0


def test_equilibrium_never_reaches_the_theoretical_ceiling():
    """The ordering that holds by construction."""
    for pressure in (1, 10, 100, 200, 400):
        assert equilibrium_yield(HABER_R, HABER_P, AMMONIA, 723.15,
                                 pressure) < 100.0


# ==========================================================================
# Reported yields: never predicted
# ==========================================================================

def test_a_reported_yield_needs_a_source():
    """Nothing here infers a yield, so an unattributed percentage is a
    rumour and the type will not hold one."""
    with pytest.raises(ValueError, match="needs a source"):
        ReportedYield(percent=85.0, source="")
    with pytest.raises(ValueError, match="needs a source"):
        ReportedYield(percent=85.0, source="   ")
    assert ReportedYield(percent=85.0, source="Org. Synth. 1998").percent == 85


def test_a_reported_yield_above_one_hundred_is_rejected():
    with pytest.raises(ValueError, match="not an overperforming reaction"):
        ReportedYield(percent=101.0, source="somewhere")


def test_a_reported_yield_beating_equilibrium_is_flagged_both_ways():
    """An ammonia plant really does report near-total conversion, by
    removing product and recycling the feed. That is not a contradiction
    and not a confirmation, and the check says so instead of choosing."""
    industrial = ReportedYield(percent=97.0, source="industrial, with recycle",
                               temperature_k=723.15, pressure_bar=200)
    verdict = check_reported(industrial, HABER_R, HABER_P, AMMONIA)
    assert verdict["checked"]
    assert verdict["exceeds_equilibrium"]
    assert verdict["equilibrium_percent"] < 60
    note = verdict["notes"][0]
    assert "product was removed as it formed" in note
    assert "stated conditions are" in note
    assert "cannot tell those apart" in note


def test_a_plausible_reported_yield_is_not_flagged():
    modest = ReportedYield(percent=20.0, source="single pass",
                           temperature_k=723.15, pressure_bar=200)
    verdict = check_reported(modest, HABER_R, HABER_P, AMMONIA)
    assert verdict["checked"]
    assert not verdict["exceeds_equilibrium"]
    assert verdict["notes"] == []


def test_a_reported_yield_without_a_temperature_is_not_checked():
    """Unstated is unknown, not ambient -- the same rule as conditions."""
    bare = ReportedYield(percent=85.0, source="a paper")
    verdict = check_reported(bare, HABER_R, HABER_P, AMMONIA)
    assert not verdict["checked"]
    assert "Unstated is unknown, not ambient" in verdict["reason"]


def test_reported_and_equilibrium_yields_serialize():
    assert ReportedYield(percent=85.0, source="x",
                         temperature_k=300).to_dict()["source"] == "x"
    data = equilibrium_composition(HABER_R, HABER_P, temperature=723.15,
                                   pressure_bar=200).to_dict()
    assert data["delta_n"] == -2
    assert 0 < data["conversion"] < 1
