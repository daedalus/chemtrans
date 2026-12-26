"""The dilution refrigerator: what a 3He/4He mixture can cool, and to what.

No bond changes here, so this is not a reaction and no template expresses it.
Below about 0.87 K a mixture of the two isotopes separates into a
concentrated phase, nearly pure 3He, and a dilute phase that still holds
about 6.6% 3He as T goes to zero. Moving 3He from the first into the second
absorbs heat, and because that solubility stays finite the cooling does not
freeze out the way evaporation does.

    Q = n3 (95 T_mc**2 - 11 T_in**2)        W, for n3 in mol/s and T in K

95 T**2 is the enthalpy of a mole of 3He in the dilute phase, 11 T**2 in the
concentrated one. With T_in = T_mc it is the usual 84 n3 T**2.

What this does not cover: the still, the heat exchangers and their Kapitza
resistance, viscous heating, 4He circulated along with the 3He, and pressure.
Both coefficients are low-temperature limits.
"""

from __future__ import annotations

import math

from .models import DilutionReport, PhaseSplit

#: Enthalpy of 3He over T**2, J/(mol K**2), in the dilute phase and in the
#: concentrated phase.
DILUTE_ENTHALPY = 95.0
CONCENTRATED_ENTHALPY = 11.0
#: 3He mole fraction of the saturated dilute phase as T goes to zero.
#: Sources give 0.064 to 0.066.
DILUTE_SATURATION = 0.066
#: Above this, K, the mixture is one phase at every composition.
TRICRITICAL_TEMPERATURE = 0.867
#: Above this, K, the T**2 enthalpies are flagged as extrapolated.
QUADRATIC_LIMIT = 0.04

LIMITATIONS = [
    "The ideal mixing chamber only: no still, heat-exchanger, Kapitza or "
    "viscous losses, so a real refrigerator does worse.",
    "The 3He flow is supplied by the caller. Nothing here says what the still and pumps deliver.",
    "The enthalpies are low-temperature limits at saturated vapour pressure.",
]


def _check_flow(he3_flow: float) -> None:
    if not (math.isfinite(he3_flow) and he3_flow > 0):
        raise ValueError("The 3He flow must be a positive number of mol/s.")


def _check_temperature(temperature: float) -> None:
    if not temperature > 0:
        raise ValueError("Temperature must be above absolute zero.")
    if temperature >= TRICRITICAL_TEMPERATURE:
        raise ValueError(
            f"{temperature:g} K is not below {TRICRITICAL_TEMPERATURE} K, "
            f"where the mixture stops separating; with one phase there is no "
            f"boundary to move 3He across."
        )


def _report(he3_flow: float, mixing: float, incoming: float, power: float) -> DilutionReport:
    warnings: list[str] = []
    if max(mixing, incoming) > QUADRATIC_LIMIT:
        warnings.append(
            f"The T**2 enthalpies are low-temperature limits and are being "
            f"used above {QUADRATIC_LIMIT} K. Treat the result as indicative."
        )
    if power < 0:
        warnings.append(
            "Negative cooling power: the incoming 3He carries in more heat "
            "than the dilution absorbs, so this temperature cannot be held."
        )
    return DilutionReport(
        he3_flow=he3_flow,
        mixing_temperature=mixing,
        incoming_temperature=incoming,
        cooling_power=power,
        warnings=warnings,
        limitations=list(LIMITATIONS),
    )


def dilution_cooling_power(
    he3_flow: float, mixing_temperature: float, incoming_temperature: float | None = None
) -> DilutionReport:
    """Heat the mixing chamber absorbs, in W.

    `incoming_temperature` is that of the 3He leaving the last heat
    exchanger. Left out, it equals the mixing chamber's: a perfect exchanger,
    and the most cooling this flow can give.
    """
    incoming = mixing_temperature if incoming_temperature is None else incoming_temperature
    _check_flow(he3_flow)
    _check_temperature(mixing_temperature)
    _check_temperature(incoming)
    if incoming < mixing_temperature:
        raise ValueError("The incoming 3He cannot be colder than the mixing chamber.")
    power = he3_flow * (
        DILUTE_ENTHALPY * mixing_temperature**2 - CONCENTRATED_ENTHALPY * incoming**2
    )
    return _report(he3_flow, mixing_temperature, incoming, power)


def dilution_base_temperature(
    he3_flow: float, heat_load: float, incoming_temperature: float
) -> DilutionReport:
    """The mixing-chamber temperature at which the cooling balances a load.

    `heat_load` is in W. With no load the answer is `incoming_temperature`
    over sqrt(95/11), about 2.9: the exchanger sets the limit. A load that
    would leave the chamber warmer than the incoming 3He is refused.
    """
    _check_flow(he3_flow)
    _check_temperature(incoming_temperature)
    if not (math.isfinite(heat_load) and heat_load >= 0):
        raise ValueError("The heat load must be zero or a positive number of W.")
    mixing = math.sqrt(
        (heat_load / he3_flow + CONCENTRATED_ENTHALPY * incoming_temperature**2) / DILUTE_ENTHALPY
    )
    if mixing > incoming_temperature:
        raise ValueError(
            f"This flow cannot absorb {heat_load:g} W below the incoming "
            f"temperature of {incoming_temperature:g} K."
        )
    return _report(he3_flow, mixing, incoming_temperature, heat_load)


def he3_phase_split(he3_fraction: float) -> PhaseSplit:
    """How a cold mixture divides, per mole of mixture (the lever rule).

    Taken as T goes to zero: the concentrated phase is pure 3He and the
    dilute one is at `DILUTE_SATURATION`. At or below that fraction there is
    one phase, and a refrigerator charged with it does not cool.
    """
    if not 0.0 <= he3_fraction <= 1.0:
        raise ValueError("The 3He fraction must be between 0 and 1.")
    if he3_fraction <= DILUTE_SATURATION:
        return PhaseSplit(he3_fraction, 0.0, 1.0, he3_fraction)
    dilute = (1.0 - he3_fraction) / (1.0 - DILUTE_SATURATION)
    return PhaseSplit(he3_fraction, 1.0 - dilute, dilute, DILUTE_SATURATION)
