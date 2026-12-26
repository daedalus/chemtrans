"""Carbon dioxide as a fluid: its phase, density and fugacity at T and P.

No bond changes here, so this is not a reaction; the reactions are the
`supercritical_co2` family in `library.py`. Above 304.13 K and 73.8 bar CO2
is one phase, with no boiling between gas-like and liquid-like, and its
density -- which is what sets how well it dissolves things -- runs from one
to the other on pressure alone. At 313 K, 80 bar gives about 280 kg/m3 and
200 bar about 840.

Density and fugacity come from the Peng-Robinson equation of state, the
saturation and melting lines from Span and Wagner (1996).

What this does not cover: mixtures. A cosolvent, a dissolved substrate or
hydrogen moves the critical point, and nothing here says where to. Nor does
it say what dissolves, or how fast anything reacts.
"""

from __future__ import annotations

import math

from .models import CO2State

GAS_CONSTANT = 8.314462618  # J/(mol K)
MOLAR_MASS = 0.0440098  # kg/mol

CRITICAL_TEMPERATURE = 304.1282  # K
CRITICAL_PRESSURE = 73.773  # bar
CRITICAL_DENSITY = 467.6  # kg/m3
TRIPLE_TEMPERATURE = 216.592  # K
TRIPLE_PRESSURE = 5.1795  # bar
ACENTRIC_FACTOR = 0.22394

#: The range the error figures in `LIMITATIONS` were measured over. Outside
#: it the state is refused.
MAX_TEMPERATURE = 700.0  # K
MAX_PRESSURE = 1000.0  # bar

#: Around the critical point, as T/Tc and P/Pc, the density is flagged.
NEAR_CRITICAL_T = (0.95, 1.10)
NEAR_CRITICAL_P = (0.8, 2.0)

LIMITATIONS = [
    "Pure CO2 only. A cosolvent, a substrate or hydrogen shifts the critical "
    "point, so a real reaction mixture may be two phases where this says one.",
    "Peng-Robinson, not the reference equation of state. Measured against "
    "Span-Wagner, the density is within about 10% away from the critical "
    "point and 16% beside it; the fugacity coefficient is within about 5% up "
    "to 500 bar and 10% at 1000.",
    "On the saturation line below the critical temperature both phases "
    "exist, and this reports the liquid. A fraction of a bar decides, so "
    "within that of the line the density can be the wrong phase's.",
    "Density is not solubility: nothing here says what the fluid dissolves.",
]


def co2_saturation_pressure(temperature: float) -> float:
    """Pressure in bar at which liquid and gas coexist.

    Refused outside the triple point to the critical point, where there is no
    such pressure.
    """
    if not TRIPLE_TEMPERATURE <= temperature <= CRITICAL_TEMPERATURE:
        raise ValueError(
            f"Liquid and gaseous CO2 coexist only from {TRIPLE_TEMPERATURE} "
            f"to {CRITICAL_TEMPERATURE} K; got {temperature:g} K."
        )
    t = 1.0 - temperature / CRITICAL_TEMPERATURE
    series = -7.0602087 * t + 1.9391218 * t**1.5 - 1.6463597 * t**2 - 3.2995634 * t**4
    return CRITICAL_PRESSURE * math.exp(CRITICAL_TEMPERATURE / temperature * series)


def _melting_pressure(temperature: float) -> float:
    t = temperature / TRIPLE_TEMPERATURE - 1.0
    return TRIPLE_PRESSURE * (1.0 + 1955.539 * t + 2055.4593 * t**2)


def _check(temperature: float, pressure: float) -> None:
    if not TRIPLE_TEMPERATURE <= temperature <= MAX_TEMPERATURE:
        raise ValueError(
            f"Temperature must be from {TRIPLE_TEMPERATURE} K, the triple "
            f"point, to {MAX_TEMPERATURE:g} K; got {temperature:g}. It is "
            f"absolute (kelvin), not Celsius."
        )
    if not 0.0 < pressure <= MAX_PRESSURE:
        raise ValueError(
            f"Pressure must be above zero and at most {MAX_PRESSURE:g} bar; got {pressure:g}."
        )
    if pressure > _melting_pressure(temperature):
        raise ValueError(f"CO2 is solid at {temperature:g} K and {pressure:g} bar.")


def _phase(temperature: float, pressure: float) -> str:
    """On the saturation line itself both phases are present; it is called
    liquid."""
    if temperature >= CRITICAL_TEMPERATURE:
        return "supercritical" if pressure >= CRITICAL_PRESSURE else "gas"
    return "liquid" if pressure >= co2_saturation_pressure(temperature) else "gas"


def _cubic_roots(b: float, c: float, d: float) -> list[float]:
    """Real roots of z**3 + b z**2 + c z + d, ascending."""
    p = c - b * b / 3.0
    q = 2.0 * b**3 / 27.0 - b * c / 3.0 + d
    disc = q * q / 4.0 + p**3 / 27.0
    if disc > 0:
        # Take the cube root that does not cancel, and the other from u v = -p/3.
        u = math.copysign((abs(q) / 2.0 + math.sqrt(disc)) ** (1.0 / 3.0), -q)
        return [u - p / (3.0 * u) - b / 3.0]
    if p == 0:
        return [-b / 3.0]
    r = 2.0 * math.sqrt(-p / 3.0)
    angle = math.acos(max(-1.0, min(1.0, 3.0 * q / (p * r)))) / 3.0
    return sorted(r * math.cos(angle - 2.0 * math.pi * k / 3.0) - b / 3.0 for k in range(3))


def _peng_robinson(temperature: float, pressure: float, phase: str) -> tuple[float, float]:
    """Compressibility factor and fugacity coefficient.

    Below the critical temperature the cubic can have three roots; the
    largest is the gas and the smallest the liquid, and `phase` picks.
    """
    kappa = 0.37464 + 1.54226 * ACENTRIC_FACTOR - 0.26992 * ACENTRIC_FACTOR**2
    alpha = (1.0 + kappa * (1.0 - math.sqrt(temperature / CRITICAL_TEMPERATURE))) ** 2
    tr, pr = temperature / CRITICAL_TEMPERATURE, pressure / CRITICAL_PRESSURE
    a = 0.45724 * alpha * pr / tr**2
    b = 0.07780 * pr / tr
    roots = _cubic_roots(b - 1.0, a - 3.0 * b * b - 2.0 * b, -(a * b - b * b - b**3))
    physical = [z for z in roots if z > b]
    z = max(physical) if phase == "gas" else min(physical)
    root2 = math.sqrt(2.0)
    log_phi = (
        z
        - 1.0
        - math.log(z - b)
        - a / (2.0 * root2 * b) * math.log((z + (1.0 + root2) * b) / (z + (1.0 - root2) * b))
    )
    return z, math.exp(log_phi)


def co2_state(temperature: float, pressure: float) -> CO2State:
    """Pure CO2 at a temperature in K and a pressure in bar.

    Refuses a solid, and anything outside the range the errors were measured
    over, rather than extrapolating.
    """
    _check(temperature, pressure)
    phase = _phase(temperature, pressure)
    z, phi = _peng_robinson(temperature, pressure, phase)
    concentration = pressure * 1e5 / (z * GAS_CONSTANT * temperature)  # mol/m3

    warnings: list[str] = []
    tr, pr = temperature / CRITICAL_TEMPERATURE, pressure / CRITICAL_PRESSURE
    if (
        NEAR_CRITICAL_T[0] <= tr <= NEAR_CRITICAL_T[1]
        and NEAR_CRITICAL_P[0] <= pr <= NEAR_CRITICAL_P[1]
    ):
        warnings.append(
            "Close to the critical point, where the density changes steeply "
            "with pressure and Peng-Robinson is at its worst: off by up to "
            "about 16% here, against about 10% elsewhere."
        )
    return CO2State(
        temperature_k=temperature,
        pressure_bar=pressure,
        phase=phase,
        density=concentration * MOLAR_MASS,
        concentration=concentration / 1000.0,
        compressibility=z,
        fugacity_coefficient=phi,
        fugacity_bar=phi * pressure,
        warnings=warnings,
        limitations=list(LIMITATIONS),
    )
