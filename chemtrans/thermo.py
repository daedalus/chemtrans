"""Thermodynamics and kinetics: whether a reaction goes, and how fast.

Everything else in this package works from structure. This module does
not, and cannot. There is no way to get a standard enthalpy of formation
out of a molecular graph: it is measured, not derived, and the quantum
chemistry that estimates it is far outside what a SMARTS engine does. So
this module is a **table of measured values plus the textbook equations
that combine them**, and it refuses to answer for a species the table does
not cover rather than inventing a number.

That refusal is the whole design. A plausible-looking equilibrium constant
for a molecule nobody has measured would be the most damaging output this
package could produce -- worse than the fabricated stereochemistry that was
fixed earlier, because a number carries more authority than a structure.

What the table does support is most of the industrial chemistry already in
this repository, and it reproduces the textbook answers:

    Haber-Bosch     dG(298) = -32.7 kJ/mol,  K = 5.4e5
    contact process dG(298) = -141.7 kJ/mol
    electrolysis    237.1 kJ per mol H2, or 1.229 V to apply

That last one is worth noting as a check on the arithmetic: the cell
voltage falls out of the formation data and matches the measured 1.229 V
to four figures, which it would not do if the table or the equations were
wrong.

Units throughout: enthalpy and free energy in kJ/mol, entropy in J/mol/K,
temperature in K, activation energy in kJ/mol.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from .chemistry import parse_molecule, require_rdkit
from .models import Kinetics, ThermodynamicsReport

#: Gas constant, J/(mol K).
GAS_CONSTANT = 8.314462618
#: Faraday constant, C/mol. Used only to express a free energy as a cell
#: potential; nothing here models an electrochemical cell.
FARADAY = 96485.332
#: Thermochemical standard temperature, K.
STANDARD_TEMPERATURE = 298.15
#: Beyond this distance from 298.15 K the tabulated values are being
#: extrapolated hard enough to warn about.
EXTRAPOLATION_WARNING_K = 100.0


@dataclass(frozen=True)
class ThermoData:
    """Measured standard-state data for one species in one phase."""
    name: str
    phase: str
    formation_enthalpy: float      # kJ/mol at 298.15 K
    entropy: float                 # J/mol/K at 298.15 K


# (SMILES, phase, name, dHf kJ/mol, S J/mol/K). Standard-state values at
# 298.15 K from the usual thermochemical tables. Phase matters: liquid and
# gaseous water differ by the enthalpy of vaporization, and using the wrong
# one silently shifts every answer.
_RAW_THERMOCHEMISTRY: list[tuple[str, str, str, float, float]] = [
    ("N#N",             "g", "nitrogen",         0.0,   191.6),
    ("[H][H]",          "g", "hydrogen",         0.0,   130.7),
    ("O=O",             "g", "oxygen",           0.0,   205.2),
    ("N",               "g", "ammonia",        -45.9,   192.8),
    ("O",               "g", "water",         -241.8,   188.8),
    ("O",               "l", "water",         -285.8,    70.0),
    ("[N]=O",           "g", "nitric oxide",    91.3,   210.8),
    ("O=[N+][O-]",      "g", "nitrogen dioxide", 33.2,  240.1),
    ("O[N+](=O)[O-]",   "l", "nitric acid",   -174.1,   155.6),
    ("[C-]#[O+]",       "g", "carbon monoxide", -110.5, 197.7),
    ("O=C=O",           "g", "carbon dioxide", -393.5,  213.8),
    ("C",               "g", "methane",        -74.6,   186.3),
    ("O=S=O",           "g", "sulfur dioxide", -296.8,  248.2),
    ("O=S(=O)=O",       "g", "sulfur trioxide", -395.7, 256.8),
    ("S",               "g", "hydrogen sulfide", -20.6, 205.8),
    ("CO",              "l", "methanol",      -239.2,   126.8),
    ("CCO",             "l", "ethanol",       -277.6,   160.7),
    # Solids carry the formula units the metallurgy templates use. "[C]" as
    # a solid is graphite, not a gaseous carbon atom.
    ("[C]",             "s", "graphite",         0.0,     5.7),
    ("[Fe]",            "s", "iron",             0.0,    27.3),
    ("[Al]",            "s", "aluminium",        0.0,    28.3),
    ("O=[Fe]O[Fe]=O",   "s", "hematite",      -824.2,    87.4),
    ("O=[Al]O[Al]=O",   "s", "corundum",     -1675.7,    50.9),
]


def _canonical(smiles: str) -> str:
    return parse_molecule(smiles).canonical_smiles


def _build_table() -> dict[tuple[str, str], ThermoData]:
    require_rdkit()
    table: dict[tuple[str, str], ThermoData] = {}
    for smiles, phase, name, enthalpy, entropy in _RAW_THERMOCHEMISTRY:
        table[(_canonical(smiles), phase)] = ThermoData(
            name=name, phase=phase,
            formation_enthalpy=enthalpy, entropy=entropy)
    return table


_TABLE: dict[tuple[str, str], ThermoData] | None = None


def thermochemistry() -> dict[tuple[str, str], ThermoData]:
    """The data table, keyed by (canonical SMILES, phase).

    Built on first use so that importing this module does not require
    RDKit; keys are canonicalized rather than written by hand, since a
    mistyped key would silently mean "species not covered".
    """
    global _TABLE
    if _TABLE is None:
        _TABLE = _build_table()
    return _TABLE


class ThermoDataUnknown(KeyError):
    """Raised for a species the table does not cover.

    Not a default, and deliberately so. An invented formation enthalpy
    would produce a confident equilibrium constant for a reaction nobody
    has measured, which is the most misleading thing this package could
    say.
    """


def thermo_data(smiles: str, phase: str = "g") -> ThermoData:
    table = thermochemistry()
    key = (_canonical(smiles), phase)
    if key in table:
        return table[key]

    available = sorted({p for (s, p) in table if s == key[0]})
    if available:
        raise ThermoDataUnknown(
            f"{smiles!r} is tabulated, but not as a {phase!r}; "
            f"available phases: {available}."
        )
    raise ThermoDataUnknown(
        f"No thermochemical data for {smiles!r}. Formation enthalpies are "
        f"measured, not derived from structure, so this cannot be "
        f"estimated; add it to chemtrans.thermo._RAW_THERMOCHEMISTRY with "
        f"a source if you have a value."
    )


Species = tuple[str, float] | tuple[str, float, str]


def _split(species: Species) -> tuple[str, float, str]:
    if len(species) == 3:
        smiles, coefficient, phase = species
    else:
        (smiles, coefficient), phase = species, "g"
    if coefficient <= 0:
        raise ValueError(
            f"Stoichiometric coefficient for {smiles!r} must be positive; "
            f"write the reaction with the species on the correct side."
        )
    return smiles, float(coefficient), phase


def reaction_thermodynamics(
        reactants: list[Species], products: list[Species],
        temperature: float = STANDARD_TEMPERATURE) -> ThermodynamicsReport:
    """Standard enthalpy, entropy, free energy and equilibrium constant.

    Each species is `(smiles, coefficient)` or `(smiles, coefficient,
    phase)`, phase defaulting to gas. Coefficients are positive on both
    sides; which side a species is on determines its sign.

    dH and dS are taken as temperature-independent, which is the standard
    first approximation and the reason a far extrapolation is flagged in
    `warnings`. It is good to a few percent over a hundred degrees or so
    and progressively worse beyond that: at flame temperatures expect the
    right order of magnitude and not much more.
    """
    if temperature <= 0:
        raise ValueError("Temperature must be above absolute zero.")

    delta_h = 0.0
    delta_s = 0.0
    gas_change = 0.0
    for side, sign in ((reactants, -1.0), (products, 1.0)):
        for species in side:
            smiles, coefficient, phase = _split(species)
            data = thermo_data(smiles, phase)
            delta_h += sign * coefficient * data.formation_enthalpy
            delta_s += sign * coefficient * data.entropy
            if phase == "g":
                gas_change += sign * coefficient

    delta_g = delta_h - temperature * delta_s / 1000.0
    exponent = -delta_g * 1000.0 / (GAS_CONSTANT * temperature)
    # exp overflows long before the chemistry stops being meaningful.
    equilibrium = math.inf if exponent > 700 else (
        0.0 if exponent < -700 else math.exp(exponent))

    warnings: list[str] = []
    drift = abs(temperature - STANDARD_TEMPERATURE)
    if drift > EXTRAPOLATION_WARNING_K:
        warnings.append(
            f"Enthalpy and entropy are tabulated at "
            f"{STANDARD_TEMPERATURE:.2f} K and treated here as "
            f"temperature-independent, but this is {temperature:.0f} K, "
            f"{drift:.0f} K away. Treat the constant as indicative of "
            f"magnitude, not as a measured value."
        )
    if math.isinf(equilibrium) or equilibrium == 0.0:
        warnings.append(
            "The equilibrium constant is beyond floating-point range; the "
            "reaction is effectively complete in one direction."
        )

    return ThermodynamicsReport(
        temperature=temperature,
        delta_h=round(delta_h, 3),
        delta_s=round(delta_s, 3),
        delta_g=round(delta_g, 3),
        equilibrium_constant=equilibrium,
        spontaneous=delta_g < 0,
        gas_mole_change=gas_change,
        warnings=warnings,
        limitations=[
            "These are tabulated measurements combined with textbook "
            "equations, not a prediction from structure; a species outside "
            "the table raises rather than being estimated.",
            "Standard states only: unit activity, ideal gases at 1 bar. "
            "No activity or fugacity corrections, so a high-pressure "
            "number would be precise and wrong.",
            "A favourable equilibrium constant says nothing about rate. "
            "See arrhenius_rate, and the quench in "
            "tests/test_thermodynamics.py.",
        ],
    )


def cell_potential(report: ThermodynamicsReport, electrons: int) -> float:
    """Express a free energy change as a cell potential, in volts.

    Only a restatement of dG by E = -dG/nF -- nothing here models an
    electrochemical cell -- but it is the form the answer is usually
    quoted in, and a useful check on the table.

    The sign follows the usual convention, so a non-spontaneous reaction
    gives a negative potential: splitting water returns -1.229 V, whose
    magnitude is the voltage that must be applied.
    """
    if electrons < 1:
        raise ValueError("A redox reaction transfers at least one electron.")
    return -report.delta_g * 1000.0 / (electrons * FARADAY)


def le_chatelier(reactants: list[Species], products: list[Species],
                 temperature: float = STANDARD_TEMPERATURE) -> dict:
    """Which way heating or compressing pushes the equilibrium.

    Qualitative on purpose. The direction follows rigorously from the sign
    of dH and the change in moles of gas; the *extent* of the shift would
    need activity and fugacity corrections that standard-state data cannot
    provide, and an ideal-gas yield at the 200 bar of an ammonia plant
    would be confidently wrong.
    """
    report = reaction_thermodynamics(reactants, products, temperature)
    if report.delta_h < 0:
        heating = "left"
        heating_why = "the forward reaction is exothermic"
    elif report.delta_h > 0:
        heating = "right"
        heating_why = "the forward reaction is endothermic"
    else:
        heating = "neither"
        heating_why = "the reaction is thermally neutral"

    if report.gas_mole_change < 0:
        pressure = "right"
        pressure_why = (f"the forward reaction consumes "
                        f"{-report.gas_mole_change:g} mol of gas")
    elif report.gas_mole_change > 0:
        pressure = "left"
        pressure_why = (f"the forward reaction produces "
                        f"{report.gas_mole_change:g} mol of gas")
    else:
        pressure = "neither"
        pressure_why = "the reaction does not change the moles of gas"

    return {
        "heating_shifts": heating,
        "heating_because": heating_why,
        "compression_shifts": pressure,
        "compression_because": pressure_why,
        "delta_h": report.delta_h,
        "gas_mole_change": report.gas_mole_change,
        "limitations": [
            "Direction only. The size of the shift needs activity and "
            "fugacity corrections this data cannot supply.",
            "Says nothing about rate, which is usually what decides the "
            "operating conditions in practice.",
        ],
    }


def arrhenius_rate(kinetics: Kinetics, temperature: float) -> float:
    """Rate constant from the Arrhenius equation, in the units of `A`.

    Like the thermochemistry, the parameters are measured rather than
    derived: `Kinetics` carries values the caller supplies, and nothing
    here estimates an activation energy from a structure.
    """
    if temperature <= 0:
        raise ValueError("Temperature must be above absolute zero.")
    return kinetics.a_factor * math.exp(
        -kinetics.activation_energy * 1000.0
        / (GAS_CONSTANT * temperature))


def half_life_first_order(rate_constant: float) -> float:
    """Half-life of a first-order process, in the time unit of `k`."""
    if rate_constant <= 0:
        raise ValueError("A first-order rate constant must be positive.")
    return math.log(2.0) / rate_constant
