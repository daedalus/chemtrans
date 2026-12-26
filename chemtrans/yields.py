"""Yields, and pressure applied rather than merely recorded.

`Conditions` could record 200 bar and then said so in a warning: the
constant stayed the standard-state one, because an ideal-gas yield at that
pressure would be confidently wrong. That warning was right about fugacity
and wrong to stop there, because the pressure dependence of a gas-phase
equilibrium is not a correction -- it is exact for ideal gases and follows
from the stoichiometry alone.

    Kp = Kx * P**dn        so        Kx = Kp * P**-dn

Kp depends on temperature only. When a reaction changes the number of
moles of gas, raising the pressure moves the mole-fraction equilibrium,
and by how much is arithmetic. Ammonia synthesis goes from four moles of
gas to two, so `dn = -2` and `Kx` rises with the square of the pressure:
0.4% ammonia at one bar and 723 K, 36% at two hundred. Those figures
reproduce the published equilibrium curves, which is the check that
mattered before shipping this.

**Three different numbers are called "yield" and only one is predicted
here.** The theoretical yield is stoichiometry and a limiting reagent:
arithmetic, exact. The equilibrium yield is thermodynamics: exact for
ideal gases and progressively less so above about ten bar. The reported
yield is somebody's experiment, and nothing in this package infers one --
`ReportedYield` requires a source, because a yield without provenance is a
rumour.

The three are related by an inequality worth checking. A closed system
cannot beat its own equilibrium, so a reported yield above the equilibrium
yield at its stated conditions means something is off -- or that product
was removed as it formed, which is exactly what an ammonia plant does.
`check_reported` flags the discrepancy and names both explanations rather
than picking one.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from .thermo import STANDARD_TEMPERATURE, reaction_thermodynamics

#: Above this, fugacity corrections stop being negligible. They are not
#: applied anywhere here; the number is flagged instead.
IDEAL_GAS_LIMIT_BAR = 10.0

#: Bisection tolerance on the extent of reaction.
_TOLERANCE = 1e-12


class NoPressureDependence(ValueError):
    """Raised when a reaction's equilibrium cannot depend on pressure."""


def _parts(species) -> list[tuple[str, float]]:
    out = []
    for entry in species:
        smiles, coefficient = entry[0], float(entry[1])
        if coefficient <= 0:
            raise ValueError(
                f"Coefficient for {smiles!r} must be positive; which side a "
                f"species is on determines its sign.")
        out.append((smiles, coefficient))
    return out


@dataclass(frozen=True)
class EquilibriumComposition:
    """A gas-phase equilibrium solved at a temperature and a pressure."""
    temperature_k: float
    pressure_bar: float
    delta_n: float
    kp: float
    kx: float
    extent: float
    mole_fractions: dict[str, float]
    limiting_extent: float
    warnings: list[str] = field(default_factory=list)
    limitations: list[str] = field(default_factory=list)

    @property
    def conversion(self) -> float:
        """Fraction of the way to complete consumption of the limiter."""
        return self.extent / self.limiting_extent if self.limiting_extent else 0.0

    def to_dict(self) -> dict:
        return {"temperature_k": self.temperature_k,
                "pressure_bar": self.pressure_bar, "delta_n": self.delta_n,
                "kp": self.kp, "kx": self.kx, "extent": self.extent,
                "mole_fractions": dict(self.mole_fractions),
                "conversion": self.conversion,
                "warnings": self.warnings, "limitations": self.limitations}


def equilibrium_composition(
        reactants, products, temperature: float = STANDARD_TEMPERATURE,
        pressure_bar: float = 1.0,
        feed: dict[str, float] | None = None) -> EquilibriumComposition:
    """Solve a gas-phase equilibrium at a temperature and pressure.

    `feed` gives starting moles per species and defaults to the
    stoichiometric ratio of the reactants with no product present. Every
    species is taken to be an ideal gas; a condensed phase would need an
    activity this cannot supply.

    The extent is found by bisection on mole fractions, which is monotone
    in the extent, so the root is unique and no initial guess is needed.
    """
    if pressure_bar <= 0:
        raise ValueError("pressure_bar must be positive")

    left = _parts(reactants)
    right = _parts(products)
    delta_n = sum(c for _, c in right) - sum(c for _, c in left)

    report = reaction_thermodynamics(reactants, products, temperature)
    kp = report.equilibrium_constant
    kx = kp * pressure_bar ** (-delta_n)

    amounts = dict(feed) if feed else {s: c for s, c in left}
    for smiles, _ in left:
        if amounts.get(smiles, 0.0) <= 0:
            raise ValueError(
                f"Feed contains no {smiles!r}, so the reaction cannot "
                f"proceed. Give every reactant a positive amount.")
    for smiles, _ in right:
        amounts.setdefault(smiles, 0.0)

    limiting_extent = min(amounts[s] / c for s, c in left)

    def fractions(extent: float) -> dict[str, float]:
        moles = dict(amounts)
        for smiles, c in left:
            moles[smiles] -= c * extent
        for smiles, c in right:
            moles[smiles] += c * extent
        total = sum(moles.values())
        return {s: max(n, 0.0) / total for s, n in moles.items()}

    def quotient(extent: float) -> float:
        y = fractions(extent)
        numerator = denominator = 1.0
        for smiles, c in right:
            numerator *= y[smiles] ** c
        for smiles, c in left:
            denominator *= y[smiles] ** c
        return float("inf") if denominator == 0 else numerator / denominator

    low, high = _TOLERANCE * limiting_extent, limiting_extent * (1 - 1e-12)
    for _ in range(300):
        middle = (low + high) / 2
        if quotient(middle) < kx:
            low = middle
        else:
            high = middle
    extent = (low + high) / 2

    warnings = list(report.warnings)
    if delta_n == 0:
        warnings.append(
            "This reaction leaves the number of moles of gas unchanged, so "
            "its equilibrium does not depend on pressure at all. The "
            "composition below is the same at any pressure.")
    if pressure_bar > IDEAL_GAS_LIMIT_BAR:
        warnings.append(
            f"{pressure_bar:g} bar is above {IDEAL_GAS_LIMIT_BAR:g} bar, "
            f"where fugacity corrections stop being negligible. None are "
            f"applied: this is an ideal-gas equilibrium, and the real one "
            f"differs by an amount this package cannot quantify.")

    return EquilibriumComposition(
        temperature_k=temperature, pressure_bar=pressure_bar,
        delta_n=delta_n, kp=kp, kx=kx, extent=extent,
        mole_fractions=fractions(extent), limiting_extent=limiting_extent,
        warnings=warnings,
        limitations=[
            "Every species is treated as an ideal gas. A condensed phase "
            "would need an activity this cannot supply.",
            "A single equilibrium, not a process. Removing product as it "
            "forms, or recycling unreacted feed, takes a real plant past "
            "the single-pass figure here.",
            "No kinetics: this says where the equilibrium sits, never how "
            "long it takes to get there or whether it does.",
        ],
    )


def pressure_effect(reactants, products,
                    temperature: float = STANDARD_TEMPERATURE,
                    pressures: tuple[float, ...] = (1.0, 10.0, 100.0, 200.0),
                    feed: dict[str, float] | None = None) -> dict:
    """The equilibrium at several pressures, for comparison.

    Refuses when the reaction changes no moles of gas, rather than
    returning a table of identical rows that would imply pressure had been
    considered and found unimportant for some subtler reason.
    """
    left, right = _parts(reactants), _parts(products)
    if sum(c for _, c in right) == sum(c for _, c in left):
        raise NoPressureDependence(
            "This reaction leaves the number of moles of gas unchanged, so "
            "pressure cannot shift its equilibrium. There is nothing to "
            "tabulate.")
    return {p: equilibrium_composition(reactants, products, temperature, p,
                                       feed)
            for p in pressures}


# ==========================================================================
# Yields
# ==========================================================================

@dataclass(frozen=True)
class LimitingReagent:
    species: str
    available: float
    required_per_extent: float
    maximum_extent: float

    def to_dict(self) -> dict:
        return {"species": self.species, "available": self.available,
                "required_per_extent": self.required_per_extent,
                "maximum_extent": self.maximum_extent}


def limiting_reagent(reactants, feed: dict[str, float]) -> LimitingReagent:
    """Which reactant runs out first, and at what extent.

    Pure arithmetic on stoichiometry. Ties are broken by name so the answer
    is reproducible, and a tie means either species is equally correct.
    """
    left = _parts(reactants)
    missing = [s for s, _ in left if feed.get(s, 0.0) <= 0]
    if missing:
        raise ValueError(f"Feed contains none of: {sorted(missing)}")
    species, coefficient = min(
        left, key=lambda item: (feed[item[0]] / item[1], item[0]))
    return LimitingReagent(species=species, available=feed[species],
                           required_per_extent=coefficient,
                           maximum_extent=feed[species] / coefficient)


def theoretical_yield(reactants, products,
                      feed: dict[str, float]) -> dict[str, float]:
    """Moles of each product if the limiting reagent were fully consumed.

    The ceiling stoichiometry allows, which no equilibrium reaches and no
    experiment beats.
    """
    extent = limiting_reagent(reactants, feed).maximum_extent
    return {s: c * extent for s, c in _parts(products)}


def percent_yield(actual: float, theoretical: float) -> float:
    """Actual over theoretical, as a percentage.

    Both numbers are measured or computed elsewhere; this is division. A
    result above 100 means the product is impure, the theoretical figure
    used the wrong limiting reagent, or the measurement is wrong -- never
    that the reaction overperformed.
    """
    if theoretical <= 0:
        raise ValueError("theoretical must be positive")
    if actual < 0:
        raise ValueError("actual must not be negative")
    return 100.0 * actual / theoretical


def equilibrium_yield(reactants, products, product: str,
                      temperature: float = STANDARD_TEMPERATURE,
                      pressure_bar: float = 1.0,
                      feed: dict[str, float] | None = None) -> float:
    """Percentage of the theoretical yield that equilibrium allows."""
    composition = equilibrium_composition(reactants, products, temperature,
                                          pressure_bar, feed)
    coefficient = dict(_parts(products))[product]
    at_equilibrium = coefficient * composition.extent
    ceiling = coefficient * composition.limiting_extent
    return 100.0 * at_equilibrium / ceiling if ceiling else 0.0


@dataclass(frozen=True)
class ReportedYield:
    """A yield somebody measured.

    `source` is required. Nothing in this package infers a yield, and an
    unattributed percentage is a rumour rather than data -- so the type
    will not hold one.
    """
    percent: float
    source: str
    temperature_k: float | None = None
    pressure_bar: float | None = None
    scale: str = ""
    notes: str = ""

    def __post_init__(self) -> None:
        if not self.source.strip():
            raise ValueError(
                "A reported yield needs a source. Nothing here predicts "
                "yields, so an unattributed percentage cannot be stored.")
        if not 0.0 <= self.percent <= 100.0:
            raise ValueError(
                f"percent must be between 0 and 100; got {self.percent}. A "
                f"figure above 100 means an impure product or the wrong "
                f"limiting reagent, not an overperforming reaction.")

    def to_dict(self) -> dict:
        return {"percent": self.percent, "source": self.source,
                "temperature_k": self.temperature_k,
                "pressure_bar": self.pressure_bar, "scale": self.scale,
                "notes": self.notes}


def check_reported(reported: ReportedYield, reactants, products,
                   product: str,
                   feed: dict[str, float] | None = None) -> dict:
    """Compare a reported yield with what equilibrium allows.

    A closed system cannot beat its own equilibrium, so a reported figure
    above the equilibrium yield at its stated conditions means either that
    the data or the conditions are wrong, or that product was removed as it
    formed. The second is what an ammonia plant does, so the discrepancy is
    flagged with both explanations and not resolved: this cannot tell them
    apart.
    """
    if reported.temperature_k is None:
        return {"checked": False,
                "reason": "The reported yield states no temperature, so "
                          "there is no equilibrium to compare it with. "
                          "Unstated is unknown, not ambient."}
    allowed = equilibrium_yield(
        reactants, products, product, reported.temperature_k,
        reported.pressure_bar if reported.pressure_bar else 1.0, feed)
    exceeds = reported.percent > allowed
    return {
        "checked": True, "reported_percent": reported.percent,
        "equilibrium_percent": allowed, "exceeds_equilibrium": exceeds,
        "notes": ([
            f"The reported {reported.percent:g}% is above the "
            f"{allowed:.1f}% a single closed equilibrium allows at these "
            f"conditions. Either the figure or the stated conditions are "
            f"wrong, or product was removed as it formed and the feed "
            f"recycled, which is standard practice and is not modelled "
            f"here. This cannot tell those apart."] if exceeds else []),
    }
