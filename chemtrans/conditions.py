"""Reaction conditions, typed and in stated units.

`ReactionTemplate.conditions` was a free-form dict and became a junk
drawer. Across the repository it held `temperature_C` as the string
"400-500" and also as "450", `pressure_atm` as both the integer 200 and
the string "200", alongside EC numbers, denticity, stability constants and
the bare phrase "required, not represented". Nothing could read any of it,
and in particular nothing could hand a declared temperature to
`reaction_thermodynamics`, which wants kelvin.

The fix is boring on purpose: fields whose names carry their units, so
`temperature_k` and `pressure_bar` cannot be misread, with a range written
as a pair rather than hidden in a string.

What makes conditions worth typing is that they then do work. `outlook`
evaluates a reaction at the temperature its conditions declare and
compares that with standard state, which turns out to say something sharp
about industrial processes: ammonia synthesis at its working temperature
has a *positive* free-energy change and an equilibrium constant around
1e-4, far worse than at room temperature. That is not an error in the
data. It is the trade the process makes -- room temperature is
thermodynamically fine and kinetically hopeless -- and conditions are
where that trade becomes visible.

**Absent means unknown, never ambient.** A template that does not state a
temperature is not thereby a room-temperature template, and `outlook`
refuses rather than filling in 298.15 K. Guessing here would manufacture
exactly the false precision the rest of the package avoids.

**Recording conditions does not predict that a reaction works.** These are
curated numbers from somebody's experiment. Nothing here infers them, and
writing "toluene, 110 C, 12 h" on a template is a citation, not evidence.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from .thermo import STANDARD_TEMPERATURE, reaction_thermodynamics

#: 1 atm in bar, for converting the pressures recorded in older entries.
ATM_IN_BAR = 1.01325

#: Absolute zero in degrees Celsius, for the same reason.
KELVIN_OFFSET = 273.15

#: pH outside this range is physically real -- concentrated acid goes
#: below zero -- but far enough outside that it is worth remarking on.
ORDINARY_PH = (0.0, 14.0)

#: Legacy keys `from_legacy` understands. Everything else is handed back
#: rather than guessed at or dropped.
LEGACY_KEYS = ("temperature_C", "temperature_K", "temperature_k",
               "pressure_atm", "pressure_bar", "solvent", "pH", "ph",
               "time_h", "atmosphere", "catalyst")

Range = float | tuple[float, float]


class ConditionsIncomplete(ValueError):
    """Raised when a calculation needs a condition that was not stated."""


def _span(value: Range | None) -> tuple[float, float] | None:
    if value is None:
        return None
    if isinstance(value, tuple):
        return value
    return (value, value)


def _midpoint(value: Range | None) -> float | None:
    bounds = _span(value)
    return None if bounds is None else (bounds[0] + bounds[1]) / 2.0


@dataclass(frozen=True)
class Conditions:
    """Conditions as stated, with units in the field names.

    Every field is optional and absence means unknown. A range is a
    `(low, high)` pair in the same unit as the single value.
    """
    temperature_k: Range | None = None
    pressure_bar: Range | None = None
    solvent: str | None = None
    ph: float | None = None
    atmosphere: str | None = None
    time_h: float | None = None
    catalyst: str | None = None
    notes: str = ""
    unconverted: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        for name in ("temperature_k", "pressure_bar"):
            bounds = _span(getattr(self, name))
            if bounds is None:
                continue
            low, high = bounds
            if low <= 0:
                raise ValueError(
                    f"{name} must be above zero; got {low}. Temperature is "
                    f"absolute (kelvin), not Celsius.")
            if low > high:
                raise ValueError(f"{name} range is inverted: {bounds}")
        if self.time_h is not None and self.time_h <= 0:
            raise ValueError("time_h must be positive")

    @property
    def temperature_span(self) -> tuple[float, float] | None:
        return _span(self.temperature_k)

    @property
    def pressure_span(self) -> tuple[float, float] | None:
        return _span(self.pressure_bar)

    @property
    def stated(self) -> tuple[str, ...]:
        """Which conditions were actually given."""
        return tuple(n for n in ("temperature_k", "pressure_bar", "solvent",
                                 "ph", "atmosphere", "time_h", "catalyst")
                     if getattr(self, n) is not None)

    @property
    def warnings(self) -> list[str]:
        out: list[str] = []
        if self.ph is not None and not (
                ORDINARY_PH[0] <= self.ph <= ORDINARY_PH[1]):
            out.append(
                f"pH {self.ph} is outside {ORDINARY_PH[0]}-{ORDINARY_PH[1]}. "
                f"That is physically real in concentrated acid or base, so "
                f"it is reported rather than rejected.")
        if self.unconverted:
            out.append(
                f"Not interpreted as conditions, and kept as given: "
                f"{sorted(self.unconverted)}.")
        return out

    def describe(self) -> str:
        """One line, in stated units, saying only what is known."""
        parts: list[str] = []
        span = self.temperature_span
        if span:
            parts.append(f"{span[0]:g} K" if span[0] == span[1]
                         else f"{span[0]:g}-{span[1]:g} K")
        span = self.pressure_span
        if span:
            parts.append(f"{span[0]:g} bar" if span[0] == span[1]
                         else f"{span[0]:g}-{span[1]:g} bar")
        for value in (self.solvent, self.atmosphere, self.catalyst):
            if value:
                parts.append(value)
        if self.ph is not None:
            parts.append(f"pH {self.ph:g}")
        if self.time_h is not None:
            parts.append(f"{self.time_h:g} h")
        return ", ".join(parts) if parts else "conditions not stated"

    def to_dict(self) -> dict:
        return {"temperature_k": self.temperature_k,
                "pressure_bar": self.pressure_bar, "solvent": self.solvent,
                "ph": self.ph, "atmosphere": self.atmosphere,
                "time_h": self.time_h, "catalyst": self.catalyst,
                "notes": self.notes, "stated": list(self.stated),
                "unconverted": dict(self.unconverted),
                "description": self.describe()}


def _number_or_range(raw) -> Range:
    """Read `450`, `"450"` or `"400-500"`, and nothing cleverer."""
    if isinstance(raw, (int, float)):
        return float(raw)
    text = str(raw).strip()
    if "-" in text[1:]:                       # not a leading minus sign
        low, _, high = text[1:].partition("-")
        return (float(text[0] + low), float(high))
    return float(text)


def from_legacy(raw: dict) -> Conditions:
    """Convert an old free-form conditions dict.

    Only the keys in `LEGACY_KEYS` are read. Anything else -- EC numbers,
    stability constants, prose -- is kept verbatim in `unconverted` rather
    than guessed at or quietly dropped, because a key this function does
    not recognise is more likely to be real information than noise.

    `medium` is deliberately not read as `solvent`: "aqueous" does mean
    water, but making that leap for one key invites it for the rest.
    """
    known: dict = {}
    leftover = {k: v for k, v in raw.items() if k not in LEGACY_KEYS}

    if "temperature_K" in raw or "temperature_k" in raw:
        known["temperature_k"] = _number_or_range(
            raw.get("temperature_K", raw.get("temperature_k")))
    elif "temperature_C" in raw:
        celsius = _number_or_range(raw["temperature_C"])
        known["temperature_k"] = (
            (celsius[0] + KELVIN_OFFSET, celsius[1] + KELVIN_OFFSET)
            if isinstance(celsius, tuple) else celsius + KELVIN_OFFSET)

    if "pressure_bar" in raw:
        known["pressure_bar"] = _number_or_range(raw["pressure_bar"])
    elif "pressure_atm" in raw:
        atm = _number_or_range(raw["pressure_atm"])
        known["pressure_bar"] = ((atm[0] * ATM_IN_BAR, atm[1] * ATM_IN_BAR)
                                 if isinstance(atm, tuple) else atm * ATM_IN_BAR)

    for key, target in (("solvent", "solvent"), ("pH", "ph"), ("ph", "ph"),
                        ("atmosphere", "atmosphere"),
                        ("catalyst", "catalyst")):
        if key in raw and target not in known:
            known[target] = (float(raw[key]) if target == "ph"
                             else str(raw[key]))
    if "time_h" in raw:
        known["time_h"] = float(raw["time_h"])

    return Conditions(unconverted=leftover, **known)


@dataclass
class ConditionsOutlook:
    """A reaction evaluated at the temperature its conditions declare."""
    temperature_k: float
    delta_g: float
    equilibrium_constant: float
    standard_delta_g: float
    standard_equilibrium_constant: float
    warnings: list[str] = field(default_factory=list)
    limitations: list[str] = field(default_factory=list)

    @property
    def favoured(self) -> bool:
        return self.delta_g < 0

    @property
    def worse_than_standard(self) -> bool:
        """Whether the declared conditions hurt the equilibrium."""
        return self.delta_g > self.standard_delta_g

    def to_dict(self) -> dict:
        return {"temperature_k": self.temperature_k, "delta_g": self.delta_g,
                "equilibrium_constant": self.equilibrium_constant,
                "standard_delta_g": self.standard_delta_g,
                "standard_equilibrium_constant":
                    self.standard_equilibrium_constant,
                "favoured": self.favoured,
                "worse_than_standard": self.worse_than_standard,
                "warnings": self.warnings, "limitations": self.limitations}


def outlook(reactants, products, conditions: Conditions) -> ConditionsOutlook:
    """Evaluate a reaction at its declared temperature.

    Refuses when no temperature was stated. Defaulting to 298.15 K would
    report a number for conditions nobody specified, which is worse than
    reporting nothing.

    A range is evaluated at its midpoint, and the range is kept in the
    warnings so the single number is not mistaken for the whole story.
    """
    if conditions.temperature_k is None:
        raise ConditionsIncomplete(
            "No temperature stated, so there is nothing to evaluate at. "
            "Absent conditions mean unknown, not ambient.")

    temperature = _midpoint(conditions.temperature_k)
    here = reaction_thermodynamics(reactants, products, temperature)
    standard = reaction_thermodynamics(reactants, products,
                                       STANDARD_TEMPERATURE)

    warnings = list(here.warnings)
    span = conditions.temperature_span
    if span[0] != span[1]:
        warnings.append(
            f"Evaluated at the midpoint {temperature:.2f} K of the stated "
            f"{span[0]:g}-{span[1]:g} K.")
    if here.delta_g > standard.delta_g:
        warnings.append(
            f"The stated temperature makes the equilibrium worse, not "
            f"better: dG rises from {standard.delta_g:.1f} to "
            f"{here.delta_g:.1f} kJ/mol. For an exothermic process that is "
            f"expected and is the usual trade -- the lower temperature is "
            f"kinetically out of reach, so rate is the binding constraint "
            f"and yield is recovered by pressure or by recycling.")
    if conditions.pressure_span and conditions.pressure_span[0] > 2.0:
        warnings.append(
            f"Elevated pressure is recorded and not applied here: dG and "
            f"the constant above are standard-state. For a gas-phase "
            f"reaction that changes the number of moles of gas, pass these "
            f"conditions to yields.equilibrium_composition, which applies "
            f"{conditions.pressure_span[0]:g} bar exactly for ideal gases.")

    return ConditionsOutlook(
        temperature_k=temperature, delta_g=here.delta_g,
        equilibrium_constant=here.equilibrium_constant,
        standard_delta_g=standard.delta_g,
        standard_equilibrium_constant=standard.equilibrium_constant,
        warnings=warnings,
        limitations=[
            "Conditions are curated data, not inferred. Nothing in this "
            "package proposes conditions for a template.",
            "That conditions are recorded says nothing about whether the "
            "reaction works under them.",
            "Solvent, atmosphere and time are recorded and never used in "
            "any calculation; no solvent effect is modelled.",
        ],
    )


def one_pot(conditions: list[Conditions]) -> dict:
    """Whether a set of steps could share a vessel.

    A deliberately small check, on stated numbers only: temperature spans
    that cannot overlap, and pH spans that cannot overlap. It is a floor,
    not a chemistry expert system -- the reasons a real sequence cannot be
    run in one pot are mostly about reagent compatibility, and this knows
    nothing about that. Steps that pass are not thereby compatible.
    """
    spans = [c.temperature_span for c in conditions if c.temperature_span]
    ph_values = [c.ph for c in conditions if c.ph is not None]

    conflicts: list[str] = []
    if len(spans) > 1:
        low = max(s[0] for s in spans)
        high = min(s[1] for s in spans)
        if low > high:
            conflicts.append(
                f"No temperature suits every step: the highest lower bound "
                f"is {low:g} K and the lowest upper bound is {high:g} K.")
    if len(ph_values) > 1 and max(ph_values) - min(ph_values) > 4.0:
        conflicts.append(
            f"Stated pH runs from {min(ph_values):g} to {max(ph_values):g}, "
            f"which is not one medium.")

    unstated = sum(1 for c in conditions if c.temperature_k is None)
    notes: list[str] = []
    if unstated:
        notes.append(
            f"{unstated} of {len(conditions)} steps state no temperature, "
            f"so they were not checked. Unstated is unknown, not ambient.")

    return {"compatible": not conflicts, "conflicts": conflicts,
            "notes": notes,
            "temperature_window": ((max(s[0] for s in spans),
                                    min(s[1] for s in spans))
                                   if len(spans) > 1 and
                                   max(s[0] for s in spans) <=
                                   min(s[1] for s in spans) else None),
            "limitations": [
                "Checks stated temperature and pH only. Reagent "
                "incompatibility, which is the usual reason a sequence "
                "cannot be run in one pot, is not represented, so passing "
                "this check is not compatibility.",
            ]}


def template_conditions(template) -> Conditions:
    """Read a template's legacy `conditions` dict as typed conditions.

    The migration path, and the reason `from_legacy` keeps what it cannot
    read: most templates in this repository record things that are not
    conditions at all -- EC numbers, stability constants, oxidation states
    -- and those survive in `unconverted` instead of being lost to a
    tidier type.

    No conditions are invented for a template that states none. A template
    whose dict holds nothing readable converts to conditions with nothing
    stated, which is the correct answer rather than a failure.
    """
    return from_legacy(getattr(template, "conditions", None) or {})
