from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any

from .cas import lookup as lookup_cas
from .cas import tautomers


@dataclass(frozen=True)
class Molecule:
    input_smiles: str
    canonical_smiles: str
    formula: str | None = None
    formal_charge: int | None = None
    atom_count: int | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class ReactionTemplate:
    name: str
    reaction_smarts: str
    reaction_class: str = "unspecified"
    reversible: bool = False
    reverse_smarts: str | None = None
    #: A retrosynthetic rule: applied to this template's product, it gives
    #: back the reactants that would have made it. It is **not** a claim
    #: that the reaction runs backwards -- that is `reversible` with
    #: `reverse_smarts`, and aspirin does not revert to salicylic acid
    #: because a chemist can disconnect it. Only single-product templates
    #: carry one, so the rule consumes the target alone and the forward
    #: step it records is balanced; a template that also writes water needs
    #: that water in the frontier, which is what `reverse_smarts` does.
    disconnection_smarts: str | None = None
    evidence: str = "hypothesis"
    confidence: float = 0.1
    conditions: dict[str, Any] = field(default_factory=dict)
    notes: str = ""

    def __post_init__(self) -> None:
        if not self.name.strip():
            raise ValueError("Template name cannot be empty")
        if not 0.0 <= self.confidence <= 1.0:
            raise ValueError("confidence must be between 0 and 1")
        if self.reversible and not self.reverse_smarts:
            raise ValueError("reversible templates require explicit reverse_smarts")
        if self.disconnection_smarts and self.reverse_smarts:
            raise ValueError(
                f"{self.name}: a template carries a reverse or a "
                "disconnection, not both -- the search would try the same "
                "expansion twice under two meanings")


@dataclass
class ValidationReport:
    valid: bool
    checks: dict[str, bool] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)
    #: Total formal charge of the molecules examined, or None if one of them
    #: could not be sanitized and the total is therefore unknown.
    net_charge: int | None = None
    #: Element counts of the molecules examined minus the counts expected,
    #: keeping only non-zero entries: positive means atoms appeared,
    #: negative means atoms went missing. None when no expectation was
    #: supplied, or when sanitization failed and the counts are unknowable.
    atom_delta: dict[str, int] | None = None


@dataclass(frozen=True)
class Kinetics:
    """Measured Arrhenius parameters for one reaction.

    Supplied by the caller, never derived: an activation energy cannot be
    read off a molecular graph. `a_factor` carries whatever units the rate
    law demands, and `arrhenius_rate` returns a constant in those units.
    """
    a_factor: float
    activation_energy: float       # kJ/mol
    order: int = 1
    source: str = ""

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class ThermodynamicsReport:
    """Whether a reaction is favourable, and by how much.

    Favourable is not the same as fast, and this report deliberately says
    nothing about rate.
    """
    temperature: float             # K
    delta_h: float                 # kJ/mol
    delta_s: float                 # J/mol/K
    delta_g: float                 # kJ/mol
    equilibrium_constant: float
    spontaneous: bool
    gas_mole_change: float = 0.0
    warnings: list[str] = field(default_factory=list)
    limitations: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class DilutionReport:
    """A mixing chamber's temperatures and the heat it absorbs there.

    Idealized: see `limitations`, which are part of the result.
    """
    he3_flow: float                # mol/s
    mixing_temperature: float      # K
    incoming_temperature: float    # K
    cooling_power: float           # W
    warnings: list[str] = field(default_factory=list)
    limitations: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class PhaseSplit:
    """A 3He/4He mixture as T goes to zero, per mole of mixture."""
    he3_fraction: float
    concentrated: float            # mol, pure 3He
    dilute: float                  # mol, both isotopes
    dilute_he3_fraction: float

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class CO2State:
    """Pure CO2 at one temperature and pressure.

    From an approximate equation of state: see `limitations`, which are part
    of the result.
    """
    temperature_k: float
    pressure_bar: float
    phase: str                     # "gas", "liquid" or "supercritical"
    density: float                 # kg/m3
    concentration: float           # mol/L
    compressibility: float
    fugacity_coefficient: float
    fugacity_bar: float
    warnings: list[str] = field(default_factory=list)
    limitations: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class AtomOxidation:
    """One atom's oxidation state.

    `index` is the atom's index in the molecule graph, or None for an
    implicit hydrogen, which has no graph index; `attached_to` then gives
    the heavy atom it hangs off. Implicit hydrogens are reported because
    without them the states do not sum to the molecule's charge.
    """
    symbol: str
    state: int
    index: int | None = None
    attached_to: int | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class RedoxReport:
    """What was oxidized and what was reduced.

    `electrons` is the number transferred, counted by pairing each
    element's reactant states with its product states in sorted order.
    Without atom mapping that pairing is a heuristic -- the one that
    assumes the least movement -- and it is the only way to see a
    disproportionation, where an element's totals cancel out.

    An element can also move in both directions *within one molecule*,
    which looks identical to disproportionation in the totals but is not
    a redox process at all: see `internally_compensated`.
    """
    is_redox: bool
    oxidized: list[str] = field(default_factory=list)
    reduced: list[str] = field(default_factory=list)
    disproportionated: list[str] = field(default_factory=list)
    #: Elements whose atoms changed state in compensating directions
    #: within a single product molecule. The states did move and are
    #: reported in `changes`, but no electrons left the molecule, so this
    #: is not oxidation, reduction or disproportionation.
    internally_compensated: list[str] = field(default_factory=list)
    electrons: int | None = None
    changes: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    limitations: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class TemplateFailure:
    """A template that matched but could not produce usable products.

    This is the diagnosis for the case that otherwise looks exactly like a
    non-match: `predict` returns nothing either way, and a curator has no
    way to tell a template that did not apply from one that applied and
    produced an impossible molecule.

    `raw_smiles` is the unsanitized product as RDKit built it, which is
    normally the fastest way to see the problem -- a five-valent carbon, say.
    """
    template_name: str
    stage: str
    detail: str
    raw_smiles: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class ProductPrediction:
    products: list[Molecule]
    template_name: str
    reaction_class: str
    confidence: float
    evidence: str
    conditions: dict[str, Any] = field(default_factory=dict)
    validation: ValidationReport | None = None
    warnings: list[str] = field(default_factory=list)


@dataclass
class ReactionStep:
    template_name: str
    reaction_class: str
    reactants: list[Molecule]
    products: list[Molecule]
    confidence: float
    evidence: str
    conditions: dict[str, Any] = field(default_factory=dict)
    #: Which curated rule the backward search used to reach this step:
    #: "reverse" for a reaction that runs backwards, "disconnection" for a
    #: planning rule that says nothing about the reverse direction.
    rule: str = "reverse"



def _route_unstable(route: Any) -> dict[str, list[str]]:
    """Each target or step product carrying a listed unstable motif, with the
    motifs (`chemtrans.sense`). Starting materials are the caller's and are
    not checked. A flagged intermediate means the route passes through a
    structure that rearranges or decomposes on its own."""
    from .sense import unstable_motifs  # sense imports this module

    flagged: dict[str, list[str]] = {}
    for mol in (route.target, *(p for s in route.steps for p in s.products)):
        names = unstable_motifs(mol)
        if names:
            flagged[mol.canonical_smiles] = list(names)
    return flagged


def _route_molecules(route: Any) -> tuple[Any, ...]:
    return (
        route.target,
        *route.starting_materials,
        *(m for s in route.steps for m in (*s.reactants, *s.products)),
    )

@dataclass
class SynthesisRoute:
    target: Molecule
    steps: list[ReactionStep]
    starting_materials: list[Molecule]
    score: float
    complete: bool
    warnings: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {
            "target": self.target.to_dict(),
            "steps": [
                {
                    "template_name": s.template_name,
                    "reaction_class": s.reaction_class,
                    "reactants": [m.to_dict() for m in s.reactants],
                    "products": [m.to_dict() for m in s.products],
                    "confidence": s.confidence,
                    "evidence": s.evidence,
                    "conditions": s.conditions,
                } for s in self.steps
            ],
            "starting_materials": [m.to_dict() for m in self.starting_materials],
            "score": self.score,
            "complete": self.complete,
            "warnings": self.warnings,
            "cas": {
                mol.canonical_smiles: lookup_cas(mol.canonical_smiles)
                for mol in _route_molecules(self)
            },
            "cas_tautomers": tautomers(
                mol.canonical_smiles for mol in _route_molecules(self)),
            "unstable": _route_unstable(self),
        }
