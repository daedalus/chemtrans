"""Catalyst turnover: the species that comes back.

A catalyst is consumed in one step of a cycle and regenerated in a later
one, so a single palladium atom can carry thousands of couplings. The
engine had nowhere to say that. `predict` takes a catalyst as a reagent
and spends it, and a three-step Suzuki cycle written as three templates
looked like three unrelated reactions -- nothing recorded that the
palladium the third step releases is the palladium the first step took.

Two things here. `analyze_cycle` does the bookkeeping over a sequence of
steps and says which species is a catalyst, which is an intermediate and
what the net transformation is. `turn_over` runs the cycle, threading
products into the next step, so the claim that one catalyst serves many
passes is executed rather than asserted.

**What turnover means here and what it does not.** This is stoichiometric
bookkeeping. The number of turns is an argument, not a prediction: nothing
here says how many times a real cycle would turn before stopping. What
actually limits turnover in practice is catalyst deactivation --
aggregation to palladium black, ligand loss, poisoning -- and none of that
is represented, so a cycle that closes on paper will keep closing here for
as many turns as the substrate allows. A measured turnover number from
such a run would be fiction.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field
from itertools import product as _combinations

from .chemistry import reaction_arity
from .models import ReactionTemplate

#: Guard on the combination search in `turn_over`. A step with three
#: reactant templates over a pool of twenty species is 8000 orderings, and
#: the point is to run a cycle, not to search.
MAX_COMBINATIONS = 20000


@dataclass(frozen=True)
class CycleStep:
    """One step, as canonical SMILES on each side."""
    reactants: tuple[str, ...]
    products: tuple[str, ...]
    template_name: str = ""

    def to_dict(self) -> dict:
        return {"template_name": self.template_name,
                "reactants": list(self.reactants),
                "products": list(self.products)}


@dataclass
class CycleReport:
    """Net bookkeeping over a sequence of steps."""
    steps: tuple[CycleStep, ...]
    catalysts: tuple[str, ...]
    intermediates: tuple[str, ...]
    net_consumed: dict[str, int]
    net_produced: dict[str, int]
    sacrificial: tuple[str, ...]
    warnings: list[str] = field(default_factory=list)
    limitations: list[str] = field(default_factory=list)

    @property
    def is_catalytic(self) -> bool:
        """Whether any species is consumed and fully regenerated."""
        return bool(self.catalysts)

    def to_dict(self) -> dict:
        return {"steps": [s.to_dict() for s in self.steps],
                "catalysts": list(self.catalysts),
                "intermediates": list(self.intermediates),
                "net_consumed": dict(self.net_consumed),
                "net_produced": dict(self.net_produced),
                "sacrificial": list(self.sacrificial),
                "is_catalytic": self.is_catalytic,
                "warnings": self.warnings, "limitations": self.limitations}


def analyze_cycle(steps: list[CycleStep]) -> CycleReport:
    """Classify every species in a sequence of steps.

    A catalyst and an intermediate both net to zero over one pass, so the
    count alone cannot separate them. What does is the order: a catalyst is
    taken from the pool before it is returned, an intermediate is made
    before it is used. For the Suzuki cycle that puts palladium among the
    catalysts and the two organopalladium species among the intermediates,
    which is the chemistry.

    A species on both sides that does *not* net to zero is sacrificial, not
    catalytic, and is reported separately -- that distinction is the whole
    difference between a catalyst and a reagent.
    """
    consumed: Counter[str] = Counter()
    produced: Counter[str] = Counter()
    first_role: dict[str, str] = {}

    for step in steps:
        for species in step.reactants:
            consumed[species] += 1
            first_role.setdefault(species, "reactant")
        for species in step.products:
            produced[species] += 1
            first_role.setdefault(species, "product")

    net = {s: produced[s] - consumed[s]
           for s in set(consumed) | set(produced)}

    catalysts = tuple(sorted(
        s for s, n in net.items()
        if n == 0 and first_role[s] == "reactant" and consumed[s]))
    intermediates = tuple(sorted(
        s for s, n in net.items()
        if n == 0 and first_role[s] == "product"))
    sacrificial = tuple(sorted(
        s for s, n in net.items() if n != 0 and consumed[s] and produced[s]))

    warnings: list[str] = []
    if not catalysts:
        warnings.append(
            "No species is consumed and regenerated, so this sequence is "
            "not a catalytic cycle. A catalyst has to come back.")
    for species in sacrificial:
        warnings.append(
            f"{species} appears on both sides but does not return to its "
            f"starting amount, so it is consumed overall: a sacrificial "
            f"reagent rather than a catalyst.")

    return CycleReport(
        steps=tuple(steps), catalysts=catalysts, intermediates=intermediates,
        net_consumed={s: -n for s, n in sorted(net.items()) if n < 0},
        net_produced={s: n for s, n in sorted(net.items()) if n > 0},
        sacrificial=sacrificial, warnings=warnings,
        limitations=[
            "Stoichiometric bookkeeping only. That a cycle closes on paper "
            "says nothing about whether it turns, or how fast.",
            "A catalyst and an intermediate are told apart by the order "
            "they appear in the given sequence, so the steps have to be "
            "in mechanistic order for the labels to mean anything.",
        ],
    )


@dataclass
class TurnoverRun:
    """What happened when the cycle was actually run."""
    turns_requested: int
    turns_completed: int
    initial_pool: dict[str, int]
    final_pool: dict[str, int]
    history: tuple[CycleStep, ...]
    recovered: dict[str, int]
    stalled_at: str | None = None
    warnings: list[str] = field(default_factory=list)
    limitations: list[str] = field(default_factory=list)

    @property
    def catalyst_intact(self) -> bool:
        """Whether every species flagged as recovered ended as it began."""
        return all(v == 0 for v in self.recovered.values())

    def to_dict(self) -> dict:
        return {"turns_requested": self.turns_requested,
                "turns_completed": self.turns_completed,
                "initial_pool": dict(self.initial_pool),
                "final_pool": dict(self.final_pool),
                "history": [s.to_dict() for s in self.history],
                "recovered": dict(self.recovered),
                "catalyst_intact": self.catalyst_intact,
                "stalled_at": self.stalled_at,
                "warnings": self.warnings, "limitations": self.limitations}


def _fire(engine_for, template, pool):
    """First combination from the pool that the template accepts.

    Species are tried in sorted order so a run is reproducible. Repetition
    is allowed -- a self-reaction is a real step -- but only where the pool
    actually holds that many copies.
    """
    arity = reaction_arity(template.reaction_smarts)
    species = sorted(s for s, n in pool.items() if n > 0)
    tried = 0
    for combination in _combinations(species, repeat=arity):
        tried += 1
        if tried > MAX_COMBINATIONS:
            return None
        wanted = Counter(combination)
        if any(pool[s] < n for s, n in wanted.items()):
            continue
        predictions = engine_for(template).predict(list(combination), top_k=1)
        if not predictions or not predictions[0].validation.valid:
            continue
        return combination, tuple(m.canonical_smiles
                                  for m in predictions[0].products)
    return None


def turn_over(templates: list[ReactionTemplate],
              pool: dict[str, int] | list[str],
              turns: int = 1) -> TurnoverRun:
    """Run a cycle repeatedly over one pool and see what is left.

    `templates` are the steps in mechanistic order; `pool` is a count per
    species. Each turn applies every step once, taking reactants from the
    pool and returning products to it, so a catalyst handed in once is
    available again on the next turn without being topped up. That is the
    point: one palladium, many couplings.

    A turn that cannot complete stops the run rather than skipping a step,
    and `stalled_at` names the step. Running out of substrate is the
    ordinary reason, and it is reported, not raised.
    """
    from .engine import ChemTransEngine

    if turns < 1:
        raise ValueError("turns must be positive")
    if not templates:
        raise ValueError("a cycle needs at least one step")

    # Counter takes a mapping or an iterable, so either form of `pool` works.
    counts = Counter(pool)
    if any(n < 0 for n in counts.values()):
        raise ValueError("pool counts must not be negative")
    initial = {s: n for s, n in sorted(counts.items()) if n > 0}

    cache: dict[str, ChemTransEngine] = {}

    def engine_for(template):
        if template.name not in cache:
            cache[template.name] = ChemTransEngine([template])
        return cache[template.name]

    history: list[CycleStep] = []
    completed = 0
    stalled_at = None

    for _turn in range(turns):
        snapshot = Counter(counts)
        turn_history: list[CycleStep] = []
        for template in templates:
            outcome = _fire(engine_for, template, counts)
            if outcome is None:
                stalled_at = template.name
                break
            reactants, products = outcome
            for species, n in Counter(reactants).items():
                counts[species] -= n
            for species in products:
                counts[species] += 1
            turn_history.append(CycleStep(reactants=reactants,
                                          products=products,
                                          template_name=template.name))
        if stalled_at is not None:
            # A half-finished turn would leave intermediates in the pool
            # and misreport the catalyst as consumed. Roll it back.
            counts = snapshot
            break
        history.extend(turn_history)
        completed += 1

    final = {s: n for s, n in sorted(counts.items()) if n > 0}
    report = analyze_cycle(history) if history else None
    recovered = {s: counts[s] - Counter(initial)[s]
                 for s in (report.catalysts if report else ())}

    warnings: list[str] = []
    if stalled_at is not None:
        warnings.append(
            f"Stopped during turn {completed + 1} at step {stalled_at!r}: no "
            f"combination in the pool satisfied it. The partial turn was "
            f"rolled back, so the pool reflects {completed} complete turns.")
    if report and not report.is_catalytic:
        warnings.append(
            "No species was regenerated over the run, so nothing here "
            "turned over.")

    return TurnoverRun(
        turns_requested=turns, turns_completed=completed,
        initial_pool=initial, final_pool=final, history=tuple(history),
        recovered=recovered, stalled_at=stalled_at, warnings=warnings,
        limitations=[
            "The number of turns is an argument, not a prediction.",
            "Catalyst deactivation -- aggregation, ligand loss, poisoning "
            "-- is what limits turnover in practice and is not modelled, "
            "so a cycle that closes will keep closing here until the "
            "substrate runs out.",
            "No rates, so no turnover frequency and no rate-determining "
            "step.",
            "Each step takes the first pool combination it accepts, in "
            "sorted order. A real mixture would partition by "
            "concentration between competing options.",
        ],
    )


def turnover_number(product_amount: float, catalyst_amount: float) -> float:
    """Moles of product per mole of catalyst.

    The definition, on amounts you measured. Nothing in this package
    predicts either one: `turn_over` will report as many turns as it was
    asked for, and a TON computed from that is a restatement of the
    argument, not a result.
    """
    if catalyst_amount <= 0:
        raise ValueError("catalyst_amount must be positive")
    if product_amount < 0:
        raise ValueError("product_amount must not be negative")
    return product_amount / catalyst_amount
