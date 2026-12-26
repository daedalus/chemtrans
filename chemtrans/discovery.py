"""Reaction discovery: what a template library can do with a set of substrates.

The engine answers three questions already. `predict` takes one specific
reactant set and applies every template to it. `synthesize` works backwards
from a target. `analyze` checks whether a proposed product is reachable.
None of them answers the question a chemist with a shelf of reagents
actually asks: *what can these make?*

`explore` answers it by enumerating reactant combinations and applying the
library to each, then filtering hard. It is forward search where
`synthesize` is backward search.

**What "discovery" means here, and what it does not.** Every result is a
template application, which is a graph-level hypothesis and nothing more --
the same caveat `predict` carries. Enumerating hypotheses systematically is
not discovering chemistry, and a `Discovery` is not evidence that anything
will happen in a flask. What the module genuinely offers is coverage (it
will not overlook a combination a person would) and filtering (every result
has passed the charge and mass-balance checks, so the obvious nonsense is
gone before a human reads it).

The cost grows as `len(substrates) ** max_reactants`, so the enumeration is
bounded up front and refuses rather than silently truncating: a result list
that quietly stopped early would be worse than useless for a question of
the form "is there anything here?".
"""
from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from itertools import product as _tuples
from typing import Any

from .chemistry import parse_molecule
from .models import Molecule, ValidationReport


@dataclass
class Discovery:
    """One transformation the library can perform on the given substrates.

    `novel` means only that some product is not among the molecules the
    caller declared as already known. It is a bookkeeping flag, not a claim
    of chemical novelty.
    """
    reactants: list[Molecule]
    products: list[Molecule]
    template_name: str
    reaction_class: str
    confidence: float
    evidence: str
    validation: ValidationReport
    novel: bool
    warnings: list[str] = field(default_factory=list)

    @property
    def key(self) -> tuple:
        """Identity for deduplication: which template, acting on which
        multiset of reactants, giving which multiset of products. Ordering
        is deliberately discarded -- A + B and B + A are one finding."""
        return self.identity()

    def identity(self, unify_resonance: bool = False) -> tuple:
        """The deduplication key, optionally collapsing resonance forms.

        With `unify_resonance`, two findings that differ only in which
        resonance form a template happened to emit become one. Off by
        default: enumerating forms costs real time per molecule, and most
        libraries never produce the asymmetric cases where it matters.
        """
        if unify_resonance:
            from .resonance import canonical_resonance as form
        else:
            def form(smiles: str) -> str:
                return smiles
        return (
            self.template_name,
            tuple(sorted(form(m.canonical_smiles) for m in self.reactants)),
            tuple(sorted(form(m.canonical_smiles) for m in self.products)),
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "reactants": [m.to_dict() for m in self.reactants],
            "products": [m.to_dict() for m in self.products],
            "template_name": self.template_name,
            "reaction_class": self.reaction_class,
            "confidence": self.confidence,
            "evidence": self.evidence,
            "novel": self.novel,
            "validation": {
                "valid": self.validation.valid,
                "checks": dict(self.validation.checks),
                "errors": list(self.validation.errors),
                "warnings": list(self.validation.warnings),
                "net_charge": self.validation.net_charge,
                "atom_delta": self.validation.atom_delta,
            },
            "warnings": list(self.warnings),
        }


def _combination_count(pool_size: int, max_reactants: int) -> int:
    return sum(pool_size ** n for n in range(1, max_reactants + 1))


def explore(engine,
            substrates: Sequence[str],
            *,
            max_reactants: int = 2,
            require_valid: bool = True,
            known: Iterable[str] | None = None,
            novel_only: bool = False,
            unify_resonance: bool = False,
            per_combination: int = 50,
            max_combinations: int = 20000) -> list[Discovery]:
    """Apply every template to every combination of `substrates`.

    Combinations are ordered and allow repetition, for two reasons the rest
    of this codebase has already run into: a reaction SMARTS matches its
    reactant templates positionally, so A + B and B + A are different
    inputs; and a molecule may react with another copy of itself.
    Deduplication afterwards collapses the orderings, so a caller sees each
    finding once.

    `require_valid` (default true) keeps only applications that pass
    validation -- charge conserved and no atoms conjured from nothing. Set
    it false to see what the templates do unfiltered, which is mostly how
    one finds out that a template is wrong.

    `unify_resonance` treats resonance forms of one species as one
    molecule, for both deduplication and the novelty check, so an enolate
    reported two ways is one finding. It is off by default because
    enumerating forms costs time per molecule and most libraries never
    emit the asymmetric cases where it changes anything.

    `known` is the set of molecules already in hand; anything else a
    reaction produces is flagged `novel`. It defaults to the substrates
    themselves, so a transformation that merely shuffles the inputs is not
    reported as a find. `novel_only` drops the rest entirely.

    Applications that return their own inputs are always discarded: a
    template that does nothing is not a discovery.

    Raises ValueError if the enumeration would exceed `max_combinations`,
    naming the size, rather than truncating. An answer to "is there anything
    here?" that stopped early without saying so would be misleading.
    """
    if max_reactants < 1:
        raise ValueError("max_reactants must be >= 1")
    if per_combination < 1:
        raise ValueError("per_combination must be >= 1")

    pool: list[Molecule] = []
    seen_substrates: set[str] = set()
    for smiles in substrates:
        molecule = parse_molecule(smiles)
        if molecule.canonical_smiles not in seen_substrates:
            seen_substrates.add(molecule.canonical_smiles)
            pool.append(molecule)
    if not pool:
        return []

    size = _combination_count(len(pool), max_reactants)
    if size > max_combinations:
        raise ValueError(
            f"{len(pool)} substrates at max_reactants={max_reactants} is "
            f"{size} combinations, over the limit of {max_combinations}. "
            f"Lower max_reactants, narrow the substrate list, or raise "
            f"max_combinations deliberately."
        )

    if unify_resonance:
        from .resonance import canonical_resonance as _form
    else:
        def _form(smiles: str) -> str:
            return smiles

    known_set = (
        {_form(parse_molecule(s).canonical_smiles) for s in known}
        if known is not None
        else {_form(s) for s in seen_substrates}
    )

    discoveries: dict[tuple, Discovery] = {}
    for n in range(1, max_reactants + 1):
        for combination in _tuples(pool, repeat=n):
            reactant_smiles = [m.canonical_smiles for m in combination]
            for prediction in engine.predict(reactant_smiles,
                                             top_k=per_combination):
                if require_valid and not prediction.validation.valid:
                    continue
                products = list(prediction.products)
                if sorted(m.canonical_smiles for m in products) == \
                        sorted(reactant_smiles):
                    continue                      # the template did nothing
                novel = any(_form(m.canonical_smiles) not in known_set
                            for m in products)
                if novel_only and not novel:
                    continue
                discovery = Discovery(
                    reactants=list(combination),
                    products=products,
                    template_name=prediction.template_name,
                    reaction_class=prediction.reaction_class,
                    confidence=prediction.confidence,
                    evidence=prediction.evidence,
                    validation=prediction.validation,
                    novel=novel,
                    warnings=list(prediction.warnings),
                )
                discoveries.setdefault(
                    discovery.identity(unify_resonance), discovery)

    return sorted(
        discoveries.values(),
        key=lambda d: (d.confidence, d.novel, d.evidence != "hypothesis"),
        reverse=True,
    )


def find_gaps(engine,
              transformations: Sequence[tuple[Sequence[str], str]]) -> list[dict]:
    """Report which of the given transformations the library cannot perform.

    `transformations` is a sequence of (reactants, product) pairs. The
    result lists one entry each, in the order given, saying whether the
    library reaches it and which templates did.

    This is the complement of `explore`: rather than asking what the library
    can do, it asks what it cannot, which is the question that tells a
    curator what to write next. As `analyze` says, and it bears repeating
    here: no match does not prove a reaction impossible. It proves only that
    nothing in this library expresses it.
    """
    gaps: list[dict] = []
    for reactants, expected in transformations:
        report = engine.analyze(list(reactants), expected)
        gaps.append({
            "reactants": list(reactants),
            "product": expected,
            "reachable": report["matched"],
            "templates": [m["template_name"] for m in report["matches"]],
        })
    return gaps


def summarize(discoveries: Sequence[Discovery]) -> dict[str, Any]:
    """Counts a caller would otherwise write by hand."""
    by_template: dict[str, int] = {}
    for discovery in discoveries:
        by_template[discovery.template_name] = \
            by_template.get(discovery.template_name, 0) + 1
    return {
        "total": len(discoveries),
        "novel": sum(1 for d in discoveries if d.novel),
        "by_template": dict(sorted(by_template.items())),
        "products": sorted({m.canonical_smiles
                            for d in discoveries for m in d.products}),
        "limitations": [
            "Each result is a graph-level template application, not "
            "evidence that the reaction occurs.",
            "'novel' means absent from the declared known set, not "
            "chemically novel.",
            "Absence from these results does not make a reaction "
            "impossible; it is absent from this template library.",
        ],
    }
