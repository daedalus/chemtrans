"""Reaction discovery: what a template library can do with a set of substrates.

The engine answers three questions already. `predict` takes one specific
reactant set and applies every template to it. `synthesize` works backwards
from a target. `analyze` checks whether a proposed product is reachable.
None of them answers the question a chemist with a shelf of reagents
actually asks: *what can these make?*

`explore` answers it by enumerating reactant combinations and applying the
library to each, then filtering hard. It is forward search where
`synthesize` is backward search.

`triage` ranks what comes out, because a shelf of ten substrates produces
more findings than a person will read: it scores each by seven criteria that
are decidable from the finding itself, and `triage_report` and
`render_report` present the ranking with the arithmetic and the caveats
attached. A rank is a reading order, never a claim about the chemistry.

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

That bound is also why combining the shelf is not the whole of `explore`.
A template consuming more molecules than `max_reactants` is unreachable by
combinations, and 83 of the shipped templates consume three or more -- up to
ten. Those are enumerated from their own reactant patterns instead, one
position at a time, which costs a substructure match per position where the
exhaustive route costs `len(substrates) ** arity`. Coverage is the one thing
this module honestly offers, so a template it structurally cannot reach is a
defect in the module rather than a limit of the library.
"""
from __future__ import annotations

import math
from collections import Counter
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from itertools import product as _tuples
from typing import Any

from .cas import lookup as lookup_cas
from .cas import tautomers
from .chemistry import (
    matching_reactant_positions,
    parse_molecule,
    reaction_arity,
)
from .models import Molecule, ValidationReport
from .pka import MIXED_BELOW, ProtonTransfer, transfer_between
from .sense import unstable_motifs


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
    #: How many product sets this template gave for this reactant set, as
    #: `explore` recorded them -- 25, where a sugar's five hydroxyls each
    #: give a different acetal and nothing in the library prefers one. It
    #: counts what was kept, so `require_valid` and `novel_only` narrow it,
    #: and `per_combination` caps it. Defaults to 1, so a `Discovery` built
    #: outside `explore` is not penalised for a count nobody recorded.
    outcomes: int = 1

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
            "outcomes": self.outcomes,
            "validation": {
                "valid": self.validation.valid,
                "checks": dict(self.validation.checks),
                "errors": list(self.validation.errors),
                "warnings": list(self.validation.warnings),
                "net_charge": self.validation.net_charge,
                "atom_delta": self.validation.atom_delta,
            },
            "warnings": list(self.warnings),
            "cas": {m.canonical_smiles: lookup_cas(m.canonical_smiles)
                    for m in (*self.reactants, *self.products)},
            "cas_tautomers": tautomers(
                m.canonical_smiles for m in (*self.reactants, *self.products)),
            "unstable": _product_concerns(self),
        }


def _combination_count(pool_size: int, max_reactants: int) -> int:
    return sum(pool_size ** n for n in range(1, max_reactants + 1))


def _guided_positions(engine,
                      pool: list[Molecule],
                      max_reactants: int
                      ) -> dict[str, tuple[tuple[int, ...], ...]]:
    """Per-template reactant positions worth trying for templates the flat
    sweep misses.

    A template consuming more molecules than `max_reactants` is unreachable
    by combinations of the pool -- and raising `max_reactants` to its arity
    costs `len(pool) ** arity`, which for the ten-reactant templates in the
    library is refused for any shelf worth exploring. So those templates are
    enumerated from their own reactant patterns instead: each position is
    matched against the shelf, and the candidates are the product of the
    matches.

    The matching is the cheap check before the expensive one, and it is what
    keeps this bounded in practice: of the 83 shipped templates needing
    three or more reactants, a shelf of ten substrates feeds four. The rest
    have a position nothing matches and contribute no candidates at all.

    Templates within `max_reactants` are left to the flat sweep, which
    already covers every combination of them.

    Returns the positions rather than the expanded candidates so the caller
    can check the product's size before building it.
    """
    positions_by_template: dict[str, tuple[tuple[int, ...], ...]] = {}
    for template in engine.templates:
        arity = reaction_arity(template.reaction_smarts)
        if arity <= max_reactants:
            continue
        positions = matching_reactant_positions(template.reaction_smarts, pool)
        if not all(positions):
            continue
        positions_by_template[template.name] = positions
    return positions_by_template


def explore(engine,
            substrates: Sequence[str],
            *,
            max_reactants: int = 2,
            require_valid: bool = True,
            known: Iterable[str] | None = None,
            novel_only: bool = False,
            unify_resonance: bool = False,
            per_combination: int = 50,
            max_combinations: int = 20000,
            guided: bool = True) -> list[Discovery]:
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

    `guided` (default true) reads `engine.templates` and adds a second pass
    for the ones the first cannot reach: one consuming more molecules than
    `max_reactants` is enumerated from its own reactant patterns rather than
    from the pool, so
    the ten-reactant templates in the library are reachable from a shelf
    that holds their reactants. Without it the only route to such a template
    is `max_reactants` at its arity, which is `len(substrates) ** arity` and
    refused long before it is reached. Set it false for a flat sweep of the
    shelf and nothing else.

    Raises ValueError if either enumeration would exceed `max_combinations`,
    naming the size, rather than truncating. An answer to "is there anything
    here?" that stopped early without saying so would be misleading. The two
    are counted separately because they are different enumerations: the
    message says which one is over.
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

    # Built before the first pass runs, because its own bound has to be
    # checked before any reaction does. Matching patterns against the shelf
    # is linear in the pool and in the templates; only the product of the
    # matches can grow, and that is what the bound below counts.
    guided_sets = (_guided_positions(engine, pool, max_reactants)
                   if guided else {})
    # Counted from the position sizes, before any candidate tuple is built:
    # an over-budget product must be refused, not materialized first.
    guided_size = sum(
        math.prod(len(position) for position in positions)
        for positions in guided_sets.values()
    )
    if guided_size > max_combinations:
        raise ValueError(
            f"the {len(guided_sets)} templates needing more than "
            f"max_reactants={max_reactants} reactants match this shelf in "
            f"{guided_size} candidate reactant sets, over the limit of "
            f"{max_combinations}. Narrow the substrate list, raise "
            f"max_combinations deliberately, or pass guided=False to sweep "
            f"the shelf flat and skip those templates."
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

    def record(combination: Sequence[Molecule]) -> None:
        """Apply the library to one reactant set and keep what survives."""
        reactant_smiles = [m.canonical_smiles for m in combination]
        kept = []
        for prediction in engine.predict(reactant_smiles,
                                         top_k=per_combination):
            if require_valid and not prediction.validation.valid:
                continue
            products = list(prediction.products)
            if sorted(m.canonical_smiles for m in products) == \
                    sorted(reactant_smiles):
                continue                          # the template did nothing
            novel = any(_form(m.canonical_smiles) not in known_set
                        for m in products)
            if novel_only and not novel:
                continue
            kept.append((prediction, products, novel))

        # How many ways each template acted on this one reactant set. Counted
        # here, where it is known, rather than from the finished list, which
        # a caller may filter: a template with five hydroxyls to choose from
        # returns a product per hydroxyl and the library prefers none of them.
        outcomes = Counter(prediction.template_name
                           for prediction, _, _ in kept)

        for prediction, products, novel in kept:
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
                outcomes=outcomes[prediction.template_name],
            )
            discoveries.setdefault(
                discovery.identity(unify_resonance), discovery)

    for n in range(1, max_reactants + 1):
        for combination in _tuples(pool, repeat=n):
            record(combination)

    # The second pass: the templates the first could not reach. Deduplication
    # is shared with the first, so a candidate both passes produce is one
    # finding.
    for positions in guided_sets.values():
        for indices in _tuples(*positions):
            record([pool[index] for index in indices])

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


# ==========================================================================
# Triage: which findings a person should read first
# ==========================================================================
#
# `explore` over a real shelf returns hundreds of findings and no reading
# order beyond template confidence. Triage supplies one, from criteria that
# are checkable without leaving the data: is the product new to the caller,
# did every atom arrive, is the structure fully specified, can the products
# exist as drawn, does the template cite literature, is its curated
# confidence high. It is a reading order and nothing else. None of these
# criteria is evidence that a reaction occurs, and a finding that meets all
# six is still a template application -- the methyl transfer that
# `tests/test_discovery.py` builds from acetic acid and methylamine meets
# every one of them and is the wrong reaction.

#: Each criterion: why it argues for a person's attention, and how it is
#: decided. All six count equally -- weighting them would invent a
#: precision the inputs do not have.
TRIAGE_CRITERIA: dict[str, str] = {
    "novel_product": "a product is absent from the declared known set",
    "atoms_accounted": "every reactant atom appears in the products",
    "fully_specified": "no wildcard atoms in the reactants or products",
    "stable_products": "no product carries a motif that rearranges or "
                       "decomposes on its own (`chemtrans.sense`)",
    "curated_transformation": "the template cites literature, not a hypothesis",
    "confident_template": "the template's curated confidence is at least 0.5",
    "unambiguous_outcome": "the template had one way to act on these "
                           "reactants, not several that differ only in "
                           "which position reacted",
}

#: The confidence at or above which `confident_template` is met. Curated per
#: template in `library.py`; it says how far the curator trusts the SMARTS,
#: not how likely the reaction is.
CONFIDENT_AT = 0.5


def _product_concerns(discovery: Discovery) -> dict[str, list[str]]:
    """Each product that carries a listed unstable motif, with the motifs.

    Products only: the shelf is the caller's, and a reactant that is itself
    an enol is not the library's doing. Keyed by canonical SMILES, so two
    products that are the same molecule are one entry.
    """
    concerns: dict[str, list[str]] = {}
    for product in discovery.products:
        names = unstable_motifs(product)
        if names:
            concerns[product.canonical_smiles] = list(names)
    return concerns


def _criteria_met(discovery: Discovery,
                  concerns: dict[str, list[str]]) -> dict[str, bool]:
    """Decide each criterion for one finding.

    `atoms_accounted` reads the check rather than the validity flag: atoms
    going missing is a warning, not an error, so a valid finding may still
    have lost a leaving group. It is unmet when no atom expectation was
    recorded at all, since an unasked question is not a passed one.

    `fully_specified` asks about wildcards directly rather than reading the
    validation warnings, because missing atoms raise a warning too: scored
    off the warning list, one lost leaving group would cost two criteria.

    `stable_products` is unmet when `concerns` names any product, and says
    nothing more than that a listed motif matched. It is decided from the
    products alone, never the reactants.
    """
    checks = discovery.validation.checks
    return {
        "novel_product": discovery.novel,
        "atoms_accounted": checks.get("atoms_conserved", False),
        "fully_specified": all(
            "*" not in m.canonical_smiles
            for m in (*discovery.reactants, *discovery.products)),
        "stable_products": not concerns,
        "curated_transformation": discovery.evidence == "literature",
        "confident_template": discovery.confidence >= CONFIDENT_AT,
        "unambiguous_outcome": discovery.outcomes == 1,
    }


@dataclass
class Triaged:
    """One finding with its reading-order score and the reasons for it.

    `score` is the fraction of `TRIAGE_CRITERIA` the finding meets, so a
    caller can see the arithmetic: `met` and `unmet` name every criterion
    that produced it. It ranks findings against each other and means
    nothing on its own -- a score of 1.0 is "read this first", not "this
    works".
    """
    discovery: Discovery
    score: float
    met: list[str]
    unmet: list[str]
    #: product SMILES -> the unstable motifs it carries. Empty when
    #: `stable_products` is met; it is the reason when it is not.
    concerns: dict[str, list[str]] = field(default_factory=dict)
    #: Which way the proton goes, when the finding is a transfer between two
    #: species `chemtrans.pka` covers; `None` for every other finding. Not a
    #: criterion and not in `score`: most findings are not transfers, so a
    #: seventh criterion would be vacuous for them and rescale all of them.
    #: It orders findings of equal score instead, a disfavoured transfer
    #: after the rest.
    transfer: ProtonTransfer | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "score": self.score,
            "met": list(self.met),
            "unmet": list(self.unmet),
            "concerns": {s: list(n) for s, n in self.concerns.items()},
            "proton_transfer": _transfer_dict(self.transfer),
            "discovery": self.discovery.to_dict(),
        }


def _transfer_dict(transfer: ProtonTransfer | None) -> dict[str, Any] | None:
    """The part of a verdict a report carries: the numbers and the warnings,
    not the limitations, which `TRIAGE_LIMITATIONS` states once."""
    if transfer is None:
        return None
    return {
        "acid": transfer.acid,
        "base": transfer.base,
        "acid_pka": transfer.acid_pka,
        "base_pka": transfer.base_pka,
        "delta_pka": transfer.delta_pka,
        "delta_bound": transfer.delta_bound,
        "favoured": transfer.favoured,
        "warnings": list(transfer.warnings),
    }


def _transfer_line(transfer: dict[str, Any]) -> str:
    """One report line for a verdict."""
    delta = transfer["delta_pka"]
    verdict = {True: "favoured", False: "disfavoured",
               None: "undetermined"}[transfer["favoured"]]
    if delta is None:
        return f"proton transfer: {verdict} (both pKa values are bounds)"
    marginal = (" -- marginal, concentration and solvent decide"
                if not transfer["delta_bound"] and abs(delta) < MIXED_BELOW
                else "")
    return (f"proton transfer: {verdict} "
            f"(delta pKa {transfer['delta_bound']}{delta:+.2f}){marginal}")


def triage(discoveries: Sequence[Discovery],
           *,
           min_score: float = 0.0) -> list[Triaged]:
    """Rank findings by how much they warrant a person's attention.

    Findings that fail validation are dropped, not ranked: a result that
    breaks conservation of charge or matter is not worth reading whatever
    else is true of it. `explore` with the default `require_valid` has
    already removed them; this matters only for the unfiltered view.

    `min_score` keeps only findings meeting at least that fraction of the
    criteria -- `min_score=1.0` for the handful that meet all six. Order
    is by score, then whether a proton transfer is not disfavoured by its
    pKa values (every other finding counts as not), then curated
    confidence, then the deduplication key, so a repeated run over the same
    findings gives the same order.

    This is triage over template applications. It does not estimate
    feasibility, selectivity, yield or hazard, and nothing in it
    distinguishes a finding that is interesting from one that is merely
    unusual.
    """
    if not 0.0 <= min_score <= 1.0:
        raise ValueError("min_score must be between 0 and 1")

    ranked: list[Triaged] = []
    for discovery in discoveries:
        if not discovery.validation.valid:
            continue
        concerns = _product_concerns(discovery)
        decided = _criteria_met(discovery, concerns)
        met = [name for name, ok in decided.items() if ok]
        score = len(met) / len(TRIAGE_CRITERIA)
        if score < min_score:
            continue
        ranked.append(Triaged(
            discovery=discovery,
            score=score,
            met=met,
            unmet=[name for name, ok in decided.items() if not ok],
            concerns=concerns,
            transfer=transfer_between(
                [m.canonical_smiles for m in discovery.reactants],
                [m.canonical_smiles for m in discovery.products]),
        ))

    ranked.sort(key=lambda t: (t.score,
                               t.transfer is None
                               or t.transfer.favoured is not False,
                               t.discovery.confidence,
                               t.discovery.key),
                reverse=True)
    return ranked


#: What a triage report may not be read as saying. The first three are
#: `summarize`'s, repeated rather than referenced because a report is often
#: passed around without the code that made it.
TRIAGE_LIMITATIONS: tuple[str, ...] = (
    "Each result is a graph-level template application, not evidence that "
    "the reaction occurs.",
    "'novel' means absent from the declared known set, not chemically "
    "novel.",
    "Absence from these results does not make a reaction impossible; it is "
    "absent from this template library.",
    "The score is a reading order over those applications. It is not a "
    "measure of significance, feasibility, selectivity, yield or hazard, "
    "and a finding meeting every criterion is still a hypothesis.",
    "'curated_transformation' means the template cites literature for the "
    "transformation class. It does not mean a validated procedure backs "
    "this application of it.",
    "The criteria reject findings that break conservation laws. They "
    "cannot reject findings that obey them and are still wrong.",
    "'stable_products' reads a short curated list of motifs. Meeting it "
    "does not make a product stable, and a wrong template whose product "
    "is stable passes.",
    "'proton transfer' reads a table of aqueous pKa values at 25 C and "
    "covers only the species in `chemtrans.pka`. It is not a criterion and "
    "does not change the score: it puts a disfavoured transfer after the "
    "findings of equal score, and says nothing about rate or solvent.",
)


def _grouped_by_reactant_set(ranked: Sequence[Triaged]) -> list[dict[str, Any]]:
    """One entry per (template, reactant set), highest-ranked first, each
    carrying how many findings it stands for as `variants`.

    No template in the library has regioselectivity, so a reactant set with
    several reactive positions returns one finding per position: on the
    cross-shelf union one `acetal_formation` set gave 25 products that
    differ only in which of a sugar's hydroxyls reacted. They are distinct
    molecules and `explore` returns all of them. Listing all of them lets
    one template fill a report with a single reaction's regiochemistry.

    Collapsing is for the listing alone. Every count in the report -- total,
    ranked, met_counts -- is still taken over every finding.
    """
    groups: dict[tuple, dict[str, Any]] = {}
    for item in ranked:
        key = (item.discovery.template_name,
               tuple(sorted(m.canonical_smiles
                            for m in item.discovery.reactants)))
        group = groups.get(key)
        if group is None:
            # First in rank order is the representative; the rest only add
            # to its count, so the order the report lists is triage's.
            groups[key] = {**item.to_dict(), "variants": 1}
        else:
            group["variants"] += 1
    return list(groups.values())


def triage_report(discoveries: Sequence[Discovery],
                  *,
                  min_score: float = 0.0,
                  limit: int | None = 20,
                  group_variants: bool = True) -> dict[str, Any]:
    """A triage run with its counts, criteria and limitations attached.

    `limit` caps the findings listed, defaulting to 20; `ranked` always
    reports how many there were and `truncated` says whether the list is
    short. That is safe here in a way it is not in `explore`, which refuses
    to truncate: this report states the full count beside the shortened
    list, so nothing is silently dropped. Pass None for all of them.

    `group_variants` applies the same bargain to regiochemistry: one entry
    per template and reactant set, with `variants` saying how many findings
    it stands for (see `_grouped_by_reactant_set`). `limit` then counts
    entries, not findings. Pass False for one entry per finding, which is
    what this report did before, and no `variants` key.
    """
    if limit is not None and limit < 1:
        raise ValueError("limit must be >= 1, or None for no limit")

    ranked = triage(discoveries, min_score=min_score)
    met_counts = {
        name: sum(1 for t in ranked if name in t.met)
        for name in TRIAGE_CRITERIA
    }
    entries = (_grouped_by_reactant_set(ranked) if group_variants
               else [t.to_dict() for t in ranked])
    listed = entries if limit is None else entries[:limit]
    return {
        "total": len(discoveries),
        "ranked": len(ranked),
        "set_aside_invalid": sum(1 for d in discoveries
                                 if not d.validation.valid),
        "min_score": min_score,
        "criteria": dict(TRIAGE_CRITERIA),
        "met_counts": met_counts,
        "findings": listed,
        "grouped_variants": group_variants,
        # True whenever the listing does not show every ranked finding,
        # whether it was shortened by `limit` or collapsed by grouping.
        "truncated": sum(e.get("variants", 1) for e in listed) < len(ranked),
        "limitations": list(TRIAGE_LIMITATIONS),
    }


def _equation(discovery: dict[str, Any]) -> str:
    """The reaction as text, from a serialized `Discovery`. Reactants and
    products are sorted, matching the deduplication key: A + B and B + A
    are one finding, so neither ordering is the real one."""
    return "{} -> {}".format(
        " + ".join(sorted(m["canonical_smiles"]
                          for m in discovery["reactants"])),
        " + ".join(sorted(m["canonical_smiles"]
                          for m in discovery["products"])),
    )


def _finding_lines(position: int, finding: dict[str, Any]) -> list[str]:
    """One listed finding as text: the equation, then what is known about
    it and what it failed. Split out of `render_report` to keep that
    function under the complexity ratchet."""
    discovery = finding["discovery"]
    lines = [
        f"  {position:>3}. {finding['score']:.2f}  "
        f"{discovery['template_name']}  {_equation(discovery)}"
    ]
    known = {s: n for s, n in discovery.get("cas", {}).items() if n}
    if known:
        lines.append("       CAS: "
                     + ", ".join(f"{s} {n}" for s, n in sorted(known.items())))
    for s, t in sorted(discovery.get("cas_tautomers", {}).items()):
        lines.append(f"       tautomer: {s} is a tautomer of {t['smiles']} "
                     f"(CAS {t['cas']}); it has no number of its own")
    if finding.get("variants", 1) > 1:
        # Same reactants, same template, a different hydroxyl or ring
        # position each time. Said once rather than listed.
        lines.append(f"       {finding['variants'] - 1} further product"
                     f"{'s' if finding['variants'] > 2 else ''} from these "
                     f"reactants, differing only in which position reacted")
    lines.append("       unmet: " + (", ".join(finding["unmet"]) or "none"))
    for smiles, names in sorted(finding["concerns"].items()):
        lines.append(f"       concern: {smiles} {', '.join(names)}")
    if finding.get("proton_transfer"):
        lines.append("       " + _transfer_line(finding["proton_transfer"]))
    return lines


def render_report(report: dict[str, Any]) -> str:
    """Render a `triage_report` as text, limitations first.

    First because they are the part a reader skips, and the part that says
    what the list below is not.
    """
    lines = ["chemtrans triage report", "=" * 23, "", "Limitations"]
    lines += [f"  - {text}" for text in report["limitations"]]
    lines += [
        "",
        f"{report['total']} findings, {report['ranked']} ranked, "
        f"{report['set_aside_invalid']} set aside as invalid.",
        "",
        "Criteria, and how many ranked findings meet each:",
    ]
    for name, description in report["criteria"].items():
        lines.append(f"  {report['met_counts'][name]:>5}  {name} "
                     f"-- {description}")
    lines += ["", "Findings, in reading order:"]
    for position, finding in enumerate(report["findings"], start=1):
        lines += _finding_lines(position, finding)
    if report["truncated"]:
        shown = sum(f.get("variants", 1) for f in report["findings"])
        lines.append(f"  ... {report['ranked'] - shown} "
                     f"more ranked findings not listed.")
    return "\n".join(lines) + "\n"
