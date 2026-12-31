"""Metamorphic properties of the engine, as random cases.

Chemistry has no reference implementation to compare against, so these
checks do not ask "is this product right?" -- nothing here could answer
that. They ask the questions that have an answer independent of chemistry:
a route's steps must chain together, an enumeration that claims to discard
ordering must not depend on the order it was given, a canonical form must be
canonical, a budget must bound what it says it bounds, and a search must
return the same thing twice.

A mutator is ``fn(rng) -> check`` where ``check() -> str | None`` returns a
description of the problem, or None. Cases are rebuilt from (mutator name,
seed), so a reproducer is that pair and nothing else.
"""
from __future__ import annotations

import random
from collections.abc import Callable, Sequence
from itertools import product

from chemtrans import explore, library, triage, triage_report
from chemtrans.chemistry import parse_molecule

from .corpus import decoy_case, engine, molecules, retro_case, variant_case

Check = Callable[[], "str | None"]


def route_connectivity(rng: random.Random) -> Check:
    """Every route's steps must chain: each step's reactants are starting
    materials or something an earlier step made, and the last step makes
    the target.

    A route that fails this is not a route -- it is a set of disconnected
    reactions with the target somewhere in it. This is the frontier
    bookkeeping (`_without`, the unresolved list) checked end to end, and it
    holds whatever the chemistry is.
    """
    eng, start, target, how = retro_case(rng)
    max_steps = rng.randint(1, 3)

    def check() -> str | None:
        routes = eng.synthesize(start, target, max_steps=max_steps,
                                top_k=5, max_nodes=200)
        available = {parse_molecule(s).canonical_smiles for s in start}
        target_key = parse_molecule(target).canonical_smiles
        for route in routes:
            have = set(available)
            for i, step in enumerate(route.steps):
                missing = [m.canonical_smiles for m in step.reactants
                           if m.canonical_smiles not in have]
                if missing:
                    return (f"[{how}] step {i} ({step.template_name}) "
                            f"consumes {missing}, which no earlier step made "
                            f"and no starting material supplies")
                have.update(m.canonical_smiles for m in step.products)
            if route.steps and target_key not in have:
                return (f"[{how}] route of {len(route.steps)} steps never "
                        f"makes {target_key}")
            declared = {m.canonical_smiles for m in route.starting_materials}
            if not declared <= available:
                return (f"[{how}] route claims starting materials "
                        f"{declared - available}")
        return None

    return check


def explore_order_invariance(rng: random.Random) -> Check:
    """`explore` enumerates ordered combinations and then deduplicates them,
    so its result must not depend on the order the substrates arrived in.

    `Discovery.key` discards reactant order deliberately -- "A + B and B + A
    are one finding". That claim is only true if the enumeration really does
    cover both orders, which is what this checks.
    """
    eng = engine(rng)
    substrates = molecules(rng, rng.randint(2, 4))
    shuffled = substrates[:]
    rng.shuffle(shuffled)

    def check() -> str | None:
        first = {d.key for d in explore(eng, substrates, max_reactants=2)}
        second = {d.key for d in explore(eng, shuffled, max_reactants=2)}
        if first != second:
            only_first = sorted(str(k) for k in first - second)
            only_second = sorted(str(k) for k in second - first)
            return (f"permuting the substrates changed the findings: "
                    f"{only_first} only in one order, {only_second} only in "
                    f"the other")
        return None

    return check


def explore_reports_every_distinct_application(rng: random.Random) -> Check:
    """What `explore` returns must be exactly the distinct applications its
    own enumeration produces -- nothing dropped, nothing invented.

    Every other property here compares `explore` against itself, so the
    deduplication key could lose a whole component and no property would
    notice: both sides of the comparison would lose it together. This one
    enumerates the combinations independently, applies the engine with
    `predict`, and builds the identity out of the finding's own fields
    rather than out of `Discovery.key`.

    It mirrors `record()`: the pool is the substrates deduplicated by
    canonical SMILES, `per_combination` is the `top_k` handed to `predict`,
    and a template whose products are its reactants did nothing. `guided` is
    off, because the second pass enumerates from the templates' own reactant
    patterns rather than from the combinations, and reproducing that here
    would be reproducing the thing under test.

    A third of the cases are a regiochemistry case, where one template and
    one reactant set give several distinct product sets. That is the only
    input where the product half of the key carries any information, and
    over 40 random corpus cases it never came up.
    """
    if rng.random() < 0.34:
        eng, substrates = variant_case(rng)
        max_reactants = 2
    else:
        eng = engine(rng)
        substrates = molecules(rng, rng.randint(1, 3))
        max_reactants = rng.randint(1, 2)

    def identity(template_name: str, reactants: Sequence, products: Sequence
                 ) -> tuple:
        return (template_name,
                tuple(sorted(m.canonical_smiles for m in reactants)),
                tuple(sorted(m.canonical_smiles for m in products)))

    def check() -> str | None:
        pool: list = []
        seen: set[str] = set()
        for smiles in substrates:
            molecule = parse_molecule(smiles)
            if molecule.canonical_smiles not in seen:
                seen.add(molecule.canonical_smiles)
                pool.append(molecule)

        expected = set()
        for n in range(1, max_reactants + 1):
            for combination in product(pool, repeat=n):
                reactants = [m.canonical_smiles for m in combination]
                for prediction in eng.predict(reactants, top_k=50):
                    if sorted(m.canonical_smiles
                              for m in prediction.products) == sorted(reactants):
                        continue
                    expected.add(identity(prediction.template_name,
                                          combination, prediction.products))

        found = explore(eng, substrates, max_reactants=max_reactants,
                        require_valid=False, guided=False)
        actual = {identity(d.template_name, d.reactants, d.products)
                  for d in found}
        if len(actual) != len(found):
            return (f"{len(found)} findings collapse into {len(actual)} "
                    f"distinct applications: a finding was reported twice")
        if actual != expected:
            dropped = sorted(str(k) for k in expected - actual)
            invented = sorted(str(k) for k in actual - expected)
            return (f"explore dropped {dropped} and invented {invented} "
                    f"over {substrates} at max_reactants={max_reactants}")
        return None

    return check


def canonicalization_is_idempotent(rng: random.Random) -> Check:
    """Re-parsing a canonical SMILES must give the same canonical SMILES.

    Everything that identifies a molecule in this codebase -- the visited
    key, the starting-material lookup, the discovery key, route
    deduplication -- is a canonical SMILES string compared with `==`. If
    canonicalization were not a fixed point, every one of those would
    silently miss matches.
    """
    eng = engine(rng)
    substrates = molecules(rng, rng.randint(1, 3))

    def check() -> str | None:
        produced = [m for d in explore(eng, substrates, max_reactants=2,
                                       require_valid=False)
                    for m in d.products]
        for molecule in [parse_molecule(s) for s in substrates] + produced:
            again = parse_molecule(molecule.canonical_smiles)
            if again.canonical_smiles != molecule.canonical_smiles:
                return (f"{molecule.canonical_smiles} re-parses as "
                        f"{again.canonical_smiles}")
            if again.formula != molecule.formula:
                return (f"{molecule.canonical_smiles} re-parses with formula "
                        f"{again.formula}, was {molecule.formula}")
        return None

    return check


def budgets_bound_what_they_say(rng: random.Random) -> Check:
    """`top_k` caps results, `max_nodes` caps work, and lowering the node
    budget never produces MORE routes.

    The monotonicity half is the interesting one: it fails if a budget is
    spent somewhere other than where it is counted, which is exactly the
    mistake the TLA+ model's NodesBounded invariant exists for.

    Monotonicity alone does not catch a node budget that is simply ignored:
    both searches then explore everything and agree. So the starved case is
    checked too -- one node is one pop of the initial frontier, which can
    resolve nothing that was not a starting material already.
    """
    eng, start, target, how = retro_case(rng)
    top_k = rng.randint(1, 4)
    generous, tight = 200, rng.randint(1, 20)

    def check() -> str | None:
        wide = eng.synthesize(start, target, max_steps=3, top_k=top_k,
                              max_nodes=generous)
        if len(wide) > top_k:
            return f"[{how}] top_k={top_k} returned {len(wide)} routes"
        # A cap that binds: asking for one route must return one, however
        # many there are. `top_k` above is usually larger than the number of
        # routes, so on its own it caps nothing.
        capped = eng.synthesize(start, target, max_steps=3, top_k=1,
                                max_nodes=generous)
        if len(capped) > 1:
            return f"[{how}] top_k=1 returned {len(capped)} routes"
        narrow = eng.synthesize(start, target, max_steps=3, top_k=top_k,
                                max_nodes=tight)
        if len(narrow) > len(wide):
            return (f"[{how}] max_nodes={tight} found {len(narrow)} routes "
                    f"where max_nodes={generous} found {len(wide)}")
        starved = eng.synthesize(start, target, max_steps=3, top_k=top_k,
                                 max_nodes=1)
        available = {parse_molecule(s).canonical_smiles for s in start}
        if starved and parse_molecule(target).canonical_smiles not in available:
            return (f"[{how}] max_nodes=1 found {len(starved)} routes to a "
                    f"target that is not a starting material")
        predictions = eng.predict(molecules(rng, 2), top_k=top_k)
        if len(predictions) > top_k:
            return f"predict(top_k={top_k}) returned {len(predictions)}"
        return None

    return check


def search_is_deterministic(rng: random.Random) -> Check:
    """The same question asked twice gets the same answer.

    Route order comes out of a sort over floating-point scores and a
    dictionary built from set iteration; either can turn into a run-to-run
    difference that no test asserting "some route exists" would notice.
    """
    eng, start, target, how = retro_case(rng)

    def check() -> str | None:
        def fingerprint():
            return [
                (r.score,
                 tuple(m.canonical_smiles for m in r.starting_materials),
                 tuple((s.template_name,
                        tuple(m.canonical_smiles for m in s.reactants))
                       for s in r.steps))
                for r in eng.synthesize(start, target, max_steps=3, top_k=5)
            ]

        first, second = fingerprint(), fingerprint()
        if first != second:
            return (f"[{how}] two identical searches differed: "
                    f"{first} vs {second}")
        return None

    return check


def _verdict_contradiction(report) -> str | None:
    """Whether `valid` disagrees with the checks it is derived from.

    `valid` is derived from three things and only those: sanitization,
    charge conservation, and no atoms appearing.
    """
    failed = {name for name, ok in report.checks.items() if not ok}
    governing = {"rdkit_parse_and_sanitize", "charge_conserved",
                 "no_atoms_created"} & failed

    if report.valid and governing:
        return f"valid report with failing checks {sorted(governing)}"
    if not report.valid and not (failed or report.errors):
        return "invalid report that names no failing check and no error"
    return None


def _atom_delta_contradiction(report) -> str | None:
    """Whether the atom delta disagrees with what was said about it.

    Atoms going MISSING is a warning by design -- a template may omit a
    spectator or leaving group -- while atoms APPEARING is an error and
    invalidates the report. The asymmetry is pinned here rather than
    assumed away, and each direction has to be said somewhere.
    """
    if not report.atom_delta:
        return None

    appeared = {el: n for el, n in report.atom_delta.items() if n > 0}
    lost = {el: -n for el, n in report.atom_delta.items() if n < 0}

    if report.valid and appeared:
        return f"valid report with atoms appeared {appeared}"
    if report.checks.get("atoms_conserved") is not False:
        return (f"atom delta {report.atom_delta} but atoms_conserved is "
                f"{report.checks.get('atoms_conserved')!r}")
    if appeared and not any("appeared" in e for e in report.errors):
        return f"atoms appeared {appeared} with no error saying so"
    if lost and not any("unaccounted" in w for w in report.warnings):
        return f"atoms lost {lost} with no warning saying so"
    return None


def validation_reports_agree_with_themselves(rng: random.Random) -> Check:
    """A validation report must not contradict itself.

    `valid` is a derived field, so a report that claims it while carrying a
    failing check is how a broken template reaches a caller unannounced.
    `_verdict_contradiction` and `_atom_delta_contradiction` say what counts
    as a contradiction.

    Half the cases carry a decoy and the substrate it fires on, because a
    contradiction needs a failing report and the curated library produces
    none: 60 seeds over the corpus returned 12 findings and not one that
    failed a check. The other half is the control -- a sound library must
    not produce a contradiction either.
    """
    if rng.random() < 0.5:
        eng, substrates = decoy_case(rng)
    else:
        eng, substrates = engine(rng), molecules(rng, rng.randint(1, 3))

    def check() -> str | None:
        for discovery in explore(eng, substrates, max_reactants=2,
                                 require_valid=False):
            report = discovery.validation
            problem = (_verdict_contradiction(report)
                       or _atom_delta_contradiction(report))
            if problem:
                return problem
        return None

    return check


def inert_substrates_yield_nothing(rng: random.Random) -> Check:
    """Saturated hydrocarbons and perfluorocarbons match no curated
    template, so a run over them must come back empty.

    The control for every "explore found something" case: a template library
    that fires on methane is matching on something other than what its
    SMARTS says.
    """
    eng = engine(rng, size=len(library.standard_templates()))
    substrates = molecules(rng, rng.randint(1, 3), pool=["C", "CC", "FC(F)(F)F"])

    def check() -> str | None:
        found = explore(eng, substrates, max_reactants=2)
        if found:
            return (f"{substrates} produced {[d.template_name for d in found]}, "
                    f"expected nothing")
        return None

    return check


def triage_is_a_stable_order_over_findings(rng: random.Random) -> Check:
    """`triage` claims a reading order that does not reshuffle between runs,
    and a report whose counts describe that order.

    Both are answerable without chemistry. The order must not depend on the
    order the findings arrived in -- ties are broken by confidence and then
    the deduplication key for exactly that reason -- and every ranked
    finding plus every one set aside as invalid must account for the total.

    An unlimited report must also account for every ranked finding, which
    is not the same as listing one entry each: the listing groups a
    reactant set's regiochemical variants and carries `variants` to say how
    many it stands for. This asked for one entry per finding until the
    grouping landed, and passed only because no seed in that campaign
    produced a reactant set with more than one outcome. Both forms are
    checked here now, so neither can drop a finding quietly.
    """
    eng = engine(rng)
    substrates = molecules(rng, rng.randint(2, 4))

    def check() -> str | None:
        found = explore(eng, substrates, max_reactants=2,
                        require_valid=False)
        shuffled = found[:]
        rng.shuffle(shuffled)
        first = [t.discovery.key for t in triage(found)]
        second = [t.discovery.key for t in triage(shuffled)]
        if first != second:
            return (f"permuting the findings changed the reading order: "
                    f"{[str(k) for k in first]} became "
                    f"{[str(k) for k in second]}")
        report = triage_report(found, limit=None)
        if report["ranked"] + report["set_aside_invalid"] != report["total"]:
            return (f"the counts do not account for the findings: "
                    f"{report['ranked']} ranked + "
                    f"{report['set_aside_invalid']} set aside != "
                    f"{report['total']} total")
        listed = sum(f.get("variants", 1) for f in report["findings"])
        if listed != report["ranked"]:
            return (f"an unlimited grouped report accounted for {listed} "
                    f"of {report['ranked']} ranked findings")
        if len(report["findings"]) > report["ranked"]:
            return (f"grouping invented entries: {len(report['findings'])} "
                    f"for {report['ranked']} ranked findings")
        flat = triage_report(found, limit=None, group_variants=False)
        if len(flat["findings"]) != flat["ranked"]:
            return (f"an unlimited ungrouped report listed "
                    f"{len(flat['findings'])} of {flat['ranked']} ranked "
                    f"findings")
        return None

    return check


MUTATORS: dict[str, Callable[[random.Random], Check]] = {
    "route_connectivity": route_connectivity,
    "explore_order_invariance": explore_order_invariance,
    "explore_reports_every_distinct_application":
        explore_reports_every_distinct_application,
    "canonicalization_is_idempotent": canonicalization_is_idempotent,
    "budgets_bound_what_they_say": budgets_bound_what_they_say,
    "search_is_deterministic": search_is_deterministic,
    "validation_reports_agree_with_themselves": validation_reports_agree_with_themselves,
    "inert_substrates_yield_nothing": inert_substrates_yield_nothing,
    "triage_is_a_stable_order_over_findings": triage_is_a_stable_order_over_findings,
}
