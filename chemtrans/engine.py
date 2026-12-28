from __future__ import annotations

from collections import deque
from dataclasses import replace
from itertools import product

from .chemistry import (
    atom_inventory,
    execute_reaction,
    parse_molecule,
    validate_molecules,
)
from .models import (
    Molecule,
    ProductPrediction,
    ReactionStep,
    ReactionTemplate,
    SynthesisRoute,
    TemplateFailure,
)


class ChemTransEngine:
    """Template-driven forward predictor and bounded retrosynthesis prototype."""

    #: Largest reverse-template arity the retrosynthesis search will try.
    #: Candidate reactant tuples grow as pool**arity, so this is a brake on
    #: the search, not a statement about chemistry.
    MAX_REVERSE_ARITY = 3

    def __init__(self, templates: list[ReactionTemplate] | None = None):
        self._templates: dict[str, ReactionTemplate] = {}
        #: template name -> number of molecules its reverse SMARTS consumes
        self._reverse_arity: dict[str, int] = {}
        for template in templates or []:
            self.register_template(template)

    @property
    def templates(self) -> tuple[ReactionTemplate, ...]:
        return tuple(self._templates.values())

    def register_template(self, template: ReactionTemplate) -> None:
        if template.name in self._templates:
            raise ValueError(f"Duplicate template name: {template.name}")
        # Validate SMARTS at registration, not halfway through a search.
        try:
            from rdkit.Chem import rdChemReactions

            from .chemistry import require_rdkit
            require_rdkit()
            rxn = rdChemReactions.ReactionFromSmarts(template.reaction_smarts)
            if rxn is None:
                raise ValueError("RDKit could not parse reaction SMARTS")
            backward = template.reverse_smarts or template.disconnection_smarts
            if backward:
                rev = rdChemReactions.ReactionFromSmarts(backward)
                if rev is None:
                    raise ValueError(
                        "RDKit could not parse "
                        + ("reverse" if template.reverse_smarts
                           else "disconnection")
                        + " SMARTS")
                # Cache here rather than re-parsing inside the search loop.
                self._reverse_arity[template.name] = rev.GetNumReactantTemplates()
                if template.disconnection_smarts and \
                        self._reverse_arity[template.name] != 1:
                    # A disconnection consumes the target alone; anything
                    # wider needs the forward template's other products in
                    # the frontier, which is what a reverse is for.
                    raise ValueError(
                        f"{template.name}: a disconnection must consume one "
                        f"molecule, not "
                        f"{self._reverse_arity[template.name]}")
        except ImportError as exc:
            raise RuntimeError("RDKit is required to register reaction templates") from exc
        self._templates[template.name] = template

    def molecule(self, smiles: str) -> Molecule:
        return parse_molecule(smiles)

    def predict(self, reactants: list[str], top_k: int = 20,
                failures: list[TemplateFailure] | None = None
                ) -> list[ProductPrediction]:
        """Apply every template to one reactant set.

        Pass a list as `failures` to be told which templates matched and
        then produced something unusable. Without it, a template that fires
        and builds an impossible molecule is indistinguishable from one that
        never matched: both contribute nothing to the result. See
        `diagnose` for the convenient form.
        """
        if top_k < 1:
            raise ValueError("top_k must be >= 1")
        molecules = [parse_molecule(s) for s in reactants]
        # A template application must not change total formal charge. Carry
        # the reactants' charge through so the product set can be checked
        # against it; the products alone say nothing about what it should be.
        reactant_charge = sum(
            0 if m.formal_charge is None else m.formal_charge for m in molecules
        )
        # Likewise the element counts: a product set cannot say on its own
        # which atoms it ought to have contained.
        reactant_atoms = atom_inventory(molecules)
        predictions: list[ProductPrediction] = []
        for template in self._templates.values():
            local_failures: list[TemplateFailure] = []
            try:
                product_sets = execute_reaction(
                    template.reaction_smarts, molecules,
                    failures=local_failures,
                )
            except Exception as exc:
                if failures is not None:
                    failures.append(TemplateFailure(
                        template_name=template.name,
                        stage="reaction_setup",
                        detail=f"{type(exc).__name__}: {exc}",
                    ))
                continue
            if failures is not None:
                failures.extend(
                    replace(f, template_name=template.name)
                    for f in local_failures
                )
            for products in product_sets:
                validation = validate_molecules(
                    products,
                    expected_charge=reactant_charge,
                    expected_atoms=reactant_atoms,
                )
                predictions.append(ProductPrediction(
                    products=products,
                    template_name=template.name,
                    reaction_class=template.reaction_class,
                    confidence=template.confidence,
                    evidence=template.evidence,
                    conditions=dict(template.conditions),
                    validation=validation,
                    warnings=[
                        "Template application is a graph-level hypothesis, not proof of reaction feasibility.",
                        *(template.notes.splitlines() if template.notes else []),
                    ],
                ))
        predictions.sort(key=lambda p: (p.confidence, p.evidence != "hypothesis"), reverse=True)
        return predictions[:top_k]


    def synthesize(self, starting_materials: list[str], target: str,
                   max_steps: int = 5, top_k: int = 10,
                   max_nodes: int = 500) -> list[SynthesisRoute]:
        """Backward breadth-first search using explicitly curated reverse SMARTS.

        A search state contains the complete unresolved precursor frontier.
        This is important: a disconnection that produces two fragments must
        retain and resolve both fragments before a route is called complete.
        """
        if max_steps < 1 or top_k < 1 or max_nodes < 1:
            raise ValueError("max_steps, top_k, and max_nodes must be positive")
        start = [parse_molecule(s) for s in starting_materials]
        target_mol = parse_molecule(target)
        available = {m.canonical_smiles: m for m in start}

        # (unresolved frontier, reverse-ordered forward steps, disconnection depth)
        queue = deque([([target_mol], [], 0)])
        routes: list[SynthesisRoute] = []
        visited: set[tuple[tuple[str, ...], int]] = set()
        nodes = 0

        while queue and nodes < max_nodes and len(routes) < top_k * 4:
            frontier, reverse_steps, depth = queue.popleft()
            nodes += 1
            unresolved = [m for m in frontier if m.canonical_smiles not in available]

            if not unresolved:
                forward_steps = list(reversed(reverse_steps))
                used_keys = {
                    m.canonical_smiles
                    for m in frontier
                    if m.canonical_smiles in available
                }
                used = [available[k] for k in sorted(used_keys)]
                score = 1.0
                for step in forward_steps:
                    score *= max(step.confidence, 0.01)
                routes.append(SynthesisRoute(
                    target=target_mol,
                    steps=forward_steps,
                    starting_materials=used,
                    score=score,
                    complete=True,
                    warnings=self._route_warnings(forward_steps),
                ))
                continue

            if depth >= max_steps:
                continue

            state_key = (
                tuple(sorted(m.canonical_smiles for m in frontier)),
                depth,
            )
            if state_key in visited:
                continue
            visited.add(state_key)

            current = unresolved[0]
            for template in self._templates.values():
                backward, rule = self._backward_rule(template)
                if backward is None:
                    continue
                arity = self._reverse_arity.get(template.name, 1)
                if arity < 1 or arity > self.MAX_REVERSE_ARITY:
                    continue

                for consumed in self._reverse_reactant_sets(frontier, current, arity):
                    try:
                        precursor_sets = execute_reaction(
                            backward, list(consumed), max_products=50
                        )
                    except Exception:
                        continue

                    for precursors in precursor_sets:
                        if not precursors:
                            continue
                        # Avoid no-op and runaway expansions: a disconnection
                        # that gives back exactly what it consumed.
                        if sorted(m.canonical_smiles for m in precursors) == sorted(
                            m.canonical_smiles for m in consumed
                        ):
                            continue
                        new_frontier = self._without(frontier, consumed)
                        new_frontier.extend(precursors)
                        step = ReactionStep(
                            template_name=template.name,
                            reaction_class=template.reaction_class,
                            reactants=list(precursors),
                            products=list(consumed),
                            confidence=template.confidence,
                            evidence=template.evidence,
                            conditions=dict(template.conditions),
                            rule=rule,
                        )
                        queue.append(
                            (new_frontier, reverse_steps + [step], depth + 1)
                        )

        # De-duplicate equivalent routes.
        unique = {}
        for route in routes:
            key = (
                tuple(sorted(m.canonical_smiles for m in route.starting_materials)),
                tuple(
                    (s.template_name,
                     tuple(sorted(m.canonical_smiles for m in s.reactants)))
                    for s in route.steps
                ),
            )
            unique.setdefault(key, route)
        return sorted(
            unique.values(),
            key=lambda r: (r.score, -len(r.steps)),
            reverse=True,
        )[:top_k]

    @staticmethod
    def _backward_rule(template) -> tuple[str | None, str]:
        """The SMARTS the backward search may apply to this template, and
        what using it means.

        A reverse is a claim the reaction runs backwards and is gated on
        `reversible`; a disconnection is a planning rule and is not. The
        models refuse a template carrying both, so the order here settles
        nothing but reads in the order of strength.
        """
        if template.reversible and template.reverse_smarts:
            return template.reverse_smarts, "reverse"
        if template.disconnection_smarts:
            return template.disconnection_smarts, "disconnection"
        return None, ""

    @staticmethod
    def _route_warnings(steps: list[ReactionStep]) -> list[str]:
        """What the caller is owed about this route.

        A disconnection-derived step carries one more caveat than a reverse
        one: the rule says a forward reaction of that template would give
        the target, and nothing about the reverse running at all.
        """
        warnings = [
            "Route is template-derived and requires expert review.",
            "Starting-material matching uses exact canonical SMILES.",
            "No yield, selectivity, workup, or condition feasibility is inferred.",
        ]
        planned = sorted({s.template_name for s in steps
                          if s.rule == "disconnection"})
        if planned:
            warnings.append(
                "Reached by retrosynthetic disconnection, which claims a "
                "forward route and not that the reaction reverses: "
                + ", ".join(planned) + ".")
        return warnings

    def _reverse_reactant_sets(self, frontier: list[Molecule],
                               current: Molecule, arity: int):
        """Ordered reactant tuples to try against a reverse template.

        A reverse template of arity 1 is handed the molecule being expanded,
        which is the whole story for most disconnections. Above that it needs
        several molecules at once -- reversing a reaction that produced two
        things consumes both -- so tuples are drawn from the molecules on the
        frontier, and every tuple must contain `current` so that expanding
        this molecule is what the step actually does.

        Repetition is allowed. A disconnection taking two equivalents of one
        molecule (2 NH3 from the Haber equilibrium, or any dimerisation) is
        then reachable from a frontier holding a single copy. Only one
        frontier entry is consumed in that case: retrosynthesis here plans
        connectivity, not stoichiometry, and surplus equivalents produced by
        the same step are left implicit.

        Orderings matter because a reaction SMARTS matches its reactant
        templates positionally, so permutations are yielded, not just
        combinations.
        """
        if arity == 1:
            yield (current,)
            return

        # Distinct molecules available, `current` first for determinism.
        pool: list[Molecule] = [current]
        seen = {current.canonical_smiles}
        for molecule in frontier:
            if molecule.canonical_smiles not in seen:
                seen.add(molecule.canonical_smiles)
                pool.append(molecule)

        for tuple_ in product(pool, repeat=arity):
            if any(m.canonical_smiles == current.canonical_smiles for m in tuple_):
                yield tuple_

    @staticmethod
    def _without(frontier: list[Molecule], consumed) -> list[Molecule]:
        """Frontier minus one entry per consumed molecule, where present.

        A molecule requested more times than the frontier holds it consumes
        only what is there; the rest is surplus from the same step and needs
        no separate resolution.
        """
        # One pass over the frontier: count what is wanted by canonical SMILES,
        # then take the first matching entries in frontier order. The old
        # nested scan plus pop(i) was quadratic in the frontier size.
        wanted: dict[str, int] = {}
        for molecule in consumed:
            smiles = molecule.canonical_smiles
            wanted[smiles] = wanted.get(smiles, 0) + 1
        remaining: list[Molecule] = []
        for candidate in frontier:
            smiles = candidate.canonical_smiles
            if wanted.get(smiles, 0):
                wanted[smiles] -= 1
            else:
                remaining.append(candidate)
        return remaining

    def diagnose(self, reactants: list[str], top_k: int = 20) -> dict:
        """Why did `predict` return what it returned?

        Returns the predictions alongside the templates that matched and
        then failed, which is the distinction `predict` alone cannot make:
        an empty `predictions` with an empty `failures` means nothing
        matched, while an empty `predictions` with failures listed means a
        template fired and its products could not be sanitized. The two
        call for completely different fixes and used to look identical.
        """
        failures: list[TemplateFailure] = []
        predictions = self.predict(reactants, top_k=top_k, failures=failures)
        return {
            "reactants": list(reactants),
            "predictions": predictions,
            "failures": [f.to_dict() for f in failures],
            "matched_nothing": not predictions and not failures,
            "limitations": [
                "A template that produced nothing and failed nothing simply "
                "did not match these reactants.",
                "A failure means the template matched and built a product "
                "that could not be sanitized; the SMARTS is wrong, not the "
                "reactants.",
            ],
        }

    def redox(self, reactants: list[str], products: list[str]):
        """Which atoms were oxidized and which reduced.

        A convenience over `chemtrans.oxidation.analyze_redox`, which does
        the work and documents what the answer is worth.
        """
        from .oxidation import analyze_redox
        return analyze_redox(list(reactants), list(products))

    def analyze(self, reactants: list[str], product: str) -> dict:
        """Compare a proposed product to known forward template applications."""
        target = parse_molecule(product)
        predictions = self.predict(reactants, top_k=100)
        matches = [
            p for p in predictions
            if target.canonical_smiles in {m.canonical_smiles for m in p.products}
        ]
        return {
            "target": target.to_dict(),
            "matched": bool(matches),
            "matches": [
                {
                    "template_name": p.template_name,
                    "reaction_class": p.reaction_class,
                    "confidence": p.confidence,
                    "evidence": p.evidence,
                    "conditions": p.conditions,
                } for p in matches
            ],
            "limitations": [
                "No match does not prove the reaction is impossible.",
                "A match does not establish experimental feasibility.",
                "Atom balance and reaction conditions require additional validation."
            ],
        }
