from __future__ import annotations

from collections import deque
from itertools import combinations
from .chemistry import parse_molecule, execute_reaction, validate_molecules
from .models import (
    Molecule, ReactionTemplate, ProductPrediction, SynthesisRoute, ReactionStep,
)


class ChemTransEngine:
    """Template-driven forward predictor and bounded retrosynthesis prototype."""

    def __init__(self, templates: list[ReactionTemplate] | None = None):
        self._templates: dict[str, ReactionTemplate] = {}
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
            if template.reverse_smarts:
                rev = rdChemReactions.ReactionFromSmarts(template.reverse_smarts)
                if rev is None:
                    raise ValueError("RDKit could not parse reverse SMARTS")
        except ImportError as exc:
            raise RuntimeError("RDKit is required to register reaction templates") from exc
        self._templates[template.name] = template

    def molecule(self, smiles: str) -> Molecule:
        return parse_molecule(smiles)

    def predict(self, reactants: list[str], top_k: int = 20) -> list[ProductPrediction]:
        if top_k < 1:
            raise ValueError("top_k must be >= 1")
        molecules = [parse_molecule(s) for s in reactants]
        # A template application must not change total formal charge. Carry
        # the reactants' charge through so the product set can be checked
        # against it; the products alone say nothing about what it should be.
        reactant_charge = sum(
            0 if m.formal_charge is None else m.formal_charge for m in molecules
        )
        predictions: list[ProductPrediction] = []
        for template in self._templates.values():
            try:
                product_sets = execute_reaction(template.reaction_smarts, molecules)
            except Exception:
                continue
            for products in product_sets:
                validation = validate_molecules(
                    products, expected_charge=reactant_charge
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
                    warnings=[
                        "Route is template-derived and requires expert review.",
                        "Starting-material matching uses exact canonical SMILES.",
                        "No yield, selectivity, workup, or condition feasibility is inferred.",
                    ],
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
                if not template.reversible or not template.reverse_smarts:
                    continue
                try:
                    precursor_sets = execute_reaction(
                        template.reverse_smarts, [current], max_products=50
                    )
                except Exception:
                    continue

                for precursors in precursor_sets:
                    if not precursors:
                        continue
                    # Avoid no-op and runaway expansions.
                    if len(precursors) == 1 and (
                        precursors[0].canonical_smiles == current.canonical_smiles
                    ):
                        continue
                    new_frontier = list(frontier)
                    idx = next(
                        i for i, m in enumerate(new_frontier)
                        if m.canonical_smiles == current.canonical_smiles
                    )
                    new_frontier.pop(idx)
                    new_frontier.extend(precursors)
                    step = ReactionStep(
                        template_name=template.name,
                        reaction_class=template.reaction_class,
                        reactants=list(precursors),
                        products=[current],
                        confidence=template.confidence,
                        evidence=template.evidence,
                        conditions=dict(template.conditions),
                    )
                    queue.append((new_frontier, reverse_steps + [step], depth + 1))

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
