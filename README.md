# ChemTrans — molecular transformation & synthesis planning

ChemTrans is an extensible Python framework for:
- forward reaction enumeration (`A + B -> products`);
- target-driven retrosynthesis (`available starting materials -> target`);
- reaction-template management using RDKit reaction SMARTS;
- molecular validation, atom accounting, route search, and provenance.

## Important scope and limitations

This is a **research prototype**, not an autonomous laboratory chemist. A reaction SMARTS match establishes that a graph transformation can be applied; it does not establish that the reaction occurs, is selective, safe, or experimentally reproducible. Predictions are hypotheses until supported by experimental literature or validated data.

The first release deliberately does not invent reagents, temperatures, solvents, yields, or procedures. Reaction conditions and evidence must be supplied by a curated template or external dataset. Broad inorganic and organometallic coverage is limited by the representation and sanitization capabilities of RDKit; unsupported valence/coordination chemistry is reported rather than silently accepted.

Do not use the engine to plan or optimize production of explosives, chemical weapons, toxic agents, illicit drugs, or other harmful substances. Any future hazard screening must be treated as a conservative warning layer, not a guarantee of safety.

## Install

```bash
python -m venv .venv
. .venv/bin/activate
pip install -e ".[chemistry,dev]"
```

RDKit is optional at import time, but required for SMILES parsing and reaction execution.

## Quick start

```python
from chemtrans import ChemTransEngine, ReactionTemplate

engine = ChemTransEngine()

# Register curated reaction SMARTS. SMARTS and conditions must be reviewed
# by a qualified chemist before being used for decision-making.
engine.register_template(ReactionTemplate(
    name="example_transformation",
    reaction_smarts="[C:1]=[C:2]>>[C:1]-[C:2]",
    reaction_class="illustrative_graph_edit",
    reversible=False,
    evidence="user_supplied",
    confidence=0.1,
    notes="Illustrative only: this edit is not a complete chemical reaction."
))

# Forward enumeration
result = engine.predict(["C=C"], top_k=10)

# Retrosynthesis: searches registered reverse-enabled templates.
routes = engine.synthesize(
    starting_materials=["C=C"],
    target="CC",
    max_steps=3,
    top_k=5,
)
```

The illustrative template above is intentionally chemically incomplete. It demonstrates API wiring, not a recommended reaction.

## Architecture

```text
SMILES / SDF / InChI
        |
Molecular adapter (RDKit)
        |
Canonical molecular records
        |
+----------------------+----------------------+
| Forward enumerator   | Retrosynthesis search |
| apply templates      | reverse templates    |
+----------------------+----------------------+
        |
Candidate / route validator
        |
Atom mapping, graph checks, provenance, evidence
        |
JSON / Python API / CLI
```

## Reaction template format

A template contains:
- `reaction_smarts`: RDKit reaction SMARTS;
- `reaction_class`: human-readable transformation family;
- `reversible`: whether a reverse search rule is explicitly available;
- `reverse_smarts`: optional curated reverse SMARTS;
- `evidence`: `user_supplied`, `literature`, `dataset`, or `hypothesis`;
- `confidence`: a bookkeeping score in `[0, 1]`, **not a calibrated probability**;
- `conditions`: optional structured metadata, never inferred.

A reverse reaction should be curated explicitly. Automatically reversing arbitrary SMARTS is unsafe and often chemically invalid.

## Tests

```bash
pytest -q
```

Tests requiring RDKit are skipped when it is unavailable.
