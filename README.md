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
pytest -q --timeout=15
```

Tests requiring RDKit are skipped when it is unavailable. The per-test timeout
needs `pytest-timeout`, which is in the `dev` extra; plain `pytest -q` also
works.

CI runs the suite on Python 3.10, 3.11 and 3.12, plus the example script and
the CLI, in `.github/workflows/tests.yml`.

## Known-reaction tests

`tests/test_known_reactions.py` checks the engine against textbook organic
reactions -- Fischer esterification, amide condensation, Diels-Alder, Williamson
ether synthesis, Suzuki coupling, ester hydrolysis and ketone reduction -- in
both the forward and, where a reverse template is curated, the retrosynthetic
direction. Expected products were confirmed against RDKit, not asserted from
memory.

`tests/test_gold_chloride.py` covers gold chloride chemistry, as a deliberate
stress test of chemistry this engine is *not* built for. Dissolving gold in
aqua regia is a four-electron redox process, and a reaction SMARTS is a graph
edit with no notion of oxidation state, so the engine can at best reproduce the
product's connectivity.

Both files end with tests that pin down limitations rather than hide them:
regioselectivity is not modelled, a graph match does not imply feasibility, and
notably `validation.valid` means only that RDKit could sanitize the graph -- a
charge-broken product set passes it. One further limitation is recorded there
as an executable test:

- Templates that map hydrogen atoms never match, because the parser keeps
  hydrogens implicit and the engine does not add them. Proton transfers are out
  of reach for the current template format.

## Atom accounting

`atom_inventory` counts every element across a list of molecules, hydrogen
included, whether a SMILES leaves hydrogen implicit (`Cl` for HCl) or writes it
as an atom (`[H+]`). Counts agree with RDKit's own molecular formula, so the
two sides of an equation can be compared even when they spell hydrogen
differently:

```python
from chemtrans.chemistry import atom_inventory, parse_molecule

lhs = ["[Au]", "O[N+](=O)[O-]", "Cl", "Cl", "Cl", "Cl"]
rhs = ["[H+].Cl[Au-](Cl)(Cl)Cl", "[N]=O", "O", "O"]
atom_inventory([parse_molecule(s) for s in lhs]) \
    == atom_inventory([parse_molecule(s) for s in rhs])   # True
```

A balanced inventory means the atoms match. It says nothing about charge
balance, oxidation state, or whether the transformation is chemically real.

## Formal specification

`specs/` holds a TLA+ model of the bounded retrosynthesis search in
`ChemTransEngine.synthesize`. Chemistry is abstracted away: molecules are
opaque identities and a reverse template is an uninterpreted relation from a
product to a sequence of precursors. What the model covers is the search's
control structure -- the FIFO frontier queue, the node budget, the order of the
checks after a pop, the multiset `visited` key, and the no-op guard.

Checked properties:

- `NodesBounded`, `RoutesBounded` -- the `max_nodes` and `top_k` budgets hold;
- `DepthBounded`, `RouteDepthSound` -- no state is enqueued past `max_steps`,
  and a route's step count equals the depth it was found at;
- `RouteComplete` -- a route is recorded only when *every* molecule left on its
  frontier is a starting material, so a disconnection into two fragments must
  have resolved both;
- `Termination` -- the search always stops, including with cyclic reverse
  rules, where it is the node budget that makes it stop.

`MCRetrosynthesis.tla` is the finite instance CI checks. Its rule set is chosen
to exercise the awkward cases (a two-fragment disconnection, a cycle, a
duplicate precursor, a self-edge, a dead end), not to be chemically meaningful.

```bash
curl -fsSLO https://github.com/tlaplus/tlaplus/releases/download/v1.7.4/tla2tools.jar
cd specs && java -XX:+UseParallelGC -cp ../tla2tools.jar tlc2.TLC \
    -workers auto -cleanup MCRetrosynthesis
```

The model is a statement about the search loop, not about the chemistry. It
cannot tell you that a route is chemically sound; it tells you the loop does
not lose a fragment, exceed its budgets, or fail to terminate.
