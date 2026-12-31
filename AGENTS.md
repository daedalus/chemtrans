# AGENTS.md — chemtrans

`chemtrans` applies curated reaction SMARTS forwards (`predict`), backwards
(`synthesize`), and over a shelf of substrates (`explore`), then checks what
comes out: RDKit sanitization, charge conservation, atom accounting.
`specs/` holds TLA+ models of the search loop and the decoys that keep them
honest.

**What this package does not do.** A template match is a graph-level
hypothesis. Nothing here establishes that a reaction occurs, is selective,
or is safe. Every user-facing claim stays inside what README
§"Important scope and limitations" says, and that section is load-bearing:
if a change makes it untrue, the change is wrong, not the section.

## References (read on demand)

| File | Open when |
|------|-----------|
| `README.md` | Changing the API, the CLI, or what is claimed about a result. |
| `specs/Retrosynthesis.tla` | Touching `synthesize`, its budget, or its visited key. |
| `chemtrans/library.py` | Adding or changing a template, a known reaction, or a decoy. |
| `tools/spec_coverage.py` | Asking what is formally modelled and what is not. |
| `tools/fuzzkit/sabotage.py` | Adding or changing a metamorphic property: each one needs the defect that proves it can fail. |
| `chemtrans/query.py` | Adding a table or a clause to the query language. |
| `tools/pubchem_refs.py` | Adding a molecule to `KNOWN_REACTIONS` or a shelf: `write`, then `check`. |

## Hard Rules

### Scope and conventions

1. **Always follow existing conventions.** Find the closest existing example
   and match it: where the code lives, naming, the shape of a docstring, how
   a limitation is worded. If a convention looks wrong, fix it in one place
   for everything rather than working around it locally, and say so.
2. Surgical changes. Don't touch code unrelated to the change, comments
   included.
3. `chemtrans/library.py` is the single source of truth for shipped
   chemistry. A template a caller might reuse goes there, not in a test
   file; a test file keeps only templates that exist to make one point.
4. A module takes its concern and nothing else: `chemistry.py` parses and
   validates, `engine.py` searches, `discovery.py` enumerates, `thermo.py`
   and `oxidation.py` answer their own questions. `library.py` imports the
   engine; nothing imports `library.py` but `__init__.py`.
5. Never bypass the pre-commit hooks (`--no-verify`). Fix the warnings.

### Soundness

6. Never report a result as established when it is a template application.
   The warnings on `ProductPrediction`, `SynthesisRoute` and `Discovery`
   are part of the result, not decoration.
7. `evidence="literature"` means the transformation is textbook. It does
   not mean a validated procedure backs it, and no code may treat it as if
   it did.
8. A validator may be made stricter. Making one more permissive needs a
   stated reason in the docstring and a decoy that still fails.
9. **Atoms appearing is an error; atoms going missing is a warning.** That
   asymmetry is deliberate (`validate_molecules`), and three tests depend on
   it. Changing it changes what the package claims.
10. **Run the control against itself.** When a test shows a check rejecting
    something, it must also show the same check accepting the sound version,
    and assert the control passes first. Every decoy in `library.DECOYS`
    must still be caught; every `specs/*_decoy.cfg` must still report a
    violation. An oracle that cannot fail is not an oracle.
11. **Formal models follow the code.** A change to `synthesize`'s control
    structure -- the queue, the budget, the visited key, the order of the
    checks after a pop -- updates `specs/Retrosynthesis.tla` in the same
    commit, and then: TLC passes every model cfg and reports a violation for
    every decoy cfg. Pure helpers and doc-only changes are exempt; say
    "exempt: pure function" in the commit message.
12. When a bug is fixed, ask why the TLA+ models did not find it, and either
    close that gap or write down why it cannot be closed. Two such gaps are
    recorded at the end of `Retrosynthesis.tla`; neither is a secret.

### Testing

13. Bug fix: write the test first, watch it fail, then fix it and watch it
    pass.
14. Every fixed bug gets a test named `test_regression_<brief_description>`.
    If its trigger has a shape rather than one input, also add a mutator to
    `REGRESSION_MUTATORS` in `tools/fuzzkit/regress.py`.
15. No retry-until-random-hit loops. Seed the RNG and assert the exact
    outcome; `tests/test_metamorphic.py` uses fixed seeds for this reason.
16. A test that asserts a reaction's products confirms them against RDKit,
    never from memory.
17. Think about: the empty input, one molecule, a molecule reacting with a
    second copy of itself, a template that matches and then fails to
    sanitize, a charge that cannot be written, an aromatic form, a
    stereocentre.
18. Every test cleans up after itself. `ReactionTemplate` is mutable, so
    take templates from `library.template()` / `standard_templates()`, which
    hand out fresh objects.
19. Doc-only changes (`*.md`, comments, docstrings) run no tests.

### Performance

20. The search is exponential in `max_steps` and `explore` is
    `len(substrates) ** max_reactants`. A bound that would be exceeded is
    refused with its size, never truncated silently.
21. Compile a reaction once, outside the loop that uses it; check the cheap
    thing (reactant count) before the expensive one (substructure match).
22. Keep memory bounded: no accumulating every intermediate of a search.

### Code style

23. `ruff check .` must pass. `ruff.toml` carries a per-file ratchet of the
    rules the tree broke when ruff was introduced; fixing one means deleting
    its entry in the same commit. Never add one.
24. `tools/lint_ratchet.sh {mypy|lizard}` ratchets `mypy` and
    `lizard --CCN=15` against `.github/*-baseline.txt` by identity (file +
    message, line numbers stripped): no new entries, delete fixed ones. A
    linter crash fails.
25. Formatting is **not** enforced tree-wide: `ruff format` would rewrite
    every module. Write new code already formatter-clean.
26. A short comment per block: *what* and *why*, with the concrete example
    where there is one. Say what a thing does not cover in the same breath
    as what it does.
27. Human-facing text (comments, commits, replies): as few words as
    possible. No superlatives. Give the cold hard truth.

### Process

28. Keep docs brief and current. Anything user-visible updates `README.md`.
29. Evidence over assumptions. Verification over confidence.
30. Run only the affected tests while working; the whole suite before a
    commit (it takes about three seconds).

## Workflow: finish a task

1. Make surgical changes; every fixed bug ships with a regression test.
2. `python -m pytest -q --timeout=15` — green.
3. `ruff check .`, `tools/lint_ratchet.sh mypy`, `tools/lint_ratchet.sh lizard`.
4. If `synthesize`'s control structure changed, run TLC over every model and
   every decoy cfg (Rule 11).
5. `python tools/fuzz.py --cases 100` for a change to the engine,
   `discovery`, or the validators; `python tools/metafuzz.py` as well for a
   change to a property or to what the fuzzer's cases are drawn from.
6. Update `README.md` if anything user-visible changed.
7. Commit and push.

## Workflow: add a reaction

1. Write the reaction SMARTS and confirm the products against RDKit. Not
   from memory, and not from a paper's scheme: run it.
2. Add the `ReactionTemplate` to `chemtrans/library.py` and list it in
   `_STANDARD`. Carry `evidence`, `confidence` and `notes`, and say in
   `notes` what the template does not represent (conditions, selectivity,
   stereochemistry, the catalyst).
3. Add a `KnownReaction` to `KNOWN_REACTIONS` for each reaction it is meant
   to produce. The suite replays these, so a template that quietly stops
   working fails rather than degrading.
4. Reversible? Supply `reverse_smarts`, check the reverse arity stays within
   `MAX_REVERSE_ARITY`, and say in a comment which atoms the disconnection
   does not carry back.
5. Did you get it wrong on the way? That version is a decoy: add it to
   `DECOYS` with the check that catches it and the minimal input that
   exposes it, and extend `TRIGGERS` in `tests/test_decoys.py`.
6. `python tools/fuzz.py --cases 50` — a new template changes what every
   property runs over.

## Workflow: change the search

1. Change `chemtrans/engine.py`.
2. Update `specs/Retrosynthesis.tla` to match, in the same commit.
3. `cd specs && java -cp tla2tools.jar tlc2.TLC -config MCRetrosynthesis.cfg MCRetrosynthesis`,
   then every other `*.cfg`: the model cfgs must pass, every `*_decoy.cfg`
   must report a violation.
4. If the change makes a decoy stop violating, the model no longer
   discriminates: either the decoy is now correct behaviour (say so, and
   delete it) or the properties need strengthening.
5. If the change is one the decoys would not have caught, add a switch and a
   cfg for it. Update `tools/spec_coverage.py`.

## Commands

| Command | Description |
|---------|-------------|
| `pip install -e ".[chemistry,dev,lint]"` | Everything, RDKit included |
| `python -m pytest -q --timeout=15` | The suite (~3s) |
| `ruff check .` | Lint |
| `tools/lint_ratchet.sh {mypy\|lizard}` | Type and complexity ratchets |
| `python tools/fuzz.py [--cases N] [--seed N] [--only M] [--replay M:SEED]` | Fuzz campaign |
| `python tools/metafuzz.py [--only S] [--survey]` | The properties against planted defects |
| `python tools/spec_coverage.py [--strict]` | What is formally modelled |
| `chemtrans parse CCO c1ccccc1` | CLI smoke check |
| `chemtrans explore "CC(=O)O" CCO [--json]` | Explore a shelf and print the triage report |
| `chemtrans query "SELECT ... FROM templates" [--shelf S ...] [--json]` | One SQL-like query over the library |
| `chemtrans repl [--shelf S ...]` | The interactive query shell |
| `cd specs && java -cp tla2tools.jar tlc2.TLC -config X.cfg MCRetrosynthesis` | Model-check |

## Layout

```
chemtrans/
  chemistry.py    RDKit adapter: parse, execute a reaction, validate
  models.py       the dataclasses that cross every boundary
  engine.py       predict / synthesize / diagnose / analyze
  library.py      shipped templates, KNOWN_REACTIONS, DECOYS
  discovery.py    explore / find_gaps / summarize
  oxidation.py    oxidation states and redox analysis
  organic.py      functional groups and degree of unsaturation
  sense.py        motifs that do not survive as drawn (triage's stable_products)
  inorganic.py    bond polarity, coordination number, VSEPR shape
  thermo.py       thermodynamics and kinetics from supplied data
  dilution.py     3He/4He dilution refrigerator: cooling power, phase split
  supercritical.py  pure CO2: phase, density, fugacity
  catalysis.py    catalytic cycles and turnover
  chelation.py    metal coordination
  resonance.py    resonance-form canonicalization
  query.py        the SQL-like query language over the library and a shelf
  repl.py         the interactive shell around query.py
  cli.py          entry point
specs/            TLA+ model of the search, model cfgs and decoy cfgs
tools/
  fuzz.py         fuzz campaign runner
  metafuzz.py     the properties against defects planted on purpose
  fuzzkit/        corpus, metamorphic properties, regression mutators,
                  sabotage.py (the planted defects and what must catch them)
  lint_ratchet.sh mypy / lizard baselines
  spec_coverage.py what is modelled and what is not
tests/            one file per reaction family, plus test_library,
                  test_decoys, test_metamorphic, test_validation
```
