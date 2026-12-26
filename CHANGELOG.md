# Changelog

Notable changes, newest first. Dates are UTC.

## Unreleased

### Chemistry

- **Sixteen more organic templates** in `standard_templates()`, taking it
  from 17 to 33: Grignard addition, Wittig olefination, aldol addition (with
  the retro-aldol as its reverse), conjugate addition, epoxidation, alkyne
  semihydrogenation, amide and nitrile hydrolysis, aldehyde oxidation, SNAr,
  Friedel-Crafts alkylation, aromatic bromination, nitration, sulfonation,
  the Cannizzaro reaction and decarboxylation. Each has a `KNOWN_REACTIONS`
  entry the suite replays.
- **Four more reaction families.** `cumene_process` (benzene and propene to
  phenol and acetone), `solvay_process` (soda ash from brine and limestone,
  ammonia recovered), `chlor_alkali` (brine electrolysis, and the bleach a
  leaking membrane makes instead) and `metal_displacement` (the activity
  series as net ionic equations, thermite included). One test file each,
  chaining the steps of the processes rather than asserting them separately.
- **`chemtrans/organic.py`.** Functional group perception against a curated
  pattern list, with the overlaps reported rather than resolved, plus
  `degree_of_unsaturation`, which returns `None` instead of guessing where
  an element's valence cannot be assumed.
- **`chemtrans/inorganic.py`.** Bond polarity from the electronegativity
  table `oxidation.py` already keeps, coordination number counting dative
  bonds, and VSEPR shape from electron bookkeeping. A d- or f-block centre
  gets no shape: VSEPR does not apply there, and ligand field effects
  decide. `[Na+].[Cl-]` reports no bonds, because a lattice is not a
  molecule.
- **`oxidation.electronegativity()` is public**, so `inorganic.py` classifies
  polarity from the same numbers the oxidation states use.
- **Three more decoys**, each a version that was written and found wrong on
  the way to a shipped template: a Grignard run on to the alcohol (invents
  the workup's proton), a conjugate addition that drops the nucleophile's
  charge, and a displacement leaving two electrons unaccounted for.
- **`carbonyl_templates_skip_acid_derivatives`**, a fifth regression mutator.
  The first `aldol_addition` matched any `[CH3][C]=[O]`, so it fired on
  acetic acid with itself and `explore` reported the geminal diol as a
  discovery; the carbonyl patterns now exclude acid, ester and amide
  carbons.
- The optional RDKit import is taken from `chemistry.py` rather than
  repeated per module, which removes three entries from the mypy baseline.

### Library

- **Reaction families.** The 34 process and biochemistry templates that lived
  in test modules -- Haber-Bosch, the contact process, Fischer-Tropsch,
  Birkeland-Eyde, the Krebs cycle, nitrogenase, electrolysis, metal catalysis
  and chelation, the enzyme steps, gold chloride -- now ship as named
  families (`library.group("krebs_cycle")`, `library.all_templates()`), kept
  out of `standard_templates()` so the default engine stays general-purpose.
  One name now means one template across the library.
- **`standard_templates()` returns copies.** It returned a fresh list of the
  module-level objects, so a caller that renamed one corrupted the library
  for the rest of the process. A fuzz case did exactly that.

### Verification scaffolding

- **TLA+ decoys.** `specs/Retrosynthesis.tla` carries five switches that each
  inject one plausible defect in the search loop, and four `*_decoy.cfg` files
  TLC must report violated: a `visited` key built from a set rather than a
  sorted list, the depth bound tested before the completeness test,
  completeness judged on the head of the frontier, and successors keeping
  their parent's depth. CI fails on a decoy TLC accepts.
- **`RoutesFound`.** A completeness property: named step sequences the
  instance's rules put within the depth bound and the node budget must be
  recorded in every behaviour. The first two decoys above are invisible to
  the safety invariants, which a search that records nothing also satisfies.
- **`MCRetrosynthesis_depthlesskey.cfg`.** Written as a fifth decoy and not
  one: dropping the depth from the visited key breaks nothing under a FIFO
  queue. It ships as a model cfg that fails if the queue discipline changes.
- **`library.DECOYS`.** The five known-wrong templates, previously scattered
  across test files (three defined twice, two sharing a SMARTS under
  different names), now registered with the check that rejects each and the
  input that exposes it. `tests/test_decoys.py` asserts every one is still
  caught and runs the sound version through the same check first.
- **`tools/fuzzkit`.** Seven metamorphic properties and five regression
  mutators, with `tools/fuzz.py --replay mutator:seed` to rebuild any case.
  `tests/test_metamorphic.py` pins a seeded slice for CI, including a
  planted-defect control.
- **`tools/lint_ratchet.sh`.** `mypy` and `lizard --CCN=15` adopted by
  identity against `.github/*-baseline.txt`: new findings fail, existing debt
  is listed and shrinks. `ruff.toml` lints the tree clean.
- **`tools/spec_coverage.py`.** What is formally modelled and what is not,
  with the gaps named. One module of fifteen.
- **`AGENTS.md`.** Hard rules and the add-a-reaction / change-the-search
  workflows.
- CI pins `actions/checkout` and `actions/setup-python` by digest, bounds
  every job with a timeout, and adds lint, fuzz and decoy jobs.
- Fixed in passing: `catalysis.analyze_cycle` had
  `Counter(pool) if isinstance(pool, dict) else Counter(pool)`, with identical
  branches.
