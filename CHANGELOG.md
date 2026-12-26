# Changelog

Notable changes, newest first. Dates are UTC.

## Unreleased

### Library

- **`ozone` family.** Seven templates: the Chapman cycle (O + O2 -> O3, its
  photolysis, and the recombination that closes it), the NOx pair that
  destroys ozone catalytically, and ozonolysis in two steps -- the
  1,2,4-trioxolane, then reductive cleavage with Me2S to the two carbonyls.
  Reached by `library.group("ozone")`, not in `standard_templates()`. The
  photon, the third body M, the Criegee intermediates and the catalytic
  turnover are all outside a graph edit; `tests/test_ozone.py` pins each gap.
  Two new decoys come with it, both mistakes made on the way: an ozonolysis
  that drops one of ozone's charges and carries the other into a carbonyl
  (caught on charge), and a photolysis whose oxygen atom RDKit hydrogenates
  into water (caught on mass balance).
- **`maillard` family.** The two Maillard steps that are single graph edits:
  the aldose/amine Schiff base and the Amadori rearrangement. Both require a
  reducing sugar's alpha-hydroxy carbon, so they are narrower than
  `imine_formation` rather than a rename of it. The family stops at the
  Amadori product; the fragmentation, dicarbonyls, Strecker degradation and
  melanoidins that make up browning are not template applications.
  `tests/test_maillard.py` also pins a failure mode no validator catches: a
  template that maps a reactant atom and omits it from the products
  truncates the molecule, and atoms going missing is only a warning.
- **`n_methylation`.** Methylation of a primary or secondary amine by a methyl
  halide, shipped in `standard_templates()`. Amide nitrogens are excluded in
  the SMARTS. It stops at one methyl; the real reaction over-alkylates to the
  quaternary ammonium salt, and the biological methyl donor is SAM, not a
  methyl halide.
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
- **`tools/fuzzkit`.** Seven metamorphic properties and four regression
  mutators, with `tools/fuzz.py --replay mutator:seed` to rebuild any case.
  `tests/test_metamorphic.py` pins a seeded slice for CI, including a
  planted-defect control.
- **`tools/lint_ratchet.sh`.** `mypy` and `lizard --CCN=15` adopted by
  identity against `.github/*-baseline.txt`: new findings fail, existing debt
  is listed and shrinks. `ruff.toml` lints the tree clean.
- **`tools/spec_coverage.py`.** What is formally modelled and what is not,
  with the gaps named. One module of eleven.
- **`AGENTS.md`.** Hard rules and the add-a-reaction / change-the-search
  workflows.
- CI pins `actions/checkout` and `actions/setup-python` by digest, bounds
  every job with a timeout, and adds lint, fuzz and decoy jobs.
- Fixed in passing: `catalysis.analyze_cycle` had
  `Counter(pool) if isinstance(pool, dict) else Counter(pool)`, with identical
  branches.
