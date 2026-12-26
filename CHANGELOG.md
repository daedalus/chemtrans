# Changelog

Notable changes, newest first. Dates are UTC.

## Unreleased

### Library

- **`basic_chemistry` family.** Twelve introductory templates, the one
  family that is general rather than specific: general chemistry (methane
  combustion, silver chloride precipitation, zinc with hydrochloric acid,
  carbonate acidification, H+ with OH-), Bronsted base chemistry (alkoxide,
  E2) and the core organic transformations `standard_templates()` lacked
  (aldol addition, Grignard addition, aromatic nitration, SNAr, carboxylic
  acid reduction). Enolate formation belongs in the Bronsted part and is
  left out because it ships in `standard_templates()`. Seven are net ionic
  equations, so they conserve the reactants' charge rather than zero. Kept out of the default engine:
  half of them fire on bare ions. Two new decoys came out of writing it -- a
  combustion short an O2, and a deprotonation with no base.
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
- **`n_methylation`.** Methylation of a primary or secondary amine by a methyl
  halide, shipped in `standard_templates()`. Amide nitrogens are excluded in
  the SMARTS. It stops at one methyl; the real reaction over-alkylates to the
  quaternary ammonium salt, and the biological methyl donor is SAM, not a
  methyl halide.
- **Two templates mined out of the test suite.** `enolate_formation` (the
  carbanion drawing, which the resonance tests needed) and
  `aldose_ketose_isomerization` (glucose to fructose, confirmed against
  RDKit) ship in `standard_templates()` with a `KNOWN_REACTIONS` entry each.
  Nine test modules restated a shipped template or decoy verbatim instead of
  importing it; they now import it.
- **A decoy that fails before validation.** `glucose_isomerase_attempt`, from
  `tests/test_diagnostics.py`, builds a five-valent carbon: RDKit refuses the
  product, so `predict` returns nothing and no validator check ever runs.
  `Decoy` carries a `stage` for this, and `tests/test_decoys.py` asks about
  such a decoy through `diagnose`. Its control is the sound isomerization,
  which is the same edit on the same glucose.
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
