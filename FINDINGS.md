# FINDINGS.md — what exploring shelves turned up

A ledger of what running the Discovery module showed, newest first. Dates are
UTC. Every run of `explore`, `triage`, `find_gaps`, `chemtrans explore` or the
`discoveries` query table adds an entry here, including a run that shows
nothing new: the numbers are the record either way.

A finding is what a run *showed*, not what was concluded from it. Status is one
of **fixed** (and where), **recorded** (kept as a decoy or a note, not fixed),
**open**, **deliberate** (wrong on purpose, with the reason), or **not a
defect** (looked like one, was not).

## Why this file exists

Three of the bugs below are one pattern: a general template accepting a
substrate class a specific template owns, producing the right product under
the wrong name and often a higher confidence. Every conservation check passes
on all three. They were found by reading what `explore` returned and by no
other means, which is the case for keeping a ledger rather than trusting that
the suite would have caught them.

## Baselines

Compare a run against these, and update them when they move.

| Measure | Value | As of |
|---------|-------|-------|
| Templates shipped | 248 | 2026-12-26, `f80365f` |
| Families (`library.groups()`) | 31 | 2026-12-26, `f80365f` |
| `default_engine()` (organic set) | 33 | 2026-12-26, `f80365f` |
| `KNOWN_REACTIONS` | 42 | 2026-12-26, `f80365f` |
| `DECOYS` | 25 — 19 validation, 3 sanitization, 3 scope | 2026-12-26, `f80365f` |
| Organic set over `CC(=O)O CCO CC=O CO CN c1ccccc1` | 14 findings, 6 templates | 2026-12-26, `f80365f` |
| All templates, same shelf | 19 findings, 11 templates | 2026-12-26, `f80365f` |
| All templates over `[Au] [N+](=O)([O-])[O-] [H+] [Cl-]` | 1 finding (`aqua_regia_dissolution`) | 2026-12-26, `f80365f` |
| All templates over `O=C=O CCO CO CN O OCCO` | 23 findings, 10 templates | 2026-12-26, `f80365f` |
| Template collisions on that CO2 shelf | 6, one pair | 2026-12-26, `f80365f` |
| Template collisions on the organic shelf | 0 | 2026-12-26, `f80365f` |

## Runs

### 2026-12-26 — all 248 templates over a CO2 shelf

`O=C=O CCO CO CN O OCCO`, after the `supercritical_co2` family landed in #30.
23 findings over 10 templates.

- **`acetal_formation` fires on CO2 and shadows `dialkyl_carbonate_formation`.**
  Six findings are reported twice: `O=C=O + CCO + CCO -> CCOC(=O)OCC + O` comes
  back from `acetal_formation` at confidence 0.5 and from
  `dialkyl_carbonate_formation` at 0.4, same reactants, same products, three
  places apart in the ranking. The acetal's carbonyl exclusions rule out `CX3`
  acid, ester and amide carbons; CO2's carbon is `CX2` and passes. The general
  template produces the specific family's product under the wrong name at the
  higher confidence. Third instance of the pattern. **Open.**
- **`imine_formation` on CO2 gives `CN=C=O`.** Methyl isocyanate from CO2 and
  methylamine, where `carbamic_acid_formation` gives the carbamic acid at 0.6.
  The same over-match recorded below, on a new substrate. **Deliberate** —
  see the entry for it.
- Checked for others: this shelf has exactly 6 collisions (identical
  reactants and products from two templates), all the one pair above. The
  six-substrate organic shelf has none.

### 2026-12-26 — baseline re-run after #29

Organic set and all templates over the six-substrate shelf, and the gold shelf.
14 / 19 / 1 findings, unchanged from before #29 — that change recorded
knowledge and altered no behaviour, which is what the identical counts were
there to show.

### 2026-12-26 — all 239 templates, first sweep with families reachable

- **83 of 239 templates were unreachable at any usable setting.** Combining a
  shelf only reaches arity ≤ `max_reactants`; those 83 consume three molecules
  or more, up to ten, and the exhaustive route costs `len(shelf) ** arity`.
  **Fixed** in #28: a second pass enumerates them from their own reactant
  patterns. Aqua regia is one candidate where the flat sweep to depth ten is
  1,398,100 combinations.
- **206 templates were unreachable from the CLI.** Every sweep was
  `default_engine()` while the `templates` table listed all 239. **Fixed** in
  #28: `--family` on `explore`, `query` and `repl`.
- **`acetal_formation` fired on carboxylic acids.** Acetic acid with two
  ethanols gave `CCOC(C)(O)OCC`; with itself, a diacylated orthoester. Found
  the first time anything reached it. **Fixed** in #28, **recorded** as the
  scope decoy `acetal_formation_any_carbonyl` in #29.
- **`acetal_formation` had no `KnownReaction`** — the last shipped template
  without one, for the same reason. **Fixed** in #28.
- **An acid in an acetal's *alcohol* position gives an acylal.** Kept:
  the product is a real species, and the esterification is open the same way.
  **Deliberate**, said in the template's notes.

### 2026-12-26 — `find_gaps` over three probes

- **`CCO -> CC(=O)O` is unreachable in one step.** `primary_alcohol_oxidation`
  stops at the aldehyde and `aldehyde_oxidation` takes it the rest of the way;
  the notes already say so, and `synthesize` cannot chain them because neither
  carries a reverse SMARTS. One forward step, correctly reported. **Not a
  defect.**
- `c1ccccc1 + CC(=O)Cl -> CC(=O)c1ccccc1` was reachable by **two** templates,
  which is the next entry.

### 2026-12-26 — organic set over `CC(=O)O CCO`, first run of this session

- **`friedel_crafts_alkylation` accepted any aliphatic C-Cl.** Benzene with
  acetyl chloride returned acetophenone and HCl: the acylation's own product,
  under the alkylation's name and its lower confidence, so one finding was
  reported twice with contradictory atom accounting. Every check passed.
  **Fixed** in #27, **recorded** as the scope decoy
  `friedel_crafts_alkylation_any_chloride` in #29.
- **`imine_formation` fires on carboxylic acids.** Acetic acid with
  methylamine gives `CN=C(C)O` where the real reaction gives an amide, and it
  scores 1.0 beside the amide. **Deliberate**: it is the package's worked
  example of a finding that passes every conservation check and is still
  wrong, pinned by two tests in `tests/test_discovery.py` and by README
  §"Reaction discovery". Fixing the template would delete the demonstration.

## Standing gaps these runs did not close

- **No validator can see a scope mistake.** Charge, mass and sanitization are
  necessary and not sufficient; all three bugs above obey them. The `scope`
  decoy stage records such a mistake but does not detect one.
- **Nothing sweeps for collisions.** Two templates returning identical
  products from identical reactants is the signal that found two of the three
  bugs, and it is read by hand each time. A sweep over all 248 templates would
  find the siblings of these without anyone reading a SMARTS.
- **`confidence` is not calibrated.** The CO2 collision above is ranked by it:
  0.5 for the wrong name, 0.4 for the right one. It is a curator's number.
