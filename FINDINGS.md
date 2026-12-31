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
the wrong name and often a higher confidence. A fourth is its neighbour --
the right substrate, the wrong graph. Every conservation check passes on all
four. All four were found by reading what a run returned and by no other
means, which is the case for keeping a ledger rather than trusting that the
suite would have caught them.

## Baselines

Compare a run against these, and update them when they move.

| Measure | Value | As of |
|---------|-------|-------|
| Templates shipped | 385 | 2026-12-31, `steam` |
| Shelves registered (`library.SHELVES`) | 10, over 17 runs | 2026-12-31, `steam` |
| Families (`library.groups()`) | 37 | 2026-12-31, `steam` |
| `default_engine()` (organic set) | 38 | 2026-12-26, `gap-three` |
| `KNOWN_REACTIONS` | 160 | 2026-12-31, `amadori-stereo` |
| `DECOYS` | 31 — 19 validation, 4 sanitization, 7 scope, 1 connectivity | 2026-12-28, `fumarase-ozone` |
| Templates `synthesize` can expand | 105 — 49 reverse, 56 disconnection | 2026-12-31, `steam` |
| Collision pairs found so far | 4, over 10 shelves and their 40-substrate union; 2 fixed (`fumarase`, `acetal_formation`), 2 open | 2026-12-31, `cross-shelf` |
| Organic set over `CC(=O)O CCO CC=O CO CN c1ccccc1` | 18 findings, 8 templates | 2026-12-28, `imine-fix` |
| All templates, same shelf | 24 findings, 14 templates | 2026-12-28, `imine-fix` |
| All templates over `[Au] [N+](=O)([O-])[O-] [H+] [Cl-]` | 1 finding (`aqua_regia_dissolution`) | 2026-12-26, `f80365f` |
| All templates over `O=C=O CCO CO CN O OCCO` | 21 findings, 11 templates | 2026-12-31, `acetal-co2` |
| All templates over the 40-substrate union of all ten shelves | 523 findings, 95 templates, 2 collisions | 2026-12-31, `cross-shelf` |
| Template collisions on that CO2 shelf | 0; was 6, one pair, fixed | 2026-12-31, `acetal-co2` |
| Template collisions on the organic shelf | 0 | 2026-12-26, `f80365f` |
| Sugars family over its own shelf | 14 findings, 4 templates, 0 collisions | 2026-12-26, `sugars` |
| All templates over the sugar shelf | 91 findings, 15 templates, 1 collision | 2026-12-26, `gap-three` |
| Organic set over `CC(=O)O CCO CC=O N` | 12 findings, 9 templates, 0 novel against `known_molecules()` | 2026-12-26, `gap-three` |
| Organic set + `acid_base` over `CC(=O)O CN N [OH-] [H+] Oc1ccccc1 OC([O-])=O` | 15 findings, 10 templates, 0 collisions (21 before the carboxyl fix, 18 before the alcohol guard, 17 before the imine fix) | 2026-12-28, `imine-fix` |
| All templates over the ammonia shelf | 19 findings, 16 templates, 0 collisions | 2026-12-27, `shelves` |
| All templates over the acid/base shelf | 18 findings, 13 templates, 0 collisions | 2026-12-28, `imine-fix` |
| All templates over `unsaturated` (`C=C C#C C=CC [H][H] BrBr O c1ccccc1`) | 12 findings, 9 templates, 0 collisions | 2026-12-28, `fumarase-ozone` |
| All templates over `redox` (`[Cu+2] [Fe] [Zn] [H+] O O=O`) | 7 findings, 7 templates, 1 collision | 2026-12-28, `fumarase-ozone` |
| `strong_acid_base` over its own shelf | 10 findings, 8 templates, 0 collisions | 2026-12-27, `strong-acid-base` |
| All templates over the `strong_acid_base` shelf | 13 findings, 11 templates, 0 collisions | 2026-12-27, `strong-acid-base` |

## Runs

### 2026-12-31 — the acylal in the alcohol position, fixed (`acylal-scope`)

Swept: every shelf against all families, and the 40-substrate union, after
narrowing both of `acetal_formation`'s alcohol slots to `[OX2H1][CX4]`.

| Finding | Status |
|---------|--------|
| **The acid in an alcohol slot is gone.** `[OH1:3][C:4]` is any O-H on a carbon, so a carboxylic acid, a carboxylate, carbonic acid and bicarbonate all stood in for an alcohol. Union findings 523 -> 465, `acetal_formation` 240 -> 182, grouped listing 218 -> 192 entries with the acetal at 30 of them (15%, from 56 and 25%). **Zero** acetal findings now carry an acid or carboxylate reactant. | fixed, this commit |
| **It cost no template its place and no real substrate.** 95 templates fire on the union, the same 95 as before. Methanol, ethanol, isopropanol and ethylene glycol all still acetalize, asserted as the control. Shelf baselines moved only where acetic acid is on the shelf: organic 18/8/0 -> 15/8/0 and 24/14/0 -> 21/14/0, ammonia 12/9/0 -> 10/9/0 and 19/16/0 -> 17/16/0. Template counts in all four are unchanged. The other six shelves are identical. | fixed, this commit |
| Two `KNOWN_REACTIONS` entries pinned the acylal and were removed. Both said in their own description that the template "reads the acid's OH as an alcohol, so this is a graph edit, not a route anyone has run" -- the suite was replaying, as a known reaction, something recorded as not being one. | fixed, this commit |
| The molecules were real; the route was not. Ethylidene diacetate is a genuine compound, CAS 542-10-9, made from acetaldehyde and acetic **anhydride**. The template made it from the acid. That is why no validator objected: balanced, charge-conserving, every species sanitizing. The now-rejected version is recorded as the `acetal_formation_any_hydroxyl` scope decoy, with the registry's eighth. | fixed, this commit |
| **The argument that kept it does not hold.** The breadth was defended by analogy to the esterification writing an anhydride from two acids. A dehydration between two acids is a real preparation of an anhydride; an acylal from an acid is not. `fischer_esterification` is deliberately untouched, with a test saying why. | deliberate |
| The sugar shelf is unchanged at 91/15/1. A polyol's hydroxyls are sp3 alcohols and every one of them really does react, so narrowing the slot cannot touch them -- that is the regiochemistry problem, which the listing's grouping and `unambiguous_outcome` handle instead of the SMARTS. | recorded |
| Three README counts in the decoy section had drifted: it said five decoys are caught by nothing where the registry held eight, and "the four `scope` decoys" where it held seven. The section's own test exists to stop exactly that and checked only two of its numbers. Both drifted counts are now checked. | fixed, this commit |

### 2026-12-31 — the triage score, measured and given something to say (`triage-criterion`)

Asked to fix the score's inability to discriminate, recorded as open in the
`variant-grouping` entry below. Measured first over the 40-substrate union.

| Finding | Status |
|---------|--------|
| **The score had three values over 523 findings and 74% sat at 1.0.** Measured per criterion: `fully_specified` 523/523, `curated_transformation` 523/523, `stable_products` 522/523, `atoms_accounted` 515/523, `novel_product` 501/523, `confident_template` 416/523. Four of six were met by 98% or more and two were constant, so the score was close to a constant plus a confidence bit, and the reading order was really the tiebreak. | fixed, this commit |
| **`unambiguous_outcome` is the seventh criterion**: the template had one way to act on these reactants, not several differing only in which position reacted. 170/523 met, 353 unmet -- by a wide margin the most even split of any candidate measured. The top band goes from 389 findings (74%) to 121 (23%), over 70 templates, and `acetal_formation` drops from 240 findings at 1.0 to 30. | fixed, this commit |
| Three candidates were measured and rejected. "No reactant survives into the products" is met by 523/523, vacuous. "Confidence at least 0.7" is met by 53/523 and double-counts confidence, which is already the first tiebreak below the score. "A single product" is met by 57/523 and is chemically arbitrary -- water is a product. | deliberate |
| It is a criterion rather than another tiebreak because the house reasoning for keeping the proton transfer out of the score is that it is "vacuous for most findings and would rescale all of them". That does not apply here: a third of findings meet this one, which is more than can be said for four of the six it joins. | recorded |
| `outcomes` is recorded by `explore` per reactant set, where the count is known, not computed from the finished list in `triage`. A caller who filters findings before triaging would otherwise get a score that depends on what was filtered. It counts what was kept, so `require_valid`, `novel_only` and `per_combination` all narrow it, and it defaults to 1 for any `Discovery` built outside `explore`. | recorded |
| **Still open, and structural.** The union still yields three distinct scores. `fully_specified` and `curated_transformation` are met by every finding of any sweep of the shipped library -- it holds no wildcard template and no hypothesis template -- so they contribute a fixed two sevenths and can order nothing. They are worth keeping because they guard what the report claims, not because they sort, but they mean the score's usable range is `[2/7, 1]` and the fine ordering is still the confidence tiebreak. Widening it means criteria that vary, and there was one good one available, not four. | open |

### 2026-12-31 — the fuzzer's own properties, against planted defects (`metafuzz`)

Asked to fuzz the fuzzer. Ten defects were planted in the engine, one per
thing the metamorphic properties claim to catch, and the properties run
against each (`tools/fuzzkit/sabotage.py`, `tools/metafuzz.py`). Five went
unnoticed on the first run. None of the five was a wrong property: the cases
the generator produced never reached them, which the sweeps below measure.

| Finding | Status |
|---------|--------|
| **Four of the ten properties over routes were close to vacuous.** Drawing an engine and a target independently out of the corpus gave `synthesize` a route in **21 of 200 seeds** and a route of more than one step in **none**. A route of one step chains trivially, so `route_connectivity`'s frontier bookkeeping -- the thing it exists to check -- was never reached: a sabotage that hands back a route's steps in discovery order passed 120 seeds. | fixed, this commit: `corpus.retro_case` builds targets from `KNOWN_REACTIONS` and by running the engine forwards; route in 37 of 60 seeds, of which 5 need more than one step |
| **The shipped library gives at most one route per target.** Over 60 generated cases and three hand-built ones, `synthesize` never returned two. Two disconnections of the same bond reach the same frontier and the second is skipped as visited, so `top_k`'s cap never bound and no two routes were ever ordered against each other. The whole library holds **one** pair of reverse templates that chain (`hemiacetal_formation` then `fischer_esterification`), so a route of two steps is nearly as rare. | fixed, this commit: two toy reverse templates in `corpus.py` -- not library chemistry, and said so in their notes -- give a case that branches and a case that chains; 6 of 60 seeds now return two routes |
| **A node budget that is ignored is invisible to monotonicity.** `budgets_bound_what_they_say` compared a tight budget against a generous one; an engine that ignores `max_nodes` entirely explores everything both times and the two agree. | fixed, this commit: `max_nodes=1` is one pop of the initial frontier, so a route to a target that is not a starting material means the budget is not being spent where it is counted |
| **A corpus sweep produces no failing validation report.** 60 seeds of the fuzzer's own `explore` cases returned **12 findings in 11 seeds**, and not one failed a check -- so `validation_reports_agree_with_themselves`, which compares `valid` against the checks it is derived from, had nothing to compare and could not have noticed `valid` being forced true. | fixed, this commit: half its cases now carry a validation-stage decoy and the substrate it fires on; the other half stays as the control |
| **Nothing covered the product half of the deduplication key.** Every property compared `explore` against itself, so a key that dropped its products lost them on both sides of the comparison and no property noticed over 120 seeds. | fixed, this commit: `explore_reports_every_distinct_application` enumerates the combinations independently, applies the engine with `predict`, and builds the identity from the finding's own fields |
| Regiochemistry is the only input where that key's product half carries information, and **`friedel_crafts_alkylation` is the only template that produces it** from the corpus: 3 product sets on a substituted arene with `CCl`, over every template and every one- and two-substrate combination of the 29-molecule corpus. A random case never hit it, so the new property draws one deliberately in a third of its cases. | recorded |
| Twelve properties still have no planted defect: eleven regression mutators, which each assert in the same check that the sound input still reacts, and `inert_substrates_yield_nothing`, which is itself the control for every "explore found something" case. `tests/test_metafuzz.py` lists them, so adding a property without its defect fails. | recorded |

The baselines above are untouched: `explore` itself did not change, and the
suite replays every `KNOWN_REACTIONS` entry as before.

### 2026-12-31 — what `acetal_formation` was actually dominating (`variant-grouping`)

Asked to fix the domination recorded in the cross-shelf entry below. What
it is was not what that entry assumed, so the entry is corrected there.

| Finding | Status |
|---------|--------|
| **The inflation is regiochemistry, not breadth.** `acetal_formation`'s 240 findings on the union come from **56 reactant sets**. One set -- acetaldehyde with open-chain and ring glucose -- gives 25 products that differ only in which of a sugar's five hydroxyls reacted. 210 of the 240 come from the 26 sets that give more than one product. Every product is a distinct molecule and every one validates; the library has no regioselectivity anywhere (`test_aromatic_substitution_offers_every_free_position` says so for bromination), so this is the library working as documented. | fixed, this commit |
| Fixed in the report, not the library. `triage_report` lists one entry per template and reactant set with a `variants` count, which is the bargain `limit` already struck: shorten, but state the full count beside it. `acetal_formation` goes from 240 entries to 56, 45% of the listing to 25%. `explore` is untouched, so every baseline in this file still holds. | fixed, this commit |
| The grouping shipped with a stale property. `triage_is_a_stable_order_over_findings` asserted one listed entry per ranked finding, which grouping makes false, and the campaign that shipped it passed only because no seed produced a reactant set with more than one outcome. The next CI run found it at seed 933776445. Fixed on 2026-12-31: the property now asks that the listing account for every ranked finding through `variants`, and checks the ungrouped listing too. | fixed later the same day |
| **The earlier entry's claim that the output "needs ranking by something other than count before it is readable" was wrong.** The default top-20 listing contained **no** `acetal_formation` findings at all, before any change. But that was luck: all 240 score 1.0 and meet every criterion, so they were kept out of the listing by tie-break order alone, and a reader raising `limit` past about 147 saw nothing else. The grouping makes the listing robust rather than lucky. The score still cannot discriminate between these 240 and anything else at 1.0, which stays true and stays unfixed. | corrected; the score is addressed in the entry above |
| **Not changed: the acylal.** An acid in an alcohol position accounts for 58 of the 240, including `CC=O + bicarbonate + MeOH`, whose product is junk. But it is deliberate -- argued in `test_regression_the_acetal_does_not_fire_on_carboxylic_acids` on the same breadth that lets the esterification write an anhydride from two acids, and pinned by two `KNOWN_REACTIONS` entries. Narrowing it is a chemistry decision for a curator, not a reporting fix, and it would leave the regiochemical inflation untouched anyway. | open, needs a decision |
| Two narrowings were measured and rejected. Giving both alcohol slots the hemiacetal's `_SIMPLE_CARBINOL` takes acetal from 240 findings to 6, but refuses ethylene glycol -- the cyclic-acetal protecting group -- and every secondary alcohol, because that constant excludes a carbinol next to a carbon bearing oxygen. Excluding only non-sp3 and acid hydroxyls keeps all the real chemistry and still leaves 182. Neither fixes the regiochemistry, which is the actual cause. | deliberate |
| A sugar polyol cannot be told from ethylene glycol by local SMARTS: both are carbinols adjacent to a carbon bearing oxygen. So the shadowing of `fischer_glycosidation` recorded earlier cannot be fixed in the acetal's pattern either. | recorded |

### 2026-12-31 — the first cross-shelf sweep (`cross-shelf`)

The ten shelves merged into one list -- 40 distinct substrates of 65, the
rest being duplicates across shelves -- and explored with all families at
`max_reactants=2`. 1600 pairs, well inside `explore`'s 20000 limit.

No new code was needed. `explore`, `chemtrans explore` and the query
language's `--shelf` all take a list of substrates, not a shelf name; the
named shelves in `library.SHELVES` are presets over the same argument.
Verified through the shipped CLI on a co2+redox mixture.

| Finding | Status |
|---------|--------|
| The union reaches **523 distinct findings over 95 templates**, against **180 distinct** from the ten single-shelf runs (224 before deduplicating substrates shared between shelves). It is a strict superset: it misses none of the 180, and **343 findings are reachable only across shelves**. | recorded |
| **24 templates fire only across shelves** and on no single one: the CO2 hydrogenations, `benzene_sulfonation`, `cannizzaro`, `ammonia_oxidation`, the ammonium salts, `hydrocracking` and others. Each needs two reagents that the shelves keep apart -- the shelves are organized by topic, and these reactions cross topics. | recorded |
| **No new collisions.** Two colliding reactant/product sets on the whole union, both already recorded: `imine_formation`/`maillard_schiff_base` and `copper_cementation`/`iron_displaces_copper`. A 40-substrate union is the widest sweep run so far, so the collision set is stable under it, which is evidence that today's two scope fixes did not move the problem somewhere else. | recorded |
| Two templates produce **253 of the 343**, `acetal_formation` 168 and `dialkyl_carbonate_formation` 85. Both are three-reactant templates over a union rich in alcohols, so they enumerate rather than discover. This is the same domination already recorded for `acetal_formation` on the sugar shelf, now with a number against it. A cross-shelf sweep is worth having, but its output needs ranking by something other than count before it is readable. | fixed on 2026-12-31, see the entry above; the sentence about the report being unreadable was wrong, and the entry says how |
| **95 of 385 templates fired; 290 never did.** Not a defect -- most of the library needs substrates no shelf carries -- but it bounds what any sweep over the current shelves can say. The earlier "all the library is reachable by Discovery" work was about reachability in principle, not about these ten shelves. | recorded |
| A first classification of cross-shelf findings compared `canonical_smiles` against the raw shelf strings and so miscounted (it reported 438 and 85). The shelves store SMILES as written, not canonicalized -- the sugar shelf's pyranose is the clear case. The numbers above come from comparing finding keys between runs instead, which needs no such comparison. | fixed in the analysis |

### 2026-12-31 — all ten shelves, after the two scope fixes (`all-shelves`)

Every shelf, all families, `max_reactants=2`, plus the seven
family-scoped runs the baseline table carries. Run to see what the acetal
and Amadori fixes moved. **Nothing new.** Every one of the eighteen rows
reproduces its recorded baseline exactly, and every finding on every shelf
validates.

| Shelf | All families | Scoped | Collisions |
|-------|--------------|--------|------------|
| `organic` | 24 findings, 14 templates | 18 / 8 (`organic`) | 0 |
| `ammonia` | 19, 16 | 12 / 9 (`organic`) | 0 |
| `co2` | 21, 11 | — | 0 (was 6) |
| `sugar` | 91, 15 | 14 / 4 (`sugars`) | 1 |
| `gold` | 1, 1 | — | 0 |
| `acid_base` | 18, 13 | 15 / 10 | 0 |
| `strong_acid_base` | 13, 11 | 10 / 8 | 0 |
| `unsaturated` | 12, 9 | — | 0 |
| `steam` | 16, 14 | 8 / 8 (`steam`) | 0 |
| `redox` | 9, 9 | — | 1 |

| Finding | Status |
|---------|--------|
| The `co2` shelf is clean: 21 findings over 11 templates, no collisions, down from 27 over 12 with 6. `acetal_formation` is off the shelf entirely, which is correct -- it has no aldehyde or ketone to work on there. | fixed earlier today |
| Two collisions remain, both already recorded, and neither is the shape fixed today. `imine_formation`/`maillard_schiff_base` on the sugar shelf are **tied at confidence 0.5**, not a general template outranking a specific one: both write the same Schiff base from D-glucose and methylamine, and the Maillard one exists to be the named entry point for that step. `copper_cementation`/`iron_displaces_copper` (0.7 against 0.8) are two names for one reaction, which is duplication in the library rather than an over-match. | recorded |
| The Amadori fix does not show as a new finding anywhere. It cannot: `amadori_rearrangement` takes a glycosylamine, and no shelf carries one. The sugar shelf's 91 findings are unchanged. What the fix bought is that the second step now runs when it is reached, which the `KNOWN_REACTIONS` replay asserts and a shelf sweep cannot. | recorded |
| Backward coverage is **105 of 385** (49 reverse, 56 disconnection), so 280 templates cannot be reached backwards. The standing-gaps entry said 273, taken before the `steam` family landed and never re-taken; corrected in this run. | fixed, this commit |

### 2026-12-31 — the acetal/carbonate collision, fixed (`acetal-co2`)

All templates over the `co2` shelf `O=C=O CCO CO CN O OCCO`, before and
after. **21 findings over 11 templates, 0 collisions**, from 27 over 12 with
6. The six were the one open pair, and all six were the same defect.

| Finding | Status |
|---------|--------|
| `acetal_formation` acetalized CO2 into the dialkyl carbonate: the right molecule, under the wrong name, at confidence 0.5 against the 0.4 of `dialkyl_carbonate_formation`, which owns that transformation. The cause is one character. `_KETONE_OR_ALDEHYDE_C` opened with a bare `[C;` and then excluded `[CX3](=O)[OX2]` and `[CX3](=O)[NX3]`: both exclusions name CX3 carbons, so a carbon that is not CX3 was never reached by either. CO2's carbon is CX2. Anchoring the constant to `[CX3;` is what the sibling constant `_CARBONYL` already did. | fixed, this commit |
| The constant's other three users -- `aldehyde_oxidation`, `cannizzaro`, `aldol_addition` -- never showed on this shelf, and a by-hand sweep said they were clean. They were not. Each also appends `;H1`, which CO2's carbon fails for an unrelated reason, and that is all that was stopping them. The extended fuzz mutator put CO2 in the *electrophile* slot, where no `;H1` applies, and `aldol_addition` wrote `CC=O + O=C=O -> O=CCC(=O)O`: a carboxylation reported as an aldol addition. The by-hand sweep had only tried CO2 in the first slot. | fixed, this commit |
| Fourth instance of the over-match pattern (`aldol_addition` on acetic acid, `imine_formation` on acid derivatives, `fumarase` on any alkene, now this). Each time the shipped exclusions named the carbons they meant to exclude and left the ones nobody thought of. | recorded |
| `carbonyl_templates_skip_acid_derivatives` now draws CO2, carbonic acid and bicarbonate alongside the acid, ester and amide. With the constant reverted it reports a failure on 7 of 120 seeds, naming both `acetal_formation` and `aldol_addition`; with it, 0 of 300. | fixed, this commit |
| The `acetal_formation_any_carbonyl` decoy was not touched: its trigger is acetic acid, and `TRIGGERS` carries one input per decoy. The CO2 case is pinned by `test_regression_acetal_formation_refuses_co2` instead. | deliberate |

### 2026-12-31 — the Amadori stereocentre bug, and what let it through (`amadori-stereo`)

Not a shelf sweep: the open item from the `disconnections` run, fixed, then
the library swept for the same shape. One token in the SMARTS, and three
gaps around it that were the actual reason it survived.

| Finding | Status |
|---------|--------|
| `amadori_rearrangement` returned nothing for any sugar carrying a configuration. `[C@H]` writes that hydrogen explicitly; the product pattern `[C:4]=[O:5]` kept it and added the double bond, so the carbon had five bonds and RDKit refused the product. The template matched, `execute_reaction` raised, and `predict` returned an empty list -- the same answer it gives for a substrate the template does not cover, which is why it read as scope rather than as a defect. `[CH0:4]` drops the hydrogen. | fixed, this commit |
| Neither Maillard step was in `KNOWN_REACTIONS`. The suite replays those, so a template with an entry cannot quietly stop working; these two had none, and the family's own tests all used flat SMILES. Both are now there, written with open-chain D-glucose as it actually is. | fixed, this commit |
| The first version of the regression mutator drew its substrates from `KNOWN_REACTIONS`, and caught nothing on 400 seeds. Neither that table nor the fuzz corpus holds a single molecule with an unassigned stereocentre: 0 of 158 and 0 of 29. A mutator for a stereochemistry bug had nothing to mutate. It builds its own substrates instead, and then caught the bug on 9 of 40 seeds with the fix reverted, 0 of 200 with it. | fixed, this commit |
| A sweep of all 385 templates over 21 flat/stereo pairs and 10 partners found no other template that stops firing when a carbon is given a configuration. Templates whose own SMARTS names a tag were excluded: those ask for a configuration and may rightly decline the other one. | recorded |
| The TLA+ models could not have found this (Rule 12). `Applicable` is an abstract relation over abstract molecules with no notion of valence, so a rule whose product will not sanitize is a rule that did not apply, and that behaviour violates nothing. The gap cannot be closed at that level of abstraction and is now written down as the third gap in `Retrosynthesis.tla`; it belongs to the fuzzer. | deliberate |

### 2026-12-31 — the steam family, and what it moved (`steam`)

Eight new templates, then `explore` over all ten shelves. The new `steam`
shelf (water with the oxygenates, alkane, arene, metals and carbide) returns
16 findings over 14 templates with the whole library, 8 over 8 with the
family alone -- every template in the family, which is what the shelf is for.

| Finding | Status |
|---------|--------|
| The `co2` shelf moved from 25 findings over 10 templates to 27 over 12: `methanol_steam_reforming` on `CO` + `O` and `ethanol_steam_reforming` on `CCO` + 3 `O`. The shelf's `CO` is methanol, not carbon monoxide, which is why a reforming template fires on a CO2 shelf. | not a defect |
| The `redox` shelf moved from 7 over 7 to 9 over 9: `iron_steam_oxidation` and `zinc_steam_oxidation` on the two metals and the water already on it. The metals were there to be displaced; steam oxidation is a second thing they do. | not a defect |
| No collision anywhere on the steam shelf, and none added to any other shelf. The three known pairs are unchanged: `acetal_formation`/`dialkyl_carbonate_formation` (6 on `co2`), `imine_formation`/`maillard_schiff_base` (`sugar`), `copper_cementation`/`iron_displaces_copper` (`redox`). | recorded |
| `calcium_carbide_hydrolysis` did not fire on the first version of the shelf, because the carbide was not on it. The shelf was written to exercise the family and did not; the carbide and its counter-ion were added, and a test now asserts all eight fire. | fixed, this commit |
| The acetylide dianion keeps its charge through `RunReactants` unless the product pattern clears it: `[CH:1]#[CH:2]` on a C- gives a carbon of valence 4 that will not sanitize. `[C+0H1:1]` is what makes it acetylene. The same class as the implicit-hydrogen failures in the previous entry. | fixed, this commit |
| `iron_steam_oxidation`'s reverse is arity 2 and so cannot be reached from a bare oxide: `_reverse_reactant_sets` draws the second molecule from the frontier and the hydrogen is not there. Arity 1 would fire and would record two hydrogens from nowhere -- the `ketone_reduction` defect above -- so it was left arity 2 and the test asserts the empty search. The standing gap below is what this is an instance of. | deliberate |

### 2026-12-31 — the missing backward rules (`missing-backwards`)

Not a discovery run: a sweep of the library for single-product templates
with no backward rule, each candidate rule checked by the round-trip oracle
before it shipped. 317 templates had none; 44 now do, taking the
backward-reachable set from 60 to 104.

| Finding | Status |
|---------|--------|
| 44 single-product templates took a backward rule that round-trips: 2 reverses (`ribulose_phosphate_epimerase`, `ammine_complexation`) and 42 disconnections, 22 of them element oxidations and sulfides, 5 noble-gas protonations, the rest salts, halides and the SO3/oleum/ozonide/cumene pairs. | fixed, this commit |
| The reversal of a forward SMARTS does not round-trip when the product pattern leaves hydrogens implicit: `[Ge+0;X0:1]` as a product gives `[GeH4]`, not `[Ge]`. Six element oxidations and two sulfides failed this way until `H0` was pinned. The oracle caught every one; nothing else would have. | fixed, this commit |
| `amine_protonation` cannot take a disconnection: it matches any amine class, so the backward rule cannot know how many hydrogens to give the nitrogen back. | deliberate |
| `ethylenediamine_chelation` cannot take one either: its product closes a ring of two dative bonds, which the written-out reversal does not match. | deliberate |
| `hydrogen_astatide_formation` and `hydroxide_co2_absorption` return nothing from the written-out reversal, on products (`[AtH]`, bicarbonate) that look like they should match. Not pursued further. | open |
| Two shipped reverses record a route step the atoms do not support. `fischer_esterification` is arity 1 and writes the water's atoms afresh, so its step is short of an H2O (in C4H10O3, out C4H8O2). `ketone_reduction` gives back the ketone alone, so its step gains two hydrogens from nothing (in C3H6O, out C3H8O) -- the shape of `ketone_reduction_implicit_hydride`, the first decoy in the registry. Both allowances are deliberate and declared in `tests/test_reversibility.py`; what was not written down is that `synthesize` checks no step for balance, so the step reads as an equation that cannot be written. Pinned by `test_the_two_reverses_whose_recorded_step_does_not_balance`, with a sound reverse as the control. | recorded |
| The README said `fischer_esterification` had an arity-2 reverse and was the reason a water-writing template needs one. Its reverse is arity 1. `fischer_glycosidation` is the template that actually has one. | fixed, this commit |

### 2026-12-28 — a bare proton is read as hydronium; five findings gain a verdict

The previous entry left the findings that take `[H+]` unjudged, because the
table has hydronium and not a bare proton. In water they are the same
species, so `transfer_between` reads `B + [H+] -> BH+` as `B + H3O+`
(`proton_transfer("[OH3+]", B)`), with BH+ required to be the only product.

On the `acid_base` shelf, five findings that carried no line now carry one:
`mineral_acid_neutralization` (+17.48), `carboxylate_protonation` of
bicarbonate (+8.09) and the two `amine_protonation` findings (+10.99 for
ammonia, +12.38 for methylamine). All are favoured, as strong acid plus a
base is. The verdict still does not change a score, and nothing moves in
the order.

- **Still none.** `bicarbonate_acidification`: it ends at water and carbon
  dioxide, which is not BH+. Anything with a species outside the table.
- **Convention.** Hydronium's pKa of -1.74 is on the 55.5 M water
  convention, so every number here carries the 1.74 shift warning; the sign
  does not depend on it.
- **Cheap, so mostly confirmatory.** A strong acid against any base in the
  table is favoured by ten units or more, so these verdicts will rarely
  demote anything. They matter for the report's honesty: a finding the
  table can judge no longer reads as one it did not look at.

### 2026-12-28 — triage reads pKa: a disfavoured salt no longer ties the favoured ones

`explore` over the `acid_base` shelf ranked the ammonium salt of ammonia and
bicarbonate at 1.00 beside every other salt. `pka.proton_transfer` had just
landed and said delta pKa -1.08 for that pair, +0.31 for bicarbonate and
methylamine, and +4.49 to +10.98 for the rest. Triage did not read it.

`Triaged.transfer` now does, through `pka.transfer_between`. The score and the
six criteria are unchanged (18 findings, 17 at 1.00, `decarboxylation` at 0.83,
as before); one disfavoured transfer, bicarbonate + ammonia, moves from 10th
of the 1.00s to last, and bicarbonate + methylamine is printed as marginal.
`tests/test_discovery.py` pins the ordering, and removing the tiebreak fails it.

- **Not covered.** `amine_protonation` and `carboxylate_protonation` take a
  bare `[H+]`, which is not in the table, so they carry no verdict. Nor does
  anything with a species outside the table: butanoic acid + ammonia is
  treated as unjudged, not as favoured.
- **Not a criterion.** Most findings are not proton transfers; a seventh
  criterion would be vacuous for them and rescale every score and pinned
  test. A disfavoured transfer is ordered after equal-scoring findings
  instead.
- **Thermodynamics only.** The verdict says nothing about rate, and a
  delta under one unit is marginal whichever sign it has.

### 2026-12-28 — `imine_formation` fixed: aldehydes and ketones only

Found by running `explore` over an amide shelf (acetamide, acetic acid, ethyl
acetate, acetic anhydride, ammonia, water): 4 of 10 findings were
`imine_formation` firing on the C=O of an amide, an acid or an ester, giving
imidic acids and acyl imidates. The template's carbonyl was a bare `[C]=[O]`.
**Fixed**: it now takes the `_CARBONYL` pattern the acetal, hemiacetal and
`primary_imine_formation` already use. **This reverses three entries below,
each marked Deliberate** (bicarbonate and acetic acid; CO2 giving `CN=C=O`;
"fires on carboxylic acids"). They are left as written, as the ledger does;
the reason they were kept was the demonstration, and that survives (below).

- **Measured, not assumed.** Diffing every pinned run before and after: 7
  findings removed across 5 runs, all of them `imine_formation` on acetic
  acid (`CN=C(C)O`), on CO2 (`CN=C=O`) or on bicarbonate (`CN=C([O-])O`).
  Nothing added. Collisions did not move (the CO2 shelf is still 6; the
  imine/Maillard pair on the sugar shelf is aldehyde chemistry and is
  unchanged). The other ten runs are identical.
- **Regression test, shown to fail first.** Nine acid derivatives (acid,
  carboxylate, ester, amide, anhydride, acyl chloride, CO2, carbonic acid,
  bicarbonate) are refused; acetaldehyde and acetone still react as the
  control. Against the old pattern all nine fail and both controls pass.
- **The worked example is kept, not deleted.** `tests/test_discovery.py` now
  carries the old template verbatim as a local fixture, so the two tests that
  pin "a finding that passes every conservation check and is still wrong" and
  "the sense check catches the imidic acid" still run, on the same
  template as before. `test_cas.py` does the same for the tautomer report.
- **The sense check's reach shrank, and that is the point.** Over all nine
  shelves with all templates, `stable_products` flagged 6 of 219 ranked
  findings from two templates; it now flags 3 of 215 from one,
  `paraffin_dehydrogenation` on ethanol. The README's "1 of 6 novel" example
  was already stale (7 findings) and is now 0 of 6.
- **Open, same pattern, not touched:** `wittig_olefination` and
  `grignard_addition` also write a bare `[C]=[O]`, and both fire on acetaldehyde
  (control), acetic acid, ethyl acetate, acetamide and CO2. For the Grignard
  that is partly real (CO2 gives a carboxylate, an ester takes two
  additions, not the one written); for the Wittig an ester or amide is not
  a substrate. Whether to restrict them is a call for whoever owns those
  templates, so nothing here changes them.

### 2026-12-28 — basic elements, seventh batch

`elements` grows from 86 to 89 templates over the last missing
naturally occurring non-noble-gas elements:

- **At, Ac, Pa**: `hydrogen_astatide_formation` (At- + H+ -> HAt),
  `actinium_acid_displacement` (2 Ac + 6 H+ -> 2 Ac3+ + 3 H2) and
  `protactinium_chlorination` (2 Pa + 5 Cl2 -> 2 PaCl5). Confirmed against
  RDKit and valid on atom and charge balance, with refusal controls.
- **Catalogue and reference tables regenerated**: `KNOWN_REACTIONS` 114 -> 117;
  PubChem and CAS tables 217 -> 223 molecules. No registered shelf baseline
  moved.
- Every naturally occurring element now has a template except the noble gases
  Ne, Ar, Kr and Rn: Ne and Ar have no stable compounds, and RDKit refuses a
  bond to Kr and Rn.

### 2026-12-28 — basic elements, sixth batch

`elements` grows from 79 to 86 templates over seven more elements:

- **Pr, Tb, Pm, Tc, Po, Ra, Fr**: acid displacement for the lanthanides
  Pr/Tb/Pm, technetium(VII) oxide, polonium dioxide, and water reactions for
  radium and francium. Confirmed against RDKit and valid on atom and charge
  balance, with refusal controls for neighbouring elements. Radioactivity and
  decay are noted as hazards but not represented, as elsewhere in the family.
- **Catalogue and reference tables regenerated**: `KNOWN_REACTIONS` 107 -> 114;
  PubChem and CAS tables 203 -> 217 molecules. No registered shelf baseline
  moved.

### 2026-12-28 — deuterium and tritium

Deuterium and tritium are hydrogen isotopes, not new elements.

- Existing isotope-blind templates already accept D2/T2 and preserve the label:
  `hydrogen_oxidation`, `hydrogen_chlorine_combustion`,
  `hydrogen_bromine_combustion`, `hydrogen_sulfide_formation` and acid
  displacement were exercised with `[2H]`/`[3H]` and pass.
- `water_electrolysis` refuses D2O/T2O because their hydrogen atoms are
  explicit graph atoms (RDKit valence failure on the oxygen). Added
  `deuterium_oxide_electrolysis` and `tritium_oxide_electrolysis` in the
  `electrolysis` family (now 3 templates). Mixed HDO is deliberately outside
  both.
- **Catalogue and reference tables regenerated**: `KNOWN_REACTIONS` 103 -> 107;
  PubChem and CAS tables 199 -> 203 molecules. No registered shelf baseline
  moved.

### 2026-12-28 — basic elements, fifth batch (lanthanides, cerium, thorium)

`elements` grows from 76 to 79 templates and covers 13 more elements:

- **`lanthanide_oxidation`** covers La, Nd, Sm, Eu, Gd, Dy, Ho, Er, Tm, Yb
  and Lu as `4 Ln + 3 O2 -> 2 Ln2O3`. Ce is excluded (CeO2,
  `cerium_oxidation`), Pr and Tb form mixed-valence oxides (not written), and
  Pm is radioactive. Sc and Y already have their own templates.
- **`cerium_oxidation`** (`Ce + O2 -> CeO2`) and **`thorium_oxidation`**
  (`Th + O2 -> ThO2`) are separate templates.
- **Catalogue and reference tables regenerated**: `KNOWN_REACTIONS` 100 -> 103;
  PubChem and CAS tables 193 -> 199 molecules. No registered shelf baseline
  moved.

### 2026-12-28 — basic elements, fourth batch

`elements` grows from 71 to 76 templates over five more transition metals:

- **Nb, Ta, Re, Pd, Pt**: `niobium_chlorination`,
  `tantalum_chlorination`, `rhenium_oxidation`, `palladium_oxidation`,
  `platinum_oxidation`. Confirmed against RDKit and valid on atom and charge
  balance, with refusal controls for the neighbouring elements.
- **Catalogue and reference tables regenerated**: `KNOWN_REACTIONS` 95 -> 100;
  PubChem and CAS tables 183 -> 193 molecules. No registered shelf baseline
  moved.

### 2026-12-28 — basic elements, third batch

`elements` grows from 59 to 71 templates over 11 more elements:

- **As, V, Hf, Y, Sc, Tl, Xe, Ru, Rh, Ir, Os**: 12 templates. Arsenic oxide;
  vanadium and thallium with acid; thallium oxide; hafnium, yttrium,
  scandium, ruthenium, rhodium, iridium and osmium oxides; xenon difluoride.
  Every reaction was confirmed against RDKit and validates on atom and charge
  balance, with refusal controls for neighbouring elements.
- **Catalogue and reference tables regenerated**: `KNOWN_REACTIONS` 83 -> 95;
  PubChem and CAS tables 159 -> 183 molecules. No registered shelf baseline
  moved.

### 2026-12-28 — more basic elements, second batch

`elements` grows from 41 to 59 templates over 14 more elements:

- **Rb, Cs, Sr, Ga, In, Ge, Se, Te, Sb, Bi, Zr, Cd, Mo, W**: 18 templates.
  Rubidium and caesium with water and chlorine; strontium oxide and water;
  gallium and indium with acid; germanium, selenium, tellurium, antimony,
  bismuth, zirconium, molybdenum and tungsten oxides; cadmium oxide and acid
  displacement. Every equation was confirmed against RDKit and validates on
  atom and charge balance, with refusal controls for neighbouring elements
  and for an oxide in place of the bare metal.
- **Catalogue and reference tables regenerated**: `KNOWN_REACTIONS` 65 -> 83;
  PubChem and CAS tables 128 -> 159 molecules. No registered shelf baseline
  moved.

### 2026-12-28 — more basic elements, and verified findings catalogued

`elements` grows from 28 to 41 templates over 11 more elements:

- **Be, B, Ba, Ti, Cr, Mn, Co, Ni, Sn, Pb, Hg**: 13 templates covering
  oxidation, barium with water, manganese and cobalt with acid, mercury with
  sulfide. All thirteen equations were unreachable before (no template named
  these bare metals) and all validate against RDKit with atom and charge
  balance. Controls assert the wrong element and an oxide in place of the
  bare metal are refused.
- **Verified findings are catalogued**: the 13 new element reactions and
  `uranium_tetrafluoride_reduction` are now in `KNOWN_REACTIONS` (65
  entries). `tests/test_library.py` and `tests/test_discovery.py` replay and
  reach-check against `library.all_templates()`, so family findings are
  replayed too, not only the organic set. The PubChem and CAS tables grew to
  128 molecules each.
- **No shelf baseline moved**: none of the registered shelves contains these
  metals or has a template that fires on its existing compounds.

### 2026-12-28 — uranium reduction

The previously recorded open choice, now shipped: `UF4 + 2 Mg -> U + 2 MgF2`
as `uranium_tetrafluoride_reduction` in the `uranium` family.

- The template is capped at `U;X4`, so `UF6 + 2 Mg` returns nothing rather
  than reducing UF6 to UF2 + 2 MgF2, which is what the unbounded SMARTS does
  (360 raw product tuples, all `UF2 + 2 MgF2`). `tests/test_uranium.py`
  pins the refusal alongside the four other uranium scope checks.
- `explore` is not changed at the default shelf size: the reduction needs
  three reactants and no registered shelf includes magnesium. The family's
  existing discovery baseline is unchanged. Templates shipped: 308 -> 309.

### 2026-12-28 — bicarbonate as an alcohol: the last carbonic reading closed

The open item from the `acid-base` run. `fischer_esterification` read the OH
of `O=C([O-])O` as an alcohol and gave acetic acid + bicarbonate a mixed
carbonic anhydride. `_CARBOXYL_C` now also guards the alcohol carbon. Not a
broader "no carbonyl on the alcohol side": acetic acid + acetic acid ->
acetic anhydride is a recorded known reaction and stays. Regression test in
`tests/test_library.py`; mutator
`carbonic_acid_is_neither_a_carboxylic_acid_nor_an_alcohol` covers this and
the earlier acid-side fix, and fails on 200 of 200 seeds against the old
SMARTS (88 of 300 on the alcohol side alone) and on none against the fix.

| shelf, families | before | after |
|---|---|---|
| acid_base, organic + `acid_base` | 18 / 11 / 0 | 17 / 11 / 0 |
| acid_base, all | 21 / 14 / 0 | 20 / 14 / 0 |

Each loses the one finding that was the mixed carbonic anhydride; no other
run moved (`tests/test_shelves.py` pins all fifteen).

### 2026-12-28 — uranium templates matched pieces of larger species

`explore` over the `uranium` family, shelf U, UO2, UF4, UF6, O2, H2O, HF, F2.

- **`uranium_tetrafluoride_fluorination` took UF6 + F2 to UF8**, a compound
  that does not exist. The SMARTS `[F][U]([F])([F])[F]` matches the four
  fluorines inside UF6. It scored **1.00**: it balances, is fully specified,
  cites literature, and no listed unstable motif matches. **Closed**, with a
  degree cap `U;X4` and `test_a_template_reads_the_whole_uranium_species_not_a_piece_of_one`.
- **`uranium_dioxide_hydrofluorination` took uranyl fluoride + 4 HF to UF6 +
  2 H2O**, by matching the O=U=O inside UO2F2. Found by probing the siblings
  of the first. **Closed** (`U;X2`).
- **`uranium_hexafluoride_hydrolysis` was safe only because nothing could
  make a UF8.** Capped at `U;X6` and pinned. `uranium_oxidation` already
  carried `X0`.
- **The sense check could not have caught either.** UF8 and the UO2F2 route
  contain none of its motifs, which is the substrate-scope gap its docstring
  names. The fix is in the template, not in `chemtrans.sense`.
- **The same pattern may exist elsewhere: unconfirmed.** A scan of 270
  templates (the default `organic` set was not scanned) found 14 whose
  reactant SMARTS has a heavy-metal centre with two or more neighbours and
  no `X`/`D`/`v` cap: `cerium_air_oxidation`, `gold_ferrous_reduction`,
  `gold_zinc_precipitation`, `iron_ore_reduction`,
  `iron_oxide_hydrogen_reduction`, `kroll_reduction`, `mond_decomposition`,
  `palladium_ammine_formation`, `palladium_zinc_cementation`,
  `platinum_zinc_cementation`, `reductive_elimination`,
  `silver_zinc_precipitation`, `thermite`, `transmetalation`. A screen, not
  a finding: several are ionic complexes whose charge already narrows the
  match, and none has been probed with a larger species. **Open.**

### 2026-12-28 — uranium and the other basic elements

`find_gaps` over 23 basic reactions of uranium, Li, Na, Mg, Ca, Al, Zn, Si,
S and the halogens: **all 23 unreachable** by the 287 templates. Added 21:
17 into `elements` (now 28) and a four-template `uranium` family. After:
all 21 reached; the two uranium reactions I chose not to write are not.

- **Uranium stops at the conversion chemistry** (metal -> UO2 -> UF4 -> UF6 ->
  UO2F2). The reduction to the metal (UF4 + 2 Mg) and the hydride route were
  prototyped, validated and **not shipped**: not basic chemistry of the
  element. Nothing nuclear can be written (a SMARTS edits bonds), and
  `test_isotopes_are_invisible_to_every_template` pins that a labelled
  `[235U]` fires exactly as `[U]`, so a hit is not evidence of enrichment or a
  reactor. No operating temperatures or pressures are recorded on any uranium
  template. **Recorded.**
- **The sibling gaps the last entry left open are closed** for chlorine:
  `lithium_chlorination`, `sodium_chlorination`, plus `lithium_water_hydrogen`.
  Rubidium, caesium and the rest of group 1 remain **open**.
- **Halogen displacement has a direction nothing in the graph holds.**
  Chlorine takes bromide and iodide; bromine takes iodide. The reverse
  returns nothing only because no template is written that way. Pinned.
- **Silicon dioxide is written as the molecule `O=Si=O`**, which it is not (a
  network solid). A graph cannot hold that; in the notes. **Open**, and the
  same for CaO, MgO and ZnO as `O=M`.
- **Two pinned shelves moved by one finding each, both under all templates.**
  `redox` 7 -> 8 (`zinc_oxidation`, Zn + Zn + O2) and `unsaturated` 14 -> 15
  (`hydrogen_bromine_combustion`, H2 + Br2). Collisions did not move (1 and
  2) and none involves a new template. The other thirteen pinned runs pass
  unchanged. `tests/test_shelves.py` baselines updated.

### 2026-12-28 — the elements: P, K, H, N, O, C, Fe, Cu, Au, Ag

`find_gaps` over 14 basic reactions of the ten elements, all templates:
three were already reached by their own families (hydrogen combustion
`hydrogen_oxidation`; carbon burning `carbon_combustion`,
`carbon_partial_oxidation`), as were the N2 controls (`birkeland_eyde_arc`,
`haber_bosch`) and gold with chlorine (`gold_chlorination`). **Eleven were
gaps.** Added as the `elements` family: `hydrogen_chlorine_combustion`,
`phosphorus_combustion`, `phosphorus_pentoxide_hydration`,
`potassium_water_hydrogen`, `potassium_chlorination`, `iron_oxidation`,
`iron_acid_displacement`, `copper_oxidation`, `copper_chlorination`,
`copper_nitric_acid_dissolution`, `silver_tarnish`. After: all reached.

- **Potassium had no template at all**, and `sodium_water_hydrogen` says it
  fires on sodium alone. Phosphorus had only biochemical and fertiliser
  ones, none for the element or its oxide.
- **N, C, O and Au got nothing new.** Their basic reactions exist; a second
  copy is two templates for one reaction. Gold's "basic" reactions are all
  oxidative leaches already in `precious_metals`; gold does not burn, and no
  template says so.
- **RDKit reads P4 as an aromatic cage**, so a SMARTS `[P]` matched nothing
  and the first `phosphorus_combustion` returned no products and no error.
  Matches on atomic number now. Pinned in `tests/test_elements.py`.
- **The only shelf that moved is `redox`, under all templates: 5 -> 7.**
  `iron_acid_displacement` on Fe + 2 H+ and `iron_oxidation` on 4 Fe + 3 O2,
  the latter reached by the guided pass. Collisions did not move (1:
  `copper_cementation` / `iron_displaces_copper`); no new template is in
  one. `tests/test_shelves.py` baseline updated; every other pinned shelf
  passes unchanged.
- **Open:** lithium, sodium and the rest of group 1 with chlorine; Fe3O4 and
  Cu2O, the lower oxides the notes name; iron(III) from nitric acid. All
  unwritten. No template here has a reverse.

### 2026-12-28 — `fumarase` and `ozone_formation` scoped; the two shelves re-run

Both open findings from the `shelves` run are fixed, and the `unsaturated` and
`redox` rows re-measured on top of the `elements` and `uranium` families
(findings / templates / collisions).

| shelf, families | before | after |
|---|---|---|
| unsaturated, all | 15 / 10 / 2 | 12 / 9 / 0 |
| redox, all | 8 / 8 / 1 | 7 / 7 / 1 |

Every other shelf is unchanged. The `unsaturated` collision pair is gone; the
`redox` pair (`copper_cementation`, `iron_displaces_copper`) stands.

- **`ozone_formation` takes the oxygen of water. Fixed.** `[O:3]` matched
  H2O. Writing the regression test found a second defect the shelf had not:
  `[O:1]=[O:2]` matched ozone's own `O=[O+]` pair, so ozone + an oxygen atom
  gave `[O-][O+]=[O+][O-]`, a balanced neutral O4 with every check passing.
  Dioxygen is now two neutral one-neighbour oxygens and the atom
  `[OX0H0+0]`. `ozone_recombination` had the same bare `[O:4]` and took water
  the same way; fixed with it. The old SMARTS is the scope decoy
  `ozone_formation_any_oxygen`.
- **`fumarase` hydrates any alkene. Fixed.** The alkene is now a `CH=CH` with a
  free carboxyl or carboxylate on each carbon, so ethene, propene, cyclohexene,
  styrene, acrylic and crotonic acid, dimethyl fumarate and aconitate are
  refused and fumarate and maleate are not (stereochemistry is still not
  claimed, on purpose). The reverse was as broad, dehydrating ethanol and
  reading malate's carboxyl oxygens as hydroxyls; it now needs a `CH(OH)` and
  a `CH2` that each carry a carboxyl. The old SMARTS is the scope decoy
  `fumarase_any_alkene` (`DECOYS` is 31). Citraconate and mesaconate do not
  match, which the enzyme does not need them to.
- **Same shape, not fixed: `zeldovich_o_plus_n2`.** Its `[O:1]` is a bare
  oxygen too, so water + N2 gives N and NO with two hydrogens gone (seen only
  by `atoms_conserved`). The template is the nitrogen family's. **Open.**

### 2026-12-27 — the `strong_acid_base` family, and its shelf

Nine templates, and a ninth shelf: `Cl`, sulfuric acid, nitric acid, perchloric
acid, `[OH-]`, `O`, `[Na]O`, `O[Ca]O` and `O=C=O`. `chemtrans explore
--max-reactants 2`, findings / templates / collisions, 0 set aside.

| shelf, families | found |
|---|---|
| strong_acid_base, `strong_acid_base` | 10 / 8 / 0 |
| strong_acid_base, organic + `strong_acid_base` | 10 / 8 / 0 |
| strong_acid_base, all | 13 / 11 / 0 (16 / 12 / 0 before the `no2_reduction_by_oxygen_atom` fix) |

The ten in-family findings are the four ionizations, the three oxoacid
neutralizations, the two hydroxide dissociations and the CO2 absorption.
`hydronium_neutralization` is not among them: hydronium is a product on this
shelf, not a substrate. Every other shelf is unchanged by the family.

- **`no2_reduction_by_oxygen_atom` reads nitric acid as NO2. Fixed.** The
  SMARTS was `[O]=[N+][O-].[O]`: nitric acid has that nitrogen and water is an
  `[O]`, so nitric acid + water gave nitrous acid and O2, and nitric acid +
  sodium or calcium hydroxide gave nitrous acid and an O2 bound to the metal.
  Three findings. The water one lost two hydrogens, the hydroxide ones one,
  and only `atoms_accounted` said so. The nitrogen is now `[N+X2]` and the
  oxygen atom `[OX0H0+0]`; nitrate, nitromethane, water, hydroxide and a metal
  hydroxide are refused, with NO2 + O as the control
  (`tests/test_ozone.py`, `tests/test_shelves.py`). The old SMARTS is the
  scope decoy `no2_reduction_any_nitrogen_and_oxygen` (`DECOYS` is 29): nitrate
  and an oxygen atom give nitrite and O2 with every check passing, where the
  nitric acid + water case was the one `atoms_conserved` caught. The same
  shape as `ozone_formation` taking the oxygen of water, fixed in the run below.
- **Scope the family refuses, by design:** sulfonic acids, hydrogen fluoride,
  hydrogen sulfate (as an acid that ionizes), chloric acid, Mg and Be
  hydroxide. Each is a refusal in `tests/test_strong_acid_base.py`, with the
  sound input asserted first.
- **Caught while writing, not shipped:** the sulfur clause of
  `strong_oxoacid_neutralization` first asked for `[OH1]` on the sulfur, which
  the O-H being matched already satisfies, so methanesulfonic acid matched.
  Chemically that product is right, so it is not a decoy, but it was not the
  scope intended; the clause now asks for two single-bonded oxygens.
- **Read, and as named:** the four `*_ionization` templates, the three
  neutralizations, the two dissociations. `hydrohalic_acid_neutralization`
  (acid_base family) and `carbonic_acid_formation` appear in the `all` run
  beside them, as expected; `water_electrolysis` on `O + O` is the existing
  two-water finding.

### 2026-12-27 — the unsaturated and redox shelves, defined; `SHELVES`

`library.SHELVES` registers the eight shelves this ledger has run, by name
(`library.shelf("redox")`), and `tests/test_shelves.py` pins all twelve runs
below, so a moved number fails a test. Only `unsaturated` and `redox` were
new: the substrates of the 7 / 5 and 4 / 4 / 1 rows in the `c8a77e4` entry
were never written down, so those counts cannot be reproduced and are
superseded here, not compared.

- `unsaturated`: `C=C C#C C=CC [H][H] BrBr O c1ccccc1`.
- `redox`: `[Cu+2] [Fe] [Zn] [H+] O O=O`. `[H+]` is a spectator, a control.

`chemtrans explore --max-reactants 2`, findings / templates / collisions. The
CLI and `explore` agree on all twelve; 0 set aside on every run.

| shelf, families | before | after |
|---|---|---|
| organic, organic | 19 / 8 / 0 | 19 / 8 / 0 |
| organic, all | 24 / 13 / 0 | 25 / 14 / 0 |
| ammonia, organic | 12 / 9 / 0 | 12 / 9 / 0 |
| ammonia, all | not run | 19 / 16 / 0 |
| co2, all | 26 / 11 / 6 | 26 / 11 / 6 |
| sugar, all | 91 / 15 / 1 | 91 / 15 / 1 |
| sugar, sugars | 14 / 4 / 0 | 14 / 4 / 0 |
| gold, all | 1 / 1 / 0 | 1 / 1 / 0 |
| acid/base, organic + `acid_base` | 18 / 11 / 0 | 18 / 11 / 0 |
| acid/base, all | not run | 21 / 14 / 0 |
| unsaturated, all | not reproducible | 14 / 9 / 2 |
| redox, all | not reproducible | 5 / 5 / 1 |

  Of the eight runs with a baseline, seven are unchanged. The one that moved
  is `organic, all`: `ammonium_carboxylate_formation` (`CC(=O)O + CN`, 0.6),
  from the `acid_base` family that landed after the baseline. The sugar
  shelf's SMILES are checked against PubChem's two D-glucose forms.

- **`fumarase` hydrates any alkene. Open.** Its SMARTS is `[C]=[C].[OH2]`,
  written naively on purpose for the stereochemistry tests, so ethene and
  propene are substrates. Ethene + water and propene + water collide with
  `markovnikov_hydration` (2 reactions), at 0.6 against its 0.5: the general
  template under the wrong name at the higher confidence, the fourth
  instance of the pattern. Propene also gives 1-propanol from `fumarase`
  alone, the regiochemistry `markovnikov_hydration` exists to exclude. Not
  fixed here: the template belongs to the enzyme tests, and a guard on
  carboxyl neighbours would keep both fumarate and maleate.
  Its reverse, added the same day by `reverse-directions`, is as broad:
  `[C]([O])[C] >> [C]=[C].[OH2]`. Applied with RDKit it dehydrates ethanol
  to ethene, and on malate it returns two ketene products through the
  carboxyl oxygens beside fumarate. Not run through `synthesize`, so which
  of these its checks drop is not known.
- **`ozone_formation` takes the oxygen of water. Open.** `[O:3]` matches
  H2O, so `O=O + O -> O3` and two hydrogens vanish. Only `atoms_accounted`
  sees it (0.80, 2 H in the delta); the others pass. A free oxygen atom
  gives the same ozone with nothing lost.
- **The redox pair stands.** `copper_cementation` (0.7) and
  `iron_displaces_copper` (0.8) still return `Cu2+ + Fe -> Cu + Fe2+`.
  `zinc_displaces_copper` has no twin, so the pair is Fe only. **Open**,
  unchanged.
- **Read, and as named:** `cumene_alkylation`, `aromatic_bromination`,
  `alkene_hydrogenation`, `alkene_bromination`, `olefin_dimerization` and
  `alkyne_semihydrogenation` on the unsaturated shelf; the three
  displacements and `water_electrolysis` on the redox shelf.
- **Gap, not a defect:** `Zn + H+` and `Fe + H+` return nothing; no template
  takes an active metal with an acid. Ethyne reaches only the semihydrogenation.
  `find_gaps` was not run on either shelf.
- Collisions on these runs are now counted by the test, run by run. There is
  still no sweep over an arbitrary shelf.

### 2026-12-26 — organic set + `acid_base` over an acid/base shelf, and the carbonic acid fix

`chemtrans explore "CC(=O)O" "CN" "N" "[OH-]" "[H+]" "Oc1ccccc1" "OC([O-])=O"
--family organic --family acid_base --max-reactants 2`. 21 findings, 0
invalid; 18 after the fix below. 9 of the 21 came from five of the ten new
templates and were the expected ones: protonations, the phenoxide, the
ammonium acetates, bicarbonate to CO2.

- **Bicarbonate read as a carboxylic acid. Fixed.** `fischer_esterification`,
  `amide_formation` and `primary_amide_formation` take `[C](=[O])[OH]`, which
  is also the monoanion's carbon. Three findings were wrong in that way: a
  carbonate anhydride, a carbamate and a methylcarbamate. Each balanced,
  conserved charge and sanitized. `_CARBOXYL_C` now excludes a carbon with a
  second oxygen; formic acid still matches. Regression test in
  `tests/test_library.py`; the old `amide_formation` is the
  `amide_formation_any_carboxyl` scope decoy (`DECOYS` is 28).
  `acid_base`'s own templates are untouched: bicarbonate as a proton donor
  is what `ammonium_carboxylate_formation` says it is.
- **Bicarbonate as an alcohol. Was open; closed 2026-12-28.** `fischer_esterification` still gives
  acetic acid + bicarbonate -> a mixed carbonic anhydride, reading the
  carbonic OH as an alcohol. The same acylal reading the `acetal_formation`
  entries record. Closed 2026-12-28, see the entry for `carbonic-alcohol`.
- **`imine_formation` on bicarbonate and on acetic acid. Deliberate.** It
  matches any C=O, which `tests/test_discovery.py` and `test_maillard.py`
  rely on as the suspect finding. Unchanged.
- **`decarboxylation` of acetic acid, 0.80 in triage. Not a defect.** Its
  confidence is 0.3, short of `confident_template`, by design.
- **Not measured:** collisions on this shelf, and the shelf with
  `basic_chemistry`, where `mineral_acid_neutralization` would pair the
  proton and hydroxide.

### 2026-12-26 — the three remaining gaps: ammonia (imine, amine), ether, hemiacetal

`find_gaps` over the seven transformations from the run below, before and
after four new templates. After: all seven are reached by the full library
and five by the organic set (ethene and 3-hydroxybutanal still need
`--family all`).

- **Four templates, one breadth guard.** `primary_imine_formation`,
  `alcohol_amination`, `dehydrative_etherification`, `hemiacetal_formation`.
  The two alcohol-side templates and the amination take only a *simple*
  carbinol (no neighbouring carbon bearing oxygen). Without it, a polyol
  would pair every hydroxyl with every other: the `acetal_formation` pattern
  on the sugar shelf. The guard is checked: glycerol is refused by all
  three; `CC(=O)O`, an ester, an acyl chloride and a carboxylate are
  refused by the imine and hemiacetal templates.
- **Re-measured against the old baselines first.** With the new templates
  stashed the sweeps reproduced the table above (14/6, 19/11, 23/10,
  89/13, sugars 14/4), so the movement below is the templates and nothing
  else.

| shelf | before | after |
|---|---|---|
| organic, six substrates | 14 / 6 | 19 / 8 |
| all, six substrates | 19 / 11 | 24 / 13 |
| all, CO2 | 23 / 10 | 26 / 11 |
| all, sugar | 89 / 13 | 91 / 15 |
| organic, ammonia shelf | 8 / 5 | 12 / 9 |

  Findings / templates. Collisions did not move (CO2: 6, sugar: 1, six: 0),
  and none involves a new template. The sugars family alone is unchanged at
  14 / 4. The unsaturated and redox rows were not re-measured.
- **What the sugar shelf gained is two findings, not a flood.** Open-chain
  glucose + methanol -> its methyl hemiacetal, and methanol + methanol ->
  dimethyl ether. The hemiacetal's new C1 is written without stereochemistry,
  which is what the template does, not what the flask gives. **Recorded.**
- **`dehydrative_etherification` and `alcohol_dehydration` can both claim
  ethanol.** One writes the ether, the other ethene; the real split is
  temperature, which neither template carries. Not a collision (different
  products), but a reader of a sweep sees both. **Open.**
- **Confidence is 0.3-0.4 on all four, on purpose.** N-H imines and
  acyclic hemiacetals are not isolable in general, and the amination
  gives three amines at once. They score 0.80 in triage, short of
  `confident_template`, for that reason.

### 2026-12-26 — `find_gaps` on the ammonia shelf, and `primary_amide_formation`

Seven transformations over `CC(=O)O CCO CC=O N`, chosen by hand, not
enumerated. Before: none reached by the organic set; ethene and
3-hydroxybutanal reached only with `--family all`.

- **Ammonia reacted with nothing, and one cause covered two rows.**
  `amide_formation` and `imine_formation` both write the nitrogen as
  `[NH2][C]`, so a nitrogen with no carbon never matched; acetamide was
  unreachable. **Fixed (amide only)**: `primary_amide_formation`, `[NH3]`
  in, `[NH2]` out. Control: the old template still fires on methylamine,
  the new one does not, and the old one still returns nothing on ammonia.
- **Re-run, same shelf, `max_reactants=2`:** 8 findings over 5 templates,
  0 set aside, 0 novel against `known_molecules()`. The new one is
  `CC(=O)O + N -> CC(N)=O + O`, scored 1.00. The six-substrate shelf
  returns the same 14 (organic) / 19 (all) and the CO2 shelf the same 23
  (all): no neighbouring sweep moved.
- **Still gaps, deliberately not touched:** ethanimine (`CC=N`) and
  ethylamine (`CCN`) from ammonia; diethyl ether from two ethanols; a
  hemiacetal. **Open.** The imine needs an NH imine, which is a different
  claim from the N-substituted one `imine_formation` makes.

### 2026-12-26 — `CC(=O)O CCO CC=O N`, and three acetals added to `KNOWN_REACTIONS`

Organic set, `max_reactants=2`, guided pass on. 7 findings, 4 templates,
0 collisions, 0 set aside. Ammonia reacted with nothing.

| template | findings |
|---|---|
| `fischer_esterification` | 2 |
| `acetal_formation` | 3 |
| `decarboxylation` | 1 |
| `primary_alcohol_oxidation` | 1 |

- **Four of the seven were already recorded.** Both Fischer findings,
  decarboxylation and the ethanol oxidation have `KNOWN_REACTIONS` entries.
  Against `known_molecules()` the run had **3 novel**, all `acetal_formation`.
- **Three entries added**, each replayed against RDKit: acetaldehyde with two
  ethanols (1,1-diethoxyethane), with acetic acid and ethanol
  (1-ethoxyethyl acetate), and with two acetic acids (ethylidene diacetate).
  Re-run against `known_molecules()`: **0 novel**. The score is unchanged
  (the CLI's known set is the shelf).
- **The two acyloxy acetals are a reading of the template, not chemistry the
  template was written for.** `acetal_formation` takes the acid's OH as an
  alcohol. Nothing here says the acid competes with ethanol, or that either
  product forms under any conditions. **Recorded** in the entries' notes.
- Replay is order-sensitive: the template wants the carbonyl first, so
  `CC(=O)O + CC=O + CCO` returns nothing and `CC=O + CC(=O)O + CCO` returns
  the acetal. `explore` permutes, `predict` does not. **Not a defect**, but
  worth knowing when writing an entry.

### 2026-12-26 — eight shelves and seven targets on `c8a77e4`

Both directions, after the disconnections merged. All eight forward sweeps
returned exactly what they returned before: a disconnection changes
`synthesize` and nothing `explore` does, and the identical counts are the
evidence for that rather than an argument that it should be so.

| shelf | findings | templates | collisions |
|---|---|---|---|
| organic, six substrates | 14 | 6 | 0 |
| all 252, six substrates | 19 | 11 | 0 |
| all 252, CO2 | 23 | 10 | 6 |
| all 252, sugar | 89 | 13 | 1 |
| sugars family, sugar | 14 | 4 | 0 |
| all 252, gold | 1 | 1 | 0 |
| all 252, unsaturated | 7 | 5 | 0 |
| all 252, redox | 4 | 4 | 1 |

- **A third collision pair, and this one is two shipped templates for one
  reaction.** On the redox shelf `copper_cementation` (metallurgy, 0.7) and
  `iron_displaces_copper` (metal_displacement, 0.8) both return
  `Cu2+ + Fe -> Cu + Fe2+` from the same two molecules. Neither is wrong and
  neither template's notes mention the other, so a caller sweeping both
  families gets the reaction twice at two confidences. **Open.**
- **One general template produced 66 of the 89 findings on the sugar
  shelf.** `acetal_formation` acetalizes a sugar's carbonyl with other
  sugars' hydroxyls, giving mixed acetals between two hexoses in every
  combination the shelf allows; `fischer_glycosidation`, which is the
  template for that chemistry, gave 11. Nothing here is unbalanced or
  unsanitary -- it is a breadth problem, and it means a sweep's output is
  dominated by whichever template has the loosest pattern rather than by
  what a curator would look at first. **Open**, and related to the
  `acetal_formation` entry below: the same loose carbonyl.
- **The backward search reaches six of seven targets.** Acetophenone,
  biphenyl, cyclohexene, sorbitol and ethyl acetate all return a route.
  Two do not, and both are the arity gap rather than a defect:
    - **methyl glucoside**: `find_gaps` reports it *reachable* forwards by
      `fischer_glycosidation`, and `synthesize` returns 0 routes, because
      that template also writes water and so could not take a disconnection.
      The first concrete casualty of the single-product restriction.
    - **acetic acid from ethanol**: two forward steps, and
      `aldehyde_oxidation` has no backward rule yet. It writes one product,
      so a disconnection is possible and was simply not among the thirteen;
      adding it would make this target a two-step backward route.

### 2026-12-26 — `synthesize` over the whole library, before and after disconnections

Not an `explore` sweep: the backward search, run on targets whose forward
reaction the library already performs.

- **Retrosynthesis could reach 15 of 252 templates.** `synthesize` expanded
  only templates marked `reversible`, so acetophenone, biphenyl, cyclohexene,
  1,2-dibromoethane, isopropylbenzene, N-methylmethanamine and sorbitol all
  returned **0 routes** while the forward template made each of them
  happily. **Fixed**: a disconnection is a planning rule, not a claim that
  the reaction runs backwards, so it is a separate field and the search uses
  both. Thirteen single-product templates now carry one and all seven
  targets above return a route.
- **`amadori_rearrangement` produces nothing on a sugar with stereochemistry.**
  Found while writing a disconnection for it. The product side writes
  `[C:4]=[O:5]` without resetting C2's hydrogen count, so where that carbon
  is a defined stereocentre -- `[C@H]`, which is how anyone writes D-glucose
  -- the product has a five-valent carbon and RDKit refuses it:

      CN=CC(O)C(O)C(O)C(O)CO           -> CNCC(=O)C(O)C(O)C(O)CO
      CN=C[C@H](O)[C@@H](O)...CO       -> nothing (AtomValenceException)

  So the Maillard pair does not chain on real glucose: `maillard_schiff_base`
  gives the Schiff base and the Amadori step silently drops it. Every test
  in `tests/test_maillard.py` uses flat SMILES, which is why the green
  suite never showed it. The fix looks like one token (`[CH0:4]`).
  **Fixed** on 2026-12-31; see the entry at the top of this file. It was
  one token, and the entry records what else was missing around it.
- A disconnection can be wrong in a way nothing catches: it balances, it
  sanitizes, and it plans a route that does not run. The round trip --
  forward, then disconnect, then require the forward reactants back -- is
  the oracle, and a decoy that fails it ships beside the tests.

### 2026-12-26 — the sugars family, and all 252 templates over a sugar shelf

Shelf: beta-D-glucopyranose, open-chain D-glucose, methanol, methylamine, H2,
HCN. The family alone gives 14 findings over all four of its templates; the
whole library gives 89 over 13.

- **A fragmenting reduction passed every check.** Written on the way to
  `aldose_reduction_to_alditol`: the product-side dot fell between C1 and C2,
  so the reduction cleaved the chain it was meant to reduce and returned
  `[CH2]O` and a five-carbon radical. `rdkit_parse_and_sanitize`,
  `charge_conserved`, `atoms_conserved` and `no_atoms_created` all returned
  True, the atom delta was empty, there were no warnings — a fragmentation
  moves no atoms. Caught by reading the product. **Recorded** as the first
  `product_connectivity` decoy, a fourth stage: the three that existed
  describe a failed check, a product RDKit refuses, and a wrong substrate
  class, and none of them is this.
- **`imine_formation` and `maillard_schiff_base` collide on glucose +
  methylamine**, giving the same Schiff base from the same two molecules.
  Looked at, and **not a defect**: unlike the CO2 pair below, neither is
  wrong. The imine is the general name for the same first step and the
  Maillard template is the specific one, which is what README already says
  about the pair. A collision is a prompt to look, not a verdict.
- No collision inside the family, and the four templates do not overlap each
  other or the carbohydrate chemistry already in `wood_pyrolysis`,
  `maillard`, `photosynthesis` and the standard set.
- The sugar shelf is the richest tried so far: 89 findings against 23 for the
  CO2 shelf and 19 for the organic one, because a hexose carries six hydroxyls
  and an aldehyde, and most of the library's organic templates want one of
  those.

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
  higher confidence. Third instance of the pattern. **Fixed** on 2026-12-31;
  see the entry at the top of this file.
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

### 2026-12-27 — sense check over every shelf, every family

- **`stable_products` added to triage** (`chemtrans/sense.py`). Over all nine
  shelves with all 276 templates it flags 6 of 218 ranked findings, from two
  templates, and none of the 50 `KNOWN_REACTIONS` products.
- **`imine_formation` on an acid no longer scores 1.0.** Its product,
  `CN=C(C)O`, is an imidic acid and scores 5/6. The finding is still a
  conservation-clean wrong answer, so the worked example it was for now
  lives in `test_the_wrong_reaction_scores_as_high_as_the_right_one`, with a
  methyl transfer whose products are stable. The entry above is as written
  at the time.
- **`paraffin_dehydrogenation` matches ethanol** and gives vinyl alcohol
  (`C=CO`, an enol) in the organic, ammonia and co2 shelves. Flagged by the
  new check; the template's scope is **open**. The check sees the enol, not
  the scope: a substrate whose dehydrogenation product is stable would pass.
- **Left unflagged on purpose:** carbonic, alkylcarbonic and carbamic acid
  (the library ships templates for them), nitric oxide, and bare metal atoms,
  which RDKit reports with radical electrons.

## Standing gaps these runs did not close

- **No validator can see a scope or a connectivity mistake.** Charge, mass and
  sanitization are necessary and not sufficient; all four bugs above obey
  them. The `scope` and `product_connectivity` decoy stages record such a
  mistake but do not detect one. A fragment-count check would close the
  second: nothing in the package asserts that a template's product count is
  what its SMARTS intends, and the fragmenting reduction would have failed
  such a check the moment it was written.
- **Nothing sweeps for collisions.** Two templates returning identical
  products from identical reactants is the signal that found two of the three
  bugs, and it is read by hand each time. A sweep over all 385 templates would
  find the siblings of these without anyone reading a SMARTS. Two of the four
  shelves tried have a collision on them, and one of those two was not a
  defect, so such a sweep reports candidates for a curator rather than
  failures.
- **280 templates are still unreachable backwards**, down from 317 on
  2026-12-31. (It was recorded here as 273, which was 377 minus 104: the
  count was taken before the `steam` family's eight templates landed and
  was not re-taken. 385 minus 105 is 280.) Every single-product template that could take a disconnection
  now has one bar four (below), so what is left needs a reverse of arity 2
  or more: the forward reaction's other products must be in the frontier,
  which is a more demanding rule to write than a disconnection that
  consumes the target alone.
- **The two hydrogenations have no disconnection on purpose.**
  `alkene_hydrogenation` and `alkyne_semihydrogenation` would disconnect
  every C-C single bond to an alkene, because nothing in the product says
  which bond was once a double one. Breadth that large is the shape of the
  over-match bugs above, so they were left out.
- **`confidence` is not calibrated.** The CO2 collision above is ranked by it:
  0.5 for the wrong name, 0.4 for the right one. It is a curator's number.
