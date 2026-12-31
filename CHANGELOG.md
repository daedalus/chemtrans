# Changelog

Notable changes, newest first. Dates are UTC.

## Unreleased

### The acylal: both acetal alcohol slots must be alcohols

- **`acetal_formation` took an acid in an alcohol position.** `[OH1][C]` is
  any O-H on a carbon, so a carboxylic acid, a carboxylate, carbonic acid
  and bicarbonate all stood in for an alcohol. Both slots are now
  `[OX2H1][CX4]`.
- The products were real molecules reached by a route that does not exist.
  Ethylidene diacetate is a genuine compound, CAS 542-10-9, made from
  acetaldehyde and acetic **anhydride**; the template made it from the acid.
  Nothing was unbalanced or unsanitizable, which is why no validator
  objected.
- **The argument that kept it does not hold.** The breadth was defended by
  analogy to the esterification writing an anhydride from two acids. That
  dehydration is a real preparation; an acylal from the acid is not.
  `fischer_esterification` is deliberately unchanged, with a test that says
  why.
- Two `KNOWN_REACTIONS` entries pinned the acylal and are removed. Both
  described themselves as "a graph edit, not a route anyone has run", so
  the suite was replaying as a known reaction something recorded as not
  being one.
- The rejected version is kept as the `acetal_formation_any_hydroxyl` scope
  decoy, the registry's eighth, caught by nothing and refused by the shipped
  template.
- **What it cost: no template and no real substrate.** 95 templates fire on
  the union of all ten shelves, the same 95 as before. Methanol, ethanol,
  isopropanol and ethylene glycol all still acetalize, which the test
  asserts first. Union findings 523 -> 465, `acetal_formation` 240 -> 182,
  the grouped listing 218 -> 192 entries. Shelf baselines moved only where
  acetic acid is on the shelf (organic, ammonia), and their template counts
  did not move at all.
- The sugar shelf is unchanged. A polyol's hydroxyls are sp3 alcohols and
  all of them really do react; no local SMARTS separates a sugar from
  ethylene glycol. That is the regiochemistry problem, handled by the
  listing's grouping and `unambiguous_outcome`.
- Three counts in README's decoy section had drifted -- it claimed five
  decoys are caught by nothing where the registry held eight -- which is
  what that section's own test exists to prevent. The drifted counts are
  now checked against the registry too.

### A seventh triage criterion, so the score can order something

- **Fixed: `triage_is_a_stable_order_over_findings` asserted that an
  unlimited report lists one entry per ranked finding.** The variant
  grouping made that false, and the property was not updated with it: the
  campaign that shipped the grouping passed only because no seed in it
  produced a reactant set with more than one outcome. CI found it on the
  next run, at seed 933776445, with "an unlimited report listed 2 of 4
  ranked findings". The property now asserts that the grouped listing
  *accounts for* every ranked finding through `variants`, that grouping
  never invents entries, and that the ungrouped listing still carries one
  entry each. Sabotaging the listing makes it fail on 15 of 60 seeds, so it
  is still an oracle.

- **`unambiguous_outcome`**: met when the template had one way to act on
  these reactants, unmet when it had several differing only in which
  position reacted. On the union of all ten shelves the other six criteria
  are met by 95% of findings or more -- `fully_specified` and
  `curated_transformation` by every single one -- and **74% of findings
  scored a flat 1.0**, so the score ordered almost nothing and the tiebreak
  did the work. The new criterion **takes the top band from 74% to 23%**,
  121 findings over 70 templates.
- `Discovery` carries `outcomes`: how many product sets the template gave
  for that reactant set. `explore` counts it per reactant set, where it is
  known, rather than from the finished list, which a caller may filter. It
  counts what was kept, so `require_valid` and `novel_only` narrow it and
  `per_combination` caps it. It defaults to 1, so a `Discovery` built
  outside `explore` is not penalised for a count nobody recorded.
- The score is still over seven criteria, so `5/6` became `6/7` wherever a
  test pinned the arithmetic.
- **What this does not fix**: the range is structurally narrow. Two criteria
  are met by every finding of any sweep of the shipped library, so they
  contribute a fixed two sevenths and can order nothing. They are kept
  because they guard what the report claims. Three distinct scores came out
  of the union, against three before -- the change is which findings sit in
  the top band, not how many bands there are.

### The report lists reactions, not regiochemistry

- **`triage_report` collapses a reactant set's regiochemical variants**, one
  entry per template and reactant set, each carrying `variants`. No template
  in the library has regioselectivity, so a reactant set with several
  reactive positions returns one finding per position: on the cross-shelf
  union one `acetal_formation` set gave 25 products differing only in which
  of a sugar's hydroxyls reacted, and that template held 240 of 523
  findings. The listing now shows its 56 reactant sets. 184 of the 240 were
  one reaction's regiochemistry counted over again.
- `group_variants=False` restores the previous listing. `total`, `ranked`
  and `met_counts` are unchanged and still cover every finding, and
  `truncated` now means the listing does not show every ranked finding,
  whether shortened by `limit` or collapsed by grouping.
- `render_report` says "N further products from these reactants, differing
  only in which position reacted" instead of printing them. Its per-finding
  body moved to `_finding_lines` to stay under the complexity ratchet.
- Not changed: the acylal an acid in an alcohol position produces. It is
  deliberate, argued in `test_regression_the_acetal_does_not_fire_on_carboxylic_acids`
  on the same breadth that lets the esterification write an anhydride from
  two acids, and pinned by two `KNOWN_REACTIONS` entries. It accounts for 58
  of the 240 and narrowing it is a chemistry decision, not a reporting one.

### The acetal/carbonate collision on the CO2 shelf

- **Fixed: `acetal_formation` acetalized CO2 into the dialkyl carbonate.** Six
  findings on the `co2` shelf came back twice, from this template at
  confidence 0.5 and from `dialkyl_carbonate_formation`, which owns the
  transformation, at 0.4. `_KETONE_OR_ALDEHYDE_C` opened with a bare `[C;`
  and excluded only `[CX3](=O)[OX2]` and `[CX3](=O)[NX3]`: both name CX3
  carbons, and CO2's carbon is CX2, so neither exclusion reached it. The
  constant is anchored to `[CX3;`, as its sibling `_CARBONYL` already was.
- **The same fix closes `aldol_addition`**, which wrote
  `CC=O + O=C=O -> O=CCC(=O)O` -- a carboxylation reported as an aldol
  addition. It, `aldehyde_oxidation` and `cannizzaro` were protected only by
  the `;H1` each appends, not by the carbonyl pattern.
- `carbonyl_templates_skip_acid_derivatives` now draws CO2, carbonic acid and
  bicarbonate as well. Reverted, it reports a failure on 7 of 120 seeds and
  names both templates; with the fix, 0 of 300. It found the aldol case,
  which a by-hand sweep had missed by only putting CO2 in the first slot.
- The `co2` shelf baseline moves to **21 findings over 11 templates, 0
  collisions**, from 27 over 12 with 6.

### The Amadori rearrangement and a stereocentre

- **Fixed: `amadori_rearrangement` returned nothing for any real sugar.** The
  product pattern `[C:4]=[O:5]` kept the hydrogen that `[C@H]` writes
  explicitly and added the double bond on top, giving carbon five bonds, so
  the product would not sanitize and `predict` returned an empty list -- the
  same answer it gives for a substrate the template does not cover.
  `[CH0:4]` drops the hydrogen. Step 1 handled stereochemistry fine, so the
  two-step sequence stopped halfway and returned the Schiff base as if that
  were the end of it.
- **Both Maillard steps are now in `KNOWN_REACTIONS`**, which neither was.
  Written with open-chain D-glucose as it actually is, so the replay covers
  the configuration. Every test in `tests/test_maillard.py` used flat SMILES,
  which is why this survived.
- **New regression mutator `a_defined_stereocentre_does_not_stop_a_template`**:
  a template that fires on a flat substrate must go on firing when a carbon
  is given a configuration, swept over the whole library. It catches the bug
  on 9 of 40 seeds with the fix reverted and is silent on 200 with it.
  Neither `KNOWN_REACTIONS` nor the fuzz corpus held a molecule with a
  stereocentre, so it builds its own substrates.
- A sweep of all 385 templates over 21 flat/stereo pairs and 10 partners
  found no other template with this defect.
- `specs/Retrosynthesis.tla` records why the models could not have caught it:
  a rule whose product will not sanitize is, in an abstract relation over
  abstract molecules, a rule that did not apply, and that behaviour is legal
  there. The gap cannot be closed at that level of abstraction.

### CI ran a different command than the docs

- **`pythonpath = ["."]` in the pytest config.** `tests/test_cas.py` imports
  `tools.cas_numbers`, and the editable install exposes only `chemtrans`, so
  `tools` resolved under `python -m pytest` -- the command `AGENTS.md` gives --
  and not under the bare `pytest` CI runs. Three pytest jobs were failing at
  collection while the suite was green locally. The key makes the two
  invocations agree.
- **The lint job installs the `cas` extra.** `chemtrans/cas.py` imports
  `chemicals.identifiers`; without the extra, mypy reported an unresolvable
  import that is not in the baseline and the ratchet failed. Running mypy
  locally with `chemicals` present passed, which is why it was not seen first.
- Both were red on `main` before this, and both are pinned by
  `test_regression_bare_pytest_can_import_tools` and
  `test_regression_the_lint_job_installs_the_extra_mypy_needs`.

### Steam

- **New `steam` family, eight templates**: water above its boiling point as a
  reagent. Methanol, ethanol and ethane steam reforming; steam dealkylation of
  an aromatic methyl; iron, zinc and magnesium reduced by steam; and calcium
  carbide to acetylene. All eight in `KNOWN_REACTIONS`, a `steam` shelf that
  reaches every one of them, and `tests/test_steam.py`.
- **Nothing already shipped is repeated.** Methane reforming stays in
  `fertilizer`, coke to water gas and dry reforming in `syngas`, the shift in
  `syngas` and `fischer_tropsch`, thermal cracking in `petrochemistry`,
  slaking in `solvay_process`, calcium in liquid water in `elements`. Tests
  assert each still works and is not in the new family.
- **`iron_steam_oxidation` is reversible**, with an arity-2 reverse: it
  consumes the oxide and the hydrogen, so the step it records balances, and
  the search cannot reach it from a bare oxide because the hydrogen is not on
  the frontier. Written that way on purpose -- arity 1 would fire and record
  two hydrogens out of nowhere.
- Shelf baselines moved: `co2` 25 -> 27 findings over 12 templates,
  `redox` 7 -> 9 over 9. Both from the new templates, both recorded in
  `FINDINGS.md`.

### Backward rules for the single-product templates

- **44 templates gain a backward rule**, taking the set `synthesize` can
  expand from 60 to 104 of 377. Two are reverses (`ribulose_phosphate_epimerase`,
  `ammine_complexation`); 42 are disconnections, most of them the elements:
  16 oxides back to the metal or element and oxygen, 2 sulfides back to the
  elements, 5 noble gases back from their protonated form, the halides and
  chlorometalates, and the SO3, oleum, ozonide, cumene hydroperoxide and
  aryl-palladium pairs. Every one is checked by the round trip in
  `tests/test_disconnections.py`, which is also where its forward input is
  recorded.
- **Four single-product templates are left without one, with reasons.**
  `amine_protonation` matches any amine class; `ethylenediamine_chelation`
  closes a ring of dative bonds; `hydrogen_astatide_formation` and
  `hydroxide_co2_absorption` return nothing from the written-out reversal.
  The C--C-breadth cases are still refused.
- **Two reverses record a step that does not balance**, now measured rather
  than only described: `fischer_esterification`'s step is short of an H2O
  and `ketone_reduction`'s gains two hydrogens from nothing. Both allowances
  were already declared in `tests/test_reversibility.py`; the consequence for
  the recorded step was not. Pinned, with a sound reverse as the control.
- **README correction**: `fischer_esterification`'s reverse is arity 1, not
  the arity-2 example the Disconnections section gave for a template that
  also writes water. That example is `fischer_glycosidation`.

### Deuterium combustion

- **`hydrogen` adds `deuterium_combustion`**: `2 D2 + O2 -> 2 D2O`, with the
  deuteriums named in the SMARTS. `hydrogen_oxidation` already gives the same
  products from D2, so a library holding both reports the reaction twice;
  the new template refuses H2 and T2, which the old one accepts. In
  `KNOWN_REACTIONS`. `tests/test_hydrogen_isotopes.py`, `test_hydrogen.py`.

### Triage reads pKa

- **A bare `[H+]` is read as hydronium.** `transfer_between` now judges
  `B + [H+] -> BH+` as `B + H3O+`, so the proton findings (`amine_protonation`,
  `carboxylate_protonation`, `mineral_acid_neutralization`) carry a verdict
  instead of none. BH+ must be the only product: `bicarbonate_acidification`,
  which ends at water and CO2, still gets none. The row in `test_pka.py` that
  pinned `["CN", "[H+]"]` as `None` is now a positive case.
- **`Triaged.transfer`**: a finding that is a proton transfer between two
  species in `chemtrans.pka` carries the table's verdict. New
  `transfer_between(reactants, products)` returns a `ProtonTransfer` or `None`
  and never raises. The report prints a `proton transfer:` line, the JSON
  report a `proton_transfer` object. Not a criterion and not in `score`: a
  seventh would be vacuous for most findings and rescale all of them. A
  disfavoured transfer sorts after equal-scoring findings. Found by a
  discovery run in which the ammonium salt of ammonia and bicarbonate (delta
  pKa -1.08) ranked 1.00 beside the favoured ones.

### Catalogue: core reactions and the reactivity series

- **28 `KNOWN_REACTIONS` entries** for templates already shipped but not
  recorded: ten core textbook transformations (dehydration, decarbonylation,
  aldol, isomerization, protonations, ozone formation, methane combustion,
  silver chloride precipitation) and the full reactivity series (metal and
  halogen displacement, metal-acid displacement, metal-water hydrogen, and
  cementation). `KNOWN_REACTIONS` is now 149 entries; PubChem and CAS tables
  cover 260 molecules. No new templates.

### Noble gas protonation

- **New `association` templates** for neon, argon, krypton and radon
  protonation (`neon_protonation`, `argon_protonation`,
  `krypton_protonation`, `radon_protonation`), each `[X] + [H+] -> [XH+]`
  as gas-phase ions, confidence 0.5, `tests/test_elements.py`.
- **`elements` grows from 89 to 93** with the four noble gas protonation
  templates. Library 376 templates, 36 families. All four are in
  `KNOWN_REACTIONS` (now 121 entries); the PubChem and CAS tables now cover
  231 molecules.

### Basic elements, seventh batch

- **`elements` grows from 86 to 89** with astatine, actinium and
  protactinium. New templates: `hydrogen_astatide_formation`,
  `actinium_acid_displacement`, `protactinium_chlorination`. Library 372
  templates, 36 families. All three are in `KNOWN_REACTIONS` (now 117
  entries); the PubChem and CAS tables now cover 223 molecules.
  `tests/test_elements.py`.

### Basic elements, sixth batch

- **`elements` grows from 79 to 86** with praseodymium, terbium, promethium,
  technetium, polonium, radium and francium. New templates:
  `praseodymium_acid_displacement`, `terbium_acid_displacement`,
  `promethium_acid_displacement`, `technetium_oxidation`,
  `polonium_oxidation`, `radium_water_hydrogen`,
  `francium_water_hydrogen`. Library 369 templates, 36 families. All seven
  are in `KNOWN_REACTIONS` (now 114 entries); the PubChem and CAS tables now
  cover 217 molecules. `tests/test_elements.py`.

### Deuterium and tritium

- **`electrolysis` adds `deuterium_oxide_electrolysis` and
  `tritium_oxide_electrolysis`**: `2 D2O -> 2 D2 + O2` and
  `2 T2O -> 2 T2 + O2`. `water_electrolysis` cannot carry D2O or T2O because
  their hydrogen atoms are explicit graph atoms; the isotope-specific
  templates map them. Existing isotope-blind hydrogen and element templates
  already accept D2 and T2 and keep the label.
- **Catalogue**: `KNOWN_REACTIONS` gains four entries (D2 and T2 oxidation
  through `hydrogen_oxidation`, and the two heavy-water electrolyses), now
  107. The PubChem and CAS tables now cover 203 molecules. Library 362
  templates, 36 families. `tests/test_hydrogen_isotopes.py`.

### Basic elements, fifth batch

- **`elements` grows from 76 to 79** and now covers the trivalent
  lanthanides (La, Nd, Sm, Eu, Gd, Dy, Ho, Er, Tm, Yb, Lu) through
  `lanthanide_oxidation`, plus `cerium_oxidation` and `thorium_oxidation`.
  Cerium is excluded from the generic sesquioxide template because it gives
  CeO2; Pr and Tb form mixed-valence oxides and Pm is radioactive, so none
  of the three is written. Library 360 templates, 36 families. All three are
  in `KNOWN_REACTIONS` (now 103 entries); the PubChem and CAS tables now
  cover 199 molecules. `tests/test_elements.py`.

### Basic elements, fourth batch

- **`elements` grows from 71 to 76** with niobium, tantalum, rhenium,
  palladium and platinum. New templates: `niobium_chlorination`,
  `tantalum_chlorination`, `rhenium_oxidation`, `palladium_oxidation`,
  `platinum_oxidation`. Library 357 templates, 36 families. All five are in
  `KNOWN_REACTIONS` (now 100 entries); the PubChem and CAS tables now cover
  193 molecules. `tests/test_elements.py`.

### Basic elements, third batch

- **`elements` grows from 59 to 71** with 11 more elements: arsenic,
  vanadium, hafnium, yttrium, scandium, thallium, xenon, ruthenium,
  rhodium, iridium and osmium. New templates: `arsenic_oxidation`,
  `vanadium_acid_displacement`, `hafnium_oxidation`, `yttrium_oxidation`,
  `scandium_oxidation`, `thallium_acid_displacement`, `thallium_oxidation`,
  `xenon_difluoride_formation`, `ruthenium_oxidation`, `rhodium_oxidation`,
  `iridium_oxidation`, `osmium_oxidation`. Library 352 templates, 36
  families. All 12 are in `KNOWN_REACTIONS` (now 95 entries); the PubChem and
  CAS tables now cover 183 molecules. `tests/test_elements.py`.

### More basic elements, continued

- **`elements` grows from 41 to 59** with 14 more elements: rubidium,
  caesium, strontium, gallium, indium, germanium, selenium, tellurium,
  antimony, bismuth, zirconium, cadmium, molybdenum and tungsten. New
  templates: `rubidium_water_hydrogen`, `rubidium_chlorination`,
  `caesium_water_hydrogen`, `caesium_chlorination`, `strontium_oxidation`,
  `strontium_water_hydrogen`, `gallium_acid_displacement`,
  `indium_acid_displacement`, `germanium_oxidation`, `selenium_oxidation`,
  `tellurium_oxidation`, `antimony_oxidation`, `bismuth_oxidation`,
  `zirconium_oxidation`, `cadmium_oxidation`, `cadmium_acid_displacement`,
  `molybdenum_oxidation`, `tungsten_oxidation`. Library 340 templates, 36
  families. Each new reaction is in `KNOWN_REACTIONS` (now 83 entries), and
  the PubChem and CAS tables now cover 159 molecules. `tests/test_elements.py`.

### More basic elements

- **`elements` grows from 28 to 41** with 11 more elements: beryllium,
  boron, barium, titanium, chromium, manganese, cobalt, nickel, tin, lead
  and mercury. New templates: `beryllium_oxidation`, `boron_oxidation`,
  `barium_oxidation`, `barium_water_hydrogen`, `titanium_oxidation`,
  `chromium_oxidation`, `manganese_acid_displacement`,
  `cobalt_acid_displacement`, `nickel_oxidation`, `tin_oxidation`,
  `lead_oxidation`, `mercury_oxidation`, `mercury_sulfide_formation`.
  Every reaction was checked against RDKit, with refusals for the wrong
  element and the oxide in place of the bare metal. Library 322 templates, 36
  families. `tests/test_elements.py`.
- **The new element reactions and `uranium_tetrafluoride_reduction` are
  catalogued in `KNOWN_REACTIONS`** (now 65 entries). The catalogue replay and
  reachability tests now look up templates in `library.all_templates()`
  rather than only the organic set, so family findings are replayable; the
  PubChem and CAS tables were regenerated to cover the added molecules.

### Uranium reduction

- **`uranium_tetrafluoride_reduction`**: `UF4 + 2 Mg -> U + 2 MgF2`, the
  magnesiothermic reduction of uranium tetrafluoride to the metal. In the
  `uranium` family (now five templates), capped at four uranium neighbours so
  the UF4 inside UF6 is refused, and balanced against RDKit. Hydride routes
  and anything nuclear stay unwritten. `tests/test_uranium.py`.

### Acid strength

- **`chemtrans/pka.py`**: a curated aqueous pKa table (33 entries: strong
  acids as bounds, weak inorganic acids, carboxylic acids, phenols,
  ammonium ions, and glycine's two sites) keyed by canonical conjugate-pair
  SMILES. `pka_data(smiles, role)` looks up an acid or a base's conjugate
  acid, `proton_transfer(acid, base)` returns `delta_pka`, K and a `favoured`
  verdict with bounds honoured, and `fraction_protonated(smiles, ph)` is
  Henderson-Hasselbalch. Unknown species raise `PkaDataUnknown` as in
  `thermo.py`; nothing is estimated from structure. Answers the aniline and
  hydrogen-sulfate decoys in the acid-base template tests. `tests/test_pka.py`.

### Uranium templates read the whole species

- **Three `uranium` templates no longer match a piece of a larger species.**
  The SMARTS named the uranium's neighbours but not how many it has, so
  `uranium_tetrafluoride_fluorination` read the UF4 inside UF6 and returned
  UF8, and `uranium_dioxide_hydrofluorination` read the O=U=O inside uranyl
  fluoride and returned UF6. Both balanced and scored 1.00. The uranium is
  now capped at two, four and six neighbours. The three real conversion steps
  still fire. Ledger in `FINDINGS.md`.

### Fixed

- **`imine_formation` took any C=O**, including an acid's, an ester's, an
  amide's, CO2 and bicarbonate, and wrote imidic acids and isocyanates where
  the real reaction gives an amide or a carbamic acid. It now takes aldehydes
  and ketones only. Seven findings leave five pinned shelves; nothing else
  moves. The old template is kept as a test fixture for the two tests that
  show a conservation-clean wrong answer.

### More elements

- **`elements` grows to 28**: lithium, sodium, magnesium, calcium, aluminium,
  zinc, silicon and sulfur with their usual partners, hydrogen with bromine,
  and the halogens displacing one another. **New `uranium` family**, four
  templates (oxide, tetrafluoride, hexafluoride, hydrolysis). Reduction to
  the metal and anything nuclear are not written. Library 308 templates, 36
  families. `find_gaps` found all 23 candidate reactions unreachable first.

### Elements

- **`elements` family**, eleven templates: hydrogen + chlorine; P4 combustion
  and P4O10 hydration; potassium with water and chlorine; iron oxidation and
  acid displacement; copper with oxygen, chlorine and nitric acid; silver
  tarnish. N, C, O and Au were already covered. `find_gaps` found all eleven
  unreachable before. Library 287 templates, 35 families; the `redox` shelf
  under all templates is now 7 findings.

### Unstable flag

- **`unstable` on results**: `Discovery.to_dict()` and `SynthesisRoute.to_dict()`
  gain an `unstable` map (the `chemtrans.sense` motifs per flagged product; for
  a route, target and intermediates), and the `discoveries` table a
  `product_unstable` column. Same check as the `stable_products` criterion, now
  available outside triage.

### Known reactions

- **`acetal_formation`, acetone + two ethanols -> 2,2-diethoxypropane**: a
  Discovery finding, now in `KNOWN_REACTIONS` and replayed by the suite.
  `explore`'s `novel` flag is unchanged: it compares products with a set of
  known molecules (the substrates by default), not with this catalogue. The
  new molecule is in the PubChem and CAS tables (126-84-1). The
  other textbook findings use templates outside the standard set and cannot
  be replayed by this catalogue; the enol, imidic-acid and acylal findings
  were left out on purpose.

### Sense check

- **`chemtrans/sense.py`**: `unstable_motifs(molecule)` names the listed
  motifs a molecule carries: `enol`, `gem_diol`, `imidic_acid`,
  `carbon_radical`. `UNSTABLE_MOTIFS` is the table.
- **`stable_products`** is a sixth triage criterion, so every score is now a
  fraction of six. `Triaged` gains `concerns` (product SMILES -> motifs),
  `to_dict()` carries it and the text report prints a `concern:` line.
  Scores change: `imine_formation` on an acid and `paraffin_dehydrogenation`
  on ethanol drop from 1.0 to 5/6. Ledger in `FINDINGS.md`.

### CAS numbers

- **`chemtrans/cas.py`**: CAS numbers for the library's molecules, `None`
  where unrecorded. `tools/cas_numbers.py` finds them with `ast`; source is
  the `chemicals` package, matched by InChIKey.
- **`cas.lookup`** and CAS in triage reports: `Discovery.to_dict()` gains a
  `cas` map; `render_report` adds a `CAS:` line, `SynthesisRoute.to_dict()` a `cas` map, and the `discoveries`
  and `known_reactions` tables `reactant_cas` / `product_cas`. Optional extra `cas`.
  The fallback matches on the fixed-H InChI, so a tautomer (`CN=C(C)O`) no
  longer takes its amide's number. `cas.tautomer_of` and a `cas_tautomers` map
  on discoveries and routes (with a `tautomer:` report line) say which
  recorded tautomer it is.
  Known limit: the fallback can return a polymer's number for its monomer;
  `_OVERRIDES` corrects `C=CO` (557-75-5, not 9002-89-5), found by hand.

### Discovery

- **`SHELVES` and `shelf(name)`**: the eight shelves `FINDINGS.md` runs, as
  data. `unsaturated` and `redox` are defined for the first time; the older
  rows for them had no recorded substrates. `tests/test_shelves.py` pins the
  findings, templates and collisions of all twelve runs. Found by them, both
  open: `fumarase` hydrates any alkene and collides with
  `markovnikov_hydration`, and `ozone_formation` takes the oxygen of water.
  Both since fixed. Ledger in `FINDINGS.md`.
- **PubChem references**: `chemtrans/pubchem.py` holds a row for each of the
  94 molecules in `KNOWN_REACTIONS` and `SHELVES`: InChIKey always, CID where
  confirmed (ethanol 702 and water 962; the rest wait for
  `tools/pubchem_refs.py resolve`, which needs network). The tool finds the
  molecules and rewrites only the `_REFS` lines with `ast`; `check` and
  `tests/test_pubchem.py` fail on drift. Its PUG REST paths were tested
  against a stand-in, not the live service.

### Reversible templates

- **Twenty-eight more templates carry `reversible` + `reverse_smarts`**, 46
  of 267 in all, each an equilibrium the template's own notes already named
  or a hydrolysis textbook-reversible in both directions: the hemiacetal,
  N-H imine and Maillard Schiff base hydrolyses and the enolate
  protonation in the organic set; the phenol protonation and the ammonium
  carboxylate salt of the new `acid_base` family, and the bicarbonate read
  as the closed system its notes set aside; sulfonation and the Boudouard,
  contact-process, water-gas and arc equilibria; the near-equilibrium
  enzymes (fumarase, aconitase, the triose and ribose phosphate
  isomerases, phosphoglycerate kinase); the carbamate pair of urea
  synthesis; methanol synthesis, alkane isomerization and paraffin
  dehydrogenation; the pyranose ring closure, the glycosylamine hydrolysis,
  the Kolbe-Schmitt decarboxylation, the dialkyl carbonate and the
  un-pulled silver cyanidation. Every reverse says the reaction runs
  backwards; none says where the equilibrium sits. The ammonium salt's
  reverse is primary-ammonium only: RDKit keeps a bracket atom's hydrogen
  count, so each ammonium would need its own rule, as the four
  deprotonation templates already do.
- **Left alone on purpose**: templates whose backward direction already
  ships as another template's forward -- the ester and glycoside
  hydrolyses against the Fischer condensations, the ammonium
  deprotonations against `amine_protonation`, `carboxylate_protonation`
  against `acid_base_neutralization`, the hydrogen, Mond and ammonia
  stores, the reverse water-gas shift. `hydrohalic_acid_neutralization`
  because the template cannot say fluoride's reverse is real and
  hydrochloric's is not.
- **The reverse round trip** in `tests/test_reversibility.py` is the
  oracle, the same one disconnections get: run the forward reaction, apply
  the reverse to the products, require the curated precursors back. A
  reverse may decline to carry a small molecule -- the water written
  forward, the hydrogen consumed -- and the table records which. A decoy
  one atom off is in the same file, and the suite asserts the oracle
  rejects it. Every reverse's arity is asserted within
  `MAX_REVERSE_ARITY`, which the search enforces by silent skip.
- `water_gas_shift`'s reverse is `reverse_water_gas_shift`'s forward
  reaction, inlined because the syngas template is defined later in the
  file.
- Notes that said "only one direction is written" now say which direction
  the reverse is, and `tests/test_krebs_cycle.py`'s remark that the
  library ships no reversible fumarase went with them: it does now.
- Baseline moved in `FINDINGS.md`: `synthesize` expands 60 templates, 46
  reverse and 14 disconnection.

### Reaction families

- **`strong_acid_base`**: nine templates for the strong acids and bases. HCl,
  HBr and HI, nitric, sulfuric (first proton) and perchloric acid ionize into
  water as hydronium; hydronium + hydroxide; nitric, sulfuric and perchloric
  acid with hydroxide; alkali and Ca, Sr, Ba hydroxide dissociation; CO2 +
  hydroxide -> bicarbonate. Strong is a list the SMARTS names, not a
  computed strength: HF neutralizes (`hydrohalic_acid_neutralization`) and
  does not ionize, hydrogen sulfate neutralizes and does not ionize. No
  reverse, no Ka. RDKit stores perchloric acid as Cl+3 with three O-, so
  those templates are written for that form. `all_templates()` is 276;
  `default_engine()` is unchanged. A `strong_acid_base` shelf makes 9, and
  the run found `no2_reduction_by_oxygen_atom` reading nitric acid as NO2
  (fixed, `FINDINGS.md`). `tests/test_strong_acid_base.py`.
- **`acid_base`**: ten proton-transfer templates, as net ionic equations.
  Phenol, ammonium, alkylammonium, dialkylammonium and trialkylammonium with
  hydroxide; amine, carboxylate and bicarbonate with a proton; a hydrogen
  halide with hydroxide; carboxylic acid + amine -> ammonium carboxylate, the
  salt `amide_formation` skips. Four ammonium templates, not one: RDKit keeps
  a bracket atom's explicit hydrogen count, so dropping the charge alone does
  not sanitize. That edit is the `ammonium_deprotonation_charge_only` decoy
  (`DECOYS` is 27). A family and not part of the organic set, because the
  templates take bare ions; `default_engine()` is unchanged and
  `all_templates()` is 267. No pKa is carried: the salt of acetic acid and
  aniline fires like that of methylamine. `tests/test_acid_base.py`.

### Scope

- **`fumarase` is fumarate hydratase, and the ozone templates take a bare
  oxygen atom.** `fumarase` hydrated any alkene and its reverse dehydrated any
  alcohol; it now needs a carboxyl on each carbon of a `CH=CH`, and its reverse
  a `CH(OH)` and a `CH2` that each carry one. `ozone_formation` took the oxygen
  of water and read ozone as dioxygen, and `ozone_recombination` took the
  oxygen of water; the atom is now `[OX0H0+0]` and dioxygen two neutral
  one-neighbour oxygens. Found by the `unsaturated` and `redox` shelves, which
  now read 11 / 8 / 0 and 4 / 4 / 1. The old SMARTS are scope decoys
  (`DECOYS` is 31). Still open: `zeldovich_o_plus_n2` takes water for an
  oxygen atom. Ledger in `FINDINGS.md`.
- **`no2_reduction_by_oxygen_atom` is NO2 and a free oxygen atom.** Its
  `[O]=[N+][O-].[O]` read nitric acid, nitrate and nitro compounds as NO2 and
  water, hydroxide and a metal hydroxide as the oxygen atom; found by the
  `strong_acid_base` shelf. The nitrogen is now `[N+X2]` and the atom
  `[OX0H0+0]`. The old SMARTS is a scope decoy (`DECOYS` is 29). Ledger in
  `FINDINGS.md`.
- **Carbonic acid is not a carboxylic acid.** `fischer_esterification`,
  `amide_formation` and `primary_amide_formation` accepted bicarbonate and
  gave a carbonate anhydride, a carbamate and a methylcarbamate, found by a
  discovery run over an acid/base shelf. `_CARBOXYL_C` excludes a carbon with
  a second oxygen. The old `amide_formation` is a scope decoy (`DECOYS` is
  28). Bicarbonate read as an alcohol by the esterification is closed too:
  `_CARBOXYL_C` guards the alcohol carbon as well, and acetic acid as the
  alcohol, which gives its anhydride, still fires. Mutator
  `carbonic_acid_is_neither_a_carboxylic_acid_nor_an_alcohol`. Ledger in
  `FINDINGS.md`.

### Known reactions

- **Four more templates, closing the remaining `find_gaps` results on the
  ammonia shelf:** `primary_imine_formation` (ammonia + carbonyl),
  `alcohol_amination` (alcohol + ammonia), `dehydrative_etherification`
  (diethyl ether from ethanol, no halide) and `hemiacetal_formation`. The
  alcohol-side templates take simple alcohols only, so polyols are not
  paired with every other hydroxyl. Entries added to `KNOWN_REACTIONS` (50);
  the organic set is 38 and the library 257.
- **`primary_amide_formation`**: acid + ammonia -> primary amide + water.
  `amide_formation` needs a carbon on the nitrogen, so ammonia never matched
  it and `find_gaps` reported acetamide unreachable. The two never fire on
  the same nitrogen. Entry for acetamide added; `KNOWN_REACTIONS` is 46,
  the organic set 34 and the library 253.
- **Three `acetal_formation` entries** from an `explore` run over acetic acid,
  ethanol, acetaldehyde and ammonia: 1,1-diethoxyethane, 1-ethoxyethyl
  acetate and ethylidene diacetate. The last two read an acid's OH as an
  alcohol; they are template applications, not routes. `KNOWN_REACTIONS`
  is 45.

### Disconnections

- **Two more reverses.** `imine_formation` and `acetal_formation` gain a
  reverse (`reversible`), so Schiff bases and acyclic acetals are reachable
  backwards. The imine reverse refuses amides and isocyanates; the acetal
  reverse refuses orthoesters, glycosides and cyclic acetals, the last
  because with a ring oxygen it would cut the diol's own C-C bond.
  `tests/test_reverse_rules.py` runs the round trip and a control for each.
- **`ReactionTemplate.disconnection_smarts`**: a retrosynthetic rule, kept
  separate from `reversible` + `reverse_smarts` because disconnecting
  aspirin is not a claim that aspirin reverts. A template carries one or the
  other, never both, and the model refuses both.
- **`synthesize` expands either**, lifting retrosynthesis off the
  `reversible` flag it was gated on: 15 of 252 templates before, 28 now.
  Acetophenone, biphenyl, cyclohexene, 1,2-dibromoethane, isopropylbenzene,
  N-methylmethanamine and sorbitol each returned no route before and return
  one now.
- **Two more backward rules.** `aldehyde_oxidation` gains a disconnection, so
  acetic acid from ethanol is a two-step backward route. `fischer_glycosidation`
  gains a reverse (`reversible`), so methyl glucoside is reachable backwards;
  the sugar's new OH is not carried from the water, as in
  `fischer_esterification`.
- **`ReactionStep.rule`** records which kind of rule reached a step, and a
  route that used a disconnection says so in its warnings.
- **The round trip** in `tests/test_disconnections.py` is the oracle: run
  the forward reaction, apply the disconnection, require the forward
  reactants back. A decoy that balances, sanitizes and plans a route that
  does not run is in the same file, and the suite asserts the oracle
  rejects it.
- `templates` gains a `disconnection_smarts` column and a note saying what
  it does and does not claim.

### Sugars

- **A `sugars` family**, four templates: `fischer_glycosidation`,
  `glycosylamine_formation`, `aldose_reduction_to_alditol` and
  `kiliani_cyanohydrin`. The carbohydrate chemistry already in
  `wood_pyrolysis`, `maillard`, `photosynthesis` and the standard set is not
  repeated, and a test asserts the one deliberate omission -- the aldonic acid
  is `aldehyde_oxidation`'s job -- rather than leaving it to prose. No
  template distinguishes an anomer, which is why mutarotation is absent.
- **A fourth decoy stage, `product_connectivity`**: `aldose_reduction_fragmenting`
  accepts the right substrate and writes the wrong graph, cleaving the chain
  it was meant to reduce. All four checks pass and the atom delta is empty,
  because a fragmentation moves no atoms. Written on the way to the shipped
  template and caught by reading the product.
- **`FINDINGS.md`** records what each Discovery run showed, including this
  one and the two collisions found so far.

### Supercritical CO2

- **`co2_state` and `co2_saturation_pressure`** (`chemtrans/supercritical.py`):
  phase, density and fugacity of pure CO2 by Peng-Robinson. Flagged near the
  critical point; a solid, and anything past 700 K or 1000 bar, is refused.
- **A `supercritical_co2` family**, nine templates: carbonic, alkylcarbonic,
  carbamic and peroxycarbonic acids, cyclic and dialkyl carbonates, formate
  esters, formamides, and Kolbe-Schmitt. None knows the pressure.
- **A third scope decoy**, `carbamic_acid_any_nh`: the carbamic acid template
  written with `[NX3;H1,H2]` carbamates an amide nitrogen and either nitrogen
  of a hydrazine. Nothing rejects it; the shipped template excludes both.

### Decoys for mistakes no validator can see

- **A third decoy stage, `scope`.** Two wrong templates came out of exploring
  shelves -- `friedel_crafts_alkylation` accepting any aliphatic C-Cl, so an
  acyl chloride acylated under the alkylation's name, and
  `acetal_formation` accepting any carbonyl, so an acid was acetalized --
  and neither could be recorded. `Decoy.caught_by` names a
  `ValidationReport` check that must come back False, and nothing rejects
  either of these: the products sanitize, the charge balances, every atom is
  accounted for. They now ship as decoys with an empty `caught_by`, which is
  the registry saying a mistake exists that no validator sees.
  `tests/test_decoys.py` asserts the defect three ways: the decoy fires and
  validation is *content*, the shipped template refuses the same input, and
  the shipped template still fires on the sound one.
- `acetal_formation` and `friedel_crafts_alkylation` say in `notes` what
  their fixed patterns now exclude, and the notes ride on every prediction as
  warnings. The acylal an acid in an alcohol position still produces is named
  there too, since that breadth was kept.

### Discovery reaches the whole library

- **A second enumeration, per template.** Combining a shelf only ever reached
  templates of arity at most `max_reactants`, so 83 of the 239 shipped
  templates -- everything consuming three molecules or more, up to ten --
  were unreachable by `explore` at any setting worth using: the exhaustive
  route costs `len(shelf) ** arity` and is refused. `explore` now runs a
  second pass over exactly those templates, enumerating each from its own
  reactant patterns via `chemistry.matching_reactant_positions`. Aqua regia
  is one candidate from a four-substrate shelf where the flat sweep to depth
  ten is 1,398,100 combinations; a template with a position the shelf cannot
  fill is dropped before any reaction runs. `guided=False` restores the flat
  sweep alone. Both enumerations refuse rather than truncate, counted and
  reported separately.
- **`--family` on `explore`, `query` and `repl`.** The sweep was always
  `default_engine()`, the 33-template organic set, while the `templates`
  table listed all 239: a query could name a template the `discoveries`
  table was never given. `library.templates_for` takes family names --
  `organic`, any of `groups()`, or `all` -- and the three commands pass
  theirs through. The default is unchanged.
- **`acetal_formation` fired on carboxylic acids**, the aldol's defect in the
  one template nothing could reach: acetic acid with two ethanols gave
  `CCOC(C)(O)OCC`, and with itself a diacylated orthoester. Its carbonyl now
  uses `_KETONE_OR_ALDEHYDE_C` like the other three, and the template joins
  `carbonyl_templates_skip_acid_derivatives`. An acid in an *alcohol*
  position is still allowed: that product is an acylal, and the
  esterification is open the same way.
- **A `KnownReaction` for `acetal_formation`**, which was the last shipped
  template without one -- for the same reason: at arity three, no replay
  reached it.
- `imine_formation` was left alone deliberately. It fires on a carboxylic
  acid where the real reaction gives an amide, and that is the package's own
  worked example of a finding that passes every conservation check and is
  still wrong -- pinned by two tests in `tests/test_discovery.py` and by
  README §"Reaction discovery". Fixing it would delete the demonstration.

### Querying

- **A SQL-like query interface, and a shell.** `chemtrans/query.py` answers
  `SELECT name, confidence FROM templates WHERE evidence = 'literature'
  ORDER BY confidence DESC LIMIT 5` over four tables: `templates` (every
  family, not only what `default_engine()` loads), `known_reactions`,
  `decoys`, and the computed `discoveries` -- `explore` over a shelf, built
  once per shelf and never built by a query that does not name it. The
  language has `WHERE` (comparisons, `LIKE`, `IN`, `IS NULL`, `AND`/`OR`/
  `NOT`), `GROUP BY` with `COUNT(*)`, `ORDER BY`, `LIMIT` and `OFFSET`; no
  joins, no subqueries, and no writes -- anything but SELECT is refused at
  the first word. `chemtrans query "..."` runs one, `chemtrans repl` reads
  them, and `chemtrans/repl.py` carries the `.tables`, `.schema`, `.shelf`
  and `.json` commands.
- **Two refusals rather than plausible answers.** Comparing a text column
  with a number is an error, because an empty result set would read as "no
  such row"; `SELECT name, COUNT(*)` without `GROUP BY name` is an error,
  rather than answering with an arbitrary row's name as some engines do.
- **A table of hypotheses says so.** Every result from a template table
  carries the package's caveats in `QueryResult.limitations`, and
  `render_table` prints them under the rows: tabular output reads as
  measurement when nothing says otherwise. `decoys` rows say the louder
  thing -- those templates are curated to be wrong.

### Coordination chemistry

- **Chelate rings are constructed, not perceived.** `FastFindRings` returns a
  cycle basis rather than a smallest set, and which cycles it returns depends
  on atom order, so a ligand binding one centre through many donors came back
  as macrocycles: the octadentate actinide chelator 3,4,3-LI(1,2-HOPO) on
  Zr(IV) reported rings of 9, 20, 21 and 29 atoms beside a single correct 5,
  and a different set again when the same complex was written another way.
  `chemtrans/chelation.py` now builds each ring from the shortest ligand path
  between two donors on one centre, keeping it when no third donor lies on
  that path and the ring is within `MAX_CHELATE_RING_SIZE`. HOPO 14-1 reports
  its four five-membered rings; ethylenediamine on nickel still reports its
  one.
- **`ligand_denticity`.** How many donors *one ligand* binds through, which
  `denticity` cannot express: it counts bonds arriving at a centre, so one
  octadentate ligand and eight monodentate ones both read as eight. The
  distinction is the whole subject of a chelator.
- **Affinity is now named as absent.** `ChelationReport.limitations` says that
  denticity is a count and not a stability constant, and that a grip through a
  macrocycle larger than the cap would be missed.
### Chemistry

- **A `human_hormones` family**, seven templates over three endocrine
  pathways, each carried as far as it is one graph edit. The catecholamine
  pathway is complete -- tyrosine hydroxylase, the aromatic amino acid
  decarboxylase, dopamine beta-hydroxylase and the N-methyltransferase take
  tyrosine to adrenaline. 17beta-HSD reduces the D-ring ketone of
  androstenedione and of estrone, so one template makes testosterone and
  estradiol and also runs backwards; 5alpha-reductase gives DHT; thyroid
  peroxidase iodinates a tyrosine. Three of them write a stereocentre they
  create -- (R), 17-beta, 5-alpha -- which is the opposite choice from
  `fumarase`, and the tests show each tag being applied to substrates the
  enzyme never sees. Aromatase and the iodotyrosine coupling are absent
  because neither is one edit, so no androgen becomes an estrogen and the
  family reaches no thyroid hormone. Reference structures came from Wikidata
  and every product is confirmed against RDKit. One new decoy: the
  hydroxylase with its O2 left out, caught by `no_atoms_created`.
- **Twelve more organic templates** in `standard_templates()`, taking it
  from 21 to 33: Wittig olefination, conjugate addition, epoxidation, alkyne
  semihydrogenation, amide and nitrile hydrolysis, aldehyde oxidation,
  Friedel-Crafts alkylation, aromatic bromination, sulfonation, the
  Cannizzaro reaction and decarboxylation. Each has a `KNOWN_REACTIONS` entry
  the suite replays. Aldol and Grignard addition were written here too and
  dropped on the merge: `basic_chemistry` already ships both, and one name
  means one template. The retro-aldol written for the dropped version is now
  that family template's `reverse_smarts`.
- **Four more reaction families.** `cumene_process` (benzene and propene to
  phenol and acetone), `solvay_process` (soda ash from brine and limestone,
  ammonia recovered), `chlor_alkali` (brine electrolysis, and the bleach a
  leaking membrane makes instead) and `metal_displacement` (the activity
  series as net ionic equations). One test file each, chaining the steps of
  the processes rather than asserting them separately. The lime kiln and
  thermite were written here too and dropped on the merge: `metallurgy`
  ships both, writing the spectator out rather than net ionic.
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
- **`carbonyl_templates_skip_acid_derivatives`**, a sixth regression mutator.
  `aldol_addition`'s electrophile matched any `[C]=[O]`, acetic acid's
  carboxyl included, so the aldol gave a geminal diol that `explore`
  reported as a discovery; the carbonyl patterns now exclude acid, ester and
  amide carbons.
- **`halide_templates_skip_acyl_halides`**, a seventh regression mutator, for
  the same shape one reactant class over. `friedel_crafts_alkylation`'s
  electrophile matched any `[C][Cl]`, an acyl chloride's and a
  chloroformate's carbonyl carbon included, so benzene with acetyl chloride
  returned acetophenone under the alkylation's name and its lower confidence
  -- the acylation's own result, reported twice by `explore` with
  contradictory atom accounting. The electrophile now excludes a carbonyl
  carbon. No validator caught this: the products sanitize, the charge
  balances and every atom is accounted for.
- The optional RDKit import is taken from `chemistry.py` rather than
  repeated per module, which removes three entries from the mypy baseline.

### Library

- **`hydrogen` family.** Fifteen templates for hydrogen made without a
  reformer, carried, and spent: methane pyrolysis, sodium and aluminium in
  water, the MgH2 store charged and discharged, calcium hydride and
  borohydride hydrolysis, ammonia borane, the toluene and formic acid carriers
  in both directions, hydrogen oxidation, direct reduction of hematite and the
  Sabatier reaction. Reached by `library.group("hydrogen")`, not in
  `standard_templates()`. The reforming routes are not repeated: they are in
  `fertilizer`, `syngas`, `electrolysis` and `chlor_alkali`. What a cycle
  costs, how much hydrogen a carrier holds and whether a store recharges are
  not represented; `tests/test_hydrogen.py` covers the family, including the
  H(-1)/H(0)/H(+1) bookkeeping that tells an oxidized hydride from a hydride
  meeting a proton.
- **Dilution refrigerator.** `chemtrans/dilution.py`: ideal cooling power, base
  temperature under a load, and how a 3He/4He mixture splits. Not a reaction,
  so no template. Losses are not represented.
- **`helium` family.** Eleven gas-phase ion reactions: formation of HeH+, its
  proton transfer to H, H2, water, ammonia and CO2, and charge transfer from
  He+ to N2 and CO, and between 3He and 4He. Reached by `library.group("helium")`, not in
  `standard_templates()`. He2+, electrons, photons and tritium decay are not
  represented; `tests/test_helium.py` covers the family. One new decoy, a
  mistake made on the way: without `H0` RDKit turns a released hydrogen atom
  into H2.
- **`petrochemistry` family.** Thirteen templates, a refinery from crude
  fractions to blendstock: steam cracking and paraffin dehydrogenation,
  catalytic cracking and hydrocracking, the two reforming routes to
  aromatics, isomerization and alkylation to octane-100 reference fuel,
  olefin dimerization, MTBE both ways, hydrodesulfurization at both ends and
  the Claus process. Reached by `library.group("petrochemistry")`, not in
  `standard_templates()`. Six fire on one chain length only and the two
  cracking templates fire at every internal position at once; neither is
  selectivity, and `tests/test_petrochemistry.py` pins both.
- **Another decoy.** `catalytic_cracking_ring_blind`: beta scission
  without `;!R` matches a cycloalkane, where breaking one bond leaves a
  single molecule, so cyclohexane comes back as 1-pentene plus butane and the
  mass balance reports three carbons created. Sound on an acyclic feed, which
  is why a test on hexane alone would not have found it.
- **`wood_pyrolysis` and `syngas` families.** Twelve templates for cellulose,
  xylan and lignin fragments (levoglucosan, char, furfural, HMF,
  glycolaldehyde, phenols, methanol, acetone) and eight for syngas (char
  gasification and oxidation, methane reforming, reverse shift, methanol).
  Reached by `library.group(...)`, not in `standard_templates()`. Yields, ash,
  radicals and equilibrium are not represented. Three drafts that failed ship
  as decoys: a ring opened as two fragments, a furan closed on aromatic
  carbons, and a lignin ketone that kept its hydrogen.
- **`rare_earths` family.** Sixteen templates: bastnasite roasting, hydroxide
  precipitation, cerium and europium separation by oxidation state, solvent
  extraction, oxalate calcination, fluorination, reduction to metal, EDTA
  complexation, and the Sm(II) and Ce(IV) reagents. Reached by
  `library.group("rare_earths")`, not in `standard_templates()`. Selectivity
  between neighbouring elements, magnetism and thorium are not represented;
  `tests/test_rare_earths.py` covers the family.
- **Lanthanide electronegativities.** `oxidation.py` covers Pr to Lu, except
  promethium. They raised `ElectronegativityUnknown` before.
- **`precious_metals` family.** Eighteen net ionic templates for gold, silver,
  platinum and palladium: the two-stage cyanide leach, argentite and
  thiosulfate leaching, Merrill-Crowe for silver, cyanide destruction, aqua
  regia, chlorination, reduction and cementation back to metal, the palladium
  ammine, nitric acid parting and the Miller process. Reached by
  `library.group("precious_metals")`, not in `standard_templates()`. One new
  decoy, a mistake made on the way: without `[NH0]` RDKit hydrogenates the NO2
  that parting gives off.
- **`fertilizer` family.** Eleven templates: steam methane reforming, Ostwald
  ammonia oxidation, ammonium nitrate and sulfate, urea by way of carbamate,
  wet-process phosphoric acid, single and triple superphosphate, MAP and DAP.
  Reached by `library.group("fertilizer")`, not in `standard_templates()`.
  Calcium, gypsum, fluoride and the ammonium nitrate hazard are not
  represented; `tests/test_fertilizer.py` covers the family.
- **`photosynthesis` family.** Thirteen templates: water oxidation by a
  quinone, ATP synthase, RuBisCO's carboxylation and oxygenation, and the rest
  of the Calvin cycle. Three turns regenerate RuBP with its stereochemistry
  and leave one glyceraldehyde 3-phosphate. Reached by
  `library.group("photosynthesis")`, not in `standard_templates()`. The
  photon, the proton gradient and the electron transport from quinol to NADPH
  are not represented; `tests/test_photosynthesis.py` pins the gaps.
- **`basic_chemistry` family.** Twelve introductory templates, the one
  family that is general rather than specific: general chemistry (methane
  combustion, silver chloride precipitation, zinc with hydrochloric acid,
  carbonate acidification, H+ with OH-), Bronsted base chemistry (alkoxide,
  E2) and the core organic transformations `standard_templates()` lacked
  (aldol addition, Grignard addition, aromatic nitration, SNAr, carboxylic
  acid reduction). Enolate formation belongs in the Bronsted part and is
  left out because it ships in `standard_templates()`. Seven are net ionic
  equations, so they conserve the reactants' charge rather than zero, and
  are kept out of the default engine because they fire on bare ions. Two new
  decoys came out of writing it -- a combustion short an O2, and a
  deprotonation with no base.
- **`active_ester_aminolysis`.** An N-hydroxy ester plus an amine, with the
  activation written out instead of assumed, and reversible for
  retrosynthesis. Four applications over spermine assemble 3,4,3-LI(1,2-HOPO),
  C34H38N8O12, atom for atom. The reverse SMARTS run forwards conjures the
  succinimidyl group out of the amide, so it also ships as the
  `amide_activation_run_forwards` decoy.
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
- **`metallurgy` family.** Fifteen templates from ore to metal: roasting,
  calcination, slag, the Boudouard reaction, reduction of iron, zinc and lead
  oxides, copper converting, thermite, Hall-Heroult, Kroll, cementation,
  Merrill-Crowe and the Mond process. Reached by
  `library.group("metallurgy")`, not in `standard_templates()`. Solids are
  single formula units. One new decoy, a mistake made on the way: without
  `[H0:]` RDKit turns released lead into PbH2 while leaving zinc alone.
- **Thermochemistry for iron and aluminium smelting.** Graphite, Fe, Al,
  Fe2O3 and Al2O3 as solids.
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
- **`tools/fuzzkit`.** Eight metamorphic properties and six regression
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
