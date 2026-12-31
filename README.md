# ChemTrans — molecular transformation & synthesis planning

I, Darío Clavijo can only take credit for prompting several LLMs to make this piece of work.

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
- `reversible`: whether the reaction runs backwards;
- `reverse_smarts`: optional curated reverse SMARTS, for a reaction that
  does;
- `disconnection_smarts`: optional retrosynthetic rule, for one that does
  not -- see "Disconnections" below. A template carries one or the other,
  never both;
- `evidence`: `user_supplied`, `literature`, `dataset`, or `hypothesis`;
- `confidence`: a bookkeeping score in `[0, 1]`, **not a calibrated probability**;
- `conditions`: optional structured metadata, never inferred.

A reverse reaction should be curated explicitly. Automatically reversing arbitrary SMARTS is unsafe and often chemically invalid.

### Disconnections

`synthesize` searches backwards, and for a long time it could only expand a
template marked `reversible` -- 15 of 252 at the time. That tied retrosynthesis to a
chemical claim it does not need. Disconnecting aspirin to salicylic acid is
not a claim that aspirin reverts; it is a claim that a forward reaction
would give it. The two are now separate fields:

| | means | used by `synthesize` |
|---|---|---|
| `reversible` + `reverse_smarts` | the reaction runs backwards: an equilibrium, a hydrogen store that recharges | yes |
| `disconnection_smarts` | a planning rule: a forward route to this product | yes |
| neither | the search does not expand it | no |

Fifty-six templates carry a disconnection, which is what makes acetophenone,
biphenyl, cyclohexene, sorbitol and the rest reachable backwards at all --
every one of them returned no route before, while the forward template made
the target happily. Forty-two of the fifty-six are the elements, oxides and
salts: an oxide back to the metal and oxygen, a sulfide back to the
elements, a tetrahalide back to the halogen, protonated argon back to the
gas and a bare proton. For these the backward rule is the forward one read
right to left, and the round trip is what says so rather than the symmetry. A `ReactionStep` records which rule reached it in
`step.rule`, and a route that used a disconnection says so in its warnings:
the plan claims a forward route and not that the reaction reverses.

Only single-product templates carry one. The rule then consumes the target
alone and the forward step it records is balanced; a template that also
writes water needs that water in the frontier, which is what a reverse of
arity 2 does and why `fischer_glycosidation` has one rather than a
disconnection. Two reverses decline to carry a small molecule instead --
`fischer_esterification` writes the water's atoms afresh and
`ketone_reduction` drops the hydrogen -- and the step either records is
short of it. That is declared in `tests/test_reversibility.py`, measured in
`tests/test_disconnections.py`, and recorded in `FINDINGS.md`: `synthesize`
checks no step for balance.

Twenty-eight more templates now carry a reverse, 48 of 377 in all, most of
them equilibria their own notes already named: sulfonation and the
Boudouard balance, the contact-process, water-gas and arc equilibria, the
near-equilibrium enzymes of the Krebs and Calvin cycles, the imine, acetal,
hemiacetal, glycoside and glycosylamine hydrolyses, the enolate and phenol
protonations, the carbamate pair of urea synthesis, the ammonium carboxylate
salt. The count is the claim: each one says the reaction runs backwards, not
merely that a forward route exists, and where that equilibrium sits is
nowhere in it. Templates whose backward direction already ships as another
template's forward -- the ester and glycoside hydrolyses against the Fischer
condensations, the ammonium deprotonations against `amine_protonation` --
are left as they were.

Four single-product templates were left without a backward rule on
purpose. `amine_protonation` matches any amine class, so a disconnection
would have to guess how many hydrogens to give the nitrogen back.
`ethylenediamine_chelation` closes a ring of two dative bonds, which the
backward pattern does not match. `hydrogen_astatide_formation` and
`hydroxide_co2_absorption` return nothing from the written-out reversal and
were not worth more attempts. A disconnection that would fire on every C--C
single bond -- `alkene_hydrogenation`, `alkyne_semihydrogenation`,
`refinery_alkylation`, `olefin_dimerization` -- is still refused on breadth.

Each disconnection is checked by a round trip in
`tests/test_disconnections.py`: run the forward reaction, apply the
disconnection to the product, require the forward reactants back. A
disconnection that returns something else plans a route that does not run,
and both sides balance and sanitize, so nothing else would catch it. A
decoy that fails exactly that way is in the same file, and the suite
asserts the round trip rejects it.

Every `reverse_smarts` gets the same treatment in
`tests/test_reversibility.py`, with one allowance a disconnection does not
need: a reverse may decline to carry a small molecule -- the water the
forward step wrote, or the hydrogen it consumed -- and the curated input
table records which. A reverse wider than the search's arity bound is
silently skipped by `synthesize`, so that bound is asserted too.

## Tests

```bash
pytest -q --timeout=15
```

Tests requiring RDKit are skipped when it is unavailable. The per-test timeout
needs `pytest-timeout`, which is in the `dev` extra; plain `pytest -q` also
works.

CI runs the suite on Python 3.10, 3.11 and 3.12, plus the example script and
the CLI, a lint and type ratchet, a fuzz campaign, and the TLA+ models and
their decoys, in `.github/workflows/tests.yml`.

### Lint and type ratchets

`ruff check .` must pass. `mypy` and `lizard --CCN=15` are ratcheted rather
than clean: `tools/lint_ratchet.sh {mypy|lizard}` compares what they report
against `.github/*-baseline.txt` by identity (file + message, line numbers
stripped), so a new finding fails while the existing debt stays listed and
shrinking. Fixing one means deleting its line from the baseline; nothing is
ever added.

Formatting is deliberately not enforced over the whole tree -- `ruff format`
would rewrite every module -- so new code is written formatter-clean instead.

### Fuzzing

`tools/fuzz.py` runs metamorphic properties over random inputs. Chemistry has
no reference implementation to compare against, so the properties are the ones
with an answer that does not depend on chemistry: a route's steps must chain
together, `explore` must not depend on the order its substrates arrived in, a
canonical SMILES must re-parse to itself, `max_nodes` must bound work rather
than results, two identical searches must agree, and a validation report must
not contradict itself, and `explore` must report exactly the distinct
applications its own enumeration produces. `tools/fuzzkit/regress.py` adds one
mutator per past bug, regenerating its shape with fresh parameters.

```bash
python tools/fuzz.py --cases 200            # a campaign
python tools/fuzz.py --replay route_connectivity:12345   # one saved case
```

A failure prints the mutator and the case seed; those two rebuild the case
exactly. `tests/test_metamorphic.py` runs a fixed seeded slice on every
commit.

### Fuzzing the fuzzer

A property that cannot fail proves nothing, so the properties are run against
an engine broken on purpose. `tools/fuzzkit/sabotage.py` holds one planted
defect per thing they claim to catch -- a node budget that stops bounding, a
canonical form that stops being canonical, a validation report that lies --
and names the properties that must report it. `tools/metafuzz.py` runs each
against the sound engine first, where it must stay clean, and then against the
sabotaged one, where it must fail.

```bash
python tools/metafuzz.py                    # every sabotage
python tools/metafuzz.py --survey           # which property notices what
```

Three properties could not fail when this was first run, and not because they
were wrong: the cases never reached them. Random targets gave `synthesize` a
route in 21 of 200 seeds and a route of more than one step in none, so the
chaining, budget and determinism properties mostly examined an empty list;
sweeps of the curated library produced no failing validation report at all.
`tools/fuzzkit/corpus.py` now builds targets the library is recorded as
making, targets reached by running the engine forwards, and toy cases that
branch or chain, and `FINDINGS.md` records what each was worth.
`tests/test_metafuzz.py` runs the whole catalogue on every commit.

### Decoy templates

The validators are exercised throughout the suite by reactions that pass them,
which shows they do not reject good chemistry. `library.DECOYS` is the other
half: thirty-two templates curated to be **wrong**, each recorded with the
check that rejects it where one does, the input that exposes it, and the stage
it fails at -- three
half-reactions whose electrons cannot be written, two reductions with no
reductant, an amide activation run forwards, a combustion short an O2 whose
water is conjured, a deprotonation with no base, an ozonolysis that drops one
of ozone's charges and carries the other into a carbonyl, a photolysis that
lets RDKit hydrogenate the oxygen atom it releases, a lead smelting that does
the same to the metal, a silver parting that does it to NO2, a helium
exchange that turns the hydrogen atom it releases into H2, a Grignard that
invents the proton of its own workup, a conjugate addition that drops the
nucleophile's charge, a displacement that balances neither side, a catalytic
cracking that opens a ring and writes the one molecule left as two, a sugar
ring opened as if it were two molecules, a furan closed on carbons that keep a
hydrogen too many, an ammonium deprotonation that drops the charge and keeps
the hydrogens on a neutral nitrogen, a hydroxylase whose inserted oxygen has no
source, and two edits, an aldose-to-ketose isomerization and a lignin cleavage, that build a
five-valent carbon -- and eight whose substrate scope is wrong: a
Friedel-Crafts alkylation whose electrophile is any aliphatic carbon on a
chlorine, so an acyl chloride acylates under the alkylation's name, an
acetal formation whose `[C]=[O]` is any carbonyl, so a carboxylic acid is
acetalized, a second acetal formation whose alcohol is any `[OH1][C]`, so an
acid stands in for an alcohol and the product is an acylal, and a carbamic
acid formation whose nucleophile is any N-H
nitrogen, so an amide takes CO2, and an amide formation whose acid is any
`C(=O)OH`, so bicarbonate gives a methylcarbamate, and an NO2 reduction whose
nitrogen is any `N+` with two oxygens, so nitrate gives nitrite and O2, an ozone
formation whose dioxygen is any `O=O`, so ozone and an oxygen atom give an O4
that is not a molecule, and a fumarase whose alkene is any `C=C`, so ethene is
hydrated -- and one that writes the right
substrate's graph wrongly: an aldose reduction whose product dot puts C1 and
C2 in separate molecules, so it cleaves the chain it was meant to reduce.
`tests/test_decoys.py`
asserts
every one is still caught, and runs the sound version of the same reaction
through the same check first. A decoy is never in `standard_templates()`, and
the two counts in this paragraph are checked against the registry.

The furan, the ammonium and the two five-valent carbons fail differently from
the rest. The other nineteen produce a well-formed product set and are rejected
by a validator; those four are refused by RDKit before validation runs, so
`predict` returns nothing at all and only `diagnose` separates them from a template that matched
nothing. Their `stage` says so, and the test asks about them through `diagnose`.

**The last nine are caught by nothing, and their `caught_by` is empty to say
so.** Their products sanitize, their charge balances and every atom is
accounted for.

For the eight `scope` decoys what is wrong is which substrates the SMARTS
accepts, and no validator has an opinion about that. They were found by
reading what `explore` returned over a shelf -- the first acetal one only once
the per-template enumeration could reach a three-reactant template at all --
by writing the carbamic acid template and trying it on an amide, by a run over
acetic acid, methylamine, ammonia and bicarbonate, which ranked a carbamate
beside the real findings, and, for the acylal, by a run over the union of
every shelf, where one template produced 45% of the listing.
The acylal one had shipped deliberately: its product is a real compound, and
the argument for keeping it was that the esterification writes an anhydride
from two acids by the same licence. That dehydration is a real preparation
and an acylal from the acid is not, so the analogy did not carry.

Every count in this section is checked against the registry. Three of them
were prose for a while and drifted: the paragraph said five decoys were caught
by nothing when the registry held eight, which is the failure its own test
exists to prevent.
Recording them asserts the gap rather than closing it: the test checks that
the shipped template of the same transformation refuses the input each of
these accepts, and still fires on the sound one.

The last, at `product_connectivity`, accepts the right substrate and writes
the wrong graph. Conservation is blind to this by construction: moving a bond
creates no atom, destroys none and shifts no charge, so the fragmenting aldose
reduction returns two radicals with an empty atom delta and four passing
checks. What discriminates is the correctly written template on the *same*
input -- the substrate was never the problem -- returning the molecule in one
piece. It was found by reading the product while adding the sugars family, not
by the suite.

A validator never seen failing is not known to work, and a mistake no
validator can see is worth recording as such.

## Known-reaction tests

`tests/test_known_reactions.py` checks the engine against textbook reactions in
both the forward and, where a reverse template is curated, the retrosynthetic
direction. Expected products were confirmed against RDKit, not asserted from
memory. Currently covered:

| | |
|---|---|
| Fischer esterification | Amide condensation |
| Diels-Alder cycloaddition | Williamson ether synthesis |
| Suzuki coupling | Ester hydrolysis |
| Ketone reduction | Primary alcohol oxidation |
| Imine (Schiff base) formation | Acetal formation |
| Alkene hydrogenation | Alkene bromination |
| Markovnikov hydration | Friedel-Crafts acylation |
| Peptide bond formation | SN2 cyanide displacement |
| Saponification | Acid-base neutralization |

The last four involve ions, which is deliberate: they exercise charge
conservation at a non-zero total.

`tests/test_fischer_tropsch.py` covers syngas chemistry -- methanation, chain
growth to ethane, and the competing water-gas shift. Fischer-Tropsch is chain
growth, and a real run gives a distribution of chain lengths set by the
Anderson-Schulz-Flory parameter. A reaction SMARTS fixes the chain length when
it is written and consumes an exact number of reactant molecules, so each n
needs its own template and no distribution can emerge; the tests show the n=1
template refusing an n=2 feed and the reverse. Carbon monoxide also makes a
good charge-check case, being charge-separated (`[C-]#[O+]`) yet neutral.

(Two unrelated Fischers now appear in the suite: `fischer_esterification` and
Fischer-Tropsch share only a surname.)

`tests/test_electrolysis.py` covers water electrolysis, where the reagent is a
voltage. Two limits meet here. The reaction runs uphill and the engine cannot
tell that from a spontaneous one -- energetics are outside what a graph edit
expresses. And the half-reactions are unrepresentable rather than merely
unrepresented, because a free electron has no SMILES.

That second point has a useful consequence: write a half-reaction without its
electrons and the charge check rejects it, with the size of the imbalance equal
to the number of electrons missing. The anode half-reaction comes out at +4 and
needs four; the cathode at -2 and needs two.

Deuterium and tritium are isotopes of hydrogen, not separate elements. Most
hydrogen and element templates name `H`, which RDKit matches for `D` and `T`,
and the isotope label is kept on the product. Heavy-water electrolysis is the
exception: `[2H]O[2H]` and `[3H]O[3H]` carry explicit isotope atoms where water
has implicit hydrogens, so `water_electrolysis` refuses them and `electrolysis`
adds `deuterium_oxide_electrolysis` and `tritium_oxide_electrolysis`.
`hydrogen` adds `deuterium_combustion` for D2 + O2, which `hydrogen_oxidation`
also covers, so the two report the same finding.
`tests/test_hydrogen_isotopes.py` pins both paths. Tritium's beta decay is
nuclear and is not written.

`tests/test_haber_process.py` covers ammonia synthesis, an equilibrium handled
by a template with no concept of equilibrium. (`chemtrans/thermo.py` computes
the equilibrium itself; see "Thermodynamics and kinetics" below. The engine
does not consult it.) Everything that makes Haber-Bosch
what it is sits outside a graph edit: single-pass conversion is about 15% and
the process depends on recycle; the reaction is exothermic so low temperature
favours ammonia, while the 941 kJ/mol N#N bond needs high temperature for rate,
and the real process is the compromise between them. The engine reports the
forward and reverse directions identically, with nothing to say which is
favoured.

It also exercises a bimolecular disconnection, since reversing it consumes two
ammonia molecules at once (see below).

`tests/test_contact_process.py` covers sulfuric acid, and records a different
kind of gap from the rest. On paper `SO3 + H2O -> H2SO4` is the obvious step,
and as a graph edit it is flawless: balanced, charge-conserving, right product.
Industry avoids it, because SO3 meeting water is violently exothermic and
throws an acid mist that absorption towers cannot capture; the real route
absorbs SO3 into concentrated acid to make oleum and dilutes that instead. The
engine reports the shortcut and the real route identically. The difference is
neither thermodynamic nor structural but a question of operability, and nothing
in a reaction SMARTS can carry it.

`tests/test_gold_chloride.py` covers gold chloride chemistry, as a deliberate
stress test of chemistry this engine is *not* built for. Dissolving gold in
aqua regia is a four-electron redox process, and a reaction SMARTS is a graph
edit with no notion of oxidation state, so the engine can at best reproduce the
product's connectivity. The `precious_metals` family has a version that also
balances, by supplying nitrate, H+ and chloride as separate ions; it still says
nothing about oxidation state.

Both files end with tests that pin down limitations rather than hide them:
regioselectivity is not modelled, a graph match does not imply feasibility, and
two further limitations are recorded as executable tests:

- Templates that map hydrogen atoms never match, because the parser keeps
  hydrogens implicit and the engine does not add them. The exception is a bare
  `[H+]` given as its own reactant, which can be mapped.
- Charge conservation is necessary but not sufficient. A template can balance
  charge across the arrow and still produce nonsense; the worked example in
  `tests/test_gold_chloride.py` yields a protonated nitrosyl cation and a
  hydroxide whose charges cancel, and passes every check the engine has.

## Yields and pressure

`Conditions` could record 200 bar and then said so in a warning, on the
grounds that an ideal-gas yield at that pressure would be confidently
wrong. That was right about fugacity and wrong to stop there. The pressure
dependence of a gas-phase equilibrium is not a correction -- it is exact
for ideal gases and follows from the stoichiometry alone:

    Kp = Kx * P**dn          so          Kx = Kp * P**-dn

`Kp` depends on temperature only. When a reaction changes the number of
moles of gas, pressure moves the mole-fraction equilibrium, and by how
much is arithmetic. Ammonia synthesis goes from four moles of gas to two,
so `dn = -2` and `Kx` rises with the square of the pressure:

```python
from chemtrans.yields import pressure_effect

for bar, eq in pressure_effect(HABER_R, HABER_P, temperature=723.15,
                               pressures=(1, 100, 200, 400)).items():
    print(bar, eq.mole_fractions["N"])

#   1 bar -> 0.4%     200 bar -> 36.4%
# 100 bar -> 25.2%    400 bar -> 48.2%
```

Those figures reproduce the published equilibrium curves -- about 46% at
673 K, 36% at 723 K, 28% at 773 K, all at 200 bar -- with no fitting. That
was the check worth doing before shipping any of it.

A reaction that changes no moles of gas cannot respond to pressure at all.
`pressure_effect` **refuses** for such a reaction rather than returning a
table of identical rows, which would imply pressure had been weighed and
found unimportant for some subtler reason.

### Three numbers called "yield"

Only one of them is predicted here.

| | from | exactness |
|---|---|---|
| `theoretical_yield` | stoichiometry, limiting reagent | arithmetic |
| `equilibrium_yield` | thermodynamics at T and P | exact for ideal gases |
| `ReportedYield` | somebody's experiment | curated, **never inferred** |

`ReportedYield` requires a `source`. Nothing in this package infers a
yield, so an unattributed percentage is a rumour rather than data, and the
type will not hold one.

The three are related by an inequality worth checking: a closed system
cannot beat its own equilibrium. `check_reported` compares a reported
figure with what equilibrium allows at its stated conditions and, when it
is higher, names **both** explanations without choosing:

```python
industrial = ReportedYield(percent=97.0, source="industrial, with recycle",
                           temperature_k=723.15, pressure_bar=200)
check_reported(industrial, HABER_R, HABER_P, "N")
# reported 97% vs 53.4% equilibrium: either the figure or the stated
# conditions are wrong, or product was removed as it formed and the feed
# recycled -- which is what an ammonia plant does. This cannot tell those
# apart.
```

**Four things it does not do.**

- **No fugacity.** Above about 10 bar the corrections stop being
  negligible, and the number is flagged as an ideal-gas equilibrium whose
  deviation this package cannot quantify.
- **No condensed phases.** Every species is taken to be an ideal gas; a
  liquid or solid would need an activity this cannot supply.
- **A single equilibrium is not a process.** Removing product as it forms
  or recycling unreacted feed takes a real plant past the single-pass
  figure, which is why the 97% above is not a contradiction.
- **No kinetics.** This says where the equilibrium sits, never how long it
  takes to get there or whether it gets there at all.

## Reaction conditions

`ReactionTemplate.conditions` was a free-form dict and became a junk
drawer. Across this repository it held `temperature_C` as the string
`"400-500"` and also as `"450"`, `pressure_atm` as both the integer `200`
and the string `"200"`, mixed in with EC numbers, stability constants and
the bare phrase `"required, not represented"`. Nothing could read any of
it -- in particular nothing could hand a declared temperature to
`reaction_thermodynamics`, which wants kelvin.

The fix is boring on purpose: fields whose names carry their units, with a
range written as a pair rather than hidden in a string.

```python
from chemtrans import from_legacy, outlook

industrial = from_legacy({"temperature_C": "400-500", "pressure_atm": 200,
                          "catalyst": "Fe", "note": "industrial"})
industrial.describe()        # '673.15-773.15 K, 202.65 bar, Fe'
industrial.unconverted       # {'note': 'industrial'} -- kept, not dropped
```

**What typing them buys.** Conditions can then do work. Evaluating ammonia
synthesis at the temperature its own conditions declare says something
sharp:

```python
report = outlook([("N#N", 1), ("[H][H]", 3)], [("N", 2)], industrial)

report.standard_delta_g      # -32.7 kJ/mol, K = 5.4e5   (298 K)
report.delta_g               # +51.5 kJ/mol, K = 1.9e-4  (723 K)
report.worse_than_standard   # True
```

An ammonia plant runs where the equilibrium is *worse*. That is not bad
data: room temperature is thermodynamically fine and kinetically hopeless,
so rate is the binding constraint and yield is recovered by pressure and
by recycling. Conditions are where that trade becomes visible, and the
warning says so rather than leaving a positive dG looking like an error.

**Absent means unknown, never ambient.** A template that states no
temperature is not thereby a room-temperature template, and `outlook`
raises `ConditionsIncomplete` rather than quietly substituting 298.15 K.
Guessing would manufacture exactly the false precision the rest of the
package avoids.

**A key the converter does not recognise is kept.** Most templates here
record things that are not conditions at all, and those survive in
`unconverted`. `medium: "aqueous"` is deliberately *not* read as a
solvent -- it does mean water, but making that leap for one key invites it
for the rest.

`one_pot` checks whether a set of steps could share a vessel, on stated
temperature and pH only.

**Four things it does not do.**

- **Conditions are curated data, not inferred.** Nothing here proposes
  conditions for a template, and none were invented for the shipped
  library -- those seventeen templates state no conditions, which is the
  correct answer rather than a gap to fill.
- **Recording conditions is not evidence.** Writing "toluene, 110 C, 12 h"
  on a template is a citation, not a demonstration that it works.
- **Pressure is recorded, and applied elsewhere.** `outlook` reports
  standard-state numbers and points at `equilibrium_composition`, which
  applies the pressure exactly for ideal gases -- see "Yields and
  pressure" below. Solvent, atmosphere and time are recorded and never
  used in any calculation.
- **Passing the one-pot check is not compatibility.** The usual reason a
  sequence cannot be run in one pot is reagent incompatibility, which this
  knows nothing about.

## Catalyst turnover

A catalyst is consumed in one step and regenerated in a later one, so one
palladium atom carries thousands of couplings. `predict` spends it like any
reagent, and three templates spelling out a Suzuki cycle looked like three
unrelated reactions -- nothing recorded that the palladium released by the
third step is the palladium taken by the first.

```python
from chemtrans import analyze_cycle, turn_over

run = turn_over([OXIDATIVE_ADDITION, TRANSMETALATION, REDUCTIVE_ELIMINATION],
                {"[Pd]": 1, "Brc1ccccc1": 3, "OB(O)c1ccccc1": 3}, turns=3)

run.turns_completed        # 3
run.final_pool             # one Pd, three biphenyls, no bromobenzene left
run.catalyst_intact        # True

analyze_cycle(list(run.history)).catalysts       # ('[Pd]',)
analyze_cycle(list(run.history)).intermediates   # the two organopalladiums
```

The palladium is handed in once and never topped up. Each turn takes
reactants from the pool and returns products to it, so the claim that one
catalyst serves many passes is executed rather than asserted.

**Telling a catalyst from an intermediate.** Both net to zero over a pass,
so counting cannot separate them. The order can: a catalyst is taken from
the pool before it is returned, an intermediate is made before it is used.
That puts palladium among the catalysts and both organopalladium species
among the intermediates, which is the chemistry. It does mean the steps
have to be in mechanistic order for the labels to mean anything -- rotating
the cycle makes an intermediate look like the catalyst, and a test pins
that rather than leaving it implicit.

**Telling a catalyst from a sacrificial reagent.** A species on both sides
that does *not* return to its starting amount is consumed overall. That is
a reagent, not a catalyst, and calling it one would be the whole error, so
it is reported separately as `sacrificial`.

A turn that cannot complete is rolled back rather than left half-finished,
which would strand an intermediate in the pool and make the catalyst look
consumed. `stalled_at` names the step and `turns_completed` counts whole
turns only.

**Four things it does not do.**

- **The turn count is an argument, not a prediction.** Ask for fifty turns
  with enough substrate and you get fifty.
- **Catalyst deactivation is not modelled** -- aggregation to palladium
  black, ligand loss, poisoning. That is what actually ends a real cycle,
  so a turnover number taken from a run here would be fiction.
  `turnover_number` exists, takes two measured amounts, and says in its
  docstring that nothing in this package predicts either.
- **No rates**, so no turnover frequency and no rate-determining step.
- **Each step takes the first pool combination it accepts**, in sorted
  order for reproducibility. A real mixture would partition by
  concentration between competing options.

## Chelate rings

"Chelate" means precisely the formation of a ring, and RDKit's ring
perception ignores dative bonds -- so the defining feature of the thing was
invisible to anything that asked about rings. Ethylenediamine on nickel is
five atoms joined by five bonds, one cycle by Euler's formula, and
`NumRings()` returned zero.

```python
from chemtrans import analyze_chelation

report = analyze_chelation("C1C[NH2]->[Ni+2]<-[NH2]1")
report.covalent_ring_count          # 0  -- what RDKit sees unaided
len(report.chelate_rings)           # 1  -- what counting dative bonds buys
report.chelate_rings[0].size        # 5
report.chelate_rings[0].donor_symbols   # ('N', 'N')
```

`FastFindRings` does count dative bonds, where the ring finder run during
sanitization does not, and an earlier version of this module used it. It
returns a cycle basis rather than a smallest set, and which cycles it picks
depends on atom order: on an octadentate ligand -- the four-armed actinide
chelator 3,4,3-LI(1,2-HOPO), trialled as HOPO 14-1 -- it reported rings of
9, 20, 21 and 29 atoms beside a single correct 5, and a different set again
for the same complex written another way.

So the rings are constructed from the coordinate bonds instead of being
perceived. For two donors on one centre the chelate ring is the shortest
path between them through the ligand, plus the centre, and it is reported
when no third donor lies on that path and the ring is no larger than
`MAX_CHELATE_RING_SIZE` (8). Both tests are needed: the first keeps the
outer nitrogens of a linear tetraamine from claiming a ring that runs
through the two between them, and the second separates a chelate ring from
the ligand's own backbone.

`covalent_ring_count` is reported alongside, so the difference between it
and the rings found is exactly what counting dative bonds bought.

```python
from chemtrans import ligand_denticity

binding = ligand_denticity(hopo_on_zirconium)
len(binding)                        # 1  -- one ligand, not eight
binding[0].denticity                # 8
binding[0].acceptor_symbol          # 'Zr'
```

`denticity` counts donors at a centre and is deliberately a property of the
centre: two monodentate ligands and one bidentate ligand both give two.
`ligand_denticity` is the other question, and the one a chelator is
described by -- how many donors *one ligand* binds through -- which the
centre count cannot express.

**Four things it does not do.**

- **It does not give you the chelate effect.** Why a bidentate ligand binds
  orders of magnitude more tightly than two monodentate ones is largely
  entropic -- one ligand displacing two raises the particle count -- and
  that is thermodynamics, not topology. Nothing in this package computes it,
  and `thermo.py` has no data for complexes.
- **It does not give you affinity.** Denticity is a count of donor atoms. A
  decorporation agent is chosen on holding Pu(IV) more tightly than the
  Fe(III) and Zn(II) it must leave alone, and no stability constant,
  selectivity or pH dependence is represented anywhere here.
- **Coordination has to be drawn.** A complex written as separate ions has
  no metal-ligand bonds and therefore no ring, and no amount of perception
  will supply one.
- **A macrocyclic grip would be missed.** Loops larger than
  `MAX_CHELATE_RING_SIZE` through the metal are treated as the ligand's
  framework, which is what a twenty-atom loop across two arms of a
  polydentate ligand is. A ligand that genuinely binds through a macrocycle
  is the case that cut gets wrong.

Within that cap an unusual ring size is remarked on, not rejected. Five- and
six-membered chelates are what forms in practice, but a seven-membered one
is a fact about the structure rather than an error.

## Resonance forms

A molecule drawn two ways is one molecule, but two SMILES are two
dictionary keys. `chemtrans/resonance.py` reconciles them.

The problem is narrower than it looks, and the examples everyone reaches
for are the wrong ones. Canonical SMILES **already** collapses resonance
related by symmetry -- carboxylate, nitro, nitrate, allyl cation all give
one string however they are drawn, because the alternatives are the same
graph with the atoms relabelled. What survives is *asymmetric* resonance,
where the forms are genuinely different graphs. In common chemistry that
is three cases:

```
enolate       [CH2-]C(C)=O   and   C=C(C)[O-]
amide         CC(N)=O        and   CC(=[NH2+])[O-]
thiocyanate   N#C[S-]        and   [N-]=C=S
```

```python
from chemtrans import canonical_resonance, same_resonance_system

canonical_resonance("CC(=O)[CH2-]")                    # 'C=C(C)[O-]'
same_resonance_system("CC(=O)[CH2-]", "CC([O-])=C")    # True
```

The representative is the lexicographic minimum of the enumerated forms:
deterministic, which is the only property a canonical form needs, and
**not** a claim about which structure contributes most. For hydrazoic acid
it picks a charge-separated form no chemist would draw first. That is
fine, and it would be wrong to read it as naming the major contributor.

`explore(..., unify_resonance=True)` applies this to deduplication and to
the novelty check, so a catalogued molecule drawn the other way is
recognised. It is off by default: enumeration costs time per molecule and
most libraries never emit the asymmetric cases.

**Resonance is not tautomerism.** Acetone and prop-1-en-2-ol differ by
where a hydrogen sits, which makes them two compounds that interconvert,
not two drawings of one. Nothing here merges them, and a test holds that
line -- merging tautomers would be a worse error than leaving resonance
forms apart.

**When the enumeration is truncated it says so and gives up the
unification.** A large conjugated system can have very many forms, and a
minimum taken over whichever subset was generated first would depend on
generation order -- the one thing a canonical form may not do. The result
falls back to plain canonical SMILES and sets `truncated`.

## The template library

The package ships a curated template library. Until recently it shipped none
at all -- every template lived in a test module, so using the engine meant
importing from `tests/` or writing your own:

```python
from chemtrans import default_engine, explore, known_molecules

engine = default_engine()                    # 38 templates, exercised by the suite
explore(engine, ["CC(=O)O", "CCO", "CN"], max_reactants=2)
```

`KNOWN_REACTIONS` is the other half. Each entry records a reaction the
library produces, together with the template that produces it, and the suite
**replays every one of them**: a template that stops working, or starts
producing something else, fails the build rather than leaving a stale record
behind. Several entries were found by running `explore` over a shelf of
reagents rather than written by hand -- including the two self-reactions,
acetic anhydride and the butadiene dimerization to 4-vinylcyclohexene, which
a person enumerating pairs tends to skip because reacting a molecule with
another copy of itself does not occur to them.

Recording findings also sharpens the novelty flag. Re-running the shelf above
against the catalogue now leaves none of its 6 results marked novel. It used to
leave one, and it was a case a curator should look at: an imine template firing
on a carboxylic acid, where the real reaction gives an amide. That template now
takes aldehydes and ketones only. The flag was not cleverness on the library's
part -- it is what happens when the verified findings are catalogued and the
doubtful ones are not.

`active_ester_aminolysis` is the newest entry and the one with a target
behind it: an N-hydroxy ester plus an amine, which is how a polyamine is
acylated arm by arm where direct condensation with the acid would not go.
Run four times over spermine it assembles 3,4,3-LI(1,2-HOPO) -- the oral
actinide chelator trialled as HOPO 14-1 -- atom for atom, and its reverse
SMARTS disconnects the same bond. `tests/test_hopo_chelator.py` carries that
route end to end, along with what it leaves out: the real synthesis protects
the hydroxypyridinone oxygens as benzyl ethers, and no protecting group has
any representation here.

Two deliberate omissions, both pinned as tests. `ketone_reduction_implicit_hydride`
reduces a ketone with no reductant and invents two hydrogens; it stays in
`library.DECOYS` as a worked example of what the mass balance check catches.
`peptide_bond_formation` was byte-identical to `amide_formation` -- a peptide
bond *is* an amide bond -- so it reported every finding twice and only the
general template ships. `tests/test_library.py` pins both.

Two templates arrived the other way round, having been written in a test
module and left there: `enolate_formation`, which the resonance tests needed
because it emits the carbanion drawing of an anion the catalogue records as
the alkoxide, and `aldose_ketose_isomerization`, glucose to fructose, which
was only present as the broken version in `tests/test_diagnostics.py`. The
broken version is now a decoy and the sound one ships.

**What a known reaction is not.** These are template applications that
balance and sanitize, curated by hand for chemical sense. They are not
evidence that a reaction runs under any conditions; the library carries no
conditions, yields or rates, and `confidence` is a number the template author
chose. A reaction absent from the catalogue means nobody added it.

### Reaction families

The organic set is what `default_engine()` loads and what `explore` sweeps
with. The process and biochemistry templates -- Haber-Bosch, the contact
process, Fischer-Tropsch, Birkeland-Eyde, ozone, the Krebs cycle,
nitrogenase, water electrolysis, metal catalysis and chelation, the enzyme
steps -- used to live inside the test file that exercised each, so a caller
could not reach them without importing from `tests/`. They now ship as named
families, alongside four more: the **cumene process** (benzene and propene
to phenol and acetone, the route almost all phenol comes by), the **Solvay
process** (soda ash from brine and limestone, ammonia recovered),
**chlor-alkali** (electrolysis of brine, and the bleach a leaking membrane
makes instead), and **metal displacement** (the activity series, written as
net ionic equations; aluminothermic reduction is in `metallurgy`, which
writes the oxide out):

```python
from chemtrans import ChemTransEngine, library

library.groups()                      # every family
engine = ChemTransEngine(library.group("krebs_cycle"))
both = ChemTransEngine(library.standard_templates()
                       + library.group("enzyme_reactions"))
library.all_templates()               # the organic set plus every family
library.templates_for(["organic", "metallurgy"])   # by name, deduplicated
```

`templates_for` is what the CLI and the query shell take `--family` for, so
a sweep is not restricted to the organic set:

```console
$ chemtrans explore "[Au]" "[N+](=O)([O-])[O-]" "[H+]" "[Cl-]" \
      --family precious_metals
$ chemtrans query "SELECT ... FROM discoveries" --shelf CCO --family all
```

`organic` is the standard set and `all` is everything shipped. The default
is still the organic set: `all_templates()` is 276 templates, and sweeping a
shelf with every one of them answers a different question from "what can the
general-purpose set do with this?".

The `photosynthesis`, `human_hormones`, `fertilizer`, `wood_pyrolysis` and
`syngas` families have their own sections:
[Photosynthesis](#photosynthesis), [Human hormones](#human-hormones),
[Fertilizer production](#fertilizer-production) and
[Wood pyrolysis and syngas](#wood-pyrolysis-and-syngas).

A carbonyl pattern is written as what it is not, and what it is not is
easy to under-state. `acetal_formation` excluded the acid and amide
carbons and still acetalized CO2, because both exclusions name a `CX3`
carbon and CO2's is `CX2`: the product was the dialkyl carbonate that
`dialkyl_carbonate_formation` already makes, offered at a higher
confidence than it. The shared constant is anchored to `CX3` now, which
also closes the same hole in `aldehyde_oxidation`, `cannizzaro` and
`aldol_addition` -- those three were protected only by the `;H1` each
appends, which CO2 fails for an unrelated reason. This is the fourth
template whose substrate scope was wider than its name; each was found by
a discovery run or by the fuzzer, and `FINDINGS.md` records them.

The `maillard` family was not lifted from a test file either. It holds the
two steps of non-enzymatic browning that are single graph edits -- the
aldose/amine Schiff base and the Amadori rearrangement to the
1-amino-1-deoxy-2-ketose -- and stops there. Everything a cook means by the
Maillard reaction happens after the Amadori product: fragmentation,
dehydration to dicarbonyls, Strecker degradation, and polymerization to
melanoidins, which are not one compound and have no structure to write.
Neither template is `imine_formation` with a longer pattern: both require a
reducing sugar's alpha-hydroxy carbon, so acetaldehyde does not fire. That
is a SMARTS restriction a curator wrote, not selectivity the engine derived.

The Amadori step returned nothing for any sugar written with its
configuration until this was fixed: `[C@H]` writes that hydrogen
explicitly, and the product pattern kept it while adding the C=O, so the
carbon had five bonds and would not sanitize. The template matched and
`predict` returned an empty list, which is indistinguishable from a
substrate the template does not cover. Every test in the family used flat
SMILES, so nothing caught it. Both steps are now in `KNOWN_REACTIONS` with
D-glucose written as it is, and the fuzzer carries
`a_defined_stereocentre_does_not_stop_a_template`, which sweeps the whole
library for the same shape.

The `metallurgy` family was also written for the library rather than lifted;
see "Metallurgy" below. So were `petrochemistry`, `precious_metals`,
`rare_earths`, `helium`, `hydrogen`, `supercritical_co2` and `sugars`; see
"Petrochemistry", "Precious metals", "Rare earths", "Helium", "Hydrogen",
"Supercritical CO2" and "Sugars".

Families are deliberately *not* folded into `standard_templates()`: a
default engine holding the contact process would sweep sulfur trioxide
templates over organic substrates on every `explore` run. One name means one
template across the whole library, which `tests/test_library.py` checks --
before the move, two test files defined different templates both called
`haber_bosch`.

`basic_chemistry` is a family that is general rather than specific: the
introductory set, in three parts. General chemistry (methane combustion,
silver chloride precipitation, zinc with hydrochloric acid, carbonate
acidification, H+ with OH-), Bronsted base chemistry (alkoxide formation and
E2 dehydrohalogenation) and the core organic transformations the organic set
was missing (aldol addition, Grignard addition, aromatic nitration, SNAr,
carboxylic acid reduction). Enolate formation belongs in the Bronsted part
and is left out because it ships in `standard_templates()`: one name, one
template. It is a family and not an addition to the standard set for the
usual reason: seven of its twelve templates fire on bare ions, and
`default_engine()` should not sweep hydroxide and nitronium over organic
substrates.

Those seven are written as **net ionic equations**, so the quantity
conserved is the reactants' charge rather than zero -- hydroxide in, -1 out.
Spectator ions are absent because a dissolved salt has no single graph:
`[Na+].[Cl-]` is two fragments in one SMILES, which the engine reads as one
reactant molecule.

`nucleophilic_aromatic_substitution` is the sharpest limitation in the
library and is pinned as a test. It fires on chlorobenzene and methoxide and
returns anisole: balanced, charge-conserving, every species sanitizing, for a
reaction that does not go. SNAr needs an electron-withdrawing group ortho or
para to the halide, and that is an electronic property of a substituent
elsewhere on the ring -- nothing a reaction SMARTS can require. The template
reports the dead substrate and the activated one identically, and its
confidence of 0.4 is a curator's number, not a derived one.

`acid_base` is a second general family: proton transfer to and from the bases
and acids organic chemistry meets, as net ionic equations. Phenol with
hydroxide; ammonium, alkylammonium, dialkylammonium and trialkylammonium with
hydroxide, one template each because RDKit keeps the explicit hydrogen count a
bracket atom was written with; an amine with a proton; a carboxylate with a
proton; a hydrogen halide with hydroxide; bicarbonate with a proton, to carbon
dioxide and water; and a carboxylic acid with an amine, to the ammonium
carboxylate that forms before any amide does. Strong acid with strong base is
`basic_chemistry`'s `mineral_acid_neutralization` and carboxylic acid with
hydroxide is the organic set's `acid_base_neutralization`; neither is
repeated. Nothing in the family carries a pKa (strength is asked separately,
through `chemtrans/pka.py` below), so a template that fires says
a proton can move, not that it does: acetic acid and methylamine give the salt
here whatever the solvent, and an amide's nitrogen, which does not protonate
as an amine does, is excluded by structure rather than by any acidity. It is
a family for the reason `basic_chemistry` is one: the templates take bare
ions.

`strong_acid_base` adds the strong acids and bases of general chemistry, nine
templates. Hydrochloric, hydrobromic, hydroiodic, nitric, sulfuric (first
proton) and perchloric acid ionize into water, written as hydronium so the
proton has a mapped origin and no bare `[H+]` is conjured; hydronium
neutralizes with hydroxide; nitric, sulfuric and perchloric acid neutralize
with hydroxide directly; the alkali hydroxides and calcium, strontium and
barium hydroxide dissociate; and carbon dioxide is taken up by hydroxide as
bicarbonate. Strong is a list the SMARTS names, not a strength it computes:
hydrogen fluoride neutralizes with hydroxide through the `acid_base` family
but does not ionize here, hydrogen sulfate neutralizes but is not ionized, and
no template carries a Ka (again, `chemtrans/pka.py` below), a concentration or
a counter-ion. None has a reverse,
since complete ionization is the claim. RDKit stores perchloric acid as Cl+3
with three O-, so those templates are written for that form. Like `acid_base`,
a family and not part of the organic set, for the reason the bare ions give.
`tests/test_strong_acid_base.py`.

`elements` holds 93 reactions of the bare elements with the usual
partners: hydrogen with chlorine and with bromine; phosphorus with oxygen (P4
to P4O10) and the oxide with water (to phosphoric acid); lithium, sodium,
magnesium and calcium with water, oxygen, chlorine or acid; potassium with
water and with chlorine; aluminium with oxygen and with acid; iron with
oxygen, acid and sulfur; zinc, copper and silicon with oxygen; copper with
chlorine and nitric acid; silver tarnishing in air with sulfide; hydrogen with
sulfur; chlorine and bromine displacing the heavier halides; beryllium,
boron, barium, titanium, chromium, manganese, cobalt, nickel, tin, lead and
mercury with oxygen, water or acid; rubidium, caesium, strontium, gallium,
indium, germanium, selenium, tellurium, antimony, bismuth, zirconium,
cadmium, molybdenum and tungsten with water, oxygen, chlorine or acid;
arsenic, vanadium, hafnium, yttrium, scandium, thallium, xenon, ruthenium,
rhodium, iridium and osmium with oxygen, acid or fluorine; niobium and
tantalum with chlorine, rhenium, palladium and platinum with oxygen; the
trivalent lanthanides (La, Nd, Sm, Eu, Gd, Dy, Ho, Er, Tm, Yb, Lu) plus
cerium and thorium with oxygen; praseodymium, terbium and promethium with
acid, technetium and polonium with oxygen, radium and francium with water;
and astatine, actinium and protactinium. Nitrogen,
carbon, oxygen, gold and uranium are absent because `birkeland_eyde`,
`haber_process`, `syngas`, `hydrogen`, `ozone`, `precious_metals` and the
`uranium` family already hold their basic reactions. The remaining noble
gases are not written as neutral molecules: neon and argon form no stable
compounds, and RDKit refuses a bond to krypton. Krypton and radon do form
gas-phase hydride ions (`[KrH+]`, `[RnH+]`) via the new `*_protonation`
templates; neon and argon have none.
Each is a net equation with its stoichiometry written out, so most take five
to seven reactants. Whether a metal reacts is the activity series, which no
template carries: `iron_acid_displacement` refuses copper only because its
SMARTS says Fe, and `iron_oxidation` fires without the water rust needs.
RDKit reads P4 as an aromatic cage, so the phosphorus template matches by
atomic number. A family and not part of the organic set: every one takes a
bare atom or ion. `tests/test_elements.py`.

`uranium` holds the conversion chemistry of the element, five templates: the
metal to the dioxide, the dioxide with hydrogen fluoride to the tetrafluoride,
the tetrafluoride with fluorine to the hexafluoride, the hexafluoride's
hydrolysis to uranyl fluoride, and the tetrafluoride reduced back to the metal
by two magnesium atoms (`UF4 + 2 Mg -> U + 2 MgF2`). The hydride route is
deliberately not written, and nothing is nuclear: a reaction SMARTS edits
bonds, so fission, decay and enrichment cannot be expressed, and the templates
treat an isotope-labelled atom like any other (pinned in the tests), so a hit
says nothing about separation or a reactor. `tests/test_uranium.py`.

## Reaction discovery

`chemtrans/discovery.py` answers the question the rest of the API does not.
`predict` takes one specific reactant set, `synthesize` works backwards from a
target, and `analyze` checks a proposed product; none of them asks *what can
this shelf of reagents make?* `explore` does, by enumerating reactant
combinations and applying the library to each. It is forward search where
`synthesize` is backward search.

```python
from chemtrans import ChemTransEngine, explore, summarize

engine = default_engine()        # or ChemTransEngine([...]) with your own
found = explore(engine, ["CC(=O)O", "CCO"], max_reactants=2)
summarize(found)["products"]       # ['CC(=O)OC(C)=O', 'CCOC(C)=O', 'O', ...]
```

Combinations are ordered and allow repetition, for two reasons this codebase
has met before: a reaction SMARTS matches its reactant templates positionally,
so A + B and B + A are different inputs; and a molecule may react with another
copy of itself -- two acetic acids give the anhydride, which is the sort of
thing a person scanning a shelf by hand overlooks. Deduplication then collapses
the orderings, so each finding is reported once.

`require_valid` (default true) keeps only applications that pass validation,
so the charge and mass-balance checks do the filtering. Setting it false is how
you find out a template is wrong: the filtered view is for using a library, the
unfiltered view is for debugging one. `find_gaps` is the complement, reporting
which transformations the library *cannot* reach -- the question that tells a
curator what to write next.

Combining the shelf only reaches templates that consume at most
`max_reactants` molecules, and 86 of the 248 shipped templates consume more
-- up to ten. Raising `max_reactants` to reach them costs
`len(substrates) ** arity`, which for the ten-reactant templates is over a
million combinations for a shelf of four and is refused. So `explore` runs a
second pass for exactly those templates, enumerating each from its own
reactant patterns: every position is matched against the shelf, and the
candidates are the product of the matches. Aqua regia -- gold, nitrate, four
protons and four chlorides -- is one candidate rather than 1,398,100
combinations, and the 79 high-arity templates a given shelf cannot feed are
ruled out by a position nothing matches, before any reaction runs.

```python
explore(engine, shelf, guided=False)     # the flat sweep alone
```

Both enumerations are bounded up front and **refuse rather than truncating**:
an answer to "is there anything here?" that stopped early without saying so
would be worse than no answer. They are counted separately, because they are
different enumerations, and the message says which one is over its budget.

The shelves the ledger runs are registered, so a run can be repeated by name
and `tests/test_shelves.py` pins what each returns:

```python
from chemtrans import ChemTransEngine, explore, library, shelf

engine = ChemTransEngine(library.templates_for(["all"]))
explore(engine, list(shelf("redox").substrates), max_reactants=2)
```

Every molecule `library.py` names in a `KnownReaction` or a `Shelf` has a
PubChem reference in `chemtrans/pubchem.py`: its InChIKey, which RDKit computes
and PubChem indexes, and its CID once one is confirmed.

```python
from chemtrans import pubchem

pubchem.ref("CCO").page_url      # https://pubchem.ncbi.nlm.nih.gov/compound/702
pubchem.ref("C=CC").lookup_url   # PUG REST query by InChIKey; no CID confirmed yet
```

Most rows have a key and no CID yet. A CID is never written from memory: it is
filled by `python tools/pubchem_refs.py resolve --verify` (PUG REST, checked
back against the InChIKey) or entered after a source was found that lists it
beside the same key. The tool finds the molecules with `ast`; `check` fails
when the table and the library disagree, and `tests/test_pubchem.py` runs it.
A reference says which compound PubChem files a structure under. It does not
say the reaction occurs or is recorded there. Molecules named only in prose,
such as a decoy's counterexample, are not covered.

The same molecules have CAS numbers in `chemtrans/cas.py`:

```python
from chemtrans import cas

cas.cas("CCO")  # "64-17-5"
```

`cas.lookup(smiles)` also covers molecules the library does not name, using
the optional `chemicals` package (`pip install -e ".[cas]"`); it never
raises and returns `None` when nothing is found. Triage reports carry a `cas`
map per finding and a `CAS:` line in the text form; `SynthesisRoute.to_dict()`
carries the same map, and the `discoveries` query table has `reactant_cas`
and `product_cas` columns, as does `known_reactions` (`?` where no number is
known).

The `cas.lookup` fallback returns one number per structure, the primary one in
the `chemicals` tables. For a monomer with a polymer that can be the polymer's:
`C=CO` would give 9002-89-5 (polyvinyl alcohol), not 557-75-5. `_OVERRIDES` in
`chemtrans/cas.py` holds the corrections found by hand against the CAS
database (that one); nothing detects another. The shipped table, which covers
only molecules `library.py` names, is not affected. A product the library does not name should have its
number checked against CAS before use.

A tautomer of a recorded molecule gets `None`, not its neighbour's number: the
match is on the fixed-H InChI, since a standard InChIKey would give an amide
and its imidic acid one number.

`cas.tautomer_of(smiles)` names the recorded tautomer and its number when that is
why a molecule has none: `CN=C(C)O` gives `("CNC(C)=O", "79-16-3")`. Triage
reports and routes carry these as `cas_tautomers` and the text report adds a
`tautomer:` line. The query tables show `?` as before.

`None` means unrecorded. The numbers come from the `chemicals` package's
tables, matched by InChIKey, not from CAS itself. Regenerate with
`python tools/cas_numbers.py write path/to/chemicals/Identifiers`.

`FINDINGS.md` is the ledger of what running this module has actually turned
up -- the over-match bugs, what was fixed, what is wrong on purpose, and the
counts each shelf gives -- and is updated per run.

**What discovery means here.** Every result is a template application, which is
a graph-level hypothesis and nothing more. Enumerating hypotheses
systematically is not discovering chemistry, and `novel` means only "absent
from the declared known set". What the module genuinely offers is coverage and
filtering. The boundary is pinned as a test, with a copy of the imine template
the library used to ship, which matched any C=O, including a carboxylic acid's
(the shipped one now takes aldehydes and ketones only): exploring acetic acid
with methylamine
"discovers" an imine where the real reaction gives an amide -- and charge, mass
and every conservation check are content. (Triage now ranks that one lower,
because its product is an imidic acid; see below.) **The filter removes results that break
conservation laws; it cannot remove results that obey them and are still
wrong.**

### Triage and reporting

A shelf of ten substrates produces more findings than anyone will read, and
`explore` orders them only by the template's curated confidence. `triage`
supplies a reading order from seven criteria, each decidable from the finding
itself:

| Criterion | Met when |
|-----------|----------|
| `novel_product` | a product is absent from the declared known set |
| `atoms_accounted` | every reactant atom appears in the products |
| `fully_specified` | no wildcard atoms in the reactants or products |
| `stable_products` | no product carries a motif that rearranges or decomposes on its own |
| `curated_transformation` | the template cites literature, not a hypothesis |
| `confident_template` | the template's curated confidence is at least 0.5 |
| `unambiguous_outcome` | the template had one way to act on these reactants, not several differing only in which position reacted |

`unambiguous_outcome` is the one that does most of the ordering. On the union
of all ten shelves the other six are met by 95% of findings or more, two of
them by every finding, and 74% of findings scored a flat 1.0: the score
ordered almost nothing, and what order there was came from the tiebreak.
This criterion splits that band, because a reactant set the library has five
ways to act on -- a sugar's five hydroxyls, none of them preferred, since
nothing here has regioselectivity -- is not what a curator reads first. It
took the top band from 74% of findings to 23%. `explore` records the count
on each finding as `outcomes`, where it is known; a `Discovery` built by
hand defaults to 1.

**The range is still narrow, and structurally so.** `fully_specified` and
`curated_transformation` are met by every finding a sweep of the shipped
library produces -- there is no wildcard template and no hypothesis template
in it -- so they contribute a fixed two sevenths and can order nothing. They
are kept because they guard what the report claims, not because they sort.
Below the score the order is the template's confidence and then a
deterministic key.

```python
from chemtrans import explore, render_report, triage, triage_report

found = explore(default_engine(), ["CC(=O)O", "CCO", "CN"], max_reactants=2)
best = triage(found, min_score=1.0)        # the findings meeting all six
best[0].score, best[0].met, best[0].unmet  # the arithmetic, not just the rank
print(render_report(triage_report(found)))
```

`score` is the fraction of criteria met -- all six count equally, because
weighting them would invent a precision the inputs do not have -- and `met`
and `unmet` name every one, so a rank can be audited rather than trusted.
Findings that fail validation are dropped rather than ranked low: a result
that breaks conservation of charge or matter is not worth reading whatever
else is true of it. Ties break on confidence and then the deduplication key,
so a report does not reshuffle between runs.

`stable_products` is the chemical sense check, `chemtrans/sense.py`. It reads
the *products* for four curated motifs that collapse on their own -- an
enol, an imidic acid, a geminal diol, a carbon radical or carbene -- and
names them: `Triaged.concerns` maps each flagged product to its motifs, and
the text report prints a `concern:` line. It is also callable alone:

```python
from chemtrans import unstable_motifs

unstable_motifs("C=CO")      # ('enol',)  -- vinyl alcohol, to acetaldehyde
unstable_motifs("CN=C(C)O")  # ('imidic_acid',)  -- to N-methylacetamide
unstable_motifs("CC=O")      # ()
```

Over every shelf with every family, it flags 3 of 215 findings, all from one
template: `paraffin_dehydrogenation` applied to ethanol. It used to flag
`imine_formation` applied to an acid as well, before that template was
restricted to aldehydes and ketones. An empty result means no
listed motif matched, not that the product is stable. Carbonic and carbamic
acid are left out on purpose: they decompose, but they are real species in
solution and the library ships templates for them. It cannot see a wrong
template whose product is stable.

The same flag is on the data, not only in triage: `Discovery.to_dict()` and
`SynthesisRoute.to_dict()` carry an `unstable` map (SMILES to motif names, empty
when clean), and the `discoveries` query table has a `product_unstable` column,
joined like `products` with `-` for a clean molecule (`enol + -`). Products only;
a route also checks its target and every intermediate, since passing through one
is the concern. Starting materials are the caller's and are not checked.

A finding that is a proton transfer between two species `chemtrans.pka` covers
-- HA + B giving A- and BH+, water for hydroxide's BH+ -- also carries
`Triaged.transfer`, the verdict from `transfer_between(reactants, products)`:
which way the tabulated pKa values send the proton, and by how many units. The
text report prints a `proton transfer:` line, and the JSON report a
`proton_transfer` object. It is not a seventh criterion and does not change the
score: most findings are not proton transfers, so a criterion would be vacuous
for them and would rescale every score. It orders instead. Among findings of
equal score a disfavoured transfer comes after the rest, so the ammonium
salt of ammonia and bicarbonate (delta pKa -1.08) reads after the one of
ammonia and acetic acid (+4.49). A difference under one unit is printed as
marginal. A bare `[H+]`, which is how `amine_protonation`,
`carboxylate_protonation` and `mineral_acid_neutralization` write the proton, is
read as what it is in water: hydronium. `B + [H+] -> BH+` is judged as
`B + H3O+`, so ammonia with a proton reads +10.99 and hydroxide +17.48, each
with the table's 55.5 M water-convention warning. A bare proton that ends in
anything but BH+ -- `bicarbonate_acidification`, which ends at water and carbon
dioxide -- is not a transfer and gets no verdict, and neither does anything the
table does not cover: the verdict is absent there, not favourable.

`triage_report` attaches the counts, the criteria and the limitations;
`render_report` prints it with the limitations first. A report may shorten
its list of findings, but says so and states the full count -- unlike
`explore`, which refuses to truncate, because there the omission would be
invisible.

The listing makes the same bargain with regiochemistry. No template in this
library has regioselectivity, so a reactant set with several reactive
positions returns one finding per position: on the union of all ten
shelves, one `acetal_formation` set returned 25 products that differ only
in which of a sugar's hydroxyls reacted, and that template held 182 of the
465 findings. Those are distinct molecules and `explore` returns every one.
The listing shows one entry per template and reactant set, with `variants`
saying how many it stands for, which cuts it to 30 entries -- the number of
reactant sets it really found. A polyol is why this cannot be fixed in the
SMARTS: every one of a sugar's hydroxyls really does react, and nothing in
a local pattern distinguishes it from ethylene glycol.
`group_variants=False` restores one entry per finding. Every count in the
report, `total` and `ranked` and `met_counts`, is still taken over every
finding. From the CLI:

```console
$ chemtrans explore "CC(=O)O" "CCO" "CN" --limit 5
$ chemtrans explore "CC(=O)O" "CCO" --min-score 1.0 --json
```

**A rank is a reading order and nothing else.** No criterion is evidence that
a reaction occurs, and `curated_transformation` means the template cites
literature for the transformation *class*, not that a validated procedure
backs this application of it. The loose imine template the library once
shipped is caught only because its product is an imidic acid. A template that moves the methyl group from methylamine onto
acetic acid, giving methyl acetate and ammonia, balances and makes only stable
products, so it and the amide are both novel, balanced, fully specified,
literature-backed and confident: **both score 1.0**, and the pair is pinned as
a triage test. Triage orders reading; it does not know which one is chemistry.
Nothing in this package detects a breakthrough.

## Querying the library

The catalogue could already answer "which reversible condensations does the
library ship?" -- as an import, a comprehension and a sort. `chemtrans/query.py`
takes the same question as a string, and `chemtrans repl` reads them
interactively:

```console
$ chemtrans query "SELECT name, confidence FROM templates \
                   WHERE reversible = true ORDER BY confidence DESC LIMIT 3"
$ chemtrans repl --shelf "CC(=O)O" CCO
chemtrans> SELECT reaction_class, COUNT(*) FROM templates \
...        GROUP BY reaction_class ORDER BY count DESC LIMIT 3
reaction_class  count
--------------  -----
redox           43
reduction       19
oxidation       19
(3 rows of 49)
note: Every row is a template application: a graph-level hypothesis, not
      evidence that a reaction occurs, is selective or is safe.
note: confidence is a number the template author chose, and ...
chemtrans> SELECT reactants, products FROM discoveries WHERE novel = true
```

One query per line in the shell, `\` continues a line, and a line starting
with `.` is a command: `.tables`, `.schema`, `.shelf`, `.json`, `.help`,
`.quit`.

Four tables. `templates`, `known_reactions` and `decoys` are the shipped
data, read straight off the dataclasses -- every family included, not only
what `default_engine()` loads. `discoveries` is **computed**: it is `explore`
over the shelf set with `--shelf` or `.shelf`, so querying it runs the engine,
costs what `explore` costs, and refuses an oversized enumeration with the same
message. It is built once per shelf, and never built at all by a query that
does not name it.

```python
from chemtrans import run_query, shell_database

db = shell_database(["CC(=O)O", "CCO"])            # tables over the library
run_query("SELECT name FROM templates WHERE family = 'ozone'", db).rows
run_query("SELECT COUNT(*) FROM discoveries", db).rows      # runs explore
```

The language is one page: `SELECT` of columns or `COUNT(*)`, `FROM` one
table, `WHERE` over `= != <> < <= > >=`, `LIKE`, `IN`, `IS NULL`, `AND`, `OR`,
`NOT` and parentheses, `GROUP BY` with `COUNT(*)`, `ORDER BY`, `LIMIT` and
`OFFSET`. **No joins, no subqueries, no writes** -- anything that is not a
SELECT is refused at the first word rather than parsed. Two refusals are
deliberate rather than missing: comparing a text column with a number is an
error instead of an empty result, since an empty result would read as "no
such row"; and `SELECT name, COUNT(*)` without `GROUP BY name` is refused
rather than answered with some arbitrary row's name.

**A table of hypotheses is still a table of hypotheses.** Every result drawn
from `templates`, `known_reactions` or `discoveries` carries the same caveats
the rest of the package does -- `confidence` is a number a template author
chose, `evidence='literature'` is about the transformation class -- and
`render_table` prints them under the rows, because tabular output reads as
measurement when nothing says otherwise. Rows from `decoys` say the louder
thing: those templates are curated to be **wrong**.

## Thermodynamics and kinetics

Everything else in this package reasons from structure. `chemtrans/thermo.py`
does not, and cannot: a standard enthalpy of formation is measured, not
derived from a graph. So this module is **a table of measurements plus the
textbook equations that combine them**, and it refuses to answer for a
species the table does not cover.

That refusal is the design, not a gap in it. A plausible-looking equilibrium
constant for a molecule nobody has measured would be the most damaging thing
this package could emit -- worse than a fabricated structure, because a
number carries more authority.

```python
from chemtrans import reaction_thermodynamics, le_chatelier, cell_potential

haber = reaction_thermodynamics([("N#N", 1), ("[H][H]", 3)], [("N", 2)])
haber.delta_g                  # -32.8 kJ/mol
haber.equilibrium_constant     # 5.4e5
reaction_thermodynamics([("N#N", 1), ("[H][H]", 3)], [("N", 2)],
                        temperature=700.0).equilibrium_constant   # 3.2e-4
```

**Haber's compromise, in numbers.** Ammonia synthesis is strongly favoured
cold and hopeless hot -- nine orders of magnitude of equilibrium constant
between room temperature and plant temperature -- yet every plant runs hot,
because the rate at 298 K is nil. `le_chatelier` supplies the other half:
the reaction turns four moles of gas into two, so compression pushes it back
to the right, which is why the plant is also at 200 bar. Both directions
follow rigorously from a sign.

**The Birkeland-Eyde quench.** Nitric oxide decomposition has an equilibrium
constant around 1e30 at room temperature, and the gas survives anyway because
nothing happens at a measurable rate once cold. Cooling within milliseconds
is therefore not plant trivia but the entire reason there is a product. That
needs both halves to state, which is why they arrived together.

As a check on the arithmetic, water electrolysis returns 237.1 kJ per mole of
hydrogen and a cell potential of 1.229 V -- both measured values, reproduced
from formation data tabulated independently of them.

**What it does not do.**

- **It does not predict.** No species outside the table gets a number, and
  the error says so rather than estimating one.
- **Enthalpy and entropy are treated as temperature-independent**, the
  standard first approximation. Good to a few percent over a hundred degrees,
  and at arc temperatures good for an order of magnitude and no more. A far
  extrapolation is flagged in the report's `warnings`.
- **Standard states only.** No activity or fugacity corrections, so no
  equilibrium *extent* is offered: an ideal-gas yield at an ammonia plant's
  200 bar would be precise and wrong. `le_chatelier` gives direction only.
- **The engine does not consult any of this.** `predict` still applies a
  graph edit and reports it; a template still carries conditions as free
  text. These are two calculations a caller can run together, not one
  pipeline.

## Acid strength (pKa)

`chemtrans/pka.py` answers the question the `acid_base` templates cannot:
whether a proton transfer goes, and how far. It has the same shape as
`thermo.py` -- a table of measured values plus the textbook equations -- and
the same refusal: a pKa is measured, not derived from a graph, so a species
outside the table raises `PkaDataUnknown` rather than being estimated.

```python
from chemtrans import pka_data, proton_transfer, fraction_protonated

pka_data("CC(=O)O")                       # acetic acid, 4.76
proton_transfer("CC(=O)O", "CN")          # delta_pka 5.88, K 7.6e5, favoured
proton_transfer("CC(=O)O", "Nc1ccccc1")   # delta_pka -0.16, K 0.69, not favoured
fraction_protonated("CC(=O)O", 4.76)      # 0.5
```

- `pka_data(smiles, role="acid")` returns the `PkaData` entry: the acid
  and its conjugate base as canonical SMILES, the value, the name, and
  `bound="<"` for a strong acid, whose true pKa is lower than the bound
  water imposes. `role="base"` asks for the conjugate-acid pKa of a base
  (`"CN"` -> methylammonium, 10.64).
- `proton_transfer(acid, base)` computes
  `delta_pka = pKa(BH+) - pKa(HA)` and
  `equilibrium_constant = 10 ** delta_pka`. It returns `favoured=None` when
  bounds leave the sign open, warns when `|delta_pka| < 1` (both sides
  present in quantity) and when water or hydronium takes part, and carries
  `limitations` on every result.
- `fraction_protonated(smiles, ph)` applies Henderson-Hasselbalch to the
  listed acid site: `1 / (1 + 10 ** (pH - pKa))`. It raises `PkaBounded`
  for a strong acid, where only a bound is known.

**The two documented decoys, answered.** `ammonium_carboxylate_formation`
fires identically on acetic acid with methylamine and with aniline, because
a reaction SMARTS carries no pKa. The table gives delta pKa +5.88 for the
first (K = 7.6e5) and -0.16 for the second (K = 0.69) -- the difference the
template cannot see. Likewise hydrogen sulfate has pKa 1.99: not a strong
acid, unfavoured to protonate water, but overwhelmingly favoured with
hydroxide, the same split `strong_acid_base` pins by template.
`tests/test_pka.py`.

**What it does not do.**

- **It does not estimate.** No pKa is derived from structure; an unknown
  species raises, as in `thermo.py`.
- **Aqueous, 25 C, dilute.** No solvent or ionic-strength correction. Water
  and hydronium use the 55.5 M convention of the Evans/Williams tables
  (`HYDRONIUM_PKA = -1.74`, `WATER_PKA = 15.74`), so a calculation with
  them warns that unit water activity shifts the exponent by 1.74.
- **One site per entry.** Polyprotic and zwitterionic species have one entry
  per site (glycine has two), and the other sites are not considered.
- **Thermodynamics only.** It says nothing about rate, and no template
  consults it automatically: `predict` still reports the graph edit.

## Oxidation states

`chemtrans/oxidation.py` computes oxidation states from the definition --
each bond assigned to whichever atom is more electronegative, homonuclear
bonds split evenly -- rather than from the shortcut rules ("hydrogen is +1,
oxygen is -2") taught alongside it. The rules are easier by hand but have
ragged exceptions; the definition does not, and a computer has no reason to
prefer the shortcuts. So peroxide oxygen comes out at -1, carbon monoxide's
carbon at +2, perchlorate's chlorine at +7, and glucose's six carbons at
-1, 0, 0, 0, 0 and +1 -- individually various, averaging the zero the
summary formula implies.

```python
from chemtrans import oxidation_states, analyze_redox, state_summary

state_summary(["CC(=O)O"])          # {'C': [-3, 3], 'H': [1,1,1,1], 'O': [-2,-2]}
analyze_redox(["N#N", "[H][H]", "[H][H]", "[H][H]"], ["N", "N"]).electrons   # 6
```

This closes two gaps recorded elsewhere in the suite as out of reach. The
**Pd(0) -> Pd(II) -> Pd(0)** catalytic shuttle is now visible, where formal
charge saw two identical uncharged atoms. And **disproportionation** is
detected: in `3 NO2 + H2O -> 2 HNO3 + NO` the nitrogen states go
`[4,4,4] -> [2,5,5]`, two oxidised and one reduced, which an
element-by-element sum would miss entirely because the totals are equal.

Two conventions, both choices rather than consequences:

- **Dative bonds contribute nothing to either atom**, the standard
  convention in coordination chemistry. This is what makes the copper of an
  ethylenediamine complex come out at +2 rather than an artefact of how the
  ligand was drawn.
- **Electronegativity is Pauling's**, and a few pairs sit close enough for
  the ordering to decide what convention decides differently. Phosphorus
  (2.19) and hydrogen (2.20) are the case: phosphine comes out `P(+3)`
  where convention says `P(-3)`. The same near-tie in borohydride resolves
  the other way, and there the ordering gives the conventional answer that
  the shortcut rules get wrong. No single consistent ordering satisfies
  both, so the wart is documented and pinned as a test rather than
  special-cased away.

**What this is not.** Oxidation state is a bookkeeping device, not a
measurable charge, and says nothing about where electron density actually
sits. More importantly, **the electron balance is not a new safety check**:
states sum to total charge, so if charge and atoms are conserved the
electrons balance automatically -- it follows from what `validate_molecules`
already enforces. What is genuinely new is *identification* of the redox
centres, not another conservation law. States are also paired across a
reaction by sorted order rather than atom mapping, the assignment that
assumes the least electron movement.

An element outside the electronegativity table raises rather than
defaulting, since a guessed value would produce a confident wrong answer.

## Functional groups

`chemtrans/organic.py` answers the question that comes before a reaction:
what is this molecule, in the terms an organic chemist would use? Groups are
found by substructure match against a curated list, and overlaps are all
reported rather than resolved -- an ester *is* a carbonyl and *has* a C-O-C,
so ethyl acetate comes back as all three.

```python
from chemtrans import group_names, analyze_groups, degree_of_unsaturation

group_names("CC(=O)OCC")         # ('ester', 'carbonyl', 'ether')
group_names("O=Cc1ccccc1")       # ('aldehyde', 'carbonyl', 'aromatic_ring')
degree_of_unsaturation("c1ccccc1")       # 4: three pi bonds and a ring
analyze_groups("CC(=O)OCC").warnings     # says the groups overlap, and why
```

Three patterns are narrower than their names suggest, each for the same
reason -- a broader one reported a group that misleads. `alcohol` asks for
an sp3 carbon, so an acid's hydroxyl and a phenol's do not match it; the
amine patterns exclude a nitrogen next to a carbonyl, which is an amide.

`degree_of_unsaturation` is the one number here that is derived rather than
matched, and it **returns `None` rather than guessing** where an element's
valence cannot be assumed -- sulfur, phosphorus, any metal, anything
charged. A molecule of C, H, N, O and halogen is the case it is right for.

**What a match is not.** Finding an ester says the atoms are connected like
an ester. It says nothing about whether that ester hydrolyses, how fast, or
under what conditions. Tautomers match as drawn, so an enol does not report
a ketone, and a group that is absent from `GROUP_PATTERNS` is one nobody has
added -- the list is curated, not a taxonomy.

## Bonding, coordination and shape

`chemtrans/inorganic.py` answers the structural questions an inorganic
course asks: how ionic a bond is, how many things are bound to a centre, and
what shape VSEPR gives it. Bond polarity uses the electronegativity table
`chemtrans/oxidation.py` already keeps -- one table, so the two cannot
disagree, which is why `electronegativity()` is now public.

```python
from chemtrans import bond_character, classify_bonds, analyze_geometry

bond_character("Na", "Cl").character        # 'ionic' (difference 2.23)
bond_character("C", "H").character          # 'nonpolar_covalent'
classify_bonds("CCO")                       # 8 bonds, implicit hydrogens included

analyze_geometry("O", 0).shape              # 'bent': 2 bonds, 2 lone pairs
analyze_geometry("F[Xe](F)(F)F", 1).shape   # 'square planar'
```

The shape follows from electron bookkeeping -- valence electrons, less the
formal charge, less what went into bonds -- not from a table of molecules,
and a dative bond is counted on both sides of it: the donor spends the whole
pair, the acceptor spends none and still gains a domain.

Two refusals, both deliberate:

- **A d- or f-block centre gets no shape.** VSEPR has no account of
  transition metal geometry; ligand field effects decide it. The
  coordination number is still reported, and `lone_pairs`, `steric_number`
  and `shape` come back `None` rather than as arithmetic that looks like an
  answer.
- **A lattice is not a molecule.** Written as `[Na+].[Cl-]`, sodium chloride
  has no bond between its ions, so `classify_bonds` reports nothing at all
  -- not an ionic bond. The pair of elements still has an answer, asked
  directly as `bond_character("Na", "Cl")`. Several templates in
  `library.group("solvay_process")` are net ionic equations for the same
  reason -- the slaker takes a free oxide ion, where `metallurgy`'s lime
  kiln writes CaO as a molecule, so the two steps do not chain.

**What VSEPR is worth.** It predicts shape from electron-pair repulsion and
gets the common cases right. It gives no bond lengths and no precise
angles: water's 104.5 degrees against a tetrahedral 109.5 is exactly what it
cannot quantify.

## Diagnosing a template

`predict` returns nothing both when no template matched and when a template
matched and built a product that could not be sanitized. Those call for
opposite responses -- write a template, or fix the one you have -- and
collapsing them cost real time while this suite was being written.
`diagnose` separates them:

```python
report = engine.diagnose(["OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O"])
report["matched_nothing"]            # False: something did match
report["failures"][0]["stage"]       # 'product_sanitization'
report["failures"][0]["raw_smiles"]  # ['C(O)[C@H](=O)...'] -- the five-valent carbon
```

The unsanitized product is included, which is usually the fastest way to see
the defect. `predict(..., failures=[...])` is the underlying plumbing;
collecting diagnostics is opt-in and the existing signatures are unchanged.

An unparseable SMARTS never gets this far: `register_template` parses it up
front and refuses, so a broken template fails loudly at registration rather
than silently at search time.

## Stereochemistry matching

`RunReactants` does not match on stereochemistry, which would make substrate
specificity -- the whole of what an enzyme does -- inexpressible. Where a
reactant template specifies stereochemistry, `execute_reaction` therefore
checks each reactant against it with `useChirality=True` before running the
reaction, and refuses a reactant that cannot match that way.

Two honest limits:

- the check is **per reactant, not per match**, so a template with several
  candidate matches, one of them stereochemically valid, admits the whole
  application;
- **double-bond geometry is reliable; loosely written atom chirality is not.**
  A tetrahedral query only discriminates when it fixes enough neighbours for a
  parity to be determined.

Templates that say nothing about stereochemistry are untouched and still match
every stereoisomer, which is nearly all of them and is the correct behaviour:
a template that makes no claim should not be held to one.

## Validation: mass balance

`validate_molecules` compares the product atoms against the reactants'
(`expected_atoms`, which `predict` supplies from `atom_inventory`). The two
directions are deliberately not treated alike:

- **Atoms appearing** is an error and makes the report invalid. Nothing
  justifies creating matter. The usual cause is RDKit filling an open valence
  with implicit hydrogen, which turns NO into HNO without a word.
- **Atoms going missing** is a warning only. A template that omits a spectator
  or leaving group -- an unmapped halide, say -- is deliberate curation, not a
  defect.

`checks["atoms_conserved"]` reports the strict question; the narrower
`checks["no_atoms_created"]` governs validity. `ValidationReport.atom_delta`
gives the element-by-element difference, positive for appeared and negative
for missing, or `None` when sanitization failed and the counts are unknowable.

Turning this on caught a real defect in this repo's own templates: the ketone
reduction left its hydride source implicit, so the product's two hydrogens
came from nowhere. Its notes had admitted as much in prose. The template now
writes H2 out, and the implicit-hydride form is kept as a worked example.

Mass balance is necessary, not sufficient: ethanol "becoming" dimethyl ether
conserves every atom and is still nonsense.

## Validation and charge

`validate_molecules` parses and sanitizes each molecule, and reports the set's
total formal charge as `net_charge`. Given an `expected_charge` it also checks
that the set carries it, recording `checks["charge_conserved"]` and failing the
report with a specific error when it does not. `ChemTransEngine.predict` passes
the reactants' total charge automatically, so a template that turns neutral
reactants into an ion is reported invalid:

```python
# [Au] + 4 HCl -> [AuCl4]-  : neutral reactants, anionic product
prediction.validation.net_charge                  # -1
prediction.validation.checks["charge_conserved"]  # False
prediction.validation.valid                       # False
```

That is usually a template with a counter-ion, leaving group or redox partner
missing -- writing the bromide out of an SN2 displacement, for instance, is the
difference between a report that passes and one that does not. Predictions that
fail are still returned rather than suppressed: the engine reports.

If a molecule cannot be sanitized the total is unknowable, so `net_charge` is
`None` and no charge verdict is claimed.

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

## Metal chelation

`tests/test_metal_chelation.py` covers coordination chemistry, where the news
is better than expected in places:

- **Coordinate bonds exist.** RDKit's SMILES extension writes them as `->`,
  and a chelation template can form them, so complexation is expressible as a
  graph edit. Chelate rings can be written too, with ring-closure notation,
  and conserve mass and charge.
- **But the chelate ring is not perceived as a ring.** A bidentate chelate has
  five atoms and five bonds -- one cycle by any count -- and RDKit reports no
  rings and no ring bonds, because dative bonds are left out of ring
  perception. "Chelate" means exactly the formation of that ring, so the
  defining feature is invisible to anything that asks about rings. Covalent
  controls confirm ring perception is otherwise fine.
- **An ionic complex is indistinguishable from a mixture.** `[Ca+2].[EDTA4-]`
  has the same atoms and charge as the free ion beside the free ligand, and
  nothing says the metal is bound -- which is the difference between a
  sequestered metal and a toxic one.
- **Denticity, stability constants and pH dependence have no representation**,
  and they are most of what a coordination chemist needs. Each protonation
  state of EDTA is a separate, unlinked molecule.

The mass balance check earned its keep here immediately: the obvious way to
write a bidentate chelate names the metal twice in the product and silently
produces two nickel atoms from one. That is now rejected.

## Metal catalysis

`tests/test_metal_catalysis.py` covers the Suzuki-Miyaura cycle, and it is the
first catalyst in the suite the engine can genuinely represent. Every earlier
one -- V2O5, iron, FeMo-co -- is heterogeneous or enzymatic, not consumed, and
so has no place in a reaction SMARTS. A homogeneous organometallic catalyst is
a species with bonds, and all three steps are ordinary graph edits that
conserve mass and charge:

    1 oxidative addition     Pd(0) + Ph-Br        -> Ph-Pd-Br
    2 transmetalation        Ph-Pd-Br + Ph'B(OH)2 -> Ph-Pd-Ph' + BrB(OH)2
    3 reductive elimination  Ph-Pd-Ph'            -> Ph-Ph' + Pd(0)

Oxidation states have since been added, so the Pd(0) -> Pd(II) -> Pd(0)
shuttle -- which *is* the mechanism, and which formal charge cannot see,
both palladiums being uncharged `[Pd]` -- is now visible; see "Oxidation
states" below. Still missing is the rest of what makes it work:
**turnover** (one metal runs thousands of cycles; the engine reads it as a
stoichiometric reagent), **ligands** (the phosphine decides rate and
selectivity; `[Pd]` is a bare atom), and **asymmetric induction**, which is
harder still: the chiral ligand that induces it is not represented at all,
so there is nothing for the stereochemistry filter to act on.
Olefin metathesis is included as a second system: the metal alkylidene is
representable.

## The Krebs cycle

`tests/test_krebs_cycle.py` covers all eight steps, with coenzyme A truncated
to a thiol and the four reducing equivalents (3 NADH + 1 FADH2) carried as H2,
both clearly surrogates. Every step balances, and so does the net:

    acetyl-S + 3 H2O  ->  2 CO2 + HS + 4 [2H]

Step 7 is fumarase, already covered in the enzyme tests. What the cycle adds:

- **It is a cycle.** Oxaloacetate is consumed in step 1 and regenerated in
  step 8, making it a catalytic intermediate rather than a reactant. The
  engine holds eight unrelated templates and cannot state the net reaction;
  that is something a reader works out.
- **The search terminates on cycles only because it is bounded** -- by depth
  and node budget, not by detecting the cycle. This is exactly what
  `specs/Retrosynthesis.tla` models with its cyclic rule.
- **Prochirality (the Ogston problem).** Citrate is achiral and its two
  -CH2COOH arms are constitutionally identical, yet aconitase acts only on the
  arm derived from oxaloacetate. The engine returns one indistinguishable
  product and cannot express the distinction.
- **Isotopic labels survive in SMILES but not in `formula`.** Atom tracing is
  therefore not wholly out of reach, but any check that goes through `formula`
  or `atom_inventory` -- as several in this suite do -- silently drops the
  label.
- Succinate dehydrogenase shows the remaining stereochemistry gap, which is on
  the *product* side: the real enzyme yields fumarate and never maleate, while
  the template leaves the new double bond unspecified and so does not produce
  fumarate at all. Matching on stereochemistry is filtered now; writing it
  into a product is still the curator's job.

## Photosynthesis

`tests/test_photosynthesis.py` covers the `photosynthesis` family: water
oxidation, ATP synthesis, both RuBisCO reactions, and the Calvin cycle through
its regeneration phase.

    2 H2O + 2 PQ -> O2 + 2 PQH2          ADP + Pi -> ATP + H2O
    3 CO2 + 9 ATP + 6 [2H] + 5 H2O  ->  G3P + 9 ADP + 8 Pi

The test runs three turns from a pool, each step consuming only what earlier
steps left, and gets its three RuBP back with the same stereochemistry.
NADPH + H+ is carried as H2, plastoquinone is truncated to p-benzoquinone, and
sugars are open-chain.

What stays outside the templates:

- **The photon.** Water oxidation by a quinone is uphill without light. The
  template reports it as valid and does not mention light.
- **The link between the halves.** Water oxidation ends at the quinol and the
  Calvin cycle asks for H2. Cytochrome b6f, photosystem I and the NADP+
  reductase between them are not written, so 6 CO2 + 6 H2O -> C6H12O6 + 6 O2
  is not something the family derives.
- **The proton gradient**, so nothing drives ATP synthase.
- **The cycle.** The order of steps and how often each runs are the test's.
- **Carboxylation against oxygenation.** RuBisCO does both; each template
  fires on its own and no ratio is represented.
- **Most substrate specificity.** Where two sugar phosphates had to be told
  apart, the SMARTS says so. Transketolase and aldolase still accept any
  alpha-hydroxy aldehyde.

## Human hormones

`tests/test_human_hormones.py` covers the `human_hormones` family: three
endocrine pathways, each carried as far as it is one graph edit.

    tyrosine -> L-DOPA -> dopamine -> norepinephrine -> epinephrine
    androstenedione -> testosterone -> 5a-DHT     estrone -> estradiol
    tyrosine -> 3-iodo-L-tyrosine

The catecholamine pathway is complete: four templates, tyrosine in, adrenaline
out. The other two stop short on purpose. H2 stands in for the two-electron
reductant each oxygenase and reductase uses (tetrahydrobiopterin, ascorbate,
NADPH), trimethylsulfonium for S-adenosylmethionine, and I2 for the iodine
thyroid peroxidase delivers oxidized -- surrogates chosen so the stoichiometry
balances, as in `krebs_cycle` and `photosynthesis`.

Three templates write a stereocentre they create, which is the opposite choice
from `fumarase`: dopamine beta-hydroxylase writes (R), 17beta-HSD writes
17-beta, 5alpha-reductase writes 5-alpha, and each gives the hormone rather
than a mixture. One template serves two hormones -- the 17-ketone of
androstenedione and of estrone are the same graph, so testosterone and
estradiol come from the same edit, which also runs backwards as the family's
one reverse template.

What stays outside the templates:

- **Aromatase**, so no androgen becomes an estrogen. Three oxidations and a
  C-C cleavage is not one edit, and estradiol is reachable here only from
  estrone.
- **The thyroid hormones.** Iodination runs; joining two iodotyrosines into T4
  moves a whole ring between residues and is not one edit either. The family
  reaches no thyroid hormone, and the substrate is really a residue in
  thyroglobulin rather than the free amino acid.
- **Substrate specificity.** A template matches a functional group: the
  decarboxylase decarboxylates alanine, the reductase reduces cyclohexenone
  and writes "5-alpha" onto a carbon no steroid numbering reaches, and with
  the family loaded dopamine is hydroxylated on its ring as well as its side
  chain. Nothing here knows which hormone a substrate is meant to become.
- **The configuration, where the ring changes.** The tag that pins 17-beta on
  the D-ring pins nothing on a saturated A-ring: on 5alpha-androstanedione the
  same template gives both 3-epimers, androsterone and epiandrosterone.
- **Everything physiological.** No regulation, no tissue, no rate. A template
  match is a graph-level hypothesis here exactly as everywhere else in this
  package.

## Fertilizer production

`tests/test_fertilizer.py` covers the `fertilizer` family, eleven templates:

    CH4 + H2O -> CO + 3 H2                      steam reforming
    2 NH3 + CO2 -> carbamate -> urea + H2O      urea
    4 NH3 + 5 O2 -> 4 NO + 6 H2O                Ostwald oxidation
    NH3 + HNO3, 2 NH3 + H2SO4                   ammonium nitrate, sulfate
    rock + H2SO4 or H3PO4                       phosphoric acid, superphosphates
    H3PO4 + NH3 -> MAP, + NH3 -> DAP            ammonium phosphates

The steps in between are in other families, so a whole route needs several:

```python
engine = ChemTransEngine([t for name in ("fertilizer", "haber_process",
                                         "fischer_tropsch", "contact_process",
                                         "birkeland_eyde")
                          for t in library.group(name)])
```

The tests run three routes from a pool: methane and nitrogen to urea, ammonia
to ammonium nitrate, and sulfur and rock to diammonium phosphate. The order of
steps and how often each runs are the test's.

What stays outside the templates:

- **The counter-ions.** Salts come out as separate ions and phosphate rock is
  bare PO4(3-). Calcium and gypsum are absent. Rock written with its calcium
  is rejected by the charge check.
- **Fluoride.** Real rock is mostly fluorapatite and releases HF when
  acidulated. No template shows it.
- **Hazard.** Ammonium nitrate is an oxidizer that can detonate. The template's
  `notes` say so; the validation report does not.
- **Selectivity and conversion.** Ammonia oxidation competes with N2, urea
  synthesis is incomplete and forms biuret; neither by-product is written.
- **Potash**, which is mined rather than made, and nutrient grades.

## Wood pyrolysis and syngas

`tests/test_wood_pyrolysis.py` covers the `wood_pyrolysis` family, twelve
templates:

    cellulose -> levoglucosan -> 6 C + 5 H2O    tar, then char
    glycoside + H2O -> sugars -> open chain     what the next two act on
    xylose -> furfural, glucose -> HMF          + 3 H2O
    aldose -> glycolaldehyde + shorter aldose   retro-aldol
    beta-O-4 lignin -> phenol + aryl ketone     lignin
    ArOCH3 + H2 -> ArOH + CH4, or ArH + CH3OH   methane, methanol
    2 CH3COOH -> acetone + CO2 + H2O            ketonization
    RCHO -> RH + CO                             decarbonylation

`tests/test_syngas.py` covers the `syngas` family, eight templates:

    C + H2O -> CO + H2,  C + 2 H2 -> CH4        gasification
    2 C + O2 -> 2 CO,  C + O2 -> CO2            partial and full oxidation
    CH4 + CO2 -> 2 CO + 2 H2                    dry reforming
    2 CH4 + O2 -> 2 CO + 4 H2                   partial oxidation
    CO2 + H2 -> CO + H2O                        reverse shift
    CO + 2 H2 -> CH3OH                          methanol

The rest of syngas chemistry is in other families, so a whole route needs
several. Acetic acid comes from acetylated xylan by `ester_hydrolysis`, in
`standard_templates()`:

```python
engine = ChemTransEngine([t for name in ("wood_pyrolysis", "syngas",
                                         "fischer_tropsch",  # shift, FT
                                         "metallurgy",       # Boudouard
                                         "fertilizer")       # steam reforming
                          for t in library.group(name)])
```

The tests run routes from a pool, cellobiose by way of char to methanol among
them. The order of steps and how often each runs are the test's.

What stays outside the templates:

- **Wood.** Cellobiose, xylobiose and one lignin dimer stand in for the
  polymers. There is no composition, moisture or ash.
- **Yields.** The split between char, tar and gas depends on temperature,
  heating rate and residence time. None is represented; charring is written at
  its stoichiometric limit.
- **Char as a material.** It is separate bare carbon atoms. Real char is
  aromatic and keeps some hydrogen and oxygen.
- **Radicals.** Most of lignin's pyrolysis is radical chemistry. H2 stands in
  for the hydrogen those radicals take from the tar.
- **Equilibrium and the H2:CO ratio.** The shift ships in both directions and
  nothing chooses between them.
- **Hazard.** CO is toxic, H2 and CO are flammable, and wood tar contains
  carcinogens. No check reports it.

## The Birkeland-Eyde process

`tests/test_birkeland_eyde.py` covers arc nitrogen fixation -- the first
industrial route, displaced by Haber-Bosch on energy cost, and now revived as
plasma fixation because it needs only air and electricity:

    N2 + O2 -> 2 NO -> 2 NO2 -> HNO3 -> Ca(NO3)2

This chemistry is unusually hostile to the engine, and most of the file says
why:

- **Radicals need forcing.** NO, NO2 and the atomic N and O of the Zeldovich
  chain all carry unpaired electrons. RDKit satisfies an open valence with
  implicit hydrogen unless told not to, so `[NH0:]` is load-bearing in every
  template here. Written the obvious way, the arc gives HNO where it meant NO.
- **Mass balance is now checked**, and this is the case that prompted it:
  the substitution invents two hydrogen atoms from a feedstock containing
  none, and is rejected. See "Validation" below.
- **`N=O` is nitroxyl, not nitric oxide**, silently. And NO2's textbook
  spellings (`O=[N]=O`, `[N](=O)=O`) are both rejected: it must be written
  charge-separated.
- **Resonance forms are distinct molecules.** Two valid depictions of NO2 give
  two canonical SMILES, so a route producing one will not match a target
  written as the other. Likewise O2: the ordinary `O=O` is the closed-shell
  singlet, not the triplet diradical that ground-state oxygen actually is.
- **The quench is the process.** NO is unstable at room temperature and
  survives only because the gas is cooled within milliseconds. Nothing
  represents kinetic trapping *in a template*, so the engine models the easy
  half of a process
  whose difficulty lay entirely in the other half -- and will equally happily
  apply the reverse edit.

## Ozone chemistry

`tests/test_ozone.py` covers the `ozone` family: the Chapman cycle, its
catalytic destruction by NOx, and ozonolysis.

    O + O2 -> O3        O3 -> O2 + O        O3 + O -> 2 O2
    NO + O3 -> NO2 + O2             NO2 + O -> NO + O2
    C=C + O3 -> 1,2,4-trioxolane -> 2 C=O   (Me2S workup)

Ozone is neutral and has no neutral SMILES: it is `O=[O+][O-]`, so every
template consuming it has to say what becomes of both charges. Forget, and the
result is a valence error or a cation from neutral reactants -- registered as
the `ozonolysis_charges_dropped` decoy. Atomic oxygen carries the trap from
Birkeland-Eyde: `[O]` written back without `[OH0:]` picks up two implicit
hydrogens and the product is water, which is the second new decoy. Both are
caught by the checks they name, and the same checks accept the sound versions.

What stays outside the templates:

- **The photon.** `O3 -> O2 + O` is written as a thermal step. The wavelength
  sits in `conditions` as free text, and nothing distinguishes the short
  wavelengths that give O(1D) from the longer ones that give O(3P).
- **The third body.** O + O2 sticks only because M carries off the excess
  energy. Without it the adduct redissociates; the template just forms O3.
- **The cycle is only in the reader's head.** Formation then photolysis
  returns the starting materials exactly -- the Chapman cycle converts nothing
  and absorbs ultraviolet, which is the point and is absent from the result.
  The NOx pair is worse: it returns its own reagent, so trace NO destroys
  ozone catalytically, and the engine applies two unrelated templates and
  counts no turnover.
- **The Criegee mechanism.** The molozonide, its retro-[3+2] and the
  recombination are collapsed into one cycloaddition, so the carbonyl oxide
  never appears. The ozonide is written because the third oxygen needs
  somewhere to be: cleave the alkene directly and that oxygen vanishes, which
  atom accounting reports as a warning only.
- **Benzene is spared for the wrong reason.** The SMARTS is aliphatic, so
  aromatic carbons do not match. Aromatic stabilization is the real reason and
  is nowhere in the template -- a Kekule-written ring would be attacked, which
  makes the outcome a property of the input string.

## Metallurgy

`tests/test_metallurgy.py` covers the `metallurgy` family, ore to metal:

    2 MS + 3 O2 -> 2 MO + 2 SO2          roasting (M = Zn, Pb)
    CaCO3 -> CaO + CO2                   calcination
    CaO + SiO2 -> CaSiO3                 slag
    CO2 + C -> 2 CO                      Boudouard
    Fe2O3 + 3 CO -> 2 Fe + 3 CO2         blast furnace
    MO + C -> M + CO                     carbothermic (M = Zn, Pb)
    MO + CO -> M + CO2                   (M = Zn, Pb)
    Cu2S + O2 -> 2 Cu + SO2              matte converting
    Fe2O3 + 2 Al -> Al2O3 + 2 Fe         thermite
    2 Al2O3 + 3 C -> 4 Al + 3 CO2        Hall-Heroult, net
    TiCl4 + 2 Mg -> Ti + 2 MgCl2         Kroll
    Cu2+ + Fe -> Cu + Fe2+               cementation
    2 [Au(CN)2]- + Zn -> 2 Au + [Zn(CN)4]2-    Merrill-Crowe
    Ni + 4 CO <-> Ni(CO)4                Mond, both directions

What stays outside the templates:

- **The solid.** A lattice has no SMILES. Fe2O3 is one covalent formula unit,
  `O=[Fe]O[Fe]=O`, and a metal is one atom. Alloys, phases, grain structure
  and heat treatment -- most of physical metallurgy -- are not expressible.
- **Whether a reductant is strong enough.** The templates cover the pairs
  written into them. `thermo.py` has data for iron and aluminium only: with
  carbon, Fe2O3 reduction turns favourable near 900 K and Al2O3 near 2300 K,
  which is why aluminium is made electrolytically. Both figures extrapolate
  298 K data and ignore melting, so they are indicative only.
- **Direction.** Cementation run backwards balances just as well, and Mond
  forms cool and decomposes hot. The engine reports each alike.
- **Hazards.** Thermite, cyanide and nickel carbonyl carry the same generic
  caveat as an esterification.

RDKit gives released lead and aluminium implicit hydrogens and leaves iron,
zinc and copper alone, so a template tested on zinc can still turn lead into
PbH2. That is the `lead_smelting_implicit_hydrogen` decoy.

## Petrochemistry

`tests/test_petrochemistry.py` covers the `petrochemistry` family, a refinery
from crude fractions to blendstock:

    C2H6 -> C2H4 + H2                    steam cracking
    C3H8 -> C3H6 + H2                    paraffin dehydrogenation
    C6H14 -> C3H6 + C3H8                 catalytic cracking (beta scission)
    C4H10 + H2 -> 2 C2H6                 hydrocracking
    C6H12 -> C6H6 + 3 H2                 naphthene dehydrogenation
    C7H16 -> C7H8 + 4 H2                 dehydrocyclization
    n-C4H10 -> i-C4H10                   isomerization
    i-C4H10 + i-C4H8 -> C8H18            alkylation
    2 C2H4 -> 1-C4H8                     olefin dimerization
    i-C4H8 + CH3OH <-> MTBE              etherification, both directions
    RSH + H2 -> RH + H2S                 hydrodesulfurization, the easy end
    C4H4S + 4 H2 -> C4H10 + H2S          thiophene HDS, the hard end
    2 H2S + SO2 -> 3 S + 2 H2O           Claus

What stays outside the templates:

- **The mixture.** A refinery feed is a carbon-number range; a SMARTS is one
  motif. Six of these are written out atom by atom and fire on that chain
  length only -- heptane dehydrocyclizes, hexane and octane do not match,
  though in practice they reform the same way. No cut, boiling range or
  product slate is expressible.
- **Selectivity.** The two cracking templates are the opposite failure: they
  fire at every internal position at once, so n-heptane gives three cuts and
  nothing ranks them. Alkylation writes one of the trimethylpentanes a real
  unit makes.
- **Conditions.** A reformer and an alkylation unit differ by 400 C; the
  templates do not. Equilibrium limits, the acid sites, coking and
  regeneration are absent, and no octane number is computed or claimed.
- **Hazards.** HF alkylation and H2S carry the same generic caveat as an
  esterification.

`[CH2:1][CH2:2][CH2:3]` matches a cycloalkane as readily as a chain, and
breaking one ring bond leaves a single molecule, so the two products written
duplicate its atoms -- cyclohexane comes back as 1-pentene plus butane. The
shipped templates carry `;!R`; the version without it is the
`catalytic_cracking_ring_blind` decoy.

## Rare earths

`tests/test_rare_earths.py` covers the `rare_earths` family, sixteen templates
over scandium, yttrium and the lanthanides except promethium:

    LnFCO3 -> LnOF + CO2                       bastnasite roasting
    Ln3+ + 3 OH- -> Ln(OH)3                    precipitation, monazite cracking
    4 Ce(OH)3 + O2 -> 4 CeO2 + 6 H2O           cerium taken out as +4
    2 Eu3+ + Zn -> 2 Eu2+ + Zn2+               europium taken out as +2
    Ln3+ + 3 HA -> LnA3 + 3 H+                 solvent extraction
    Ln2(C2O4)3 -> Ln2O3 + 3 CO + 3 CO2         oxalate calcination
    Ln2O3 + 6 HF -> 2 LnF3 + 3 H2O             fluorination
    2 LnF3 + 3 Ca -> 2 Ln + 3 CaF2             calciothermic
    Ln2O3 + 2 La -> 2 Ln + La2O3               lanthanothermic (Sm, Eu, Tm, Yb)
    2 Ln + 6 H2O -> 2 Ln(OH)3 + 3 H2           metal and water
    Ln3+ + EDTA(4-) -> [Ln(EDTA)]-             chelation
    Sm + ICH2CH2I -> SmI2 + C2H4               Kagan's reagent
    2 R2C=O + 2 SmI2 + 2 H2O -> diol + 2 SmI2(OH)    pinacol coupling
    Ce4+ + Fe2+ -> Ce3+ + Fe3+                 cerimetry
    hydroquinone + 2 Ce4+ -> quinone + 2 Ce3+ + 2 H+
    enone + BH4- + H2O -> allylic alcohol      Luche

What stays outside the templates:

- **Telling neighbours apart.** Separating adjacent lanthanides is the hard
  part of the industry. Extraction and EDTA fire on all sixteen elements alike:
  no distribution coefficient, stability constant or ionic radius is here.
- **Why an element is an exception.** Each template lists its elements.
  Calcium does not reduce SmF3 to the metal because samarium is not on the
  list, not because anything weighed Sm(II).
- **Cerium's part in the Luche reduction**, which is to steer the hydride to
  the carbonyl. It appears under `conditions` only.
- **f electrons.** Magnetism, colour and luminescence, which most rare earths
  are bought for, have no representation; nor do alloys such as Nd2Fe14B.
- **Hazards.** HF, and the thorium in monazite, are in `notes` at most.

## Hydrogen

`tests/test_hydrogen.py` covers the `hydrogen` family, fifteen templates for
hydrogen made without a reformer, carried, and spent:

    CH4 -> C + 2 H2                            methane pyrolysis
    2 Na + 2 H2O -> 2 NaOH + H2
    2 Al + 2 OH- + 6 H2O -> 2 [Al(OH)4]- + 3 H2
    Mg + H2 -> MgH2                            the store charged
    MgH2 -> Mg + H2                            and discharged
    CaH2 + 2 H2O -> Ca(OH)2 + 2 H2             half the gas is the water's
    BH4- + 2 H2O -> BO2- + 4 H2
    NH3BH3 -> NH2BH2 + H2                      protic H meets hydridic H
    toluene + 3 H2 -> methylcyclohexane        liquid organic carrier
    methylcyclohexane -> toluene + 3 H2
    CO2 + H2 -> HCOOH                          and back again
    HCOOH -> CO2 + H2
    2 H2 + O2 -> 2 H2O                         flame or fuel cell
    Fe2O3 + 3 H2 -> 2 Fe + 3 H2O               direct reduction
    CO2 + 4 H2 -> CH4 + 2 H2O                  Sabatier

The reforming routes are not repeated here: `fertilizer` has steam methane
reforming, `syngas` the gasification and partial oxidation routes,
`electrolysis` and `chlor_alkali` the two cells.

What the family is really about is hydrogen's own oxidation state, which
`oxidation.py` works out from the definition rather than from the rule that
hydrogen is +1. Bonded to a metal or to boron it is H(-1), bonded to oxygen
or nitrogen H(+1), and as H2 it is H(0). So a store discharges one of two
ways, and the bookkeeping tells them apart unprompted: `magnesium_hydride_release`
oxidizes its hydride and hands the electrons back to the magnesium, while the
two hydrolyses are a comproportionation, hydride meeting proton with no
outside oxidant, which is why half their gas comes from the water.

What stays outside the templates:

- **What a cycle costs.** Nothing carries an energy. Discharging
  methylcyclohexane takes about 205 kJ/mol and MgH2 about 75, paid out of the
  hydrogen released; a store that is not worth running reads like one that is.
- **Gravimetric capacity.** Ammonia borane holds the most hydrogen by mass of
  any carrier here and has the lowest `confidence` of the three cycles.
  `confidence` is a number a curator chose and tracks nothing physical.
- **Whether a store recharges.** Calcium hydride and borohydride are spent
  once their gas is out. Only the `reversible` flag marks the difference, and
  it is a curator's flag.
- **The real products.** Aminoborane oligomerizes rather than standing alone,
  metaborate is hydrated, and the aluminium's oxide skin is what otherwise
  stops the reaction. All three are `notes` at most.
- **Hazards.** Sodium ignites the hydrogen it makes; hydrogen-air mixtures
  are explosive over a wide range. Neither is represented.

## Supercritical CO2

Above 304.13 K and 73.8 bar CO2 is one phase whose density, and so whose
strength as a solvent, is set by the pressure. `chemtrans/supercritical.py` is
the fluid; the `supercritical_co2` family is what CO2 does as a reagent in it.

```python
from chemtrans import co2_saturation_pressure, co2_state

co2_state(313.15, 80).density         # 284 kg/m3
co2_state(313.15, 200).density        # 830 kg/m3
co2_state(313.15, 200).phase          # 'supercritical'
co2_state(313.15, 200).fugacity_bar   # 71.5: a third of the pressure
co2_saturation_pressure(298.15)       # 64.3 bar
```

Temperature is in K and pressure in bar, the names `Conditions` uses.

    CO2 + H2O <=> H2CO3                    water under CO2 turns acid
    CO2 + ROH <=> ROCO2H                   so does an alcohol cosolvent
    CO2 + R2NH <=> R2NCO2H                 carbamic acid
    CO2 + H2O2 -> HOCO3H                   the peracid from the solvent
    CO2 + epoxide -> cyclic carbonate
    CO2 + 2 ROH -> (RO)2CO + H2O           dimethyl carbonate
    CO2 + H2 + ROH -> HCO2R + H2O          methyl formate
    CO2 + H2 + R2NH -> HCONR2 + H2O        DMF
    CO2 + ArO- -> salicylate               Kolbe-Schmitt

CO2 to formic acid is in `hydrogen`, and the epoxidation that peroxycarbonic
acid goes on to do is the organic set's `epoxidation`.

- **The two halves do not talk.** No template knows the pressure. Each fires
  the same at 1 bar as at 200, and nothing says a reaction needs the fluid to
  be supercritical.
- **Pure CO2.** A cosolvent, a substrate or hydrogen moves the critical point,
  so a real mixture can be two phases where `co2_state` says one.
- **Peng-Robinson, not the reference equation.** Measured against Span-Wagner,
  the density is within about 10% away from the critical point and 16% beside
  it, where the result carries a warning; the fugacity coefficient is within
  about 5% up to 500 bar and 10% at 1000. On the saturation line below 304.13 K
  both phases exist and the liquid is reported, so within a fraction of a bar
  of that line the density can be the wrong phase's.
- **Refused, not extrapolated:** a solid, anything below 216.592 K, and
  anything above 700 K or 1000 bar.
- **Density is not solubility.** Nothing says what dissolves, and the
  polycarbonate that competes with the cyclic carbonate has no graph to write.

## Sugars

The `sugars` family is four edits at a free sugar's two reactive positions:

| | |
|---|---|
| `fischer_glycosidation` | sugar + ROH -> alkyl glycoside + water |
| `glycosylamine_formation` | sugar + RNH2 -> N-glycoside + water |
| `aldose_reduction_to_alditol` | open aldose + H2 -> alditol |
| `kiliani_cyanohydrin` | open aldose + HCN -> cyanohydrin, chain + 1 |

Carbohydrate chemistry was already in four other places and none of it is
repeated: the ring opens and a ring-to-ring glycoside hydrolyses in
`wood_pyrolysis`, the aldose-ketose shift is in the standard set, the Schiff
base and the Amadori product are `maillard`, the Calvin cycle is
`photosynthesis`, and an open-chain aldose oxidizing to the aldonic acid is
the standard set's `aldehyde_oxidation` -- which a test in
`tests/test_sugars.py` asserts rather than leaving to prose.

**No template here distinguishes an anomer.** `RunReactants` does not match on
stereochemistry, so none of these can ask for alpha or beta; each copies the
configuration its substrate was written with. Mutarotation is therefore
absent rather than approximated, and a test asserts the absence: a template
claiming to interconvert anomers would fire on either one and return the other
unchanged in every respect a graph can see.

The two ring templates match any cyclic lactol, not only a sugar -- the same
breadth `pyranose_ring_opening` declares -- and the two open-chain ones need
the open form, which in water is a fraction of a percent of the sugar and an
equilibrium nothing here represents.


## Steam

The `steam` family is eight reactions in which water above its boiling point
is the reagent rather than the solvent:

| | |
|---|---|
| `methanol_steam_reforming` | CH3OH + H2O -> CO2 + 3 H2 |
| `ethanol_steam_reforming` | C2H5OH + 3 H2O -> 2 CO2 + 6 H2 |
| `ethane_steam_reforming` | C2H6 + 2 H2O -> 2 CO + 5 H2 |
| `toluene_steam_dealkylation` | ArCH3 + H2O -> ArH + CO + 2 H2 |
| `iron_steam_oxidation` | Fe + H2O <-> FeO + H2, the steam-iron process |
| `zinc_steam_oxidation` | Zn + H2O -> ZnO + H2 |
| `magnesium_steam_oxidation` | Mg + H2O -> MgO + H2 |
| `calcium_carbide_hydrolysis` | CaC2 + 2 H2O -> acetylene + Ca(OH)2 |

Most of the industrial steam chemistry was already in six other places and
none of it is repeated: methane reforming is `fertilizer`, coke to water gas
and dry reforming are `syngas`, the water-gas shift in both directions is
`syngas` and `fischer_tropsch`, thermal cracking -- where steam is a diluent
and not a reagent -- is `petrochemistry`, slaking quicklime is
`solvay_process`, and calcium in liquid water is `elements`. Tests in
`tests/test_steam.py` assert those still work and are not in this family,
rather than leaving it to prose.

**No template here carries its conditions**, and for this family that is the
whole distinction it is named for. Each of these needs between 300 and
1100 C and most need a catalyst; the SMARTS says none of it. Zinc reduces
steam and not cold water, and `O` is the same graph either way, so a match
here is the stoichiometry and nothing more. A test asserts that the
templates cannot tell the phases apart.

The reformers differ in where the carbon stops -- the oxygenates reach CO2,
the alkane stops at CO, and the shift that follows is a separate template,
so a library holding both reports the same hydrogen twice. The hydrogen
counts are the balanced ones and a test pins all three.

`iron_steam_oxidation` is the one reverse in the family, because the
steam-iron process is a hydrogen store whose two halves run in the same
vessel. Its reverse is arity 2: it consumes the oxide and the hydrogen, so
the step it would record balances, and the search therefore cannot reach it
from a bare oxide, because the hydrogen is not on the frontier. Writing it
arity 1 would make it fire and would record two hydrogens out of nowhere.
The test asserts the round trip and the empty search, with an arity-1
reverse as the control.

## Precious metals

`tests/test_precious_metals.py` covers the `precious_metals` family, eighteen
net ionic templates for gold, silver, platinum and palladium:

    2 M + 4 CN- + O2 + 2 H2O -> 2 [M(CN)2]- + H2O2 + 2 OH-   cyanide leach (M = Au, Ag)
    2 M + 4 CN- + H2O2 -> 2 [M(CN)2]- + 2 OH-                its second stage
    Ag2S + 4 CN- -> 2 [Ag(CN)2]- + S2-                       argentite
    2 [Ag(CN)2]- + Zn -> 2 Ag + [Zn(CN)4]2-                  Merrill-Crowe
    CN- + H2O2 -> OCN- + H2O                                 tailings treatment
    AgCl + 2 S2O3(2-) -> [Ag(S2O3)2]3- + Cl-                 thiosulfate leach
    Au + NO3- + 4 H+ + 4 Cl- -> [AuCl4]- + NO + 2 H2O        aqua regia
    2 Au + 3 Cl2 + 2 Cl- -> 2 [AuCl4]-                       chlorination
    Pt + 2 Cl2 + 2 Cl- -> [PtCl6]2-
    Pd + Cl2 + 2 Cl- -> [PdCl4]2-
    [AuCl4]- + 3 Fe2+ -> Au + 4 Cl- + 3 Fe3+                 gold drop
    [PtCl6]2- + 2 Zn -> Pt + 6 Cl- + 2 Zn2+                  cementation
    [PdCl4]2- + Zn -> Pd + 4 Cl- + Zn2+
    2 Ag+ + Cu -> 2 Ag + Cu2+
    [PdCl4]2- + 2 NH3 -> [PdCl2(NH3)2] + 2 Cl-               Pd/Pt separation
    Ag + NO3- + 2 H+ -> Ag+ + NO2 + H2O                      parting
    2 AgCl + Zn -> 2 Ag + 2 Cl- + Zn2+
    2 Ag + Cl2 -> 2 AgCl                                     Miller process

The two leach stages sum to the Elsner equation, 4 Au + 8 CN- + O2 + 2 H2O ->
4 [Au(CN)2]- + 4 OH-. Gold's own Merrill-Crowe step is in `metallurgy`.

What stays outside the templates:

- **Selectivity.** Refining is mostly the art of dissolving one metal and not
  its neighbour. Here that is which element symbol the SMARTS names; no
  potential is computed, and nothing warns that zinc drops every noble metal.
- **The ore.** Grade, gangue, refractory sulfides, preg-robbing carbon and
  cyanide lost to copper are absent, as are alloys: electrum is two atoms.
- **Separations that are not reactions.** Carbon adsorption, amalgamation,
  solvent extraction and electrorefining are not written.
- **Hazards.** Cyanide, HCN, chlorine, nitrosyl chloride and NOx are named in
  the notes and nowhere computed. No template is a procedure.

## Helium

`tests/test_helium.py` covers the `helium` family, eleven gas-phase ion reactions:

    He + H+ -> HeH+                     radiative association
    He + H2+ -> HeH+ + H                proton exchange, and its reverse
    HeH+ + H -> He + H2+
    HeH+ + H2 -> He + H3+               HeH+ as an acid
    HeH+ + H2O, NH3, CO2 -> He + H3O+, NH4+, HCO2+
    He+ + N2 -> He + N2+                charge transfer
    He+ + N2 -> He + N+ + N             dissociative charge transfer
    He+ + CO -> He + C+ + O
    3He+ + 4He <-> 3He + 4He+           between the isotopes

Every template takes 3He as well as 4He and keeps the label: `[3HeH+]` and
water give `[3He]`.

What stays outside the templates:

- **Neutral helium compounds.** None is written. Na2He exists above 113 GPa,
  but its helium bonds to nothing; He@C60 is a trapped atom, not a bond.
- **He2+.** It is real, and RDKit refuses it: neutral helium is allowed no bond.
  A template that makes it matches and returns nothing.
- **Electrons, photons and nuclei.** Ionizing helium, recombination of HeH+ and
  the tritium decay that makes HeH+ in the laboratory cannot be written.
- **Isotope balance.** The validators count elements, so a template that turned
  3He into 4He would pass. A test pins this.
- **Rates and energy.** He + H2+ is uphill from the ground state and its
  reverse is not; the validation report is the same for both.
- **Oxidation states.** Helium has no Pauling electronegativity, so
  `analyze_redox` raises `ElectronegativityUnknown` on every reaction here.

## The dilution refrigerator

`chemtrans/dilution.py` covers what 3He is mostly wanted for below 1 K. It is
not a reaction and has no template. Below about 0.87 K a 3He/4He mixture
separates, and moving 3He from the concentrated phase into the dilute one
absorbs heat:

    Q = n3 (95 T_mc^2 - 11 T_in^2)

```python
from chemtrans import (dilution_base_temperature, dilution_cooling_power,
                       he3_phase_split)

dilution_cooling_power(1e-3, 0.010).cooling_power          # 8.4e-6 W
dilution_base_temperature(1e-3, 0.0, 0.030).mixing_temperature   # 0.0102 K
he3_phase_split(0.25).dilute                               # 0.803 mol
```

Flow is in mol/s and temperature in K. `T_in` is the 3He leaving the last heat
exchanger; left out, it equals the mixing chamber's, the ideal case.

- **An upper bound, not a design.** The still, the exchangers, Kapitza
  resistance, viscous heating and circulated 4He are absent.
- **Low-temperature limits.** The T^2 law is flagged above 0.04 K and refused at
  0.867 K, where the phases merge. `he3_phase_split` is the T -> 0 limit; the
  solubility's rise with temperature is not included.

## Biological nitrogen fixation

`tests/test_nitrogenase.py` covers nitrogenase, the same net transformation as
Haber-Bosch at ambient temperature and pressure:

    N2 + 8 H+ + 8 e- + 16 ATP  ->  2 NH3 + H2 + 16 ADP + 16 Pi

Three things sit outside what a reaction SMARTS can hold:

- **Eight electrons, not six.** Reducing N2 to two ammonia needs six; the
  enzyme uses eight and the surplus pair leaves as H2. That H2 is obligatory,
  a mechanistic requirement rather than an inefficiency, so a model that omits
  it has quietly become Haber-Bosch. The template uses four H2 where Haber
  uses three.
- **Electrons cannot be written** (see the electrolysis section). What is new
  here is the payoff: write the real stoichiometry, leave the electrons out,
  and the charge check rejects it with an error whose magnitude is exactly the
  eight missing electrons. The atoms balance perfectly, so atom accounting
  alone would have passed it -- which is why both checks exist.
- **ATP coupling.** ATP, ADP and phosphate are all representable, and ATP
  hydrolysis is a writable reaction that balances. But nothing ties it to the
  nitrogen reduction: the engine has no notion of one reaction driving
  another, and "16 ATP per N2" survives only as unchecked free text. The
  hydrolysis template also matches both phosphoanhydride bonds, offering
  AMP + pyrophosphate alongside ADP + Pi, with no way to say which the enzyme
  does.

The FeMo cofactor is a Fe7MoS9C cluster with homocitrate. Writing something
that merely looks like one sanitizes without complaint, since the engine
checks valence, not chemical sense.

## Enzyme-catalysed reactions

`tests/test_enzyme_reactions.py` covers four reactions, one per EC class the
engine can express: fumarase (hydration of fumarate), a protease (peptide bond
hydrolysis), pyruvate decarboxylase, and glucose isomerase as a representation
case. Decarboxylation consumes a proton, without which the hydrogen count does
not balance.

Enzymes press harder on the engine than the earlier reactions did, because
selectivity is what makes an enzyme an enzyme, and a reaction SMARTS is
selective only in so far as its author wrote the constraints in:

- the enzyme itself cannot appear, being a catalyst, and survives only as free
  text in `conditions`, which nothing checks. A cofactor *can* be written,
  being stoichiometric, and carries its charge correctly;
- substrate stereochemistry survives parsing, and a stereo-aware substructure
  query does tell fumarate from maleate;
- **`RunReactants` itself does not**, so at the RDKit level a template written
  for the E isomer fires on the Z isomer too. `execute_reaction` therefore
  filters: where a reactant template specifies stereochemistry, each reactant
  is checked against it with `useChirality=True` first and refused if it
  cannot match that way. Fumarase can express its substrate specificity --
  fumarate is hydrated, maleate is turned away. See "Stereochemistry
  matching" below for the filter's two honest limits;
- product stereochemistry is honoured, and now earned: a template can no
  longer hand back enantiopure L-malate from a substrate the enzyme rejects,
  because the reactant side discriminates first;
- nothing represents Km, kcat, pH optimum or temperature.

One observability gap surfaced while writing these and has since been fixed;
see "Diagnosing a template" below.

## Multi-molecule disconnections

A reverse template of arity 1 is handed the molecule being expanded. Above
that it needs several molecules at once, because reversing a reaction that
produced two things consumes both: reversing the Haber equilibrium consumes two
ammonia molecules. `synthesize` assembles reactant tuples from the frontier up
to the template's arity, so those disconnections are reachable.

The semantics, each pinned in `tests/test_retrosynthesis_arity.py`:

- every tuple contains the molecule being expanded, so a step always does
  something about it;
- repetition is allowed, which makes a two-equivalent disconnection reachable
  from a frontier holding a single copy;
- in that case only one frontier entry is consumed. The step that makes one
  equivalent makes both, so the surplus is left implicit -- the search plans
  connectivity, not stoichiometry;
- orderings are tried, because a reaction SMARTS matches its reactant templates
  positionally;
- arity above `ChemTransEngine.MAX_REVERSE_ARITY` (3) is skipped. Candidate
  tuples grow as `pool ** arity`, so this is a brake on the search rather than
  a claim about chemistry.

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

The model covers multi-molecule reverse rules too, including the arity cap.
Its rule set was checked for reachability: the two-equivalent and
two-distinct-molecule rules both fire, and the over-wide rule provably never
does. Checking takes around 40 seconds.

`MCRetrosynthesis.tla` is the finite instance CI checks. Its rule set is chosen
to exercise the awkward cases (a two-fragment disconnection, a cycle, a
duplicate precursor, a self-edge, a dead end), not to be chemically meaningful.

```bash
curl -fsSLO https://github.com/tlaplus/tlaplus/releases/download/v1.7.4/tla2tools.jar
cd specs && java -XX:+UseParallelGC -cp ../tla2tools.jar tlc2.TLC \
    -workers auto -cleanup MCRetrosynthesis
```

One more property, `RoutesFound`, is a completeness check: named step
sequences that the instance's rules put within the depth bound and the node
budget must be recorded in *every* behaviour. Safety alone is a weak oracle
here -- a search that records nothing at all satisfies every invariant above.

### Decoys

Each decoy cfg sets one switch in `Retrosynthesis.tla` that injects a
plausible defect, and TLC must report the named property violated. CI fails on
a decoy TLC accepts just as it fails on a model TLC rejects.

| cfg | defect | violates |
|---|---|---|
| `MCRetrosynthesis_setkey_decoy` | `visited` keyed by the set of frontier SMILES, not the sorted list | `RoutesFound` |
| `MCRetrosynthesis_depthfirst_decoy` | depth bound tested before the completeness test | `RoutesFound` |
| `MCRetrosynthesis_firstonly_decoy` | completeness judged on the head of the frontier | `RouteComplete` |
| `MCRetrosynthesis_flatdepth_decoy` | successors keep their parent's depth | `RouteDepthSound` |

`MCRetrosynthesis_depthlesskey.cfg` is **not** a decoy though it was written as
one: dropping the depth from the visited key breaks nothing, because the queue
is FIFO and a frontier is therefore always first seen at the smallest depth
that reaches it. It ships as a model cfg that must pass, and will start
failing if the queue discipline ever changes.

Two gaps are recorded at the end of `Retrosynthesis.tla` rather than papered
over: the no-op guard has no decoy (removing it makes the state space exceed
what TLC gets through on this instance, so its necessity is unknown, not
established), and neither does the arity cap (raising it only adds routes).
`python tools/spec_coverage.py` prints which modules are modelled at all --
one of eleven, with the unmodelled gaps named.

The model is a statement about the search loop, not about the chemistry. It
cannot tell you that a route is chemically sound; it tells you the loop does
not lose a fragment, exceed its budgets, or fail to terminate.
