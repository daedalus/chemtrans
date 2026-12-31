"""Steam: water above its boiling point as a reagent.

    reforming     CH3OH + H2O      -> CO2 + 3 H2
                  C2H5OH + 3 H2O   -> 2 CO2 + 6 H2
                  C2H6 + 2 H2O     -> 2 CO + 5 H2
    dealkylation  ArCH3 + H2O      -> ArH + CO + 2 H2
    metal + steam Fe/Zn/Mg + H2O   -> the oxide + H2
    carbide       CaC2 + 2 H2O     -> acetylene + slaked lime

Eight edits, and six places the library already had steam chemistry that
these do not repeat: methane reforming (`fertilizer`), coke to water gas and
dry reforming (`syngas`), the shift in both directions (`syngas`,
`fischer_tropsch`), thermal cracking, where steam is a diluent and not a
reagent (`petrochemistry`), slaking quicklime (`solvay_process`) and calcium
in liquid water (`elements`). Tests below assert the overlap is absent rather
than asserting it in prose.

**No conditions.** Each of these needs between 300 and 1100 C and most need a
catalyst; the SMARTS carries neither, so a match is the stoichiometry alone.
What separates this family from ordinary hydrolysis is exactly the condition
that is not represented: zinc reduces steam and not cold water, and the
template cannot tell the two apart. A test asserts that it cannot.

Products were confirmed against RDKit, and the hydrogen counts against the
balanced equation: three H2 per methanol, six per ethanol, five per ethane.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import execute_reaction, parse_molecule
from chemtrans.discovery import explore

WATER, HYDROGEN = "O", "[H][H]"
METHANOL, ETHANOL, ETHANE, TOLUENE = "CO", "CCO", "CC", "Cc1ccccc1"
CARBON_MONOXIDE, CARBON_DIOXIDE = "[C-]#[O+]", "O=C=O"
ACETYLIDE, CALCIUM = "[C-]#[C-]", "[Ca+2]"

#: (template, reactants, products)
CASES = [
    ("methanol_steam_reforming", [METHANOL, WATER],
     [CARBON_DIOXIDE, HYDROGEN, HYDROGEN, HYDROGEN]),
    ("ethanol_steam_reforming", [ETHANOL, WATER, WATER, WATER],
     [CARBON_DIOXIDE, CARBON_DIOXIDE] + [HYDROGEN] * 6),
    ("ethane_steam_reforming", [ETHANE, WATER, WATER],
     [CARBON_MONOXIDE, CARBON_MONOXIDE] + [HYDROGEN] * 5),
    ("toluene_steam_dealkylation", [TOLUENE, WATER],
     ["c1ccccc1", CARBON_MONOXIDE, HYDROGEN, HYDROGEN]),
    ("iron_steam_oxidation", ["[Fe]", WATER], ["[O]=[Fe]", HYDROGEN]),
    ("zinc_steam_oxidation", ["[Zn]", WATER], ["[O]=[Zn]", HYDROGEN]),
    ("magnesium_steam_oxidation", ["[Mg]", WATER], ["[O]=[Mg]", HYDROGEN]),
    ("calcium_carbide_hydrolysis", [ACETYLIDE, CALCIUM, WATER, WATER],
     ["C#C", "[OH][Ca][OH]"]),
]


def canonical(smiles):
    return sorted(parse_molecule(s).canonical_smiles for s in smiles)


def predict(name, reactants):
    return ChemTransEngine([library.template(name)]).predict(reactants, top_k=20)


# ==========================================================================
# Every template
# ==========================================================================

@pytest.mark.parametrize("name,reactants,products", CASES,
                         ids=[c[0] for c in CASES])
def test_every_template_gives_its_products_and_balances(name, reactants,
                                                        products):
    """One outcome, every atom and charge kept."""
    out = predict(name, reactants)
    assert [sorted(m.canonical_smiles for m in p.products) for p in out] == \
        [canonical(products)]
    assert out[0].validation.valid
    assert out[0].validation.atom_delta == {}


def test_no_template_is_left_out_of_the_cases():
    assert {t.name for t in library.group("steam")} == {c[0] for c in CASES}


def test_the_hydrogen_count_is_the_balanced_one():
    """Three H2 per methanol, six per ethanol, five per ethane: the number
    is the reaction's, not a guess, and a template that dropped one would
    still balance on carbon and oxygen."""
    counts = {}
    for name, reactants, _ in CASES[:3]:
        products = predict(name, reactants)[0].products
        counts[name] = sum(1 for m in products
                           if m.canonical_smiles == "[H][H]")
    assert counts == {"methanol_steam_reforming": 3,
                      "ethanol_steam_reforming": 6,
                      "ethane_steam_reforming": 5}


def test_the_reformers_differ_in_where_the_carbon_stops():
    """The oxygenates go to CO2 and the alkane stops at CO, which is the
    difference between reforming an alcohol and reforming an alkane and is
    not a detail of how the SMARTS was written."""
    methanol = predict("methanol_steam_reforming", [METHANOL, WATER])
    ethane = predict("ethane_steam_reforming", [ETHANE, WATER, WATER])
    assert any(m.canonical_smiles == CARBON_DIOXIDE
               for m in methanol[0].products)
    assert not any(m.canonical_smiles == CARBON_MONOXIDE
                   for m in methanol[0].products)
    assert all(m.canonical_smiles in (CARBON_MONOXIDE, "[H][H]")
               for m in ethane[0].products)


# ==========================================================================
# What each template refuses
# ==========================================================================

@pytest.mark.parametrize("name,accepted,refused", [
    # Methanol alone: a longer alcohol is a different stoichiometry, which
    # is why ethanol has its own template.
    ("methanol_steam_reforming", [METHANOL, WATER], [ETHANOL, WATER]),
    ("methanol_steam_reforming", [METHANOL, WATER], ["CCCO", WATER]),
    # And ethanol's does not match methanol, for the same reason.
    ("ethanol_steam_reforming", [ETHANOL, WATER, WATER, WATER],
     [METHANOL, WATER, WATER, WATER]),
    # Ethane, not methane: `steam_methane_reforming` owns CH4 and gives
    # three H2, not five.
    ("ethane_steam_reforming", [ETHANE, WATER, WATER], ["C", WATER, WATER]),
    # The dealkylation wants a methyl on the ring, not a longer chain and
    # not a methyl on an sp3 carbon.
    ("toluene_steam_dealkylation", [TOLUENE, WATER], ["CCc1ccccc1", WATER]),
    ("toluene_steam_dealkylation", [TOLUENE, WATER], ["CCC", WATER]),
    # The metals are bare atoms: an ion is already oxidized.
    ("iron_steam_oxidation", ["[Fe]", WATER], ["[Fe+2]", WATER]),
    ("zinc_steam_oxidation", ["[Zn]", WATER], ["[Zn+2]", WATER]),
    # The carbide, not an alkyne: acetylene itself is not hydrolysed.
    ("calcium_carbide_hydrolysis", [ACETYLIDE, CALCIUM, WATER, WATER],
     ["C#C", CALCIUM, WATER, WATER]),
], ids=lambda x: x if isinstance(x, str) else "+".join(x))
def test_a_near_miss_substrate_is_refused(name, accepted, refused):
    """Control first. These are restrictions a curator wrote, not
    selectivity the engine derived."""
    assert predict(name, accepted)
    assert predict(name, refused) == []


def test_any_aromatic_methyl_is_dealkylated_not_only_toluene():
    """Declared breadth. A xylene matches twice and a methyl on a
    heteroarene matches as readily as one on benzene; which methyl goes
    first is not represented."""
    xylene = predict("toluene_steam_dealkylation", ["Cc1ccccc1C", WATER])
    assert xylene
    assert any(m.canonical_smiles == "Cc1ccccc1" for m in xylene[0].products)
    assert predict("toluene_steam_dealkylation", ["Cc1ccncc1", WATER])


def test_steam_and_cold_water_are_the_same_graph():
    """The family's own limit, asserted rather than described. Zinc reduces
    steam and not cold water; the template matches `O` either way, because
    nothing in a SMILES says which phase it is. Every claim about these
    templates has to be read with that in mind."""
    assert predict("zinc_steam_oxidation", ["[Zn]", WATER])
    # The same input is what `calcium_water_hydrogen` takes for liquid
    # water, and that template is not in this family.
    assert library.template("calcium_water_hydrogen") not in \
        library.group("steam")


# ==========================================================================
# What the family does not repeat
# ==========================================================================

def test_methane_reforming_is_the_fertilizer_familys_and_still_works():
    """Asserted, not assumed: the alkane template here must not have taken
    methane's reaction over."""
    methane = predict("steam_methane_reforming", ["C", WATER])
    assert methane
    assert sum(1 for m in methane[0].products
               if m.canonical_smiles == "[H][H]") == 3
    assert library.template("steam_methane_reforming") not in \
        library.group("steam")


def test_the_shift_is_still_the_syngas_familys():
    """`water_gas_shift` turns the CO these reformers make into CO2, and a
    library holding both reports the same hydrogen twice -- which is what
    the methanol template's notes say."""
    shift = predict("water_gas_shift", [CARBON_MONOXIDE, WATER])
    assert shift
    assert library.template("water_gas_shift") not in library.group("steam")


def test_the_family_stays_out_of_the_default_engine():
    """The default engine is the organic set. None of this is in it."""
    default = {t.name for t in library.standard_templates()}
    assert default.isdisjoint({t.name for t in library.group("steam")})


# ==========================================================================
# Backwards
# ==========================================================================

def test_only_the_steam_iron_process_runs_backwards():
    """One reverse in the family, and it is the one that is a hydrogen
    store: FeO + H2 -> Fe + H2O is the regeneration half, run in the same
    vessel. Zinc and magnesium oxide are not reduced back by hydrogen and
    carry no reverse."""
    reversible = {t.name for t in library.group("steam") if t.reversible}
    assert reversible == {"iron_steam_oxidation"}
    assert not any(t.disconnection_smarts for t in library.group("steam"))


def test_the_steam_iron_reverse_gives_back_the_iron_and_the_water():
    """The round trip, as `tests/test_reversibility.py` runs it for every
    reverse: forward to the oxide, back to the metal."""
    template = library.template("iron_steam_oxidation")
    products = predict("iron_steam_oxidation", ["[Fe]", WATER])[0].products
    back = execute_reaction(template.reverse_smarts, list(products))
    assert [sorted(m.canonical_smiles for m in s) for s in back] == \
        [canonical(["[Fe]", WATER])]


def test_the_steam_iron_reverse_is_a_claim_the_search_cannot_use_yet():
    """The reverse is arity 2 -- it consumes the oxide and the hydrogen,
    which is what makes the step it would record balance -- and
    `_reverse_reactant_sets` draws its second molecule from the frontier.
    Starting from the bare oxide there is no hydrogen there, so no route is
    found. That is the standing gap in FINDINGS.md, not a broken rule: the
    round trip above passes.

    Writing it arity 1 instead would make it fire and would record a step
    with two hydrogens out of nowhere, which is the defect
    `test_the_two_reverses_whose_recorded_step_does_not_balance` pins for
    `ketone_reduction`. It was not written that way on purpose."""
    engine = ChemTransEngine([library.template("iron_steam_oxidation")])
    assert engine.synthesize(["[Fe]", "O"], "[O]=[Fe]", max_steps=1) == []
    assert engine.synthesize(["[O]=[Fe]", HYDROGEN], "[Fe]", max_steps=1) == []


def test_an_arity_one_reverse_does_drive_the_search():
    """The control for the test above: the search is working, and it is the
    arity that decides. `fischer_glycosidation`'s reverse consumes the
    glycoside alone and reaches its target in one step."""
    engine = ChemTransEngine([library.template("fischer_glycosidation")])
    routes = engine.synthesize(
        ["OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O", METHANOL],
        "CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", max_steps=1)
    assert routes
    assert routes[0].steps[0].rule == "reverse"


# ==========================================================================
# Through the shelf
# ==========================================================================

def test_the_steam_shelf_reaches_every_template_in_the_family():
    """The shelf exists to exercise the family: all eight fire on it, and
    the carbide is on the shelf for the eighth."""
    engine = ChemTransEngine(library.group("steam"))
    found = explore(engine, list(library.shelf("steam").substrates),
                    max_reactants=2)
    assert {d.template_name for d in found} == \
        {t.name for t in library.group("steam")}
