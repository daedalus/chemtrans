"""Sugars: the anomeric centre, and the open-chain carbonyl.

    glycoside    sugar + ROH   -> alkyl glycoside + water
    N-glycoside  sugar + RNH2  -> glycosylamine + water
    alditol      open aldose + H2  -> alditol
    chain + 1    open aldose + HCN -> cyanohydrin

Four edits, and four places the library already had carbohydrate chemistry
that these do not repeat: the ring opens and a ring-to-ring glycoside
hydrolyses in `wood_pyrolysis`, the aldose-ketose shift is the organic set's,
the Schiff base and the Amadori product are `maillard`, and the open-chain
aldose oxidizing to the aldonic acid is the organic set's
`aldehyde_oxidation`. A test below asserts that last one rather than
asserting it in prose.

**No anomers.** `RunReactants` ignores stereochemistry, so none of these can
ask for alpha or beta; each copies the configuration it was handed. The tests
assert exactly that, because the alternative -- a mutarotation template -- is
not absent by oversight.

Products were confirmed against RDKit and, where there is one, against the
sugar's accepted structure written independently: glucitol here is the same
molecule as sorbitol written from scratch.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import execute_reaction, parse_molecule
from chemtrans.discovery import explore

#: beta-D-glucopyranose, and the open chain it equilibrates with.
GLUCOPYRANOSE = "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O"
GLUCOSE_OPEN = "OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O"
HYDROGEN, HCN, WATER = "[H][H]", "C#N", "O"
METHANOL, METHYLAMINE = "CO", "CN"

METHYL_GLUCOSIDE = "CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O"
N_METHYL_GLUCOSYLAMINE = "CN[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O"
GLUCITOL = "OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)CO"
GLUCO_HEPTONONITRILE = "N#CC(O)[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO"

#: (template, reactants, products)
CASES = [
    ("fischer_glycosidation", [GLUCOPYRANOSE, METHANOL],
     [METHYL_GLUCOSIDE, WATER]),
    ("glycosylamine_formation", [GLUCOPYRANOSE, METHYLAMINE],
     [N_METHYL_GLUCOSYLAMINE, WATER]),
    ("aldose_reduction_to_alditol", [GLUCOSE_OPEN, HYDROGEN], [GLUCITOL]),
    ("kiliani_cyanohydrin", [GLUCOSE_OPEN, HCN], [GLUCO_HEPTONONITRILE]),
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
    assert any("hypothesis" in w for w in out[0].warnings)


def test_no_template_is_left_out_of_the_cases():
    assert [c[0] for c in CASES] == [t.name for t in library.group("sugars")]


def test_the_alditol_is_the_molecule_sorbitol_is():
    """The reduction's product, against D-glucitol written from its accepted
    structure rather than from the template's output."""
    sorbitol = parse_molecule("OC[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO")
    out = predict("aldose_reduction_to_alditol", [GLUCOSE_OPEN, HYDROGEN])
    assert out[0].products[0].canonical_smiles == sorbitol.canonical_smiles
    assert out[0].products[0].formula == "C6H14O6"


def test_the_chain_grew_by_one_carbon():
    """Kiliani-Fischer is a chain extension; the formula is how that shows."""
    assert parse_molecule(GLUCOSE_OPEN).formula == "C6H12O6"
    out = predict("kiliani_cyanohydrin", [GLUCOSE_OPEN, HCN])
    assert out[0].products[0].formula == "C7H13NO6"


# ==========================================================================
# Where the SMARTS draws its line
# ==========================================================================

@pytest.mark.parametrize("name,accepted,refused", [
    # The anomeric carbon has to be in a ring: an acyclic hemiacetal is a
    # different reaction and, in a sugar, a species that barely exists.
    ("fischer_glycosidation", [GLUCOPYRANOSE, METHANOL], ["CC(O)OC", METHANOL]),
    # An acid is not an alcohol here: that product is a mixed ester.
    ("fischer_glycosidation", [GLUCOPYRANOSE, METHANOL],
     [GLUCOPYRANOSE, "CC(=O)O"]),
    # Primary amines only; a secondary amine would give an N,N-glycoside.
    ("glycosylamine_formation", [GLUCOPYRANOSE, METHYLAMINE],
     [GLUCOPYRANOSE, "CNC"]),
    # An amide nitrogen is not nucleophilic, the exclusion `n_methylation`
    # and `carbamic_acid_formation` both carry.
    ("glycosylamine_formation", [GLUCOPYRANOSE, METHYLAMINE],
     [GLUCOPYRANOSE, "CC(=O)N"]),
    # The reduction and the cyanohydrin want an aldose: a ketone has no
    # aldehyde hydrogen, and a plain aldehyde has no alpha hydroxyl.
    ("aldose_reduction_to_alditol", [GLUCOSE_OPEN, HYDROGEN],
     ["CC(C)=O", HYDROGEN]),
    ("aldose_reduction_to_alditol", [GLUCOSE_OPEN, HYDROGEN],
     ["CCC=O", HYDROGEN]),
    ("kiliani_cyanohydrin", [GLUCOSE_OPEN, HCN], ["CCC=O", HCN]),
    # HCN, not cyanide: the anion route would leave a charge on the product.
    ("kiliani_cyanohydrin", [GLUCOSE_OPEN, HCN], [GLUCOSE_OPEN, "[C-]#N"]),
], ids=lambda x: x if isinstance(x, str) else "+".join(x))
def test_a_near_miss_substrate_is_refused(name, accepted, refused):
    """Control first. These are restrictions a curator wrote, not
    selectivity the engine derived."""
    assert predict(name, accepted)
    assert predict(name, refused) == []


def test_any_cyclic_lactol_glycosidates_not_only_a_sugar():
    """A limitation stated rather than hidden: the anomeric pattern is a ring
    CH between a ring oxygen and a free hydroxyl, which tetrahydropyran-2-ol
    satisfies. The template's notes say so, and `pyranose_ring_opening`
    declares the same breadth."""
    out = predict("fischer_glycosidation", ["OC1CCCCO1", METHANOL])
    assert [m.canonical_smiles for m in out[0].products] == ["COC1CCCCO1", "O"]


def test_glycolaldehyde_is_below_the_reductions_floor():
    """`[CH1]` on the alpha carbon means the substrate is an aldose from
    glyceraldehyde up. Glycolaldehyde's CH2 does not match, which is a limit
    of the pattern and not a claim that it resists reduction."""
    assert predict("aldose_reduction_to_alditol", ["OCC=O", HYDROGEN]) == []
    assert predict("aldose_reduction_to_alditol",
                   ["OC[C@@H](O)C=O", HYDROGEN])


# ==========================================================================
# What the family does not do
# ==========================================================================

def test_no_template_here_distinguishes_an_anomer():
    """The reason mutarotation is absent. Each template copies the
    configuration it was given: run on the alpha anomer, the glycosidation
    returns the alpha glycoside, and nothing in the result marks the
    difference as chemistry rather than bookkeeping."""
    alpha = "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"
    beta = GLUCOPYRANOSE

    from_alpha = predict("fischer_glycosidation", [alpha, METHANOL])
    from_beta = predict("fischer_glycosidation", [beta, METHANOL])

    assert from_alpha and from_beta
    assert from_alpha[0].products[0].canonical_smiles != \
        from_beta[0].products[0].canonical_smiles
    assert "fischer_glycosidation" not in {
        t.name for t in library.all_templates()
        if "mutarotation" in t.name
    }
    assert not [t for t in library.all_templates()
                if "mutarotation" in t.name], "absent on purpose"


def test_the_aldonic_acid_is_the_organic_sets_job_and_still_works():
    """The oxidation this family deliberately does not write. If
    `aldehyde_oxidation` ever stopped covering an open-chain aldose, the gap
    would be real and this test is where it shows."""
    out = predict("aldehyde_oxidation", [GLUCOSE_OPEN, WATER])
    assert out
    gluconic = "OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C(=O)O"
    assert out[0].products[0].canonical_smiles == \
        parse_molecule(gluconic).canonical_smiles


def test_the_family_stays_out_of_the_default_engine():
    """`default_engine()` is the general-purpose set; sugar templates are
    asked for by name."""
    assert {t.name for t in library.group("sugars")} & \
        {t.name for t in library.default_engine().templates} == set()


# ==========================================================================
# Backwards
# ==========================================================================

def test_the_glycoside_reverse_gives_back_the_sugar_and_the_alcohol():
    """The round trip that checks a reverse: forward on the sugar and
    methanol, back from the glycoside, require both reactants returned."""
    template = library.template("fischer_glycosidation")
    glycoside = predict("fischer_glycosidation",
                        [GLUCOPYRANOSE, METHANOL])[0].products[0]
    want = sorted(parse_molecule(s).canonical_smiles
                  for s in (GLUCOPYRANOSE, METHANOL))

    back = [sorted(m.canonical_smiles for m in s)
            for s in execute_reaction(template.reverse_smarts, [glycoside],
                                      max_products=50)]

    assert want in back


def test_methyl_glucoside_is_reachable_backwards():
    """FINDINGS recorded `find_gaps` calling it reachable forwards and
    `synthesize` returning no route. The reverse closes that."""
    engine = ChemTransEngine([library.template("fischer_glycosidation")])
    routes = engine.synthesize(starting_materials=[GLUCOPYRANOSE, METHANOL],
                               target=METHYL_GLUCOSIDE, max_steps=2)

    assert routes
    assert [(s.template_name, s.rule) for s in routes[0].steps] == \
        [("fischer_glycosidation", "reverse")]


def test_the_glycoside_reverse_leaves_an_ester_alone():
    """Control: the reverse wants the acetal carbon in a ring, so methyl
    acetate is not a glycoside."""
    template = library.template("fischer_glycosidation")
    glycoside = predict("fischer_glycosidation",
                        [GLUCOPYRANOSE, METHANOL])[0].products[0]

    assert execute_reaction(template.reverse_smarts, [glycoside])
    assert execute_reaction(template.reverse_smarts,
                            [parse_molecule("COC(C)=O")]) == []


# ==========================================================================
# Through discovery
# ==========================================================================

def test_a_sugar_shelf_reaches_the_family_through_explore():
    """The family is reachable the way a curator would meet it: a shelf of
    substrates, swept. Both ring templates need the pyranose and the
    open-chain ones need the open form, which is why both are on the shelf --
    `explore` applies one template per combination and does not chain
    `pyranose_ring_opening` into them."""
    engine = ChemTransEngine(library.group("sugars"))
    shelf = [GLUCOPYRANOSE, GLUCOSE_OPEN, METHANOL, METHYLAMINE, HYDROGEN, HCN]

    found = {d.template_name for d in explore(engine, shelf)}

    assert found == {t.name for t in library.group("sugars")}
