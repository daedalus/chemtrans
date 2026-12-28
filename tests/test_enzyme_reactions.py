"""Enzyme-catalysed reactions, and what the engine can and cannot say about them.

Four reactions with known outcomes, one per EC class the engine can express:

| enzyme                | EC class      | reaction                                  |
|-----------------------|---------------|-------------------------------------------|
| fumarase              | 4.2.1.2 lyase | fumarate + H2O -> malate                  |
| a protease            | 3.4 hydrolase | Gly-Ala + H2O -> glycine + alanine        |
| pyruvate decarboxylase| 4.1.1.1 lyase | pyruvate + H+ -> acetaldehyde + CO2       |
| glucose isomerase     | 5.3.1.5       | glucose -> fructose (representation only) |

Enzymes press harder on this engine than the earlier reactions did, because
what makes an enzyme an enzyme is *selectivity*, and a reaction SMARTS is
selective only in so far as its author wrote the constraints in. The tests
below separate what holds from what does not:

- the enzyme itself cannot appear, being a catalyst (as for V2O5);
- cofactors *can*, being stoichiometric, and they carry charge correctly;
- substrate stereochemistry survives parsing, and a stereo-aware
  substructure query does discriminate E from Z;
- `RunReactants` itself still ignores that, so a template written for the E
  isomer fires on the Z isomer at the RDKit level;
- but `execute_reaction` now filters: where a reactant template specifies
  stereochemistry, each reactant is checked against it with
  `useChirality=True` first, and a reactant that cannot match that way is
  refused. Fumarase can express its substrate specificity;
- which also settles product stereochemistry, since a template can no
  longer hand back a named enantiomer from a substrate it should have
  rejected;
- nothing represents Km, kcat, pH optimum or temperature.
"""
import pytest

pytest.importorskip("rdkit")

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from chemtrans import ChemTransEngine, ReactionTemplate, template
from chemtrans.chemistry import atom_inventory, parse_molecule

# --- substrates -----------------------------------------------------------
FUMARIC = "OC(=O)/C=C/C(=O)O"        # trans (E) -- the real substrate
MALEIC = r"OC(=O)/C=C\C(=O)O"        # cis  (Z) -- not a substrate
L_MALIC = "O[C@@H](CC(=O)O)C(=O)O"   # (S), the biological product
D_MALIC = "O[C@H](CC(=O)O)C(=O)O"    # (R)
GLY_ALA = "C[C@@H](NC(=O)CN)C(=O)O"
GLUCOSE = "OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O"
FRUCTOSE = "OC[C@@H](O)[C@@H](O)[C@H](O)C(=O)CO"
PYRUVATE = "CC(=O)C(=O)[O-]"

# --- templates ------------------------------------------------------------
# Hydration of the C=C. Written without stereochemistry, which is how a
# curator would naively write it -- the consequences are tested below.
FUMARASE = template("fumarase")

PROTEASE = template("protease")

# Decarboxylation takes a proton; without it the hydrogen count does not
# balance, which `atom_inventory` catches below. CO2's atoms need explicit
# +0 or they inherit the carboxylate's charge.
DECARBOXYLASE = template("pyruvate_decarboxylase")


# ==========================================================================
# The reactions
# ==========================================================================

def test_fumarase_hydrates_fumarate_to_malate():
    engine = ChemTransEngine([FUMARASE])
    out = engine.predict([FUMARIC, "O"], top_k=5)
    assert out
    products = {m.canonical_smiles for p in out for m in p.products}
    assert parse_molecule("OC(CC(=O)O)C(=O)O").canonical_smiles in products


def test_fumarase_conserves_atoms():
    left = atom_inventory([parse_molecule(FUMARIC), parse_molecule("O")])
    right = atom_inventory([parse_molecule("OC(CC(=O)O)C(=O)O")])
    assert left == right == {"C": 4, "H": 6, "O": 5}


def test_protease_hydrolyses_the_peptide_bond():
    engine = ChemTransEngine([PROTEASE])
    out = engine.predict([GLY_ALA, "O"], top_k=5)
    assert out
    products = {m.canonical_smiles for p in out for m in p.products}
    assert parse_molecule("NCC(=O)O").canonical_smiles in products   # glycine
    assert parse_molecule("C[C@@H](N)C(=O)O").canonical_smiles in products


def test_hydrolysis_preserves_a_stereocentre_it_does_not_touch():
    """The alanine centre is untouched by the template and comes back
    intact, as L-alanine rather than an undefined centre. Stereochemistry is
    carried through faithfully where the template leaves it alone; the
    trouble, below, is only with matching on it."""
    engine = ChemTransEngine([PROTEASE])
    products = {m.canonical_smiles
                for p in engine.predict([GLY_ALA, "O"], top_k=5)
                for m in p.products}
    assert parse_molecule("C[C@@H](N)C(=O)O").canonical_smiles in products
    assert parse_molecule("C[C@H](N)C(=O)O").canonical_smiles not in products
    assert parse_molecule("CC(N)C(=O)O").canonical_smiles not in products


def test_peptide_hydrolysis_conserves_atoms():
    left = atom_inventory([parse_molecule(GLY_ALA), parse_molecule("O")])
    right = atom_inventory([parse_molecule("NCC(=O)O"),
                            parse_molecule("C[C@@H](N)C(=O)O")])
    assert left == right


def test_decarboxylase_gives_acetaldehyde_and_carbon_dioxide():
    engine = ChemTransEngine([DECARBOXYLASE])
    out = engine.predict([PYRUVATE, "[H+]"], top_k=5)
    assert out
    products = sorted(m.canonical_smiles for m in out[0].products)
    assert products == ["CC=O", "O=C=O"]
    assert sorted(m.formula for m in out[0].products) == ["C2H4O", "CO2"]


def test_decarboxylation_conserves_charge_and_atoms():
    """Pyruvate is -1 and the proton +1, so the neutral products balance."""
    engine = ChemTransEngine([DECARBOXYLASE])
    report = engine.predict([PYRUVATE, "[H+]"], top_k=1)[0].validation
    assert report.net_charge == 0
    assert report.valid
    left = atom_inventory([parse_molecule(PYRUVATE), parse_molecule("[H+]")])
    right = atom_inventory([parse_molecule("CC=O"), parse_molecule("O=C=O")])
    assert left == right


def test_decarboxylation_without_the_proton_does_not_balance():
    """Why the template takes [H+]: the hydrogen count is otherwise short by
    one, which is the sort of slip `atom_inventory` exists to catch."""
    left = atom_inventory([parse_molecule(PYRUVATE)])
    right = atom_inventory([parse_molecule("CC=O"), parse_molecule("O=C=O")])
    assert left != right
    assert right["H"] - left["H"] == 1


# ==========================================================================
# Isomerase: same formula, different molecule
# ==========================================================================

def test_glucose_and_fructose_share_a_formula_but_are_not_the_same_molecule():
    """Glucose isomerase interconverts two C6H12O6 sugars. The pair is a
    standing reminder that a molecular formula does not identify a molecule,
    so `formula` is never enough to decide that a route has arrived."""
    glucose, fructose = parse_molecule(GLUCOSE), parse_molecule(FRUCTOSE)
    assert glucose.formula == fructose.formula == "C6H12O6"
    assert atom_inventory([glucose]) == atom_inventory([fructose])
    assert glucose.canonical_smiles != fructose.canonical_smiles


# ==========================================================================
# Stereochemistry: the heart of enzyme selectivity
# ==========================================================================

def test_substrate_stereochemistry_survives_parsing():
    fumarate, maleate = parse_molecule(FUMARIC), parse_molecule(MALEIC)
    assert fumarate.formula == maleate.formula == "C4H4O4"
    assert fumarate.canonical_smiles != maleate.canonical_smiles
    assert parse_molecule(L_MALIC).canonical_smiles != \
           parse_molecule(D_MALIC).canonical_smiles


def test_a_stereo_aware_query_does_discriminate_the_isomers():
    """The information is present and RDKit can act on it -- but only when
    the match is asked to, which is what the next test is about."""
    e_query = Chem.MolFromSmarts("[C]/[C]=[C]/[C]")
    fumarate = Chem.MolFromSmiles(FUMARIC)
    maleate = Chem.MolFromSmiles(MALEIC)
    assert fumarate.HasSubstructMatch(e_query, useChirality=True)
    assert not maleate.HasSubstructMatch(e_query, useChirality=True)
    # Without useChirality the two are indistinguishable.
    assert fumarate.HasSubstructMatch(e_query)
    assert maleate.HasSubstructMatch(e_query)


STEREO_SPECIFIC = "[C:1]/[C:2]=[C:3]/[C:4].[OH2:5]>>[C:1][C:2]([O:5])[C:3][C:4]"


def test_rdkit_itself_still_ignores_stereochemistry():
    """Worth keeping separate, because this is what the engine works
    around rather than something it fixed. `RunReactants` fires the
    E-specific template on the Z isomer just the same."""
    rxn = rdChemReactions.ReactionFromSmarts(STEREO_SPECIFIC)
    water = Chem.MolFromSmiles("O")
    assert rxn.RunReactants((Chem.MolFromSmiles(FUMARIC), water))
    assert rxn.RunReactants((Chem.MolFromSmiles(MALEIC), water))


def test_execute_reaction_discriminates_stereoisomers():
    """Fumarase's substrate specificity, expressible at last.

    Where a reactant template specifies stereochemistry, each reactant is
    checked against it with `useChirality=True` before the reaction runs.
    Fumarate is hydrated; maleate is refused outright, as the enzyme
    refuses it.
    """
    engine = ChemTransEngine([ReactionTemplate(
        name="fumarase_stereospecific", reaction_smarts=STEREO_SPECIFIC,
        evidence="literature", confidence=0.6)])
    assert engine.predict([FUMARIC, "O"], top_k=3)
    assert engine.predict([MALEIC, "O"], top_k=3) == []


@pytest.mark.parametrize("label,alkene", [
    ("ethene", "C=C"),
    ("propene", "C=CC"),
    ("cyclohexene", "C1=CCCCC1"),
    ("styrene", "C=Cc1ccccc1"),
    ("acrylic acid, one carboxyl", "C=CC(=O)O"),
    ("crotonic acid, one carboxyl", "CC=CC(=O)O"),
    ("dimethyl fumarate, the esters", "COC(=O)/C=C/C(=O)OC"),
    ("cis-aconitate, a carbon with no hydrogen",
     "OC(=O)C=C(CC(=O)O)C(=O)O"),
])
def test_regression_fumarase_hydrates_only_a_dicarboxylic_alkene(label, alkene):
    """`[C]=[C].[OH2]` made ethene and propene substrates, so a discovery
    run over an alkene shelf found fumarase colliding with
    `markovnikov_hydration`, and propene gave 1-propanol, the regiochemistry
    that template exists to exclude. The alkene is now a CH=CH with a free
    carboxyl or carboxylate on each carbon. Stereochemistry is still not
    claimed (see the test below). Control first: fumarate and its dianion.
    """
    engine = ChemTransEngine([FUMARASE])
    assert engine.predict([FUMARIC, "O"], top_k=3), "control: fumaric acid"
    assert engine.predict(["[O-]C(=O)/C=C/C(=O)[O-]", "O"], top_k=3), \
        "control: fumarate"

    assert engine.predict([alkene, "O"], top_k=3) == [], f"hydrated {label}"


@pytest.mark.parametrize("label,alcohol", [
    ("ethanol", "CCO"),
    ("isopropanol", "CC(C)O"),
    ("lactic acid, whose neighbour is a methyl", "CC(O)C(=O)O"),
    ("tartaric acid, two hydroxyls", "OC(C(O)C(=O)O)C(=O)O"),
    ("3-hydroxybutyric acid", "CC(O)CC(=O)O"),
    ("2-hydroxybutyric acid, a CH2 with no carboxyl", "CCC(O)C(=O)O"),
])
def test_regression_fumarase_reverse_dehydrates_only_malate(label, alcohol):
    """The reverse was `[C]([O])[C] >> [C]=[C].[OH2]`: ethanol went to
    ethene, and malate also returned ketene products through its carboxyl
    oxygens. It now needs the alcohol carbon and a CH2 that each carry a
    carboxyl. Control: L-malate gives fumaric acid and water.
    """
    reverse = template("fumarase")
    assert reverse.reverse_smarts
    rxn = rdChemReactions.ReactionFromSmarts(reverse.reverse_smarts)

    def run(smiles):
        out = set()
        for products in rxn.RunReactants((Chem.MolFromSmiles(smiles),)):
            for m in products:
                Chem.SanitizeMol(m)
            out.add(tuple(sorted(Chem.MolToSmiles(m) for m in products)))
        return out

    fumaric_acid = Chem.MolToSmiles(Chem.MolFromSmiles("OC(=O)C=CC(=O)O"))
    assert run(L_MALIC) == {tuple(sorted([fumaric_acid, "O"]))}, "control: malate"

    assert run(alcohol) == set(), f"dehydrated {label}"


def test_templates_without_stereochemistry_still_match_every_isomer():
    """The filter costs nothing for templates that say nothing about
    stereo, which is nearly all of them. FUMARASE is written that way and
    still accepts both isomers -- correctly, since it does not claim
    otherwise."""
    engine = ChemTransEngine([FUMARASE])
    assert engine.predict([FUMARIC, "O"], top_k=3)
    assert engine.predict([MALEIC, "O"], top_k=3)


def test_the_filter_is_per_reactant_not_per_match():
    """An honest limit. The check asks whether a reactant can match the
    template stereochemically at all, not whether the particular match
    `RunReactants` used was the stereochemically valid one. A substrate
    with two candidate sites, one of them valid, admits the application.
    """
    from chemtrans.chemistry import _specifies_stereochemistry
    rxn = rdChemReactions.ReactionFromSmarts(STEREO_SPECIFIC)
    rxn.Initialize()
    assert _specifies_stereochemistry(rxn.GetReactantTemplate(0))
    assert not _specifies_stereochemistry(rxn.GetReactantTemplate(1))  # water


def test_product_stereochemistry_is_no_longer_fabricated():
    """Product stereochemistry is honoured -- writing [C@@H:2] yields
    L-malate rather than an undefined centre -- and it is now earned. The
    same template refuses maleate rather than handing back enantiopure
    L-malate from a substrate the enzyme rejects, which was the sharpest
    edge in this file before the reactant side could discriminate.
    """
    engine = ChemTransEngine([ReactionTemplate(
        name="fumarase_with_product_stereo",
        reaction_smarts="[C:1]/[C:2]=[C:3]/[C:4].[OH2:5]"
                        ">>[C:1][C@@H:2]([O:5])[C:3][C:4]",
        evidence="literature", confidence=0.6)])
    l_malate = parse_molecule(L_MALIC).canonical_smiles

    from_fumarate = {m.canonical_smiles
                     for p in engine.predict([FUMARIC, "O"], top_k=3)
                     for m in p.products}
    assert l_malate in from_fumarate          # the real substrate, L-malate

    assert engine.predict([MALEIC, "O"], top_k=3) == []


def test_the_naive_template_leaves_the_centre_undefined():
    """Without stereo in the product template the centre is unspecified, so
    the engine claims neither enantiomer. That is the honest output, and it
    is not L-malate."""
    engine = ChemTransEngine([FUMARASE])
    products = {m.canonical_smiles
                for p in engine.predict([FUMARIC, "O"], top_k=5)
                for m in p.products}
    assert parse_molecule("OC(CC(=O)O)C(=O)O").canonical_smiles in products
    assert parse_molecule(L_MALIC).canonical_smiles not in products


# ==========================================================================
# The enzyme, its cofactors, and what is not modelled
# ==========================================================================

def test_the_enzyme_itself_cannot_appear_in_the_template():
    """A catalyst is not consumed, so it has no place in a reaction SMARTS.
    It survives only as free text in `conditions`, which nothing checks."""
    assert FUMARASE.conditions["enzyme"] == "fumarase"
    assert "ec_number" in FUMARASE.conditions
    for name in ("fumarase", "enzyme", "4.2.1.2"):
        assert name not in FUMARASE.reaction_smarts


def test_a_cofactor_is_representable_because_it_is_stoichiometric():
    """Unlike the enzyme, a cofactor is consumed and regenerated, so it can
    be written as a molecule. Here the nicotinamide core of NAD+ -- a
    truncation, not the whole dinucleotide -- which carries its +1 correctly.
    """
    nad_core = parse_molecule("NC(=O)c1ccc[n+](C)c1")
    assert nad_core.formal_charge == 1
    assert nad_core.formula == "C7H9N2O+"
    nadh_core = parse_molecule("NC(=O)C1=CN(C)C=CC1")
    assert nadh_core.formal_charge == 0


def test_kinetics_and_conditions_are_not_modelled():
    """No Km, kcat, pH optimum or temperature anywhere in the data model:
    `conditions` is an unvalidated dict, and `confidence` is a scalar that
    says nothing about rate."""
    template = ReactionTemplate(
        name="fumarase_kinetics", reaction_smarts=FUMARASE.reaction_smarts,
        conditions={"km_mM": "0.5", "kcat_s": "1000", "ph_optimum": "7.3"},
        evidence="literature", confidence=0.6)
    assert template.conditions["km_mM"] == "0.5"
    # Nothing consumes any of it; it is carried, not checked.
    out = ChemTransEngine([template]).predict([FUMARIC, "O"], top_k=1)
    assert out and not hasattr(out[0], "rate")


def test_a_matching_template_returns_nothing_but_can_be_diagnosed():
    """Found while writing these, and since fixed.

    This aldose-to-ketose SMARTS matches glucose, and `RunReactants` does
    produce a product set -- but the product has a five-valent carbon,
    because the stereocentre keeps its implicit hydrogen while becoming a
    carbonyl. `predict` still returns an empty list, since there is no
    usable product; what has changed is that `diagnose` says why, instead
    of leaving it indistinguishable from "the template did not match".
    See `tests/test_diagnostics.py`.
    """
    smarts = ("[CH:1](=[O:2])[CH:3]([OH:4])[#6:5]"
              ">>[CH2:1]([OH0:2])[C:3](=[OH0:4])[#6:5]")
    glucose = Chem.MolFromSmiles(GLUCOSE)

    # The reactant side matches.
    assert glucose.HasSubstructMatch(
        Chem.MolFromSmarts("[CH1](=O)[CH1]([OH])[#6]"))
    # And the reaction produces a raw product set.
    raw = rdChemReactions.ReactionFromSmarts(smarts).RunReactants((glucose,))
    assert len(raw) == 1
    # Which cannot be sanitized.
    with pytest.raises(Exception):
        Chem.SanitizeMol(raw[0][0])
    # So the engine has no product to report -- but it can say why.
    engine = ChemTransEngine([ReactionTemplate(
        name="glucose_isomerase_attempt", reaction_smarts=smarts,
        evidence="computational", confidence=0.3)])
    assert engine.predict([GLUCOSE], top_k=5) == []
    report = engine.diagnose([GLUCOSE])
    assert report["matched_nothing"] is False
    assert report["failures"][0]["stage"] == "product_sanitization"
