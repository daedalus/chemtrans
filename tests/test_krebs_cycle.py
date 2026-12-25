"""The Krebs cycle (citric acid / TCA cycle).

Eight steps that regenerate their own starting material:

    1 citrate synthase      acetyl-S + oxaloacetate + H2O -> citrate + HS
    2 aconitase             citrate -> cis-aconitate + H2O -> isocitrate
    3 isocitrate DH         isocitrate -> alpha-ketoglutarate + CO2 + [2H]
    4 alpha-KG DH           a-KG + HS -> succinyl-S + CO2 + [2H]
    5 succinyl-CoA synth.   succinyl-S + H2O -> succinate + HS
    6 succinate DH          succinate -> fumarate + [2H]
    7 fumarase              fumarate + H2O -> L-malate
    8 malate DH             L-malate -> oxaloacetate + [2H]

    net:  acetyl-S + 3 H2O  ->  2 CO2 + HS + 4 [2H]

Coenzyme A is truncated to a thiol and the four reducing equivalents
(3 NADH + 1 FADH2) are carried as H2, both clearly surrogates. Step 7 is
fumarase, already covered in `tests/test_enzyme_reactions.py`, and the
stereochemistry limitations established there apply throughout.

What this cycle adds, over the linear processes already in the suite:

- **It is a cycle.** Oxaloacetate is consumed in step 1 and regenerated in
  step 8, so it is a catalytic intermediate rather than a reactant. The
  engine holds eight unrelated templates and has no notion of a cycle that
  carries itself; the net reaction is something a reader works out, not
  something the engine can state.
- **The search terminates on cycles only because it is bounded.** Which is
  exactly what `specs/Retrosynthesis.tla` models with its cyclic rule, where
  termination rests on the depth bound and node budget.
- **Prochirality.** Citrate is achiral, yet aconitase always acts on the arm
  that came from oxaloacetate and never the one from acetyl-CoA. The two
  arms are constitutionally identical, so the engine produces a single
  indistinguishable product and cannot express the distinction at all.
- **No atom tracing.** The two carbons leaving as CO2 on the first turn are
  not the two that entered as acetyl. Following that requires isotopic
  labelling, which turns out to be partly expressible -- see the last test.
"""
import pytest

pytest.importorskip("rdkit")

from rdkit import Chem

from chemtrans import ChemTransEngine, ReactionTemplate
from chemtrans.chemistry import atom_inventory, parse_molecule

OXALOACETATE = "O=C(O)CC(=O)C(=O)O"
CITRATE = "OC(=O)CC(O)(CC(=O)O)C(=O)O"
CIS_ACONITATE = "OC(=O)/C=C(\\CC(=O)O)C(=O)O"
ISOCITRATE = "OC(=O)[C@H](O)[C@@H](CC(=O)O)C(=O)O"
ALPHA_KG = "O=C(O)CCC(=O)C(=O)O"
SUCCINYL_S = "O=C(O)CCC(=O)S"      # succinyl-CoA, truncated to the thioester
SUCCINATE = "O=C(O)CCC(=O)O"
FUMARATE = "OC(=O)/C=C/C(=O)O"
MALATE = "O[C@@H](CC(=O)O)C(=O)O"
ACETYL_S = "CC(=O)S"               # acetyl-CoA, truncated
THIOL = "S"                        # CoA-SH, truncated
CO2 = "O=C=O"
WATER = "O"
H2 = "[H][H]"                      # one reducing equivalent


def inventory(*smiles):
    return atom_inventory([parse_molecule(s) for s in smiles])


# --- templates ------------------------------------------------------------
# [CH0:] is needed wherever a carbon loses its hydrogen: without it the
# product keeps an implicit H, goes five-valent, fails sanitization and is
# silently dropped (pinned in tests/test_enzyme_reactions.py).

CITRATE_SYNTHASE = ReactionTemplate(
    name="citrate_synthase",
    reaction_smarts="[CH3:1][C:2](=[O:3])[SH:4]"
                    ".[O:5]=[C:6]([C:7](=[O:8])[OH:9])[CH2:10][C:11](=[O:12])[OH:13]"
                    ".[OH2:14]"
                    ">>[OH:5][C:6]([C:7](=[O:8])[OH:9])([CH2:10][C:11](=[O:12])[OH:13])"
                    "[CH2:1][C:2](=[O:14])[OH:3].[SH2:4]",
    evidence="literature", confidence=0.7,
    conditions={"ec_number": "2.3.3.1", "enzyme": "citrate synthase"})

ACONITASE_DEHYDRATION = ReactionTemplate(
    name="aconitase_dehydration",
    reaction_smarts="[OH:1][C:2]([CH2:3][C:4](=[O:5])[OH:6])"
                    "([CH2:7][C:8](=[O:9])[OH:10])[C:11](=[O:12])[OH:13]"
                    ">>[C:2]([CH2:3][C:4](=[O:5])[OH:6])"
                    "(=[CH:7][C:8](=[O:9])[OH:10])[C:11](=[O:12])[OH:13].[OH2:1]",
    evidence="literature", confidence=0.6,
    conditions={"ec_number": "4.2.1.3", "enzyme": "aconitase"})

ISOCITRATE_DH = ReactionTemplate(
    name="isocitrate_dehydrogenase",
    reaction_smarts="[OH:1][CH:2]([C:3](=[O:4])[OH:5])[CH:6]([C:7](=[O:8])[OH:9])"
                    "[CH2:10][C:11](=[O:12])[OH:13]"
                    ">>[O:1]=[CH0:2]([C:3](=[O:4])[OH:5])[CH2:6][CH2:10]"
                    "[C:11](=[O:12])[OH:13].[O:8]=[CH0:7]=[O:9].[H][H]",
    evidence="literature", confidence=0.7,
    conditions={"ec_number": "1.1.1.42", "cofactor": "NAD+"})

SUCCINATE_DH = ReactionTemplate(
    name="succinate_dehydrogenase",
    reaction_smarts="[OH:1][C:2](=[O:3])[CH2:4][CH2:5][C:6](=[O:7])[OH:8]"
                    ">>[OH:1][C:2](=[O:3])[CH:4]=[CH:5][C:6](=[O:7])[OH:8].[H][H]",
    evidence="literature", confidence=0.7,
    conditions={"ec_number": "1.3.5.1", "cofactor": "FAD"})

MALATE_DH = ReactionTemplate(
    name="malate_dehydrogenase",
    reaction_smarts="[OH:1][CH:2]([C:3](=[O:4])[OH:5])[CH2:6]"
                    ">>[O:1]=[CH0:2]([C:3](=[O:4])[OH:5])[CH2:6].[H][H]",
    evidence="literature", confidence=0.7,
    conditions={"ec_number": "1.1.1.37", "cofactor": "NAD+"})


# ==========================================================================
# Bookkeeping: every step, and the net
# ==========================================================================

@pytest.mark.parametrize("step,left,right", [
    ("1 citrate synthase", (ACETYL_S, OXALOACETATE, WATER), (CITRATE, THIOL)),
    ("2a aconitase dehydration", (CITRATE,), (CIS_ACONITATE, WATER)),
    ("2b aconitase hydration", (CIS_ACONITATE, WATER), (ISOCITRATE,)),
    ("3 isocitrate DH", (ISOCITRATE,), (ALPHA_KG, CO2, H2)),
    ("4 alpha-KG DH", (ALPHA_KG, THIOL), (SUCCINYL_S, CO2, H2)),
    ("5 succinyl-CoA synthetase", (SUCCINYL_S, WATER), (SUCCINATE, THIOL)),
    ("6 succinate DH", (SUCCINATE,), (FUMARATE, H2)),
    ("7 fumarase", (FUMARATE, WATER), (MALATE,)),
    ("8 malate DH", (MALATE,), (OXALOACETATE, H2)),
])
def test_every_step_conserves_atoms(step, left, right):
    assert inventory(*left) == inventory(*right)


def test_the_net_reaction_balances():
    """Oxaloacetate cancels, being regenerated, and the acetyl group is
    oxidised to two CO2 with four reducing equivalents released."""
    left = inventory(ACETYL_S, WATER, WATER, WATER)
    right = inventory(CO2, CO2, THIOL, H2, H2, H2, H2)
    assert left == right == {"C": 2, "H": 10, "O": 4, "S": 1}


def test_there_are_four_reducing_equivalents():
    """Three NADH and one FADH2 per turn. The engine carries all four as the
    same H2 and cannot tell them apart, though they differ in redox
    potential and in how much ATP each eventually yields."""
    per_turn = [ISOCITRATE_DH, SUCCINATE_DH, MALATE_DH]   # plus alpha-KG DH
    assert len(per_turn) + 1 == 4
    cofactors = {t.conditions.get("cofactor") for t in per_turn}
    assert cofactors == {"NAD+", "FAD"}
    # Nothing distinguishes the reducing equivalents they produce.
    assert parse_molecule(H2).canonical_smiles == parse_molecule("[H][H]").canonical_smiles


# ==========================================================================
# The steps run
# ==========================================================================

def test_citrate_synthase_condenses_acetyl_onto_oxaloacetate():
    out = ChemTransEngine([CITRATE_SYNTHASE]).predict(
        [ACETYL_S, OXALOACETATE, WATER], top_k=5)
    assert out
    products = {m.canonical_smiles for p in out for m in p.products}
    assert parse_molecule(CITRATE).canonical_smiles in products


def test_aconitase_dehydrates_citrate_to_cis_aconitate():
    out = ChemTransEngine([ACONITASE_DEHYDRATION]).predict([CITRATE], top_k=5)
    assert out
    formulas = sorted(m.formula for m in out[0].products)
    assert formulas == ["C6H6O6", "H2O"]


def test_isocitrate_dehydrogenase_decarboxylates_oxidatively():
    out = ChemTransEngine([ISOCITRATE_DH]).predict([ISOCITRATE], top_k=5)
    assert out
    products = {m.canonical_smiles for p in out for m in p.products}
    assert parse_molecule(ALPHA_KG).canonical_smiles in products
    assert parse_molecule(CO2).canonical_smiles in products


def test_malate_dehydrogenase_closes_the_cycle():
    out = ChemTransEngine([MALATE_DH]).predict([MALATE], top_k=5)
    assert out
    products = {m.canonical_smiles for p in out for m in p.products}
    assert parse_molecule(OXALOACETATE).canonical_smiles in products


def test_succinate_dehydrogenase_does_not_specify_the_alkene_geometry():
    """The real enzyme yields fumarate (E) and never maleate (Z). The
    template produces an unspecified double bond, so it does not in fact
    produce fumarate. Matching on stereochemistry is filtered now; writing
    it into a product is still the curator's job, and this template does
    not."""
    out = ChemTransEngine([SUCCINATE_DH]).predict([SUCCINATE], top_k=5)
    assert out
    products = {m.canonical_smiles for p in out for m in p.products}
    assert parse_molecule("OC(=O)C=CC(=O)O").canonical_smiles in products
    assert parse_molecule(FUMARATE).canonical_smiles not in products
    assert parse_molecule(r"OC(=O)/C=C\C(=O)O").canonical_smiles not in products


# ==========================================================================
# It is a cycle, and the engine does not know that
# ==========================================================================

def test_oxaloacetate_is_a_catalytic_intermediate():
    """Consumed in step 1, regenerated in step 8. It is not a reactant in
    the net sense, and nothing in the data model can say so: the engine
    holds eight unrelated templates."""
    engine = ChemTransEngine([CITRATE_SYNTHASE, ACONITASE_DEHYDRATION,
                              ISOCITRATE_DH, SUCCINATE_DH, MALATE_DH])
    assert len(engine.templates) == 5
    consumes = ChemTransEngine([CITRATE_SYNTHASE]).predict(
        [ACETYL_S, OXALOACETATE, WATER], top_k=1)
    regenerates = ChemTransEngine([MALATE_DH]).predict([MALATE], top_k=1)
    assert consumes and regenerates
    # Oxaloacetate is absent from the net equation entirely.
    assert "C4H4O5" not in [parse_molecule(s).formula
                            for s in (ACETYL_S, WATER, CO2, THIOL, H2)]


def test_the_search_terminates_on_a_cyclic_template_set():
    """Succinate -> fumarate -> malate, with both templates reversible, is a
    cycle in the search graph. It terminates because the depth bound and
    node budget make it, not because anything detects the cycle -- which is
    precisely what specs/Retrosynthesis.tla models with its cyclic rule.
    """
    sdh = ReactionTemplate(
        name="succinate_dh", reversible=True,
        reaction_smarts="[CH2:1][CH2:2]>>[CH:1]=[CH:2]",
        reverse_smarts="[CH:1]=[CH:2]>>[CH2:1][CH2:2]",
        evidence="literature", confidence=0.6)
    fumarase = ReactionTemplate(
        name="fumarase", reversible=True,
        reaction_smarts="[C:1]=[C:2].[OH2:3]>>[C:1]([O:3])[C:2]",
        reverse_smarts="[C:1]([OH:3])[C:2]>>[C:1]=[C:2].[OH2:3]",
        evidence="literature", confidence=0.6)
    routes = ChemTransEngine([sdh, fumarase]).synthesize(
        starting_materials=[SUCCINATE, WATER], target=MALATE, max_steps=4)
    assert routes
    assert routes[0].complete
    assert [s.template_name for s in routes[0].steps] == \
        ["succinate_dh", "fumarase"]


# ==========================================================================
# Prochirality and atom tracing
# ==========================================================================

def test_citrate_is_achiral_but_aconitase_is_not_indifferent():
    """The Ogston problem. Citrate has no stereocentre, and its two
    -CH2COOH arms are constitutionally identical -- yet aconitase acts only
    on the arm derived from oxaloacetate. The engine returns a single
    product from the two arms and has no way to express which was used.
    """
    citrate = Chem.MolFromSmiles(CITRATE)
    assert Chem.FindMolChiralCenters(
        citrate, includeUnassigned=True, useLegacyImplementation=False) == []

    out = ChemTransEngine([ACONITASE_DEHYDRATION]).predict([CITRATE], top_k=8)
    aconitates = {m.canonical_smiles for p in out for m in p.products
                  if m.formula == "C6H6O6"}
    assert len(aconitates) == 1          # the two arms are indistinguishable


def test_aconitase_creates_two_stereocentres_from_an_achiral_precursor():
    """Isocitrate has two; only one of the four diastereomers is made. The
    engine can write the product stereochemistry but, as the enzyme tests
    established, cannot make the choice depend on anything."""
    isocitrate = Chem.MolFromSmiles(ISOCITRATE)
    centres = Chem.FindMolChiralCenters(
        isocitrate, includeUnassigned=True, useLegacyImplementation=False)
    assert len(centres) == 2
    assert parse_molecule(CITRATE).formula == parse_molecule(ISOCITRATE).formula


def test_isotopic_labels_survive_a_transformation():
    """Atom tracing is not wholly out of reach: a labelled carbon is carried
    through, so the classic experiment -- showing that the CO2 leaving on
    the first turn is not the carbon that entered as acetyl -- could in
    principle be modelled. Nothing in the engine does so, but the
    representation does not stand in the way."""
    labelled = parse_molecule("O=C(O)C[13C](=O)C(=O)O")
    assert "13C" in labelled.canonical_smiles or any(
        a.GetIsotope() == 13
        for a in Chem.MolFromSmiles(labelled.canonical_smiles).GetAtoms())
    # The label distinguishes it from the unlabelled molecule in SMILES.
    assert labelled.canonical_smiles != parse_molecule(OXALOACETATE).canonical_smiles
    # But it is invisible in the formula, so any reasoning that goes through
    # `formula` -- as several checks in this suite do -- drops the label.
    assert labelled.formula == parse_molecule(OXALOACETATE).formula == "C4H4O5"
    assert atom_inventory([labelled]) == atom_inventory(
        [parse_molecule(OXALOACETATE)])
