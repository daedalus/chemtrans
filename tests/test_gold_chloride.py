"""Gold chloride chemistry: representation limits and what the engine cannot say.

Aqua regia dissolving gold is the standard assay/refining reaction, and it is a
useful stress test precisely because it is NOT the kind of chemistry this
engine was built for. The reference equation is

    Au + HNO3 + 4 HCl  ->  HAuCl4 + NO + 2 H2O

which is a four-electron redox process: gold goes from Au(0) to Au(III), the
nitrate is reduced, and the chloride supplies coordination. A reaction SMARTS
describes a graph edit. It has no notion of oxidation state or electron count,
so the engine can reproduce the *connectivity* of the product and nothing about
whether the electron bookkeeping works out.

These tests therefore assert what the engine actually does, including where it
is wrong or silent. Several of them pin down limitations; if one starts failing
because the engine got stricter, that is an improvement and the test should be
updated to match.

Safety note, since this file names a real reagent: aqua regia is strongly
corrosive, evolves nitrosyl chloride and chlorine, and must never be stored in
a closed container because it decomposes and builds pressure. Nothing here is a
procedure, and the engine supplies no conditions.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate
from chemtrans.chemistry import atom_inventory, parse_molecule


# --------------------------------------------------------------------------
# Representation
# --------------------------------------------------------------------------

GOLD_SPECIES = [
    pytest.param("[Au]", "Au", 0, id="gold_metal"),
    pytest.param("[Au+3]", "Au+3", 3, id="gold_III_cation"),
    pytest.param("Cl[Au]", "AuCl", 0, id="gold_I_chloride"),
    pytest.param("Cl[Au](Cl)Cl", "AuCl3", 0, id="gold_III_chloride"),
    pytest.param("Cl[Au-](Cl)(Cl)Cl", "AuCl4-", -1, id="tetrachloroaurate"),
    pytest.param("[H+].Cl[Au-](Cl)(Cl)Cl", "HAuCl4", 0, id="chloroauric_acid"),
]


@pytest.mark.parametrize("smiles,formula,charge", GOLD_SPECIES)
def test_gold_species_are_representable(smiles, formula, charge):
    """RDKit does accept these, contrary to what the README's caution about
    coordination chemistry might suggest. Gold tolerates explicit valences
    well; the representation limit shows up elsewhere, not here."""
    mol = parse_molecule(smiles)
    assert mol.formula == formula
    assert mol.formal_charge == charge


@pytest.mark.parametrize(
    "smiles,formula",
    [("O[N+](=O)[O-]", "HNO3"), ("Cl", "HCl"), ("ClN=O", "ClNO"), ("[N]=O", "NO")],
)
def test_aqua_regia_components_are_representable(smiles, formula):
    assert parse_molecule(smiles).formula == formula


# --------------------------------------------------------------------------
# What the engine can do: the coordination step, as connectivity only
# --------------------------------------------------------------------------

GOLD_CHLORIDE_COMPLEXATION = ReactionTemplate(
    name="gold_chloride_complexation",
    reaction_smarts="[Au:1].[Cl:2].[Cl:3].[Cl:4].[Cl:5]"
                    ">>[Cl:2][Au-:1]([Cl:3])([Cl:4])[Cl:5]",
    reaction_class="coordination",
    evidence="literature",
    confidence=0.3,
    notes="Connectivity of the aurate only. The Au(0) -> Au(III) oxidation "
          "that makes dissolution happen is absent, as is the oxidant.",
)


def test_complexation_gives_the_right_aurate_connectivity():
    engine = ChemTransEngine([GOLD_CHLORIDE_COMPLEXATION])
    predictions = engine.predict(["[Au]", "Cl", "Cl", "Cl", "Cl"])
    assert predictions
    products = [m.canonical_smiles for m in predictions[0].products]
    assert products == ["[Cl][Au-]([Cl])([Cl])[Cl]"]
    assert predictions[0].products[0].formula == "AuCl4-"


def test_complexation_template_omits_the_oxidant_entirely():
    """The template balances no electrons: four neutral HCl and one neutral Au
    become a single anion, with the missing oxidant and protons unrepresented.
    The engine reports this as a valid product set, because graph sanitization
    is all `validate_molecules` does."""
    engine = ChemTransEngine([GOLD_CHLORIDE_COMPLEXATION])
    prediction = engine.predict(["[Au]", "Cl", "Cl", "Cl", "Cl"])[0]
    assert prediction.validation.valid
    assert prediction.products[0].formal_charge == -1
    # Nothing in the result mentions the redox gap; only the generic warning.
    assert any("hypothesis" in w for w in prediction.warnings)


# --------------------------------------------------------------------------
# What the engine cannot do
# --------------------------------------------------------------------------

def test_sanitization_success_does_not_mean_chemically_correct():
    """A plausible-looking aqua regia formation template
    (HNO3 + 3 HCl -> NOCl + Cl2 + 2 H2O) produces charge-broken nonsense:
    a protonated nitrosyl cation and a hydroxide, rather than neutral ClNO
    and water. Every product sanitizes, so `validation.valid` is True.

    This is the sharpest limitation in the file: `valid=True` means "RDKit
    could parse and sanitize this graph", not "this is real chemistry".
    """
    engine = ChemTransEngine([ReactionTemplate(
        name="aqua_regia_formation_attempt",
        reaction_smarts="[O:1][N+:2](=[O:3])[O-:4].[Cl:5].[Cl:6].[Cl:7]"
                        ">>[Cl:5][N:2]=[O:3].[Cl:6][Cl:7].[O:1].[O:4]",
        reaction_class="redox",
        evidence="hypothesis",
        confidence=0.1,
        notes="Does NOT reproduce the textbook equation; kept as a limitation "
              "witness, not as a usable template.",
    )])
    predictions = engine.predict(["O[N+](=O)[O-]", "Cl", "Cl", "Cl"])
    assert predictions
    products = {m.canonical_smiles for m in predictions[0].products}

    # Not the textbook products.
    assert "O=NCl" not in products, "unexpectedly produced neutral ClNO"
    # Charge-broken species, accepted as valid.
    assert products == {"O=[NH+]Cl", "ClCl", "O", "[OH-]"}
    assert predictions[0].validation.valid
    assert predictions[0].validation.errors == []


def test_explicit_hydrogen_templates_cannot_match():
    """Writing the correct equation needs explicit hydrogens, but the parser
    keeps hydrogens implicit and the engine never adds them, so a template
    that maps H atoms matches nothing. Proton transfers are out of reach for
    the current template format."""
    engine = ChemTransEngine([ReactionTemplate(
        name="aqua_regia_explicit_h",
        reaction_smarts="[OH:1][N+:2](=[O:3])[O-:4].[Cl:5][H:8].[Cl:6][H:9].[Cl:7][H:10]"
                        ">>[Cl:5][N:2]=[O:3].[Cl:6][Cl:7].[H:8][O:1][H:9].[H:10][O:4]",
        evidence="hypothesis",
        confidence=0.1,
    )])
    assert engine.predict(["O[N+](=O)[O-]", "Cl", "Cl", "Cl"]) == []


# --------------------------------------------------------------------------
# Atom accounting
# --------------------------------------------------------------------------

REFERENCE_LHS = ["[Au]", "O[N+](=O)[O-]", "Cl", "Cl", "Cl", "Cl"]
REFERENCE_RHS = ["[H+].Cl[Au-](Cl)(Cl)Cl", "[N]=O", "O", "O"]


def test_heavy_atoms_balance_for_the_reference_equation():
    """Au + HNO3 + 4 HCl -> HAuCl4 + NO + 2 H2O balances on every heavy
    element, which is the most atom_inventory can confirm."""
    lhs = atom_inventory([parse_molecule(s) for s in REFERENCE_LHS])
    rhs = atom_inventory([parse_molecule(s) for s in REFERENCE_RHS])
    heavy = lambda inv: {k: v for k, v in inv.items() if k != "H"}
    assert heavy(lhs) == heavy(rhs) == {"Au": 1, "N": 1, "O": 3, "Cl": 4}


def test_atom_inventory_mixes_implicit_and_explicit_hydrogen():
    """A trap worth pinning: implicit hydrogens are never counted, but an
    explicit [H+] is. So the correctly balanced reference equation above
    appears UNBALANCED if hydrogen is included -- the only H counted is the
    explicit proton written into chloroauric acid.

    Any hydrogen balance built on atom_inventory is therefore meaningless,
    and it fails silently rather than raising.
    """
    assert atom_inventory([parse_molecule("Cl")]) == {"Cl": 1}          # H absent
    assert atom_inventory([parse_molecule("O")]) == {"O": 1}            # H absent
    assert atom_inventory([parse_molecule("[H+]")]) == {"H": 1}         # H present

    lhs = atom_inventory([parse_molecule(s) for s in REFERENCE_LHS])
    rhs = atom_inventory([parse_molecule(s) for s in REFERENCE_RHS])
    assert "H" not in lhs
    assert rhs["H"] == 1
    assert lhs != rhs, "if this now passes, hydrogen handling was fixed"
