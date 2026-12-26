"""Gold chloride chemistry: representation limits and what the engine cannot say.

Aqua regia dissolving gold is the standard assay/refining reaction, and it is a
useful stress test precisely because it is NOT the kind of chemistry this
engine was built for. The reference equation is

    Au + HNO3 + 4 HCl  ->  HAuCl4 + NO + 2 H2O

which is a four-electron redox process: gold goes from Au(0) to Au(III), the
nitrate is reduced, and the chloride supplies coordination. A reaction SMARTS
describes a graph edit. The template itself has no notion of oxidation state
or electron count (`chemtrans.oxidation` can compute them separately),
so the engine can reproduce the *connectivity* of the product and nothing about
whether the electron bookkeeping works out.

These tests therefore assert what the engine actually does, including where it
is wrong or silent. Several of them pin down limitations; if one starts failing
because the engine got stricter, that is an improvement and the test should be
updated to match.

The hydrogen-counting tests at the end were originally of that kind: they
recorded `atom_inventory` counting explicit hydrogens but not implicit ones.
That is now fixed, and they assert correct behaviour instead.

Safety note, since this file names a real reagent: aqua regia is strongly
corrosive, evolves nitrosyl chloride and chlorine, and must never be stored in
a closed container because it decomposes and builds pressure. Nothing here is a
procedure, and the engine supplies no conditions.
"""
import re
from collections import Counter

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


def test_complexation_template_is_caught_by_the_charge_check():
    """The template balances no electrons: four neutral HCl and one neutral Au
    become a single anion, with the missing oxidant and protons unrepresented.

    Charge conservation catches exactly this. The product set is reported
    invalid, with the shortfall named, even though every species sanitizes.
    """
    engine = ChemTransEngine([GOLD_CHLORIDE_COMPLEXATION])
    prediction = engine.predict(["[Au]", "Cl", "Cl", "Cl", "Cl"])[0]

    assert prediction.products[0].formal_charge == -1
    assert prediction.validation.net_charge == -1
    assert prediction.validation.checks["rdkit_parse_and_sanitize"] is True
    assert prediction.validation.checks["charge_conserved"] is False
    assert not prediction.validation.valid
    assert any("-1" in e and "unaccounted for" in e
               for e in prediction.validation.errors)
    # The prediction is still returned, not suppressed: the engine reports.
    assert any("hypothesis" in w for w in prediction.warnings)


# --------------------------------------------------------------------------
# What the engine cannot do
# --------------------------------------------------------------------------

def test_sanitization_success_does_not_mean_chemically_correct():
    """A plausible-looking aqua regia formation template
    (HNO3 + 3 HCl -> NOCl + Cl2 + 2 H2O) produces charge-broken nonsense:
    a protonated nitrosyl cation and a hydroxide, rather than neutral ClNO
    and water. Every product sanitizes, so `validation.valid` is True.

    This is the sharpest limitation in the file, and it survives the charge
    check: the broken set is a cation plus an anion, so its net charge is
    zero and matches the neutral reactants. Charge conservation is necessary
    but not sufficient, and `valid=True` still means only "RDKit could
    sanitize these graphs and the totals add up", not "this is real".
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
    # Cation and anion cancel, so the charge check is satisfied.
    assert predictions[0].validation.net_charge == 0
    assert predictions[0].validation.checks["charge_conserved"] is True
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


def test_reference_equation_balances_including_hydrogen():
    """Au + HNO3 + 4 HCl -> HAuCl4 + NO + 2 H2O balances on every element.

    The two sides spell hydrogen differently -- implicit in HCl and HNO3 on the
    left, an explicit [H+] in chloroauric acid on the right -- so this only
    holds because atom_inventory normalises the two.
    """
    lhs = atom_inventory([parse_molecule(s) for s in REFERENCE_LHS])
    rhs = atom_inventory([parse_molecule(s) for s in REFERENCE_RHS])
    assert lhs == rhs == {"Au": 1, "N": 1, "O": 3, "Cl": 4, "H": 5}


@pytest.mark.parametrize(
    "smiles,expected",
    [
        ("Cl", {"Cl": 1, "H": 1}),                      # implicit
        ("O", {"O": 1, "H": 2}),                        # implicit
        ("[H+]", {"H": 1}),                             # explicit, no neighbours
        ("[H][H]", {"H": 2}),                           # explicit pair
        ("O[N+](=O)[O-]", {"N": 1, "O": 3, "H": 1}),
        ("[H+].Cl[Au-](Cl)(Cl)Cl", {"Au": 1, "Cl": 4, "H": 1}),
        ("CCO", {"C": 2, "O": 1, "H": 6}),
    ],
)
def test_atom_inventory_counts_hydrogen_however_it_is_written(smiles, expected):
    """Implicit and explicit hydrogens are counted alike, and counted once."""
    assert dict(atom_inventory([parse_molecule(smiles)])) == expected


@pytest.mark.parametrize(
    "smiles",
    ["Cl", "O", "CCO", "O[N+](=O)[O-]", "[H+].Cl[Au-](Cl)(Cl)Cl",
     "Cl[Au-](Cl)(Cl)Cl", "c1ccccc1", "CC(=O)OCC"],
)
def test_atom_inventory_agrees_with_rdkit_formula(smiles):
    """The inventory reproduces RDKit's own molecular formula, which is the
    independent check that hydrogen is neither dropped nor double counted."""
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    mol = Chem.MolFromSmiles(smiles)
    formula = rdMolDescriptors.CalcMolFormula(mol)
    inventory = atom_inventory([parse_molecule(smiles)])

    # Parse the element counts back out of e.g. "C2H6O" / "HAuCl4" / "AuCl4-".
    parsed = {}
    for element, count in re.findall(r"([A-Z][a-z]?)(\d*)", formula.rstrip("+-")):
        if element:
            parsed[element] = parsed.get(element, 0) + int(count or 1)
    assert dict(inventory) == parsed


def test_explicit_hydrogens_do_not_change_the_inventory():
    """Adding explicit Hs to a molecule must not change its atom counts."""
    from rdkit import Chem

    implicit = atom_inventory([parse_molecule("CCO")])
    with_hs = Chem.MolToSmiles(Chem.AddHs(Chem.MolFromSmiles("CCO")))
    explicit = atom_inventory([parse_molecule(with_hs)])
    assert implicit == explicit == Counter({"H": 6, "C": 2, "O": 1})
