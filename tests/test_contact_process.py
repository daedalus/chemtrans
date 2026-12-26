"""The contact process: where a correct graph edit is the wrong process step.

Sulfuric acid, by the route industry actually uses:

    1.  S + O2            ->  SO2
    2.  2 SO2 + O2       <->  2 SO3          V2O5, ~450 C
    3.  SO3 + H2SO4       ->  H2S2O7         absorbed into concentrated acid
    4.  H2S2O7 + H2O      ->  2 H2SO4        oleum diluted

Step 2 is an equilibrium with the same thermodynamics-against-kinetics
character as ammonia synthesis; `tests/test_haber_process.py` covers what that
costs an engine with no concept of equilibrium, and it is not repeated here.
(`chemtrans/thermo.py` computes it separately: dG = -141.7 kJ/mol at 298 K.)

Steps 3 and 4 are the interesting ones. On paper SO3 + H2O -> H2SO4 is the
obvious move, and it is a perfectly good graph edit: it balances, it conserves
charge, it gives the right product. Industry does not do it. SO3 meeting water
is violently exothermic and throws a persistent sulfuric acid mist that
absorption towers cannot capture, so the SO3 is absorbed into concentrated
sulfuric acid to make oleum and the oleum is diluted afterwards. The two-step
detour exists entirely because of how the one-step version behaves in a plant.

That distinction is invisible here. The engine reports the shortcut and the
real route as equally valid, and nothing in a reaction SMARTS could carry the
difference: it is not thermodynamics, not stoichiometry and not connectivity,
but operability. This file pins that, because it is a different kind of gap
from the ones the other test modules record.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate
from chemtrans.chemistry import atom_inventory, parse_molecule


SULFUR = "[S]"
O2 = "O=O"
SO2 = "O=S=O"
SO3 = "O=S(=O)=O"
H2SO4 = "OS(=O)(=O)O"
OLEUM = "OS(=O)(=O)OS(=O)(=O)O"
WATER = "O"


# --------------------------------------------------------------------------
# Representation
# --------------------------------------------------------------------------

@pytest.mark.parametrize(
    "smiles,formula",
    [(SULFUR, "S"), (O2, "O2"), (SO2, "O2S"), (SO3, "O3S"),
     (H2SO4, "H2O4S"), (OLEUM, "H2O7S2")],
)
def test_species_are_representable(smiles, formula):
    """Hypervalent sulfur is fine: RDKit allows the expanded octets of S(IV)
    and S(VI) without complaint, so the oxides and both acids parse."""
    assert parse_molecule(smiles).formula == formula
    assert parse_molecule(smiles).formal_charge == 0


def test_bare_S_is_hydrogen_sulfide_not_elemental_sulfur():
    """A trap in these inorganic templates: `S` is H2S, because SMILES fills
    the valence with implicit hydrogens. Elemental sulfur needs brackets."""
    assert parse_molecule("S").formula == "H2S"
    assert parse_molecule("[S]").formula == "S"
    assert parse_molecule("S1SSSSSSS1").formula == "S8"


# --------------------------------------------------------------------------
# The four steps
# --------------------------------------------------------------------------

BURN_SULFUR = ReactionTemplate(
    name="sulfur_combustion",
    reaction_smarts="[S:1].[O:2]=[O:3]>>[O:2]=[S:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    notes="S(0) to S(IV). Elemental sulfur is modelled as a single atom; the "
          "S8 ring it really burns as is not.",
)

SO2_OXIDATION = ReactionTemplate(
    name="so2_catalytic_oxidation",
    reaction_smarts="[O:1]=[S:2]=[O:3].[O:4]=[S:5]=[O:6].[O:7]=[O:8]"
                    ">>[O:1]=[S:2](=[O:3])=[O:7].[O:4]=[S:5](=[O:6])=[O:8]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="The equilibrium step. V2O5 at ~450 C, exothermic, so the same "
          "rate-against-yield compromise as ammonia synthesis.",
)

OLEUM_FORMATION = ReactionTemplate(
    name="oleum_formation",
    # SO3 absorbed into concentrated H2SO4. One S=O becomes S-OH as the
    # attacking hydroxyl gives up its hydrogen and becomes the bridge.
    reaction_smarts="[O:1]=[S:2](=[O:3])=[O:4].[OH:5][S:6](=[O:7])(=[O:8])[OH:9]"
                    ">>[O:1]=[S:2](=[O:3])([O:4])[O:5][S:6](=[O:7])(=[O:8])[OH:9]",
    reaction_class="absorption",
    evidence="literature",
    confidence=0.6,
    notes="This step exists to avoid direct hydration, for reasons the "
          "template cannot express.",
)

OLEUM_DILUTION = ReactionTemplate(
    name="oleum_dilution",
    reaction_smarts="[O:1]=[S:2](=[O:3])([OH:4])[O:5][S:6](=[O:7])(=[O:8])[OH:9]"
                    ".[OH2:10]>>[O:1]=[S:2](=[O:3])([OH:4])[O:5]"
                    ".[O:10][S:6](=[O:7])(=[O:8])[OH:9]",
    reaction_class="hydrolysis",
    evidence="literature",
    confidence=0.6,
)

DIRECT_HYDRATION = ReactionTemplate(
    name="so3_direct_hydration",
    reaction_smarts="[O:1]=[S:2](=[O:3])=[O:4].[OH2:5]>>[O:1]=[S:2](=[O:3])([O:4])[O:5]",
    reaction_class="hydration",
    evidence="literature",
    confidence=0.6,
    notes="Correct on paper and avoided in practice: violently exothermic, "
          "and the acid mist it forms is not absorbable.",
)


def test_the_catalyst_is_representable_and_unused():
    """V2O5 parses, but a catalyst has nowhere to go in a reaction SMARTS:
    it is neither consumed nor produced, so it simply does not appear."""
    assert parse_molecule("O=[V](=O)O[V](=O)=O").formula == "O5V2"
    for template in (BURN_SULFUR, SO2_OXIDATION, OLEUM_FORMATION, OLEUM_DILUTION):
        assert "V" not in template.reaction_smarts
        assert template.conditions == {}


@pytest.mark.parametrize(
    "template,reactants,formulas",
    [
        pytest.param(BURN_SULFUR, [SULFUR, O2], ["O2S"], id="1_burn_sulfur"),
        pytest.param(SO2_OXIDATION, [SO2, SO2, O2], ["O3S", "O3S"],
                     id="2_so2_oxidation"),
        pytest.param(OLEUM_FORMATION, [SO3, H2SO4], ["H2O7S2"],
                     id="3_oleum_formation"),
        pytest.param(OLEUM_DILUTION, [OLEUM, WATER], ["H2O4S", "H2O4S"],
                     id="4_oleum_dilution"),
    ],
)
def test_process_steps(template, reactants, formulas):
    engine = ChemTransEngine([template])
    predictions = engine.predict(reactants)
    assert predictions, f"{template.name} gave no products"
    assert sorted(m.formula for m in predictions[0].products) == formulas
    assert predictions[0].validation.valid
    assert predictions[0].validation.net_charge == 0


@pytest.mark.parametrize(
    "lhs,rhs,expected",
    [
        pytest.param([SULFUR, O2], [SO2], {"S": 1, "O": 2}, id="step1"),
        pytest.param([SO2, SO2, O2], [SO3, SO3], {"S": 2, "O": 6}, id="step2"),
        pytest.param([SO3, H2SO4], [OLEUM], {"S": 2, "O": 7, "H": 2}, id="step3"),
        pytest.param([OLEUM, WATER], [H2SO4, H2SO4], {"S": 2, "O": 8, "H": 4},
                     id="step4"),
        pytest.param([SULFUR, SULFUR, O2, O2, O2, WATER, WATER],
                     [H2SO4, H2SO4], {"S": 2, "O": 8, "H": 4}, id="overall"),
    ],
)
def test_atoms_balance(lhs, rhs, expected):
    """Each step, and the overall 2 S + 3 O2 + 2 H2O -> 2 H2SO4."""
    left = atom_inventory([parse_molecule(s) for s in lhs])
    right = atom_inventory([parse_molecule(s) for s in rhs])
    assert left == right == expected


# --------------------------------------------------------------------------
# The shortcut the real process avoids
# --------------------------------------------------------------------------

def test_direct_hydration_is_reported_as_perfectly_good():
    """SO3 + H2O -> H2SO4 balances, conserves charge and gives the right
    product. Everything the engine can check, it passes."""
    prediction = ChemTransEngine([DIRECT_HYDRATION]).predict([SO3, WATER])[0]
    assert [m.formula for m in prediction.products] == ["H2O4S"]
    assert prediction.validation.valid
    assert prediction.validation.checks["charge_conserved"] is True
    assert prediction.validation.errors == []

    left = atom_inventory([parse_molecule(SO3), parse_molecule(WATER)])
    right = atom_inventory([parse_molecule(H2SO4)])
    assert left == right


def test_engine_cannot_prefer_the_route_industry_uses():
    """Both routes reach sulfuric acid from SO3, and the engine has no basis
    to choose between them.

    One step (hydration) versus two (oleum, then dilution). The real process
    takes the longer path because the short one is unmanageable in a plant,
    which is neither a thermodynamic nor a structural fact and so has no
    representation. The only thing separating the two here is the confidence
    number a curator typed.
    """
    short = ChemTransEngine([DIRECT_HYDRATION]).predict([SO3, WATER])[0]
    long_step1 = ChemTransEngine([OLEUM_FORMATION]).predict([SO3, H2SO4])[0]
    long_step2 = ChemTransEngine([OLEUM_DILUTION]).predict([OLEUM, WATER])[0]

    # Same destination.
    assert "H2O4S" in [m.formula for m in short.products]
    assert "H2O4S" in [m.formula for m in long_step2.products]

    # Same verdict at every step.
    for prediction in (short, long_step1, long_step2):
        assert prediction.validation.valid
        assert prediction.conditions == {}
        assert any("hypothesis" in w for w in prediction.warnings)

    # And nothing marks the shortcut as the one to avoid.
    assert short.confidence == long_step1.confidence


def test_both_routes_fire_together_without_comment():
    """Given SO3, water and sulfuric acid, an engine holding both templates
    offers both. Ranking is by curated confidence alone, so a curator who
    scored the shortcut highest would see it ranked first."""
    engine = ChemTransEngine([DIRECT_HYDRATION])
    assert engine.predict([SO3, WATER])

    biased = ChemTransEngine([
        ReactionTemplate(name="shortcut_scored_high",
                         reaction_smarts=DIRECT_HYDRATION.reaction_smarts,
                         evidence="literature", confidence=0.9),
        ReactionTemplate(name="shortcut_scored_low",
                         reaction_smarts=DIRECT_HYDRATION.reaction_smarts,
                         evidence="literature", confidence=0.1),
    ])
    ranked = biased.predict([SO3, WATER])
    assert [p.template_name for p in ranked][0] == "shortcut_scored_high"
