"""Oxidation states, and the redox bookkeeping they make possible.

The engine could say what atoms a reaction moved but not what it did to
them. Several things recorded elsewhere in this suite as out of reach were
really this gap: the palladium of a catalytic cycle shuttling between 0 and
+2, and nitrogen dioxide disproportionating into nitrate and nitric oxide.
Both are checked below.

States are computed from the definition -- bonds assigned to whichever atom
is more electronegative -- rather than from the shortcut rules taught
alongside it, which is why peroxide oxygen comes out at -1 and not -2.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate, analyze_redox
from chemtrans.oxidation import (
    PHOSPHINE_NOTE,
    ElectronegativityUnknown,
    oxidation_states,
    state_summary,
    sum_matches_charge,
)


def states_of(smiles: str, element: str) -> list[int]:
    return sorted(a.state for a in oxidation_states(smiles)
                  if a.symbol == element)


# ==========================================================================
# The definition, on cases with known answers
# ==========================================================================

@pytest.mark.parametrize("smiles,element,expected,why", [
    ("C", "C", [-4], "methane"),
    ("O=C=O", "C", [4], "carbon dioxide"),
    ("O", "O", [-2], "water"),
    ("N", "N", [-3], "ammonia"),
    ("N#N", "N", [0, 0], "elemental nitrogen"),
    ("O=O", "O", [0, 0], "elemental oxygen"),
    ("[H][H]", "H", [0, 0], "elemental hydrogen"),
    ("OO", "O", [-1, -1], "peroxide: the shortcut rules say -2 and are wrong"),
    ("[C-]#[O+]", "C", [2], "carbon monoxide"),
    ("O=S(=O)(O)O", "S", [6], "sulfuric acid"),
    ("O=S=O", "S", [4], "sulfur dioxide"),
    ("[O-][Cl+3]([O-])([O-])[O-]", "Cl", [7], "perchlorate"),
    ("Cl[Fe](Cl)Cl", "Fe", [3], "iron(III) chloride"),
    ("[Na+].[Cl-]", "Na", [1], "sodium chloride"),
    ("CC(=O)O", "C", [-3, 3], "acetic acid: two very different carbons"),
    ("CCO", "C", [-3, -1], "ethanol"),
    ("O=[N+][O-]", "N", [4], "nitrogen dioxide"),
    ("[N]=O", "N", [2], "nitric oxide"),
    ("O[N+](=O)[O-]", "N", [5], "nitric acid"),
])
def test_textbook_oxidation_states(smiles, element, expected, why):
    assert states_of(smiles, element) == expected, why


def test_glucose_carbons_are_various_and_average_zero():
    """The summary formula implies an average of zero; the individual
    carbons are nothing like it, which is the point of doing this per
    atom."""
    carbons = states_of("OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O", "C")
    assert carbons == [-1, 0, 0, 0, 0, 1]
    assert sum(carbons) == 0


# ==========================================================================
# The invariant
# ==========================================================================

@pytest.mark.parametrize("smiles", [
    "C", "O", "N", "CCO", "CC(=O)O", "O=C=O", "OO", "c1ccccc1", "c1ccncc1",
    "O=S(=O)(O)O", "[Na+].[Cl-]", "[Cu+2]", "[O-][Cl+3]([O-])([O-])[O-]",
    "O=[N+][O-]", "[BH4-]", "Cl[Fe](Cl)Cl", "[O-]C(=O)CN", "OC(=O)CN(CC(=O)O)CCN(CC(=O)O)CC(=O)O",
    "OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O", "Br[Pd]c1ccccc1",
])
def test_states_sum_to_the_molecules_charge(smiles):
    """The one self-check the definition affords, and it holds for charged
    species and aromatics alike. Implicit hydrogens are reported precisely
    so that this stays true."""
    assert sum_matches_charge(smiles)


def test_implicit_hydrogens_are_included():
    water = oxidation_states("O")
    hydrogens = [a for a in water if a.symbol == "H"]
    assert len(hydrogens) == 2
    assert all(a.state == 1 for a in hydrogens)
    assert all(a.index is None for a in hydrogens)      # no graph index
    assert all(a.attached_to == 0 for a in hydrogens)   # but a known host


def test_aromatic_rings_are_kekulized_first():
    """Aromatic bonds have order 1.5, which would give fractional states.
    Benzene's carbons are all equivalent at -1."""
    assert states_of("c1ccccc1", "C") == [-1] * 6
    assert states_of("c1ccncc1", "N") == [-3]


# ==========================================================================
# Coordination chemistry: the dative convention
# ==========================================================================

def test_dative_bonds_contribute_nothing():
    """A ligand donating a lone pair keeps it for bookkeeping, so the
    copper of an ethylenediamine complex is +2 -- its formal charge --
    rather than an artefact of how many donors were drawn."""
    assert states_of("N(CCN)->[Cu+2]", "Cu") == [2]
    assert states_of("[Cu+2]", "Cu") == [2]
    # The donating nitrogen is unchanged by donating.
    assert states_of("N(CCN)->[Cu+2]", "N") == states_of("NCCN", "N")


# ==========================================================================
# The palladium cycle, previously out of reach
# ==========================================================================

def test_the_catalytic_cycle_shuttles_palladium_between_0_and_2():
    """Recorded in tests/test_metal_catalysis.py as invisible to the
    engine. It is visible now, and it is the whole mechanism: palladium is
    oxidized on addition, unchanged by transmetalation, and reduced on
    elimination."""
    assert states_of("[Pd]", "Pd") == [0]                       # Pd(0)
    assert states_of("Br[Pd]c1ccccc1", "Pd") == [2]             # oxidative addition
    assert states_of("c1ccccc1[Pd]c1ccccc1", "Pd") == [2]       # transmetalation
    assert states_of("[Pd]", "Pd") == [0]                       # reductive elimination


def test_oxidative_addition_is_reported_as_a_redox_reaction():
    report = analyze_redox(["[Pd]", "Brc1ccccc1"], ["Br[Pd]c1ccccc1"])
    assert report.is_redox
    assert "Pd" in report.oxidized
    assert report.changes["Pd"]["reactants"] == [0]
    assert report.changes["Pd"]["products"] == [2]
    assert report.electrons == 2


# ==========================================================================
# Redox identification
# ==========================================================================

def test_the_haber_process_is_a_six_electron_reduction():
    report = analyze_redox(["N#N", "[H][H]", "[H][H]", "[H][H]"], ["N", "N"])
    assert report.is_redox
    assert report.reduced == ["N"]          # 0 -> -3
    assert report.oxidized == ["H"]         # 0 -> +1
    assert report.electrons == 6
    assert report.disproportionated == []


def test_water_electrolysis_oxidizes_oxygen_and_reduces_hydrogen():
    report = analyze_redox(["O", "O"], ["[H][H]", "[H][H]", "O=O"])
    assert report.oxidized == ["O"]         # -2 -> 0
    assert report.reduced == ["H"]          # +1 -> 0
    assert report.electrons == 4


def test_the_contact_process_oxidizes_sulfur():
    report = analyze_redox(["O=S=O", "O=S=O", "O=O"],
                           ["O=S(=O)=O", "O=S(=O)=O"])
    assert "S" in report.oxidized           # +4 -> +6
    assert "O" in report.reduced            # 0 -> -2


def test_nitrogen_dioxide_disproportionates():
    """The second case recorded as out of reach: one element both oxidized
    and reduced. Its totals cancel, so an element-by-element sum would
    report no change at all; pairing the states is what exposes it."""
    report = analyze_redox(
        ["O=[N+][O-]", "O=[N+][O-]", "O=[N+][O-]", "O"],
        ["O[N+](=O)[O-]", "O[N+](=O)[O-]", "[N]=O"])
    assert report.disproportionated == ["N"]
    assert "N" in report.oxidized and "N" in report.reduced
    assert report.changes["N"]["reactants"] == [4, 4, 4]
    assert report.changes["N"]["products"] == [2, 5, 5]
    assert report.electrons == 2            # two N up one, one N down two
    # The naive check this defeats: the totals are identical.
    assert sum(report.changes["N"]["reactants"]) == \
        sum(report.changes["N"]["products"])


def test_a_non_redox_reaction_is_reported_as_such():
    """Esterification moves atoms without moving electrons."""
    report = analyze_redox(["CC(=O)O", "CCO"], ["CCOC(C)=O", "O"])
    assert not report.is_redox
    assert report.oxidized == [] and report.reduced == []
    assert report.electrons is None


def test_redox_is_reachable_from_the_engine():
    engine = ChemTransEngine([ReactionTemplate(
        name="t", reaction_smarts="[C:1]>>[C:1]", evidence="hypothesis",
        confidence=0.1)])
    report = engine.redox(["N#N", "[H][H]", "[H][H]", "[H][H]"], ["N", "N"])
    assert report.is_redox and report.electrons == 6


# ==========================================================================
# What the module refuses to guess
# ==========================================================================

def test_an_element_outside_the_table_fails_loudly():
    """A guessed electronegativity would produce a confident wrong answer,
    so there is no default."""
    with pytest.raises(ElectronegativityUnknown) as excinfo:
        oxidation_states("[Es]")
    assert "Es" in str(excinfo.value)
    assert "PAULING_ELECTRONEGATIVITY" in str(excinfo.value)


def test_an_unbalanced_equation_is_reported_not_interpreted():
    report = analyze_redox(["O=[N+][O-]", "O=[N+][O-]"], ["[N]=O"])
    assert any("not conserved" in w for w in report.warnings)
    assert report.changes["N"]["paired"] is None


def test_the_phosphorus_hydrogen_near_tie_is_documented_not_hidden():
    """An honest wart. Phosphine comes out P(+3) where convention says
    P(-3), because phosphorus and hydrogen differ by 0.01 on the Pauling
    scale. The same near-tie in borohydride resolves the other way and
    there the electronegativity ordering is the one that matches
    convention, so no single consistent ordering satisfies both."""
    assert states_of("P", "P") == [3]          # convention would say -3
    assert states_of("[BH4-]", "B") == [3]     # convention agrees here
    assert states_of("[BH4-]", "H") == [-1] * 4
    assert "0.01" in PHOSPHINE_NOTE
    report = analyze_redox(["P"], ["P"])
    assert any("Phosphorus" in l for l in report.limitations)


def test_electron_balance_is_not_advertised_as_a_safety_check():
    """It follows from charge conservation, which `validate_molecules`
    already enforces, so presenting it as an independent check would be
    double-counting. The module says so rather than taking the credit."""
    report = analyze_redox(["N#N", "[H][H]", "[H][H]", "[H][H]"], ["N", "N"])
    assert any("implied by charge and atom conservation" in l
               for l in report.limitations)
    assert any("not a measurable charge" in l for l in report.limitations)


def test_state_summary_groups_across_a_set_of_molecules():
    assert state_summary(["O", "O=O"]) == {"H": [1, 1], "O": [-2, 0, 0]}


# ==========================================================================
# Moving both ways inside one molecule is not a redox reaction
# ==========================================================================

def test_adding_water_across_a_double_bond_is_not_a_redox_reaction():
    """Found by running the discovery module over a shelf of reagents.

    Hydrating ethene formally oxidizes one carbon and reduces the other:
    the states really do go [-2, -2] -> [-3, -1]. But no oxidant or
    reductant is present and no electron leaves the molecule, so calling
    it redox -- or disproportionation, which is what the totals look like
    -- was an artefact of comparing multisets. The states are still
    reported; only the label is withheld.
    """
    report = analyze_redox(["C=C", "O"], ["CCO"])
    assert not report.is_redox
    assert report.oxidized == [] and report.reduced == []
    assert report.disproportionated == []
    assert report.internally_compensated == ["C"]
    assert report.electrons is None
    # The movement itself is not hidden.
    assert report.changes["C"]["reactants"] == [-2, -2]
    assert report.changes["C"]["products"] == [-3, -1]
    assert report.changes["C"]["internally_compensated"] is True


def test_a_real_disproportionation_separates_the_two_directions():
    """The distinction that makes the rule work: nitrogen dioxide's
    nitrogens end up in *different* product molecules, nitrate and nitric
    oxide. Ethanol's two carbons do not."""
    report = analyze_redox(
        ["O=[N+][O-]", "O=[N+][O-]", "O=[N+][O-]", "O"],
        ["O[N+](=O)[O-]", "O[N+](=O)[O-]", "[N]=O"])
    assert report.disproportionated == ["N"]
    assert report.internally_compensated == []
    assert report.is_redox


@pytest.mark.parametrize("label,reactants,products,oxidized,reduced", [
    ("hydrogenation", ["C=C", "[H][H]"], ["CC"], ["H"], ["C"]),
    ("bromination", ["C=C", "BrBr"], ["BrCCBr"], ["C"], ["Br"]),
    ("Haber", ["N#N", "[H][H]", "[H][H]", "[H][H]"], ["N", "N"], ["H"], ["N"]),
])
def test_genuine_redox_with_a_real_reagent_is_unaffected(
        label, reactants, products, oxidized, reduced):
    """The rule must not swallow real reductions. These change two
    elements and have an actual oxidant or reductant on the left."""
    report = analyze_redox(reactants, products)
    assert report.is_redox, label
    assert report.oxidized == oxidized
    assert report.reduced == reduced
    assert report.internally_compensated == []


def test_the_limitation_is_stated_in_the_report():
    report = analyze_redox(["C=C", "O"], ["CCO"])
    assert any("internally compensated" in l for l in report.limitations)
