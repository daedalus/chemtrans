"""Metal catalysis: the first catalyst in this suite the engine can represent.

Every catalyst tested so far -- V2O5 in the contact process, iron in
Haber-Bosch, FeMo-co in nitrogenase -- is a heterogeneous or enzymatic
catalyst that is not consumed and therefore has no place in a reaction
SMARTS. It survives as free text in `conditions` and nothing reads it.

Homogeneous organometallic catalysis is different in kind. The catalyst is a
species with bonds, it appears and disappears in the course of the cycle, and
every step is an ordinary graph edit. The full Suzuki-Miyaura cycle is
expressible here, and each step conserves mass and charge:

    1 oxidative addition     Pd(0) + Ph-Br      -> Ph-Pd-Br
    2 transmetalation        Ph-Pd-Br + Ph'B(OH)2 -> Ph-Pd-Ph' + BrB(OH)2
    3 reductive elimination  Ph-Pd-Ph'          -> Ph-Ph' + Pd(0)

    net:  Ph-Br + Ph'B(OH)2  ->  Ph-Ph' + BrB(OH)2

What is still missing is most of the chemistry that makes it work:

- **Oxidation states.** (Added since; see `chemtrans/oxidation.py`.) The
  cycle is Pd(0) -> Pd(II) -> Pd(0), a two-electron
  shuttle, and that is the mechanism. Both species are an uncharged `[Pd]`
  here and are indistinguishable by anything the engine computes.
- **Turnover.** One palladium runs thousands of cycles. Nothing counts
  turnovers, so the engine reads the catalyst as a stoichiometric reagent.
- **Ligands.** A real catalyst is PdL2 or PdL4, and the phosphine decides the
  rate, the selectivity and whether it works at all. `[Pd]` is a bare atom.
- **Asymmetric induction.** A chiral ligand setting product configuration is
  harder still: `execute_reaction` can now filter on a reactant's
  stereochemistry (see `tests/test_enzyme_reactions.py`), but the ligand
  doing the inducing is not represented at all, so there is nothing for
  that filter to act on.

That the three steps form a cycle is, as in `tests/test_krebs_cycle.py`,
something a reader supplies and the engine cannot.
"""
import pytest

pytest.importorskip("rdkit")

from rdkit import Chem

from chemtrans import ChemTransEngine, ReactionTemplate
from chemtrans.chemistry import atom_inventory, parse_molecule

PD0 = "[Pd]"
BROMOBENZENE = "Brc1ccccc1"
PHENYLBORONIC_ACID = "OB(O)c1ccccc1"
ARYL_PD_BROMIDE = "Br[Pd]c1ccccc1"
DIARYL_PD = "c1ccccc1[Pd]c1ccccc1"
BIPHENYL = "c1ccc(-c2ccccc2)cc1"
BROMOBORONIC = "OB(O)Br"

OXIDATIVE_ADDITION = ReactionTemplate(
    name="oxidative_addition",
    reaction_smarts="[Pd:1].[Br:2][c:3]>>[Br:2][Pd:1][c:3]",
    reaction_class="oxidative_addition",
    evidence="literature", confidence=0.7,
    conditions={"oxidation_state_before": "0", "oxidation_state_after": "II",
                "ligands": "PPh3 (not represented)"})

TRANSMETALATION = ReactionTemplate(
    name="transmetalation",
    reaction_smarts="[Br:1][Pd:2][c:3].[OH:4][B:5]([OH:6])[c:7]"
                    ">>[c:3][Pd:2][c:7].[OH:4][B:5]([OH:6])[Br:1]",
    reaction_class="transmetalation",
    evidence="literature", confidence=0.7,
    conditions={"base": "required, not represented"})

REDUCTIVE_ELIMINATION = ReactionTemplate(
    name="reductive_elimination",
    reaction_smarts="[c:1][Pd:2][c:3]>>[c:1][c:3].[Pd:2]",
    reaction_class="reductive_elimination",
    evidence="literature", confidence=0.7,
    conditions={"oxidation_state_before": "II", "oxidation_state_after": "0"})


def inventory(*smiles):
    return atom_inventory([parse_molecule(s) for s in smiles])


# ==========================================================================
# The cycle runs
# ==========================================================================

def test_oxidative_addition_inserts_palladium_into_the_aryl_halide():
    out = ChemTransEngine([OXIDATIVE_ADDITION]).predict(
        [PD0, BROMOBENZENE], top_k=3)
    assert out
    assert out[0].validation.valid
    assert out[0].validation.atom_delta == {}
    assert sorted(m.formula for m in out[0].products) == ["C6H5BrPd"]


def test_transmetalation_swaps_the_halide_for_the_aryl_group():
    out = ChemTransEngine([TRANSMETALATION]).predict(
        [ARYL_PD_BROMIDE, PHENYLBORONIC_ACID], top_k=3)
    assert out
    assert out[0].validation.valid
    assert sorted(m.formula for m in out[0].products) == ["C12H10Pd", "H2BBrO2"]


def test_reductive_elimination_releases_the_product_and_the_catalyst():
    out = ChemTransEngine([REDUCTIVE_ELIMINATION]).predict([DIARYL_PD], top_k=3)
    assert out
    products = {m.canonical_smiles for m in out[0].products}
    assert parse_molecule(BIPHENYL).canonical_smiles in products
    assert parse_molecule(PD0).canonical_smiles in products


@pytest.mark.parametrize("step,left,right", [
    ("oxidative addition", (PD0, BROMOBENZENE), (ARYL_PD_BROMIDE,)),
    ("transmetalation", (ARYL_PD_BROMIDE, PHENYLBORONIC_ACID),
     (DIARYL_PD, BROMOBORONIC)),
    ("reductive elimination", (DIARYL_PD,), (BIPHENYL, PD0)),
])
def test_every_step_conserves_atoms(step, left, right):
    assert inventory(*left) == inventory(*right)


def test_the_net_reaction_balances_with_the_catalyst_cancelling():
    assert inventory(BROMOBENZENE, PHENYLBORONIC_ACID) == \
        inventory(BIPHENYL, BROMOBORONIC)


def test_the_catalyst_is_consumed_and_regenerated():
    """Unlike every other catalyst in this suite, palladium appears in the
    templates as a species rather than in `conditions` as a note."""
    assert "Pd" in OXIDATIVE_ADDITION.reaction_smarts
    assert "Pd" in REDUCTIVE_ELIMINATION.reaction_smarts
    consumed = ChemTransEngine([OXIDATIVE_ADDITION]).predict(
        [PD0, BROMOBENZENE], top_k=1)[0]
    assert all("Pd" in m.formula for m in consumed.products)
    released = ChemTransEngine([REDUCTIVE_ELIMINATION]).predict(
        [DIARYL_PD], top_k=1)[0]
    assert any(m.formula == "Pd" for m in released.products)


# ==========================================================================
# What is still missing
# ==========================================================================

def test_the_two_oxidation_states_of_palladium_are_distinguishable():
    """Pd(0) and Pd(II) are the whole mechanism, and formal charge cannot
    tell them apart -- both are an uncharged palladium atom. Oxidation
    states can, which is what `chemtrans.oxidation` was added for; the
    cycle is traced in tests/test_oxidation_states.py."""
    from chemtrans.oxidation import oxidation_states

    pd0 = Chem.MolFromSmiles(PD0)
    pd2 = Chem.MolFromSmiles(ARYL_PD_BROMIDE)
    metal = [a for a in pd2.GetAtoms() if a.GetSymbol() == "Pd"][0]
    # Formal charge: identical, and useless here.
    assert pd0.GetAtomWithIdx(0).GetFormalCharge() == 0
    assert metal.GetFormalCharge() == 0
    assert parse_molecule(PD0).formal_charge == \
        parse_molecule("Cl[Pd]Cl").formal_charge == 0

    # Oxidation state: the distinction the mechanism turns on.
    def palladium(smiles):
        return [a.state for a in oxidation_states(smiles) if a.symbol == "Pd"]
    assert palladium(PD0) == [0]
    assert palladium(ARYL_PD_BROMIDE) == [2]
    assert OXIDATIVE_ADDITION.conditions["oxidation_state_after"] == "II"


def test_a_single_prediction_still_has_no_notion_of_turnover():
    """Unchanged, and correctly so: one step is one step, and the metal is
    genuinely gone from the pool after it. Turnover is a property of a
    sequence, not of a prediction, which is why it lives in
    `chemtrans/catalysis.py` rather than on ProductPrediction."""
    out = ChemTransEngine([OXIDATIVE_ADDITION]).predict(
        [PD0, BROMOBENZENE], top_k=1)[0]
    assert not hasattr(out, "turnover_number")
    assert not hasattr(out, "catalytic")
    # Stoichiometrically the metal is simply gone from the pool.
    assert inventory(PD0, BROMOBENZENE) == inventory(ARYL_PD_BROMIDE)


def test_the_package_does_turn_the_cycle_over():
    """What `chemtrans/catalysis.py` adds: one palladium, handed in once
    and never topped up, carrying three couplings."""
    from chemtrans.catalysis import analyze_cycle, turn_over

    run = turn_over([OXIDATIVE_ADDITION, TRANSMETALATION,
                     REDUCTIVE_ELIMINATION],
                    {PD0: 1, BROMOBENZENE: 3, PHENYLBORONIC_ACID: 3}, turns=3)
    assert run.turns_completed == 3
    assert run.final_pool[PD0] == 1            # returned every time
    assert run.catalyst_intact
    assert analyze_cycle(list(run.history)).catalysts == (PD0,)


def test_the_ligands_that_decide_everything_are_absent():
    """A working catalyst is PdL2 or PdL4; the phosphine sets the rate and
    the selectivity. The templates use a bare metal atom."""
    assert OXIDATIVE_ADDITION.conditions["ligands"] == "PPh3 (not represented)"
    assert inventory(PD0) == {"Pd": 1}          # no phosphorus, no ligand
    assert parse_molecule(PD0).formula == "Pd"
    # And the base the transmetalation genuinely requires is a note as well.
    assert TRANSMETALATION.conditions["base"] == "required, not represented"
    assert "base" not in TRANSMETALATION.reaction_smarts


def test_nothing_says_the_three_steps_form_a_cycle():
    """As with the Krebs cycle: three independent templates, and the fact
    that they compose into a loop is something a reader supplies."""
    engine = ChemTransEngine([OXIDATIVE_ADDITION, TRANSMETALATION,
                              REDUCTIVE_ELIMINATION])
    assert len(engine.templates) == 3
    # Each fires on its own inputs and knows nothing of the others.
    assert engine.predict([PD0, BROMOBENZENE], top_k=1)
    assert engine.predict([DIARYL_PD], top_k=1)
    assert engine.predict([BROMOBENZENE, PHENYLBORONIC_ACID], top_k=1) == []


# ==========================================================================
# A second system: olefin metathesis
# ==========================================================================

def test_a_metal_carbene_is_representable():
    """Grubbs-type catalysis runs through a metal alkylidene. The M=C bond
    is writable, though the real catalyst's carbenes and phosphines are
    not."""
    carbene = parse_molecule("[Ru]=C")
    assert carbene.formula == "CH2Ru"
    bonds = [b.GetBondType() for b in Chem.MolFromSmiles("[Ru]=C").GetBonds()]
    assert Chem.BondType.DOUBLE in bonds


def test_olefin_metathesis_conserves_atoms():
    """Two propenes to ethene and 2-butene: the alkylidenes are swapped and
    every atom is accounted for."""
    assert inventory("CC=C", "CC=C") == inventory("C=C", "CC=CC")
    assert inventory("CC=C", "CC=C") == {"C": 6, "H": 12}
