"""Catalyst turnover: the species that comes back.

A catalyst is consumed in one step and regenerated in a later one, so one
palladium atom carries thousands of couplings. `predict` spends it like any
reagent, and three templates spelling out a Suzuki cycle looked like three
unrelated reactions -- nothing recorded that the palladium released by the
third step is the palladium taken by the first.

These tests cover the bookkeeping that names the catalyst, the run that
actually threads one catalyst through many passes, and -- at the end -- the
reason a turnover number from any of it would be fiction.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans.catalysis import (
    CycleStep,
    analyze_cycle,
    turn_over,
    turnover_number,
)
from chemtrans.models import ReactionTemplate

PD0 = "[Pd]"
BROMOBENZENE = "Brc1ccccc1"
BORONIC_ACID = "OB(O)c1ccccc1"
BIPHENYL = "c1ccc(-c2ccccc2)cc1"

OXIDATIVE_ADDITION = ReactionTemplate(
    name="oxidative_addition",
    reaction_smarts="[Pd:1].[Br:2][c:3]>>[Br:2][Pd:1][c:3]",
    notes="Ar-Br adds across Pd(0).",
)
TRANSMETALATION = ReactionTemplate(
    name="transmetalation",
    reaction_smarts="[Br:1][Pd:2][c:3].[OH:4][B:5]([OH:6])[c:7]"
                    ">>[c:3][Pd:2][c:7].[OH:4][B:5]([OH:6])[Br:1]",
    notes="Aryl transfers from boron to palladium.",
)
REDUCTIVE_ELIMINATION = ReactionTemplate(
    name="reductive_elimination",
    reaction_smarts="[c:1][Pd:2][c:3]>>[c:1][c:3].[Pd:2]",
    notes="C-C bond forms and Pd(0) is released.",
)
SUZUKI_CYCLE = [OXIDATIVE_ADDITION, TRANSMETALATION, REDUCTIVE_ELIMINATION]


# ==========================================================================
# One catalyst, many passes
# ==========================================================================

@pytest.mark.parametrize("turns", [1, 2, 3, 5])
def test_one_palladium_serves_every_turn(turns):
    """The point of the whole module. A single Pd is handed in once and is
    never topped up, and the pool yields one biphenyl per turn."""
    run = turn_over(SUZUKI_CYCLE,
                    {PD0: 1, BROMOBENZENE: turns, BORONIC_ACID: turns},
                    turns=turns)
    assert run.turns_completed == turns
    assert run.stalled_at is None
    assert run.final_pool[BIPHENYL] == turns
    assert run.final_pool[PD0] == 1           # not consumed, not multiplied
    assert run.catalyst_intact


def test_the_catalyst_ends_exactly_as_it_began():
    run = turn_over(SUZUKI_CYCLE,
                    {PD0: 1, BROMOBENZENE: 4, BORONIC_ACID: 4}, turns=4)
    assert run.recovered == {PD0: 0}          # net change of zero
    assert run.initial_pool[PD0] == run.final_pool[PD0] == 1


def test_substrate_is_spent_while_the_catalyst_is_not():
    """The asymmetry that makes it a catalyst."""
    run = turn_over(SUZUKI_CYCLE,
                    {PD0: 1, BROMOBENZENE: 3, BORONIC_ACID: 3}, turns=3)
    assert BROMOBENZENE not in run.final_pool   # spent
    assert BORONIC_ACID not in run.final_pool   # spent
    assert run.final_pool[PD0] == 1             # returned


def test_no_intermediate_is_left_behind():
    """Every organopalladium made during a turn is used up within it."""
    run = turn_over(SUZUKI_CYCLE,
                    {PD0: 1, BROMOBENZENE: 2, BORONIC_ACID: 2}, turns=2)
    assert not any("Pd" in s and s != PD0 for s in run.final_pool)


# ==========================================================================
# Naming the catalyst
# ==========================================================================

def test_catalyst_and_intermediates_are_told_apart():
    """Both net to zero over a pass, so the count cannot separate them.
    The order can: a catalyst is taken before it is returned, an
    intermediate is made before it is used."""
    run = turn_over(SUZUKI_CYCLE,
                    {PD0: 1, BROMOBENZENE: 1, BORONIC_ACID: 1}, turns=1)
    report = analyze_cycle(list(run.history))
    assert report.catalysts == (PD0,)
    assert len(report.intermediates) == 2
    assert all("Pd" in s for s in report.intermediates)
    assert report.is_catalytic


def test_the_catalyst_is_absent_from_the_net_equation():
    run = turn_over(SUZUKI_CYCLE,
                    {PD0: 1, BROMOBENZENE: 3, BORONIC_ACID: 3}, turns=3)
    report = analyze_cycle(list(run.history))
    assert PD0 not in report.net_consumed
    assert PD0 not in report.net_produced
    assert report.net_consumed == {BROMOBENZENE: 3, BORONIC_ACID: 3}
    assert report.net_produced[BIPHENYL] == 3


def test_the_labels_depend_on_the_steps_being_in_order():
    """Stated as a limitation and tested as one rather than left implicit.

    Rotating the cycle so it starts mid-mechanism makes an intermediate
    look like the catalyst, because the rule is about which side a species
    appears on first. The sequence has to be in mechanistic order for the
    labels to mean anything.
    """
    ordered = [
        CycleStep(reactants=(PD0, "ArBr"), products=("ArPdBr",)),
        CycleStep(reactants=("ArPdBr",), products=("Ar2",) + (PD0,)),
    ]
    assert analyze_cycle(ordered).catalysts == (PD0,)
    rotated = list(reversed(ordered))
    assert analyze_cycle(rotated).catalysts == ("ArPdBr",)
    assert PD0 in analyze_cycle(rotated).intermediates


# ==========================================================================
# What is not a catalyst
# ==========================================================================

def test_a_sacrificial_reagent_is_not_called_a_catalyst():
    """The distinction that matters. A species on both sides that does not
    return to its starting amount is consumed overall -- a reagent, not a
    catalyst -- and saying otherwise would be the whole error."""
    steps = [
        CycleStep(reactants=("ox", "ox", "sub"), products=("red", "prod")),
        CycleStep(reactants=("red",), products=("ox",)),
    ]
    report = analyze_cycle(steps)
    assert "ox" in report.sacrificial
    assert "ox" not in report.catalysts
    assert report.net_consumed["ox"] == 1
    assert any("sacrificial reagent rather than a catalyst" in w
               for w in report.warnings)


def test_a_sequence_with_nothing_regenerated_is_not_catalytic():
    steps = [CycleStep(reactants=("a", "b"), products=("c",))]
    report = analyze_cycle(steps)
    assert report.catalysts == ()
    assert not report.is_catalytic
    assert any("A catalyst has to come back" in w for w in report.warnings)


def test_a_stoichiometric_run_reports_nothing_turned_over():
    single = [ReactionTemplate(
        name="esterification",
        reaction_smarts="[CX3:1](=[O:2])[OX2H:3].[OX2H:4][CH3:5]"
                        ">>[CX3:1](=[O:2])[O:4][CH3:5].[OH2:3]",
    )]
    run = turn_over(single, {"CC(=O)O": 1, "CO": 1}, turns=1)
    assert run.turns_completed == 1
    assert run.recovered == {}
    assert any("nothing here turned over" in w for w in run.warnings)


# ==========================================================================
# Running out
# ==========================================================================

def test_a_short_pool_stalls_and_says_where():
    run = turn_over(SUZUKI_CYCLE,
                    {PD0: 1, BROMOBENZENE: 1, BORONIC_ACID: 1}, turns=5)
    assert run.turns_completed == 1
    assert run.turns_requested == 5
    assert run.stalled_at == "oxidative_addition"
    assert any("rolled back" in w for w in run.warnings)


def test_a_partial_turn_is_rolled_back():
    """A half-finished turn would strand an intermediate in the pool and
    make the catalyst look consumed. The pool reflects whole turns only."""
    run = turn_over(SUZUKI_CYCLE,
                    {PD0: 1, BROMOBENZENE: 2, BORONIC_ACID: 1}, turns=2)
    assert run.turns_completed == 1
    assert run.stalled_at == "transmetalation"   # Pd was taken, then undone
    assert run.final_pool[PD0] == 1              # not stranded as ArPdBr
    assert run.catalyst_intact
    assert run.final_pool[BROMOBENZENE] == 1     # the spare is still there


def test_running_a_cycle_with_no_catalyst_at_all_stalls_immediately():
    run = turn_over(SUZUKI_CYCLE,
                    {BROMOBENZENE: 2, BORONIC_ACID: 2}, turns=2)
    assert run.turns_completed == 0
    assert run.stalled_at == "oxidative_addition"
    assert run.final_pool == {BORONIC_ACID: 2, BROMOBENZENE: 2}


# ==========================================================================
# Arguments
# ==========================================================================

@pytest.mark.parametrize("bad", [0, -1])
def test_turns_must_be_positive(bad):
    with pytest.raises(ValueError, match="turns must be positive"):
        turn_over(SUZUKI_CYCLE, {PD0: 1}, turns=bad)


def test_an_empty_cycle_is_rejected():
    with pytest.raises(ValueError, match="at least one step"):
        turn_over([], {PD0: 1})


def test_a_negative_pool_count_is_rejected():
    with pytest.raises(ValueError, match="must not be negative"):
        turn_over(SUZUKI_CYCLE, {PD0: -1})


def test_a_pool_may_be_given_as_a_list():
    run = turn_over(SUZUKI_CYCLE, [PD0, BROMOBENZENE, BORONIC_ACID], turns=1)
    assert run.turns_completed == 1


def test_a_run_serializes():
    data = turn_over(SUZUKI_CYCLE,
                     {PD0: 1, BROMOBENZENE: 1, BORONIC_ACID: 1}).to_dict()
    assert data["turns_completed"] == 1
    assert data["catalyst_intact"] is True
    assert len(data["history"]) == 3


# ==========================================================================
# The boundary
# ==========================================================================

def test_turnover_number_is_arithmetic_on_measurements():
    """Included to make the point that it is an input. Nothing here
    predicts either amount."""
    assert turnover_number(0.05, 0.001) == 50.0
    with pytest.raises(ValueError, match="catalyst_amount must be positive"):
        turnover_number(1.0, 0.0)
    with pytest.raises(ValueError, match="must not be negative"):
        turnover_number(-1.0, 1.0)


def test_deactivation_is_not_modelled_and_says_so():
    """The honest limit, and the reason a TON from a run would be fiction.

    What ends a real cycle is the catalyst dying -- palladium black, ligand
    loss, poisoning. None of that exists here, so the cycle keeps closing
    until the substrate runs out, and the turn count is whatever was asked
    for.
    """
    run = turn_over(SUZUKI_CYCLE,
                    {PD0: 1, BROMOBENZENE: 50, BORONIC_ACID: 50}, turns=50)
    assert run.turns_completed == 50          # nothing stopped it
    assert run.catalyst_intact                # the metal never degrades
    assert any("deactivation" in l for l in run.limitations)
    assert any("not a prediction" in l for l in run.limitations)
    assert any("no turnover frequency" in l for l in run.limitations)


def test_no_rate_is_claimed():
    run = turn_over(SUZUKI_CYCLE,
                    {PD0: 1, BROMOBENZENE: 1, BORONIC_ACID: 1})
    assert not hasattr(run, "turnover_frequency")
    assert not hasattr(run, "rate_determining_step")
