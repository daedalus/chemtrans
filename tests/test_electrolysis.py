"""Electrolysis of water: a reaction whose reagent is a voltage.

    2 H2O  ->  2 H2 + O2        E_cell = -1.23 V, dG > 0

Every other reaction in this suite is driven by a reagent. This one is driven
by an electrical potential across two electrodes, and it runs uphill: it
consumes energy continuously and stops the moment the current does. Neither
the potential nor the electrodes have any representation in a reaction SMARTS.

The half-reactions are worse than unrepresented, they are unrepresentable:

    anode     2 H2O  ->  O2 + 4 H+ + 4 e-
    cathode   2 H2O + 2 e-  ->  H2 + 2 OH-

A free electron has no SMILES. It is not an atom, so there is nothing to write
between the brackets, and the tests below confirm RDKit rejects every spelling.

What makes this case worth keeping is the consequence. Write a half-reaction
anyway, leaving the electrons out because you cannot express them, and the
charge check added for `validate_molecules` catches it -- and the size of the
charge error is exactly the number of electrons you were unable to write.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate
from chemtrans.chemistry import atom_inventory, parse_molecule


# --------------------------------------------------------------------------
# A free electron cannot be written down
# --------------------------------------------------------------------------

@pytest.mark.parametrize("spelling", ["[e-]", "e", "[e]", "[E-]"])
def test_an_electron_has_no_smiles(spelling):
    """SMILES describes atoms and bonds. An electron is neither."""
    with pytest.raises(ValueError, match="Invalid or unsupported SMILES"):
        parse_molecule(spelling)


def test_the_ions_themselves_are_representable():
    """Everything in the half-reactions except the electrons is fine, which
    is what makes the gap easy to miss."""
    assert parse_molecule("[H+]").formal_charge == 1
    assert parse_molecule("[OH-]").formal_charge == -1
    assert parse_molecule("O=O").formula == "O2"


def test_dioxygen_ground_state_is_not_captured():
    """Ground-state O2 is a triplet diradical. Both the closed-shell `O=O`
    and the diradical `[O][O]` parse to the same formula, and the engine has
    no way to prefer the correct one or to notice the difference."""
    assert parse_molecule("O=O").formula == "O2"
    assert parse_molecule("[O][O]").formula == "O2"
    assert parse_molecule("O=O").canonical_smiles != parse_molecule("[O][O]").canonical_smiles


# --------------------------------------------------------------------------
# The overall reaction
# --------------------------------------------------------------------------

WATER_ELECTROLYSIS = ReactionTemplate(
    name="water_electrolysis",
    # The hydrogens are created unmapped: water's are implicit and cannot be
    # carried across. Only the two oxygens are tracked.
    reaction_smarts="[OH2:1].[OH2:2]>>[O+0:1]=[O+0:2].[H][H].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.5,
    notes="Net cell reaction. Requires at least 1.23 V plus overpotential; "
          "no potential, electrode or electrolyte is represented.",
)


def test_overall_reaction():
    """2 H2O -> 2 H2 + O2."""
    engine = ChemTransEngine([WATER_ELECTROLYSIS])
    predictions = engine.predict(["O", "O"])
    assert predictions
    assert sorted(m.formula for m in predictions[0].products) == ["H2", "H2", "O2"]


def test_overall_reaction_balances_and_conserves_charge():
    engine = ChemTransEngine([WATER_ELECTROLYSIS])
    prediction = engine.predict(["O", "O"])[0]
    assert prediction.validation.net_charge == 0
    assert prediction.validation.checks["charge_conserved"] is True
    assert prediction.validation.valid

    left = atom_inventory([parse_molecule("O"), parse_molecule("O")])
    right = atom_inventory([parse_molecule(s) for s in ["[H][H]", "[H][H]", "O=O"]])
    assert left == right == {"H": 4, "O": 2}


def test_engine_cannot_tell_uphill_from_downhill():
    """This reaction does not happen on its own: dG is positive and it needs
    a sustained 1.23 V or more. The engine reports it exactly as it reports
    a spontaneous one -- same shape of result, same kind of confidence score,
    no thermodynamic claim either way.

    Energetics are simply outside what a graph transformation can express.
    """
    engine = ChemTransEngine([WATER_ELECTROLYSIS])
    prediction = engine.predict(["O", "O"])[0]
    assert prediction.validation.valid
    assert prediction.conditions == {}
    assert 0.0 <= prediction.confidence <= 1.0
    # The only caveat attached is the generic one.
    assert any("hypothesis" in w for w in prediction.warnings)


# --------------------------------------------------------------------------
# Half-reactions: the charge check counts the missing electrons
# --------------------------------------------------------------------------

ANODE_WITHOUT_ELECTRONS = ReactionTemplate(
    name="anode_half_reaction_missing_electrons",
    # Should be 2 H2O -> O2 + 4 H+ + 4 e-
    reaction_smarts="[OH2:1].[OH2:2]>>[O+0:1]=[O+0:2].[H+].[H+].[H+].[H+]",
    reaction_class="oxidation",
    evidence="hypothesis",
    confidence=0.1,
    notes="Not usable: the four electrons cannot be written.",
)

CATHODE_WITHOUT_ELECTRONS = ReactionTemplate(
    name="cathode_half_reaction_missing_electrons",
    # Should be 2 H2O + 2 e- -> H2 + 2 OH-
    reaction_smarts="[OH2:1].[OH2:2]>>[H][H].[OH-:1].[OH-:2]",
    reaction_class="reduction",
    evidence="hypothesis",
    confidence=0.1,
    notes="Not usable: the two electrons cannot be written.",
)


@pytest.mark.parametrize(
    "template,net_charge,electrons",
    [
        pytest.param(ANODE_WITHOUT_ELECTRONS, 4, 4, id="anode_4_electrons"),
        pytest.param(CATHODE_WITHOUT_ELECTRONS, -2, 2, id="cathode_2_electrons"),
    ],
)
def test_half_reaction_without_electrons_is_rejected(template, net_charge, electrons):
    """A half-reaction is not charge-balanced without its electrons, so the
    charge check rejects it -- and the magnitude of the imbalance is exactly
    the electron count of that half-reaction.

    The anode half-reaction is short four electrons and comes out at +4; the
    cathode one is short two and comes out at -2. Every species present
    sanitizes cleanly, so nothing else would have caught this.
    """
    prediction = ChemTransEngine([template]).predict(["O", "O"])[0]

    assert prediction.validation.checks["rdkit_parse_and_sanitize"] is True
    assert prediction.validation.checks["charge_conserved"] is False
    assert not prediction.validation.valid
    assert prediction.validation.net_charge == net_charge
    assert abs(net_charge - 0) == electrons


def test_the_two_half_reactions_would_cancel():
    """Doubling the cathode and adding the anode gives the overall reaction,
    with the electrons cancelling. The engine cannot perform that sum: it has
    no concept of combining half-reactions, and the electrons it would cancel
    cannot be written in the first place. Here the arithmetic is done on the
    reported charges instead.
    """
    anode = ChemTransEngine([ANODE_WITHOUT_ELECTRONS]).predict(["O", "O"])[0]
    cathode = ChemTransEngine([CATHODE_WITHOUT_ELECTRONS]).predict(["O", "O"])[0]

    # 4 e- released at the anode, 2 e- consumed per cathode half-reaction.
    assert anode.validation.net_charge == 4
    assert cathode.validation.net_charge == -2
    assert anode.validation.net_charge + 2 * cathode.validation.net_charge == 0

    # And the balanced overall reaction does pass, because nothing is missing.
    overall = ChemTransEngine([WATER_ELECTROLYSIS]).predict(["O", "O"])[0]
    assert overall.validation.valid
