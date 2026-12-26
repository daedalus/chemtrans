"""Treating resonance forms of one species as one molecule.

The first thing these tests establish is how narrow the problem really
is. Canonical SMILES already collapses resonance related by symmetry --
carboxylate, nitro, allyl -- because those alternatives are the same graph
with the atoms relabelled. Only asymmetric resonance, where the forms are
genuinely different graphs, needs anything doing. Three cases in common
chemistry: the enolate, the charge-separated amide, and thiocyanate.

The second thing they establish is the line this must not cross.
Resonance is not tautomerism: acetone and prop-1-en-2-ol differ by where a
hydrogen sits, which makes them two compounds, not two drawings.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate, explore
from chemtrans.chemistry import parse_molecule
from chemtrans.resonance import (
    canonical_resonance,
    resonance_forms,
    same_resonance_system,
    unify,
)


def canonical(smiles: str) -> str:
    return parse_molecule(smiles).canonical_smiles


# ==========================================================================
# How much of this canonical SMILES already handles
# ==========================================================================

@pytest.mark.parametrize("first,second,what", [
    ("CC(=O)[O-]", "CC([O-])=O", "carboxylate"),
    ("C[N+](=O)[O-]", "C[N+]([O-])=O", "nitromethane"),
    ("C=C[CH2+]", "[CH2+]C=C", "allyl cation"),
    ("[O-][N+]([O-])=O", "O=[N+]([O-])[O-]", "nitrate"),
])
def test_symmetric_resonance_needs_no_help(first, second, what):
    """Worth pinning, because these are the examples everyone reaches for
    and none of them is the problem: the alternatives are one graph with
    the atoms relabelled, so plain canonical SMILES already agrees."""
    assert canonical(first) == canonical(second), what
    assert same_resonance_system(first, second)


@pytest.mark.parametrize("first,second,what", [
    ("CC(=O)[CH2-]", "CC([O-])=C", "enolate"),
    ("CC(=O)N", "CC([O-])=[NH2+]", "amide, charge-separated"),
    ("[S-]C#N", "S=C=[N-]", "thiocyanate"),
])
def test_asymmetric_resonance_is_the_real_case(first, second, what):
    """These are genuinely different graphs for one species, so canonical
    SMILES disagrees and something has to reconcile them."""
    assert canonical(first) != canonical(second), what
    assert same_resonance_system(first, second)
    assert canonical_resonance(first) == canonical_resonance(second)


# ==========================================================================
# The line: resonance is not tautomerism
# ==========================================================================

@pytest.mark.parametrize("first,second,what", [
    ("CC(C)=O", "C=C(C)O", "acetone and prop-1-en-2-ol: a hydrogen moved"),
    ("CC(N)=O", "CC(O)=N", "acetamide and its imidic acid"),
])
def test_tautomers_are_not_merged(first, second, what):
    """Two compounds that interconvert, not two drawings of one. Merging
    them would be a worse error than leaving resonance forms apart."""
    assert not same_resonance_system(first, second), what


@pytest.mark.parametrize("first,second,what", [
    ("CC(=O)[O-]", "CC(=O)O", "acetate and acetic acid differ by a proton"),
    ("CCO", "CC=O", "different compounds entirely"),
    ("[N-]=[N+]=N", "[N-]=[N+]=[N-]", "neutral and anionic azide"),
])
def test_different_species_are_not_merged(first, second, what):
    assert not same_resonance_system(first, second), what


# ==========================================================================
# What the representative is, and is not
# ==========================================================================

def test_the_representative_is_deterministic():
    for _ in range(3):
        assert canonical_resonance("CC(=O)[CH2-]") == "C=C(C)[O-]"


def test_the_representative_is_not_a_claim_about_which_form_matters():
    """It is the lexicographic minimum, nothing more. For hydrazoic acid
    that selects a charge-separated structure no chemist would draw
    first, which is fine -- canonicalization needs determinism, not
    chemical judgement -- but it would be wrong to read the answer as
    naming the major contributor."""
    representative = canonical_resonance("[N-]=[N+]=N")
    forms = resonance_forms("[N-]=[N+]=N").forms
    assert representative == min(forms)
    assert len(forms) > 1
    assert representative != canonical("[N-]=[N+]=N")


def test_forms_are_reported_alongside_the_representative():
    result = resonance_forms("CC(=O)[CH2-]")
    assert set(result.forms) == {"C=C(C)[O-]", "[CH2-]C(C)=O"}
    assert result.canonical in result.forms
    assert not result.truncated


# ==========================================================================
# Bounds and robustness
# ==========================================================================

def test_a_truncated_enumeration_falls_back_rather_than_guessing():
    """A minimum over an arbitrary subset of the forms would depend on
    generation order, which is the one thing a canonical form may not do.
    So the enumeration says it stopped early and falls back to the plain
    canonical SMILES, which unifies nothing but is at least stable."""
    result = resonance_forms("[CH2-]C=CC=CC=CC=CC=CC=C", max_structures=2)
    assert result.truncated
    assert result.canonical == canonical("[CH2-]C=CC=CC=CC=CC=CC=C")
    assert "generation order" in result.note


def test_a_molecule_rdkit_enumerates_nothing_for_is_still_answered():
    """RDKit's supplier returns an empty set for some inputs. Answering
    "no forms" for a molecule that plainly exists would be worse than
    useless, so the molecule is its own form."""
    result = resonance_forms("[N-][N+]#N")
    assert result.forms
    assert result.canonical == canonical("[N-][N+]#N")


def test_max_structures_must_be_positive():
    with pytest.raises(ValueError):
        resonance_forms("CC(=O)[CH2-]", max_structures=0)


def test_unify_collapses_a_list_preserving_order():
    collapsed = unify(["CC(=O)[CH2-]", "CC([O-])=C", "O", "CC(=O)[O-]"])
    assert len(collapsed) == 3
    assert collapsed[0] == canonical_resonance("CC(=O)[CH2-]")


# ==========================================================================
# Discovery
# ==========================================================================

ENOLATE_FORMATION = ReactionTemplate(
    name="enolate_formation",
    reaction_smarts="[CH3:1][C:2](=[O:3])[C:4].[OH-:5]"
                    ">>[CH2-:1][C:2](=[O:3])[C:4].[OH2+0:5]",
    reaction_class="deprotonation", evidence="literature", confidence=0.5)


def test_discovery_can_recognise_a_known_molecule_drawn_differently():
    """The payoff. The catalogue records one enolate form, the template
    emits the other, and they are the same anion. Without unification the
    finding is reported as new."""
    engine = ChemTransEngine([ENOLATE_FORMATION])
    substrates = ["CC(C)=O", "[OH-]"]
    catalogue = ["C=C(C)[O-]", "O"]          # the other drawing

    plain = explore(engine, substrates, max_reactants=2, known=catalogue)
    assert [d.novel for d in plain] == [True]        # wrong, and silently so

    unified = explore(engine, substrates, max_reactants=2, known=catalogue,
                      unify_resonance=True)
    assert [d.novel for d in unified] == [False]


def test_unification_is_off_by_default():
    """Enumerating forms costs time per molecule and most libraries never
    emit the asymmetric cases, so callers opt in."""
    engine = ChemTransEngine([ENOLATE_FORMATION])
    default = explore(engine, ["CC(C)=O", "[OH-]"], max_reactants=2,
                      known=["C=C(C)[O-]", "O"])
    assert default[0].novel is True


def test_identity_collapses_resonance_variants_only_when_asked():
    engine = ChemTransEngine([ENOLATE_FORMATION])
    found = explore(engine, ["CC(C)=O", "[OH-]"], max_reactants=2)
    discovery = found[0]
    assert discovery.identity() == discovery.key
    assert discovery.identity(unify_resonance=True) != discovery.key
