"""The Maillard reaction: the two steps that are single graph edits.

    1 Schiff base      aldose + primary amine -> aldosylamine + H2O
    2 Amadori          aldosylamine -> 1-amino-1-deoxy-2-ketose

That is where this family stops, and the stopping point is the interesting
part. Everything a cook means by "the Maillard reaction" -- the browning,
the roast aroma, the crust -- happens *after* the Amadori product, through
retro-aldol fragmentation, dehydration to dicarbonyls, Strecker degradation
of amino acids and finally polymerization to melanoidins, which are not one
compound and have no structure to write. None of that is a template
application, so none of it is here.

What this family adds, over the condensations already in the suite:

- **Selectivity by construction.** `imine_formation` matches any aldehyde or
  ketone.
  These two require the alpha-hydroxy carbon of a reducing sugar, so
  acetaldehyde and acetone do not fire. That is a SMARTS restriction a
  curator wrote, not chemistry the engine derived.
- **A rearrangement, not a condensation.** Step 2 changes no formula at
  all: it moves one hydrogen and swaps which carbon bears the oxygen. The
  mass-balance check cannot distinguish it from doing nothing.
- **A failure mode no validator catches.** The first version of step 1
  mapped the sugar's alpha-hydroxy carbon in the reactants and left it out
  of the products. RDKit then truncates the sugar to a two-heavy-atom
  fragment, and because atoms *going missing* is a warning rather than an
  error (`validate_molecules`, and deliberately so), validation still
  reports the result valid. The last test pins that.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate, library, template
from chemtrans.chemistry import atom_inventory, parse_molecule

# Open-chain D-glucose, without stereochemistry: the ring form is what
# actually sits in solution, and the equilibrium between them is not
# modelled here.
GLUCOSE = "OCC(O)C(O)C(O)C(O)C=O"
GLYCINE = "NCC(=O)O"
METHYLAMINE = "CN"                 # stands in for a lysine side chain
GLUCOSYLAMINE = "CN=CC(O)C(O)C(O)C(O)CO"          # the Schiff base
AMADORI_PRODUCT = "CNCC(=O)C(O)C(O)C(O)CO"
WATER = "O"

SCHIFF_BASE = template("maillard_schiff_base")
AMADORI = template("amadori_rearrangement")


def inventory(*smiles):
    return atom_inventory([parse_molecule(s) for s in smiles])


def products_of(reaction_template, reactants):
    out = ChemTransEngine([reaction_template]).predict(reactants, top_k=5)
    assert out, f"{reaction_template.name} matched nothing on {reactants}"
    return out


# ==========================================================================
# Bookkeeping: both steps, and the net
# ==========================================================================

@pytest.mark.parametrize("step,left,right", [
    ("1 Schiff base", (GLUCOSE, METHYLAMINE), (GLUCOSYLAMINE, WATER)),
    ("2 Amadori", (GLUCOSYLAMINE,), (AMADORI_PRODUCT,)),
])
def test_every_step_conserves_atoms(step, left, right):
    assert inventory(*left) == inventory(*right)


def test_the_amadori_rearrangement_changes_no_formula():
    """An isomerization: same atoms, different connectivity. Mass balance
    is satisfied by a template that does nothing at all, which is why the
    tests below assert the product rather than the formula."""
    before = parse_molecule(GLUCOSYLAMINE)
    after = parse_molecule(AMADORI_PRODUCT)
    assert before.formula == after.formula
    assert before.canonical_smiles != after.canonical_smiles


# ==========================================================================
# The steps run
# ==========================================================================

def test_glucose_and_an_amine_give_the_schiff_base():
    products = {m.canonical_smiles
                for p in products_of(SCHIFF_BASE, [GLUCOSE, METHYLAMINE])
                for m in p.products}
    assert parse_molecule(GLUCOSYLAMINE).canonical_smiles in products
    assert parse_molecule(WATER).canonical_smiles in products


def test_an_amino_acid_works_the_same_way():
    """Glycine's amine is the nucleophile; its carboxyl is a spectator here
    and only matters downstream, in the Strecker degradation this family
    does not reach."""
    products = {m.canonical_smiles
                for p in products_of(SCHIFF_BASE, [GLUCOSE, GLYCINE])
                for m in p.products}
    assert parse_molecule("O=C(O)CN=CC(O)C(O)C(O)C(O)CO").canonical_smiles \
        in products


def test_the_amadori_rearrangement_moves_the_carbonyl_to_c2():
    products = {m.canonical_smiles
                for p in products_of(AMADORI, [GLUCOSYLAMINE])
                for m in p.products}
    assert parse_molecule(AMADORI_PRODUCT).canonical_smiles in products


def test_both_steps_run_back_to_back():
    """The family as a sequence: sugar and amine in, ketosamine out."""
    engine = ChemTransEngine(library.group("maillard"))
    first = {m.canonical_smiles for p in engine.predict([GLUCOSE, METHYLAMINE],
                                                        top_k=5)
             for m in p.products}
    assert parse_molecule(GLUCOSYLAMINE).canonical_smiles in first

    second = {m.canonical_smiles for p in engine.predict([GLUCOSYLAMINE],
                                                         top_k=5)
              for m in p.products}
    assert parse_molecule(AMADORI_PRODUCT).canonical_smiles in second


# ==========================================================================
# What the templates refuse, and why
# ==========================================================================

@pytest.mark.parametrize("carbonyl", ["CC=O", "CC(C)=O", "CC(=O)O"])
def test_a_non_sugar_carbonyl_does_not_fire(carbonyl):
    """Control first: glucose fires. Acetaldehyde, acetone and acetic acid
    have no alpha-hydroxy carbon, so the SMARTS does not match -- a
    restriction the curator wrote into the pattern, not selectivity the
    engine worked out."""
    assert products_of(SCHIFF_BASE, [GLUCOSE, METHYLAMINE])
    assert ChemTransEngine([SCHIFF_BASE]).predict([carbonyl, METHYLAMINE]) == []


def test_imine_formation_fires_where_this_template_will_not():
    """The general template in the organic set matches any aldehyde or
    ketone, acetaldehyde's included, and refuses an acid's carbonyl. Both
    templates ship: this one is narrower still, and neither knows which is
    right."""
    general = ChemTransEngine([library.template("imine_formation")])
    assert general.predict(["CC=O", METHYLAMINE], top_k=5)
    assert general.predict(["CC(=O)O", METHYLAMINE], top_k=5) == []


def test_dropping_the_sugar_tail_truncates_it_and_still_validates():
    """The version written first, kept here as the worked example.

    Mapping the alpha-hydroxy carbon in the reactants and omitting it from
    the products makes RDKit discard the rest of the sugar: glucose plus
    methylamine gives a two-heavy-atom fragment instead of the Schiff base.
    Atoms going missing is a warning, not an error, so `valid` stays true
    and only the warning text says five carbons and five oxygens left. It
    is not in `library.DECOYS` for exactly that reason -- a decoy must name
    a check that comes back False, and no check does.
    """
    truncating = ReactionTemplate(
        name="maillard_schiff_base_dropped_tail",
        reaction_smarts="[CH1:1](=[O:2])[CH1:3][OH:4].[NH2:5][C:6]"
                        ">>[CH1:1]=[N:5][C:6].[OH2:2]",
        evidence="hypothesis",
        confidence=0.1,
    )
    prediction = products_of(truncating, [GLUCOSE, METHYLAMINE])[0]

    smiles = {m.canonical_smiles for m in prediction.products}
    assert parse_molecule(GLUCOSYLAMINE).canonical_smiles not in smiles
    assert prediction.validation.valid                      # not rejected
    assert prediction.validation.checks["atoms_conserved"] is False
    assert prediction.validation.checks["no_atoms_created"] is True
    assert any("unaccounted for" in w for w in prediction.validation.warnings)

    # The control: the shipped template carries the tail through and loses
    # nothing, so the warning above is about the template and not the check.
    sound = products_of(SCHIFF_BASE, [GLUCOSE, METHYLAMINE])[0]
    assert sound.validation.valid
    assert sound.validation.checks["atoms_conserved"] is True
    assert sound.validation.warnings == []
