"""Reversible templates, and the round trip that checks them.

`reversible` with `reverse_smarts` is a chemical claim -- the reaction runs
backwards -- and the reverse is also the rule `synthesize` expands through.
Both meanings are checked by one oracle here. For every template carrying a
`reverse_smarts`, run the forward reaction on a curated input, apply the
reverse to the products, and require the curated precursors back. A reverse
that returns something else either misclaims an equilibrium or plans a
route that does not run, and no validator downstream sees either.

What "the precursors back" allows is per template: a reverse may decline to
carry a small molecule, which the FORWARD_INPUTS table records alongside
the input (the esterification's reverse does not write the water back, and
`ketone_reduction`'s does not carry the hydrogen it consumed). A reverse
that dropped anything heavier than that would still pass this oracle, which
is why each template's library comment says in words what is not carried.

`REVERSE_DECOY` is a reverse that returns the wrong thing: one atom off, as
the disconnection decoy is. Balanced enough to sanitize, wrong enough that
the route it plans does not run, and the suite asserts the oracle catches
it -- a round trip that cannot fail checks nothing.
"""
import itertools

import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import execute_reaction, parse_molecule
from chemtrans.models import ReactionTemplate

#: template -> (the forward input whose product the reverse must undo, the
#: precursors that must come back). None means the forward input itself.
FORWARD_INPUTS = {
    "acetal_formation": (["CC=O", "CO", "CO"], None),
    "aconitase_dehydration": (["OC(CC(=O)O)(CC(=O)O)C(=O)O"], None),
    "active_ester_aminolysis": (["CC(=O)ON1C(=O)CCC1=O", "CN"], None),
    "aldol_addition": (["CC=O", "CC(C)=O"], None),
    "aldose_ketose_isomerization": (["O=CC(O)COP(=O)(O)O"], None),
    "alkane_isomerization": (["CCCC"], None),
    "alkylcarbonic_acid_formation": (["O=C=O", "CO"], None),
    "ammonium_carbamate_formation": (["N", "N", "O=C=O"], None),
    "ammonium_carboxylate_formation": (["CC(=O)O", "CN"], None),
    "benzene_sulfonation": (["c1ccccc1", "OS(=O)(=O)O"], None),
    "bicarbonate_acidification": (["OC([O-])=O", "[H+]"], None),
    "birkeland_eyde_arc": (["N#N", "O=O"], None),
    "boudouard": (["O=C=O", "[C]"], None),
    "carbamate_dehydration": (["[NH2]C(=O)[O-]", "[NH4+]"], None),
    "carbamic_acid_formation": (["O=C=O", "CN"], None),
    "carbonic_acid_formation": (["O=C=O", "O"], None),
    "co2_hydrogenation_to_formic_acid": (["O=C=O", "[H][H]"], None),
    "dialkyl_carbonate_formation": (["O=C=O", "CO", "CO"], None),
    "enolate_formation": (["CC(C)=O", "[OH-]"], ["CC(C)=O"]),
    "ammine_complexation": (["N", "[Cu+2]"], None),
    "fischer_esterification": (["CC(=O)O", "CCO"], None),
    "fischer_glycosidation": (["OC1C(O)C(O)C(O)C(CO)O1", "CO"], None),
    "fumarase": (["O=C(O)C=CC(=O)O", "O"], None),
    "glycosylamine_formation": (["OC1C(O)C(O)C(O)C(CO)O1", "CN"], None),
    "haber_reversible": (["N#N", "[H][H]", "[H][H]", "[H][H]"], None),
    "helium_isotope_charge_transfer": (["[3He+]", "[4He]"], None),
    "hemiacetal_formation": (["CC=O", "CO"], None),
    "hydroxysteroid_17beta_dehydrogenase": (["CCC(=O)CC", "[H][H]"], ["CCC(=O)CC"]),
    "imine_formation": (["CC=O", "CN"], None),
    "iron_steam_oxidation": (["[Fe]", "O"], None),
    "ketone_reduction": (["CCC(=O)CC", "[H][H]"], ["CCC(=O)CC"]),
    "kolbe_schmitt_carboxylation": (["O=C=O", "[O-]c1ccccc1"], None),
    "magnesium_hydride_formation": (["[Mg]", "[H][H]"], None),
    "maillard_schiff_base": (["O=CC(O)CO", "CN"], None),
    "methanol_synthesis": (["[C-]#[O+]", "[H][H]", "[H][H]"], None),
    "mond_carbonylation": (["[Ni]", "[C-]#[O+]", "[C-]#[O+]", "[C-]#[O+]", "[C-]#[O+]"], None),
    "mtbe_etherification": (["CC(C)=C", "CO"], None),
    "paraffin_dehydrogenation": (["CCC"], None),
    "phenol_deprotonation": (["Oc1ccccc1", "[OH-]"], ["Oc1ccccc1"]),
    "phosphoglycerate_kinase": (["O=C(O)C(O)COP(=O)(O)O", "OP(=O)(O)OP(=O)(O)OP(=O)(O)O"], None),
    "primary_imine_formation": (["CC=O", "N"], None),
    "pyranose_ring_opening": (["OC1OCCCC1"], None),
    "ribose_phosphate_isomerase": (["O=CC(O)C(O)C(O)COP(=O)(O)O"], None),
    "ribulose_phosphate_epimerase":
        (["OCC(=O)[C@@H](O)[C@H](O)COP(=O)(O)O"], None),
    "silver_sulfide_cyanidation": (["[Ag]S[Ag]", "[C-]#N", "[C-]#N", "[C-]#N", "[C-]#N"], None),
    "so2_catalytic_oxidation": (["O=S=O", "O=S=O", "O=O"], None),
    "toluene_hydrogenation": (["Cc1ccccc1", "[H][H]", "[H][H]", "[H][H]"], None),
    "triose_phosphate_isomerase": (["O=CC(O)COP(=O)(O)O"], None),
    "water_gas_shift": (["[C-]#[O+]", "O"], None),
}

REVERSING = [t for t in library.all_templates() if t.reverse_smarts]

#: A reverse that round-trips to the wrong thing: the imine taken back to
#: the carbonyl and an alcohol, one atom off from the amine that was there.
#: A route planned through it asks for methanol where methylamine belongs.
REVERSE_DECOY = ReactionTemplate(
    name="imine_formation_from_the_alcohol",
    reaction_smarts="[C:1]=[O:2].[NH2:3][C:4]>>[C:1]=[N:3][C:4].[OH2:2]",
    reversible=True,
    reverse_smarts="[C:1]=[N:3][C:4]>>[C:1]=[O].[OH1:3][C:4]",
    notes="Not usable: the nitrogen has nowhere to go, so the precursor "
          "this names was never a reactant of the forward reaction.",
)


def canonical(molecules):
    return sorted(m.canonical_smiles for m in molecules)


def round_trip(template, reactants):
    """Every precursor set the reverse gives back from the products.

    The forward's products are fed to the reverse in every order, which is
    what the search's own subset choice does with the frontier.
    """
    out = ChemTransEngine([template]).predict(reactants, top_k=1)
    assert out, f"{template.name} did not fire on {reactants}"
    products = out[0].products
    assert products, f"{template.name} fired without products"
    reverse = template.reverse_smarts
    assert reverse
    engine = ChemTransEngine([template])
    arity = engine._reverse_arity[template.name]
    sets = []
    for consumed in itertools.permutations(products, arity):
        sets.extend(execute_reaction(reverse, list(consumed),
                                     max_products=50))
    return [canonical(s) for s in sets]


# ==========================================================================
# The round trip
# ==========================================================================

@pytest.mark.parametrize("template", REVERSING,
                         ids=[t.name for t in REVERSING])
def test_every_reverse_gives_back_the_forward_reactants(template):
    """The oracle. A reverse that returns anything else either misclaims an
    equilibrium or plans a route that does not run, and nothing downstream
    would notice."""
    forward_input, expected = FORWARD_INPUTS[template.name]
    want = canonical([parse_molecule(s) for s in (expected or forward_input)])

    assert want in round_trip(template, forward_input), \
        f"{template.name} does not round-trip to {want}"


def test_the_round_trip_catches_a_reverse_that_lies():
    """Control against itself. The decoy differs from the shipped imine
    reverse by one atom -- an oxygen where the nitrogen belongs -- and the
    same oracle that passes the shipped one must reject it."""
    shipped = library.template("imine_formation")
    forward_input, _ = FORWARD_INPUTS["imine_formation"]
    want = canonical([parse_molecule(s) for s in forward_input])

    assert want in round_trip(shipped, forward_input)
    assert want not in round_trip(REVERSE_DECOY, forward_input)
    # And it fails by returning something, not by failing to fire: the
    # decoy's precursors are well-formed, which is why no validator sees it.
    assert round_trip(REVERSE_DECOY, forward_input) == [["CC=O", "CO"]]


def test_every_reverse_has_a_forward_input_recorded():
    """A reverse with no input here would ship unexercised."""
    assert {t.name for t in REVERSING} == set(FORWARD_INPUTS)


# ==========================================================================
# What the search is allowed to do with a reverse
# ==========================================================================

@pytest.mark.parametrize("template", REVERSING,
                         ids=[t.name for t in REVERSING])
def test_every_reverse_stays_within_the_arity_bound(template):
    """A reverse wider than the bound is silently skipped by `synthesize`,
    which would make `reversible` a claim the search never uses."""
    engine = ChemTransEngine([template])
    arity = engine._reverse_arity[template.name]

    assert 1 <= arity <= engine.MAX_REVERSE_ARITY


def test_a_reverse_does_not_make_the_template_a_disconnection():
    """The two fields are mutually exclusive, enforced in the model; a
    template carrying both would be expanded twice under two meanings."""
    for t in REVERSING:
        assert t.reversible, t.name
        assert not t.disconnection_smarts, t.name
