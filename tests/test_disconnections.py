"""Retrosynthetic disconnections, and the round trip that checks them.

A disconnection is a planning rule: applied to a template's product it gives
back the reactants that would have made it. It is **not** a claim that the
reaction runs backwards -- that is `reversible` with `reverse_smarts`, and
the two fields are mutually exclusive, which `ReactionTemplate` enforces.

The oracle here is a round trip. For every template carrying a
`disconnection_smarts`, run the forward reaction on a curated input, apply
the disconnection to the single product, and require the forward reactants
back. A disconnection that returns something else is wrong in a way no
validator sees: both sides balance, both sanitize, and the route is simply
untrue. `DISCONNECTION_DECOY` is a version that fails exactly this way, and
the suite asserts the oracle catches it -- a round trip that cannot fail
checks nothing.

Only single-product templates carry a disconnection. The rule then consumes
the target alone and the forward step it records is balanced. A template
that also writes water needs that water in the frontier, which is what a
reverse of arity 2 does and why `fischer_esterification` has one.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, library
from chemtrans.chemistry import execute_reaction, parse_molecule
from chemtrans.models import ReactionTemplate

#: template -> the forward input whose product the disconnection must undo.
FORWARD_INPUTS = {
    "primary_alcohol_oxidation": ["CCO"],
    "aldehyde_oxidation": ["CC=O", "O"],
    "friedel_crafts_acylation": ["c1ccccc1", "CC(=O)Cl"],
    "williamson_ether": ["CCO", "CBr"],
    "alkene_bromination": ["C=C", "BrBr"],
    "markovnikov_hydration": ["CC=C", "O"],
    "n_methylation": ["CN", "CI"],
    "suzuki_coupling": ["c1ccccc1B(O)O", "Brc1ccccc1"],
    "diels_alder": ["C=CC=C", "C=C"],
    "cumene_alkylation": ["c1ccccc1", "C=CC"],
    "grignard_addition": ["C[Mg]Br", "CC=O"],
    "michael_addition": ["C=CC=O", "[C-]#N"],
    "aldose_reduction_to_alditol":
        ["OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O", "[H][H]"],
    "kiliani_cyanohydrin":
        ["OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O", "C#N"],
}

DISCONNECTING = [t for t in library.all_templates() if t.disconnection_smarts]

#: A disconnection that round-trips to the wrong thing: an aryl ketone taken
#: back to the arene and a carboxylic acid, which is the Friedel-Crafts
#: acylation's product disconnected as if it were an ester's. Balanced,
#: sanitizing, and a route that would not work.
DISCONNECTION_DECOY = ReactionTemplate(
    name="friedel_crafts_acylation_to_the_acid",
    reaction_smarts="[cH:1].[C:2](=[O:3])[Cl]>>[c:1][C:2]=[O:3]",
    reaction_class="electrophilic_aromatic_substitution",
    evidence="literature",
    confidence=0.5,
    disconnection_smarts="[c:1][C:2]=[O:3]>>[cH:1].[C:2](=[O:3])[OH]",
    notes="Not usable: an acid does not acylate an arene without being "
          "activated first, so the route this plans does not run.",
)


def canonical(molecules):
    return sorted(m.canonical_smiles for m in molecules)


def forward_product(template, reactants):
    """The single product the forward template gives, as a list."""
    out = ChemTransEngine([template]).predict(reactants, top_k=1)
    assert out, f"{template.name} did not fire on {reactants}"
    assert len(out[0].products) == 1, \
        f"{template.name} is not single-product: {canonical(out[0].products)}"
    return out[0].products


def round_trip(template, reactants):
    """Every reactant set the disconnection gives back from the product."""
    product = forward_product(template, reactants)
    sets = execute_reaction(template.disconnection_smarts, product,
                            max_products=50)
    return [canonical(s) for s in sets]


# ==========================================================================
# The round trip
# ==========================================================================

@pytest.mark.parametrize("template", DISCONNECTING,
                         ids=[t.name for t in DISCONNECTING])
def test_every_disconnection_gives_back_the_forward_reactants(template):
    """The oracle. A disconnection that returns anything else plans a route
    that does not run, and nothing downstream would notice."""
    reactants = FORWARD_INPUTS[template.name]
    want = canonical([parse_molecule(s) for s in reactants])

    assert want in round_trip(template, reactants), \
        f"{template.name} does not round-trip to {want}"


def test_the_round_trip_catches_a_disconnection_that_lies():
    """Control against itself. The decoy differs from the shipped template
    by one atom -- an acid where the acyl chloride belongs -- and the same
    oracle that passes the shipped one must reject it."""
    shipped = library.template("friedel_crafts_acylation")
    reactants = FORWARD_INPUTS["friedel_crafts_acylation"]
    want = canonical([parse_molecule(s) for s in reactants])

    assert want in round_trip(shipped, reactants)
    assert want not in round_trip(DISCONNECTION_DECOY, reactants)
    # And it fails by returning something, not by failing to fire: the
    # decoy's products are well-formed, which is why no validator sees it.
    assert round_trip(DISCONNECTION_DECOY, reactants) == \
        [["CC(=O)O", "c1ccccc1"]]


def test_every_disconnection_has_a_forward_input_recorded():
    """A disconnection with no input here would ship unexercised."""
    assert {t.name for t in DISCONNECTING} == set(FORWARD_INPUTS)


# ==========================================================================
# What a disconnection is, and is not
# ==========================================================================

def test_a_template_carries_a_reverse_or_a_disconnection_never_both():
    """Enforced in the model, because the search would otherwise try the
    same expansion twice under two different meanings."""
    for t in library.all_templates():
        assert not (t.reverse_smarts and t.disconnection_smarts), t.name

    with pytest.raises(ValueError, match="not both"):
        ReactionTemplate(
            name="both",
            reaction_smarts="[C:1]=[C:2]>>[C:1][C:2]",
            reversible=True,
            reverse_smarts="[C:1][C:2]>>[C:1]=[C:2]",
            disconnection_smarts="[C:1][C:2]>>[C:1]=[C:2]",
        )


def test_a_disconnection_may_not_consume_more_than_the_target():
    """Arity 1, checked at registration. A wider rule needs the forward
    template's other products in the frontier, which is a reverse."""
    wide = ReactionTemplate(
        name="two_molecule_disconnection",
        reaction_smarts="[C:1](=[O:2])[OH:3].[OH1:4][C:5]"
                        ">>[C:1](=[O:2])[O:4][C:5].[OH2:3]",
        disconnection_smarts="[C:1](=[O:2])[O:4][C:5].[OH2:3]"
                             ">>[C:1](=[O:2])[OH:3].[OH1:4][C:5]",
    )
    with pytest.raises(ValueError, match="must consume one molecule"):
        ChemTransEngine([wide])


def test_a_disconnection_does_not_make_the_template_reversible():
    """The claim a disconnection does not make. `reversible` is a chemical
    statement -- whether a hydrogen store recharges turns on it -- and
    disconnecting aspirin does not mean aspirin reverts."""
    for t in DISCONNECTING:
        assert not t.reversible, t.name


def test_a_route_through_a_disconnection_says_which_step_was_planned():
    """The warning is part of the result. A caller reading a route must be
    able to tell a reaction that reverses from a plan that does not."""
    engine = ChemTransEngine([library.template("friedel_crafts_acylation")])
    routes = engine.synthesize(
        starting_materials=["c1ccccc1", "CC(=O)Cl"],
        target="CC(=O)c1ccccc1",
        max_steps=2,
    )

    assert routes
    assert [s.rule for s in routes[0].steps] == ["disconnection"]
    planned = [w for w in routes[0].warnings
               if "retrosynthetic disconnection" in w]
    assert len(planned) == 1
    assert "friedel_crafts_acylation" in planned[0]


def test_a_route_through_a_reverse_is_not_marked_as_planned():
    """The control: an equilibrium carries no disconnection warning, so the
    warning above means something."""
    engine = ChemTransEngine([library.template("fischer_esterification")])
    routes = engine.synthesize(
        starting_materials=["CC(=O)O", "CCO"],
        target="CCOC(C)=O",
        max_steps=2,
    )

    assert routes
    assert [s.rule for s in routes[0].steps] == ["reverse"]
    assert not [w for w in routes[0].warnings
                if "retrosynthetic disconnection" in w]


# ==========================================================================
# What this changed for the search
# ==========================================================================

@pytest.mark.parametrize("target,starting_materials", [
    ("CC(=O)c1ccccc1", ["c1ccccc1", "CC(=O)Cl"]),
    ("BrCCBr", ["C=C", "BrBr"]),
    ("C1=CCCCC1", ["C=CC=C", "C=C"]),
    ("c1ccc(-c2ccccc2)cc1", ["c1ccccc1B(O)O", "Brc1ccccc1"]),
    ("OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)CO",
     ["OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O", "[H][H]"]),
], ids=["acetophenone", "dibromoethane", "cyclohexene", "biphenyl",
        "sorbitol"])
def test_targets_the_search_could_not_reach_before(target, starting_materials):
    """Each of these returned no route when retrosynthesis was gated on
    `reversible`, while the forward template made the target happily."""
    engine = ChemTransEngine(library.templates_for(["all"]))

    routes = engine.synthesize(starting_materials, target, max_steps=2)

    assert routes, f"no route to {target}"
    assert routes[0].complete


# ==========================================================================
# aldehyde_oxidation
# ==========================================================================

def test_acetic_acid_from_ethanol_is_a_two_step_backward_route():
    """The target FINDINGS recorded as unreachable: `aldehyde_oxidation` wrote
    one product and had no backward rule, so the search stopped one step
    short of acetaldehyde."""
    engine = ChemTransEngine([library.template("primary_alcohol_oxidation"),
                              library.template("aldehyde_oxidation")])
    routes = engine.synthesize(starting_materials=["CCO", "O"],
                               target="CC(=O)O", max_steps=3)

    assert routes
    assert [s.template_name for s in routes[0].steps] == \
        ["primary_alcohol_oxidation", "aldehyde_oxidation"]
    assert {s.rule for s in routes[0].steps} == {"disconnection"}


def test_the_aldehyde_oxidation_disconnection_needs_a_carbon_on_the_acid():
    """Control first: acetic acid disconnects. Formic acid carries no carbon,
    so there is no aldehyde `aldehyde_oxidation` would have made it from."""
    template = library.template("aldehyde_oxidation")
    acetic = execute_reaction(template.disconnection_smarts,
                              [parse_molecule("CC(=O)O")], max_products=50)
    formic = execute_reaction(template.disconnection_smarts,
                              [parse_molecule("OC=O")], max_products=50)

    assert acetic
    assert formic == []
