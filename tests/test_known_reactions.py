"""Engine checks against well-known textbook reactions.

Every template here is a curated reaction SMARTS for a reaction any
undergraduate organic text covers, and every expected product was confirmed
against RDKit rather than asserted from memory.

What these tests establish is that the engine applies a curated template to
the right atoms and returns the right connectivity. What they deliberately do
NOT establish is that any of these transformations would work as written in a
flask: no conditions, stoichiometry, selectivity, protecting-group strategy or
yield is modelled, and `evidence="literature"` here refers to the
transformation being textbook, not to a specific validated procedure. The
final tests in this file pin down that gap rather than paper over it.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate


# --------------------------------------------------------------------------
# Curated templates
# --------------------------------------------------------------------------

FISCHER_ESTERIFICATION = ReactionTemplate(
    name="fischer_esterification",
    reaction_smarts="[C:1](=[O:2])[OH:3].[OH1:4][C:5]>>[C:1](=[O:2])[O:4][C:5].[OH2:3]",
    reaction_class="condensation",
    reversible=True,
    # The acid's hydroxyl oxygen is not carried back: a retrosynthetic
    # disconnection says which bond breaks, not where every atom came from.
    reverse_smarts="[C:1](=[O:2])[O:3][C:4]>>[C:1](=[O:2])[OH].[OH:3][C:4]",
    evidence="literature",
    confidence=0.6,
    notes="Acid-catalysed and reversible; driven by removing water.",
)

AMIDE_FORMATION = ReactionTemplate(
    name="amide_formation",
    reaction_smarts="[C:1](=[O:2])[OH:3].[NH2:4][C:5]>>[C:1](=[O:2])[NH:4][C:5].[OH2:3]",
    reaction_class="condensation",
    evidence="literature",
    confidence=0.5,
    notes="Direct thermal condensation is poor; real routes activate the acid.",
)

DIELS_ALDER = ReactionTemplate(
    name="diels_alder",
    reaction_smarts="[C:1]=[C:2][C:3]=[C:4].[C:5]=[C:6]>>[C:1]1[C:2]=[C:3][C:4][C:6][C:5]1",
    reaction_class="cycloaddition",
    evidence="literature",
    confidence=0.6,
    notes="[4+2]. The s-cis requirement and electronic activation are not modelled.",
)

WILLIAMSON_ETHER = ReactionTemplate(
    name="williamson_ether",
    # The halide leaving group is intentionally unmapped: it does not appear
    # in the products, and mapping it would make RDKit warn on every call.
    reaction_smarts="[C:1][OH1:2].[C:3][Br,I,Cl]>>[C:1][O:2][C:3]",
    reaction_class="substitution",
    evidence="literature",
    confidence=0.5,
    notes="SN2: needs the alkoxide, and fails on hindered/tertiary halides.",
)

SUZUKI_COUPLING = ReactionTemplate(
    name="suzuki_coupling",
    reaction_smarts="[c:1][B]([OH])[OH].[c:2][Br,I]>>[c:1][c:2]",
    reaction_class="cross_coupling",
    evidence="literature",
    confidence=0.6,
    notes="Pd-catalysed; catalyst, ligand and base are not represented.",
)

ESTER_HYDROLYSIS = ReactionTemplate(
    name="ester_hydrolysis",
    reaction_smarts="[C:1](=[O:2])[O:3][C:4].[OH2:5]>>[C:1](=[O:2])[OH:5].[OH1:3][C:4]",
    reaction_class="hydrolysis",
    evidence="literature",
    confidence=0.6,
)

KETONE_REDUCTION = ReactionTemplate(
    name="ketone_reduction",
    reaction_smarts="[C:1][C:2](=[O:3])[C:4]>>[C:1][CH1:2]([OH:3])[C:4]",
    reaction_class="reduction",
    reversible=True,
    reverse_smarts="[C:1][CH1:2]([OH:3])[C:4]>>[C:1][C:2](=[O:3])[C:4]",
    evidence="literature",
    confidence=0.5,
    notes="Hydride source is implicit; stereochemistry is not modelled.",
)


# --------------------------------------------------------------------------
# Forward enumeration
# --------------------------------------------------------------------------

# (template, reactants, expected product set as canonical SMILES)
KNOWN_REACTIONS = [
    pytest.param(
        FISCHER_ESTERIFICATION, ["CC(=O)O", "CCO"], {"CCOC(C)=O", "O"},
        id="acetic_acid+ethanol->ethyl_acetate",
    ),
    pytest.param(
        AMIDE_FORMATION, ["CC(=O)O", "CN"], {"CNC(C)=O", "O"},
        id="acetic_acid+methylamine->N-methylacetamide",
    ),
    pytest.param(
        DIELS_ALDER, ["C=CC=C", "C=C"], {"C1=CCCCC1"},
        id="butadiene+ethene->cyclohexene",
    ),
    pytest.param(
        WILLIAMSON_ETHER, ["CCO", "CI"], {"CCOC"},
        id="ethanol+iodomethane->ethyl_methyl_ether",
    ),
    pytest.param(
        SUZUKI_COUPLING, ["c1ccccc1B(O)O", "Brc1ccccc1"], {"c1ccc(-c2ccccc2)cc1"},
        id="phenylboronic_acid+bromobenzene->biphenyl",
    ),
    pytest.param(
        ESTER_HYDROLYSIS, ["CC(=O)OCC", "O"], {"CC(=O)O", "CCO"},
        id="ethyl_acetate+water->acetic_acid+ethanol",
    ),
    pytest.param(
        KETONE_REDUCTION, ["CC(C)=O"], {"CC(C)O"},
        id="acetone->isopropanol",
    ),
]


@pytest.mark.parametrize("template,reactants,expected", KNOWN_REACTIONS)
def test_known_reaction_products(template, reactants, expected):
    engine = ChemTransEngine([template])
    predictions = engine.predict(reactants)
    assert predictions, f"{template.name} produced no products from {reactants}"
    product_sets = [
        {m.canonical_smiles for m in p.products} for p in predictions
    ]
    assert expected in product_sets, (
        f"{template.name}: expected {expected}, got {product_sets}"
    )


@pytest.mark.parametrize("template,reactants,expected", KNOWN_REACTIONS)
def test_known_reaction_products_validate(template, reactants, expected):
    """Products parse and sanitize cleanly, and carry the hypothesis warning."""
    engine = ChemTransEngine([template])
    for prediction in engine.predict(reactants):
        assert prediction.validation is not None
        assert prediction.validation.valid
        assert prediction.evidence == "literature"
        assert any("hypothesis" in w for w in prediction.warnings)


def test_esterification_byproduct_is_water():
    """The condensation template accounts for the water it expels."""
    engine = ChemTransEngine([FISCHER_ESTERIFICATION])
    products = {
        m.canonical_smiles
        for p in engine.predict(["CC(=O)O", "CCO"])
        for m in p.products
    }
    assert "O" in products


def test_wrong_arity_is_rejected_not_guessed():
    """A two-reactant template given one reactant yields nothing."""
    engine = ChemTransEngine([FISCHER_ESTERIFICATION])
    assert engine.predict(["CC(=O)O"]) == []


# --------------------------------------------------------------------------
# Retrosynthesis
# --------------------------------------------------------------------------

def test_retro_one_step_two_fragment_disconnection():
    """Ethyl acetate disconnects to acetic acid + ethanol, and BOTH fragments
    must be resolved before the route counts as complete.

    This is the case specs/Retrosynthesis.tla checks as `RouteComplete`.
    """
    engine = ChemTransEngine([FISCHER_ESTERIFICATION])
    routes = engine.synthesize(
        starting_materials=["CC(=O)O", "CCO"],
        target="CCOC(C)=O",
        max_steps=3,
    )
    assert routes
    route = routes[0]
    assert route.complete
    assert len(route.steps) == 1
    assert route.steps[0].template_name == "fischer_esterification"
    assert {m.canonical_smiles for m in route.steps[0].reactants} == {"CC(=O)O", "CCO"}
    assert {m.canonical_smiles for m in route.starting_materials} == {"CC(=O)O", "CCO"}


def test_retro_two_step_route_is_ordered_forwards():
    """Isopropyl acetate from acetic acid and acetone.

    Reduce the ketone, then esterify. The steps must come back in forward
    (synthesis) order, not in the order the backward search discovered them.
    """
    engine = ChemTransEngine([FISCHER_ESTERIFICATION, KETONE_REDUCTION])
    routes = engine.synthesize(
        starting_materials=["CC(=O)O", "CC(C)=O"],
        target="CC(=O)OC(C)C",
        max_steps=3,
    )
    assert routes
    route = routes[0]
    assert route.complete
    assert [s.template_name for s in route.steps] == [
        "ketone_reduction",
        "fischer_esterification",
    ]
    # Forward order: the reduction's product is consumed by the esterification.
    assert {m.canonical_smiles for m in route.steps[0].products} == {"CC(C)O"}
    assert "CC(C)O" in {m.canonical_smiles for m in route.steps[1].reactants}
    # Score is the product of the per-step confidences.
    assert route.score == pytest.approx(0.5 * 0.6)


def test_retro_respects_max_steps():
    """The two-step target is unreachable within one disconnection."""
    engine = ChemTransEngine([FISCHER_ESTERIFICATION, KETONE_REDUCTION])
    assert engine.synthesize(
        starting_materials=["CC(=O)O", "CC(C)=O"],
        target="CC(=O)OC(C)C",
        max_steps=1,
    ) == []


def test_retro_unreachable_target_returns_nothing():
    """No route is invented for a target the templates cannot reach."""
    engine = ChemTransEngine([FISCHER_ESTERIFICATION, KETONE_REDUCTION])
    assert engine.synthesize(
        starting_materials=["CC(=O)O", "CCO"],
        target="c1ccccc1",
        max_steps=3,
    ) == []


def test_irreversible_template_is_not_used_backwards():
    """A template without curated reverse_smarts never drives a disconnection."""
    assert not DIELS_ALDER.reversible
    engine = ChemTransEngine([DIELS_ALDER])
    assert engine.synthesize(
        starting_materials=["C=CC=C", "C=C"],
        target="C1=CCCCC1",
        max_steps=3,
    ) == []


# --------------------------------------------------------------------------
# analyze()
# --------------------------------------------------------------------------

def test_analyze_matches_a_known_product():
    engine = ChemTransEngine([FISCHER_ESTERIFICATION])
    report = engine.analyze(["CC(=O)O", "CCO"], "CCOC(C)=O")
    assert report["matched"]
    assert [m["template_name"] for m in report["matches"]] == ["fischer_esterification"]
    assert report["limitations"]


def test_analyze_reports_no_match_without_claiming_impossibility():
    engine = ChemTransEngine([FISCHER_ESTERIFICATION])
    report = engine.analyze(["CC(=O)O", "CCO"], "c1ccccc1")
    assert not report["matched"]
    assert any("impossible" in note for note in report["limitations"])


# --------------------------------------------------------------------------
# Documented limitations
#
# These tests exist to pin the gap between a graph match and real chemistry.
# If a future change makes one of them fail, the engine has started making a
# chemical claim it cannot support, and the README's scope section is wrong.
# --------------------------------------------------------------------------

def test_regioselectivity_is_not_modelled():
    """An unsymmetric diol esterifies at both hydroxyls, with nothing to
    choose between them. A real procedure would need protecting groups."""
    engine = ChemTransEngine([FISCHER_ESTERIFICATION])
    products = {
        m.canonical_smiles
        for p in engine.predict(["CC(=O)O", "CC(O)CO"], top_k=20)
        for m in p.products
        if m.atom_count > 3
    }
    assert products == {"CC(=O)OC(C)CO", "CC(=O)OCC(C)O"}


def test_graph_match_does_not_imply_feasibility():
    """The Diels-Alder template fires on ethene, the textbook example of a
    dienophile too unactivated to react under normal conditions. The engine
    returns it with a confidence score, not a verdict."""
    engine = ChemTransEngine([DIELS_ALDER])
    predictions = engine.predict(["C=CC=C", "C=C"])
    assert predictions
    assert predictions[0].confidence < 1.0
    assert any("hypothesis" in w for w in predictions[0].warnings)


def test_conditions_are_never_invented():
    """No template gains conditions it was not given."""
    engine = ChemTransEngine([FISCHER_ESTERIFICATION])
    for prediction in engine.predict(["CC(=O)O", "CCO"]):
        assert prediction.conditions == {}
