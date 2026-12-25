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

# The reductant is written out. An earlier version left the hydride source
# implicit, so the two hydrogens of the product came from nowhere; the mass
# balance check now rejects that, and KETONE_REDUCTION_IMPLICIT_HYDRIDE below
# keeps it as a worked example.
KETONE_REDUCTION = ReactionTemplate(
    name="ketone_reduction",
    reaction_smarts="[C:1][C:2](=[O:3])[C:4].[H:5][H:6]"
                    ">>[C:1][C:2]([H:5])([O:3][H:6])[C:4]",
    reaction_class="reduction",
    reversible=True,
    reverse_smarts="[C:1][CH1:2]([OH:3])[C:4]>>[C:1][C:2](=[O:3])[C:4]",
    evidence="literature",
    confidence=0.5,
    notes="Stereochemistry is not modelled.",
)

KETONE_REDUCTION_IMPLICIT_HYDRIDE = ReactionTemplate(
    name="ketone_reduction_implicit_hydride",
    reaction_smarts="[C:1][C:2](=[O:3])[C:4]>>[C:1][CH1:2]([OH:3])[C:4]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.5,
    notes="Not usable: the hydride source is implicit, so the product's two "
          "hydrogens have no origin.",
)

IMINE_FORMATION = ReactionTemplate(
    name="imine_formation",
    reaction_smarts="[C:1]=[O:2].[NH2:3][C:4]>>[C:1]=[N:3][C:4].[OH2:2]",
    reaction_class="condensation",
    evidence="literature",
    confidence=0.5,
    notes="Schiff base. Acid catalysis and the carbinolamine step are absent.",
)

ACETAL_FORMATION = ReactionTemplate(
    name="acetal_formation",
    reaction_smarts="[C:1]=[O:2].[OH1:3][C:4].[OH1:5][C:6]"
                    ">>[C:1]([O:3][C:4])[O:5][C:6].[OH2:2]",
    reaction_class="protection",
    evidence="literature",
    confidence=0.5,
    notes="Both alcohol equivalents must be supplied; the hemiacetal is skipped.",
)

ALKENE_HYDROGENATION = ReactionTemplate(
    name="alkene_hydrogenation",
    # H2 must be given as [H][H]: the hydrogens have to be graph nodes for
    # the mapped hydrogens in this template to match anything.
    reaction_smarts="[C:1]=[C:2].[H:3][H:4]>>[H:3][C:1][C:2][H:4]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.6,
    notes="Catalyst and syn addition are not represented.",
)

ALKENE_BROMINATION = ReactionTemplate(
    name="alkene_bromination",
    reaction_smarts="[C:1]=[C:2].[Br:3][Br:4]>>[Br:3][C:1][C:2][Br:4]",
    reaction_class="addition",
    evidence="literature",
    confidence=0.6,
    notes="Anti addition via the bromonium ion is not modelled.",
)

MARKOVNIKOV_HYDRATION = ReactionTemplate(
    name="markovnikov_hydration",
    reaction_smarts="[CH2:1]=[C:2].[OH2:3]>>[CH3:1][C:2][OH:3]",
    reaction_class="addition",
    evidence="literature",
    confidence=0.5,
    notes="Regiochemistry is baked into the SMARTS, not derived.",
)

PRIMARY_ALCOHOL_OXIDATION = ReactionTemplate(
    name="primary_alcohol_oxidation",
    reaction_smarts="[CH2:1][OH:2]>>[CH1:1]=[O:2]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.5,
    notes="Stops at the aldehyde by construction; over-oxidation to the acid "
          "is a separate template, and the oxidant is not represented.",
)

FRIEDEL_CRAFTS_ACYLATION = ReactionTemplate(
    name="friedel_crafts_acylation",
    reaction_smarts="[cH:1].[C:2](=[O:3])[Cl]>>[c:1][C:2]=[O:3]",
    reaction_class="electrophilic_aromatic_substitution",
    evidence="literature",
    confidence=0.5,
    notes="Lewis acid is absent, and directing effects are not modelled.",
)

PEPTIDE_BOND_FORMATION = ReactionTemplate(
    name="peptide_bond_formation",
    reaction_smarts="[C:1](=[O:2])[OH:3].[NH2:4][C:5]>>[C:1](=[O:2])[NH:4][C:5].[OH2:3]",
    reaction_class="condensation",
    evidence="literature",
    confidence=0.4,
    notes="Same disconnection as amide formation. With two bifunctional amino "
          "acids it has no sense of which end should react.",
)

# --- Reactions of charged species -----------------------------------------
# These matter because they exercise charge conservation at a non-zero total.

SN2_CYANIDE = ReactionTemplate(
    name="sn2_cyanide_displacement",
    # The bromide leaves as an ion and is written out, so charge balances.
    reaction_smarts="[C:1][Br:2].[C-:3]#[N:4]>>[C:1][C+0:3]#[N:4].[Br-:2]",
    reaction_class="substitution",
    evidence="literature",
    confidence=0.6,
    notes="The product carbon must be given +0 explicitly, or RDKit carries "
          "the cyanide's negative charge into the nitrile.",
)

SAPONIFICATION = ReactionTemplate(
    name="saponification",
    reaction_smarts="[C:1](=[O:2])[O:3][C:4].[OH-:5]>>[C:1](=[O:2])[O-:5].[OH1:3][C:4]",
    reaction_class="hydrolysis",
    evidence="literature",
    confidence=0.6,
    notes="Irreversible in practice because the carboxylate is deprotonated.",
)

ACID_BASE_NEUTRALIZATION = ReactionTemplate(
    name="acid_base_neutralization",
    reaction_smarts="[C:1](=[O:2])[OH:3].[OH-:4]>>[C:1](=[O:2])[O-:3].[OH2+0:4]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.8,
    notes="The water oxygen needs +0 explicitly, or it stays hydroxide.",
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
        KETONE_REDUCTION, ["CC(C)=O", "[H][H]"], {"CC(C)O"},
        id="acetone->isopropanol",
    ),
    pytest.param(
        IMINE_FORMATION, ["CC=O", "CN"], {"CC=NC", "O"},
        id="acetaldehyde+methylamine->imine",
    ),
    pytest.param(
        ACETAL_FORMATION, ["CC=O", "CO", "CO"], {"COC(C)OC", "O"},
        id="acetaldehyde+2_methanol->dimethyl_acetal",
    ),
    pytest.param(
        ALKENE_HYDROGENATION, ["C=C", "[H][H]"], {"CC"},
        id="ethene+H2->ethane",
    ),
    pytest.param(
        ALKENE_BROMINATION, ["C=C", "BrBr"], {"BrCCBr"},
        id="ethene+Br2->1,2-dibromoethane",
    ),
    pytest.param(
        MARKOVNIKOV_HYDRATION, ["CC=C", "O"], {"CC(C)O"},
        id="propene+water->propan-2-ol",
    ),
    pytest.param(
        PRIMARY_ALCOHOL_OXIDATION, ["CCO"], {"CC=O"},
        id="ethanol->acetaldehyde",
    ),
    pytest.param(
        FRIEDEL_CRAFTS_ACYLATION, ["c1ccccc1", "CC(=O)Cl"], {"CC(=O)c1ccccc1"},
        id="benzene+acetyl_chloride->acetophenone",
    ),
    pytest.param(
        PEPTIDE_BOND_FORMATION, ["NCC(=O)O", "CC(N)C(=O)O"],
        {"CC(NC(=O)CN)C(=O)O", "O"},
        id="glycine+alanine->Gly-Ala",
    ),
    pytest.param(
        SN2_CYANIDE, ["CBr", "[C-]#N"], {"CC#N", "[Br-]"},
        id="bromomethane+cyanide->acetonitrile+bromide",
    ),
    pytest.param(
        SAPONIFICATION, ["CC(=O)OCC", "[OH-]"], {"CC(=O)[O-]", "CCO"},
        id="ethyl_acetate+hydroxide->acetate+ethanol",
    ),
    pytest.param(
        ACID_BASE_NEUTRALIZATION, ["CC(=O)O", "[OH-]"], {"CC(=O)[O-]", "O"},
        id="acetic_acid+hydroxide->acetate+water",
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
# Charge conservation
# --------------------------------------------------------------------------

@pytest.mark.parametrize(
    "template,reactants,charge",
    [
        pytest.param(SN2_CYANIDE, ["CBr", "[C-]#N"], -1, id="sn2_cyanide"),
        pytest.param(SAPONIFICATION, ["CC(=O)OCC", "[OH-]"], -1, id="saponification"),
        pytest.param(ACID_BASE_NEUTRALIZATION, ["CC(=O)O", "[OH-]"], -1,
                     id="neutralization"),
        pytest.param(FISCHER_ESTERIFICATION, ["CC(=O)O", "CCO"], 0, id="neutral_case"),
    ],
)
def test_ionic_reactions_conserve_charge(template, reactants, charge):
    """Charge is carried across the arrow, at a non-zero total where the
    reaction involves ions."""
    engine = ChemTransEngine([template])
    for prediction in engine.predict(reactants):
        assert prediction.validation.net_charge == charge
        assert prediction.validation.checks["charge_conserved"] is True
        assert prediction.validation.valid


def test_dropped_counter_ion_is_caught():
    """A template that looks reasonable but lets the bromide vanish.

    Displacing bromide with cyanide is correct chemistry, but if the leaving
    group is not written out the product set goes from -1 to 0. Nothing about
    the remaining species is malformed -- acetonitrile sanitizes perfectly --
    so only the charge check can catch this.
    """
    incomplete = ReactionTemplate(
        name="sn2_cyanide_dropping_the_bromide",
        reaction_smarts="[C:1][Br].[C-:3]#[N:4]>>[C:1][C+0:3]#[N:4]",
        evidence="hypothesis",
        confidence=0.1,
    )
    prediction = ChemTransEngine([incomplete]).predict(["CBr", "[C-]#N"])[0]

    assert [m.canonical_smiles for m in prediction.products] == ["CC#N"]
    assert prediction.validation.checks["rdkit_parse_and_sanitize"] is True
    assert prediction.validation.checks["charge_conserved"] is False
    assert not prediction.validation.valid
    assert prediction.validation.net_charge == 0
    assert any("+1" in e for e in prediction.validation.errors)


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


def test_implicit_hydride_source_is_caught_by_the_mass_balance_check():
    """A reduction whose reductant is not written produces two hydrogens
    from nothing. The template's own notes used to admit this in prose; the
    check now makes it machine-visible."""
    engine = ChemTransEngine([KETONE_REDUCTION_IMPLICIT_HYDRIDE])
    prediction = engine.predict(["CC(C)=O"], top_k=1)[0]
    report = prediction.validation
    assert not report.valid
    assert report.atom_delta == {"H": 2}
    assert report.checks["no_atoms_created"] is False
    assert any("no reactant supplied" in e for e in report.errors)


def test_the_balanced_reduction_passes():
    """With H2 written out, the same transformation conserves mass."""
    engine = ChemTransEngine([KETONE_REDUCTION])
    prediction = engine.predict(["CC(C)=O", "[H][H]"], top_k=1)[0]
    assert prediction.validation.valid
    assert prediction.validation.atom_delta == {}
    assert {m.canonical_smiles for m in prediction.products} == {"CC(C)O"}
