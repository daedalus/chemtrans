"""The shipped template library, and the reactions recorded against it.

The package used to ship no templates: they all lived in test modules, so
using the engine meant importing from `tests/` or writing your own. These
tests cover the library that replaced that, and the most important one is
`test_every_known_reaction_still_reproduces` -- it replays every recorded
reaction, so the catalogue is checked rather than merely asserted.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate, explore, library
from chemtrans.library import (
    KNOWN_REACTIONS,
    KnownReaction,
    default_engine,
    known_molecules,
    reactions_for,
    standard_templates,
)


def test_the_library_is_not_empty_and_loads():
    templates = standard_templates()
    assert len(templates) >= 15
    assert all(isinstance(t, ReactionTemplate) for t in templates)
    assert len(default_engine().templates) == len(templates)


def test_every_template_registers():
    """Registration parses the SMARTS, so this proves every shipped
    template is at least well-formed."""
    for template in standard_templates():
        ChemTransEngine([template])          # raises if unparseable


# ==========================================================================
# The catalogue checks itself
# ==========================================================================

@pytest.mark.parametrize(
    "reaction", KNOWN_REACTIONS,
    ids=[f"{r.template_name}:{'+'.join(r.reactants)}" for r in KNOWN_REACTIONS])
def test_every_known_reaction_still_reproduces(reaction: KnownReaction):
    """Replay the catalogue. A template that stops working, or starts
    producing something else, fails here rather than leaving a stale
    record in the library."""
    by_name = {t.name: t for t in library.all_templates()}
    assert reaction.template_name in by_name, "records a template we do not ship"
    engine = ChemTransEngine([by_name[reaction.template_name]])

    predictions = engine.predict(list(reaction.reactants), top_k=20)
    assert predictions, f"{reaction.template_name} no longer fires"
    produced = {tuple(sorted(m.canonical_smiles for m in p.products))
                for p in predictions}
    assert tuple(sorted(reaction.products)) in produced


@pytest.mark.parametrize(
    "reaction", KNOWN_REACTIONS,
    ids=[f"{r.template_name}:{'+'.join(r.reactants)}" for r in KNOWN_REACTIONS])
def test_every_known_reaction_validates(reaction: KnownReaction):
    """And balances. The one deliberate exception is recorded in its own
    note: oxidation with the oxidant left out loses two hydrogens, which
    validation reports as a warning rather than an error."""
    by_name = {t.name: t for t in library.all_templates()}
    engine = ChemTransEngine([by_name[reaction.template_name]])
    wanted = tuple(sorted(reaction.products))
    for prediction in engine.predict(list(reaction.reactants), top_k=20):
        if tuple(sorted(m.canonical_smiles for m in prediction.products)) == wanted:
            assert prediction.validation.valid
            return
    pytest.fail("recorded products were not produced")


def test_the_self_reactions_are_in_the_catalogue():
    """The two findings a pairwise scan misses, and the reason the
    enumeration allows a molecule to react with another copy of itself."""
    recorded = {(r.template_name, r.reactants) for r in KNOWN_REACTIONS}
    assert ("fischer_esterification", ("CC(=O)O", "CC(=O)O")) in recorded
    assert ("diels_alder", ("C=CC=C", "C=CC=C")) in recorded


def test_ammonia_is_an_amide_gap_closed_by_its_own_template():
    """`amide_formation` needs `[NH2][C]`, so ammonia never matched and
    `find_gaps` reported acetamide as unreachable. Control first: the old
    template still fires on methylamine. Then the gap, then the template
    that closes it, which does not fire on methylamine, so the two never
    produce the same amide twice."""
    def acetamides(name, amine):
        engine = ChemTransEngine([library.template(name)])
        return {m.canonical_smiles for p in engine.predict(["CC(=O)O", amine])
                for m in p.products} - {"O"}

    assert acetamides("amide_formation", "CN") == {"CNC(C)=O"}
    assert acetamides("amide_formation", "N") == set()
    assert acetamides("primary_amide_formation", "N") == {"CC(N)=O"}
    assert acetamides("primary_amide_formation", "CN") == set()


def _products(name, reactants):
    engine = ChemTransEngine([library.template(name)])
    return {tuple(sorted(m.canonical_smiles for m in p.products))
            for p in engine.predict(reactants, top_k=50)}


def test_the_ammonia_and_ether_templates_take_what_they_name_and_no_more():
    """Controls first, each template on the substrate it is for, so the
    refusals below mean something. Then the substrates it must leave alone:
    a carbonyl that is an acid, ester or acyl chloride, a substituted amine,
    and a polyol (the breadth guard `_SIMPLE_CARBINOL` exists for)."""
    assert _products("primary_imine_formation", ["CC=O", "N"]) \
        == {("CC=N", "O")}
    assert _products("alcohol_amination", ["CCO", "N"]) == {("CCN", "O")}
    assert _products("dehydrative_etherification", ["CCO", "CCO"]) \
        == {("CCOCC", "O")}
    assert _products("hemiacetal_formation", ["CC=O", "CCO"]) \
        == {("CCOC(C)O",)}

    for acid_like in ("CC(=O)O", "CC(=O)OCC", "CC(=O)Cl", "CC(=O)[O-]"):
        assert not _products("primary_imine_formation", [acid_like, "N"])
        assert not _products("hemiacetal_formation", [acid_like, "CCO"])
    assert not _products("primary_imine_formation", ["CC=O", "CN"])
    assert not _products("alcohol_amination", ["CCO", "CN"])
    glycerol = "OCC(O)CO"
    assert not _products("alcohol_amination", [glycerol, "N"])
    assert not _products("dehydrative_etherification", [glycerol, "CO"])
    assert not _products("hemiacetal_formation", ["CC=O", glycerol])


@pytest.mark.parametrize("carbonyl,expected", [
    ("CC=O", "CC=NC"),
    ("CC(C)=O", "CN=C(C)C"),
])
def test_imine_formation_takes_an_aldehyde_or_a_ketone(carbonyl, expected):
    """Control first, and the reason the refusals below mean something."""
    assert _products("imine_formation", [carbonyl, "CN"]) \
        == {(expected, "O")}


@pytest.mark.parametrize("not_a_ketone", [
    "CC(=O)O",         # acid: gave the imidic acid CN=C(C)O, not the amide
    "CC(=O)[O-]",      # carboxylate
    "CCOC(C)=O",       # ester
    "CC(N)=O",         # amide
    "CC(=O)OC(C)=O",   # anhydride
    "CC(=O)Cl",        # acyl chloride
    "O=C=O",           # CO2: gave methyl isocyanate, CN=C=O
    "OC(=O)O",         # carbonic acid
    "O=C([O-])O",      # bicarbonate: gave CN=C([O-])O
])
def test_imine_formation_refuses_the_carbonyl_of_an_acid_derivative(
        not_a_ketone):
    """Regression. The template was `[C]=[O]`, so it matched every carbonyl
    carbon and wrote an imidic acid, an isocyanate or their anions where the
    real reaction gives an amide or a carbamic acid. Fails against the
    bare pattern; `_CARBONYL` is what the hemiacetal uses. The acetal has
    its own constant, `_KETONE_OR_ALDEHYDE_C`, which had the same hole for
    CO2 until it was anchored to CX3; see the regression below."""
    assert not _products("imine_formation", [not_a_ketone, "CN"])


@pytest.mark.parametrize("carbonyl,alcohol,expected", [
    ("CC=O", "CO", "COC(C)OC"),            # acetaldehyde -> the acetal
    ("CC(C)=O", "CO", "COC(C)(C)OC"),      # acetone -> the ketal
])
def test_acetal_formation_takes_an_aldehyde_or_a_ketone(
        carbonyl, alcohol, expected):
    """Control first, and the reason the refusal below means something."""
    assert _products("acetal_formation", [carbonyl, alcohol, alcohol]) \
        == {(expected, "O")}


def test_regression_acetal_formation_refuses_co2():
    """CO2 is not a carbonyl compound, and acetalizing it writes the
    dialkyl carbonate -- the right molecule under the wrong name, at a
    higher confidence (0.5) than `dialkyl_carbonate_formation` (0.4),
    which is the template that transformation belongs to. On the `co2`
    shelf the two returned identical products for six substrate pairs.

    `_KETONE_OR_ALDEHYDE_C` opened with a bare `[C;` and excluded only
    `[CX3](=O)[OX2]` and `[CX3](=O)[NX3]`, so an acid and an amide were
    kept out and CO2, whose carbon is CX2, was not. Anchoring the constant
    to CX3 is what `_CARBONYL` already did.
    """
    assert not _products("acetal_formation", ["O=C=O", "CO", "CO"])
    assert not _products("acetal_formation", ["O=C=O", "CCO", "CCO"])
    # The transformation itself is not lost: it belongs to the other one.
    assert _products("dialkyl_carbonate_formation", ["O=C=O", "CO", "CO"]) \
        == {("COC(=O)OC", "O")}


@pytest.mark.parametrize("name", [
    "acetal_formation", "aldehyde_oxidation", "cannizzaro", "aldol_addition",
])
def test_regression_no_weak_carbonyl_template_takes_co2(name):
    """The other three users of the constant never fired on CO2, but only
    because each also demands `;H1` and CO2's carbon has no hydrogen --
    an accident of a different restriction, not the carbonyl pattern doing
    its job. With the constant anchored they are refused by construction.
    """
    for alcohol in ("CO", "CCO", "O", "[OH-]"):
        assert not _products(name, ["O=C=O", alcohol])
        assert not _products(name, ["O=C=O", alcohol, alcohol])


def test_n_methylation_does_not_touch_an_amide_nitrogen():
    """Control first: a primary amine is methylated. The amide nitrogen is
    excluded in the SMARTS, so acetamide does not fire -- selectivity by
    construction, not a prediction the engine made."""
    engine = ChemTransEngine([library.template("n_methylation")])
    products = {m.canonical_smiles
                for p in engine.predict(["CN", "CI"]) for m in p.products}
    assert "CNC" in products                       # dimethylamine
    assert engine.predict(["CC(=O)N", "CI"]) == []


def test_reactions_for_selects_by_template():
    assert all(r.template_name == "diels_alder"
               for r in reactions_for("diels_alder"))
    assert reactions_for("no_such_template") == []


# ==========================================================================
# What the library deliberately leaves out
# ==========================================================================

def test_no_two_templates_share_a_reaction_smarts():
    """Duplicate SMARTS would report every finding twice. Peptide bond
    formation was dropped for exactly this reason: a peptide bond is an
    amide bond, and the graph edit is byte-identical to
    amide_formation."""
    smarts = [t.reaction_smarts for t in standard_templates()]
    assert len(smarts) == len(set(smarts))
    names = {t.name for t in standard_templates()}
    assert "amide_formation" in names
    assert "peptide_bond_formation" not in names


def test_the_template_that_invents_hydrogen_is_not_shipped():
    """`ketone_reduction_implicit_hydride` reduces a ketone with no
    reductant, creating two hydrogens from nothing. It is kept in DECOYS as
    a worked example of what the mass balance check catches, and it stays
    out of the shipped set."""
    names = {t.name for t in standard_templates()}
    assert "ketone_reduction_implicit_hydride" not in names
    assert "ketone_reduction" in names        # the sound version ships


def test_standard_templates_hands_out_a_fresh_list():
    """ReactionTemplate is mutable, so a shared sequence would let one
    caller's edit reach every other."""
    first, second = standard_templates(), standard_templates()
    assert first is not second
    first.pop()
    assert len(standard_templates()) == len(second)


# ==========================================================================
# Feeding discovery
# ==========================================================================

def test_known_molecules_covers_the_catalogue():
    molecules = known_molecules()
    assert len(molecules) == len(set(molecules))      # deduplicated
    for reaction in KNOWN_REACTIONS:
        for smiles in reaction.reactants + reaction.products:
            assert smiles in molecules


def test_regression_known_molecules_keeps_first_seen_order(monkeypatch):
    """Deduplicating with a set must not reorder the result: the order is
    the first occurrence in KNOWN_REACTIONS."""
    reactions = [
        KnownReaction("one", ("CCO", "CC(=O)O"), ("CC(=O)OCC", "O")),
        KnownReaction("two", ("CCO", "CN"), ("CC(=O)O", "CN")),
    ]
    monkeypatch.setattr(library, "KNOWN_REACTIONS", reactions)
    assert known_molecules() == ["CCO", "CC(=O)O", "CC(=O)OCC", "O", "CN"]


def test_the_catalogue_suppresses_novelty_in_discovery():
    """The point of recording findings: a second run over the same shelf
    reports them as already catalogued rather than as discoveries."""
    shelf = ["CC(=O)O", "CCO"]
    fresh = explore(default_engine(), shelf, max_reactants=2)
    assert any(d.novel for d in fresh)

    against_catalogue = explore(default_engine(), shelf, max_reactants=2,
                                known=known_molecules())
    assert against_catalogue                       # still found
    assert not any(d.novel for d in against_catalogue)
    assert explore(default_engine(), shelf, max_reactants=2,
                   known=known_molecules(), novel_only=True) == []


def test_the_library_runs_discovery_out_of_the_box():
    """What it is for: no test module import, no hand-written template."""
    found = explore(default_engine(), ["CC(=O)O", "CCO", "CN"],
                    max_reactants=2)
    assert len(found) >= 3
    products = {m.canonical_smiles for d in found for m in d.products}
    assert "CCOC(C)=O" in products                 # ethyl acetate


# ==========================================================================
# Reaction families
# ==========================================================================

def test_every_family_registers_into_an_engine():
    """Registration parses every SMARTS through RDKit, so a family that
    cannot be loaded is caught here rather than in the one test file that
    happened to use it."""
    assert library.groups(), "the cases below are vacuous without families"
    for name in library.groups():
        templates = library.group(name)
        assert templates
        engine = ChemTransEngine(templates)
        assert len(engine.templates) == len(templates)


def test_families_are_disjoint_from_the_organic_set_and_each_other():
    """One name, one template. Before the families moved into the library,
    two test files defined different templates both called `haber_bosch`,
    and two defined the same broken reduction under different names."""
    names = [t.name for t in library.all_templates()]
    assert len(names) == len(set(names))

    shipped = {t.name for t in library.standard_templates()}
    for name in library.groups():
        assert not shipped & {t.name for t in library.group(name)}


def test_the_default_engine_stays_the_organic_set():
    """Folding every family into the default would make each `explore` run
    sweep sulfur trioxide and Krebs-cycle templates over organic
    substrates. Families are asked for by name."""
    assert {t.name for t in default_engine().templates} == \
        {t.name for t in standard_templates()}
    assert len(library.all_templates()) > len(standard_templates())


def test_a_family_hands_out_fresh_templates():
    first, second = library.group("krebs_cycle"), library.group("krebs_cycle")
    first[0].confidence = 0.99
    assert second[0].confidence != 0.99
    assert library.group("krebs_cycle")[0].confidence != 0.99


def test_an_unknown_family_says_what_is_known():
    with pytest.raises(KeyError) as caught:
        library.group("no_such_family")
    assert "krebs_cycle" in str(caught.value)


def test_template_reaches_every_family_by_name():
    for name in library.groups():
        for wanted in library.group(name):
            assert library.template(wanted.name).name == wanted.name


def test_no_family_template_is_a_decoy():
    """A family is curated chemistry; the known-wrong templates live in
    DECOYS and nowhere else."""
    from chemtrans.library import DECOYS

    broken = {d.name for d in DECOYS}
    assert not broken & {t.name for t in library.all_templates()}


@pytest.mark.parametrize("name,partner,product", [
    ("fischer_esterification", "CCO", ("CCOC(C)=O", "O")),
    ("amide_formation", "CN", ("CNC(C)=O", "O")),
    ("primary_amide_formation", "N", ("CC(N)=O", "O")),
])
def test_regression_carbonic_acid_is_not_read_as_a_carboxylic_acid(
        name, partner, product):
    """A discovery run over acetic acid, methylamine, ammonia and bicarbonate
    ranked a carbonate anhydride, a carbamate and a methylcarbamate beside
    the real findings: `[C](=[O])[OH]` matches the monoanion's carbon, which
    has a second oxygen and is not an acid in the sense these templates mean.
    Control first: acetic acid still gives the product.
    """
    assert product in _products(name, ["CC(=O)O", partner])

    for carbonic in ("O=C([O-])O", "OC(O)=O", "COC(=O)O"):
        assert not _products(name, [carbonic, partner]), \
            f"{name} accepted {carbonic}"


def test_regression_carbonic_acid_is_not_read_as_an_alcohol():
    """Acetic acid + bicarbonate gave a mixed carbonic anhydride: the OH of
    `O=C([O-])O` matches `[OH1][C]` as readily as an alcohol's. Controls
    first: an alcohol still esterifies, and an acid in the alcohol position
    still gives its anhydride, which is a recorded known reaction.
    """
    assert ("CCOC(C)=O", "O") in _products("fischer_esterification",
                                           ["CC(=O)O", "CCO"])
    assert _products("fischer_esterification", ["CC(=O)O", "CC(=O)O"])

    for carbonic in ("O=C([O-])O", "OC(O)=O", "COC(=O)O"):
        assert not _products("fischer_esterification",
                             ["CC(=O)O", carbonic]), carbonic
