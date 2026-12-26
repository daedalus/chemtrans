"""Telling a template that did not match from one that matched and broke.

`predict` returns nothing in both cases, and until now there was no way to
tell them apart. The two call for opposite responses -- write a template, or
fix the one you have -- so collapsing them cost real time while the rest of
this suite was being written.

`diagnose` separates them. An empty result with no failures means nothing
matched; an empty result with failures listed means a template fired and its
products could not be sanitized, with the unsanitized product included so the
defect can be read off directly.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate, TemplateFailure
from chemtrans.chemistry import execute_reaction, parse_molecule

GLUCOSE = "OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O"

# Matches glucose and builds a five-valent carbon: the stereocentre keeps its
# implicit hydrogen while becoming a carbonyl.
BROKEN = ReactionTemplate(
    name="glucose_isomerase_attempt",
    reaction_smarts="[CH:1](=[O:2])[CH:3]([OH:4])[#6:5]"
                    ">>[CH2:1]([OH0:2])[C:3](=[OH0:4])[#6:5]",
    evidence="computational", confidence=0.3)

WORKING = ReactionTemplate(
    name="fischer_esterification",
    reaction_smarts="[C:1](=[O:2])[OH:3].[OH1:4][C:5]"
                    ">>[C:1](=[O:2])[O:4][C:5].[OH2:3]",
    evidence="literature", confidence=0.6)


# ==========================================================================
# The three outcomes are now distinct
# ==========================================================================

def test_a_template_that_matched_and_broke_is_reported():
    report = ChemTransEngine([BROKEN]).diagnose([GLUCOSE])
    assert report["predictions"] == []
    assert report["matched_nothing"] is False
    assert len(report["failures"]) == 1
    failure = report["failures"][0]
    assert failure["template_name"] == "glucose_isomerase_attempt"
    assert failure["stage"] == "product_sanitization"
    assert "AtomValenceException" in failure["detail"]
    # The unsanitized product shows the defect: a carbonyl carbon that kept
    # its hydrogen.
    assert failure["raw_smiles"]
    assert "[C@H](=O)" in failure["raw_smiles"][0]


def test_a_template_that_did_not_match_reports_nothing():
    report = ChemTransEngine([BROKEN]).diagnose(["CCO"])
    assert report["predictions"] == []
    assert report["failures"] == []
    assert report["matched_nothing"] is True


def test_a_working_template_reports_no_failures():
    report = ChemTransEngine([WORKING]).diagnose(["CC(=O)O", "CCO"])
    assert report["predictions"]
    assert report["failures"] == []
    assert report["matched_nothing"] is False


def test_the_two_empty_cases_are_distinguishable():
    """The whole point: both return no products, and they are no longer the
    same answer."""
    broke = ChemTransEngine([BROKEN]).diagnose([GLUCOSE])
    no_match = ChemTransEngine([BROKEN]).diagnose(["CCO"])
    assert broke["predictions"] == no_match["predictions"] == []
    assert broke["matched_nothing"] != no_match["matched_nothing"]
    assert bool(broke["failures"]) != bool(no_match["failures"])


def test_failures_are_reported_alongside_successes():
    """A broken template does not hide behind a working one."""
    engine = ChemTransEngine([WORKING, BROKEN])
    report = engine.diagnose(["CC(=O)O", "CCO"])
    assert report["predictions"]
    engine_on_glucose = engine.diagnose([GLUCOSE])
    assert engine_on_glucose["predictions"] == []
    assert [f["template_name"] for f in engine_on_glucose["failures"]] == \
        ["glucose_isomerase_attempt"]


def test_an_unusable_reaction_smarts_never_reaches_predict():
    """Checked while writing these, and the answer was better than assumed:
    `register_template` parses the SMARTS up front and refuses, so an
    unparseable template fails loudly at registration rather than silently
    at search time. The `reaction_setup` failure stage therefore exists for
    whatever else `execute_reaction` may raise, and is not reachable this
    way."""
    with pytest.raises(ValueError):
        ChemTransEngine([ReactionTemplate(
            name="nonsense", reaction_smarts="this is not a reaction",
            evidence="hypothesis", confidence=0.1)])


def test_the_report_says_what_each_outcome_means():
    report = ChemTransEngine([BROKEN]).diagnose([GLUCOSE])
    assert any("did not match these reactants" in l
               for l in report["limitations"])
    assert any("the SMARTS is wrong, not the reactants" in l
               for l in report["limitations"])


# ==========================================================================
# The plumbing
# ==========================================================================

def test_predict_takes_a_failures_list():
    failures: list[TemplateFailure] = []
    assert ChemTransEngine([BROKEN]).predict(
        [GLUCOSE], failures=failures) == []
    assert len(failures) == 1
    assert isinstance(failures[0], TemplateFailure)
    assert failures[0].template_name == "glucose_isomerase_attempt"


def test_execute_reaction_still_works_without_a_failures_list():
    """Collecting diagnostics is opt-in; the existing signature is
    unchanged."""
    assert execute_reaction(
        BROKEN.reaction_smarts, [parse_molecule(GLUCOSE)]) == []
    assert execute_reaction(
        WORKING.reaction_smarts,
        [parse_molecule("CC(=O)O"), parse_molecule("CCO")])


def test_execute_reaction_fills_the_list_when_given_one():
    failures: list[TemplateFailure] = []
    products = execute_reaction(
        BROKEN.reaction_smarts, [parse_molecule(GLUCOSE)], failures=failures)
    assert products == []
    assert len(failures) == 1
    assert failures[0].stage == "product_sanitization"
    # execute_reaction does not know the template's name; predict fills it.
    assert failures[0].template_name == ""


def test_a_failure_serializes():
    failure = TemplateFailure(
        template_name="t", stage="product_sanitization",
        detail="AtomValenceException: ...", raw_smiles=["C[C@H](=O)C"])
    assert failure.to_dict() == {
        "template_name": "t",
        "stage": "product_sanitization",
        "detail": "AtomValenceException: ...",
        "raw_smiles": ["C[C@H](=O)C"],
    }


def test_each_reaction_is_compiled_once(monkeypatch):
    from chemtrans import chemistry

    parsed = []

    def counting_to_rdkit(molecule):
        parsed.append(molecule)
        return to_rdkit(molecule)

    to_rdkit = chemistry.to_rdkit
    monkeypatch.setattr(chemistry, "to_rdkit", counting_to_rdkit)
    chemistry._compiled_reaction.cache_clear()
    smarts = "[C:1][OH:2]>>[C:1]=[O:2]"
    ethanol = parse_molecule("CCO")

    first = execute_reaction(smarts, [ethanol])
    assert first and execute_reaction(smarts, [ethanol]) == first
    assert chemistry._compiled_reaction.cache_info().misses == 1

    # The wrong number of reactants is refused before any is parsed.
    parsed.clear()
    assert execute_reaction(smarts, [ethanol, ethanol]) == []
    assert parsed == []


def test_invalid_smarts_raises_every_time():
    for _ in range(2):
        with pytest.raises(ValueError):
            execute_reaction("not a reaction", [parse_molecule("CCO")])
