import pytest

from chemtrans.cas import cas, lookup, valid
from tools.cas_numbers import LIBRARY, TABLE, check

#: The repo root, for the two regression tests at the end of this file.
PYPROJECT = LIBRARY.parent.parent / "pyproject.toml"


def test_table_matches_library():
    assert check(LIBRARY.read_text(), TABLE.read_text()) == []


def test_check_digit():
    assert valid("64-17-5")
    assert not valid("64-17-4")


def test_lookup():
    assert cas("CCO") == cas("OCC") == "64-17-5"
    with pytest.raises(KeyError):
        cas("CCCCCCCCCC")


def test_lookup_uses_table_and_never_raises():
    assert lookup("OCC") == "64-17-5"
    assert lookup("not a smiles") is None


def test_heavy_hydrogen_and_heavy_water_have_their_own_numbers():
    """Control first: H2 and water are recorded. D2 and D2O are different
    species with different numbers, not the light ones' under an isotope."""
    assert cas("[H][H]") == "1333-74-0"
    assert cas("O") == "7732-18-5"

    assert cas("[2H][2H]") == "7782-39-0"
    assert cas("[2H]O[2H]") == "7789-20-0"
    assert valid(cas("[2H][2H]")) and valid(cas("[2H]O[2H]"))


def test_lookup_falls_back_to_chemicals():
    pytest.importorskip("chemicals")
    # Not named in library.py, so not in the table.
    with pytest.raises(KeyError):
        cas("CCCCO")
    assert lookup("CCCCO") == "71-36-3"


def test_report_carries_cas():
    from chemtrans import ChemTransEngine, explore, library, render_report, triage_report

    engine = ChemTransEngine(library.templates_for([]))
    report = triage_report(explore(engine, ["CC(=O)O", "CCO"]))
    assert report["findings"]
    discovery = report["findings"][0]["discovery"]
    assert discovery["cas"]["CCO"] == "64-17-5"
    assert "CAS: " in render_report(report)
    assert "CCO 64-17-5" in render_report(report)


def test_discoveries_table_has_cas_columns():
    from chemtrans.query import run_query
    from chemtrans.repl import shell_database

    db = shell_database(["CC(=O)O", "CCO"])
    rows = run_query("SELECT reactants, reactant_cas FROM discoveries "
                     "WHERE reactants = 'CC(=O)O + CCO'", db).rows
    assert rows
    assert rows[0]["reactant_cas"] == "64-19-7 + 64-17-5"


def test_known_reactions_table_has_cas_columns():
    from chemtrans.library import KNOWN_REACTIONS
    from chemtrans.query import run_query
    from chemtrans.repl import shell_database

    db = shell_database([])
    rows = run_query("SELECT template_name, reactant_cas, product_cas "
                     "FROM known_reactions WHERE template_name = "
                     "'fischer_esterification'", db).rows
    assert rows
    assert rows[0]["reactant_cas"] == "64-19-7 + 64-17-5"
    assert rows[0]["product_cas"].endswith("7732-18-5")
    assert KNOWN_REACTIONS


def test_route_to_dict_carries_cas():
    from chemtrans import ChemTransEngine, library

    engine = ChemTransEngine(library.templates_for([]))
    routes = engine.synthesize(["CC(=O)O", "CCO"], "CCOC(C)=O", max_steps=1)
    assert routes
    assert routes[0].to_dict()["cas"]["CCOC(C)=O"] == "141-78-6"


def test_lookup_corrects_vinyl_alcohol():
    # chemicals gives the polymer's 9002-89-5; 557-75-5 was checked by hand.
    assert lookup("C=CO") == lookup("OC=C") == "557-75-5"


def test_tautomer_does_not_borrow_a_number():
    pytest.importorskip("chemicals")
    # Standard InChIKeys ignore mobile H, so the imidic acid used to get the
    # amide's number.
    assert lookup("CNC(C)=O") == "79-16-3"
    assert lookup("CN=C(C)O") is None


def test_same_structure():
    from chemtrans.cas import same_structure

    assert same_structure("OCC", "CCO")
    assert same_structure("[H][H]", "[HH]")
    assert not same_structure("CNC(C)=O", "CN=C(C)O")
    assert not same_structure("CCO", "not a smiles")


def test_tautomer_of_names_the_recorded_molecule():
    pytest.importorskip("chemicals")
    from chemtrans.cas import tautomer_of, tautomers

    assert tautomer_of("CN=C(C)O") == ("CNC(C)=O", "79-16-3")
    assert tautomer_of("CNC(C)=O") is None  # has its own number
    assert tautomer_of("CCCCCCCCCC") is None  # nothing recorded
    assert tautomers(["CN=C(C)O", "CCO"]) == {
        "CN=C(C)O": {"smiles": "CNC(C)=O", "cas": "79-16-3"}}


def test_report_flags_the_tautomer():
    pytest.importorskip("chemicals")
    from chemtrans import ChemTransEngine, ReactionTemplate, explore, render_report, triage_report

    # `imine_formation` no longer fires on an acid, which is the point of
    # its fix; the imidic acid this test reports on needs the loose copy.
    loose = ReactionTemplate(
        name="imine_formation",
        reaction_smarts="[C:1]=[O:2].[NH2:3][C:4]>>[C:1]=[N:3][C:4].[OH2:2]",
        reaction_class="condensation", evidence="literature", confidence=0.5)
    engine = ChemTransEngine([loose])
    found = explore(engine, ["CC(=O)O", "CN"])
    flagged = [d for d in found if d.to_dict()["cas_tautomers"]]
    assert flagged
    report = render_report(triage_report(found))
    assert "tautomer: CN=C(C)O is a tautomer of CNC(C)=O (CAS 79-16-3)" in report


def test_regression_bare_pytest_can_import_tools():
    """This module's own import -- `from tools.cas_numbers import ...` --
    used to work locally and fail in CI. The editable install exposes only
    `chemtrans`, so `tools` resolves just when the repo root is on
    `sys.path`: `python -m pytest`, the command AGENTS.md gives, puts it
    there and bare `pytest`, the command CI runs, does not. Three pytest
    jobs failed at collection while the suite was green locally.

    `pythonpath` in the pytest config is what makes the two agree. Pinned
    here rather than in prose: without it this module does not import at
    all under bare pytest, so the assertion below is the standing reason
    the key exists.

    Asserted against the text, not a parsed table: the matrix includes
    Python 3.10 and `tomllib` is stdlib only from 3.11.
    """
    assert 'pythonpath = ["."]' in PYPROJECT.read_text()


def test_regression_the_lint_job_installs_the_extra_mypy_needs():
    """The sibling failure, same shape. `chemtrans/cas.py` imports
    `chemicals.identifiers`, which the `cas` extra supplies; the lint job
    installed `[chemistry,dev,lint]` and mypy reported an unresolvable
    import that is not in the baseline, so the ratchet failed. Running
    mypy locally with the extra present passed, which is why it was not
    seen before CI.
    """
    workflow = (PYPROJECT.parent / ".github/workflows/tests.yml").read_text()
    assert 'pip install -e ".[chemistry,dev,lint,cas]"' in workflow
