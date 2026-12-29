"""The SQL-like query interface and the shell around it.

Two halves. The language -- parsing, filtering, ordering, grouping -- is
exercised over a small fixed database so the expected rows can be written
out exactly. The tables are then checked against the shipped library and
against `explore`, so a query cannot report something the catalogue does
not say.

The refusals get controls: every test that shows a query rejected also
shows the sound form of the same query accepted. A parser that rejected
everything would otherwise pass.
"""
import io

import pytest

pytest.importorskip("rdkit")

from chemtrans import (
    KNOWN_REACTIONS,
    QueryError,
    ReactionTemplate,
    default_engine,
    explore,
    library,
    parse_query,
    query_database,
    query_schema,
    render_table,
    run_query,
    template,
)
from chemtrans.query import COUNT_STAR, QueryResult, QueryTable, _cached, _cell, _like
from chemtrans.repl import Shell, run_shell, shell_database

# Four templates written for this file and nowhere else. The language tests
# need fixed confidences, two families, and a reverse_smarts that is null on
# some rows; pinning them to the shipped library would mean a curator's
# confidence change breaking the parser's tests. The SMARTS are real but
# never compiled -- nothing in the query layer parses chemistry.
FAMILIES = {
    "organic": [
        ReactionTemplate(
            name="ester_from_acid",
            reaction_smarts="[C:1](=[O:2])[OH:3].[OH1:4][C:5]"
                            ">>[C:1](=[O:2])[O:4][C:5].[OH2:3]",
            reaction_class="condensation", reversible=True,
            reverse_smarts="[C:1](=[O:2])[O:3][C:4]"
                           ">>[C:1](=[O:2])[OH].[OH:3][C:4]",
            evidence="literature", confidence=0.6),
        ReactionTemplate(
            name="amide_from_acid",
            reaction_smarts="[C:1](=[O:2])[OH:3].[NH2:4][C:5]"
                            ">>[C:1](=[O:2])[NH:4][C:5].[OH2:3]",
            reaction_class="condensation",
            evidence="literature", confidence=0.5),
        ReactionTemplate(
            name="acid_decarboxylation",
            reaction_smarts="[C:1][C:2](=[O:3])[OH:4]>>[C:1].[C:2](=[O:3])=[O:4]",
            reaction_class="elimination",
            evidence="hypothesis", confidence=0.3),
    ],
    "gas_phase": [
        ReactionTemplate(
            name="ammonia_equilibrium",
            reaction_smarts="[N:1]#[N:2].[H:3][H:4].[H:5][H:6].[H:7][H:8]"
                            ">>[N:1]([H:3])([H:4])[H:5].[N:2]([H:6])([H:7])[H:8]",
            reaction_class="synthesis", reversible=True,
            reverse_smarts="[N:1]([H:3])([H:4])[H:5].[N:2]([H:6])([H:7])[H:8]"
                           ">>[N:1]#[N:2].[H:3][H:4].[H:5][H:6].[H:7][H:8]",
            evidence="literature", confidence=0.8),
    ],
}


def tables(**kwargs):
    """The fixture database. `engine` and `shelf` are opt-in: a query over
    the catalogue must not need an engine."""
    return query_database(FAMILIES,
                          known_reactions=KNOWN_REACTIONS[:3],
                          decoys=library.DECOYS[:2],
                          **kwargs)


def names(sql, db=None):
    return [r["name"] for r in run_query(sql, db or tables()).rows]


# ==========================================================================
# Only SELECT, and only over tables that exist
# ==========================================================================

def test_select_is_accepted():
    """The control for every refusal below: the sound query works."""
    result = run_query("SELECT * FROM templates", tables())
    assert len(result.rows) == 4
    assert result.columns[0] == "name"


@pytest.mark.parametrize("sql", [
    "DELETE FROM templates",
    "INSERT INTO templates VALUES ('x')",
    "UPDATE templates SET confidence = 1",
    "DROP TABLE templates",
    "PRAGMA table_info(templates)",
])
def test_anything_but_select_is_refused(sql):
    """Read-only is the point: a write is refused at the first word rather
    than parsed and then ignored."""
    with pytest.raises(QueryError, match="Only SELECT"):
        run_query(sql, tables())


def test_empty_query_is_refused():
    with pytest.raises(QueryError, match="Empty query"):
        run_query("   ", tables())


def test_unknown_table_names_the_tables_it_has():
    with pytest.raises(QueryError) as exc:
        run_query("SELECT * FROM reactions", tables())
    assert "No table named 'reactions'" in str(exc.value)
    assert "known_reactions" in str(exc.value)


def test_unknown_column_names_the_columns_it_has():
    with pytest.raises(QueryError) as exc:
        run_query("SELECT yield FROM templates", tables())
    assert "no column 'yield'" in str(exc.value)
    assert "confidence" in str(exc.value)
    # Control: the same query over a column that exists.
    assert names("SELECT name FROM templates")


def test_unknown_column_in_where_is_caught_before_any_row_is_read():
    """The check runs against the schema, so it does not depend on the
    table having rows -- which matters for `discoveries`, where reading a
    row runs the engine."""
    with pytest.raises(QueryError, match="no column 'yield'"):
        run_query("SELECT name FROM templates WHERE yield > 1", tables())


def test_trailing_semicolon_and_case_are_accepted():
    assert names("select NAME from TEMPLATES order by name;") == \
        names("SELECT name FROM templates ORDER BY name")


def test_garbage_after_the_query_is_refused():
    with pytest.raises(QueryError, match="Unexpected"):
        run_query("SELECT name FROM templates LIMIT 1 banana", tables())


# ==========================================================================
# WHERE
# ==========================================================================

def test_equality_and_inequality():
    assert names("SELECT name FROM templates WHERE family = 'gas_phase'") \
        == ["ammonia_equilibrium"]
    assert len(names("SELECT name FROM templates "
                     "WHERE family <> 'gas_phase'")) == 3
    assert names("SELECT name FROM templates WHERE family != 'organic'") \
        == ["ammonia_equilibrium"]


def test_numeric_comparison_and_booleans():
    assert len(names("SELECT name FROM templates WHERE confidence >= 0.5")) == 3
    assert len(names("SELECT name FROM templates WHERE confidence < 0.5")) == 1
    assert len(names("SELECT name FROM templates WHERE reversible = true")) == 2
    assert len(names("SELECT name FROM templates WHERE reversible = false")) == 2


def test_comparing_text_with_a_number_is_an_error_not_an_empty_result():
    """An empty result would read as "no such template"; this is a mistake
    in the query and says so."""
    with pytest.raises(QueryError, match="holds text"):
        run_query("SELECT name FROM templates WHERE name > 3", tables())
    with pytest.raises(QueryError, match="holds a number"):
        run_query("SELECT name FROM templates WHERE confidence > '0.5'",
                  tables())
    # Control: each column compared with its own kind.
    assert names("SELECT name FROM templates WHERE name > 'a'")
    assert names("SELECT name FROM templates WHERE confidence > 0.5")


def test_like_is_case_insensitive_and_anchored():
    assert names("SELECT name FROM templates WHERE name LIKE '%from_acid'") \
        == ["ester_from_acid", "amide_from_acid"]
    assert names("SELECT name FROM templates WHERE name LIKE 'ESTER%'") \
        == ["ester_from_acid"]
    # Anchored: a bare word matches nothing without a wildcard.
    assert names("SELECT name FROM templates WHERE name LIKE 'ester'") == []
    # `_` is one character.
    assert names("SELECT name FROM templates "
                 "WHERE name LIKE 'amide_from_aci_'") == ["amide_from_acid"]


def test_regression_like_literal_percent_in_value():
    # `%` in the value is a literal character, never a wildcard in the pattern.
    # A greedy matcher that checks literal equality before `%` consumes it and
    # loses the wildcard: ("%", "%") and ("a%a", "a%") both turn False.
    assert _like("abc", "a%")
    assert _like("%", "%")
    assert _like("%a", "%")
    assert _like("a%a", "a%")
    assert _like("a%b_c", "a%")
    assert _like("a%b_c", "%b%")
    assert not _like("a%b", "a%c")


def test_not_like_and_not_in():
    assert names("SELECT name FROM templates "
                 "WHERE name NOT LIKE '%acid%'") == ["ammonia_equilibrium"]
    assert names("SELECT name FROM templates WHERE name NOT IN "
                 "('amide_from_acid', 'acid_decarboxylation', "
                 "'ammonia_equilibrium')") == ["ester_from_acid"]


def test_in_with_numbers():
    assert len(names("SELECT name FROM templates "
                     "WHERE confidence IN (0.3, 0.6)")) == 2


def test_is_null_is_the_only_way_to_match_a_null():
    """A null compares false to everything, `= NULL` included -- which is
    why NULL is not accepted as a literal at all."""
    nulls = names("SELECT name FROM templates WHERE reverse_smarts IS NULL")
    assert sorted(nulls) == ["acid_decarboxylation", "amide_from_acid"]
    present = names("SELECT name FROM templates "
                    "WHERE reverse_smarts IS NOT NULL")
    assert sorted(present) == ["ammonia_equilibrium", "ester_from_acid"]
    with pytest.raises(QueryError, match="Expected a value"):
        run_query("SELECT name FROM templates WHERE reverse_smarts = NULL",
                  tables())


def test_and_binds_tighter_than_or():
    sql = ("SELECT name FROM templates WHERE family = 'gas_phase' "
           "OR family = 'organic' AND confidence < 0.4")
    assert sorted(names(sql)) == ["acid_decarboxylation", "ammonia_equilibrium"]
    bracketed = ("SELECT name FROM templates WHERE (family = 'gas_phase' "
                 "OR family = 'organic') AND confidence < 0.4")
    assert names(bracketed) == ["acid_decarboxylation"]


def test_not_negates_a_group():
    assert names("SELECT name FROM templates "
                 "WHERE NOT (reversible = true OR confidence > 0.4)") \
        == ["acid_decarboxylation"]


def test_a_quote_inside_a_string_doubles():
    assert names("SELECT name FROM templates WHERE name = 'it''s'") == []
    with pytest.raises(QueryError, match="Cannot read"):
        run_query("SELECT name FROM templates WHERE name = 'unterminated",
                  tables())


# ==========================================================================
# ORDER BY, LIMIT, OFFSET
# ==========================================================================

def test_order_by_runs_both_directions():
    ascending = names("SELECT name FROM templates ORDER BY confidence")
    assert ascending == ["acid_decarboxylation", "amide_from_acid",
                         "ester_from_acid", "ammonia_equilibrium"]
    assert names("SELECT name FROM templates ORDER BY confidence DESC") == \
        list(reversed(ascending))


def test_order_by_several_keys_each_with_its_own_direction():
    rows = run_query("SELECT name, family, confidence FROM templates "
                     "ORDER BY family ASC, confidence DESC", tables()).rows
    assert [r["name"] for r in rows] == [
        "ammonia_equilibrium",                    # gas_phase
        "ester_from_acid", "amide_from_acid", "acid_decarboxylation",
    ]


def test_nulls_sort_last_in_either_direction():
    """Not SQLite's order, deliberately: a null is the absence of a value,
    and burying it is more useful than leading with it."""
    for direction in ("ASC", "DESC"):
        rows = run_query(f"SELECT name, reverse_smarts FROM templates "
                         f"ORDER BY reverse_smarts {direction}", tables()).rows
        assert [r["reverse_smarts"] for r in rows][-2:] == [None, None]


def test_order_by_may_name_a_column_the_select_list_dropped():
    assert names("SELECT name FROM templates ORDER BY confidence DESC")[0] == \
        "ammonia_equilibrium"


def test_order_by_an_unknown_column_says_what_it_can_name():
    with pytest.raises(QueryError) as exc:
        run_query("SELECT name FROM templates ORDER BY yield", tables())
    assert "Cannot order by 'yield'" in str(exc.value)
    assert "confidence" in str(exc.value)


def test_limit_and_offset_window_the_rows_and_the_total_stays_whole():
    result = run_query("SELECT name FROM templates ORDER BY name "
                       "LIMIT 2 OFFSET 1", tables())
    assert [r["name"] for r in result.rows] == ["amide_from_acid",
                                                "ammonia_equilibrium"]
    assert result.total == 4            # the window does not hide the count


def test_limit_zero_returns_nothing_but_still_counts():
    result = run_query("SELECT name FROM templates LIMIT 0", tables())
    assert result.rows == []
    assert result.total == 4


@pytest.mark.parametrize("sql", [
    "SELECT name FROM templates LIMIT 1.5",
    "SELECT name FROM templates LIMIT 'two'",
    "SELECT name FROM templates LIMIT -1",
    "SELECT name FROM templates OFFSET -2",
])
def test_limit_needs_a_whole_number(sql):
    with pytest.raises(QueryError, match=r"LIMIT|OFFSET"):
        run_query(sql, tables())
    # Control.
    assert len(names("SELECT name FROM templates LIMIT 1")) == 1


# ==========================================================================
# COUNT(*) and GROUP BY
# ==========================================================================

def test_count_star_counts_what_where_kept():
    assert run_query("SELECT COUNT(*) FROM templates", tables()).rows == \
        [{"count": 4}]
    assert run_query("SELECT COUNT(*) FROM templates WHERE reversible = true",
                     tables()).rows == [{"count": 2}]


def test_group_by_counts_each_combination():
    result = run_query("SELECT family, COUNT(*) FROM templates "
                       "GROUP BY family ORDER BY count DESC", tables())
    assert result.columns == ["family", "count"]
    assert result.rows == [{"family": "organic", "count": 3},
                           {"family": "gas_phase", "count": 1}]


def test_count_of_a_column_is_not_implemented():
    with pytest.raises(QueryError, match=r"COUNT\(column\) is not"):
        run_query("SELECT COUNT(name) FROM templates", tables())
    assert run_query("SELECT COUNT(*) FROM templates", tables()).rows


def test_count_beside_an_ungrouped_column_is_refused():
    """Some engines answer this with an arbitrary row's value. Refusing is
    the honest answer: the column has no single value per count."""
    with pytest.raises(QueryError, match="needs GROUP BY"):
        run_query("SELECT name, COUNT(*) FROM templates", tables())
    with pytest.raises(QueryError, match=r"not\s+grouped"):
        run_query("SELECT name, COUNT(*) FROM templates GROUP BY family",
                  tables())
    # Control: group by the column that is selected.
    assert run_query("SELECT family, COUNT(*) FROM templates GROUP BY family",
                     tables()).rows


def test_group_by_without_count_is_refused():
    with pytest.raises(QueryError, match="GROUP BY needs COUNT"):
        run_query("SELECT family FROM templates GROUP BY family", tables())


def test_count_star_parses_to_the_sentinel():
    assert parse_query("SELECT COUNT(*) FROM templates").columns == [COUNT_STAR]


# ==========================================================================
# The tables are the library
# ==========================================================================

def test_templates_table_reports_every_family_and_its_rows_match():
    db = shell_database([])
    rows = run_query("SELECT * FROM templates", db).rows
    expected = len(library.standard_templates()) + sum(
        len(library.group(name)) for name in library.groups())
    assert len(rows) == expected
    row = next(r for r in rows if r["name"] == "fischer_esterification")
    shipped = template("fischer_esterification")
    assert row["reaction_smarts"] == shipped.reaction_smarts
    assert row["confidence"] == shipped.confidence
    assert row["evidence"] == shipped.evidence
    assert row["family"] == "organic"


def test_known_reactions_table_matches_the_catalogue():
    db = shell_database([])
    result = run_query("SELECT COUNT(*) FROM known_reactions", db)
    assert result.rows == [{"count": len(KNOWN_REACTIONS)}]
    first = run_query("SELECT reactants, products FROM known_reactions "
                      "WHERE template_name = 'fischer_esterification' "
                      "LIMIT 1", db).rows[0]
    assert first["reactants"] == "CC(=O)O + CCO"
    assert first["products"] == "CCOC(C)=O + O"


def test_decoys_table_carries_the_check_that_catches_each_one():
    db = shell_database([])
    rows = run_query("SELECT name, caught_by, stage FROM decoys", db).rows
    assert len(rows) == len(library.DECOYS)
    by_name = {r["name"]: r for r in rows}
    for entry in library.DECOYS:
        assert by_name[entry.name]["caught_by"] == entry.caught_by
        assert by_name[entry.name]["stage"] == entry.stage


def test_decoy_rows_say_they_are_not_chemistry_to_reuse():
    """Rule: a decoy is curated to be wrong, and a tabular answer that did
    not say so would read like the rest of the catalogue."""
    result = run_query("SELECT name FROM decoys LIMIT 1", shell_database([]))
    assert any("curated to be wrong" in note for note in result.limitations)
    assert "curated to be wrong" in render_table(result)


def test_every_result_from_a_template_table_carries_the_caveats():
    for table in ("templates", "known_reactions"):
        result = run_query(f"SELECT COUNT(*) FROM {table}", shell_database([]))
        assert any("graph-level hypothesis" in note
                   for note in result.limitations)
        assert any("confidence is a number" in note
                   for note in result.limitations)


def test_schema_lists_the_tables_without_building_any_rows():
    built = []

    def rows():
        built.append(1)
        return []

    db = {"t": QueryTable("t", ("a", "b"), rows)}
    assert query_schema(db) == [{"table": "t", "columns": ["a", "b"]}]
    assert built == []


# ==========================================================================
# discoveries: the computed table
# ==========================================================================

def test_discoveries_table_is_explore():
    """The rows are `explore`'s findings, not a second implementation: the
    products come from RDKit by way of the engine."""
    shelf = ["CC(=O)O", "CCO"]
    db = shell_database(shelf)
    rows = run_query("SELECT reactants, products, template_name "
                     "FROM discoveries", db).rows
    found = explore(default_engine(), shelf)
    assert len(rows) == len(found)
    assert {(r["reactants"], r["products"]) for r in rows} == {
        (" + ".join(m.canonical_smiles for m in d.reactants),
         " + ".join(m.canonical_smiles for m in d.products)) for d in found}
    assert ("CC(=O)O + CCO", "CCOC(C)=O + O") in \
        {(r["reactants"], r["products"]) for r in rows}


def test_discoveries_over_an_empty_shelf_is_empty_not_an_error():
    assert run_query("SELECT COUNT(*) FROM discoveries",
                     shell_database([])).rows == [{"count": 0}]


def test_discoveries_is_absent_without_an_engine():
    """Naming an absent table says so; an empty result would read as "the
    library can make nothing of this"."""
    with pytest.raises(QueryError, match="No table named 'discoveries'"):
        run_query("SELECT * FROM discoveries", tables())
    # Control: with an engine the same query runs.
    assert run_query("SELECT * FROM discoveries",
                     tables(engine=default_engine(), shelf=["CCO"])).total >= 0


def test_discoveries_refuses_an_oversized_shelf_with_its_size():
    """Rule: a bound that would be exceeded is refused with its size, never
    truncated. `explore` raises and the query carries the message out."""
    db = shell_database([f"C{'C' * n}O" for n in range(12)],
                        max_combinations=10)
    with pytest.raises(ValueError, match="over the limit of 10"):
        run_query("SELECT COUNT(*) FROM discoveries", db)


def test_a_query_that_never_names_discoveries_never_runs_the_engine():
    """The computed table is a thunk: querying the catalogue must not cost
    an `explore` over the shelf."""
    explored = []

    class Counting:
        # `explore` reads this to enumerate templates it cannot reach by
        # combining the shelf; empty means it has none to reach.
        templates = ()

        def predict(self, reactants, top_k=20):
            explored.append(reactants)
            return []

    db = tables(engine=Counting(), shelf=["CCO", "CC(=O)O"])
    run_query("SELECT COUNT(*) FROM templates", db)
    assert explored == []
    run_query("SELECT COUNT(*) FROM discoveries", db)
    assert explored, "naming the table must run the search"


def test_rows_are_built_once_per_database():
    built = []
    db = {"t": QueryTable("t", ("a",),
                          _cached(lambda: built.append(1) or [{"a": 1}]))}
    run_query("SELECT a FROM t", db)
    run_query("SELECT a FROM t", db)
    assert len(built) == 1


def test_a_result_row_is_a_copy_so_a_caller_cannot_edit_the_catalogue():
    db = tables()
    result = run_query("SELECT name, confidence FROM templates", db)
    result.rows[0]["confidence"] = 99
    again = run_query("SELECT name, confidence FROM templates", db)
    assert all(r["confidence"] != 99 for r in again.rows)


# ==========================================================================
# Rendering
# ==========================================================================

def test_render_aligns_and_counts():
    text = render_table(run_query("SELECT name, confidence FROM templates "
                                  "ORDER BY name LIMIT 2", tables()))
    lines = text.splitlines()
    assert lines[0].split() == ["name", "confidence"]
    assert set(lines[1]) == {"-", " "}
    assert "(2 rows of 4)" in text


def test_render_says_when_nothing_matched():
    text = render_table(run_query("SELECT name FROM templates "
                                  "WHERE name = 'nope'", tables()))
    assert text == "no rows (0 matched)\n"


def test_render_truncates_a_long_cell_and_marks_it():
    result = run_query("SELECT reaction_smarts FROM templates LIMIT 1",
                       tables())
    text = render_table(result, width=12)
    assert "\u2026" in text
    # The whole value is still in the JSON form.
    assert result.to_dict()["rows"][0]["reaction_smarts"] == \
        FAMILIES["organic"][0].reaction_smarts


def test_regression_render_table_formats_each_cell_once(monkeypatch):
    """`render_table` converts each cell once instead of once per use, so a
    wide table does not pay for repeated `_cell` calls."""
    calls = []
    original = _cell

    def counting(value):
        calls.append(value)
        return original(value)

    monkeypatch.setattr("chemtrans.query._cell", counting)
    result = run_query("SELECT name, confidence FROM templates LIMIT 2",
                       tables())
    text = render_table(result, width=12)
    assert len(calls) == len(result.rows) * len(result.columns)
    assert "(2 rows of 4)" in text


def test_regression_render_table_truncates_only_past_the_width():
    rows = [{"name": "x" * 12}, {"name": "x" * 13}, {"name": "x" * 11}]
    result = QueryResult(columns=["name"], rows=rows, total=len(rows),
                          table="t", limitations=[])
    lines = render_table(result, width=12).splitlines()
    assert lines[2].rstrip() == "x" * 12
    assert lines[3].rstrip() == "x" * 11 + "\u2026"
    assert lines[4].rstrip() == "x" * 11


def test_render_prints_null_and_booleans_readably():
    text = render_table(run_query("SELECT name, reversible, reverse_smarts "
                                  "FROM templates WHERE reverse_smarts IS NULL "
                                  "LIMIT 1", tables()))
    assert "NULL" in text
    assert "false" in text


def test_to_dict_reports_returned_and_total_separately():
    payload = run_query("SELECT name FROM templates LIMIT 1", tables()).to_dict()
    assert payload["returned"] == 1
    assert payload["total"] == 4
    assert payload["table"] == "templates"


# ==========================================================================
# The shell
# ==========================================================================

def shell(shelf=()):
    out = io.StringIO()
    return Shell(lambda s: tables(engine=default_engine(), shelf=s),
                 out, shelf), out


def test_shell_runs_a_query_and_prints_the_table():
    sh, out = shell()
    assert sh.feed("SELECT name FROM templates ORDER BY name LIMIT 1\n")
    assert "acid_decarboxylation" in out.getvalue()


def test_shell_reports_an_error_and_keeps_going():
    """In a shell an error is an answer, not a crash."""
    sh, out = shell()
    assert sh.feed("SELECT nope FROM templates")
    assert "error: Table 'templates' has no column 'nope'" in out.getvalue()
    assert sh.feed("SELECT name FROM templates LIMIT 1")


def test_shell_blank_line_does_nothing():
    sh, out = shell()
    assert sh.feed("   \n")
    assert out.getvalue() == ""


def test_shell_quit_ends_the_session():
    sh, _ = shell()
    assert sh.feed(".quit") is False
    assert shell()[0].feed(".exit") is False


def test_shell_lists_tables_and_one_schema():
    sh, out = shell()
    sh.feed(".tables")
    assert "templates: name, family" in out.getvalue()
    sh.feed(".schema decoys")
    assert "  caught_by" in out.getvalue()
    sh.feed(".schema nope")
    assert "No table named 'nope'" in out.getvalue()


def test_shell_shelf_shows_sets_and_rebuilds():
    sh, out = shell()
    sh.feed(".shelf")
    assert "shelf: (empty)" in out.getvalue()
    sh.feed(".shelf CC(=O)O CCO")
    assert "2 substrates" in out.getvalue()
    sh.feed("SELECT COUNT(*) FROM discoveries")
    assert sh.shelf == ["CC(=O)O", "CCO"]
    expected = len(explore(default_engine(), sh.shelf))
    assert f"\n{expected}\n" in out.getvalue()


def test_shell_changing_the_shelf_discards_the_old_findings():
    """The cached rows were for the old shelf; keeping them would answer a
    question nobody asked."""
    sh, out = shell(["CC(=O)O", "CCO"])
    sh.feed("SELECT COUNT(*) FROM discoveries")
    before = out.getvalue()
    sh.feed(".shelf CCO")
    sh.feed("SELECT COUNT(*) FROM discoveries")
    after = out.getvalue()[len(before):]
    assert str(len(explore(default_engine(), ["CCO"]))) in after


def test_shell_json_toggles():
    sh, out = shell()
    sh.feed(".json on")
    sh.feed("SELECT COUNT(*) FROM templates")
    assert '"total": 1' in out.getvalue()
    sh.feed(".json off")
    mark = len(out.getvalue())
    sh.feed("SELECT COUNT(*) FROM templates")
    assert "count\n-----\n4\n(1 row)" in out.getvalue()[mark:]
    sh.feed(".json maybe")
    assert "Expected `.json on`" in out.getvalue()


def test_shell_unknown_command_names_itself():
    sh, out = shell()
    assert sh.feed(".nope")
    assert "Unknown command '.nope'" in out.getvalue()


def test_shell_help_lists_the_commands():
    sh, out = shell()
    sh.feed(".help")
    for command in (".tables", ".schema", ".shelf", ".json", ".quit"):
        assert command in out.getvalue()


def test_run_shell_reads_lines_joins_continuations_and_stops_at_eof():
    out = io.StringIO()
    script = io.StringIO("SELECT name FROM templates \\\n"
                         "ORDER BY name LIMIT 1\n"
                         ".shelf CCO\n")
    sh = run_shell(lambda s: tables(engine=default_engine(), shelf=s),
                   stdin=script, out=out, prompt=False)
    assert "acid_decarboxylation" in out.getvalue()
    assert sh.shelf == ["CCO"]


def test_run_shell_prompts_and_banners_only_when_asked():
    out = io.StringIO()
    run_shell(lambda s: tables(), stdin=io.StringIO(".quit\n"), out=out,
              prompt=True)
    assert "chemtrans query shell" in out.getvalue()
    assert "chemtrans> " in out.getvalue()
    assert "hypotheses" in out.getvalue()      # the caveat, up front

    quiet = io.StringIO()
    run_shell(lambda s: tables(), stdin=io.StringIO(".quit\n"), out=quiet,
              prompt=False)
    assert quiet.getvalue() == ""
