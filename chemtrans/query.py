"""A read-only, SQL-like query interface over a library and a shelf.

The catalogue answers plenty of questions already, but only one at a time
and only in Python: `standard_templates()`, then a comprehension, then a
sort. This module takes the same question as a string --
`SELECT name, confidence FROM templates WHERE evidence = 'literature'
ORDER BY confidence DESC LIMIT 5` -- which is what `chemtrans repl` reads.

Two kinds of table. The **catalogue** tables (`templates`,
`known_reactions`, `decoys`) are the shipped data, read straight off the
dataclasses. The **computed** table (`discoveries`) is `explore` over a
shelf of substrates the caller sets: querying it runs the engine, so it
costs what `explore` costs and refuses the same oversized enumerations,
with the same message. It is built once per shelf and cached.

**What this is not a query over.** Every row of `discoveries`, and every
template in `templates`, is a graph-level hypothesis: `confidence` is a
number a template author chose and `evidence = 'literature'` means the
transformation is textbook, not that a procedure was validated. A result
set carries those caveats in `QueryResult.limitations` and `render_table`
prints them, because a tabular answer reads as a measurement when nothing
says otherwise.

**What the language does not have.** No joins, no subqueries, no
expressions in the select list, no aggregate but `COUNT(*)`, and no
writes -- anything other than SELECT is refused rather than parsed. The
grammar is one page:

    SELECT * | item [, item ...]      -- an item is a column or COUNT(*)
    FROM table
    [WHERE condition]
    [GROUP BY col [, col ...]]        -- with COUNT(*) only
    [ORDER BY col [ASC|DESC] [, ...]] -- over the selected columns
    [LIMIT n [OFFSET n]]

Conditions combine with AND, OR, NOT and parentheses over `= != <> < <=
> >=`, `[NOT] LIKE` (`%` and `_`, case-insensitive), `[NOT] IN (...)`
and `IS [NOT] NULL`. A NULL compares false to everything, `IS NULL`
being the way to ask; in ORDER BY, NULLs sort last in either direction.
Comparing a text column against a number, or the reverse, is an error
rather than a silently empty result.
"""
from __future__ import annotations

import re
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

from .cas import lookup as lookup_cas
from .discovery import explore
from .models import ReactionTemplate
from .sense import unstable_motifs

#: Attached to every result drawn from a table of template applications.
#: Rule: a template match is a hypothesis, and a table of them is still a
#: table of hypotheses.
TEMPLATE_LIMITATIONS: tuple[str, ...] = (
    "Every row is a template application: a graph-level hypothesis, not "
    "evidence that a reaction occurs, is selective or is safe.",
    "confidence is a number the template author chose, and "
    "evidence='literature' means the transformation is textbook, not that a "
    "validated procedure backs it.",
    "reversible says the reaction runs backwards; disconnection_smarts is a "
    "planning rule and says only that a forward route would give the "
    "product. A row can carry one or the other, never both.",
)

#: Attached to `discoveries` on top of the above: what `explore` leaves out.
DISCOVERY_LIMITATIONS: tuple[str, ...] = (
    "A discovery is novel only against the molecules declared known; the "
    "flag is bookkeeping, not chemical novelty.",
)


class QueryError(ValueError):
    """A query that could not be parsed, or that named something absent.

    A ValueError because that is what the rest of the package raises for a
    bad argument, and the CLI already prints those without a traceback.
    """


@dataclass(frozen=True)
class QueryTable:
    """One queryable table.

    `rows` is a thunk, not a list: the computed tables cost engine time, so
    a query that never names one never pays for it. `columns` is the
    declared order, which is what `SELECT *` emits.
    """
    name: str
    columns: tuple[str, ...]
    rows: Callable[[], list[dict[str, Any]]]
    limitations: tuple[str, ...] = ()


@dataclass
class QueryResult:
    """The rows a query selected, and what they do not establish."""
    columns: list[str]
    rows: list[dict[str, Any]]
    #: Rows the WHERE clause kept, before LIMIT/OFFSET. A limited answer
    #: that did not say how much it left out would mislead.
    total: int
    table: str
    limitations: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {
            "table": self.table,
            "columns": list(self.columns),
            "rows": [dict(r) for r in self.rows],
            "returned": len(self.rows),
            "total": self.total,
            "limitations": list(self.limitations),
        }


# ==========================================================================
# The tables
# ==========================================================================


def _template_rows(families: Mapping[str, Sequence[ReactionTemplate]]
                   ) -> list[dict[str, Any]]:
    """One row per template, with the family it ships in.

    `conditions` is flattened to `key=value` pairs so it can be matched with
    LIKE; the structured form is not reachable from a query.
    """
    rows = []
    for family, templates in families.items():
        for t in templates:
            rows.append({
                "name": t.name,
                "family": family,
                "reaction_class": t.reaction_class,
                "evidence": t.evidence,
                "confidence": t.confidence,
                "reversible": t.reversible,
                "reaction_smarts": t.reaction_smarts,
                "reverse_smarts": t.reverse_smarts,
                "disconnection_smarts": t.disconnection_smarts,
                "conditions": ", ".join(f"{k}={v}"
                                        for k, v in sorted(t.conditions.items())),
                "notes": t.notes,
            })
    return rows


def _reaction_rows(reactions: Sequence[Any]) -> list[dict[str, Any]]:
    """One row per catalogued reaction. Reactant and product sets are joined
    with ' + ' rather than nested, there being no array type here."""
    return [{
        "template_name": r.template_name,
        "reactants": " + ".join(r.reactants),
        "products": " + ".join(r.products),
        "reactant_cas": _cas_of(r.reactants),
        "product_cas": _cas_of(r.products),
        "reactant_count": len(r.reactants),
        "product_count": len(r.products),
        "note": r.note,
    } for r in reactions]


def _decoy_rows(decoys: Sequence[Any]) -> list[dict[str, Any]]:
    """One row per known-wrong template, with the check that catches it."""
    return [{
        "name": d.name,
        "caught_by": d.caught_by,
        "stage": d.stage,
        "counterexample": d.counterexample,
        "reaction_class": d.template.reaction_class,
        "reaction_smarts": d.template.reaction_smarts,
    } for d in decoys]


def _cas_of(smiles: Sequence[str]) -> str:
    """CAS numbers joined like `reactants`, in the same order; '?' where
    none is known, so position still says which molecule a number is for."""
    return " + ".join(lookup_cas(s) or "?" for s in smiles)


def _unstable_list(molecules: Sequence[Any]) -> str:
    """Unstable motifs per molecule, joined like `products`: the motif names
    of one molecule comma-separated, '-' for none, so 'enol + -' reads as
    the first product flagged and the second clean."""
    return " + ".join(",".join(unstable_motifs(m)) or "-" for m in molecules)


def _cas_list(molecules: Sequence[Any]) -> str:
    return _cas_of([m.canonical_smiles for m in molecules])


def _discovery_rows(engine, shelf: Sequence[str],
                    options: Mapping[str, Any]) -> list[dict[str, Any]]:
    """`explore` over the shelf, one row per finding.

    An empty shelf gives no rows rather than an error: a shelf is something
    the caller sets, and "nothing set" is an answerable state. A shelf too
    large for `max_combinations` raises, as `explore` does, naming the size.
    """
    if not shelf:
        return []
    rows = []
    for d in explore(engine, list(shelf), **dict(options)):
        rows.append({
            "reactants": " + ".join(m.canonical_smiles for m in d.reactants),
            "products": " + ".join(m.canonical_smiles for m in d.products),
            "reactant_cas": _cas_list(d.reactants),
            "product_cas": _cas_list(d.products),
            "product_unstable": _unstable_list(d.products),
            "template_name": d.template_name,
            "reaction_class": d.reaction_class,
            "confidence": d.confidence,
            "evidence": d.evidence,
            "novel": d.novel,
            "valid": d.validation.valid,
            "net_charge": d.validation.net_charge,
            "warnings": "; ".join(d.warnings + d.validation.warnings),
        })
    return rows


def _cached(build: Callable[[], list[dict[str, Any]]]
            ) -> Callable[[], list[dict[str, Any]]]:
    """Build once per database, however many queries name the table."""
    held: list[list[dict[str, Any]]] = []

    def rows() -> list[dict[str, Any]]:
        if not held:
            held.append(build())
        return held[0]

    return rows


def query_database(families: Mapping[str, Sequence[ReactionTemplate]],
             *,
             known_reactions: Sequence[Any] = (),
             decoys: Sequence[Any] = (),
             engine: Any = None,
             shelf: Sequence[str] = (),
             explore_options: Mapping[str, Any] | None = None,
             ) -> dict[str, QueryTable]:
    """Assemble the tables. The chemistry is injected, never imported here.

    `families` maps a family name to its templates -- `{"organic":
    standard_templates()}` at the least. `engine` and `shelf` enable
    `discoveries`; without an engine that table is absent and naming it says
    so, which is a better answer than an empty one.
    """
    options = dict(explore_options or {})
    tables = {
        "templates": QueryTable(
            "templates",
            ("name", "family", "reaction_class", "evidence", "confidence",
             "reversible", "reaction_smarts", "reverse_smarts",
             "disconnection_smarts", "conditions", "notes"),
            _cached(lambda: _template_rows(families)),
            TEMPLATE_LIMITATIONS,
        ),
        "known_reactions": QueryTable(
            "known_reactions",
            ("template_name", "reactants", "products", "reactant_cas",
             "product_cas", "reactant_count", "product_count", "note"),
            _cached(lambda: _reaction_rows(known_reactions)),
            TEMPLATE_LIMITATIONS,
        ),
        "decoys": QueryTable(
            "decoys",
            ("name", "caught_by", "stage", "counterexample", "reaction_class",
             "reaction_smarts"),
            _cached(lambda: _decoy_rows(decoys)),
            ("A decoy is curated to be wrong: these rows are what the "
             "validators must reject, never chemistry to reuse.",),
        ),
    }
    if engine is not None:
        tables["discoveries"] = QueryTable(
            "discoveries",
            ("reactants", "products", "reactant_cas", "product_cas",
             "product_unstable", "template_name", "reaction_class", "confidence", "evidence",
             "novel", "valid", "net_charge", "warnings"),
            _cached(lambda: _discovery_rows(engine, shelf, options)),
            TEMPLATE_LIMITATIONS + DISCOVERY_LIMITATIONS,
        )
    return tables


def query_schema(tables: Mapping[str, QueryTable]) -> list[dict[str, Any]]:
    """Each table and its columns, for `.tables` and `.schema`. Does not
    build any rows: describing a computed table must stay free."""
    return [{"table": name, "columns": list(tables[name].columns)}
            for name in sorted(tables)]


# ==========================================================================
# The language
# ==========================================================================

#: The select-list item COUNT(*) parses to, and the column it produces.
COUNT_STAR: tuple[str, str] = ("count", "count")

_KEYWORDS = frozenset({
    "select", "from", "where", "group", "order", "by", "limit", "offset",
    "and", "or", "not", "like", "in", "is", "null", "asc", "desc", "count",
    "true", "false",
})

_TOKEN = re.compile(r"""
    (?P<space>\s+)
  | (?P<string>'(?:[^']|'')*')
  | (?P<number>\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)
  | (?P<op><=|>=|<>|!=|=|<|>)
  | (?P<punct>[(),*;-])
  | (?P<word>[A-Za-z_][A-Za-z_0-9]*)
""", re.VERBOSE)


@dataclass(frozen=True)
class _Token:
    kind: str          # keyword, name, string, number, op, punct, end
    text: str          # as written, for an error message
    value: Any = None  # the parsed literal, for string and number


def _tokenize(sql: str) -> list[_Token]:
    """Split the query. An unterminated string or a stray character is
    reported here, with the character, rather than confusing the parser."""
    tokens: list[_Token] = []
    position = 0
    while position < len(sql):
        match = _TOKEN.match(sql, position)
        if match is None:
            raise QueryError(f"Cannot read {sql[position]!r} at character "
                             f"{position + 1}.")
        position = match.end()
        kind = match.lastgroup or ""
        text = match.group()
        if kind == "space":
            continue
        if kind == "string":
            tokens.append(_Token("string", text, text[1:-1].replace("''", "'")))
        elif kind == "number":
            value = float(text) if {".", "e", "E"} & set(text) else int(text)
            tokens.append(_Token("number", text, value))
        elif kind == "word":
            lowered = text.lower()
            tokens.append(_Token("keyword" if lowered in _KEYWORDS else "name",
                                 text, lowered))
        else:
            tokens.append(_Token(kind, text, text))
    tokens.append(_Token("end", "end of query"))
    return tokens


#: A WHERE clause, as a tree. A predicate is (op, column, operand); the
#: combinators hold their operands. Evaluated by `_matches`.
_Condition = tuple


class _Parser:
    """Recursive descent over the grammar in the module docstring.

    Nothing here touches rows: the parse is independent of the data, so a
    typo in a query over `discoveries` is reported without running `explore`.
    """

    def __init__(self, sql: str):
        self.tokens = _tokenize(sql)
        self.at = 0

    # -- token handling

    @property
    def token(self) -> _Token:
        return self.tokens[self.at]

    def take(self) -> _Token:
        token = self.token
        self.at += 1
        return token

    def accept(self, *values: str) -> bool:
        """Consume the next token if it is one of `values` (keyword or
        punctuation), and say whether it was."""
        if self.token.value in values and self.token.kind != "string":
            self.at += 1
            return True
        return False

    def expect(self, value: str, what: str) -> None:
        if not self.accept(value):
            raise QueryError(f"Expected {what} but found {self.token.text!r}.")

    def name(self, what: str) -> str:
        """A column or table name. A keyword here is almost always a missing
        clause rather than a column, so say which word was in the way.

        `count` is the exception: it is the column COUNT(*) produces, and
        ORDER BY has to be able to name it. A table column actually called
        `count` would therefore be unreachable; none is.
        """
        token = self.take()
        if token.kind == "keyword" and token.value == "count":
            return "count"
        if token.kind != "name":
            raise QueryError(f"Expected {what} but found {token.text!r}.")
        return str(token.value)

    # -- clauses

    def parse(self) -> Query:
        if self.token.value != "select":
            found = self.token.text
            raise QueryError(
                f"Only SELECT is implemented and the catalogue is read-only; "
                f"this query starts with {found!r}."
            )
        self.at += 1
        columns = self.select_list()
        self.expect("from", "FROM")
        table = self.name("a table name")
        where = self.where_clause()
        group_by = self.group_clause()
        order_by = self.order_clause()
        limit, offset = self.limit_clause()
        self.accept(";")
        if self.token.kind != "end":
            raise QueryError(f"Unexpected {self.token.text!r} after the query.")
        return Query(table=table, columns=columns, where=where,
                     group_by=group_by, order_by=order_by,
                     limit=limit, offset=offset)

    def select_list(self) -> list[tuple[str, str]]:
        """`*` (an empty list, meaning every column), or items that are
        either a column or COUNT(*).

        COUNT of a column is not offered: with no other aggregate and no
        DISTINCT it would only ever mean COUNT(*).
        """
        if self.accept("*"):
            return []
        items = [self.select_item()]
        while self.accept(","):
            items.append(self.select_item())
        return items

    def select_item(self) -> tuple[str, str]:
        if self.accept("count"):
            self.expect("(", "( after COUNT")
            self.expect("*", "* -- COUNT(column) is not implemented")
            self.expect(")", ") after COUNT(*")
            return COUNT_STAR
        return ("column", self.name("a column name"))

    def where_clause(self) -> _Condition | None:
        return self.disjunction() if self.accept("where") else None

    def group_clause(self) -> list[str]:
        if not self.accept("group"):
            return []
        self.expect("by", "BY after GROUP")
        columns = [self.name("a column name")]
        while self.accept(","):
            columns.append(self.name("a column name"))
        return columns

    def order_clause(self) -> list[tuple[str, bool]]:
        if not self.accept("order"):
            return []
        self.expect("by", "BY after ORDER")
        keys = []
        while True:
            column = self.name("a column name")
            descending = self.accept("desc")
            if not descending:
                self.accept("asc")
            keys.append((column, descending))
            if not self.accept(","):
                return keys

    def limit_clause(self) -> tuple[int | None, int]:
        limit = self.count_value("LIMIT") if self.accept("limit") else None
        offset = self.count_value("OFFSET") if self.accept("offset") else 0
        return limit, offset

    def count_value(self, clause: str) -> int:
        """A row count. `-` is tokenized but never an operator, so a
        negative count is reported as such rather than as a stray
        character."""
        if self.accept("-"):
            raise QueryError(f"{clause} cannot be negative.")
        token = self.take()
        if token.kind != "number" or not isinstance(token.value, int):
            raise QueryError(f"{clause} needs a whole number, not "
                             f"{token.text!r}.")
        return int(token.value)

    # -- conditions

    def disjunction(self) -> _Condition:
        node = self.conjunction()
        while self.accept("or"):
            node = ("or", node, self.conjunction())
        return node

    def conjunction(self) -> _Condition:
        node = self.negation()
        while self.accept("and"):
            node = ("and", node, self.negation())
        return node

    def negation(self) -> _Condition:
        if self.accept("not"):
            return ("not", self.negation())
        if self.accept("("):
            node = self.disjunction()
            self.expect(")", ") to close the group")
            return node
        return self.predicate()

    def predicate(self) -> _Condition:
        column = self.name("a column name")
        if self.accept("is"):
            negated = self.accept("not")
            self.expect("null", "NULL after IS")
            return ("not", ("null", column)) if negated else ("null", column)
        negated = self.accept("not")
        if self.accept("like"):
            node: _Condition = ("like", column, self.literal("LIKE"))
        elif self.accept("in"):
            node = ("in", column, self.literal_list())
        elif negated:
            raise QueryError("NOT here can only precede LIKE or IN.")
        else:
            node = (self.comparison_op(), column, self.literal("a comparison"))
        return ("not", node) if negated else node

    def comparison_op(self) -> str:
        token = self.take()
        if token.kind != "op":
            raise QueryError(f"Expected a comparison operator but found "
                             f"{token.text!r}.")
        return {"!=": "<>"}.get(token.text, token.text)

    def literal(self, what: str) -> Any:
        token = self.take()
        if token.kind in ("string", "number"):
            return token.value
        if token.kind == "keyword" and token.value in ("true", "false"):
            return token.value == "true"
        raise QueryError(f"Expected a value after {what} but found "
                         f"{token.text!r}.")

    def literal_list(self) -> tuple[Any, ...]:
        self.expect("(", "( after IN")
        values = [self.literal("IN")]
        while self.accept(","):
            values.append(self.literal("IN"))
        self.expect(")", ") to close IN")
        return tuple(values)


@dataclass(frozen=True)
class Query:
    """A parsed query.

    `columns` holds one `("column", name)` or `COUNT_STAR` per select-list
    item, in the order written; empty means `*`.
    """
    table: str
    columns: list[tuple[str, str]] = field(default_factory=list)
    where: _Condition | None = None
    group_by: list[str] = field(default_factory=list)
    order_by: list[tuple[str, bool]] = field(default_factory=list)
    limit: int | None = None
    offset: int = 0


def parse_query(sql: str) -> Query:
    """Parse without touching any table. Raises QueryError."""
    if not sql.strip():
        raise QueryError("Empty query.")
    return _Parser(sql).parse()


# ==========================================================================
# Execution
# ==========================================================================


def _like(value: Any, pattern: str) -> bool:
    """SQL LIKE: `%` any run, `_` one character, case-insensitive over
    ASCII. Everything else in the pattern is literal."""
    if not isinstance(value, str):
        return False
    i = j = 0
    star = -1
    mark = 0
    while i < len(value):
        # `%` must win over literal equality: the value may contain a `%`.
        if j < len(pattern) and pattern[j] == "%":
            star = j
            mark = i
            j += 1
        elif j < len(pattern) and (pattern[j] == "_" or
                                   pattern[j].lower() == value[i].lower()):
            i += 1
            j += 1
        elif star != -1:
            j = star + 1
            mark += 1
            i = mark
        else:
            return False
    while j < len(pattern) and pattern[j] == "%":
        j += 1
    return j == len(pattern)


def _compare(column: str, value: Any, operand: Any, op: str) -> bool:
    """One comparison, with the type mismatch reported rather than swallowed.

    `'0.5' > confidence` is a mistake in the query, and answering it with an
    empty result set would hide that. Booleans count as numbers, as they do
    in Python, so `reversible = true` and `reversible > 0` both work.
    """
    if value is None:
        return False                     # NULL compares false; use IS NULL
    numeric = (int, float, bool)
    if isinstance(value, numeric) != isinstance(operand, numeric):
        kind = "a number" if isinstance(value, numeric) else "text"
        raise QueryError(f"Column {column!r} holds {kind}; it cannot be "
                         f"compared with {operand!r}.")
    if op == "=":
        return bool(value == operand)
    if op == "<>":
        return bool(value != operand)
    if op == "<":
        return bool(value < operand)
    if op == "<=":
        return bool(value <= operand)
    if op == ">":
        return bool(value > operand)
    return bool(value >= operand)


def _matches(condition: _Condition, row: Mapping[str, Any]) -> bool:
    """Evaluate a parsed condition against one row."""
    op = condition[0]
    if op == "and":
        return _matches(condition[1], row) and _matches(condition[2], row)
    if op == "or":
        return _matches(condition[1], row) or _matches(condition[2], row)
    if op == "not":
        return not _matches(condition[1], row)
    column = condition[1]
    value = row[column]
    if op == "null":
        return value is None
    if op == "like":
        return _like(value, str(condition[2]))
    if op == "in":
        return any(_compare(column, value, item, "=") for item in condition[2])
    return _compare(column, value, condition[2], op)


def _condition_columns(condition: _Condition | None) -> set[str]:
    """Every column a condition names, so an unknown one is reported before
    the first row is read."""
    if condition is None:
        return set()
    if condition[0] in ("and", "or"):
        return (_condition_columns(condition[1])
                | _condition_columns(condition[2]))
    if condition[0] == "not":
        return _condition_columns(condition[1])
    return {condition[1]}


def _check_columns(table: QueryTable, names: Sequence[str]) -> None:
    unknown = [n for n in names if n not in table.columns]
    if unknown:
        raise QueryError(
            f"Table {table.name!r} has no column "
            f"{', '.join(repr(n) for n in unknown)}. "
            f"Columns: {', '.join(table.columns)}."
        )


def _comparable(value: Any) -> Any:
    return int(value) if isinstance(value, bool) else value


def _order(rows: list[dict[str, Any]],
           keys: Sequence[tuple[str, bool]]) -> list[dict[str, Any]]:
    """Sort by each key, least significant first, which keeps the sort
    stable across keys. NULLs are held out and appended, so they sort last
    whichever direction the key runs."""
    for column, descending in reversed(list(keys)):
        present = [r for r in rows if r.get(column) is not None]
        absent = [r for r in rows if r.get(column) is None]
        try:
            present.sort(key=lambda r: _comparable(r[column]),
                         reverse=descending)
        except TypeError as exc:          # mixed types in one column
            raise QueryError(f"Cannot order by {column!r}: {exc}") from None
        rows = present + absent
    return rows


def _grouped(rows: Sequence[Mapping[str, Any]],
             columns: Sequence[str]) -> list[dict[str, Any]]:
    """GROUP BY with COUNT(*): one row per distinct combination, in the
    order the combinations first appear."""
    counts: dict[tuple, dict[str, Any]] = {}
    for row in rows:
        key = tuple(row[c] for c in columns)
        if key not in counts:
            counts[key] = {c: row[c] for c in columns} | {"count": 0}
        counts[key]["count"] += 1
    return list(counts.values())


def execute(query: Query, tables: Mapping[str, QueryTable]) -> QueryResult:
    """Run a parsed query. Every column is checked before any row is read:
    a typo must not cost an `explore` over the shelf."""
    if query.table not in tables:
        raise QueryError(f"No table named {query.table!r}. "
                         f"Tables: {', '.join(sorted(tables))}.")
    table = tables[query.table]
    _check_query(query, table)

    rows = [dict(r) for r in table.rows()]
    if query.where is not None:
        rows = [r for r in rows if _matches(query.where, r)]
    columns, rows = _project(query, table, rows)

    total = len(rows)
    rows = rows[query.offset:]
    if query.limit is not None:
        rows = rows[:query.limit]
    return QueryResult(columns=columns, rows=rows, total=total,
                       table=table.name,
                       limitations=list(table.limitations))


def _check_query(query: Query, table: QueryTable) -> None:
    """Everything decidable from the schema alone."""
    selected = [name for kind, name in query.columns if kind == "column"]
    _check_aggregate(selected, query.group_by, COUNT_STAR in query.columns)
    _check_columns(table, query.group_by)
    _check_columns(table, selected)
    _check_columns(table, sorted(_condition_columns(query.where)))


def _project(query: Query, table: QueryTable,
             rows: list[dict[str, Any]],
             ) -> tuple[list[str], list[dict[str, Any]]]:
    """Apply the select list and ORDER BY to the rows WHERE kept.

    ORDER BY sorts before the select list is applied, so an ungrouped query
    may order by a column it does not show. A counting query has no such
    rows left to sort: there it orders by what COUNT(*) produced.
    """
    columns = [name for _, name in query.columns] or list(table.columns)
    if COUNT_STAR in query.columns:
        grouped = (_grouped(rows, query.group_by) if query.group_by
                   else [{"count": len(rows)}])
        keys = _checked_order(columns, query.order_by, table)
        return columns, _order([{c: g[c] for c in columns} for g in grouped],
                               keys)
    keys = _checked_order(table.columns, query.order_by, table)
    return columns, [{c: r[c] for c in columns} for r in _order(rows, keys)]


def _check_aggregate(selected: Sequence[str], group_by: Sequence[str],
                     counting: bool) -> None:
    """The two ways COUNT(*) and GROUP BY can be combined wrongly.

    Without GROUP BY, COUNT(*) collapses every row, so another column in
    the select list has no single value to show. With GROUP BY, a column
    that is not grouped has the same problem per group. Both are refused
    rather than answered with the first row's value, which is what some SQL
    engines do.
    """
    if not counting:
        if group_by:
            raise QueryError("GROUP BY needs COUNT(*) in the select list; "
                             "no other aggregate is implemented.")
        return
    grouped = set(group_by)
    ungrouped = [c for c in selected if c not in grouped]
    if ungrouped and not group_by:
        raise QueryError(
            f"COUNT(*) alongside {', '.join(repr(c) for c in ungrouped)} "
            f"needs GROUP BY: without it COUNT(*) counts every row at once."
        )
    if ungrouped:
        raise QueryError(
            f"{', '.join(repr(c) for c in ungrouped)} is selected but not "
            f"grouped; add it to GROUP BY or drop it from the select list."
        )


def _checked_order(columns: Sequence[str],
                   keys: Sequence[tuple[str, bool]],
                   table: QueryTable) -> list[tuple[str, bool]]:
    """The ORDER BY keys, once every one is a column that exists here.

    `columns` is what the sort can see: every column of the table for an
    ungrouped query, and only what COUNT(*) produced for a grouped one.
    """
    known = set(columns)
    unknown = [c for c, _ in keys if c not in known]
    if unknown:
        raise QueryError(
            f"Cannot order by {', '.join(repr(c) for c in unknown)} in a "
            f"query over {table.name!r}: ORDER BY can name "
            f"{', '.join(columns)}."
        )
    return list(keys)


def run_query(sql: str, tables: Mapping[str, QueryTable]) -> QueryResult:
    """Parse and execute. The one call a caller normally wants."""
    return execute(parse_query(sql), tables)


# ==========================================================================
# Rendering
# ==========================================================================


def _cell(value: Any) -> str:
    if value is None:
        return "NULL"
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def _clipped(value: Any, width: int) -> str:
    """One cell as text, cut to `width` characters with an ellipsis when
    longer, so one row stays one line."""
    text = _cell(value)
    if len(text) > width:
        return text[:width - 1] + "\u2026"
    return text


def _row(cells: Sequence[str], widths: Sequence[int]) -> str:
    """One line of the table, padded and with the trailing padding dropped."""
    return "  ".join(c.ljust(w)
                     for c, w in zip(cells, widths, strict=True)).rstrip()


def render_table(result: QueryResult, *, width: int = 48) -> str:
    """The result as aligned text, with the caveats under it.

    `width` truncates a long cell -- a SMARTS or a notes field -- with an
    ellipsis, so one row stays one line. The JSON form carries the whole
    value; this one says it was cut.
    """
    if not result.rows:
        return f"no rows ({result.total} matched)\n"
    cells = [[_clipped(r[c], width) for c in result.columns]
             for r in result.rows]
    widths = [max(len(c), *(len(row[i]) for row in cells))
              for i, c in enumerate(result.columns)]
    lines = [_row(result.columns, widths), "  ".join("-" * w for w in widths)]
    lines += [_row(row, widths) for row in cells]
    shown = len(result.rows)
    counted = (f"{shown} row{'s' if shown != 1 else ''}"
               + (f" of {result.total}" if shown != result.total else ""))
    lines.append(f"({counted})")
    lines += [f"note: {limitation}" for limitation in result.limitations]
    return "\n".join(lines) + "\n"
