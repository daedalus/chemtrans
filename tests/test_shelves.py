"""The registered shelves, and what `explore` returns over each.

`FINDINGS.md` keeps a baseline per run. Those numbers are asserted here, so
a template change that moves one fails a test instead of waiting for someone
to re-run the ledger. A moved number is not necessarily a bug: update the
row, and the ledger's baseline table with it, in the same commit.

A collision is two templates returning identical products from identical
reactants. It is a prompt to look, not a defect: three of the pairs below
are open and one is not (see `FINDINGS.md`).
"""

import collections

import pytest

from chemtrans import (
    SHELVES,
    ChemTransEngine,
    explore,
    library,
    shelf,
)
from chemtrans.chemistry import parse_molecule

pytest.importorskip("rdkit")


def run(shelf_name, families):
    engine = ChemTransEngine(library.templates_for(families))
    return explore(engine, list(shelf(shelf_name).substrates), max_reactants=2)


def collisions(found):
    """{(reactants, products): template names}, for the keys with two or
    more templates."""
    by_key = collections.defaultdict(set)
    for d in found:
        key = (
            tuple(sorted(m.canonical_smiles for m in d.reactants)),
            tuple(sorted(m.canonical_smiles for m in d.products)),
        )
        by_key[key].add(d.template_name)
    return {k: v for k, v in by_key.items() if len(v) > 1}


# (shelf, families, findings, templates, collisions)
BASELINES = [
    ("organic", ["organic"], 19, 8, 0),
    ("organic", ["all"], 25, 14, 0),
    ("ammonia", ["organic"], 12, 9, 0),
    ("ammonia", ["all"], 19, 16, 0),
    ("co2", ["all"], 26, 11, 6),
    ("sugar", ["all"], 91, 15, 1),
    ("sugar", ["sugars"], 14, 4, 0),
    ("gold", ["all"], 1, 1, 0),
    ("acid_base", ["organic", "acid_base"], 18, 11, 0),
    ("acid_base", ["all"], 21, 14, 0),
    ("strong_acid_base", ["organic", "strong_acid_base"], 10, 8, 0),
    ("strong_acid_base", ["strong_acid_base"], 10, 8, 0),
    ("strong_acid_base", ["all"], 16, 12, 0),
    ("unsaturated", ["all"], 14, 9, 2),
    ("redox", ["all"], 5, 5, 1),
]

# The template pairs behind the collisions above.
PAIRS = {
    "co2": {frozenset({"acetal_formation", "dialkyl_carbonate_formation"})},
    "sugar": {frozenset({"imine_formation", "maillard_schiff_base"})},
    "unsaturated": {frozenset({"fumarase", "markovnikov_hydration"})},
    "redox": {frozenset({"copper_cementation", "iron_displaces_copper"})},
}


# ==========================================================================
# The registry
# ==========================================================================


def test_shelf_names_are_unique():
    names = [s.name for s in SHELVES]
    assert len(names) == len(set(names)) == 9


def test_every_substrate_parses():
    for s in SHELVES:
        assert s.substrates, s.name
        for smiles in s.substrates:
            assert parse_molecule(smiles).canonical_smiles, (s.name, smiles)


def test_shelf_looks_up_by_name_and_names_the_rest_when_it_fails():
    assert shelf("redox").substrates[0] == "[Cu+2]"
    with pytest.raises(KeyError, match="Known: organic, ammonia"):
        shelf("not_a_shelf")


def test_sugar_shelf_is_the_d_glucose_pair():
    """Checked against RDKit, not remembered: the two are the same sugar."""
    from rdkit import Chem

    ring, chain = shelf("sugar").substrates[:2]
    assert (
        Chem.MolToSmiles(Chem.MolFromSmiles("C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O"))
        == parse_molecule(ring).canonical_smiles
    )
    assert (
        Chem.MolToSmiles(Chem.MolFromSmiles("C([C@H]([C@H]([C@@H]([C@H](C=O)O)O)O)O)O"))
        == parse_molecule(chain).canonical_smiles
    )


# ==========================================================================
# The runs
# ==========================================================================


@pytest.mark.parametrize("name,families,findings,templates,pairs", BASELINES)
def test_run_matches_its_ledger_baseline(name, families, findings, templates, pairs):
    found = run(name, families)
    assert len(found) == findings
    assert len({d.template_name for d in found}) == templates
    assert len(collisions(found)) == pairs
    # `explore` keeps only valid applications by default; a set-aside one
    # would be a count the ledger could not reproduce.
    assert all(d.validation.valid for d in found)


@pytest.mark.parametrize("name,expected", sorted(PAIRS.items()))
def test_collision_pairs_are_the_recorded_ones(name, expected):
    found = run(name, ["all"])
    assert {frozenset(v) for v in collisions(found).values()} == expected


def test_a_shelf_with_no_collision_reports_none():
    """The control for the counts above: the same helper returns nothing
    where nothing collides."""
    assert collisions(run("gold", ["all"])) == {}


# ==========================================================================
# Open findings from the unsaturated and redox shelves
#
# Each pins what a template does today, which is wrong. When one is fixed
# its test fails; flip it, rename it `test_regression_...`, and move the
# ledger entry from open to fixed.
# ==========================================================================


def _products(template_name, reactants):
    engine = ChemTransEngine([library.template(template_name)])
    return {
        tuple(sorted(m.canonical_smiles for m in p.products))
        for p in engine.predict(reactants, top_k=10)
    }


def test_open_fumarase_hydrates_plain_alkenes():
    """`fumarase` is `[C]=[C].[OH2]`, so ethene and propene are substrates,
    and propene gives both alcohols from one template, where
    `markovnikov_hydration` gives the one."""
    assert _products("fumarase", ["C=C", "O"]) == {("CCO",)}
    assert _products("fumarase", ["C=CC", "O"]) == {("CCCO",), ("CC(C)O",)}
    # The control, which must hold first: the specific template.
    assert _products("markovnikov_hydration", ["C=CC", "O"]) == {("CC(C)O",)}


def test_open_ozone_formation_takes_the_oxygen_of_water():
    """`[O:3]` matches the oxygen of H2O and the two hydrogens are dropped:
    the finding is flagged only by an `atoms_accounted` warning."""
    # The control: a free oxygen atom gives ozone with nothing left over.
    assert _products("ozone_formation", ["O=O", "[O]"]) == {("O=[O+][O-]",)}
    found = run("redox", ["all"])
    ozone = [d for d in found if d.template_name == "ozone_formation"]
    assert [sorted(m.canonical_smiles for m in d.reactants) for d in ozone] == [["O", "O=O"]]
    assert ozone[0].validation.atom_delta == {"H": -2}


def test_open_no2_reduction_takes_nitric_acid_and_the_oxygen_of_water():
    """`no2_reduction_by_oxygen_atom` is `[O]=[N+][O-].[O]`. Nitric acid and
    nitrate have that nitrogen, and water is an `[O]`, so nitric acid + water
    gives nitrous acid and O2 with two hydrogens gone. Only `atoms_accounted`
    sees it. Found by the `strong_acid_base` shelf."""
    # The control: NO2 and a free oxygen atom, nothing lost.
    assert _products("no2_reduction_by_oxygen_atom", ["O=[N+][O-]", "[O]"]) == {("O=O", "[N]=O")}
    assert _products("no2_reduction_by_oxygen_atom", ["O=[N+]([O-])O", "O"]) == {("O=NO", "O=O")}
    found = run("strong_acid_base", ["all"])
    nitric = [
        d
        for d in found
        if d.template_name == "no2_reduction_by_oxygen_atom"
        and "O" in {m.canonical_smiles for m in d.reactants}
    ]
    assert len(nitric) == 1
    assert nitric[0].validation.atom_delta == {"H": -2}
