"""The registered shelves, and what `explore` returns over each.

`FINDINGS.md` keeps a baseline per run. Those numbers are asserted here, so
a template change that moves one fails a test instead of waiting for someone
to re-run the ledger. A moved number is not necessarily a bug: update the
row, and the ledger's baseline table with it, in the same commit.

A collision is two templates returning identical products from identical
reactants. It is a prompt to look, not a defect: two of the pairs below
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
    ("organic", ["organic"], 18, 8, 0),
    ("organic", ["all"], 24, 14, 0),
    ("ammonia", ["organic"], 12, 9, 0),
    ("ammonia", ["all"], 19, 16, 0),
    ("co2", ["all"], 21, 11, 0),
    ("sugar", ["all"], 91, 15, 1),
    ("sugar", ["sugars"], 14, 4, 0),
    ("gold", ["all"], 1, 1, 0),
    ("acid_base", ["organic", "acid_base"], 15, 10, 0),
    ("acid_base", ["all"], 18, 13, 0),
    ("strong_acid_base", ["organic", "strong_acid_base"], 10, 8, 0),
    ("strong_acid_base", ["strong_acid_base"], 10, 8, 0),
    ("strong_acid_base", ["all"], 13, 11, 0),
    ("unsaturated", ["all"], 12, 9, 0),
    ("redox", ["all"], 9, 9, 1),
    ("steam", ["all"], 16, 14, 0),
    ("steam", ["steam"], 8, 8, 0),
]

# The template pairs behind the collisions above.
PAIRS = {
    # co2 is here with nothing in it on purpose: it had six, all of them
    # acetal_formation acetalizing CO2 into the carbonate that
    # dialkyl_carbonate_formation already makes. Anchoring
    # `_KETONE_OR_ALDEHYDE_C` to CX3 removed the template from the shelf.
    "co2": set(),
    "sugar": {frozenset({"imine_formation", "maillard_schiff_base"})},
    "redox": {frozenset({"copper_cementation", "iron_displaces_copper"})},
}


# ==========================================================================
# The registry
# ==========================================================================


def test_shelf_names_are_unique():
    names = [s.name for s in SHELVES]
    assert len(names) == len(set(names)) == 10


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


def test_regression_fumarase_leaves_plain_alkenes_to_markovnikov_hydration():
    """`fumarase` was `[C]=[C].[OH2]`, so ethene and propene were substrates,
    propene gave both alcohols, and the template collided with
    `markovnikov_hydration` at the higher confidence. Found by the
    `unsaturated` shelf. The alkene now needs a carboxyl on each carbon."""
    # The control, which must hold first: the specific template, and the
    # real substrate.
    assert _products("markovnikov_hydration", ["C=CC", "O"]) == {("CC(C)O",)}
    assert _products("fumarase", ["OC(=O)/C=C/C(=O)O", "O"])

    assert _products("fumarase", ["C=C", "O"]) == set()
    assert _products("fumarase", ["C=CC", "O"]) == set()
    found = run("unsaturated", ["all"])
    assert not [d for d in found if d.template_name == "fumarase"]
    assert collisions(found) == {}


def test_regression_ozone_formation_leaves_the_oxygen_of_water_alone():
    """`[O:3]` matched H2O, so `O=O + O -> O3` and two hydrogens vanished,
    seen only by `atoms_accounted`. Found by the `redox` shelf. The atom now
    has no neighbour, no hydrogen and no charge."""
    # The control: a free oxygen atom gives ozone with nothing left over.
    assert _products("ozone_formation", ["O=O", "[O]"]) == {("O=[O+][O-]",)}

    assert _products("ozone_formation", ["O=O", "O"]) == set()
    found = run("redox", ["all"])
    assert not [d for d in found if d.template_name == "ozone_formation"]


def test_regression_no2_reduction_leaves_nitric_acid_and_water_alone():
    """`no2_reduction_by_oxygen_atom` was `[O]=[N+][O-].[O]`, so nitric acid
    read as NO2 and water as an oxygen atom: nitric acid + water gave nitrous
    acid and O2 with two hydrogens gone, seen only by `atoms_accounted`. Found
    by the `strong_acid_base` shelf. The nitrogen is now two-coordinate and
    the oxygen atom has no neighbour and no hydrogen."""
    # The control, which must hold first: NO2 and a free oxygen atom.
    assert _products("no2_reduction_by_oxygen_atom", ["O=[N+][O-]", "[O]"]) == {("O=O", "[N]=O")}
    assert _products("no2_reduction_by_oxygen_atom", ["O=[N+]([O-])O", "O"]) == set()
    found = run("strong_acid_base", ["all"])
    assert not [d for d in found if d.template_name == "no2_reduction_by_oxygen_atom"]
