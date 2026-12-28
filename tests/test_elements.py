"""The elements' own reactions: `library.group("elements")`, eleven templates.

Hydrogen with chlorine; phosphorus with oxygen and then water; potassium with
water and chlorine; iron with oxygen and acid; copper with oxygen, chlorine
and nitric acid; silver with sulfide and air. N, C, O and Au are not here:
`birkeland_eyde`, `haber_process`, `syngas`, `hydrogen`, `ozone` and
`precious_metals` already hold their basic reactions, and `find_gaps` over
this family's equations plus those controls is what said so.

Two things in here are worth more than the per-step checks.

**RDKit reads P4 as aromatic.** `P12P3P1P23` parses to four aromatic
phosphorus atoms joined by aromatic bonds, so a SMARTS written `[P]` never
matches it and `phosphorus_combustion` first matched nothing, silently. The
template matches on atomic number. `test_p4_is_read_as_an_aromatic_cage`
pins the trap.

**Whether a metal reacts is not in the graph.** `iron_acid_displacement`
refuses copper only because its SMARTS says [Fe]; the activity series that
makes iron go and copper not is nowhere. Likewise `iron_oxidation` fires with
no water in the reactants, though rust needs it.
"""
import pytest

pytest.importorskip("rdkit")

from rdkit import Chem

from chemtrans import ChemTransEngine, library, template
from chemtrans.chemistry import atom_inventory, parse_molecule

FAMILY = "elements"
H2, O2, CL2, WATER = "[H][H]", "O=O", "ClCl", "O"
P4 = "P12P3P1P23"
P4O10 = "O=P12OP3(=O)OP(=O)(O1)OP(=O)(O2)O3"
H3PO4 = "OP(=O)(O)O"
NITRATE = "O=[N+]([O-])[O-]"
PROTON = "[H+]"

# name, reactants, product formulas -- read off RDKit, not from memory.
CASES = [
    ("hydrogen_chlorine_combustion", [H2, CL2], ["HCl", "HCl"]),
    ("phosphorus_combustion", [P4] + [O2] * 5, ["O10P4"]),
    ("phosphorus_pentoxide_hydration", [P4O10] + [WATER] * 6,
     ["H3O4P"] * 4),
    ("potassium_water_hydrogen", ["[K]", "[K]", WATER, WATER],
     ["H2", "K+", "K+", "HO-", "HO-"]),
    ("potassium_chlorination", ["[K]", "[K]", CL2],
     ["K+", "K+", "Cl-", "Cl-"]),
    ("iron_oxidation", ["[Fe]"] * 4 + [O2] * 3, ["Fe2O3", "Fe2O3"]),
    ("iron_acid_displacement", ["[Fe]", PROTON, PROTON], ["Fe+2", "H2"]),
    ("copper_oxidation", ["[Cu]", "[Cu]", O2], ["CuO", "CuO"]),
    ("copper_chlorination", ["[Cu]", CL2], ["Cl2Cu"]),
    ("copper_nitric_acid_dissolution",
     ["[Cu]", NITRATE, NITRATE] + [PROTON] * 4,
     ["Cu+2", "NO2", "NO2", "H2O", "H2O"]),
    ("silver_tarnish", ["[Ag]"] * 4 + ["S", "S", O2],
     ["Ag2S", "Ag2S", "H2O", "H2O"]),
]


def _predict(name, reactants):
    return ChemTransEngine([template(name)]).predict(reactants)


def test_the_family_loads_and_is_the_size_it_claims():
    templates = library.group(FAMILY)
    assert len(templates) == 11
    assert len(ChemTransEngine(templates).templates) == 11
    assert {t.name for t in templates} == {c[0] for c in CASES}


@pytest.mark.parametrize("name,reactants,formulas", CASES,
                         ids=[c[0] for c in CASES])
def test_each_step_fires_and_validates(name, reactants, formulas):
    predictions = _predict(name, reactants)
    assert predictions, f"{name} gave no products"
    assert sorted(m.formula for m in predictions[0].products) == sorted(formulas)
    assert predictions[0].validation.valid


@pytest.mark.parametrize(
    "lhs,rhs",
    [
        pytest.param([H2, CL2], ["Cl", "Cl"], id="hydrogen_chlorine"),
        pytest.param([P4] + [O2] * 5, [P4O10], id="phosphorus_combustion"),
        pytest.param([P4O10] + [WATER] * 6, [H3PO4] * 4, id="hydration"),
        pytest.param(["[K]"] * 2 + [WATER] * 2,
                     ["[K+]"] * 2 + ["[OH-]"] * 2 + [H2], id="potassium_water"),
        pytest.param(["[Fe]"] * 4 + [O2] * 3, ["O=[Fe][O][Fe]=O"] * 2,
                     id="iron_oxidation"),
        pytest.param(["[Cu]"] + [NITRATE] * 2 + [PROTON] * 4,
                     ["[Cu+2]"] + ["O=[N+][O-]"] * 2 + [WATER] * 2,
                     id="copper_nitric_acid"),
        pytest.param(["[Ag]"] * 4 + ["S"] * 2 + [O2],
                     ["[Ag][S][Ag]"] * 2 + [WATER] * 2, id="silver_tarnish"),
    ],
)
def test_atoms_balance(lhs, rhs):
    """Independently of the engine: the equations themselves balance."""
    left = atom_inventory([parse_molecule(s) for s in lhs])
    right = atom_inventory([parse_molecule(s) for s in rhs])
    assert left == right


def test_p4_is_read_as_an_aromatic_cage():
    """Why `phosphorus_combustion` matches [#15] and not [P]: RDKit holds the
    P4 tetrahedron as aromatic, and a SMARTS `P` is the aliphatic atom."""
    mol = Chem.MolFromSmiles(P4)
    assert all(a.GetIsAromatic() for a in mol.GetAtoms())
    assert not mol.HasSubstructMatch(Chem.MolFromSmarts("[P]"))
    assert mol.HasSubstructMatch(Chem.MolFromSmarts("[#15]~[#15]"))
    # And the template, which does match it, still builds a clean cage.
    product = _predict("phosphorus_combustion", [P4] + [O2] * 5)[0].products[0]
    assert not any(a.GetIsAromatic() for a in Chem.MolFromSmiles(
        product.canonical_smiles).GetAtoms())


def test_phosphorus_burns_and_the_oxide_takes_up_water_end_to_end():
    """P4 -> P4O10 -> 4 H3PO4, the second step fed the first's own product,
    so the cage the combustion writes is the cage the hydration reads."""
    oxide = _predict("phosphorus_combustion", [P4] + [O2] * 5)[0].products[0]
    acid = _predict("phosphorus_pentoxide_hydration",
                    [oxide.canonical_smiles] + [WATER] * 6)[0]
    assert [m.canonical_smiles for m in acid.products] == ["O=P(O)(O)O"] * 4
    assert acid.validation.valid


@pytest.mark.parametrize(
    "name,sound,wrong",
    [
        pytest.param("iron_acid_displacement", ["[Fe]", PROTON, PROTON],
                     ["[Cu]", PROTON, PROTON], id="copper_is_not_iron"),
        pytest.param("potassium_water_hydrogen",
                     ["[K]", "[K]", WATER, WATER],
                     ["[Li]", "[Li]", WATER, WATER], id="lithium_is_not_potassium"),
        pytest.param("copper_oxidation", ["[Cu]", "[Cu]", O2],
                     ["[Au]", "[Au]", O2], id="gold_does_not_burn"),
        pytest.param("silver_tarnish", ["[Ag]"] * 4 + ["S", "S", O2],
                     ["[Ag]"] * 4 + ["O", "O", O2], id="water_is_not_sulfide"),
    ],
)
def test_a_template_refuses_the_element_it_was_not_written_for(
        name, sound, wrong):
    """Control first: the sound reactants fire. Then the neighbour that does
    not. The refusal is the SMARTS naming the element, not chemistry: copper
    does not take hydrogen from acid, and nothing here knows why."""
    assert _predict(name, sound)
    assert _predict(name, wrong) == []


def test_a_firing_template_is_not_a_reaction_that_goes():
    """Rust needs water and iron_oxidation fires without any. It writes dry
    oxidation to Fe2O3; the hydrated oxide and the water are not in the
    graph."""
    reactants = ["[Fe]"] * 4 + [O2] * 3
    assert WATER not in reactants
    assert _predict("iron_oxidation", reactants)[0].validation.valid
    assert "water" in template("iron_oxidation").notes
