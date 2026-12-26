"""Fischer-Tropsch synthesis: a chain-growth process in a fixed-arity engine.

Fischer-Tropsch converts synthesis gas to hydrocarbons over an iron or cobalt
catalyst:

    (2n+1) H2 + n CO  ->  CnH(2n+2) + n H2O

It is a useful case for this engine because it is *not* one reaction. It is
chain growth, and a real run gives a distribution of chain lengths governed by
the Anderson-Schulz-Flory parameter alpha, set by catalyst, temperature and
pressure. A reaction SMARTS fixes n at authoring time and consumes an exact
number of reactant molecules, so each n needs its own template and no
distribution can emerge. The tests below show that directly: the n=1 template
does not fire on an n=2 feed, or the other way round.

Note also that this file names a second, unrelated Fischer. The engine already
has a `fischer_esterification` template; the two share only a surname.

Carbon monoxide is one of the few common molecules whose SMILES carries formal
charges, `[C-]#[O+]`, which makes syngas a real exercise for the charge check:
the species is charge-separated yet neutral overall.

Safety note, since this names an industrial process: syngas is a carbon
monoxide stream and acutely toxic. Nothing here is a procedure, and the engine
supplies no catalyst, temperature or pressure.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate
from chemtrans.chemistry import atom_inventory, parse_molecule


CO = "[C-]#[O+]"
H2 = "[H][H]"


# --------------------------------------------------------------------------
# Representation
# --------------------------------------------------------------------------

def test_carbon_monoxide_is_charge_separated_but_neutral():
    """The formal charges sit on the atoms and cancel across the molecule."""
    co = parse_molecule(CO)
    assert co.formula == "CO"
    assert co.formal_charge == 0
    assert co.canonical_smiles == "[C-]#[O+]"


def test_formyl_cation_is_a_different_species():
    """`C#[O+]` is not carbon monoxide; writing it by mistake gives a cation,
    and the charge check in predict() would then see a different total."""
    assert parse_molecule("C#[O+]").formal_charge == 1
    assert parse_molecule("C#[O+]").formula == "CHO+"


# --------------------------------------------------------------------------
# Templates, one per chain length
# --------------------------------------------------------------------------

FT_METHANATION = ReactionTemplate(
    name="fischer_tropsch_n1",
    # CO + 3 H2 -> CH4 + H2O. The product carbon and oxygen need explicit +0,
    # or RDKit carries CO's -1 and +1 straight into methane and water.
    reaction_smarts="[C-:1]#[O+:2].[H:3][H:4].[H:5][H:6].[H:7][H:8]"
                    ">>[C+0:1]([H:3])([H:4])([H:5])[H:6].[O+0:2]([H:7])[H:8]",
    reaction_class="chain_growth",
    evidence="literature",
    confidence=0.4,
    notes="n=1 only. Catalyst, temperature, pressure and the ASF chain-length "
          "distribution are all absent.",
)

FT_CHAIN_GROWTH_N2 = ReactionTemplate(
    name="fischer_tropsch_n2",
    # 2 CO + 5 H2 -> C2H6 + 2 H2O
    reaction_smarts="[C-:1]#[O+:2].[C-:3]#[O+:4]"
                    ".[H:5][H:6].[H:7][H:8].[H:9][H:10].[H:11][H:12].[H:13][H:14]"
                    ">>[C+0:1]([H:5])([H:6])([H:7])[C+0:3]([H:8])([H:9])[H:10]"
                    ".[O+0:2]([H:11])[H:12].[O+0:4]([H:13])[H:14]",
    reaction_class="chain_growth",
    evidence="literature",
    confidence=0.3,
    notes="n=2 only, and a separate template from n=1 despite being the same "
          "chemistry.",
)

WATER_GAS_SHIFT = ReactionTemplate(
    name="water_gas_shift",
    # CO + H2O -> CO2 + H2. The H2 is created unmapped: water's hydrogens are
    # implicit, so they cannot be carried across (see the test below).
    reaction_smarts="[C-:1]#[O+:2].[OH2:3]>>[O+0:2]=[C+0:1]=[O+0:3].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.5,
    notes="Competes with chain growth on iron catalysts and sets the H2:CO "
          "ratio; not a side note in practice.",
)


def test_methanation():
    """CO + 3 H2 -> CH4 + H2O."""
    engine = ChemTransEngine([FT_METHANATION])
    predictions = engine.predict([CO, H2, H2, H2])
    assert predictions
    products = predictions[0].products
    assert sorted(m.canonical_smiles for m in products) == ["C", "O"]
    assert sorted(m.formula for m in products) == ["CH4", "H2O"]


def test_chain_growth_to_ethane():
    """2 CO + 5 H2 -> C2H6 + 2 H2O."""
    engine = ChemTransEngine([FT_CHAIN_GROWTH_N2])
    predictions = engine.predict([CO, CO] + [H2] * 5)
    assert predictions
    products = predictions[0].products
    assert sorted(m.canonical_smiles for m in products) == ["CC", "O", "O"]
    assert sorted(m.formula for m in products) == ["C2H6", "H2O", "H2O"]


def test_water_gas_shift():
    """CO + H2O -> CO2 + H2."""
    engine = ChemTransEngine([WATER_GAS_SHIFT])
    predictions = engine.predict([CO, "O"])
    assert predictions
    assert sorted(m.formula for m in predictions[0].products) == ["CO2", "H2"]


# --------------------------------------------------------------------------
# Conservation
# --------------------------------------------------------------------------

@pytest.mark.parametrize(
    "template,reactants",
    [
        pytest.param(FT_METHANATION, [CO, H2, H2, H2], id="n1"),
        pytest.param(FT_CHAIN_GROWTH_N2, [CO, CO] + [H2] * 5, id="n2"),
        pytest.param(WATER_GAS_SHIFT, [CO, "O"], id="water_gas_shift"),
    ],
)
def test_charge_is_conserved_despite_charge_separated_reactants(template, reactants):
    """CO carries +1 and -1 internally. Every total, on both sides, is zero,
    and the products must come out neutral rather than inheriting CO's
    charges."""
    engine = ChemTransEngine([template])
    for prediction in engine.predict(reactants):
        assert prediction.validation.net_charge == 0
        assert prediction.validation.checks["charge_conserved"] is True
        assert prediction.validation.valid
        assert all(m.formal_charge == 0 for m in prediction.products)


@pytest.mark.parametrize(
    "lhs,rhs,expected",
    [
        pytest.param([CO, H2, H2, H2], ["C", "O"],
                     {"C": 1, "O": 1, "H": 6}, id="n1"),
        pytest.param([CO, CO] + [H2] * 5, ["CC", "O", "O"],
                     {"C": 2, "O": 2, "H": 10}, id="n2"),
        pytest.param([CO, "O"], ["O=C=O", H2],
                     {"C": 1, "O": 2, "H": 2}, id="water_gas_shift"),
    ],
)
def test_atoms_balance_including_hydrogen(lhs, rhs, expected):
    """Hydrogen is implicit in water and methane but an explicit node in H2;
    the inventory normalises both, so these equations balance on every
    element."""
    left = atom_inventory([parse_molecule(s) for s in lhs])
    right = atom_inventory([parse_molecule(s) for s in rhs])
    assert left == right == expected


# --------------------------------------------------------------------------
# Why a template engine cannot really do Fischer-Tropsch
# --------------------------------------------------------------------------

def test_each_chain_length_needs_its_own_template():
    """A template consumes an exact number of reactant molecules, so the n=1
    template cannot fire on an n=2 feed, nor the reverse. Chain length is
    fixed when the template is written, never discovered."""
    n1 = ChemTransEngine([FT_METHANATION])
    n2 = ChemTransEngine([FT_CHAIN_GROWTH_N2])

    assert n1.predict([CO, H2, H2, H2])          # its own feed
    assert n1.predict([CO, CO] + [H2] * 5) == []  # n=2 feed
    assert n2.predict([CO, CO] + [H2] * 5)       # its own feed
    assert n2.predict([CO, H2, H2, H2]) == []     # n=1 feed


def test_no_chain_length_distribution_is_produced():
    """Given both templates and a feed that suits one of them, the engine
    returns that single outcome. A real Fischer-Tropsch run gives a
    distribution over chain lengths; alpha has no representation here, so
    there is nothing for the engine to distribute over."""
    engine = ChemTransEngine([FT_METHANATION, FT_CHAIN_GROWTH_N2])
    predictions = engine.predict([CO, H2, H2, H2])
    assert len(predictions) == 1
    assert predictions[0].template_name == "fischer_tropsch_n1"


def test_water_gas_shift_cannot_carry_waters_hydrogens_across():
    """The honest version of the shift would move water's hydrogens onto the
    H2 it forms. It cannot: the parser keeps those hydrogens implicit, so a
    template that maps them matches nothing. The working template above
    creates H2 as new unmapped atoms instead, which balances only because
    the equation happens to work out."""
    mapped = ReactionTemplate(
        name="water_gas_shift_mapped_hydrogens",
        reaction_smarts="[C-:1]#[O+:2].[O:3]([H:4])[H:5]"
                        ">>[O+0:2]=[C+0:1]=[O+0:3].[H:4][H:5]",
        evidence="hypothesis",
        confidence=0.1,
    )
    assert ChemTransEngine([mapped]).predict([CO, "O"]) == []


def test_conditions_are_absent_from_every_template():
    """Catalyst, temperature and pressure decide what Fischer-Tropsch
    actually yields, and none of them are represented."""
    for template in (FT_METHANATION, FT_CHAIN_GROWTH_N2, WATER_GAS_SHIFT):
        assert template.conditions == {}
        engine = ChemTransEngine([template])
        for prediction in engine.predict(
            [CO, H2, H2, H2] if template is FT_METHANATION
            else ([CO, CO] + [H2] * 5 if template is FT_CHAIN_GROWTH_N2
                  else [CO, "O"])
        ):
            assert prediction.conditions == {}
            assert any("hypothesis" in w for w in prediction.warnings)
