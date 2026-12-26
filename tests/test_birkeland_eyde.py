"""The Birkeland-Eyde process: nitrogen fixation in an electric arc.

    N2 + O2  ->  2 NO              arc, ~3000 C, then quenched
    2 NO + O2  ->  2 NO2
    3 NO2 + H2O  ->  2 HNO3 + NO   disproportionation
    2 HNO3 + Ca(OH)2  ->  Ca(NO3)2 + 2 H2O    "Norwegian saltpetre"

The first industrial nitrogen fixation, commercialised in 1905 and displaced
by Haber-Bosch within two decades on energy cost alone. It is enjoying a
second life as plasma fixation, because it needs only air and electricity --
no hydrogen -- and tolerates intermittent renewable supply.

The chemistry here is unusually hostile to this engine, and most of the file
is about why:

- **Radicals.** NO, NO2 and the atomic N and O of the Zeldovich chain all
  carry unpaired electrons. RDKit fills an unsatisfied valence with implicit
  hydrogen unless told not to, so a template written the obvious way returns
  HNO where it meant NO -- silently, and reported as valid.
- **Mass balance is never checked.** That silent substitution invents two
  hydrogen atoms out of air and `validate_molecules` still returns
  `valid=True`, because it checks sanitization and charge and nothing
  compares the reactant atoms with the product atoms. `atom_inventory`
  exists and would catch it; nothing calls it. This is the sharpest finding
  in the file and is pinned below.
- **Resonance forms are distinct molecules.** NO2 written two equally valid
  ways gives two different canonical SMILES, so the engine holds two
  identities for one species.
- **The quench is the process.** (Computable since, with
  `chemtrans/thermo.py`; see the last test here.) NO is thermodynamically
  unstable at room
  temperature; the arc makes it only because the gas is cooled in
  milliseconds, trapping it kinetically. Nothing represents that, so the
  engine models the easy half of a process whose difficulty was entirely in
  the other half.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate
from chemtrans.chemistry import atom_inventory, parse_molecule

N2 = "N#N"
O2 = "O=O"
NO = "[N]=O"
NO2 = "O=[N+][O-]"          # charge-separated; see the representation tests
HNO3 = "O[N+](=O)[O-]"
WATER = "O"
ATOMIC_O = "[O]"
ATOMIC_N = "[N]"
CA_HYDROXIDE = "[Ca+2].[OH-].[OH-]"
CA_NITRATE = "[Ca+2].[O-][N+](=O)[O-].[O-][N+](=O)[O-]"

ARC_CONDITIONS = {"temperature_C": "3000", "quench": "required",
                  "energy_MJ_per_mol_N": "~2-3", "feedstock": "air"}

# [NH0:] is load-bearing throughout: without it RDKit adds implicit hydrogen
# to every radical nitrogen and the products are quietly the wrong molecules.
ARC = ReactionTemplate(
    name="birkeland_eyde_arc",
    reaction_smarts="[N:1]#[N:2].[O:3]=[O:4]>>[NH0:1]=[O:3].[NH0:2]=[O:4]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.8,
    conditions=ARC_CONDITIONS,
    notes="Endothermic, +180 kJ/mol. The NO survives only because the gas is "
          "quenched in milliseconds; nothing here represents that.",
)

NO_OXIDATION = ReactionTemplate(
    name="no_oxidation",
    reaction_smarts="[NH0:1]=[O:2].[NH0:3]=[O:4].[O:5]=[O:6]"
                    ">>[O:2]=[N+H0:1][O-:5].[O:4]=[N+H0:3][O-:6]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.8,
)

DISPROPORTIONATION = ReactionTemplate(
    name="no2_disproportionation",
    reaction_smarts="[O:1]=[N+:2][O-:3].[O:4]=[N+:5][O-:6].[O:7]=[N+:8][O-:9]"
                    ".[OH2:10]"
                    ">>[OH1+0:10][N+:2](=[O:1])[O-:3]"
                    ".[OH1+0:9][N+:5](=[O:4])[O-:6].[NH0+0:8]=[O+0:7]",
    evidence="literature",
    confidence=0.7,
    notes="Two nitrogens are oxidised to +5 and one reduced to +2. "
          "chemtrans.oxidation.analyze_redox reports that; the template "
          "itself still only describes the graph edit.",
)

# The Zeldovich chain the arc actually proceeds by.
ZELDOVICH_1 = ReactionTemplate(
    name="zeldovich_o_plus_n2",
    reaction_smarts="[O:1].[N:2]#[N:3]>>[NH0:2]=[O:1].[NH0:3]",
    evidence="literature", confidence=0.7)

ZELDOVICH_2 = ReactionTemplate(
    name="zeldovich_n_plus_o2",
    reaction_smarts="[N:1].[O:2]=[O:3]>>[NH0:1]=[O:2].[OH0:3]",
    evidence="literature", confidence=0.7)


def inventory(*smiles):
    return atom_inventory([parse_molecule(s) for s in smiles])


# ==========================================================================
# The route
# ==========================================================================

def test_the_arc_fixes_nitrogen_as_nitric_oxide():
    out = ChemTransEngine([ARC]).predict([N2, O2], top_k=3)
    assert out
    products = sorted(m.canonical_smiles for m in out[0].products)
    assert products == [NO, NO]
    assert sorted(m.formula for m in out[0].products) == ["NO", "NO"]


def test_nitric_oxide_is_oxidised_to_nitrogen_dioxide():
    out = ChemTransEngine([NO_OXIDATION]).predict([NO, NO, O2], top_k=3)
    assert out
    assert sorted(m.formula for m in out[0].products) == ["NO2", "NO2"]


def test_nitrogen_dioxide_disproportionates_to_nitric_acid():
    out = ChemTransEngine([DISPROPORTIONATION]).predict(
        [NO2, NO2, NO2, WATER], top_k=3)
    assert out
    assert sorted(m.formula for m in out[0].products) == ["HNO3", "HNO3", "NO"]


@pytest.mark.parametrize("label,left,right", [
    ("arc", (N2, O2), (NO, NO)),
    ("oxidation", (NO, NO, O2), (NO2, NO2)),
    ("disproportionation", (NO2, NO2, NO2, WATER), (HNO3, HNO3, NO)),
    ("neutralisation", (HNO3, HNO3, CA_HYDROXIDE), (CA_NITRATE, WATER, WATER)),
])
def test_every_step_conserves_atoms(label, left, right):
    assert inventory(*left) == inventory(*right)


def test_the_product_is_a_calcium_nitrate_fertiliser():
    """Norwegian saltpetre, the thing the process was built to sell."""
    assert parse_molecule(CA_NITRATE).formula == "CaN2O6"
    assert parse_molecule(CA_NITRATE).formal_charge == 0


def test_the_zeldovich_chain_runs_through_atomic_radicals():
    engine = ChemTransEngine([ZELDOVICH_1, ZELDOVICH_2])
    first = engine.predict([ATOMIC_O, N2], top_k=2)[0]
    assert sorted(m.formula for m in first.products) == ["N", "NO"]
    second = engine.predict([ATOMIC_N, O2], top_k=2)[0]
    assert sorted(m.formula for m in second.products) == ["NO", "O"]
    # Chain-propagating: each step regenerates the other's radical.
    assert inventory(ATOMIC_O, N2) == inventory(NO, ATOMIC_N)


# ==========================================================================
# Mass balance is not checked
# ==========================================================================

def test_inventing_atoms_is_caught_by_the_mass_balance_check():
    """Written the obvious way, without [NH0:], the arc template produces
    two HNO from N2 and O2 -- two hydrogen atoms conjured from a feedstock
    that contains none. `validate_molecules` compares the product atoms
    against the reactants' and rejects it.
    """
    naive = ReactionTemplate(
        name="arc_without_h0",
        reaction_smarts="[N:1]#[N:2].[O:3]=[O:4]>>[N:1]=[O:3].[N:2]=[O:4]",
        evidence="literature", confidence=0.8)
    prediction = ChemTransEngine([naive]).predict([N2, O2], top_k=1)[0]

    assert [m.formula for m in prediction.products] == ["HNO", "HNO"]
    reactants = inventory(N2, O2)
    products = atom_inventory(list(prediction.products))
    assert reactants == {"N": 2, "O": 2}
    assert products == {"N": 2, "O": 2, "H": 2}     # two hydrogens from nowhere
    assert reactants != products

    # And it is caught.
    report = prediction.validation
    assert not report.valid
    assert report.atom_delta == {"H": 2}
    assert report.checks["atoms_conserved"] is False
    assert report.checks["no_atoms_created"] is False
    assert any("no reactant supplied" in e for e in report.errors)
    # Charge alone would have waved it through.
    assert report.checks["charge_conserved"] is True


def test_atom_inventory_underpins_the_check():
    """The comparison the check performs, done by hand."""
    assert inventory(N2, O2) != inventory("N=O", "N=O")
    assert inventory(N2, O2) == inventory(NO, NO)


# ==========================================================================
# Representing radicals and oxides of nitrogen
# ==========================================================================

@pytest.mark.parametrize("spelling", ["O=[N]=O", "[N](=O)=O"])
def test_the_common_spellings_of_nitrogen_dioxide_are_rejected(spelling):
    """NO2's textbook structure has no valid SMILES here; it has to be
    written charge-separated."""
    with pytest.raises(ValueError):
        parse_molecule(spelling)


def test_nitrogen_dioxide_needs_the_charge_separated_form():
    no2 = parse_molecule(NO2)
    assert no2.formula == "NO2"
    assert no2.formal_charge == 0


def test_a_plausible_spelling_of_nitric_oxide_is_a_different_molecule():
    """`N=O` looks like nitric oxide and is nitroxyl: RDKit satisfies the
    nitrogen's valence with an implicit hydrogen and says nothing. The
    radical has to be forced with brackets."""
    assert parse_molecule("N=O").formula == "HNO"
    assert parse_molecule(NO).formula == "NO"
    assert parse_molecule("N=O").canonical_smiles != \
        parse_molecule(NO).canonical_smiles


def test_two_resonance_forms_of_nitrogen_dioxide_are_two_molecules():
    """Both are valid depictions of one species. The engine holds them as
    distinct canonical SMILES, so a route that produces one will not match a
    target written as the other."""
    a, b = parse_molecule("O=[N+][O-]"), parse_molecule("[O]N=O")
    assert a.formula == b.formula == "NO2"
    assert a.formal_charge == b.formal_charge == 0
    assert atom_inventory([a]) == atom_inventory([b])
    assert a.canonical_smiles != b.canonical_smiles


def test_dioxygen_is_written_in_its_wrong_electronic_state():
    """Ground-state O2 is a triplet diradical. The ordinary SMILES gives the
    closed-shell singlet, a genuinely different electronic state and the one
    that matters for plasma chemistry. Both share a formula."""
    from rdkit import Chem
    singlet = Chem.MolFromSmiles("O=O")
    triplet = Chem.MolFromSmiles("[O][O]")
    assert sum(a.GetNumRadicalElectrons() for a in singlet.GetAtoms()) == 0
    assert sum(a.GetNumRadicalElectrons() for a in triplet.GetAtoms()) == 2
    assert parse_molecule("O=O").formula == parse_molecule("[O][O]").formula


# ==========================================================================
# What the process actually turned on
# ==========================================================================

def test_the_quench_has_no_representation_in_the_template():
    """NO is unstable with respect to N2 and O2 at room temperature. The arc
    yields it only because the gas is cooled within milliseconds, trapping it
    kinetically. The engine applies the graph edit and reports NO as though
    it simply sat there. `chemtrans.thermo` can now express both halves of
    that; the template still cannot, which is what this pins."""
    assert ARC.conditions["quench"] == "required"
    for token in ("quench", "3000", "millisecond"):
        assert token not in ARC.reaction_smarts
    # Nothing stops the reverse edit being written either.
    reverse = ChemTransEngine([ReactionTemplate(
        name="no_decomposition",
        reaction_smarts="[NH0:1]=[O:2].[NH0:3]=[O:4]>>[N:1]#[N:3].[O:2]=[O:4]",
        evidence="literature", confidence=0.8)])
    assert reverse.predict([NO, NO], top_k=1)


def test_the_quench_is_expressible_with_the_thermodynamics_module():
    """The reason the arc works, in numbers.

    Decomposition of NO is overwhelmingly favoured at room temperature --
    an equilibrium constant around 1e30 -- and the gas survives anyway
    because nothing happens at a measurable rate once it is cold. Hot, it
    equilibrates instantly. Cooling in milliseconds is therefore not an
    incidental detail of the plant but the entire reason there is a
    product.

    The activation energy below is illustrative, the right order for an
    uncatalysed bond-breaking step rather than a measured value.
    """
    from chemtrans import (
        Kinetics,
        arrhenius_rate,
        half_life_first_order,
        reaction_thermodynamics,
    )

    decomposition = reaction_thermodynamics(
        [("[N]=O", 2)], [("N#N", 1), ("O=O", 1)])
    assert decomposition.spontaneous
    assert decomposition.equilibrium_constant > 1e25

    illustrative = Kinetics(a_factor=1e13, activation_energy=300.0,
                            source="illustrative, not measured")
    assert half_life_first_order(arrhenius_rate(illustrative, 3000.0)) < 1e-6
    assert half_life_first_order(arrhenius_rate(illustrative, 298.15)) > 1e27

    # The arc itself: endothermic, and hopeless until it is very hot.
    arc = reaction_thermodynamics([("N#N", 1), ("O=O", 1)], [("[N]=O", 2)])
    assert arc.delta_h > 180
    assert arc.equilibrium_constant < 1e-25


def test_the_endothermicity_and_energy_cost_are_free_text():
    """+180 kJ/mol, and ~2-3 MJ per mol of fixed nitrogen in practice. That
    figure is why Haber-Bosch displaced the process, and it is the whole
    subject of present-day plasma research. `conditions` carries it as a
    string and nothing reads it; the enthalpy itself is computable from
    `chemtrans.thermo`, but the practical energy cost -- which includes
    every inefficiency of the plant -- is not a thermodynamic quantity and
    remains free text."""
    assert ARC.conditions["energy_MJ_per_mol_N"] == "~2-3"
    out = ChemTransEngine([ARC]).predict([N2, O2], top_k=1)[0]
    assert not hasattr(out, "enthalpy")
    assert not hasattr(out, "energy")


def test_the_disproportionation_is_visible_to_the_redox_analysis():
    """Of the three nitrogens, two are oxidised to +5 and one reduced to
    +2. The template still describes only a graph edit, and validation
    still says nothing about it -- but `analyze_redox` reports it, which is
    what this test used to record as impossible."""
    from chemtrans import analyze_redox

    out = ChemTransEngine([DISPROPORTIONATION]).predict(
        [NO2, NO2, NO2, WATER], top_k=1)[0]
    formulas = sorted(m.formula for m in out.products)
    assert formulas == ["HNO3", "HNO3", "NO"]
    assert out.validation.net_charge == 0
    assert "oxidation_state" not in out.validation.checks   # still not a check

    report = analyze_redox([NO2, NO2, NO2, WATER],
                           [m.canonical_smiles for m in out.products])
    assert report.disproportionated == ["N"]
    assert report.changes["N"]["products"] == [2, 5, 5]
