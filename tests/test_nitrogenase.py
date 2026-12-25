"""Biological nitrogen fixation by nitrogenase.

    N2 + 8 H+ + 8 e- + 16 ATP  ->  2 NH3 + H2 + 16 ADP + 16 Pi

The same net transformation as Haber-Bosch, at ambient temperature and
pressure instead of ~450 C and ~200 atm. Three things about it are beyond
what a reaction SMARTS can hold, and each is pinned below:

- **Eight electrons, not six.** Reducing N2 to two NH3 needs six electrons.
  Nitrogenase uses eight, and the surplus pair leaves as H2. That H2 is
  obligatory -- a mechanistic requirement of the enzyme, not a side reaction
  or an inefficiency -- so the engine's version has to produce it too, or it
  is modelling Haber-Bosch instead.
- **Electrons cannot be written.** `tests/test_electrolysis.py` covers that
  ground: a free electron has no SMILES. What is new here is that writing
  the real stoichiometry and leaving the electrons out produces an error
  whose magnitude is exactly the electron count.
- **ATP coupling.** Sixteen ATP are hydrolysed per N2. ATP, ADP and
  phosphate are all perfectly representable molecules, and the hydrolysis is
  a writable reaction -- but nothing expresses that one drives the other.
  Energy coupling is not a graph edit.

The FeMo cofactor that does the work is a Fe7MoS9C cluster with homocitrate,
which is not a thing SMILES describes either.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate
from chemtrans.chemistry import atom_inventory, parse_molecule

N2 = "N#N"
H2 = "[H][H]"
NH3 = "N"
PROTON = "[H+]"

ATP = ("Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)"
       "[C@@H](O)[C@H]1O")
ADP = "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O"
PHOSPHATE = "OP(=O)(O)O"


# Dihydrogen stands in for the proton/electron pairs the engine cannot write:
# four H2 carry the eight electrons, six hydrogens end up in ammonia and the
# remaining pair leaves as the obligatory H2. The evolved H2 is assembled from
# hydrogens of two different reactant molecules rather than passed through
# intact, since it is a product of the reaction and not a spectator.
NITROGENASE = ReactionTemplate(
    name="nitrogenase",
    reaction_smarts="[N:1]#[N:2].[H:3][H:4].[H:5][H:6].[H:7][H:8].[H:9][H:10]"
                    ">>[N:1]([H:3])([H:4])[H:5].[N:2]([H:6])([H:7])[H:9]"
                    ".[H:8][H:10]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "1.18.6.1", "enzyme": "nitrogenase",
                "temperature_C": "ambient", "pressure_atm": "1",
                "cofactor": "FeMo-co", "atp_per_n2": "16"},
    notes="Surrogate: H2 stands in for the 8 H+/e- pairs, which cannot be "
          "written. The evolved H2 is obligatory, not an inefficiency.",
)

# The real stoichiometry, with the electrons necessarily left out.
NITROGENASE_WITHOUT_ELECTRONS = ReactionTemplate(
    name="nitrogenase_missing_electrons",
    reaction_smarts="[N:1]#[N:2].[H+:3].[H+:4].[H+:5].[H+:6].[H+:7].[H+:8]"
                    ".[H+:9].[H+:10]"
                    ">>[N+0:1]([H+0:3])([H+0:4])[H+0:5]"
                    ".[N+0:2]([H+0:6])([H+0:7])[H+0:8].[H+0:9][H+0:10]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.6,
    notes="Not usable: the eight electrons cannot be written.",
)

ATP_HYDROLYSIS = ReactionTemplate(
    name="atp_hydrolysis",
    reaction_smarts="[O:1][P:2](=[O:3])([O:4])[O:5][P:6](=[O:7])([O:8])[OX2H1:9]"
                    ".[OH2:10]"
                    ">>[O:1][P:2](=[O:3])([O:4])[O:10]"
                    ".[O:5][P:6](=[O:7])([O:8])[O:9]",
    evidence="literature",
    confidence=0.6,
)

# For contrast only; the real one lives in tests/test_haber_process.py.
HABER = ReactionTemplate(
    name="haber_bosch",
    reaction_smarts="[N:1]#[N:2].[H:3][H:4].[H:5][H:6].[H:7][H:8]"
                    ">>[N:1]([H:3])([H:4])[H:5].[N:2]([H:6])([H:7])[H:8]",
    evidence="literature",
    confidence=0.9,
    conditions={"temperature_C": "450", "pressure_atm": "200",
                "catalyst": "iron"},
)


# ==========================================================================
# The reaction
# ==========================================================================

def test_nitrogenase_reduces_dinitrogen_to_ammonia():
    engine = ChemTransEngine([NITROGENASE])
    out = engine.predict([N2, H2, H2, H2, H2], top_k=5)
    assert out
    products = sorted(m.canonical_smiles for m in out[0].products)
    assert products == ["N", "N", "[H][H]"]


def test_the_evolved_hydrogen_is_obligatory():
    """Eight electrons for a six-electron reduction. The surplus pair leaves
    as H2, every time, which is what distinguishes the enzyme's
    stoichiometry from Haber-Bosch's."""
    engine = ChemTransEngine([NITROGENASE])
    products = [m.canonical_smiles for m in
                engine.predict([N2, H2, H2, H2, H2], top_k=1)[0].products]
    assert products.count("N") == 2
    assert products.count("[H][H]") == 1


def test_nitrogenase_conserves_atoms():
    left = atom_inventory([parse_molecule(N2)] + [parse_molecule(H2)] * 4)
    right = atom_inventory([parse_molecule(NH3), parse_molecule(NH3),
                            parse_molecule(H2)])
    assert left == right == {"N": 2, "H": 8}


def test_haber_needs_three_equivalents_where_nitrogenase_needs_four():
    """The extra equivalent is the whole difference in stoichiometry, and it
    is why nitrogenase cannot be modelled by the Haber template."""
    haber = atom_inventory([parse_molecule(N2)] + [parse_molecule(H2)] * 3)
    assert haber == {"N": 2, "H": 6}
    nitrogenase = atom_inventory([parse_molecule(N2)] + [parse_molecule(H2)] * 4)
    assert nitrogenase["H"] - haber["H"] == 2


# ==========================================================================
# The electrons
# ==========================================================================

def test_the_real_stoichiometry_fails_the_charge_check():
    """Writing N2 + 8 H+ -> 2 NH3 + H2 with the electrons left out gives the
    right atoms and the wrong charge. The error is not incidental: its
    magnitude is exactly the number of electrons that could not be written.
    """
    engine = ChemTransEngine([NITROGENASE_WITHOUT_ELECTRONS])
    prediction = engine.predict([N2] + [PROTON] * 8, top_k=1)[0]
    report = prediction.validation

    assert sorted(m.canonical_smiles for m in prediction.products) == \
        ["N", "N", "[H][H]"]
    assert report.net_charge == 0
    assert not report.valid
    assert abs(8 - report.net_charge) == 8      # the eight missing electrons
    assert any("charge" in e.lower() for e in report.errors)


def test_the_atoms_balance_even_though_the_charge_does_not():
    """Atom accounting alone would pass this reaction. The charge check is
    what catches it, which is the point of having both."""
    left = atom_inventory([parse_molecule(N2)] + [parse_molecule(PROTON)] * 8)
    right = atom_inventory([parse_molecule(NH3), parse_molecule(NH3),
                            parse_molecule(H2)])
    assert left == right


# ==========================================================================
# ATP: the molecules are writable, the coupling is not
# ==========================================================================

def test_atp_adp_and_phosphate_are_all_representable():
    atp, adp, pi = (parse_molecule(ATP), parse_molecule(ADP),
                    parse_molecule(PHOSPHATE))
    assert atp.formula == "C10H16N5O13P3"
    assert adp.formula == "C10H15N5O10P2"
    assert pi.formula == "H3O4P"


def test_atp_hydrolysis_is_a_writable_reaction():
    engine = ChemTransEngine([ATP_HYDROLYSIS])
    out = engine.predict([ATP, "O"], top_k=5)
    formulas = [sorted(m.formula for m in p.products) for p in out]
    assert ["C10H15N5O10P2", "H3O4P"] in formulas   # ADP + Pi


def test_atp_hydrolysis_conserves_atoms():
    left = atom_inventory([parse_molecule(ATP), parse_molecule("O")])
    right = atom_inventory([parse_molecule(ADP), parse_molecule(PHOSPHATE)])
    assert left == right


def test_the_template_cannot_say_which_phosphate_bond_is_cleaved():
    """Both phosphoanhydride bonds match, so the engine offers ADP + Pi and
    AMP + pyrophosphate alike. Nitrogenase does the former; nothing in the
    template expresses that."""
    engine = ChemTransEngine([ATP_HYDROLYSIS])
    formulas = [sorted(m.formula for m in p.products)
                for p in engine.predict([ATP, "O"], top_k=5)]
    assert ["C10H15N5O10P2", "H3O4P"] in formulas    # ADP + Pi
    assert ["C10H14N5O7P", "H4O7P2"] in formulas     # AMP + pyrophosphate


def test_nothing_couples_atp_hydrolysis_to_nitrogen_reduction():
    """Sixteen ATP per N2 is the defining cost of biological fixation. Both
    halves are expressible on their own and there is no way to tie them
    together: the engine has no notion of one reaction driving another, and
    the figure survives only as unchecked free text."""
    engine = ChemTransEngine([NITROGENASE, ATP_HYDROLYSIS])
    # Each fires independently of the other.
    assert engine.predict([N2, H2, H2, H2, H2], top_k=1)
    assert engine.predict([ATP, "O"], top_k=1)
    # Reducing N2 consumes no ATP, and hydrolysing ATP fixes no nitrogen.
    fixation = engine.predict([N2, H2, H2, H2, H2], top_k=1)[0]
    assert all("P" not in m.formula for m in fixation.products)
    assert NITROGENASE.conditions["atp_per_n2"] == "16"


# ==========================================================================
# The enzyme and its cofactor
# ==========================================================================

def test_the_enzyme_and_its_cofactor_cannot_appear_in_the_template():
    assert NITROGENASE.conditions["cofactor"] == "FeMo-co"
    for token in ("nitrogenase", "FeMo", "Fe7MoS9C", "ATP"):
        assert token not in NITROGENASE.reaction_smarts


def test_a_meaningless_metallocluster_still_sanitizes():
    """FeMo-co is a Fe7MoS9C cluster with homocitrate. Writing something that
    merely looks like one gives a molecule the engine accepts without
    complaint -- it checks valence and sanitization, not chemical sense. A
    curator gets no warning that the cofactor is nonsense."""
    cluster = parse_molecule("[Fe][Mo][S][C]")
    assert cluster.formula == "CFeMoS"
    # Four atoms, where the real cluster has seven irons and nine sulfurs
    # before the homocitrate ligand is counted at all.
    assert atom_inventory([cluster]) == {"Fe": 1, "Mo": 1, "S": 1, "C": 1}


def test_ambient_conditions_are_free_text_the_engine_never_reads():
    """Nitrogenase works at 1 atm and ambient temperature; Haber-Bosch needs
    ~450 C and ~200 atm for the same net transformation. The engine applies
    both graph edits identically and ranks them only by `confidence`."""
    assert NITROGENASE.conditions["pressure_atm"] == "1"
    assert HABER.conditions["pressure_atm"] == "200"
    engine = ChemTransEngine([NITROGENASE, HABER])
    out = engine.predict([N2, H2, H2, H2], top_k=1)[0]
    assert sorted(m.canonical_smiles for m in out.products) == ["N", "N"]
    # The only thing that ordered these was the confidence scalar. Nothing
    # read the 200 atm, and nothing would have objected at 1 atm either.
    assert out.template_name == "haber_bosch"
    assert HABER.confidence > NITROGENASE.confidence
