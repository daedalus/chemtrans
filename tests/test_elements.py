"""The elements' own reactions: `library.group("elements")`, 89 templates.

Hydrogen with chlorine; phosphorus with oxygen and then water; potassium with
water and chlorine; iron with oxygen and acid; copper with oxygen, chlorine
and nitric acid; silver with sulfide and air; then lithium, sodium, magnesium,
calcium, aluminium, zinc, silicon and sulfur with their usual partners, and
the halogens displacing one another. The basic elements added later are
beryllium, boron, barium, titanium, chromium, manganese, cobalt, nickel, tin,
lead and mercury: oxides where they are characteristic, water for barium and
acid displacement for manganese and cobalt. Then rubidium, caesium and
strontium with water, oxygen or chlorine; gallium and indium with acid;
germanium, selenium, tellurium, antimony, bismuth, zirconium, cadmium,
molybdenum and tungsten with oxygen, plus cadmium with acid. A third batch
adds arsenic, vanadium, hafnium, yttrium, scandium, thallium, xenon,
ruthenium, rhodium, iridium and osmium: oxides for most, vanadium and
thallium with acid, and xenon with fluorine. A fourth batch adds niobium and
tantalum pentachlorides, rhenium(VII) oxide, and palladium and platinum
oxides. A fifth batch adds the trivalent lanthanides as one oxidation
template, plus cerium dioxide and thorium dioxide. A sixth batch adds
praseodymium, terbium and promethium with acid, technetium(VII) oxide,
polonium dioxide, radium and francium with water, and astatine, actinium and
protactinium. N, C, O and Au
are not here: `birkeland_eyde`, `haber_process`, `syngas`, `hydrogen`,
`ozone` and `precious_metals` already hold their basic reactions, and
`find_gaps` over this family's equations plus those controls is what said so.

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
    ("lithium_water_hydrogen", ["[Li]", "[Li]", WATER, WATER],
     ["H2", "Li+", "Li+", "HO-", "HO-"]),
    ("lithium_chlorination", ["[Li]", "[Li]", CL2],
     ["Li+", "Li+", "Cl-", "Cl-"]),
    ("sodium_chlorination", ["[Na]", "[Na]", CL2],
     ["Na+", "Na+", "Cl-", "Cl-"]),
    ("magnesium_combustion", ["[Mg]", "[Mg]", O2], ["MgO", "MgO"]),
    ("magnesium_acid_displacement", ["[Mg]", PROTON, PROTON],
     ["Mg+2", "H2"]),
    ("calcium_water_hydrogen", ["[Ca]", WATER, WATER],
     ["Ca+2", "H2", "HO-", "HO-"]),
    ("calcium_combustion", ["[Ca]", "[Ca]", O2], ["CaO", "CaO"]),
    ("aluminium_oxidation", ["[Al]"] * 4 + [O2] * 3, ["Al2O3", "Al2O3"]),
    ("aluminium_acid_displacement", ["[Al]"] * 2 + [PROTON] * 6,
     ["Al+3", "Al+3", "H2", "H2", "H2"]),
    ("zinc_oxidation", ["[Zn]", "[Zn]", O2], ["OZn", "OZn"]),
    ("silicon_oxidation", ["[Si]", O2], ["O2Si"]),
    ("iron_sulfide_formation", ["[Fe]", "[S]"], ["FeS"]),
    ("hydrogen_sulfide_formation", [H2, "[S]"], ["H2S"]),
    ("chlorine_displaces_bromide", [CL2, "[Br-]", "[Br-]"],
     ["Br2", "Cl-", "Cl-"]),
    ("chlorine_displaces_iodide", [CL2, "[I-]", "[I-]"],
     ["I2", "Cl-", "Cl-"]),
    ("bromine_displaces_iodide", ["BrBr", "[I-]", "[I-]"],
     ["I2", "Br-", "Br-"]),
    ("hydrogen_bromine_combustion", [H2, "BrBr"], ["HBr", "HBr"]),
    ("beryllium_oxidation", ["[Be]", "[Be]", O2], ["BeO", "BeO"]),
    ("boron_oxidation", ["[B]"] * 4 + [O2] * 3, ["B2O3", "B2O3"]),
    ("barium_oxidation", ["[Ba]", "[Ba]", O2], ["BaO", "BaO"]),
    ("barium_water_hydrogen", ["[Ba]", WATER, WATER],
     ["Ba+2", "H2", "HO-", "HO-"]),
    ("titanium_oxidation", ["[Ti]", O2], ["O2Ti"]),
    ("chromium_oxidation", ["[Cr]"] * 4 + [O2] * 3,
     ["Cr2O3", "Cr2O3"]),
    ("manganese_acid_displacement", ["[Mn]", PROTON, PROTON],
     ["Mn+2", "H2"]),
    ("cobalt_acid_displacement", ["[Co]", PROTON, PROTON],
     ["Co+2", "H2"]),
    ("nickel_oxidation", ["[Ni]", "[Ni]", O2], ["NiO", "NiO"]),
    ("tin_oxidation", ["[Sn]", O2], ["O2Sn"]),
    ("lead_oxidation", ["[Pb]", "[Pb]", O2], ["OPb", "OPb"]),
    ("mercury_oxidation", ["[Hg]", "[Hg]", O2], ["HgO", "HgO"]),
    ("mercury_sulfide_formation", ["[Hg]", "[S]"], ["HgS"]),
    ("rubidium_water_hydrogen", ["[Rb]", "[Rb]", WATER, WATER],
     ["H2", "Rb+", "Rb+", "HO-", "HO-"]),
    ("rubidium_chlorination", ["[Rb]", "[Rb]", CL2],
     ["Rb+", "Rb+", "Cl-", "Cl-"]),
    ("caesium_water_hydrogen", ["[Cs]", "[Cs]", WATER, WATER],
     ["H2", "Cs+", "Cs+", "HO-", "HO-"]),
    ("caesium_chlorination", ["[Cs]", "[Cs]", CL2],
     ["Cs+", "Cs+", "Cl-", "Cl-"]),
    ("strontium_oxidation", ["[Sr]", "[Sr]", O2], ["OSr", "OSr"]),
    ("strontium_water_hydrogen", ["[Sr]", WATER, WATER],
     ["H2", "HO-", "HO-", "Sr+2"]),
    ("gallium_acid_displacement", ["[Ga]", "[Ga]"] + [PROTON] * 6,
     ["Ga+3", "Ga+3", "H2", "H2", "H2"]),
    ("indium_acid_displacement", ["[In]", "[In]"] + [PROTON] * 6,
     ["H2", "H2", "H2", "In+3", "In+3"]),
    ("germanium_oxidation", ["[Ge]", O2], ["GeO2"]),
    ("selenium_oxidation", ["[Se]", O2], ["O2Se"]),
    ("tellurium_oxidation", ["[Te]", O2], ["O2Te"]),
    ("antimony_oxidation", ["[Sb]"] * 4 + [O2] * 3,
     ["O3Sb2", "O3Sb2"]),
    ("bismuth_oxidation", ["[Bi]"] * 4 + [O2] * 3,
     ["Bi2O3", "Bi2O3"]),
    ("zirconium_oxidation", ["[Zr]", O2], ["O2Zr"]),
    ("cadmium_oxidation", ["[Cd]", "[Cd]", O2], ["CdO", "CdO"]),
    ("cadmium_acid_displacement", ["[Cd]", PROTON, PROTON],
     ["Cd+2", "H2"]),
    ("molybdenum_oxidation", ["[Mo]", "[Mo]"] + [O2] * 3,
     ["MoO3", "MoO3"]),
    ("tungsten_oxidation", ["[W]", "[W]"] + [O2] * 3,
     ["O3W", "O3W"]),
    ("arsenic_oxidation", ["[As]"] * 4 + [O2] * 3,
     ["As2O3", "As2O3"]),
    ("vanadium_acid_displacement", ["[V]", PROTON, PROTON],
     ["H2", "V+2"]),
    ("hafnium_oxidation", ["[Hf]", O2], ["HfO2"]),
    ("yttrium_oxidation", ["[Y]"] * 4 + [O2] * 3,
     ["O3Y2", "O3Y2"]),
    ("scandium_oxidation", ["[Sc]"] * 4 + [O2] * 3,
     ["O3Sc2", "O3Sc2"]),
    ("thallium_acid_displacement", ["[Tl]", "[Tl]", PROTON, PROTON],
     ["H2", "Tl+", "Tl+"]),
    ("thallium_oxidation", ["[Tl]"] * 4 + [O2],
     ["OTl2", "OTl2"]),
    ("xenon_difluoride_formation", ["[Xe]", "FF"], ["F2Xe"]),
    ("ruthenium_oxidation", ["[Ru]", O2], ["O2Ru"]),
    ("rhodium_oxidation", ["[Rh]"] * 4 + [O2] * 3,
     ["O3Rh2", "O3Rh2"]),
    ("iridium_oxidation", ["[Ir]", O2], ["IrO2"]),
    ("osmium_oxidation", ["[Os]", O2, O2], ["O4Os"]),
    ("niobium_chlorination",
     ["[Nb]", "[Nb]"] + ["ClCl"] * 5, ["Cl5Nb", "Cl5Nb"]),
    ("tantalum_chlorination",
     ["[Ta]", "[Ta]"] + ["ClCl"] * 5, ["Cl5Ta", "Cl5Ta"]),
    ("rhenium_oxidation", ["[Re]"] * 4 + [O2] * 7,
     ["O7Re2", "O7Re2"]),
    ("palladium_oxidation", ["[Pd]", "[Pd]", O2], ["OPd", "OPd"]),
    ("platinum_oxidation", ["[Pt]", O2], ["O2Pt"]),
    ("lanthanide_oxidation", ["[La]"] * 4 + [O2] * 3,
     ["La2O3", "La2O3"]),
    ("cerium_oxidation", ["[Ce]", O2], ["CeO2"]),
    ("thorium_oxidation", ["[Th]", O2], ["O2Th"]),
    ("praseodymium_acid_displacement", ["[Pr]", "[Pr]"] + [PROTON] * 6,
     ["H2", "H2", "H2", "Pr+3", "Pr+3"]),
    ("terbium_acid_displacement", ["[Tb]", "[Tb]"] + [PROTON] * 6,
     ["H2", "H2", "H2", "Tb+3", "Tb+3"]),
    ("promethium_acid_displacement", ["[Pm]", "[Pm]"] + [PROTON] * 6,
     ["H2", "H2", "H2", "Pm+3", "Pm+3"]),
    ("technetium_oxidation", ["[Tc]"] * 4 + [O2] * 7,
     ["O7Tc2", "O7Tc2"]),
    ("polonium_oxidation", ["[Po]", O2], ["O2Po"]),
    ("radium_water_hydrogen", ["[Ra]", WATER, WATER],
     ["H2", "HO-", "HO-", "Ra+2"]),
    ("francium_water_hydrogen",
     ["[Fr]", "[Fr]", WATER, WATER],
     ["H2", "Fr+", "Fr+", "HO-", "HO-"]),
    ("hydrogen_astatide_formation", ["[At-]", PROTON], ["HAt"]),
    ("actinium_acid_displacement", ["[Ac]", "[Ac]"] + [PROTON] * 6,
     ["H2", "H2", "H2", "Ac+3", "Ac+3"]),
    ("protactinium_chlorination",
     ["[Pa]", "[Pa]"] + ["ClCl"] * 5, ["Cl5Pa", "Cl5Pa"]),
    ("neon_protonation", ["[Ne]", "[H+]"], ["HNe+"]),
    ("argon_protonation", ["[Ar]", "[H+]"], ["HAr+"]),
    ("krypton_protonation", ["[Kr]", "[H+]"], ["HKr+"]),
    ("radon_protonation", ["[Rn]", "[H+]"], ["HRn+"]),
]

#: Lanthanides in the shared `lanthanide_oxidation` template; each gives its
#: sesquioxide. Ce, Pr, Tb and Pm are deliberately absent.
TRIVALENT_LANTHANIDES = [
    "La", "Nd", "Sm", "Eu", "Gd", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
]


def _predict(name, reactants):
    return ChemTransEngine([template(name)]).predict(reactants)


def test_the_family_loads_and_is_the_size_it_claims():
    templates = library.group(FAMILY)
    assert len(templates) == 93
    assert len(ChemTransEngine(templates).templates) == 93
    assert {t.name for t in templates} == {c[0] for c in CASES}


@pytest.mark.parametrize("symbol", TRIVALENT_LANTHANIDES)
def test_every_trivalent_lanthanide_fires_and_gives_its_sesquioxide(symbol):
    predictions = _predict("lanthanide_oxidation",
                            [f"[{symbol}]"] * 4 + [O2] * 3)
    assert predictions
    assert predictions[0].validation.valid
    expected = parse_molecule(f"O=[{symbol}]O[{symbol}]=O").formula
    assert sorted(m.formula for m in predictions[0].products) == \
        [expected, expected]


def test_the_lanthanide_template_excludes_the_exceptions():
    """Control first: lanthanum fires. Cerium is CeO2, praseodymium and
    terbium have mixed-valence oxides, and promethium is radioactive, so the
    generic sesquioxide template leaves them alone."""
    assert _predict("lanthanide_oxidation", ["[La]"] * 4 + [O2] * 3)
    for symbol in ("Ce", "Pr", "Pm", "Tb"):
        assert _predict("lanthanide_oxidation",
                         [f"[{symbol}]"] * 4 + [O2] * 3) == []
    assert _predict("cerium_oxidation", ["[Ce]", O2])
    assert _predict("lanthanide_oxidation", ["[Ce]"] * 4 + [O2] * 3) == []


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
        pytest.param(["[Al]"] * 2 + [PROTON] * 6,
                     ["[Al+3]"] * 2 + [H2] * 3, id="aluminium_acid"),
        pytest.param(["[Al]"] * 4 + [O2] * 3, ["O=[Al]O[Al]=O"] * 2,
                     id="aluminium_oxidation"),
        pytest.param([CL2, "[I-]", "[I-]"], ["[Cl-]"] * 2 + ["II"],
                     id="chlorine_displaces_iodide"),
        pytest.param(["[B]"] * 4 + [O2] * 3, ["O=BOB=O"] * 2,
                     id="boron_oxidation"),
        pytest.param(["[Cr]"] * 4 + [O2] * 3,
                     ["[O]=[Cr][O][Cr]=[O]"] * 2,
                     id="chromium_oxidation"),
        pytest.param(["[Ba]"] + [WATER] * 2,
                     ["[Ba+2]", "[OH-]", "[OH-]", H2],
                     id="barium_water"),
        pytest.param(["[Hg]", "[S]"], ["[S]=[Hg]"],
                     id="mercury_sulfide"),
        pytest.param(["[Rb]", "[Rb]", WATER, WATER],
                     ["[Rb+]", "[Rb+]", "[OH-]", "[OH-]", H2],
                     id="rubidium_water"),
        pytest.param(["[Ga]", "[Ga]"] + [PROTON] * 6,
                     ["[Ga+3]"] * 2 + [H2] * 3,
                     id="gallium_acid"),
        pytest.param(["[Sb]"] * 4 + [O2] * 3,
                     ["[O]=[Sb][O][Sb]=[O]"] * 2,
                     id="antimony_oxidation"),
        pytest.param(["[Mo]", "[Mo]"] + [O2] * 3,
                     ["[O]=[Mo](=[O])=[O]"] * 2,
                     id="molybdenum_oxidation"),
        pytest.param(["[As]"] * 4 + [O2] * 3,
                     ["O=[As]O[As]=O"] * 2,
                     id="arsenic_oxidation"),
        pytest.param(["[V]", PROTON, PROTON], ["[V+2]", H2],
                     id="vanadium_acid"),
        pytest.param(["[Xe]", "FF"], ["F[Xe]F"],
                     id="xenon_difluoride"),
        pytest.param(["[Os]", O2, O2], ["[O]=[Os](=[O])(=[O])=[O]"],
                     id="osmium_oxidation"),
        pytest.param(["[Nb]", "[Nb]"] + ["ClCl"] * 5,
                     ["[Cl][Nb]([Cl])([Cl])([Cl])[Cl]"] * 2,
                     id="niobium_chlorination"),
        pytest.param(["[Re]"] * 4 + [O2] * 7,
                     ["[O]=[Re](=[O])(=[O])[O][Re](=[O])(=[O])=[O]"] * 2,
                     id="rhenium_oxidation"),
        pytest.param(["[Pt]", O2], ["[O]=[Pt]=[O]"],
                     id="platinum_oxidation"),
        pytest.param(["[La]"] * 4 + [O2] * 3,
                     ["[O]=[La][O][La]=[O]"] * 2,
                     id="lanthanide_oxidation"),
        pytest.param(["[Ce]", O2], ["[O]=[Ce]=[O]"],
                     id="cerium_oxidation"),
        pytest.param(["[Th]", O2], ["[O]=[Th]=[O]"],
                     id="thorium_oxidation"),
        pytest.param(["[Pr]", "[Pr]"] + [PROTON] * 6,
                     ["[Pr+3]"] * 2 + [H2] * 3,
                     id="praseodymium_acid"),
        pytest.param(["[Po]", O2], ["[O]=[Po]=[O]"],
                     id="polonium_oxidation"),
        pytest.param(["[Ra]", WATER, WATER],
                     ["[Ra+2]", "[OH-]", "[OH-]", H2],
                     id="radium_water"),
        pytest.param(["[Fr]", "[Fr]", WATER, WATER],
                     ["[Fr+]", "[Fr+]", "[OH-]", "[OH-]", H2],
                     id="francium_water"),
        pytest.param(["[At-]", PROTON], ["[H][At]"],
                     id="hydrogen_astatide"),
        pytest.param(["[Pa]", "[Pa]"] + ["ClCl"] * 5,
                     ["[Cl][Pa]([Cl])([Cl])([Cl])[Cl]"] * 2,
                     id="protactinium_chlorination"),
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
        pytest.param("sodium_chlorination", ["[Na]", "[Na]", CL2],
                     ["[K]", "[K]", CL2], id="potassium_is_not_sodium"),
        pytest.param("magnesium_combustion", ["[Mg]", "[Mg]", O2],
                     ["[Ca]", "[Ca]", O2], id="calcium_is_not_magnesium"),
        pytest.param("chlorine_displaces_iodide", [CL2, "[I-]", "[I-]"],
                     ["II", "[Cl-]", "[Cl-]"], id="iodine_does_not_displace_chloride"),
        pytest.param("titanium_oxidation", ["[Ti]", O2],
                     ["[Sn]", O2], id="tin_is_not_titanium"),
        pytest.param("manganese_acid_displacement",
                     ["[Mn]", PROTON, PROTON],
                     ["[Co]", PROTON, PROTON],
                     id="cobalt_is_not_manganese"),
        pytest.param("mercury_sulfide_formation", ["[Hg]", "[S]"],
                     ["[Pb]", "[S]"], id="lead_is_not_mercury"),
        pytest.param("beryllium_oxidation", ["[Be]", "[Be]", O2],
                     ["[O]=[Be]", "[O]=[Be]", O2],
                     id="an_oxide_is_not_the_bare_metal"),
        pytest.param("strontium_oxidation", ["[Sr]", "[Sr]", O2],
                     ["[Ba]", "[Ba]", O2],
                     id="barium_is_not_strontium"),
        pytest.param("gallium_acid_displacement",
                     ["[Ga]", "[Ga]"] + [PROTON] * 6,
                     ["[In]", "[In]"] + [PROTON] * 6,
                     id="indium_is_not_gallium"),
        pytest.param("selenium_oxidation", ["[Se]", O2],
                     ["[S]", O2], id="sulfur_is_not_selenium"),
        pytest.param("cadmium_oxidation", ["[Cd]", "[Cd]", O2],
                     ["[Zn]", "[Zn]", O2], id="zinc_is_not_cadmium"),
        pytest.param("tungsten_oxidation", ["[W]", "[W]"] + [O2] * 3,
                     ["[Mo]", "[Mo]"] + [O2] * 3,
                     id="molybdenum_is_not_tungsten"),
        pytest.param("hafnium_oxidation", ["[Hf]", O2],
                     ["[Ti]", O2], id="titanium_is_not_hafnium"),
        pytest.param("arsenic_oxidation",
                     ["[As]"] * 4 + [O2] * 3,
                     ["[Sb]"] * 4 + [O2] * 3,
                     id="antimony_is_not_arsenic"),
        pytest.param("xenon_difluoride_formation", ["[Xe]", "FF"],
                     ["[Kr]", "FF"], id="krypton_is_not_xenon"),
        pytest.param("thallium_acid_displacement",
                     ["[Tl]", "[Tl]", PROTON, PROTON],
                     ["[Pb]", "[Pb]", PROTON, PROTON],
                     id="lead_is_not_thallium"),
        pytest.param("niobium_chlorination",
                     ["[Nb]", "[Nb]"] + ["ClCl"] * 5,
                     ["[Ta]", "[Ta]"] + ["ClCl"] * 5,
                     id="tantalum_is_not_niobium"),
        pytest.param("rhenium_oxidation",
                     ["[Re]"] * 4 + [O2] * 7,
                     ["[Os]"] * 4 + [O2] * 7,
                     id="osmium_is_not_rhenium"),
        pytest.param("platinum_oxidation", ["[Pt]", O2],
                     ["[Pd]", O2], id="palladium_is_not_platinum"),
        pytest.param("cerium_oxidation", ["[Ce]", O2],
                     ["[Th]", O2], id="thorium_is_not_cerium"),
        pytest.param("thorium_oxidation", ["[Th]", O2],
                     ["[Ce]", O2], id="cerium_is_not_thorium"),
        pytest.param("manganese_acid_displacement",
                     ["[Mn]", PROTON, PROTON],
                     ["[Cd]", PROTON, PROTON],
                     id="cadmium_is_not_manganese"),
        pytest.param("radium_water_hydrogen", ["[Ra]", WATER, WATER],
                     ["[Ba]", WATER, WATER],
                     id="barium_is_not_radium"),
        pytest.param("francium_water_hydrogen",
                     ["[Fr]", "[Fr]", WATER, WATER],
                     ["[Cs]", "[Cs]", WATER, WATER],
                     id="caesium_is_not_francium"),
        pytest.param("polonium_oxidation", ["[Po]", O2],
                     ["[Te]", O2], id="tellurium_is_not_polonium"),
        pytest.param("hydrogen_astatide_formation",
                     ["[At-]", PROTON],
                     ["[I-]", PROTON], id="iodide_is_not_astatide"),
        pytest.param("protactinium_chlorination",
                     ["[Pa]", "[Pa]"] + ["ClCl"] * 5,
                     ["[Th]", "[Th]"] + ["ClCl"] * 5,
                     id="thorium_is_not_protactinium"),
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


def test_a_halogen_displacement_has_a_direction_the_graph_does_not_hold():
    """Chlorine takes bromide and iodide, bromine takes iodide, and the
    reverse does not happen. The templates are written one way, and the
    reverse returns nothing only because no template is written the other
    way; the reactivity series that decides it is nowhere in the SMARTS."""
    assert _predict("chlorine_displaces_bromide", [CL2, "[Br-]", "[Br-]"])
    assert _predict("bromine_displaces_iodide", ["BrBr", "[I-]", "[I-]"])
    for name in ("chlorine_displaces_bromide", "bromine_displaces_iodide",
                 "chlorine_displaces_iodide"):
        assert _predict(name, ["BrBr", "[Cl-]", "[Cl-]"]) == []
