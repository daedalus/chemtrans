"""Three endocrine pathways, as far as each is one graph edit.

    catecholamines   tyrosine -> L-DOPA -> dopamine -> norepinephrine
                     -> epinephrine
    steroids         androstenedione -> testosterone -> 5a-DHT, and
                     estrone -> estradiol by the same D-ring edit
    thyroid          tyrosine -> 3-iodo-L-tyrosine, and no further

The catecholamine pathway is the whole of it: four templates, tyrosine in,
adrenaline out. The other two stop short, and where they stop is the point.
Aromatase is not here, so no androgen becomes an estrogen -- turning one
into the other is three oxidations and a C-C cleavage, not one edit, and
estradiol is reachable only from estrone. Thyroid peroxidase iodinates a
tyrosine, and the coupling of two iodotyrosines that would give T4 moves a
whole ring between residues, which is no more one edit than aromatase is.

Reference structures came from Wikidata, not from memory, and every product
below is confirmed against RDKit.

What this family adds over the enzymes already in the suite:

- **Stereocentres a template creates.** `fumarase` is written without
  stereochemistry and the suite covers what that costs. Three templates here
  do the opposite: dopamine beta-hydroxylase writes (R), 17beta-HSD writes
  17-beta, 5alpha-reductase writes 5-alpha, and each produces the hormone
  rather than a mixture. The tag is a curator's claim about the enzyme, and
  the tests below show it being applied to substrates the enzyme never sees.
- **One template, two hormones.** The 17-ketone of androstenedione and the
  17-ketone of estrone are the same graph, so one template makes
  testosterone and estradiol. It also reduces a saturated 3-ketone, which
  the enzyme does not.
- **Charge that has to go somewhere.** The methyl transfer is written from
  a sulfonium, which is what SAM is, so the proton the amine loses needs an
  acceptor: water, as hydronium. Written with a bare [H+] the charge still
  balances, but the proton has no mapped origin and RDKit says so.
- **A reverse template that fails silently.** `[CH0:2]` in the reverse
  SMARTS is load-bearing; without it the disconnection builds a five-valent
  carbon and `synthesize` reports no route rather than an error. The last
  test pins that.
"""
import pytest

pytest.importorskip("rdkit")

from chemtrans import ChemTransEngine, ReactionTemplate, library, template
from chemtrans.chemistry import atom_inventory, parse_molecule

# --- catecholamines -------------------------------------------------------
TYROSINE = "N[C@@H](Cc1ccc(O)cc1)C(=O)O"
LDOPA = "N[C@@H](Cc1ccc(O)c(O)c1)C(=O)O"
DOPAMINE = "NCCc1ccc(O)c(O)c1"
NOREPINEPHRINE = "NC[C@H](O)c1ccc(O)c(O)c1"            # (R)
EPINEPHRINE = "CNC[C@H](O)c1ccc(O)c(O)c1"              # (R)

# --- steroids -------------------------------------------------------------
ANDROSTENEDIONE = "C[C@]12CCC(=O)C=C1CC[C@@H]3[C@@H]2CC[C@]4([C@H]3CCC4=O)C"
TESTOSTERONE = "C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@]34C)[C@@H]1CC[C@@H]2O"
DHT = "C[C@]12CCC(=O)C[C@@H]1CC[C@@H]3[C@@H]2CC[C@]4([C@H]3CC[C@@H]4O)C"
ESTRONE = "C[C@]12CC[C@H]3[C@@H](CCC4=CC(O)=CC=C34)[C@@H]1CCC2=O"
ESTRADIOL = "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=C3C=CC(=C4)O"
ANDROSTANEDIONE = "C[C@]12CCC(=O)C[C@@H]1CC[C@@H]1[C@@H]2CC[C@]2(C)C(=O)CC[C@@H]12"
ANDROSTERONE = ("C[C@]12CC[C@H](C[C@@H]1CC[C@@H]3[C@@H]2CC[C@]4([C@H]3CCC4=O)C)O")
EPIANDROSTERONE = ("C[C@]12CC[C@@H](C[C@@H]1CC[C@@H]3[C@@H]2CC[C@]4"
                   "([C@H]3CCC4=O)C)O")

# --- thyroid --------------------------------------------------------------
IODOTYROSINE = "N[C@@H](Cc1ccc(O)c(I)c1)C(=O)O"

# --- cofactor surrogates --------------------------------------------------
# H2 for the two-electron reductant (BH4, ascorbate, NADPH), trimethyl-
# sulfonium for SAM and dimethyl sulfide for SAH, I2 for the iodine thyroid
# peroxidase delivers oxidized.
HYDROGEN = "[H][H]"
OXYGEN = "O=O"
WATER = "O"
SAM = "C[S+](C)C"
SAH = "CSC"
HYDRONIUM = "[OH3+]"
IODINE = "II"
HYDROGEN_IODIDE = "I"
CARBON_DIOXIDE = "O=C=O"

TYROSINE_HYDROXYLASE = template("tyrosine_hydroxylase")
DECARBOXYLASE = template("aromatic_amino_acid_decarboxylase")
DOPAMINE_BETA_HYDROXYLASE = template("dopamine_beta_hydroxylase")
METHYLTRANSFERASE = template("phenylethanolamine_n_methyltransferase")
HSD_17BETA = template("hydroxysteroid_17beta_dehydrogenase")
REDUCTASE_5ALPHA = template("steroid_5alpha_reductase")
PEROXIDASE = template("thyroid_peroxidase_iodination")


def inventory(*smiles):
    return atom_inventory([parse_molecule(s) for s in smiles])


def canonical(smiles):
    return parse_molecule(smiles).canonical_smiles


def products_of(reaction_template, reactants):
    out = ChemTransEngine([reaction_template]).predict(reactants, top_k=20)
    assert out, f"{reaction_template.name} matched nothing on {reactants}"
    return out


def product_sets(reaction_template, reactants):
    """Every product set the template produces, canonicalized."""
    return [tuple(sorted(m.canonical_smiles for m in p.products))
            for p in products_of(reaction_template, reactants)]


def expected(*smiles):
    return tuple(sorted(canonical(s) for s in smiles))


# ==========================================================================
# Bookkeeping: every step, and what the surrogates buy
# ==========================================================================

@pytest.mark.parametrize("step,left,right", [
    ("tyrosine hydroxylase", (TYROSINE, OXYGEN, HYDROGEN), (LDOPA, WATER)),
    ("decarboxylase", (LDOPA,), (DOPAMINE, CARBON_DIOXIDE)),
    ("dopamine beta-hydroxylase", (DOPAMINE, OXYGEN, HYDROGEN),
     (NOREPINEPHRINE, WATER)),
    ("methyltransferase", (NOREPINEPHRINE, SAM, WATER),
     (EPINEPHRINE, SAH, HYDRONIUM)),
    ("17beta-HSD", (ANDROSTENEDIONE, HYDROGEN), (TESTOSTERONE,)),
    ("5alpha-reductase", (TESTOSTERONE, HYDROGEN), (DHT,)),
    ("thyroid peroxidase", (TYROSINE, IODINE),
     (IODOTYROSINE, HYDROGEN_IODIDE)),
])
def test_every_step_conserves_atoms(step, left, right):
    """The surrogates are chosen to keep this true: H2 carries exactly the
    two hydrogens the real reductant delivers, and the sulfonium carries the
    methyl SAM delivers. A surrogate that balanced nothing would buy
    nothing."""
    assert inventory(*left) == inventory(*right)


def test_the_methyl_transfer_conserves_charge_through_the_surrogate():
    """The sulfonium's charge has to land somewhere, and it lands on the
    hydronium. This is the one step in the family with a charged species on
    either side."""
    prediction = products_of(METHYLTRANSFERASE,
                             [NOREPINEPHRINE, SAM, WATER])[0]

    assert prediction.validation.checks["charge_conserved"] is True
    assert prediction.validation.net_charge == 1
    assert prediction.validation.valid


# ==========================================================================
# The catecholamine pathway, end to end
# ==========================================================================

@pytest.mark.parametrize("name,reaction_template,reactants,products", [
    ("tyrosine -> L-DOPA", TYROSINE_HYDROXYLASE,
     [TYROSINE, OXYGEN, HYDROGEN], (LDOPA, WATER)),
    ("L-DOPA -> dopamine", DECARBOXYLASE,
     [LDOPA], (DOPAMINE, CARBON_DIOXIDE)),
    ("dopamine -> norepinephrine", DOPAMINE_BETA_HYDROXYLASE,
     [DOPAMINE, OXYGEN, HYDROGEN], (NOREPINEPHRINE, WATER)),
    ("norepinephrine -> epinephrine", METHYLTRANSFERASE,
     [NOREPINEPHRINE, SAM, WATER], (EPINEPHRINE, SAH, HYDRONIUM)),
])
def test_each_catecholamine_step_gives_its_hormone(name, reaction_template,
                                                   reactants, products):
    assert expected(*products) in product_sets(reaction_template, reactants)


def test_the_pathway_runs_tyrosine_to_adrenaline():
    """The family as a sequence. Each step is fed the hormone the last one
    made, so a template that stopped producing it would break the chain
    rather than leave a stale expectation in a parametrize list."""
    engine = ChemTransEngine(library.group("human_hormones"))
    reagents = {LDOPA: [], DOPAMINE: [OXYGEN, HYDROGEN],
                NOREPINEPHRINE: [SAM, WATER]}

    here = TYROSINE
    for nxt in (LDOPA, DOPAMINE, NOREPINEPHRINE, EPINEPHRINE):
        extra = reagents.get(here, [OXYGEN, HYDROGEN])
        made = {m.canonical_smiles
                for p in engine.predict([here, *extra], top_k=20)
                for m in p.products}
        assert canonical(nxt) in made, f"{here} did not give {nxt}"
        here = nxt


def test_the_hydroxylase_writes_the_catechol_and_not_the_para_isomer():
    """Hydroxylation ortho to the existing phenol is in the SMARTS. Nothing
    derives it: the pattern names the position, so the template cannot
    produce the isomer a real oxidant would also give."""
    sets = product_sets(TYROSINE_HYDROXYLASE, [TYROSINE, OXYGEN, HYDROGEN])

    assert sets == [expected(LDOPA, WATER)]
    # 2,4-dihydroxyphenylalanine: hydroxylation ortho to the side chain
    # instead, which is the same edit one position round the ring.
    assert canonical("N[C@@H](Cc1ccc(O)cc1O)C(=O)O") not in \
        {s for group in sets for s in group}


# ==========================================================================
# Stereocentres the templates create
# ==========================================================================

@pytest.mark.parametrize("name,reaction_template,reactants,hormone,epimer", [
    # (R)-norepinephrine, not the (S) the same graph edit would also allow.
    ("dopamine beta-hydroxylase", DOPAMINE_BETA_HYDROXYLASE,
     [DOPAMINE, OXYGEN, HYDROGEN], NOREPINEPHRINE,
     "NC[C@@H](O)c1ccc(O)c(O)c1"),
    # 17-beta, not 17-alpha.
    ("17beta-HSD", HSD_17BETA, [ANDROSTENEDIONE, HYDROGEN], TESTOSTERONE,
     "C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@]34C)[C@@H]1CC[C@H]2O"),
    # 5-alpha, not the 5-beta the liver enzyme makes from the same substrate.
    ("5alpha-reductase", REDUCTASE_5ALPHA, [TESTOSTERONE, HYDROGEN], DHT,
     "C[C@]12CCC(=O)C[C@H]1CC[C@@H]1[C@@H]2CC[C@]2(C)[C@@H](O)CC[C@@H]12"),
])
def test_the_template_writes_one_configuration(name, reaction_template,
                                               reactants, hormone, epimer):
    """Each of these creates a stereocentre and asserts the enzyme's
    configuration into it. The epimer is a real compound and a sound product
    of the same graph edit; the template simply never writes it."""
    made = {s for group in product_sets(reaction_template, reactants)
            for s in group}

    assert canonical(hormone) in made
    assert canonical(epimer) not in made


def test_the_configuration_is_asserted_and_not_derived():
    """The same (R) tag goes onto a substrate the enzyme is not selective
    about in the body. Tyramine gives octopamine, which is real; the
    template would write (R) onto any 2-arylethylamine, so the tag records
    what a curator claimed about dopamine beta-hydroxylase rather than
    anything read off the substrate."""
    made = {s for group in product_sets(DOPAMINE_BETA_HYDROXYLASE,
                                        ["NCCc1ccc(O)cc1", OXYGEN, HYDROGEN])
            for s in group}

    assert canonical("NC[C@H](O)c1ccc(O)cc1") in made        # (R)-octopamine


# ==========================================================================
# One template, two hormones -- and one substrate it should not touch
# ==========================================================================

def test_one_template_makes_testosterone_and_estradiol():
    """The D-ring 17-ketone is the same graph in both substrates, so the
    androgen and the estrogen come out of one template. 17beta-HSD is a
    family of enzymes in vivo; here it is a single edit."""
    assert expected(TESTOSTERONE) in \
        product_sets(HSD_17BETA, [ANDROSTENEDIONE, HYDROGEN])
    assert expected(ESTRADIOL) in product_sets(HSD_17BETA, [ESTRONE, HYDROGEN])


def test_the_a_ring_ketone_is_spared_only_while_it_is_conjugated():
    """Control first: on androstenedione the template reduces C17 and leaves
    the 3-ketone, because [CX4] on both sides excludes a carbonyl conjugated
    to the C4-C5 double bond. Saturate that bond and the exclusion stops
    applying. On 5alpha-androstanedione the template reduces either ketone,
    and at C3 it writes both configurations -- androsterone and
    epiandrosterone, both real metabolites. So the tag that pins 17-beta on
    the D-ring pins nothing on the A-ring: it fixes a parity in the
    template, not a face of a carbonyl.
    """
    on_androstenedione = product_sets(HSD_17BETA, [ANDROSTENEDIONE, HYDROGEN])
    assert on_androstenedione == [expected(TESTOSTERONE)]

    on_androstanedione = product_sets(HSD_17BETA, [ANDROSTANEDIONE, HYDROGEN])
    assert len(on_androstanedione) == 3
    assert expected(DHT) in on_androstanedione            # C17 reduced
    assert expected(ANDROSTERONE) in on_androstanedione   # C3, one epimer
    assert expected(EPIANDROSTERONE) in on_androstanedione      # and the other


def test_the_reductase_reduces_an_enone_that_has_no_c5():
    """Control first: testosterone gives DHT. Cyclohexenone is an enone too,
    so it reduces as well, and the 5-alpha tag goes onto a carbon that no
    steroid numbering reaches. The template matches a functional group, not
    a steroid."""
    assert expected(DHT) in product_sets(REDUCTASE_5ALPHA,
                                         [TESTOSTERONE, HYDROGEN])

    made = {s for group in product_sets(REDUCTASE_5ALPHA,
                                        ["O=C1CCCC=C1", HYDROGEN])
            for s in group}
    assert canonical("O=C1CCCCC1") in made                # cyclohexanone


# ==========================================================================
# Where the pathways stop
# ==========================================================================

def test_the_thyroid_family_reaches_no_thyroid_hormone():
    """Iodination runs; the coupling that would follow it does not exist
    here. T4 is two iodotyrosines joined by an ether bridge with one
    alanine side chain lost, which is not a single graph edit, so no
    template in this family can produce it from the iodotyrosine the
    peroxidase makes."""
    assert expected(IODOTYROSINE, HYDROGEN_IODIDE) in \
        product_sets(PEROXIDASE, [TYROSINE, IODINE])

    engine = ChemTransEngine(library.group("human_hormones"))
    thyroxine = ("N[C@@H](Cc1cc(I)c(Oc2cc(I)c(O)c(I)c2)c(I)c1)C(=O)O")
    made = {m.canonical_smiles
            for p in engine.predict([IODOTYROSINE, IODOTYROSINE], top_k=20)
            for m in p.products}
    assert canonical(thyroxine) not in made


def test_no_template_turns_an_androgen_into_an_estrogen():
    """Aromatase is absent on purpose. Nothing in the family aromatizes the
    A-ring or sheds C19, so estrone and estradiol are reachable only from an
    estrogen that was already one."""
    engine = ChemTransEngine(library.group("human_hormones"))
    estrogens = {canonical(ESTRONE), canonical(ESTRADIOL)}

    for substrate in (ANDROSTENEDIONE, TESTOSTERONE):
        for reagents in ([HYDROGEN], [OXYGEN, HYDROGEN], [WATER]):
            made = {m.canonical_smiles
                    for p in engine.predict([substrate, *reagents], top_k=20)
                    for m in p.products}
            assert not made & estrogens


def test_a_template_does_not_know_which_hormone_its_substrate_is():
    """Load the family and a substrate gets every edit that matches it, not
    the one the pathway intends. Dopamine is hydroxylated on the side chain
    by its own enzyme and on the ring by the tyrosine hydroxylase template,
    which in the body would never see it."""
    engine = ChemTransEngine(library.group("human_hormones"))

    made = {s for p in engine.predict([DOPAMINE, OXYGEN, HYDROGEN], top_k=20)
            for s in [m.canonical_smiles for m in p.products]}

    assert canonical(NOREPINEPHRINE) in made                  # the pathway
    assert canonical("NCCc1cc(O)c(O)c(O)c1") in made          # and not


def test_the_decarboxylase_matches_any_alpha_amino_acid():
    """Control first: L-DOPA gives dopamine. Alanine is not aromatic and has
    no business here, and it decarboxylates all the same -- the SMARTS asks
    for an alpha carbon with one hydrogen and a free carboxyl, which is what
    an amino acid is. Glycine has two hydrogens there and does not match,
    which is an accident of the pattern rather than chemistry."""
    assert expected(DOPAMINE, CARBON_DIOXIDE) in \
        product_sets(DECARBOXYLASE, [LDOPA])

    made = {s for group in product_sets(DECARBOXYLASE, ["C[C@@H](N)C(=O)O"])
            for s in group}
    assert canonical("CCN") in made                           # ethylamine

    assert ChemTransEngine([DECARBOXYLASE]).predict(["NCC(=O)O"]) == []


# ==========================================================================
# The reverse direction, and the version of it that was wrong
# ==========================================================================

@pytest.mark.parametrize("target,precursor", [
    (TESTOSTERONE, ANDROSTENEDIONE),
    (ESTRADIOL, ESTRONE),
])
def test_the_dehydrogenase_disconnects_back_to_its_ketone(target, precursor):
    """The one reversible template in the family. The enzyme is named for
    the oxidation direction and runs both ways in vivo; the reverse SMARTS
    is that direction, and the hydride source is not carried back."""
    engine = ChemTransEngine(library.group("human_hormones"))

    routes = engine.synthesize([precursor], target, max_steps=2)

    assert routes, f"no route from {precursor} to {target}"
    assert routes[0].complete
    assert [s.template_name for s in routes[0].steps] == \
        ["hydroxysteroid_17beta_dehydrogenase"]


def test_the_disconnection_leaves_a_benzylic_alcohol_alone():
    """[CX4] on both neighbours keeps the reverse off norepinephrine, whose
    hydroxyl sits on a carbon bonded to the ring. Without that restriction
    the search would offer to make the catecholamine by reducing a ketone
    that is not on any pathway here."""
    engine = ChemTransEngine(library.group("human_hormones"))

    assert engine.synthesize([DOPAMINE], NOREPINEPHRINE, max_steps=2) == []


def test_the_reverse_written_without_ch0_finds_no_route_and_says_nothing():
    """The version written first, kept here as the worked example.

    Writing the carbonyl as [C:2](=[O:3]) leaves the carbon the hydrogen it
    had as an alcohol, so the disconnection builds a five-valent carbon.
    RDKit refuses it, the search explores nothing, and `synthesize` returns
    an empty list -- the same answer it gives for a target that genuinely
    cannot be made. It is not in `library.DECOYS` because that registry is
    about forward templates caught by a named check, and nothing here is
    checked: no validator runs on a disconnection that never produced a
    molecule.
    """
    broken = ReactionTemplate(
        name="hydroxysteroid_17beta_dehydrogenase_five_valent",
        reaction_smarts=HSD_17BETA.reaction_smarts,
        reversible=True,
        reverse_smarts="[CX4:1][CH1:2]([OH:3])[CX4:4]"
                       ">>[CX4:1][C:2](=[O:3])[CX4:4]",
        evidence="hypothesis",
        confidence=0.1,
    )

    assert ChemTransEngine([broken]).synthesize([ANDROSTENEDIONE],
                                               TESTOSTERONE, max_steps=2) == []

    # The control: the shipped template, same forward SMARTS, same search,
    # with [CH0:2] in the reverse.
    routes = ChemTransEngine([HSD_17BETA]).synthesize([ANDROSTENEDIONE],
                                                      TESTOSTERONE,
                                                      max_steps=2)
    assert routes and routes[0].complete


# ==========================================================================
# The decoy this family contributed
# ==========================================================================

def test_the_hydroxylase_without_oxygen_is_caught_and_the_control_passes():
    """`tyrosine_hydroxylase_without_oxygen` is the hydroxylase with the O2
    left out: the product is L-DOPA, it sanitizes, and the only thing wrong
    with it is that an oxygen appeared. The shipped template is the same
    edit with O2 and the pterin surrogate written out, and the check that
    rejects the decoy accepts it."""
    decoy = library.decoy("tyrosine_hydroxylase_without_oxygen")
    report = products_of(decoy.build(), [TYROSINE])[0].validation

    assert report.checks["no_atoms_created"] is False
    assert report.atom_delta == {"O": 1}
    assert report.checks["rdkit_parse_and_sanitize"] is True   # it is a molecule
    assert not report.valid

    sound = products_of(TYROSINE_HYDROXYLASE,
                        [TYROSINE, OXYGEN, HYDROGEN])[0].validation
    assert sound.checks["no_atoms_created"] is True
    assert sound.atom_delta == {}
    assert sound.valid
