"""A curated template library, and the reactions it is known to produce.

Until now the package shipped no templates at all: every one lived in a
test module, so using the engine meant importing from `tests/` or writing
your own. That is what this file fixes. `standard_templates()` returns a
library that has been exercised by the suite, and `default_engine()` hands
back an engine already loaded with it.

`KNOWN_REACTIONS` is the other half, and the more interesting one. Each
entry is a reaction this library actually produces, recorded with the
template that produces it. Two things come of that:

- **The library verifies itself.** `tests/test_library.py` replays every
  entry and checks the recorded products still come out. A template that
  silently stops working, or starts working differently, fails the suite
  rather than quietly degrading.
- **Discovery can tell new from catalogued.** Pass `known_molecules()` to
  `explore` and anything already recorded here stops being reported as a
  find, which is what `novel` is for.

Several entries were found by running `explore` over a shelf of common
reagents rather than written out by hand -- among them the two
self-reactions, acetic anhydride and the butadiene dimerization, which a
person enumerating pairs tends to skip because it does not occur to them
to react a molecule with itself.

**What a known reaction is not.** These are template applications that
balance and sanitize, curated by hand for chemical sense. They are not
evidence that a reaction runs under any particular conditions, and the
library carries no conditions, yields or rates. `confidence` is a number
the template author chose. A reaction being absent here means nobody has
added it, not that it is impossible.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, replace

from .engine import ChemTransEngine
from .models import ReactionTemplate

#: A ketone or aldehyde carbonyl carbon, written as what it is not: an acid,
#: ester or amide carbon. Without the exclusions `[C]=[O]` matches the
#: carboxyl of acetic acid, and the aldol fired on acetic acid with itself to
#: give a geminal diol -- a discovery run reported it as a finding. The map
#: number is appended by the caller, so this fragment is deliberately left
#: unclosed.
#:
#: CX3, not a bare C: the two exclusions below name CX3 carbons, so a carbon
#: that is not CX3 matched everything. CO2 is CX2, and `acetal_formation`
#: acetalized it into the dialkyl carbonate -- the right molecule under the
#: wrong name, and at a higher confidence than the template that owns that
#: transformation. The constant's other three users were spared only by the
#: `;H1` each appends, which CO2's carbon fails for an unrelated reason.
_KETONE_OR_ALDEHYDE_C = "[CX3;!$([CX3](=[OX1])[OX2]);!$([CX3](=[OX1])[NX3])"

#: The carbon of a carboxylic acid, written as what it is not: carbonic acid,
#: its monoanion and its monoesters, whose carbon carries a second oxygen. A
#: discovery run read bicarbonate as an acid and ranked a carbonate anhydride,
#: a carbamate and a methylcarbamate beside the real findings. Formic and
#: carbamic acids still match. The map number is appended by the caller, so
#: this fragment is deliberately left unclosed. The alcohol side of
#: `fischer_esterification` uses it too, to keep the carbonic OH out of the
#: alcohol position; an acid there still gives its anhydride.
_CARBOXYL_C = "[C;!$([CX3](=[OX1])([OX2,OX1-])[OX2,OX1-])"

FISCHER_ESTERIFICATION = ReactionTemplate(
    name="fischer_esterification",
    reaction_smarts=f"{_CARBOXYL_C}:1](=[O:2])[OH:3].[OH1:4]{_CARBOXYL_C}:5]"
                    ">>[C:1](=[O:2])[O:4][C:5].[OH2:3]",
    reaction_class="condensation",
    reversible=True,
    # The acid's hydroxyl oxygen is not carried back: a retrosynthetic
    # disconnection says which bond breaks, not where every atom came from.
    reverse_smarts="[C:1](=[O:2])[O:3][C:4]>>[C:1](=[O:2])[OH].[OH:3][C:4]",
    evidence="literature",
    confidence=0.6,
    notes="Acid-catalysed and reversible; driven by removing water.",
)

AMIDE_FORMATION = ReactionTemplate(
    name="amide_formation",
    reaction_smarts=f"{_CARBOXYL_C}:1](=[O:2])[OH:3].[NH2:4][C:5]"
                    ">>[C:1](=[O:2])[NH:4][C:5].[OH2:3]",
    reaction_class="condensation",
    evidence="literature",
    confidence=0.5,
    notes="Direct thermal condensation is poor; real routes activate the acid.",
)

PRIMARY_AMIDE_FORMATION = ReactionTemplate(
    name="primary_amide_formation",
    # `amide_formation` needs `[NH2][C]`, an amine with a carbon on it, so
    # ammonia never matched and acetamide was unreachable. `[NH3]` is
    # ammonia itself and nothing else: a substituted amine has fewer
    # hydrogens, so the two templates never fire on the same nitrogen.
    reaction_smarts=f"{_CARBOXYL_C}:1](=[O:2])[OH:3].[NH3:4]"
                    ">>[C:1](=[O:2])[NH2:4].[OH2:3]",
    reaction_class="condensation",
    evidence="literature",
    confidence=0.5,
    notes="Acid + ammonia -> primary amide + water. Not represented: the "
          "ammonium carboxylate the acid and ammonia form first, the heat "
          "that dehydrates it, any activation of the acid, and "
          "ammonium/ammonia speciation (ammonia is written neutral). "
          "No reverse: `amide_hydrolysis` is the other direction.",
)

# A carbonyl that is an aldehyde or ketone: not the C=O of an acid, ester,
# amide, carbonate, acyl halide, thioester or carboxylate, none of which
# condenses with ammonia or an alcohol this way.
_CARBONYL = ("[CX3;!$([CX3](=[OX1])[OX2,OX1-,NX3,SX2,F,Cl,Br,I]):1]=[O:2]")

# A "simple" alcohol: the carbinol carbon has no neighbouring carbon that
# also carries oxygen, so ethanol and methanol qualify and glycerol, a
# diol or a sugar's hydroxyls do not. Without it the two templates below
# would pair every hydroxyl of every polyol on a shelf with every other
# (see FINDINGS.md, the sugar shelf and `acetal_formation`).
_SIMPLE_CARBINOL = "[CX4;H2,H3;!$([CX4][#6][OX2,OX1-])"

PRIMARY_IMINE_FORMATION = ReactionTemplate(
    name="primary_imine_formation",
    # `imine_formation` needs `[NH2][C]`; this takes ammonia and writes an
    # N-H imine. Same gap, same fix, as `primary_amide_formation`.
    reaction_smarts=f"{_CARBONYL}.[NH3:3]>>[C:1]=[NH:3].[OH2:2]",
    reaction_class="condensation",
    reversible=True,
    # Hydrolysis, the instability the notes describe: the water is not
    # carried back and the carbonyl oxygen is created. An amidine or an
    # imidate is excluded -- the nitrogen-substituted imine carbon was
    # never this template's to make.
    reverse_smarts="[C;!$([CX3](=[NX3])[OX2,OX1-,NX3,SX2,F,Cl,Br,I]);X3:1]"
                   "=[NX2;H1:3]>>[C:1]=[O].[NH3:3]",
    evidence="literature",
    confidence=0.3,
    notes="Aldehyde or ketone + ammonia -> N-H imine + water. N-H imines "
          "are unstable: they hydrolyse back, trimerise and tautomerise "
          "to enamines, and are usually met as intermediates (Strecker, "
          "reductive amination), not isolated. Not represented: the "
          "hemiaminal, the acid catalyst, the equilibrium, enamine "
          "tautomers.",
)

ALCOHOL_AMINATION = ReactionTemplate(
    name="alcohol_amination",
    reaction_smarts=f"{_SIMPLE_CARBINOL}:1][OH:2].[NH3:3]"
                    ">>[C:1][NH2:3].[OH2:2]",
    reaction_class="substitution",
    evidence="literature",
    confidence=0.3,
    notes="Simple alcohol + ammonia -> primary amine + water. Industrially "
          "a catalytic gas-phase process at high temperature and pressure "
          "that gives mono-, di- and trialkylamine together; the "
          "template writes only the first and cannot say in what ratio. "
          "Not represented: the catalyst, hydrogen-borrowing "
          "(dehydrogenation then reduction), over-alkylation, conditions. "
          "Simple alcohols only (see `_SIMPLE_CARBINOL`).",
)

DEHYDRATIVE_ETHERIFICATION = ReactionTemplate(
    name="dehydrative_etherification",
    reaction_smarts=f"{_SIMPLE_CARBINOL}:1][OH:2]."
                    f"{_SIMPLE_CARBINOL}:3][OH:4]"
                    ">>[C:1][O:2][C:3].[OH2:4]",
    reaction_class="condensation",
    evidence="literature",
    confidence=0.4,
    notes="Two simple alcohols -> ether + water, the acid-catalysed route "
          "(2 EtOH -> Et2O). Unlike `williamson_ether` it needs no halide. "
          "Two different alcohols give a mixture of three ethers, which "
          "this writes as separate predictions without ratios. Not "
          "represented: the acid, the temperature that separates ether "
          "from elimination to the alkene, selectivity. Simple alcohols "
          "only (see `_SIMPLE_CARBINOL`).",
)

HEMIACETAL_FORMATION = ReactionTemplate(
    name="hemiacetal_formation",
    reaction_smarts=f"{_CARBONYL}.{_SIMPLE_CARBINOL}:3][OH1:4]"
                    ">>[C:1]([OH:2])[O:4][C:3]",
    reaction_class="addition",
    reversible=True,
    # The carbonyl and the alcohol come back, every atom carried. The
    # simple-alcohol restriction is kept on the reverse's carbon, so a
    # cyclic hemiacetal -- a sugar -- is `pyranose_ring_opening`'s, not
    # this rule's.
    reverse_smarts="[C:1]([OH:2])[O:4][CX4;H2,H3;!$([CX4][#6][OX2,OX1-]):3]"
                   ">>[C:1]=[O:2].[OH1:4][CX4:3]",
    evidence="literature",
    confidence=0.4,
    notes="Aldehyde or ketone + simple alcohol -> hemiacetal, one product "
          "and no water. The first half of `acetal_formation`. An "
          "equilibrium that lies towards the carbonyl for most "
          "acyclic cases; hemiacetals are isolated as rings. Not "
          "represented: the equilibrium constant, the acid or base "
          "catalyst, ring closure. Simple alcohols only (see "
          "`_SIMPLE_CARBINOL`).",
)

ACTIVE_ESTER_AMINOLYSIS = ReactionTemplate(
    name="active_ester_aminolysis",
    # The amine excludes a nitrogen already bearing an acyl group, so the
    # amide this forms is not acylated again on the next pass. The leaving
    # group is any N-hydroxy ester -- succinimidyl, benzotriazolyl -- which
    # is how a polyamine is acylated arm by arm where direct condensation
    # with the acid would not go.
    reaction_smarts="[C:1](=[O:2])[O:3][N:4].[NX3;H1,H2;!$([NX3][C,c]=[O,S]):5]"
                    ">>[C:1](=[O:2])[N:5].[OH:3][N:4]",
    reaction_class="acyl_substitution",
    reversible=True,
    # The disconnection breaks the C-N bond and writes the acyl half back as
    # the succinimidyl ester, which is a choice of reagent rather than
    # something read off the amide: those four carbons and three oxygens are
    # not in the target. Any other activation -- acid chloride, benzotriazolyl
    # ester, the thiazolide the HOPO route uses -- disconnects the same bond.
    reverse_smarts="[C:1](=[O:2])[NX3:3]>>[C:1](=[O:2])ON1C(=O)CCC1=O.[NX3:3]",
    evidence="literature",
    confidence=0.6,
    notes="Activation, coupling additive, base and solvent are not "
          "represented, and neither is which amine of a polyamine reacts "
          "first: the template acylates each in turn and says nothing about "
          "the order or the statistics.",
)

DIELS_ALDER = ReactionTemplate(
    name="diels_alder",
    reaction_smarts="[C:1]=[C:2][C:3]=[C:4].[C:5]=[C:6]>>[C:1]1[C:2]=[C:3][C:4][C:6][C:5]1",
    reaction_class="cycloaddition",
    evidence="literature",
    confidence=0.6,
    # Disconnection: The retro-Diels-Alder disconnection. Unlike the rest
    # here the reaction does run backwards on heating, but the template says
    # nothing about the temperature that takes, so it is written as a
    # disconnection and not as a reverse.
    disconnection_smarts="[C:1]1[C:2]=[C:3][C:4][C:6][C:5]1>>[C:1]=[C:2][C:3]=[C:4].[C:5]=[C:6]",
    notes="[4+2]. The s-cis requirement and electronic activation are not modelled.",
)

WILLIAMSON_ETHER = ReactionTemplate(
    name="williamson_ether",
    # The halide leaving group is intentionally unmapped: it does not appear
    # in the products, and mapping it would make RDKit warn on every call.
    reaction_smarts="[C:1][OH1:2].[C:3][Br,I,Cl]>>[C:1][O:2][C:3]",
    reaction_class="substitution",
    evidence="literature",
    confidence=0.5,
    # Disconnection: Either side of the ether can be the halide, and both
    # sets are returned; which one is the sensible SN2 partner is not
    # represented. The halide comes back as the bromide whatever was used.
    disconnection_smarts="[C:1][O:2][C:3]>>[C:1][OH1:2].[C:3][Br]",
    notes="SN2: needs the alkoxide, and fails on hindered/tertiary halides.",
)

SUZUKI_COUPLING = ReactionTemplate(
    name="suzuki_coupling",
    reaction_smarts="[c:1][B]([OH])[OH].[c:2][Br,I]>>[c:1][c:2]",
    reaction_class="cross_coupling",
    evidence="literature",
    confidence=0.6,
    # Disconnection: A biaryl bond disconnects to the boronic acid and the
    # aryl bromide, and in both directions, so two sets come back. Which
    # partner carries the boron is a decision this does not make.
    disconnection_smarts="[c:1][c:2]>>[c:1][B]([OH])[OH].[c:2][Br]",
    notes="Pd-catalysed; catalyst, ligand and base are not represented.",
)

ESTER_HYDROLYSIS = ReactionTemplate(
    name="ester_hydrolysis",
    reaction_smarts="[C:1](=[O:2])[O:3][C:4].[OH2:5]>>[C:1](=[O:2])[OH:5].[OH1:3][C:4]",
    reaction_class="hydrolysis",
    evidence="literature",
    confidence=0.6,
)

KETONE_REDUCTION = ReactionTemplate(
    name="ketone_reduction",
    reaction_smarts="[C:1][C:2](=[O:3])[C:4].[H:5][H:6]"
                    ">>[C:1][C:2]([H:5])([O:3][H:6])[C:4]",
    reaction_class="reduction",
    reversible=True,
    reverse_smarts="[C:1][CH1:2]([OH:3])[C:4]>>[C:1][C:2](=[O:3])[C:4]",
    evidence="literature",
    confidence=0.5,
    notes="Stereochemistry is not modelled.",
)

IMINE_FORMATION = ReactionTemplate(
    name="imine_formation",
    # The carbonyl is an aldehyde or ketone (`_CARBONYL`), for the reason the
    # acetal's and the aldol's are: a bare `[C]=[O]` matched the carboxyl of
    # an acid, the C=O of an ester, an amide or an anhydride, and CO2, and
    # wrote an imidic acid or an isocyanate where the real reaction gives an
    # amide or a carbamic acid.
    reaction_smarts=f"{_CARBONYL}.[NH2:3][C:4]>>[C:1]=[N:3][C:4].[OH2:2]",
    reaction_class="condensation",
    reversible=True,
    # Hydrolysis of an imine, the equilibrium Schiff bases live in. The
    # carbonyl oxygen is not carried back from the water, as in
    # `fischer_esterification`. Only a ketimine or aldimine with an
    # sp3 carbon on nitrogen matches, so a carbamate, an isocyanate and an
    # N-aryl or N-acyl imine are not disconnected as if this made them.
    reverse_smarts="[C;!$([CX3](=[OX1])[OX2]);!$([CX3](=[OX1])[NX3]);X3:1]"
                   "=[NX2;H0:3][CX4:4]>>[C:1]=[O].[NH2:3][C:4]",
    evidence="literature",
    confidence=0.5,
    notes="Schiff base. Acid catalysis and the carbinolamine step are absent.",
)

ACETAL_FORMATION = ReactionTemplate(
    name="acetal_formation",
    # The carbonyl is a ketone or aldehyde, for the reason the aldol's is:
    # `[C]=[O]` matched acetic acid's carboxyl and acetalized it.
    #
    # Both alcohol slots ask for an sp3 carbon. `[OH1][C]` is any O-H on a
    # carbon, so an acid went in and the product was an acylal, which comes
    # from the anhydride and not from the acid; bicarbonate went in too. The
    # esterification writing an anhydride from two acids was the stated
    # precedent for keeping that, and it does not carry: a dehydration
    # between two acids is how anhydrides are made.
    reaction_smarts=f"{_KETONE_OR_ALDEHYDE_C}:1]=[O:2]"
                    ".[OX2H1:3][CX4:4].[OX2H1:5][CX4:6]"
                    ">>[C:1]([O:3][C:4])[O:5][C:6].[OH2:2]",
    reaction_class="protection",
    reversible=True,
    # Deprotection: an acyclic acetal or ketal gives back the carbonyl and
    # both alcohols, the water dropped as in `fischer_esterification`. The
    # acetal oxygens must be out of any ring: with one in a ring the
    # reverse would cut the diol's own C-C bond, and a glycoside is
    # `fischer_glycosidation`'s. A cyclic acetal built from a diol is
    # therefore not disconnected, and nothing here says it was not made
    # by another route. Orthoesters and carbonates do not match.
    reverse_smarts="[CX4;!$([CX4]([OX2])([OX2])[!#6]):1]"
                   "([OX2;!R:3][CX4:4])[OX2;!R:5][CX4:6]"
                   ">>[C:1]=[O].[OH1:3][C:4].[OH1:5][C:6]",
    evidence="literature",
    confidence=0.5,
    notes="Both alcohol equivalents must be supplied; the hemiacetal is "
          "skipped. Both must be alcohols on an sp3 carbon: an acid in an "
          "alcohol position would give an acylal, which comes from the "
          "anhydride and not from the acid. Not represented: the acid "
          "catalyst, the equilibrium, selectivity between a polyol's "
          "hydroxyls -- every one of them reacts here and none is "
          "preferred.",
)

ALKENE_HYDROGENATION = ReactionTemplate(
    name="alkene_hydrogenation",
    # H2 must be given as [H][H]: the hydrogens have to be graph nodes for
    # the mapped hydrogens in this template to match anything.
    reaction_smarts="[C:1]=[C:2].[H:3][H:4]>>[H:3][C:1][C:2][H:4]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.6,
    notes="Catalyst and syn addition are not represented.",
)

ALKENE_BROMINATION = ReactionTemplate(
    name="alkene_bromination",
    reaction_smarts="[C:1]=[C:2].[Br:3][Br:4]>>[Br:3][C:1][C:2][Br:4]",
    reaction_class="addition",
    evidence="literature",
    confidence=0.6,
    # Disconnection: A vicinal dibromide disconnects to the alkene. The anti
    # addition is not carried back: the alkene has no stereochemistry to
    # lose.
    disconnection_smarts="[Br:3][C:1][C:2][Br:4]>>[C:1]=[C:2].[Br:3][Br:4]",
    notes="Anti addition via the bromonium ion is not modelled.",
)

MARKOVNIKOV_HYDRATION = ReactionTemplate(
    name="markovnikov_hydration",
    reaction_smarts="[CH2:1]=[C:2].[OH2:3]>>[CH3:1][C:2][OH:3]",
    reaction_class="addition",
    evidence="literature",
    confidence=0.5,
    # Disconnection: The alcohol disconnects to the alkene that would give
    # it under Markovnikov addition. The anti-Markovnikov alcohol is a
    # different reaction and is not reachable through this.
    disconnection_smarts="[CH3:1][C:2][OH:3]>>[CH2:1]=[C:2].[OH2:3]",
    notes="Regiochemistry is baked into the SMARTS, not derived.",
)

PRIMARY_ALCOHOL_OXIDATION = ReactionTemplate(
    name="primary_alcohol_oxidation",
    reaction_smarts="[CH2:1][OH:2]>>[CH1:1]=[O:2]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.5,
    # Disconnection: Any aldehyde disconnects to its primary alcohol. Which
    # oxidant stops there rather than going on to the acid is not
    # represented.
    disconnection_smarts="[CH1:1]=[O:2]>>[CH2:1][OH:2]",
    notes="Stops at the aldehyde by construction; over-oxidation to the acid "
          "is a separate template, and the oxidant is not represented.",
)

FRIEDEL_CRAFTS_ACYLATION = ReactionTemplate(
    name="friedel_crafts_acylation",
    reaction_smarts="[cH:1].[C:2](=[O:3])[Cl]>>[c:1][C:2]=[O:3]",
    reaction_class="electrophilic_aromatic_substitution",
    evidence="literature",
    confidence=0.5,
    # Disconnection: An aryl ketone disconnects to the arene and the acyl
    # chloride. The disconnection puts the acyl group back on the carbon it
    # found it on, so it carries no regiochemistry and none of the catalyst.
    disconnection_smarts="[c:1][C:2]=[O:3]>>[cH:1].[C:2](=[O:3])[Cl]",
    notes="Lewis acid is absent, and directing effects are not modelled.",
)

SN2_CYANIDE = ReactionTemplate(
    name="sn2_cyanide_displacement",
    # The bromide leaves as an ion and is written out, so charge balances.
    reaction_smarts="[C:1][Br:2].[C-:3]#[N:4]>>[C:1][C+0:3]#[N:4].[Br-:2]",
    reaction_class="substitution",
    evidence="literature",
    confidence=0.6,
    notes="The product carbon must be given +0 explicitly, or RDKit carries "
          "the cyanide's negative charge into the nitrile.",
)

SAPONIFICATION = ReactionTemplate(
    name="saponification",
    reaction_smarts="[C:1](=[O:2])[O:3][C:4].[OH-:5]>>[C:1](=[O:2])[O-:5].[OH1:3][C:4]",
    reaction_class="hydrolysis",
    evidence="literature",
    confidence=0.6,
    notes="Irreversible in practice because the carboxylate is deprotonated.",
)

ACID_BASE_NEUTRALIZATION = ReactionTemplate(
    name="acid_base_neutralization",
    reaction_smarts="[C:1](=[O:2])[OH:3].[OH-:4]>>[C:1](=[O:2])[O-:3].[OH2+0:4]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.8,
    notes="The water oxygen needs +0 explicitly, or it stays hydroxide.",
)

N_METHYLATION = ReactionTemplate(
    name="n_methylation",
    # The halide leaving group is unmapped, as in williamson_ether: it is not
    # in the products, and mapping it would make RDKit warn on every call.
    # An amide nitrogen is excluded by !$([N][C]=[O]) -- it is not nucleophilic
    # enough for a neutral SN2, so CC(=O)N + CI does not fire.
    reaction_smarts="[NX3;H1,H2;!$([N][C]=[O]):1].[CH3:2][I,Br]>>[N:1][CH3:2]",
    reaction_class="substitution",
    evidence="literature",
    confidence=0.5,
    # Disconnection: An N-methyl group disconnects to the amine and methyl
    # iodide. Over-methylation, which is what makes the forward reaction
    # hard to stop, is invisible from this direction.
    disconnection_smarts="[N:1][CH3:2]>>[N:1][H].[CH3:2][I]",
    notes="SN2 on the methyl halide. Stops at one methyl by construction; the "
          "real reaction over-alkylates to the quaternary ammonium salt. "
          "The base, the ammonium salt and the biological methyl donor "
          "(SAM, not a methyl halide) are all absent.",
)

ENOLATE_FORMATION = ReactionTemplate(
    name="enolate_formation",
    # Only the methyl ketone's alpha carbon: which of several alpha
    # positions deprotonates, and the equilibrium that decides whether any
    # of it does, are not represented.
    reaction_smarts="[CH3:1][C:2](=[O:3])[C:4].[OH-:5]"
                    ">>[CH2-:1][C:2](=[O:3])[C:4].[OH2+0:5]",
    reaction_class="deprotonation",
    reversible=True,
    # Protonation by the water the forward step made. Neither the water
    # nor the hydroxide is carried back, so a route through this rule
    # loses the base; where the proton comes from is not in the graph.
    reverse_smarts="[CH2-:1][C:2](=[O:3])[C:4]>>[CH3+0:1][C:2](=[O:3])[C:4]",
    evidence="literature",
    confidence=0.5,
    notes="The enolate is written as the carbanion; the alkoxide form is "
          "the same species, which is what `resonance.unify` is for. "
          "Thermodynamic vs kinetic control is absent.",
)

ALDOSE_KETOSE_ISOMERIZATION = ReactionTemplate(
    name="aldose_ketose_isomerization",
    # The alpha carbon must be [CH0:3] in the PRODUCT: it becomes a
    # carbonyl, and without that it keeps its implicit hydrogen and goes
    # five-valent. [OH1:2] for the same reason, or the new alcohol oxygen
    # comes out a radical.
    reaction_smarts="[CH:1](=[O:2])[CH:3]([OH:4])[#6:5]"
                    ">>[CH2:1]([OH1:2])[CH0:3](=[OH0:4])[#6:5]",
    reaction_class="isomerization",
    reversible=True,
    # The same edit read right to left; every atom is carried, which is
    # not the norm for a reverse in this library.
    reverse_smarts="[CH2:1]([OH1:2])[CH0:3](=[OH0:4])[#6:5]"
                   ">>[CH:1](=[O:2])[CH:3]([OH:4])[#6:5]",
    evidence="literature",
    confidence=0.4,
    notes="Glucose isomerase, as the graph edit alone. The enediol "
          "intermediate, the metal centre and the equilibrium position "
          "(roughly 50:50 at process temperature) are not represented, and "
          "the template says nothing about which anomer or open form is "
          "present to react.",
)


ALDEHYDE_OXIDATION = ReactionTemplate(
    name="aldehyde_oxidation",
    # The oxygen has to come from somewhere, so water supplies it. Written
    # without water the template creates an oxygen from nothing, which the
    # mass balance check rejects.
    reaction_smarts=f"{_KETONE_OR_ALDEHYDE_C};H1:1]=[O:2].[OH2:3]"
                    ">>[C:1](=[O:2])[OH:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.5,
    # Disconnection: a carboxylic acid on a carbon disconnects to the aldehyde
    # that would oxidize to it, with the water the forward template consumes.
    # Formic and carbonic acids have no carbon to carry and are not matched;
    # nothing in the acid says it was not made by another route.
    disconnection_smarts="[CX3;H0;$(C[#6]):1](=[O:2])[OH1:3]"
                         ">>[CH1:1]=[O:2].[OH2:3]",
    notes="The over-oxidation `primary_alcohol_oxidation` stops short of. "
          "The oxidant is not represented, so the equation is two hydrogens "
          "short on purpose and validation reports that as a warning.",
)


WITTIG_OLEFINATION = ReactionTemplate(
    name="wittig_olefination",
    # The ylide carbon and phosphorus both need +0 in the products, or RDKit
    # carries the zwitterion's charges into the alkene and the oxide.
    reaction_smarts="[C:1]=[O:2].[CH2-:3][P+:4]>>[C:1]=[CH2+0:3].[O:2]=[P+0:4]",
    reaction_class="olefination",
    evidence="literature",
    confidence=0.6,
    notes="Only a non-stabilised methylide is written, so E/Z selectivity -- "
          "the point of choosing a Wittig -- is outside what this expresses.",
)


MICHAEL_ADDITION = ReactionTemplate(
    name="michael_addition",
    # The product is the adduct enolate, carrying the nucleophile's charge.
    # Writing a neutral product instead loses that charge; that version is
    # kept as a decoy.
    reaction_smarts="[C:1]=[C:2][C:3]=[O:4].[C-:5]#[N:6]"
                    ">>[N:6]#[C+0:5][C:1][C:2]=[C:3][O-:4]",
    reaction_class="conjugate_addition",
    evidence="literature",
    confidence=0.5,
    # Disconnection: The enolate disconnects to the enone and cyanide. It is
    # the enolate that disconnects, not the ketone it becomes on
    # protonation.
    disconnection_smarts="[N:6]#[C:5][CH2:1][CH:2]=[CH:3][O-:4]>>[CH2:1]=[CH:2][CH:3]=[O+0:4].[C-:5]#[N:6]",
    notes="1,4-addition. The protonation that gives the ketone is a separate "
          "step, and nothing here says why this nucleophile adds 1,4 rather "
          "than 1,2.",
)

EPOXIDATION = ReactionTemplate(
    name="epoxidation",
    reaction_smarts="[C:1]=[C:2].[O:3][O:4][C:5]=[O:6]"
                    ">>[C:1]1[O:3][C:2]1.[O:4][C:5]=[O:6]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="Peracid oxygen transfer. Written with performic acid; the real "
          "reagent is usually mCPBA. Syn stereospecificity is not modelled.",
)

ALKYNE_SEMIHYDROGENATION = ReactionTemplate(
    name="alkyne_semihydrogenation",
    reaction_smarts="[C:1]#[C:2].[H:3][H:4]>>[H:3][C:1]=[C:2][H:4]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.5,
    notes="Stops at the alkene by construction, which is what a poisoned "
          "catalyst buys; the catalyst and the cis geometry are absent.",
)

AMIDE_HYDROLYSIS = ReactionTemplate(
    name="amide_hydrolysis",
    reaction_smarts="[C:1](=[O:2])[NH1:3][C:4].[OH2:5]"
                    ">>[C:1](=[O:2])[OH:5].[NH2:3][C:4]",
    reaction_class="hydrolysis",
    evidence="literature",
    confidence=0.5,
    notes="Secondary amides only. Amide hydrolysis needs forcing acid or "
          "base; none of that appears here. The same edit cleaves a peptide "
          "bond, which is why no separate template ships.",
)

NITRILE_HYDROLYSIS = ReactionTemplate(
    name="nitrile_hydrolysis",
    reaction_smarts="[C:1]#[N:2].[OH2:3].[OH2:4]"
                    ">>[C:1](=[O:3])[OH:4].[NH3:2]",
    reaction_class="hydrolysis",
    evidence="literature",
    confidence=0.5,
    notes="Both water equivalents must be supplied. The amide intermediate "
          "is skipped, and the ammonia is written free rather than as the "
          "ammonium salt the acidic conditions would give.",
)


FRIEDEL_CRAFTS_ALKYLATION = ReactionTemplate(
    name="friedel_crafts_alkylation",
    # Unlike the acylation above, the halide is mapped and leaves as HX, so
    # the equation balances on every atom. The electrophile is written as
    # what it is not -- a carbonyl carbon -- because an acyl chloride or a
    # chloroformate is an aliphatic carbon on a chlorine too, and acylating
    # under this name is the acylation's result with the wrong mechanism on
    # it.
    reaction_smarts="[cH:1].[C;!$([CX3]=[OX1]):2][Cl:3]>>[c:1][C:2].[Cl:3]",
    reaction_class="electrophilic_aromatic_substitution",
    evidence="literature",
    confidence=0.4,
    notes="Carbocation rearrangement and polyalkylation -- the two reasons "
          "acylation is preferred -- are not represented. An acyl chloride "
          "belongs to friedel_crafts_acylation and is excluded here.",
)

AROMATIC_BROMINATION = ReactionTemplate(
    name="aromatic_bromination",
    reaction_smarts="[cH:1].[Br:2][Br:3]>>[c:1][Br:2].[Br:3]",
    reaction_class="electrophilic_aromatic_substitution",
    evidence="literature",
    confidence=0.6,
    notes="The Lewis acid is absent, and directing effects are not modelled: "
          "on a substituted ring every free position is offered.",
)


BENZENE_SULFONATION = ReactionTemplate(
    name="benzene_sulfonation",
    reaction_smarts="[cH:1].[OH:2][S:3](=[O:4])(=[O:5])[OH:6]"
                    ">>[c:1][S:3](=[O:4])(=[O:5])[OH:6].[OH2:2]",
    reaction_class="electrophilic_aromatic_substitution",
    reversible=True,
    # Steam desulfonation, arity 2 because the water has to come back.
    # Where the equilibrium sits is not represented.
    reverse_smarts="[c:1][S:3](=[O:4])(=[O:5])[OH:6].[OH2:2]"
                   ">>[cH:1].[OH:2][S:3](=[O:4])(=[O:5])[OH:6]",
    evidence="literature",
    confidence=0.5,
    notes="Reversible in practice -- steam desulfonates -- which the reverse "
          "now carries; the position of that equilibrium is not expressed.",
)

CANNIZZARO = ReactionTemplate(
    name="cannizzaro",
    reaction_smarts=f"{_KETONE_OR_ALDEHYDE_C};H1:1]=[O:2]"
                    f".{_KETONE_OR_ALDEHYDE_C};H1:3]=[O:4].[OH-:5]"
                    ">>[C:1](=[O:2])[O-:5].[C:3][O:4]",
    reaction_class="disproportionation",
    evidence="literature",
    confidence=0.5,
    notes="Two equivalents of the same aldehyde: one is oxidised, one "
          "reduced. Only aldehydes with no alpha hydrogen do this, which the "
          "SMARTS does not require -- an enolisable aldehyde aldolises "
          "instead. chemtrans.oxidation.analyze_redox sees the "
          "disproportionation; the template only edits the graph.",
)

DECARBOXYLATION = ReactionTemplate(
    name="decarboxylation",
    reaction_smarts="[C:1][C:2](=[O:3])[OH:4]>>[C:1].[C:2](=[O:3])=[O:4]",
    reaction_class="elimination",
    evidence="literature",
    confidence=0.3,
    notes="Soda-lime decarboxylation, with the base absent. Simple acids "
          "need forcing conditions; beta-keto acids and the enzymatic cases "
          "go far more easily, and the SMARTS does not distinguish them.",
)


#: Every template this library ships, in a stable order.
_STANDARD: tuple[ReactionTemplate, ...] = (
    FISCHER_ESTERIFICATION,
    AMIDE_FORMATION,
    PRIMARY_AMIDE_FORMATION,
    PRIMARY_IMINE_FORMATION,
    ALCOHOL_AMINATION,
    DEHYDRATIVE_ETHERIFICATION,
    HEMIACETAL_FORMATION,
    ACTIVE_ESTER_AMINOLYSIS,
    DIELS_ALDER,
    WILLIAMSON_ETHER,
    SUZUKI_COUPLING,
    ESTER_HYDROLYSIS,
    KETONE_REDUCTION,
    IMINE_FORMATION,
    ACETAL_FORMATION,
    ALKENE_HYDROGENATION,
    ALKENE_BROMINATION,
    MARKOVNIKOV_HYDRATION,
    PRIMARY_ALCOHOL_OXIDATION,
    FRIEDEL_CRAFTS_ACYLATION,
    SN2_CYANIDE,
    SAPONIFICATION,
    ACID_BASE_NEUTRALIZATION,
    N_METHYLATION,
    ENOLATE_FORMATION,
    ALDOSE_KETOSE_ISOMERIZATION,
    ALDEHYDE_OXIDATION,
    WITTIG_OLEFINATION,
    MICHAEL_ADDITION,
    EPOXIDATION,
    ALKYNE_SEMIHYDROGENATION,
    AMIDE_HYDROLYSIS,
    NITRILE_HYDROLYSIS,
    FRIEDEL_CRAFTS_ALKYLATION,
    AROMATIC_BROMINATION,
    BENZENE_SULFONATION,
    CANNIZZARO,
    DECARBOXYLATION,
)


def standard_templates() -> list[ReactionTemplate]:
    """A fresh list of fresh copies of the shipped templates.

    Copies, not just a new list: `ReactionTemplate` is a mutable dataclass,
    so handing out the module-level objects lets one caller's edit reach
    every other. A fuzz case that renamed a returned template really did
    corrupt the library for the rest of the process.
    """
    return [replace(t) for t in _STANDARD]


def default_engine() -> ChemTransEngine:
    """An engine loaded with the standard library."""
    return ChemTransEngine(standard_templates())


@dataclass(frozen=True)
class KnownReaction:
    """A reaction the standard library is known to produce.

    `products` is the complete set the template emits, water and leaving
    groups included, since that is what a replay has to match.
    """
    template_name: str
    reactants: tuple[str, ...]
    products: tuple[str, ...]
    note: str = ""

    def to_dict(self) -> dict:
        return {"template_name": self.template_name,
                "reactants": list(self.reactants),
                "products": list(self.products),
                "note": self.note}


#: Reactions verified against the library. Replayed by the test suite, so
#: an entry that stops reproducing is a failure rather than stale prose.
KNOWN_REACTIONS: tuple[KnownReaction, ...] = (
    # --- written by hand, and long covered by tests/test_known_reactions.py
    KnownReaction("fischer_esterification", ("CC(=O)O", "CCO"),
                  ("CCOC(C)=O", "O"), "acetic acid + ethanol -> ethyl acetate"),
    KnownReaction("primary_amide_formation", ("CC(=O)O", "N"),
                  ("CC(N)=O", "O"),
                  "acetic acid + ammonia -> acetamide. The gap `find_gaps` "
                  "reported: `amide_formation` needs a carbon on the "
                  "nitrogen, so ammonia never matched it."),
    KnownReaction("primary_imine_formation", ("CC=O", "N"),
                  ("CC=N", "O"),
                  "acetaldehyde + ammonia -> ethanimine. `imine_formation` "
                  "needs a carbon on the nitrogen. N-H imines are "
                  "unstable; this is the graph edit, not an isolable "
                  "product."),
    KnownReaction("alcohol_amination", ("CCO", "N"), ("CCN", "O"),
                  "ethanol + ammonia -> ethylamine + water. The real "
                  "process gives di- and triethylamine as well; only the "
                  "first is written."),
    KnownReaction("dehydrative_etherification", ("CCO", "CCO"),
                  ("CCOCC", "O"),
                  "two ethanols -> diethyl ether + water. A self-reaction, "
                  "reachable because combinations allow repetition."),
    KnownReaction("hemiacetal_formation", ("CC=O", "CCO"), ("CCOC(C)O",),
                  "acetaldehyde + ethanol -> the hemiacetal, one product "
                  "and no water. Not isolable as an acyclic compound at "
                  "equilibrium for most carbonyls."),
    KnownReaction("amide_formation", ("CC(=O)O", "CN"),
                  ("CNC(C)=O", "O"),
                  "acetic acid + methylamine -> N-methylacetamide. The same "
                  "graph edit forms a peptide bond, a peptide bond being an "
                  "amide bond, which is why no separate template ships."),
    KnownReaction("active_ester_aminolysis",
                  ("CC(=O)ON1C(=O)CCC1=O", "CN"),
                  ("CNC(C)=O", "O=C1CCC(=O)N1O"),
                  "succinimidyl acetate + methylamine -> N-methylacetamide "
                  "and N-hydroxysuccinimide. The same edit as "
                  "amide_formation, with the activation written out instead "
                  "of assumed."),
    KnownReaction("active_ester_aminolysis",
                  ("O=C(ON1C(=O)CCC1=O)c1cccc(=O)n1O", "NCCCNCCCCNCCCN"),
                  ("NCCCNCCCCNCCCNC(=O)c1cccc(=O)n1O", "O=C1CCC(=O)N1O"),
                  "the 1,2-HOPO succinimidyl ester acylates a terminal amine "
                  "of spermine: the first of the four couplings that build "
                  "3,4,3-LI(1,2-HOPO), the actinide chelator trialled as "
                  "HOPO 14-1."),
    KnownReaction("active_ester_aminolysis",
                  ("O=C(ON1C(=O)CCC1=O)c1cccc(=O)n1O", "NCCCNCCCCNCCCN"),
                  ("NCCCNCCCCN(CCCN)C(=O)c1cccc(=O)n1O", "O=C1CCC(=O)N1O"),
                  "the same ester on one of spermine's internal amines, "
                  "giving the tertiary amide. Both regiochemical outcomes "
                  "are recorded because the template produces both and "
                  "nothing here says which the flask gives."),
    KnownReaction("diels_alder", ("C=CC=C", "C=C"), ("C1=CCCCC1",),
                  "butadiene + ethene -> cyclohexene"),
    KnownReaction("williamson_ether", ("CCO", "CI"), ("CCOC",),
                  "ethanol + iodomethane -> ethyl methyl ether"),
    KnownReaction("suzuki_coupling", ("c1ccccc1B(O)O", "Brc1ccccc1"),
                  ("c1ccc(-c2ccccc2)cc1",),
                  "phenylboronic acid + bromobenzene -> biphenyl"),
    KnownReaction("ester_hydrolysis", ("CC(=O)OCC", "O"),
                  ("CC(=O)O", "CCO"), "ethyl acetate + water"),
    KnownReaction("ketone_reduction", ("CC(C)=O", "[H][H]"), ("CC(C)O",),
                  "acetone -> isopropanol, with the hydrogen written out"),
    KnownReaction("imine_formation", ("CC=O", "CN"), ("CC=NC", "O"),
                  "acetaldehyde + methylamine"),
    KnownReaction("alkene_hydrogenation", ("C=C", "[H][H]"), ("CC",),
                  "ethene -> ethane"),
    KnownReaction("alkene_bromination", ("C=C", "BrBr"), ("BrCCBr",),
                  "ethene -> 1,2-dibromoethane"),
    KnownReaction("markovnikov_hydration", ("CC=C", "O"), ("CC(C)O",),
                  "propene -> propan-2-ol"),
    KnownReaction("primary_alcohol_oxidation", ("CCO",), ("CC=O",),
                  "ethanol -> acetaldehyde. The oxidant is not written, so "
                  "the equation is short two hydrogens on purpose."),
    KnownReaction("friedel_crafts_acylation", ("c1ccccc1", "CC(=O)Cl"),
                  ("CC(=O)c1ccccc1",), "benzene -> acetophenone"),
    KnownReaction("sn2_cyanide_displacement", ("CBr", "[C-]#N"),
                  ("CC#N", "[Br-]"), "bromomethane + cyanide"),
    KnownReaction("saponification", ("CC(=O)OCC", "[OH-]"),
                  ("CC(=O)[O-]", "CCO"), "ethyl acetate + hydroxide"),
    KnownReaction("acid_base_neutralization", ("CC(=O)O", "[OH-]"),
                  ("CC(=O)[O-]", "O"), "acetic acid + hydroxide"),
    KnownReaction("n_methylation", ("CN", "CI"), ("CNC",),
                  "methylamine + iodomethane -> dimethylamine. The iodide is "
                  "not written, so the equation is short HI on purpose."),
    KnownReaction("n_methylation", ("c1ccccc1N", "CI"), ("CNc1ccccc1",),
                  "aniline + iodomethane -> N-methylaniline"),
    KnownReaction("enolate_formation", ("CC(C)=O", "[OH-]"),
                  ("O", "[CH2-]C(C)=O"),
                  "acetone + hydroxide -> acetone enolate. Recorded in the "
                  "carbanion form; the alkoxide drawing C=C(C)[O-] is the "
                  "same anion and `explore(unify_resonance=True)` is what "
                  "recognises it as this entry."),
    KnownReaction("aldose_ketose_isomerization",
                  ("OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O",),
                  ("O=C(CO)[C@@H](O)[C@H](O)[C@H](O)CO",),
                  "D-glucose -> D-fructose, the open-chain forms. The sound "
                  "version of the glucose_isomerase_attempt decoy: same "
                  "disconnection, with the alpha carbon's hydrogen "
                  "accounted for."),

    # --- found by running explore() over a shelf of common reagents
    KnownReaction("fischer_esterification", ("CC(=O)O", "CC(=O)O"),
                  ("CC(=O)OC(C)=O", "O"),
                  "acetic acid with itself -> acetic anhydride. A "
                  "self-reaction, reachable only because combinations "
                  "allow repetition."),
    KnownReaction("diels_alder", ("C=CC=C", "C=CC=C"),
                  ("C=CC1CC=CCC1",),
                  "butadiene with itself -> 4-vinylcyclohexene. The other "
                  "self-reaction, and a real industrial route."),
    KnownReaction("williamson_ether", ("CCO", "CCBr"), ("CCOCC",),
                  "ethanol + bromoethane -> diethyl ether"),
    KnownReaction("alkene_hydrogenation", ("C=CC=C", "[H][H]"), ("C=CCC",),
                  "butadiene, partially hydrogenated to 1-butene"),
    KnownReaction("alkene_bromination", ("C=CC=C", "BrBr"),
                  ("C=CC(Br)CBr",),
                  "butadiene + bromine, 1,2-addition. The 1,4-adduct also "
                  "forms in practice and this library cannot express it."),
    KnownReaction("imine_formation", ("CC(C)=O", "CN"), ("CN=C(C)C", "O"),
                  "acetone + methylamine"),

    # --- found by re-running explore() over acetic acid, ethanol, acetone,
    # --- benzene and methylamine. The other textbook findings use templates
    # --- outside the standard set (ammonium_carboxylate_formation,
    # --- acetic_acid_ketonization, alcohol_dehydration), which this
    # --- catalogue's replay cannot load.
    KnownReaction("acetal_formation", ("CC(C)=O", "CCO", "CCO"),
                  ("CCOC(C)(C)OCC", "O"),
                  "acetone + two ethanols -> 2,2-diethoxypropane + water, a "
                  "ketal. An equilibrium that sits towards the ketone unless "
                  "water is removed."),

    # --- the second organic batch, each product read back off RDKit
    KnownReaction("aldehyde_oxidation", ("CC=O", "O"), ("CC(=O)O",),
                  "acetaldehyde -> acetic acid. Two hydrogens short, like "
                  "primary_alcohol_oxidation: the oxidant is not written."),
    KnownReaction("wittig_olefination",
                  ("CC=O", "[CH2-][P+](c1ccccc1)(c1ccccc1)c1ccccc1"),
                  ("C=CC", "O=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
                  "acetaldehyde + methylenetriphenylphosphorane -> propene "
                  "and triphenylphosphine oxide"),
    KnownReaction("michael_addition", ("C=CC=O", "[C-]#N"),
                  ("N#CCC=C[O-]",),
                  "acrolein + cyanide -> the adduct enolate, charge carried "
                  "through"),
    KnownReaction("epoxidation", ("C=C", "OOC=O"), ("C1CO1", "O=CO"),
                  "ethene + performic acid -> oxirane + formic acid"),
    KnownReaction("alkyne_semihydrogenation", ("CC#C", "[H][H]"), ("C=CC",),
                  "propyne -> propene"),
    KnownReaction("amide_hydrolysis", ("CNC(C)=O", "O"), ("CC(=O)O", "CN"),
                  "N-methylacetamide + water. The exact reverse of the "
                  "amide_formation entry above."),
    KnownReaction("nitrile_hydrolysis", ("CC#N", "O", "O"), ("CC(=O)O", "N"),
                  "acetonitrile + two waters -> acetic acid + ammonia"),
    KnownReaction("acetal_formation", ("CC=O", "CO", "CO"),
                  ("COC(C)OC", "O"),
                  "acetaldehyde + two methanols -> 1,1-dimethoxyethane + "
                  "water. The last shipped template without a replay: it "
                  "consumes three molecules, so nothing exercised it until "
                  "`explore` could reach a template of that arity."),
    KnownReaction("friedel_crafts_alkylation", ("c1ccccc1", "CCl"),
                  ("Cc1ccccc1", "Cl"), "benzene + chloromethane -> toluene"),
    KnownReaction("aromatic_bromination", ("c1ccccc1", "BrBr"),
                  ("Br", "Brc1ccccc1"), "benzene -> bromobenzene + HBr"),
    KnownReaction("benzene_sulfonation", ("c1ccccc1", "OS(=O)(=O)O"),
                  ("O", "O=S(=O)(O)c1ccccc1"),
                  "benzene + sulfuric acid -> benzenesulfonic acid"),
    KnownReaction("cannizzaro", ("O=Cc1ccccc1", "O=Cc1ccccc1", "[OH-]"),
                  ("O=C([O-])c1ccccc1", "OCc1ccccc1"),
                  "two benzaldehydes + hydroxide -> benzoate + benzyl "
                  "alcohol. Benzaldehyde has no alpha hydrogen, which is why "
                  "this and not an aldol."),
    KnownReaction("decarboxylation", ("CC(=O)O",), ("C", "O=C=O"),
                  "acetic acid -> methane + carbon dioxide"),

    # --- found by running explore() over acetic acid, ethanol,
    # --- acetaldehyde and ammonia
    KnownReaction("acetal_formation", ("CC=O", "CCO", "CCO"),
                  ("CCOC(C)OCC", "O"),
                  "acetaldehyde + two ethanols -> 1,1-diethoxyethane + "
                  "water. The ethanol twin of the methanol entry above."),

    # --- the elements family, including the basic elements added later.
    # --- Each product was confirmed against RDKit.
    KnownReaction("beryllium_oxidation", ("[Be]", "[Be]", "O=O"),
                  ("[Be]=[O]", "[Be]=[O]"),
                  "beryllium -> beryllium oxide"),
    KnownReaction("boron_oxidation", ("[B]", "[B]", "[B]", "[B]",
                                       "O=O", "O=O", "O=O"),
                  ("O=BOB=O", "O=BOB=O"),
                  "boron -> boron oxide, written as a B-O-B graph"),
    KnownReaction("barium_oxidation", ("[Ba]", "[Ba]", "O=O"),
                  ("[O]=[Ba]", "[O]=[Ba]"),
                  "barium -> barium oxide"),
    KnownReaction("barium_water_hydrogen", ("[Ba]", "O", "O"),
                  ("[Ba+2]", "[OH-]", "[OH-]", "[H][H]"),
                  "barium + water -> barium hydroxide + hydrogen, net ionic"),
    KnownReaction("titanium_oxidation", ("[Ti]", "O=O"),
                  ("[O]=[Ti]=[O]",),
                  "titanium -> titanium dioxide, written as O=Ti=O"),
    KnownReaction("chromium_oxidation", ("[Cr]", "[Cr]", "[Cr]", "[Cr]",
                                          "O=O", "O=O", "O=O"),
                  ("[O]=[Cr][O][Cr]=[O]", "[O]=[Cr][O][Cr]=[O]"),
                  "chromium -> chromium(III) oxide"),
    KnownReaction("manganese_acid_displacement",
                  ("[Mn]", "[H+]", "[H+]"),
                  ("[Mn+2]", "[H][H]"),
                  "manganese + acid -> manganese(II) + hydrogen"),
    KnownReaction("cobalt_acid_displacement", ("[Co]", "[H+]", "[H+]"),
                  ("[Co+2]", "[H][H]"),
                  "cobalt + acid -> cobalt(II) + hydrogen"),
    KnownReaction("nickel_oxidation", ("[Ni]", "[Ni]", "O=O"),
                  ("[O]=[Ni]", "[O]=[Ni]"),
                  "nickel -> nickel(II) oxide"),
    KnownReaction("tin_oxidation", ("[Sn]", "O=O"),
                  ("[O]=[Sn]=[O]",),
                  "tin -> tin(IV) oxide, written as O=Sn=O"),
    KnownReaction("lead_oxidation", ("[Pb]", "[Pb]", "O=O"),
                  ("[O]=[Pb]", "[O]=[Pb]"),
                  "lead -> lead(II) oxide"),
    KnownReaction("mercury_oxidation", ("[Hg]", "[Hg]", "O=O"),
                  ("[O]=[Hg]", "[O]=[Hg]"),
                  "mercury -> mercury(II) oxide"),
    KnownReaction("mercury_sulfide_formation", ("[Hg]", "[S]"),
                  ("[S]=[Hg]",),
                  "mercury + sulfur -> mercury(II) sulfide"),
    KnownReaction("uranium_tetrafluoride_reduction",
                  ("F[U](F)(F)F", "[Mg]", "[Mg]"),
                  ("[F][Mg][F]", "[F][Mg][F]", "[U]"),
                  "uranium tetrafluoride + magnesium -> uranium + magnesium "
                  "fluoride"),
    KnownReaction("rubidium_water_hydrogen",
                  ("[Rb]", "[Rb]", "O", "O"),
                  ("[Rb+]", "[Rb+]", "[OH-]", "[OH-]", "[H][H]"),
                  "rubidium + water -> rubidium hydroxide + hydrogen"),
    KnownReaction("rubidium_chlorination", ("[Rb]", "[Rb]", "ClCl"),
                  ("[Rb+]", "[Rb+]", "[Cl-]", "[Cl-]"),
                  "rubidium + chlorine -> rubidium chloride"),
    KnownReaction("caesium_water_hydrogen",
                  ("[Cs]", "[Cs]", "O", "O"),
                  ("[Cs+]", "[Cs+]", "[OH-]", "[OH-]", "[H][H]"),
                  "caesium + water -> caesium hydroxide + hydrogen"),
    KnownReaction("caesium_chlorination", ("[Cs]", "[Cs]", "ClCl"),
                  ("[Cs+]", "[Cs+]", "[Cl-]", "[Cl-]"),
                  "caesium + chlorine -> caesium chloride"),
    KnownReaction("strontium_oxidation", ("[Sr]", "[Sr]", "O=O"),
                  ("[O]=[Sr]", "[O]=[Sr]"),
                  "strontium -> strontium oxide"),
    KnownReaction("strontium_water_hydrogen", ("[Sr]", "O", "O"),
                  ("[Sr+2]", "[OH-]", "[OH-]", "[H][H]"),
                  "strontium + water -> strontium hydroxide + hydrogen"),
    KnownReaction("gallium_acid_displacement",
                  ("[Ga]", "[Ga]", "[H+]", "[H+]", "[H+]", "[H+]",
                   "[H+]", "[H+]"),
                  ("[Ga+3]", "[Ga+3]", "[H][H]", "[H][H]", "[H][H]"),
                  "gallium + acid -> gallium(III) + hydrogen"),
    KnownReaction("indium_acid_displacement",
                  ("[In]", "[In]", "[H+]", "[H+]", "[H+]", "[H+]",
                   "[H+]", "[H+]"),
                  ("[In+3]", "[In+3]", "[H][H]", "[H][H]", "[H][H]"),
                  "indium + acid -> indium(III) + hydrogen"),
    KnownReaction("germanium_oxidation", ("[Ge]", "O=O"),
                  ("[O]=[Ge]=[O]",),
                  "germanium -> germanium dioxide"),
    KnownReaction("selenium_oxidation", ("[Se]", "O=O"),
                  ("O=[Se]=O",),
                  "selenium -> selenium dioxide"),
    KnownReaction("tellurium_oxidation", ("[Te]", "O=O"),
                  ("O=[Te]=O",),
                  "tellurium -> tellurium dioxide"),
    KnownReaction("antimony_oxidation", ("[Sb]", "[Sb]", "[Sb]", "[Sb]",
                                          "O=O", "O=O", "O=O"),
                  ("[O]=[Sb][O][Sb]=[O]", "[O]=[Sb][O][Sb]=[O]"),
                  "antimony -> antimony(III) oxide"),
    KnownReaction("bismuth_oxidation", ("[Bi]", "[Bi]", "[Bi]", "[Bi]",
                                          "O=O", "O=O", "O=O"),
                  ("[O]=[Bi][O][Bi]=[O]", "[O]=[Bi][O][Bi]=[O]"),
                  "bismuth -> bismuth(III) oxide"),
    KnownReaction("zirconium_oxidation", ("[Zr]", "O=O"),
                  ("[O]=[Zr]=[O]",),
                  "zirconium -> zirconium dioxide"),
    KnownReaction("cadmium_oxidation", ("[Cd]", "[Cd]", "O=O"),
                  ("[O]=[Cd]", "[O]=[Cd]"),
                  "cadmium -> cadmium oxide"),
    KnownReaction("cadmium_acid_displacement",
                  ("[Cd]", "[H+]", "[H+]"),
                  ("[Cd+2]", "[H][H]"),
                  "cadmium + acid -> cadmium(II) + hydrogen"),
    KnownReaction("molybdenum_oxidation",
                  ("[Mo]", "[Mo]", "O=O", "O=O", "O=O"),
                  ("[O]=[Mo](=[O])=[O]", "[O]=[Mo](=[O])=[O]"),
                  "molybdenum -> molybdenum trioxide"),
    KnownReaction("tungsten_oxidation",
                  ("[W]", "[W]", "O=O", "O=O", "O=O"),
                  ("[O]=[W](=[O])=[O]", "[O]=[W](=[O])=[O]"),
                  "tungsten -> tungsten trioxide"),
    KnownReaction("arsenic_oxidation",
                  ("[As]", "[As]", "[As]", "[As]", "O=O", "O=O", "O=O"),
                  ("O=[As]O[As]=O", "O=[As]O[As]=O"),
                  "arsenic -> arsenic(III) oxide"),
    KnownReaction("vanadium_acid_displacement",
                  ("[V]", "[H+]", "[H+]"),
                  ("[V+2]", "[H][H]"),
                  "vanadium + acid -> vanadium(II) + hydrogen"),
    KnownReaction("hafnium_oxidation", ("[Hf]", "O=O"),
                  ("[O]=[Hf]=[O]",),
                  "hafnium -> hafnium dioxide"),
    KnownReaction("yttrium_oxidation",
                  ("[Y]", "[Y]", "[Y]", "[Y]", "O=O", "O=O", "O=O"),
                  ("[O]=[Y][O][Y]=[O]", "[O]=[Y][O][Y]=[O]"),
                  "yttrium -> yttrium oxide"),
    KnownReaction("scandium_oxidation",
                  ("[Sc]", "[Sc]", "[Sc]", "[Sc]", "O=O", "O=O", "O=O"),
                  ("[O]=[Sc][O][Sc]=[O]", "[O]=[Sc][O][Sc]=[O]"),
                  "scandium -> scandium oxide"),
    KnownReaction("thallium_acid_displacement",
                  ("[Tl]", "[Tl]", "[H+]", "[H+]"),
                  ("[Tl+]", "[Tl+]", "[H][H]"),
                  "thallium + acid -> thallium(I) + hydrogen"),
    KnownReaction("thallium_oxidation",
                  ("[Tl]", "[Tl]", "[Tl]", "[Tl]", "O=O"),
                  ("[Tl][O][Tl]", "[Tl][O][Tl]"),
                  "thallium -> thallium(I) oxide"),
    KnownReaction("xenon_difluoride_formation", ("[Xe]", "FF"),
                  ("F[Xe]F",),
                  "xenon + fluorine -> xenon difluoride"),
    KnownReaction("ruthenium_oxidation", ("[Ru]", "O=O"),
                  ("[O]=[Ru]=[O]",),
                  "ruthenium -> ruthenium dioxide"),
    KnownReaction("rhodium_oxidation",
                  ("[Rh]", "[Rh]", "[Rh]", "[Rh]", "O=O", "O=O", "O=O"),
                  ("[O]=[Rh][O][Rh]=[O]", "[O]=[Rh][O][Rh]=[O]"),
                  "rhodium -> rhodium(III) oxide"),
    KnownReaction("iridium_oxidation", ("[Ir]", "O=O"),
                  ("[O]=[Ir]=[O]",),
                  "iridium -> iridium dioxide"),
    KnownReaction("osmium_oxidation", ("[Os]", "O=O", "O=O"),
                  ("[O]=[Os](=[O])(=[O])=[O]",),
                  "osmium -> osmium tetroxide"),
    KnownReaction("niobium_chlorination",
                  ("[Nb]", "[Nb]", "ClCl", "ClCl", "ClCl", "ClCl", "ClCl"),
                  ("[Cl][Nb]([Cl])([Cl])([Cl])[Cl]",
                   "[Cl][Nb]([Cl])([Cl])([Cl])[Cl]"),
                  "niobium + chlorine -> niobium pentachloride"),
    KnownReaction("tantalum_chlorination",
                  ("[Ta]", "[Ta]", "ClCl", "ClCl", "ClCl", "ClCl", "ClCl"),
                  ("[Cl][Ta]([Cl])([Cl])([Cl])[Cl]",
                   "[Cl][Ta]([Cl])([Cl])([Cl])[Cl]"),
                  "tantalum + chlorine -> tantalum pentachloride"),
    KnownReaction("rhenium_oxidation",
                  ("[Re]", "[Re]", "[Re]", "[Re]", "O=O", "O=O", "O=O",
                   "O=O", "O=O", "O=O", "O=O"),
                  ("[O]=[Re](=[O])(=[O])[O][Re](=[O])(=[O])=[O]",
                   "[O]=[Re](=[O])(=[O])[O][Re](=[O])(=[O])=[O]"),
                  "rhenium -> rhenium(VII) oxide"),
    KnownReaction("palladium_oxidation", ("[Pd]", "[Pd]", "O=O"),
                  ("[O]=[Pd]", "[O]=[Pd]"),
                  "palladium -> palladium(II) oxide"),
    KnownReaction("platinum_oxidation", ("[Pt]", "O=O"),
                  ("[O]=[Pt]=[O]",),
                  "platinum -> platinum dioxide"),
    KnownReaction("lanthanide_oxidation",
                  ("[La]", "[La]", "[La]", "[La]", "O=O", "O=O", "O=O"),
                  ("[O]=[La][O][La]=[O]", "[O]=[La][O][La]=[O]"),
                  "lanthanide -> lanthanide(III) oxide, shown for lanthanum"),
    KnownReaction("cerium_oxidation", ("[Ce]", "O=O"),
                  ("[O]=[Ce]=[O]",),
                  "cerium -> cerium dioxide"),
    KnownReaction("thorium_oxidation", ("[Th]", "O=O"),
                  ("[O]=[Th]=[O]",),
                  "thorium -> thorium dioxide"),
    KnownReaction("hydrogen_oxidation",
                  ("[2H][2H]", "[2H][2H]", "O=O"),
                  ("[2H]O[2H]", "[2H]O[2H]"),
                  "deuterium -> deuterium oxide through the isotope-blind "
                  "hydrogen_oxidation template"),
    KnownReaction("hydrogen_oxidation",
                  ("[3H][3H]", "[3H][3H]", "O=O"),
                  ("[3H]O[3H]", "[3H]O[3H]"),
                  "tritium -> tritium oxide through the isotope-blind "
                  "hydrogen_oxidation template"),
    KnownReaction("deuterium_oxide_electrolysis",
                  ("[2H]O[2H]", "[2H]O[2H]"),
                  ("O=O", "[2H][2H]", "[2H][2H]"),
                  "heavy water -> deuterium + oxygen"),
    KnownReaction("deuterium_combustion",
                  ("[2H][2H]", "[2H][2H]", "O=O"),
                  ("[2H]O[2H]", "[2H]O[2H]"),
                  "deuterium -> deuterium oxide, isotope-specific template"),
    KnownReaction("tritium_oxide_electrolysis",
                  ("[3H]O[3H]", "[3H]O[3H]"),
                  ("O=O", "[3H][3H]", "[3H][3H]"),
                  "tritiated water -> tritium + oxygen"),
    KnownReaction("praseodymium_acid_displacement",
                  ("[Pr]", "[Pr]", "[H+]", "[H+]", "[H+]", "[H+]",
                   "[H+]", "[H+]"),
                  ("[Pr+3]", "[Pr+3]", "[H][H]", "[H][H]", "[H][H]"),
                  "praseodymium + acid -> praseodymium(III) + hydrogen"),
    KnownReaction("terbium_acid_displacement",
                  ("[Tb]", "[Tb]", "[H+]", "[H+]", "[H+]", "[H+]",
                   "[H+]", "[H+]"),
                  ("[Tb+3]", "[Tb+3]", "[H][H]", "[H][H]", "[H][H]"),
                  "terbium + acid -> terbium(III) + hydrogen"),
    KnownReaction("promethium_acid_displacement",
                  ("[Pm]", "[Pm]", "[H+]", "[H+]", "[H+]", "[H+]",
                   "[H+]", "[H+]"),
                  ("[Pm+3]", "[Pm+3]", "[H][H]", "[H][H]", "[H][H]"),
                  "promethium + acid -> promethium(III) + hydrogen"),
    KnownReaction("technetium_oxidation",
                  ("[Tc]", "[Tc]", "[Tc]", "[Tc]", "O=O", "O=O", "O=O",
                   "O=O", "O=O", "O=O", "O=O"),
                  ("[O]=[Tc](=[O])(=[O])[O][Tc](=[O])(=[O])=[O]",
                   "[O]=[Tc](=[O])(=[O])[O][Tc](=[O])(=[O])=[O]"),
                  "technetium -> technetium(VII) oxide"),
    KnownReaction("polonium_oxidation", ("[Po]", "O=O"),
                  ("[O]=[Po]=[O]",),
                  "polonium -> polonium dioxide"),
    KnownReaction("radium_water_hydrogen", ("[Ra]", "O", "O"),
                  ("[Ra+2]", "[OH-]", "[OH-]", "[H][H]"),
                  "radium + water -> radium hydroxide + hydrogen"),
    KnownReaction("francium_water_hydrogen",
                  ("[Fr]", "[Fr]", "O", "O"),
                  ("[Fr+]", "[Fr+]", "[OH-]", "[OH-]", "[H][H]"),
                  "francium + water -> francium hydroxide + hydrogen"),
    KnownReaction("hydrogen_astatide_formation",
                  ("[At-]", "[H+]"),
                  ("[AtH]",),
                  "astatide + proton -> hydrogen astatide"),
    KnownReaction("actinium_acid_displacement",
                  ("[Ac]", "[Ac]", "[H+]", "[H+]", "[H+]", "[H+]",
                   "[H+]", "[H+]"),
                  ("[Ac+3]", "[Ac+3]", "[H][H]", "[H][H]", "[H][H]"),
                  "actinium + acid -> actinium(III) + hydrogen"),
    KnownReaction("protactinium_chlorination",
                  ("[Pa]", "[Pa]", "ClCl", "ClCl", "ClCl", "ClCl",
                   "ClCl"),
                  ("[Cl][Pa]([Cl])([Cl])([Cl])[Cl]",
                   "[Cl][Pa]([Cl])([Cl])([Cl])[Cl]"),
                  "protactinium + chlorine -> protactinium pentachloride"),
    KnownReaction("neon_protonation",
                  ("[Ne]", "[H+]"),
                  ("[NeH+]",),
                  "neon + proton -> neon hydride ion"),
    KnownReaction("argon_protonation",
                  ("[Ar]", "[H+]"),
                  ("[ArH+]",),
                  "argon + proton -> argon hydride ion"),
    KnownReaction("krypton_protonation",
                  ("[Kr]", "[H+]"),
                  ("[KrH+]",),
                  "krypton + proton -> krypton hydride ion"),
    KnownReaction("radon_protonation",
                  ("[Rn]", "[H+]"),
                  ("[RnH+]",),
                  "radon + proton -> radon hydride ion"),
    # Core textbook transformations and the reactivity series. Net ionic
    # entries carry no spectator ions; direction is curated, not derived.
    KnownReaction("alcohol_dehydration", ("CCO",), ("C=C", "O"),
                  "ethanol -> ethene + water"),
    KnownReaction("aldehyde_decarbonylation", ("CC=O",),
                  ("C", "[C-]#[O+]"),
                  "acetaldehyde -> methane + carbon monoxide"),
    KnownReaction("aldol_addition", ("CC=O", "CC=O"), ("CC(O)CC=O",),
                  "two acetaldehydes -> 3-hydroxybutanal"),
    KnownReaction("alkane_isomerization", ("CCCC",), ("CC(C)C",),
                  "butane -> isobutane"),
    KnownReaction("amine_protonation", ("CN", "[H+]"), ("C[NH3+]",),
                  "methylamine + proton -> methylammonium"),
    KnownReaction("carboxylate_protonation",
                  ("CC(=O)[O-]", "[H+]"), ("CC(=O)O",),
                  "acetate + proton -> acetic acid"),
    KnownReaction("bicarbonate_acidification",
                  ("[O-]C(=O)O", "[H+]"), ("O", "O=C=O"),
                  "bicarbonate + proton -> carbon dioxide + water"),
    KnownReaction("ozone_formation", ("O=O", "[O]"), ("O=[O+][O-]",),
                  "dioxygen + oxygen atom -> ozone"),
    KnownReaction("methane_combustion", ("C", "O=O", "O=O"),
                  ("O", "O", "O=C=O"),
                  "methane + two oxygens -> carbon dioxide + two waters"),
    KnownReaction("silver_chloride_precipitation",
                  ("[Ag+]", "[Cl-]"), ("[Cl][Ag]",),
                  "silver ion + chloride -> silver chloride"),
    KnownReaction("zinc_displaces_copper",
                  ("[Zn]", "[Cu+2]"), ("[Cu]", "[Zn+2]"),
                  "zinc + copper(II) -> copper + zinc(II)"),
    KnownReaction("iron_displaces_copper",
                  ("[Fe]", "[Cu+2]"), ("[Cu]", "[Fe+2]"),
                  "iron + copper(II) -> copper + iron(II)"),
    KnownReaction("copper_displaces_silver",
                  ("[Cu]", "[Ag+]", "[Ag+]"),
                  ("[Ag]", "[Ag]", "[Cu+2]"),
                  "copper + two silver ions -> two silvers + copper(II)"),
    KnownReaction("chlorine_displaces_bromide",
                  ("ClCl", "[Br-]", "[Br-]"),
                  ("BrBr", "[Cl-]", "[Cl-]"),
                  "chlorine + two bromides -> bromine + two chlorides"),
    KnownReaction("bromine_displaces_iodide",
                  ("BrBr", "[I-]", "[I-]"),
                  ("II", "[Br-]", "[Br-]"),
                  "bromine + two iodides -> iodine + two bromides"),
    KnownReaction("chlorine_displaces_iodide",
                  ("ClCl", "[I-]", "[I-]"),
                  ("II", "[Cl-]", "[Cl-]"),
                  "chlorine + two iodides -> iodine + two chlorides"),
    # Metal activity series: acid displacement, water reduction, cementation.
    # Net ionic; which metal reacts is curated, not derived.
    KnownReaction("aluminium_acid_displacement",
                  ("[Al]", "[Al]", "[H+]", "[H+]", "[H+]", "[H+]",
                   "[H+]", "[H+]"),
                  ("[Al+3]", "[Al+3]", "[H][H]", "[H][H]", "[H][H]"),
                  "aluminium + acid -> aluminium(III) + hydrogen"),
    KnownReaction("iron_acid_displacement",
                  ("[Fe]", "[H+]", "[H+]"),
                  ("[Fe+2]", "[H][H]"),
                  "iron + acid -> iron(II) + hydrogen"),
    KnownReaction("magnesium_acid_displacement",
                  ("[Mg]", "[H+]", "[H+]"),
                  ("[Mg+2]", "[H][H]"),
                  "magnesium + acid -> magnesium(II) + hydrogen"),
    KnownReaction("metal_acid_displacement",
                  ("[Zn]", "Cl", "Cl"),
                  ("[Cl][Zn][Cl]", "[H][H]"),
                  "zinc + hydrochloric acid -> zinc chloride + hydrogen"),
    KnownReaction("calcium_water_hydrogen",
                  ("[Ca]", "O", "O"),
                  ("[Ca+2]", "[H][H]", "[OH-]", "[OH-]"),
                  "calcium + two waters -> calcium(II) + hydrogen + hydroxide"),
    KnownReaction("lithium_water_hydrogen",
                  ("[Li]", "[Li]", "O", "O"),
                  ("[H][H]", "[Li+]", "[Li+]", "[OH-]", "[OH-]"),
                  "lithium + water -> lithium ion + hydrogen + hydroxide"),
    KnownReaction("sodium_water_hydrogen",
                  ("[Na]", "[Na]", "O", "O"),
                  ("[H][H]", "[Na+]", "[Na+]", "[OH-]", "[OH-]"),
                  "sodium + water -> sodium ion + hydrogen + hydroxide"),
    KnownReaction("potassium_water_hydrogen",
                  ("[K]", "[K]", "O", "O"),
                  ("[H][H]", "[K+]", "[K+]", "[OH-]", "[OH-]"),
                  "potassium + water -> potassium ion + hydrogen + hydroxide"),
    KnownReaction("copper_cementation",
                  ("[Cu+2]", "[Fe]"),
                  ("[Cu]", "[Fe+2]"),
                  "iron + copper(II) -> copper + iron(II)"),
    KnownReaction("silver_copper_cementation",
                  ("[Ag+]", "[Ag+]", "[Cu]"),
                  ("[Ag]", "[Ag]", "[Cu+2]"),
                  "copper + two silver ions -> two silvers + copper(II)"),
    KnownReaction("palladium_zinc_cementation",
                  ("Cl[Pd-2](Cl)(Cl)Cl", "[Zn]"),
                  ("[Cl-]", "[Cl-]", "[Cl-]", "[Cl-]", "[Pd]", "[Zn+2]"),
                  "zinc reduces tetrachloropalladate(II) to palladium"),
    KnownReaction("platinum_zinc_cementation",
                  ("Cl[Pt-2](Cl)(Cl)(Cl)(Cl)Cl", "[Zn]", "[Zn]"),
                  ("[Cl-]", "[Cl-]", "[Cl-]", "[Cl-]", "[Cl-]", "[Cl-]",
                   "[Pt]", "[Zn+2]", "[Zn+2]"),
                  "zinc reduces hexachloroplatinate(II) to platinum"),
    # --- steam: water above its boiling point as a reagent
    KnownReaction("methanol_steam_reforming", ("CO", "O"),
                  ("O=C=O", "[H][H]", "[H][H]", "[H][H]"),
                  "methanol + water -> CO2 + 3 H2. The overall reaction; "
                  "the usual path goes through CO and the shift."),
    KnownReaction("ethanol_steam_reforming", ("CCO", "O", "O", "O"),
                  ("O=C=O", "O=C=O", "[H][H]", "[H][H]", "[H][H]", "[H][H]", "[H][H]", "[H][H]"),
                  "ethanol + 3 water -> 2 CO2 + 6 H2. The thermodynamic "
                  "limit, not a yield."),
    KnownReaction("ethane_steam_reforming", ("CC", "O", "O"),
                  ("[C-]#[O+]", "[C-]#[O+]", "[H][H]", "[H][H]", "[H][H]", "[H][H]", "[H][H]"),
                  "ethane + 2 water -> 2 CO + 5 H2. Ends at CO, as methane "
                  "reforming does."),
    KnownReaction("toluene_steam_dealkylation", ("Cc1ccccc1", "O"),
                  ("c1ccccc1", "[C-]#[O+]", "[H][H]", "[H][H]"),
                  "toluene + water -> benzene + CO + 2 H2. The methyl "
                  "leaves as CO and the ring survives."),
    KnownReaction("iron_steam_oxidation", ("[Fe]", "O"),
                  ("[O]=[Fe]", "[H][H]"),
                  "iron + steam -> iron oxide + H2, the steam-iron "
                  "process. The real product is magnetite."),
    KnownReaction("zinc_steam_oxidation", ("[Zn]", "O"),
                  ("[O]=[Zn]", "[H][H]"),
                  "zinc + steam -> zinc oxide + H2. Zinc does not do this "
                  "with cold water."),
    KnownReaction("magnesium_steam_oxidation", ("[Mg]", "O"),
                  ("[O]=[Mg]", "[H][H]"),
                  "magnesium + steam -> magnesia + H2, vigorous where cold "
                  "water is very slow."),
    KnownReaction("calcium_carbide_hydrolysis",
                  ("[C-]#[C-]", "[Ca+2]", "O", "O"),
                  ("C#C", "[OH][Ca][OH]"),
                  "calcium carbide + 2 water -> acetylene + slaked lime, "
                  "the carbide lamp."),
    # --- maillard: neither step was replayed here, which is how the
    #     Amadori stereocentre bug survived. Written with D-glucose as a
    #     sugar actually is, so the replay covers the configuration.
    KnownReaction("maillard_schiff_base",
                  ("OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O", "CN"),
                  ("CN=C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO", "O"),
                  "open-chain D-glucose + methylamine -> the aldosylamine. "
                  "The amine stands in for a lysine side chain."),
    KnownReaction("amadori_rearrangement",
                  ("CN=C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO",),
                  ("CNCC(=O)[C@@H](O)[C@H](O)[C@H](O)CO",),
                  "the aldosylamine -> the 1-amino-1-deoxy-2-ketose. C2 "
                  "becomes the ketone and loses its configuration, which "
                  "is what the Amadori product is; the other three "
                  "centres carry through."),
)


def known_molecules() -> list[str]:
    """Every molecule appearing in `KNOWN_REACTIONS`.

    Intended for `explore(..., known=known_molecules())`, so that a run
    reports only what the library has not already catalogued.
    """
    # A dict as an ordered set: membership is O(1) and the first mention
    # keeps its position.
    seen: dict[str, None] = {}
    for reaction in KNOWN_REACTIONS:
        for smiles in reaction.reactants + reaction.products:
            seen[smiles] = None
    return list(seen)


def reactions_for(template_name: str) -> list[KnownReaction]:
    """The recorded reactions of one template."""
    return [r for r in KNOWN_REACTIONS if r.template_name == template_name]


@dataclass(frozen=True)
class Shelf:
    """A named set of substrates for `explore`, as `FINDINGS.md` ran it.

    A shelf carries no families: the same substrates swept with the organic
    set and with `all` are two runs, and the ledger counts them separately.
    Registered so a run in the ledger can be repeated by name, and so
    `tests/test_shelves.py` can pin what each one returns.
    """
    name: str
    substrates: tuple[str, ...]
    note: str = ""

    def to_dict(self) -> dict:
        return {"name": self.name,
                "substrates": list(self.substrates),
                "note": self.note}


#: The shelves the ledger has run. `unsaturated` and `redox` were first
#: swept in an earlier session whose substrates were not recorded; the two
#: here are defined fresh, and their counts replace the old ones.
SHELVES: tuple[Shelf, ...] = (
    Shelf("organic", ("CC(=O)O", "CCO", "CC=O", "CO", "CN", "c1ccccc1"),
          "acid, alcohol, aldehyde, amine and an arene"),
    Shelf("ammonia", ("CC(=O)O", "CCO", "CC=O", "N"),
          "the `find_gaps` shelf: ammonia reacts only through the "
          "templates written for a nitrogen with no carbon"),
    Shelf("co2", ("O=C=O", "CCO", "CO", "CN", "O", "OCCO"),
          "CO2 beside the alcohols and amine it carbonylates"),
    Shelf("sugar", ("OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
                    "OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O",
                    "CO", "CN", "[H][H]", "C#N"),
          "beta-D-glucopyranose and open-chain D-glucose, with methanol, "
          "methylamine, H2 and HCN"),
    Shelf("gold", ("[Au]", "[N+](=O)([O-])[O-]", "[H+]", "[Cl-]"),
          "the aqua regia ingredients; reached only by the high-arity pass"),
    Shelf("acid_base", ("CC(=O)O", "CN", "N", "[OH-]", "[H+]",
                        "Oc1ccccc1", "OC([O-])=O"),
          "acid, amines, hydroxide, proton, phenol and bicarbonate"),
    Shelf("strong_acid_base", ("Cl", "OS(=O)(=O)O", "O[N+](=O)[O-]",
                               "OCl(=O)(=O)=O", "[OH-]", "O", "[Na]O",
                               "O[Ca]O", "O=C=O"),
          "four strong acids, hydroxide, water, two metal hydroxides and CO2"),
    Shelf("unsaturated", ("C=C", "C#C", "C=CC", "[H][H]", "BrBr", "O",
                          "c1ccccc1"),
          "ethene, ethyne and propene with H2, Br2, water and benzene"),
    Shelf("steam", ("O", "CO", "CCO", "CC", "Cc1ccccc1", "[Fe]", "[Zn]",
                    "[Mg]", "[C-]#[C-]", "[Ca+2]"),
          "water with the oxygenates, alkane, arene, metals and carbide "
          "that reform it or reduce it above 100 C"),
    Shelf("redox", ("[Cu+2]", "[Fe]", "[Zn]", "[H+]", "O", "O=O"),
          "two metals and a cation to be displaced, water and O2; the "
          "proton is a spectator"),
)


def shelf(name: str) -> Shelf:
    """One registered shelf, by name."""
    for item in SHELVES:
        if item.name == name:
            return item
    raise KeyError(f"No shelf named {name!r}. "
                   f"Known: {', '.join(s.name for s in SHELVES)}")


# ==========================================================================
# Reaction families beyond the organic set
# ==========================================================================
#
# The templates above are the general-purpose organic set: `_STANDARD`, what
# `default_engine()` loads, and what `explore` sweeps with by default. The
# families below are specific -- one industrial process, one metabolic cycle,
# one catalytic cycle each -- and were defined inside the test file that
# exercised them, which meant a caller could not reach them without importing
# from `tests/`. `basic_chemistry` is the exception to "specific": it is a
# general set, kept a family because it is introductory rather than because it
# is narrow.
#
# They are grouped rather than folded into `_STANDARD` on purpose. A library
# holding the Krebs cycle and the contact process at once makes every
# `explore` run sweep sulfur trioxide templates over organic substrates, and
# `default_engine()` should stay the general-purpose engine it is. Ask for a
# family by name:
#
#     ChemTransEngine(library.group("krebs_cycle"))
#     ChemTransEngine(library.standard_templates() + library.group("enzyme_reactions"))
#
# Caveats carry over unchanged: these balance and sanitize, and say nothing
# about conditions, rates or whether the step runs. Several carry
# `conditions`, which no code reads -- see the tests of each family for what
# that does and does not buy.

# --- haber_process: The Haber-Bosch synthesis and its reverse.
#     Lifted from tests/test_haber_process.py.

HABER = ReactionTemplate(
    name="haber_bosch",
    reaction_smarts="[N:1]#[N:2].[H:3][H:4].[H:5][H:6].[H:7][H:8]"
                    ">>[N:1]([H:3])([H:4])[H:5].[N:2]([H:6])([H:7])[H:8]",
    reaction_class="synthesis",
    evidence="literature",
    confidence=0.6,
    notes="Equilibrium. Iron catalyst, ~400-500 C, ~200 atm, ~15% single-pass "
          "conversion with recycle. None of that is represented.",
)

AMMONIA_DECOMPOSITION = ReactionTemplate(
    name="ammonia_decomposition",
    # The reverse direction. Ammonia's hydrogens are implicit, so they cannot
    # be mapped across; the H2 molecules are created unmapped instead.
    reaction_smarts="[NH3:1].[NH3:2]>>[N:1]#[N:2].[H][H].[H][H].[H][H]",
    reaction_class="decomposition",
    evidence="literature",
    confidence=0.6,
    notes="Same equilibrium read right to left.",
)

HABER_REVERSIBLE = ReactionTemplate(
    name="haber_reversible",
    reaction_smarts=HABER.reaction_smarts,
    reversible=True,
    reverse_smarts=AMMONIA_DECOMPOSITION.reaction_smarts,  # arity 2
    evidence="literature",
    confidence=0.6,
)


# --- contact_process: Sulfuric acid, start to finish.
#     Lifted from tests/test_contact_process.py.

BURN_SULFUR = ReactionTemplate(
    name="sulfur_combustion",
    reaction_smarts="[S:1].[O:2]=[O:3]>>[O:2]=[S:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    # Disconnection: SO2 back to sulfur, the contact process's first step
    # read backwards.
    disconnection_smarts="[O:2]=[S:1]=[O:3]>>[S:1].[O:2]=[O:3]",
    notes="S(0) to S(IV). Elemental sulfur is modelled as a single atom; the "
          "S8 ring it really burns as is not.",
)

SO2_OXIDATION = ReactionTemplate(
    name="so2_catalytic_oxidation",
    reaction_smarts="[O:1]=[S:2]=[O:3].[O:4]=[S:5]=[O:6].[O:7]=[O:8]"
                    ">>[O:1]=[S:2](=[O:3])=[O:7].[O:4]=[S:5](=[O:6])=[O:8]",
    reaction_class="oxidation",
    reversible=True,
    # The same equilibrium read right to left, arity 2: two SO3 have to
    # come back for the oxygen to leave as O2.
    reverse_smarts="[O:1]=[S:2](=[O:3])=[O:7].[O:4]=[S:5](=[O:6])=[O:8]"
                   ">>[O:1]=[S:2]=[O:3].[O:4]=[S:5]=[O:6].[O:7]=[O:8]",
    evidence="literature",
    confidence=0.6,
    notes="The equilibrium step. V2O5 at ~450 C, exothermic, so the same "
          "rate-against-yield compromise as ammonia synthesis.",
)

OLEUM_FORMATION = ReactionTemplate(
    name="oleum_formation",
    # SO3 absorbed into concentrated H2SO4. One S=O becomes S-OH as the
    # attacking hydroxyl gives up its hydrogen and becomes the bridge.
    reaction_smarts="[O:1]=[S:2](=[O:3])=[O:4].[OH:5][S:6](=[O:7])(=[O:8])[OH:9]"
                    ">>[O:1]=[S:2](=[O:3])([O:4])[O:5][S:6](=[O:7])(=[O:8])[OH:9]",
    reaction_class="absorption",
    evidence="literature",
    confidence=0.6,
    # Disconnection: oleum back to SO3 and sulfuric acid. `oleum_dilution`
    # is the forward template for taking it apart with water, which is a
    # different reaction from this one run backwards.
    disconnection_smarts="[O:1]=[S:2](=[O:3])([O:4])[O:5][S:6](=[O:7])(=[O:8])[OH:9]"
                          ">>[O:1]=[S:2](=[O:3])=[O:4].[OH:5][S:6](=[O:7])(=[O:8])[OH:9]",
    notes="This step exists to avoid direct hydration, for reasons the "
          "template cannot express.",
)

OLEUM_DILUTION = ReactionTemplate(
    name="oleum_dilution",
    reaction_smarts="[O:1]=[S:2](=[O:3])([OH:4])[O:5][S:6](=[O:7])(=[O:8])[OH:9]"
                    ".[OH2:10]>>[O:1]=[S:2](=[O:3])([OH:4])[O:5]"
                    ".[O:10][S:6](=[O:7])(=[O:8])[OH:9]",
    reaction_class="hydrolysis",
    evidence="literature",
    confidence=0.6,
)

DIRECT_HYDRATION = ReactionTemplate(
    name="so3_direct_hydration",
    reaction_smarts="[O:1]=[S:2](=[O:3])=[O:4].[OH2:5]>>[O:1]=[S:2](=[O:3])([O:4])[O:5]",
    reaction_class="hydration",
    evidence="literature",
    confidence=0.6,
    # Disconnection only: sulfuric acid back to SO3 and water. The hydration
    # is violent and is not an equilibrium anything here could run backwards
    # -- the contact process absorbs SO3 in acid, not water, which is
    # `oleum_formation`.
    disconnection_smarts="[O:1]=[S:2](=[O:3])([O:4])[O:5]"
                          ">>[O:1]=[S:2](=[O:3])=[O:4].[OH2:5]",
    notes="Correct on paper and avoided in practice: violently exothermic, "
          "and the acid mist it forms is not absorbable.",
)


# --- fischer_tropsch: Syngas to hydrocarbons, and the water-gas shift.
#     Lifted from tests/test_fischer_tropsch.py.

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
    reversible=True,
    # `REVERSE_WATER_GAS_SHIFT`'s reaction, inlined because that template
    # is defined below in the syngas section and Python reads top to
    # bottom. Arity 2: the CO2 and the hydrogen both have to come back.
    reverse_smarts="[O:1]=[C:2]=[O:3].[H][H]>>[C-:2]#[O+:1].[OH2:3]",
    evidence="literature",
    confidence=0.5,
    notes="Competes with chain growth on iron catalysts and sets the H2:CO "
          "ratio; not a side note in practice.",
)


# --- birkeland_eyde: Nitrogen fixation by electric arc, with the Zeldovich steps.
#     Lifted from tests/test_birkeland_eyde.py.

# [NH0:] is load-bearing throughout: without it RDKit adds implicit hydrogen
# to every radical nitrogen and the products are quietly the wrong molecules.
ARC = ReactionTemplate(
    name="birkeland_eyde_arc",
    reaction_smarts="[N:1]#[N:2].[O:3]=[O:4]>>[NH0:1]=[O:3].[NH0:2]=[O:4]",
    reaction_class="oxidation",
    reversible=True,
    # 2 NO -> N2 + O2, the direction the equilibrium takes the moment the
    # gas cools; that is what the quench fights, and the quench is not
    # here. Arity 2, every atom carried.
    reverse_smarts="[NH0:1]=[O:3].[NH0:2]=[O:4]>>[N:1]#[N:2].[O:3]=[O:4]",
    evidence="literature",
    confidence=0.8,
    conditions={"temperature_C": "3000", "quench": "required",
                "energy_MJ_per_mol_N": "~2-3", "feedstock": "air"},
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


# --- enzyme_reactions: Enzyme-catalysed steps, the enzyme itself unrepresented.
#     Lifted from tests/test_enzyme_reactions.py.

# --- templates ------------------------------------------------------------
# Hydration of the C=C. Written without stereochemistry, which is how a
# curator would naively write it -- the consequences are tested below.
FUMARASE = ReactionTemplate(
    name="fumarase",
    # The substrate is fumarate: a CH=CH with a free carboxyl or carboxylate
    # on each carbon. `[CH1]` rules out a substituted carbon (aconitate) and
    # the recursive clause an alkene with one carboxyl (acrylic acid), a
    # plain one (ethene, propene) and an ester. Both E and Z still match.
    reaction_smarts="[CH1;$(C-C(=O)[OX2H1,OX1-]):1]=[CH1;$(C-C(=O)[OX2H1,OX1-]):2]"
                    ".[OH2:3]>>[C:1]([O:3])[C:2]",
    reversible=True,
    # Near-equilibrium enzyme: the dehydration runs in the cycle's other
    # direction, and this rule is how a route gets there. The alcohol is the
    # malate one: a CH(OH) and a CH2 that each carry a carboxyl, so ethanol
    # does not dehydrate and malate's own carboxyl oxygens are not read as
    # hydroxyls. Every atom is carried; the E/Z the enzyme actually picks is
    # not expressible.
    reverse_smarts="[CH1;$(C-C(=O)[OX2H1,OX1-]):1]([OX2H1:3])"
                   "-[CH2;$(C-C(=O)[OX2H1,OX1-]):2]>>[C:1]=[C:2].[OH2:3]",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "4.2.1.2", "enzyme": "fumarase", "medium": "aqueous"},
    notes="Fumarate + water -> malate. Stereochemistry is not claimed, so "
          "maleate matches too, which the enzyme refuses; the E/Z-specific "
          "forms are in tests/test_enzyme_reactions.py. Citraconate and "
          "mesaconate do not match (a substituted carbon).",
)

PROTEASE = ReactionTemplate(
    name="protease",
    reaction_smarts="[C:1](=[O:2])[NH:3][C:4].[OH2:5]>>[C:1](=[O:2])[O:5].[NH2:3][C:4]",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "3.4", "enzyme": "a protease"},
)

# Decarboxylation takes a proton; without it the hydrogen count does not
# balance, which `atom_inventory` catches below. CO2's atoms need explicit
# +0 or they inherit the carboxylate's charge.
DECARBOXYLASE = ReactionTemplate(
    name="pyruvate_decarboxylase",
    reaction_smarts="[CH3:1][C:2](=[O:3])[C:4](=[O:5])[O-:6].[H+:7]"
                    ">>[CH3:1][CH:2]=[O:3].[O+0:5]=[C+0:4]=[O+0:6]",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "4.1.1.1", "cofactor": "thiamine pyrophosphate"},
)


# --- metal_catalysis: The three steps of a cross-coupling cycle.
#     Lifted from tests/test_metal_catalysis.py.

OXIDATIVE_ADDITION = ReactionTemplate(
    name="oxidative_addition",
    reaction_smarts="[Pd:1].[Br:2][c:3]>>[Br:2][Pd:1][c:3]",
    reaction_class="oxidative_addition",
    evidence="literature", confidence=0.7,
    conditions={"oxidation_state_before": "0", "oxidation_state_after": "II",
                "ligands": "PPh3 (not represented)"},
    # Disconnection: the aryl palladium back to the aryl bromide.
    # `reductive_elimination` is a separate forward template and is not this
    # reversed: it couples two aryls off the metal.
    disconnection_smarts="[Br:2][Pd:1][c:3]>>[Pd:1].[Br:2][c:3]",
)

TRANSMETALATION = ReactionTemplate(
    name="transmetalation",
    reaction_smarts="[Br:1][Pd:2][c:3].[OH:4][B:5]([OH:6])[c:7]"
                    ">>[c:3][Pd:2][c:7].[OH:4][B:5]([OH:6])[Br:1]",
    reaction_class="transmetalation",
    evidence="literature", confidence=0.7,
    conditions={"base": "required, not represented"})

REDUCTIVE_ELIMINATION = ReactionTemplate(
    name="reductive_elimination",
    reaction_smarts="[c:1][Pd:2][c:3]>>[c:1][c:3].[Pd:2]",
    reaction_class="reductive_elimination",
    evidence="literature", confidence=0.7,
    conditions={"oxidation_state_before": "II", "oxidation_state_after": "0"})


# --- metal_chelation: Metal coordination and a bidentate chelate.
#     Lifted from tests/test_metal_chelation.py.

COMPLEXATION = ReactionTemplate(
    name="ammine_complexation",
    reaction_smarts="[NH3:1].[Cu+2:2]>>[NH3:1]->[Cu+2:2]",
    reaction_class="complexation",
    evidence="literature", confidence=0.6,
    conditions={"medium": "aqueous", "log_K": "4.1"},
    # Reverse: an ammine complex gives its ammonia up to dilution or to
    # acid, which is what a stepwise stability constant describes. How far
    # it dissociates is not represented, and only the first ammonia is.
    reversible=True,
    reverse_smarts="[NH3:1]->[Cu+2:2]>>[NH3:1].[Cu+2:2]",
)

CHELATION = ReactionTemplate(
    name="ethylenediamine_chelation",
    # The ring closure is what makes this a chelate rather than two separate
    # coordinate bonds. Reusing map number 5 twice instead would duplicate
    # the metal; see the mass-balance test below.
    reaction_smarts="[NH2:1][CH2:2][CH2:3][NH2:4].[Ni+2:5]"
                    ">>[N:1]1[CH2:2][CH2:3][N:4]->[Ni+2:5]<-1",
    reaction_class="complexation",
    evidence="literature", confidence=0.6,
    conditions={"denticity": "2", "log_K1": "7.5"})


# --- krebs_cycle: Five steps of the citric acid cycle.
#     Lifted from tests/test_krebs_cycle.py.

CITRATE_SYNTHASE = ReactionTemplate(
    name="citrate_synthase",
    reaction_smarts="[CH3:1][C:2](=[O:3])[SH:4]"
                    ".[O:5]=[C:6]([C:7](=[O:8])[OH:9])[CH2:10][C:11](=[O:12])[OH:13]"
                    ".[OH2:14]"
                    ">>[OH:5][C:6]([C:7](=[O:8])[OH:9])([CH2:10][C:11](=[O:12])[OH:13])"
                    "[CH2:1][C:2](=[O:14])[OH:3].[SH2:4]",
    evidence="literature", confidence=0.7,
    conditions={"ec_number": "2.3.3.1", "enzyme": "citrate synthase"})

ACONITASE_DEHYDRATION = ReactionTemplate(
    name="aconitase_dehydration",
    reaction_smarts="[OH:1][C:2]([CH2:3][C:4](=[O:5])[OH:6])"
                    "([CH2:7][C:8](=[O:9])[OH:10])[C:11](=[O:12])[OH:13]"
                    ">>[C:2]([CH2:3][C:4](=[O:5])[OH:6])"
                    "(=[CH:7][C:8](=[O:9])[OH:10])[C:11](=[O:12])[OH:13].[OH2:1]",
    reversible=True,
    # Hydration of the cis-aconitate back to citrate, arity 2 because the
    # water returns. Near-equilibrium enzyme; the isocitrate arm this
    # does not reach is the Ogston problem, not a missing rule.
    reverse_smarts="[C:2]([CH2:3][C:4](=[O:5])[OH:6])"
                   "(=[CH:7][C:8](=[O:9])[OH:10])[C:11](=[O:12])[OH:13].[OH2:1]"
                   ">>[OH:1][C:2]([CH2:3][C:4](=[O:5])[OH:6])"
                   "([CH2:7][C:8](=[O:9])[OH:10])[C:11](=[O:12])[OH:13]",
    evidence="literature", confidence=0.6,
    conditions={"ec_number": "4.2.1.3", "enzyme": "aconitase"})

ISOCITRATE_DH = ReactionTemplate(
    name="isocitrate_dehydrogenase",
    reaction_smarts="[OH:1][CH:2]([C:3](=[O:4])[OH:5])[CH:6]([C:7](=[O:8])[OH:9])"
                    "[CH2:10][C:11](=[O:12])[OH:13]"
                    ">>[O:1]=[CH0:2]([C:3](=[O:4])[OH:5])[CH2:6][CH2:10]"
                    "[C:11](=[O:12])[OH:13].[O:8]=[CH0:7]=[O:9].[H][H]",
    evidence="literature", confidence=0.7,
    conditions={"ec_number": "1.1.1.42", "cofactor": "NAD+"})

SUCCINATE_DH = ReactionTemplate(
    name="succinate_dehydrogenase",
    reaction_smarts="[OH:1][C:2](=[O:3])[CH2:4][CH2:5][C:6](=[O:7])[OH:8]"
                    ">>[OH:1][C:2](=[O:3])[CH:4]=[CH:5][C:6](=[O:7])[OH:8].[H][H]",
    evidence="literature", confidence=0.7,
    conditions={"ec_number": "1.3.5.1", "cofactor": "FAD"})

MALATE_DH = ReactionTemplate(
    name="malate_dehydrogenase",
    reaction_smarts="[OH:1][CH:2]([C:3](=[O:4])[OH:5])[CH2:6]"
                    ">>[O:1]=[CH0:2]([C:3](=[O:4])[OH:5])[CH2:6].[H][H]",
    evidence="literature", confidence=0.7,
    conditions={"ec_number": "1.1.1.37", "cofactor": "NAD+"})


# --- nitrogenase: Biological nitrogen fixation, and the ATP hydrolysis that pays for it.
#     Lifted from tests/test_nitrogenase.py.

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

ATP_HYDROLYSIS = ReactionTemplate(
    name="atp_hydrolysis",
    reaction_smarts="[O:1][P:2](=[O:3])([O:4])[O:5][P:6](=[O:7])([O:8])[OX2H1:9]"
                    ".[OH2:10]"
                    ">>[O:1][P:2](=[O:3])([O:4])[O:10]"
                    ".[O:5][P:6](=[O:7])([O:8])[O:9]",
    evidence="literature",
    confidence=0.6,
)


# --- electrolysis: Water electrolysis, overall.
#     Lifted from tests/test_electrolysis.py.

WATER_ELECTROLYSIS = ReactionTemplate(
    name="water_electrolysis",
    # The hydrogens are created unmapped: water's are implicit and cannot be
    # carried across. Only the two oxygens are tracked.
    reaction_smarts="[OH2:1].[OH2:2]>>[O+0:1]=[O+0:2].[H][H].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.5,
    notes="Net cell reaction. Requires at least 1.23 V plus overpotential; "
          "no potential, electrode or electrolyte is represented.",
)

DEUTERIUM_OXIDE_ELECTROLYSIS = ReactionTemplate(
    name="deuterium_oxide_electrolysis",
    reaction_smarts="[2H:1][OH2:2][2H:3].[2H:4][OH2:5][2H:6]"
                    ">>[O+0:2]=[O+0:5].[2H:1][2H:3].[2H:4][2H:6]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.5,
    notes="2 D2O -> 2 D2 + O2. Deuterium is not a separate element, and "
          "water_electrolysis cannot carry it: D2O's deuteriums are explicit "
          "graph atoms rather than implicit hydrogens. Requires at least the "
          "cell voltage plus overpotential; no potential, electrode or "
          "electrolyte is represented.",
)

TRITIUM_OXIDE_ELECTROLYSIS = ReactionTemplate(
    name="tritium_oxide_electrolysis",
    reaction_smarts="[3H:1][OH2:2][3H:3].[3H:4][OH2:5][3H:6]"
                    ">>[O+0:2]=[O+0:5].[3H:1][3H:3].[3H:4][3H:6]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.5,
    conditions={"hazard": "tritium is radioactive"},
    notes="2 T2O -> 2 T2 + O2. The tritiums are explicit graph atoms, so "
          "water_electrolysis refuses T2O; this template maps them. Tritium's "
          "beta decay is nuclear and cannot be written, and no radiation is "
          "represented here. Requires at least the cell voltage plus "
          "overpotential; no potential, electrode or electrolyte is "
          "represented.",
)


# --- gold_chloride: Gold(III) chloride complexation.
#     Lifted from tests/test_gold_chloride.py.

GOLD_CHLORIDE_COMPLEXATION = ReactionTemplate(
    name="gold_chloride_complexation",
    reaction_smarts="[Au:1].[Cl:2].[Cl:3].[Cl:4].[Cl:5]"
                    ">>[Cl:2][Au-:1]([Cl:3])([Cl:4])[Cl:5]",
    reaction_class="coordination",
    evidence="literature",
    confidence=0.3,
    # Disconnection: tetrachloroaurate back to the metal and chlorine. The
    # oxidant aqua regia supplies is `aqua_regia_dissolution`, not this, and
    # the complex is stable enough that no reverse is claimed.
    disconnection_smarts="[Cl:2][Au-:1]([Cl:3])([Cl:4])[Cl:5]"
                          ">>[Au+0;X0:1].[Cl;H0;+0:2].[Cl;H0;+0:3].[Cl;H0;+0:4].[Cl;H0;+0:5]",
    notes="Connectivity of the aurate only. The Au(0) -> Au(III) oxidation "
          "that makes dissolution happen is absent, as is the oxidant.",
)


# --- ozone: Ozone, in the air and across a double bond.
#     Lifted from tests/test_ozone.py.

# Ozone is charge-separated in SMILES: O=[O+][O-]. Every template below
# either writes that form or neutralizes it explicitly with [O+0:], because
# carrying the + into a product that no longer deserves it is a valence
# error or a charge-check failure -- see the decoy at the end of this file.
#
# Atomic oxygen is [O] and needs [OH0+0:] on the product side for the same
# reason [NH0:] is load-bearing in birkeland_eyde: RDKit fills an open
# valence with implicit hydrogen, and O becomes water without a word.

OZONE_FORMATION = ReactionTemplate(
    name="ozone_formation",
    # Dioxygen is two neutral oxygens with one neighbour each: `[O:1]=[O:2]`
    # alone also matched ozone's terminal and central oxygens, so O3 + O
    # gave a balanced O4 nothing flags. The atom has no neighbour, no
    # hydrogen and no charge: a bare `[O:3]` took the oxygen of water and
    # dropped its two hydrogens.
    reaction_smarts="[OX1+0:1]=[OX1+0:2].[OX0H0+0:3]>>[O:1]=[O+:2][O-:3]",
    reaction_class="addition",
    evidence="literature",
    confidence=0.7,
    conditions={"third_body": "required", "source": "UV photolysis of O2, "
                                                    "or an electric discharge"},
    # Disconnection: ozone back to oxygen and an oxygen atom.
    # `ozone_photolysis` is the forward template for ozone coming apart and
    # is not this reversed.
    disconnection_smarts="[O:1]=[O+:2][O-:3]"
                          ">>[OX1+0:1]=[OX1+0:2].[OX0H0+0:3]",
    notes="O + O2 -> O3. The third body M that carries off the excess energy "
          "is not represented, and without it the adduct redissociates; nor "
          "is the O2 photolysis that supplies the oxygen atom.",
)

OZONE_PHOTOLYSIS = ReactionTemplate(
    name="ozone_photolysis",
    reaction_smarts="[O:1]=[O+:2][O-:3]>>[O+0:1]=[O+0:2].[OH0+0:3]",
    reaction_class="dissociation",
    evidence="literature",
    confidence=0.7,
    conditions={"wavelength_nm": "<320", "phase": "gas"},
    notes="O3 -> O2 + O. The photon is not a reactant here, so nothing "
          "distinguishes this from a thermal step; the O(1D) excited state "
          "the short wavelengths actually give is not expressible either.",
)

OZONE_RECOMBINATION = ReactionTemplate(
    name="ozone_recombination",
    # `[OX0H0+0:4]`, not `[O:4]`, which took the oxygen of water.
    reaction_smarts="[O:1]=[O+:2][O-:3].[OX0H0+0:4]"
                    ">>[O+0:1]=[O+0:2].[O+0:3]=[O+0:4]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    notes="O3 + O -> 2 O2, the step that closes the Chapman cycle. Which of "
          "the four oxygens ends up in which product molecule is a mapping "
          "choice, not a fact about the reaction.",
)

# The catalytic depletion pair. NO is written as in birkeland_eyde, and the
# two steps together consume O3 and O and return the NO unchanged, which is
# what makes it catalytic -- the engine has no concept of a cycle and cannot
# see that; chemtrans.catalysis is where turnover is counted.
NO_OZONE_DEPLETION = ReactionTemplate(
    name="no_ozone_depletion",
    reaction_smarts="[NH0:1]=[O:2].[O:3]=[O+:4][O-:5]"
                    ">>[O:2]=[N+H0:1][O-:5].[O+0:3]=[O+0:4]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    notes="NO + O3 -> NO2 + O2. Also the chemiluminescent step NOx analysers "
          "measure; the emission is outside what a graph edit says.",
)

NO2_PHOTOLYSIS_BY_OXYGEN = ReactionTemplate(
    name="no2_reduction_by_oxygen_atom",
    # NO2 is the two-coordinate nitrogen (`X2`): nitric acid, nitrate and a
    # nitro compound have three neighbours. The oxygen atom has no neighbour
    # and no hydrogen (`X0H0`), which water, hydroxide and a metal hydroxide
    # all fail.
    reaction_smarts="[O:1]=[N+X2:2][O-:3].[OX0H0+0:4]"
                    ">>[NH0+0:2]=[O+0:1].[O+0:3]=[O+0:4]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.7,
    notes="NO2 + O -> NO + O2, which returns the catalyst. Nothing here "
          "represents that this step competes with NO2 photolysis.",
)

# Ozonolysis, in two steps. The 1,2,3-trioxolane (molozonide) that forms
# first, its retro-[3+2] to a carbonyl oxide, and the recombination to the
# 1,2,4-trioxolane are collapsed into one template: the intermediates are
# real, and the shortcut is why this says nothing about the Criegee
# mechanism.
OZONIDE_FORMATION = ReactionTemplate(
    name="ozonide_formation",
    reaction_smarts="[C:1]=[C:2].[O:3]=[O+:4][O-:5]"
                    ">>[C:1]1[O:3][O+0:4][C:2][O+0:5]1",
    reaction_class="cycloaddition",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "-78", "solvent": "CH2Cl2 or MeOH"},
    # Disconnection: the ozonide back to the alkene. The carbonyl oxide the
    # mechanism goes through is skipped either way, and
    # `ozonide_reductive_cleavage` is what an ozonide is actually for.
    disconnection_smarts="[C:1]1[O:3][O:4][C:2][O:5]1"
                          ">>[C:1]=[C:2].[O:3]=[O+:4][O-:5]",
    notes="Gives the 1,2,4-trioxolane. Ozonides are explosive and are never "
          "isolated; aromatic rings are untouched because the SMARTS is "
          "aliphatic, which is right for benzene and wrong for the reason "
          "that it is right -- ring strain and aromaticity are not modelled.",
)

OZONIDE_REDUCTIVE_CLEAVAGE = ReactionTemplate(
    name="ozonide_reductive_cleavage",
    # Dimethyl sulfide is written out because the third oxygen has to go
    # somewhere: without a reductant it would simply vanish, which the atom
    # check reports as a warning rather than an error.
    reaction_smarts="[C:1]1[O:2][O:3][C:4][O:5]1.[CH3:6][S:7][CH3:8]"
                    ">>[C:1]=[O:2].[C:4]=[O:5].[CH3:6][S:7](=[O:3])[CH3:8]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.6,
    conditions={"reductant": "Me2S or Zn/AcOH", "workup": "reductive"},
    notes="Reductive workup, so the products are the two carbonyls. An "
          "oxidative workup (H2O2) would give carboxylic acids instead and "
          "needs its own template; which oxygen of the ring reaches the "
          "sulfoxide is a mapping choice.",
)


# --- maillard: The first two steps of non-enzymatic browning.
#     Written for tests/test_maillard.py.

MAILLARD_SCHIFF_BASE = ReactionTemplate(
    name="maillard_schiff_base",
    # An aldose, not any aldehyde: the [CH1:3][OH:4] neighbour is what makes
    # the sugar reducing, so acetaldehyde does not fire. It is mapped into
    # the product unchanged -- mapping it in the reactants and leaving it out
    # of the products truncates the sugar to [CH]=NC instead, which no
    # validator rejects (tests/test_maillard.py pins that).
    reaction_smarts="[CH1:1](=[O:2])[CH1:3][OH:4].[NH2:5][C:6]"
                    ">>[CH1:1](=[N:5][C:6])[CH1:3][OH:4].[OH2:2]",
    reaction_class="condensation",
    reversible=True,
    # Hydrolysis, same choice as `imine_formation`: the water is not
    # carried back and the carbonyl oxygen is created.
    reverse_smarts="[CH1:1](=[N:5][C:6])[CH1:3][OH:4]"
                   ">>[CH1:1](=[O])[CH1:3][OH:4].[NH2:5][C:6]",
    evidence="literature",
    confidence=0.5,
    conditions={"temperature_C": "140-165"},
    notes="Condensation and dehydration in one edit; the glycosylamine "
          "between them is skipped. The amine is any primary amine, which is "
          "what a lysine side chain looks like to this template.",
)

AMADORI_REARRANGEMENT = ReactionTemplate(
    name="amadori_rearrangement",
    # C1 takes a hydrogen and the nitrogen keeps one, C2 loses its hydrogen
    # to the new carbonyl: aldosylamine -> 1-amino-1-deoxy-2-ketose.
    # [CH0:4] and not [C:4]: a sugar written with its configuration, as
    # `[C@H](O)`, carries that hydrogen explicitly, and keeping it while
    # adding the C=O gives carbon five bonds. The template then matched and
    # the product would not sanitize, so `predict` returned nothing for
    # every real sugar.
    reaction_smarts="[CH1:1](=[N:2][C:3])[CH1:4][OH:5]"
                    ">>[CH2:1]([NH1:2][C:3])[CH0:4]=[O:5]",
    reaction_class="rearrangement",
    evidence="literature",
    confidence=0.5,
    notes="The enol between the two tautomers is skipped, as is the acid "
          "catalysis. The Amadori product is where this family stops: the "
          "dicarbonyls, melanoidins, colour and aroma that follow are not "
          "single graph edits and nothing here represents them.",
)


# --- metallurgy: Ore to metal, by fire, by solution and by carbonyl.
#     Written for tests/test_metallurgy.py.

# Solids are written as one covalent formula unit (O=[Fe]O[Fe]=O for Fe2O3):
# a lattice has no SMILES, and the unit is only there to carry the atoms.
# Metals and carbon are single atoms, as sulfur is in contact_process.
#
# [H0:] on a released metal is load-bearing, as [NH0:] is in birkeland_eyde.
# RDKit gives lead and aluminium implicit hydrogens and leaves iron, zinc
# and copper alone, so omitting it fails for some metals only -- see the
# lead_smelting_implicit_hydrogen decoy.
#
# Carbon is [C;X0;H0:]: a bare C in SMARTS also matches methane.

SULFIDE_ROASTING = ReactionTemplate(
    name="sulfide_roasting",
    reaction_smarts="[Zn,Pb;+0:1]=[S:2].[Zn,Pb;+0:3]=[S:4]"
                    ".[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10]"
                    ">>[*:1]=[O:5].[*:3]=[O:6]"
                    ".[O:7]=[S:2]=[O:8].[O:9]=[S:4]=[O:10]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "~900", "atmosphere": "excess air"},
    notes="2 MS + 3 O2 -> 2 MO + 2 SO2 for sphalerite and galena. Sulfate "
          "formation, which competes at lower temperature, is not represented.",
)

LIMESTONE_CALCINATION = ReactionTemplate(
    name="limestone_calcination",
    reaction_smarts="[Ca+2:1].[O-:2][C:3](=[O:4])[O-:5]"
                    ">>[Ca+0:1]=[O+0:2].[O:4]=[C:3]=[O+0:5]",
    reaction_class="decomposition",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "~900"},
    notes="CaCO3 -> CaO + CO2, the lime a blast furnace makes its slag from. "
          "The salt is given as two ions, so nothing says they were one solid.",
)

SLAG_FORMATION = ReactionTemplate(
    name="slag_formation",
    reaction_smarts="[Ca+0:1]=[O:2].[O:3]=[Si:4]=[O:5]"
                    ">>[Ca+2:1].[O-:2][Si:4](=[O:3])[O-:5]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.5,
    conditions={"phase": "melt"},
    notes="CaO + SiO2 -> CaSiO3. A real slag is a melt of variable "
          "composition; one metasilicate unit stands in for it.",
)

BOUDOUARD = ReactionTemplate(
    name="boudouard",
    reaction_smarts="[O:1]=[C:2]=[O:3].[C;X0;H0:4]"
                    ">>[C-:2]#[O+:1].[C-:4]#[O+:3]",
    reaction_class="redox",
    reversible=True,
    # CO disproportionation, the soot-depositing cold direction, arity 2.
    # Every atom is carried; the +0 overrides matter or the ions' charges
    # survive into the CO2 and the carbon.
    reverse_smarts="[C-:2]#[O+:1].[C-:4]#[O+:3]"
                   ">>[O+0:1]=[C+0:2]=[O+0:3].[C+0;X0;H0:4]",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": ">700"},
    notes="Equilibrium: CO2 + C -> 2 CO is favoured hot and runs backwards, "
          "depositing soot, when cooled. Only the hot direction is written.",
)

IRON_ORE_REDUCTION = ReactionTemplate(
    name="iron_ore_reduction",
    reaction_smarts="[O:1]=[Fe:2][O:3][Fe:4]=[O:5]"
                    ".[C-:6]#[O+:7].[C-:8]#[O+:9].[C-:10]#[O+:11]"
                    ">>[FeH0:2].[FeH0:4].[O:1]=[C+0:6]=[O+0:7]"
                    ".[O:3]=[C+0:8]=[O+0:9].[O:5]=[C+0:10]=[O+0:11]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.6,
    conditions={"reactor": "blast furnace"},
    notes="Fe2O3 + 3 CO -> 2 Fe + 3 CO2, overall. The steps through Fe3O4 and "
          "FeO are collapsed, and the ~4% carbon of pig iron is absent.",
)

CARBOTHERMIC_REDUCTION = ReactionTemplate(
    name="carbothermic_reduction",
    reaction_smarts="[Zn,Pb;+0:1]=[O:2].[C;X0;H0:3]"
                    ">>[*H0:1].[C-:3]#[O+:2]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "~1000 or above for zinc"},
    notes="MO + C -> M + CO. Zinc leaves as a vapour that reoxidizes unless "
          "condensed quickly; neither the phase nor the condenser is here.",
)

OXIDE_REDUCTION_BY_CO = ReactionTemplate(
    name="oxide_reduction_by_co",
    reaction_smarts="[Zn,Pb;+0:1]=[O:2].[C-:3]#[O+:4]"
                    ">>[*H0:1].[O+0:2]=[C+0:3]=[O+0:4]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.6,
    notes="MO + CO -> M + CO2. Easy for lead; for zinc it needs a high CO:CO2 "
          "ratio, and the template does not distinguish the two.",
)

MATTE_CONVERTING = ReactionTemplate(
    name="matte_converting",
    reaction_smarts="[Cu:1][S:2][Cu:3].[O:4]=[O:5]"
                    ">>[CuH0:1].[CuH0:3].[O:4]=[S:2]=[O:5]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"reactor": "converter", "temperature_C": "~1200"},
    notes="Cu2S + O2 -> 2 Cu + SO2, overall. It runs through Cu2O reacting "
          "with more Cu2S; the iron removed beforehand is not represented.",
)

THERMITE = ReactionTemplate(
    name="thermite",
    reaction_smarts="[O:1]=[Fe:2][O:3][Fe:4]=[O:5].[Al+0;X0:6].[Al+0;X0:7]"
                    ">>[FeH0:2].[FeH0:4].[O:1]=[Al:6][O:3][Al:7]=[O:5]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    notes="Fe2O3 + 2 Al -> Al2O3 + 2 Fe. Violently exothermic, about -850 "
          "kJ/mol, and hot enough to melt the iron: a hazard the template "
          "does not express.",
)

HALL_HEROULT = ReactionTemplate(
    name="hall_heroult",
    reaction_smarts="[O:1]=[Al:2][O:3][Al:4]=[O:5].[O:6]=[Al:7][O:8][Al:9]=[O:10]"
                    ".[C;X0;H0:11].[C;X0;H0:12].[C;X0;H0:13]"
                    ">>[AlH0:2].[AlH0:4].[AlH0:7].[AlH0:9]"
                    ".[O:1]=[C:11]=[O:3].[O:5]=[C:12]=[O:6].[O:8]=[C:13]=[O:10]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.5,
    conditions={"electrolyte": "molten cryolite", "temperature_C": "~960"},
    notes="2 Al2O3 + 3 C -> 4 Al + 3 CO2, the net cell reaction with a "
          "consumed carbon anode. Driven by a current; no potential, "
          "electrode or electrolyte is represented.",
)

KROLL = ReactionTemplate(
    name="kroll_reduction",
    reaction_smarts="[Cl:1][Ti:2]([Cl:3])([Cl:4])[Cl:5].[Mg+0;X0:6].[Mg+0;X0:7]"
                    ">>[TiH0:2].[Cl:1][Mg:6][Cl:3].[Cl:4][Mg:7][Cl:5]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.6,
    conditions={"atmosphere": "argon", "temperature_C": "~800-850"},
    notes="TiCl4 + 2 Mg -> Ti + 2 MgCl2. The product is a sponge that still "
          "needs its MgCl2 distilled out. Which chlorides pair up is a "
          "mapping choice.",
)

COPPER_CEMENTATION = ReactionTemplate(
    name="copper_cementation",
    reaction_smarts="[Cu+2:1].[Fe+0;X0:2]>>[CuH0+0:1].[Fe+2:2]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    conditions={"medium": "aqueous"},
    notes="Cu2+ + Fe -> Cu + Fe2+ on scrap iron. The counter-ion is left out, "
          "and the reverse, which does not run, would balance equally well.",
)

GOLD_ZINC_PRECIPITATION = ReactionTemplate(
    name="gold_zinc_precipitation",
    reaction_smarts="[N:1]#[C:2][Au-:3][C:4]#[N:5].[N:6]#[C:7][Au-:8][C:9]#[N:10]"
                    ".[Zn+0;X0:11]"
                    ">>[AuH0+0:3].[AuH0+0:8]"
                    ".[N:1]#[C:2][Zn-2:11]([C:4]#[N:5])([C:7]#[N:6])[C:9]#[N:10]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "aqueous, alkaline, deaerated"},
    notes="Merrill-Crowe: 2 [Au(CN)2]- + Zn -> 2 Au + [Zn(CN)4]2-. The "
          "cyanide leach that dissolves the gold first is in precious_metals. "
          "Cyanide is acutely toxic, which the template does not express.",
)

MOND_DECOMPOSITION = ReactionTemplate(
    name="mond_decomposition",
    reaction_smarts="[Ni:1](<-[C-:2]#[O+:3])(<-[C-:4]#[O+:5])"
                    "(<-[C-:6]#[O+:7])<-[C-:8]#[O+:9]"
                    ">>[NiH0:1].[C-:2]#[O+:3].[C-:4]#[O+:5]"
                    ".[C-:6]#[O+:7].[C-:8]#[O+:9]",
    reaction_class="decomposition",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "~230"},
    notes="Ni(CO)4 -> Ni + 4 CO, the same equilibrium read right to left.",
)

MOND_CARBONYLATION = ReactionTemplate(
    name="mond_carbonylation",
    reaction_smarts="[Ni+0;X0:1].[C-:2]#[O+:3].[C-:4]#[O+:5]"
                    ".[C-:6]#[O+:7].[C-:8]#[O+:9]"
                    ">>[Ni:1](<-[C-:2]#[O+:3])(<-[C-:4]#[O+:5])"
                    "(<-[C-:6]#[O+:7])<-[C-:8]#[O+:9]",
    reaction_class="complexation",
    reversible=True,
    reverse_smarts=MOND_DECOMPOSITION.reaction_smarts,  # arity 1, all atoms kept
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "~50"},
    notes="Ni + 4 CO -> Ni(CO)4. The purification rests on forming cool and "
          "decomposing hot, and nothing here says which way it runs. Nickel "
          "carbonyl is acutely toxic, which the template does not express.",
)


# --- precious_metals: Gold, silver, platinum and palladium out of ore and scrap.
#     Written for tests/test_precious_metals.py.

# Net ionic, metals as single atoms, as in metallurgy, which already holds
# the gold half of Merrill-Crowe (GOLD_ZINC_PRECIPITATION). Acids are written
# as bare [H+], so a proton can be mapped into the water it ends up in.
#
# [H0] on a released metal is kept throughout for the reason given there, and
# [NH0] on a nitrogen oxide for the reason given in birkeland_eyde -- see the
# silver_parting_implicit_hydrogen decoy.

CYANIDE_LEACH_OXYGEN = ReactionTemplate(
    name="cyanide_leach_oxygen",
    reaction_smarts="[Au,Ag;+0;X0:1].[Au,Ag;+0;X0:2]"
                    ".[C-:3]#[N:4].[C-:5]#[N:6].[C-:7]#[N:8].[C-:9]#[N:10]"
                    ".[O:11]=[O:12].[OH2:13].[OH2:14]"
                    ">>[N:4]#[C+0:3][*-:1][C+0:5]#[N:6]"
                    ".[N:8]#[C+0:7][*-:2][C+0:9]#[N:10]"
                    ".[OH:11][OH:12].[OH-:13].[OH-:14]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "aqueous, alkaline, aerated"},
    notes="2 M + 4 CN- + O2 + 2 H2O -> 2 [M(CN)2]- + H2O2 + 2 OH- (M = Au, "
          "Ag). With cyanide_leach_peroxide it sums to the Elsner equation. "
          "The rate, set by dissolved oxygen, is not represented. Cyanide is "
          "acutely toxic and acid turns it into HCN gas, which the template "
          "does not express.",
)

CYANIDE_LEACH_PEROXIDE = ReactionTemplate(
    name="cyanide_leach_peroxide",
    reaction_smarts="[Au,Ag;+0;X0:1].[Au,Ag;+0;X0:2]"
                    ".[C-:3]#[N:4].[C-:5]#[N:6].[C-:7]#[N:8].[C-:9]#[N:10]"
                    ".[OH:11][OH:12]"
                    ">>[N:4]#[C+0:3][*-:1][C+0:5]#[N:6]"
                    ".[N:8]#[C+0:7][*-:2][C+0:9]#[N:10]"
                    ".[OH-:11].[OH-:12]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.5,
    conditions={"medium": "aqueous, alkaline"},
    notes="2 M + 4 CN- + H2O2 -> 2 [M(CN)2]- + 2 OH- (M = Au, Ag). Peroxide "
          "also destroys cyanide (cyanide_peroxide_detoxification), and "
          "nothing here says which wins. Cyanide is acutely toxic, which the "
          "template does not express.",
)

SILVER_SULFIDE_CYANIDATION = ReactionTemplate(
    name="silver_sulfide_cyanidation",
    reaction_smarts="[Ag:1][S:2][Ag:3]"
                    ".[C-:4]#[N:5].[C-:6]#[N:7].[C-:8]#[N:9].[C-:10]#[N:11]"
                    ">>[N:5]#[C+0:4][Ag-:1][C+0:6]#[N:7]"
                    ".[N:9]#[C+0:8][Ag-:3][C+0:10]#[N:11].[SH0-2:2]",
    reaction_class="complexation",
    reversible=True,
    # The un-pulled equilibrium: sulfide takes the silver back out of the
    # cyanide liquor. Arity 3 -- two dicyanoargentates and the sulfide
    # all have to be in hand, which is why the oxidant is used at all.
    # Every atom is carried; the +0 overrides keep the ions' charges
    # from surviving into the neutral products.
    reverse_smarts="[N:5]#[C+0:4][Ag-:1][C+0:6]#[N:7]"
                   ".[N:9]#[C+0:8][Ag-:3][C+0:10]#[N:11].[SH0-2:2]"
                   ">>[Ag+0:1][SH0+0:2][Ag+0:3].[C-:4]#[N:5].[C-:6]#[N:7]"
                   ".[C-:8]#[N:9].[C-:10]#[N:11]",
    evidence="literature",
    confidence=0.5,
    conditions={"medium": "aqueous, alkaline"},
    notes="Ag2S + 4 CN- -> 2 [Ag(CN)2]- + S2-, for argentite. An equilibrium, "
          "pulled over by oxidizing the sulfide; that step is not included. "
          "Cyanide is acutely toxic, which the template does not express.",
)

SILVER_ZINC_PRECIPITATION = ReactionTemplate(
    name="silver_zinc_precipitation",
    reaction_smarts="[N:1]#[C:2][Ag-:3][C:4]#[N:5].[N:6]#[C:7][Ag-:8][C:9]#[N:10]"
                    ".[Zn+0;X0:11]"
                    ">>[AgH0+0:3].[AgH0+0:8]"
                    ".[N:1]#[C:2][Zn-2:11]([C:4]#[N:5])([C:7]#[N:6])[C:9]#[N:10]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "aqueous, alkaline, deaerated"},
    notes="Merrill-Crowe for silver: 2 [Ag(CN)2]- + Zn -> 2 Ag + "
          "[Zn(CN)4]2-. One gold and one silver complex together match "
          "neither this nor gold_zinc_precipitation.",
)

CYANIDE_PEROXIDE_DETOXIFICATION = ReactionTemplate(
    name="cyanide_peroxide_detoxification",
    reaction_smarts="[C-:1]#[N:2].[OH:3][OH:4]>>[N:2]#[C+0:1][O-:3].[OH2:4]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "aqueous, alkaline"},
    notes="CN- + H2O2 -> OCN- + H2O, tailings treatment. Free cyanide only: "
          "metal-bound cyanide does not match. A match is not evidence that "
          "an effluent is safe.",
)

SILVER_CHLORIDE_THIOSULFATE_LEACH = ReactionTemplate(
    name="silver_chloride_thiosulfate_leach",
    # Each sulfur keeps two S=O and one S-O-; the charge moves from one
    # oxygen to the S-Ag bond, or the metal would bind through S=S.
    reaction_smarts="[Ag:1][Cl:2].[O:3]=[S:4]([O-:5])([O-:6])=[S:7]"
                    ".[O:8]=[S:9]([O-:10])([O-:11])=[S:12]"
                    ">>[O:3]=[S:4]([O-:5])(=[O+0:6])[S:7][Ag-:1]"
                    "[S:12][S:9](=[O:8])([O-:10])=[O+0:11].[ClH0-:2]",
    reaction_class="complexation",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "aqueous"},
    notes="AgCl + 2 S2O3(2-) -> [Ag(S2O3)2]3- + Cl-, the Patera leach and "
          "photographic fixing. Matches only the S=S drawing of thiosulfate; "
          "the S-[S-] drawing of the same ion does not fire.",
)

AQUA_REGIA_DISSOLUTION = ReactionTemplate(
    name="aqua_regia_dissolution",
    reaction_smarts="[Au+0;X0:1].[O:2]=[N+:3]([O-:4])[O-:5]"
                    ".[H+:6].[H+:7].[H+:8].[H+:9]"
                    ".[Cl-:10].[Cl-:11].[Cl-:12].[Cl-:13]"
                    ">>[Cl+0:10][Au-:1]([Cl+0:11])([Cl+0:12])[Cl+0:13]"
                    ".[NH0+0:3]=[O:2]"
                    ".[O+0:4]([H+0:6])[H+0:7].[O+0:5]([H+0:8])[H+0:9]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "concentrated HCl and HNO3"},
    notes="Au + NO3- + 4 H+ + 4 Cl- -> [AuCl4]- + NO + 2 H2O. The balanced "
          "form of gold_chloride_complexation, which omits the oxidant. The "
          "nitrosyl chloride and chlorine that do the work are skipped; both "
          "are toxic and build pressure, which the template does not express.",
)

GOLD_CHLORINATION = ReactionTemplate(
    name="gold_chlorination",
    reaction_smarts="[Au+0;X0:1].[Au+0;X0:2]"
                    ".[Cl:3][Cl:4].[Cl:5][Cl:6].[Cl:7][Cl:8].[Cl-:9].[Cl-:10]"
                    ">>[Cl:3][Au-:1]([Cl:4])([Cl:5])[Cl+0:9]"
                    ".[Cl:6][Au-:2]([Cl:7])([Cl:8])[Cl+0:10]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "aqueous chloride"},
    notes="2 Au + 3 Cl2 + 2 Cl- -> 2 [AuCl4]-. Which chlorine lands on which "
          "gold is a mapping choice.",
)

PLATINUM_CHLORINATION = ReactionTemplate(
    name="platinum_chlorination",
    reaction_smarts="[Pt+0;X0:1].[Cl:2][Cl:3].[Cl:4][Cl:5].[Cl-:6].[Cl-:7]"
                    ">>[Cl:2][Pt-2:1]([Cl:3])([Cl:4])([Cl:5])([Cl+0:6])[Cl+0:7]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "hydrochloric acid"},
    # Disconnection: hexachloroplatinate back to the metal and chlorine, as
    # for the palladium salt above.
    disconnection_smarts="[Cl:2][Pt-2:1]([Cl:3])([Cl:4])([Cl:5])([Cl+0:6])[Cl+0:7]"
                          ">>[Pt+0;X0:1].[Cl:2][Cl:3].[Cl:4][Cl:5].[Cl-:6].[Cl-:7]",
    notes="Pt + 2 Cl2 + 2 Cl- -> [PtCl6]2-. Octahedral geometry is not "
          "represented. Chloroplatinates are potent sensitizers, which the "
          "template does not express.",
)

PALLADIUM_CHLORINATION = ReactionTemplate(
    name="palladium_chlorination",
    reaction_smarts="[Pd+0;X0:1].[Cl:2][Cl:3].[Cl-:4].[Cl-:5]"
                    ">>[Cl:2][Pd-2:1]([Cl:3])([Cl+0:4])[Cl+0:5]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "hydrochloric acid"},
    # Disconnection: tetrachloropalladate back to the metal, chlorine and
    # two chlorides. The chloride source is not distinguished from the
    # oxidant in either direction.
    disconnection_smarts="[Cl:2][Pd-2:1]([Cl:3])([Cl+0:4])[Cl+0:5]"
                          ">>[Pd+0;X0:1].[Cl:2][Cl:3].[Cl-:4].[Cl-:5]",
    notes="Pd + Cl2 + 2 Cl- -> [PdCl4]2-. Further oxidation to [PdCl6]2- "
          "under excess chlorine is not represented.",
)

GOLD_FERROUS_REDUCTION = ReactionTemplate(
    name="gold_ferrous_reduction",
    reaction_smarts="[Cl:1][Au-:2]([Cl:3])([Cl:4])[Cl:5]"
                    ".[Fe+2:6].[Fe+2:7].[Fe+2:8]"
                    ">>[AuH0+0:2].[ClH0-:1].[ClH0-:3].[ClH0-:4].[ClH0-:5]"
                    ".[Fe+3:6].[Fe+3:7].[Fe+3:8]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    conditions={"medium": "aqueous, acidic"},
    notes="[AuCl4]- + 3 Fe2+ -> Au + 4 Cl- + 3 Fe3+. Iron(II) leaves platinum "
          "and palladium in solution; here that is only the gold written into "
          "the SMARTS, not a potential the engine looked up.",
)

PLATINUM_ZINC_CEMENTATION = ReactionTemplate(
    name="platinum_zinc_cementation",
    reaction_smarts="[Cl:1][Pt-2:2]([Cl:3])([Cl:4])([Cl:5])([Cl:6])[Cl:7]"
                    ".[Zn+0;X0:8].[Zn+0;X0:9]"
                    ">>[PtH0+0:2].[ClH0-:1].[ClH0-:3].[ClH0-:4].[ClH0-:5]"
                    ".[ClH0-:6].[ClH0-:7].[Zn+2:8].[Zn+2:9]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "aqueous, acidic"},
    notes="[PtCl6]2- + 2 Zn -> Pt + 6 Cl- + 2 Zn2+. Zinc also takes down "
          "every other noble metal present and is consumed by the acid; "
          "neither is represented.",
)

PALLADIUM_ZINC_CEMENTATION = ReactionTemplate(
    name="palladium_zinc_cementation",
    reaction_smarts="[Cl:1][Pd-2:2]([Cl:3])([Cl:4])[Cl:5].[Zn+0;X0:6]"
                    ">>[PdH0+0:2].[ClH0-:1].[ClH0-:3].[ClH0-:4].[ClH0-:5]"
                    ".[Zn+2:6]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "aqueous, acidic"},
    notes="[PdCl4]2- + Zn -> Pd + 4 Cl- + Zn2+, no more selective than the "
          "platinum version.",
)

PALLADIUM_AMMINE_FORMATION = ReactionTemplate(
    name="palladium_ammine_formation",
    reaction_smarts="[Cl:1][Pd-2:2]([Cl:3])([Cl:4])[Cl:5].[NH3:6].[NH3:7]"
                    ">>[NH3:6]->[Pd+0:2]([Cl:1])([Cl:3])<-[NH3:7]"
                    ".[ClH0-:4].[ClH0-:5]",
    reaction_class="complexation",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "aqueous"},
    notes="[PdCl4]2- + 2 NH3 -> [PdCl2(NH3)2] + 2 Cl-, the yellow salt that "
          "separates palladium from platinum. Collapsed: refining goes "
          "through soluble [Pd(NH3)4]2+ and acidifies. The trans geometry "
          "and the insolubility are not represented.",
)

NITRIC_ACID_PARTING = ReactionTemplate(
    name="nitric_acid_parting",
    reaction_smarts="[Ag+0;X0:1].[O:2]=[N+:3]([O-:4])[O-:5].[H+:6].[H+:7]"
                    ">>[Ag+:1].[O:2]=[NH0+:3][O-:4].[O+0:5]([H+0:6])[H+0:7]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "concentrated nitric acid"},
    notes="Ag + NO3- + 2 H+ -> Ag+ + NO2 + H2O; dilute acid gives NO instead. "
          "Leaves gold behind, but only if silver is roughly three quarters "
          "of the alloy, and an alloy cannot be written here. NO2 is toxic, "
          "which the template does not express.",
)

SILVER_COPPER_CEMENTATION = ReactionTemplate(
    name="silver_copper_cementation",
    reaction_smarts="[Ag+:1].[Ag+:2].[Cu+0;X0:3]"
                    ">>[AgH0+0:1].[AgH0+0:2].[Cu+2:3]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    conditions={"medium": "aqueous"},
    notes="2 Ag+ + Cu -> 2 Ag + Cu2+. The reverse, which does not run, would "
          "balance equally well.",
)

SILVER_CHLORIDE_ZINC_REDUCTION = ReactionTemplate(
    name="silver_chloride_zinc_reduction",
    reaction_smarts="[Ag:1][Cl:2].[Ag:3][Cl:4].[Zn+0;X0:5]"
                    ">>[AgH0:1].[AgH0:3].[ClH0-:2].[ClH0-:4].[Zn+2:5]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "aqueous, acidic"},
    notes="2 AgCl + Zn -> 2 Ag + 2 Cl- + Zn2+. The chloride comes from "
          "silver_chloride_precipitation in basic_chemistry.",
)

MILLER_CHLORINATION = ReactionTemplate(
    name="miller_chlorination",
    reaction_smarts="[Ag+0;X0:1].[Ag+0;X0:2].[Cl:3][Cl:4]"
                    ">>[Ag:1][Cl:3].[Ag:2][Cl:4]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"phase": "melt", "temperature_C": "~1100"},
    notes="2 Ag + Cl2 -> 2 AgCl, blown through molten gold to slag its silver "
          "off. Gold is spared because its chlorides are unstable that hot; "
          "the template merely does not name it. Base metals, which go "
          "first, are absent.",
)


# --- helium: gas-phase ions of the early universe and interstellar gas.
#     Written for tests/test_helium.py.
#
# Every step here has an ion in it: helium has no neutral molecule that could
# be written. Na2He exists above 113 GPa, but its helium bonds to nothing.
# He2+ is real (He+ + He) and absent: RDKit allows neutral helium no bond.
# Ionization of He, recombination with an electron and the beta decay of HT to
# HeH+ are absent too: no electron can be written, and decay changes the element.
# So is where 3He comes from (6Li + n -> 4He + T, then T -> 3He). What 3He does
# in a dilution refrigerator is phase separation: chemtrans/dilution.py.

HELIUM_PROTONATION = ReactionTemplate(
    name="helium_protonation",
    reaction_smarts="[He+0;X0:1].[#1+;X0:2]>>[He+:1][H+0:2]",
    reaction_class="association",
    evidence="literature",
    confidence=0.6,
    conditions={"phase": "gas"},
    # Disconnection: protonated helium back to the gas and a proton. The
    # proton is written bare, which is not a species that exists on its own.
    disconnection_smarts="[He+;H1:1]>>[He+0;H0:1].[H+]",
    notes="He + H+ -> HeH+, radiative association: a photon carries the "
    "energy off and is not represented. Very slow; it matters in the early "
    "universe, where little else could form a bond.",
)

HELIUM_DIHYDROGEN_CATION_EXCHANGE = ReactionTemplate(
    name="helium_dihydrogen_cation_exchange",
    # X1 on both keeps H3+ out. #1 and H0 on the leaving atom, or RDKit
    # hydrogenates it to H2: see the decoy.
    reaction_smarts="[He+0;X0:1].[#1+0;X1:2][#1+;X1:3]"
    ">>[He+:1][H+0:3].[#1;H0;+0:2]",
    reaction_class="proton_transfer",
    evidence="literature",
    confidence=0.5,
    conditions={"phase": "gas"},
    notes="He + H2+ -> HeH+ + H. Endothermic from the ground state, so it "
    "needs vibrationally excited H2+ or collision energy, neither of which "
    "is represented. The reverse of helium_hydride_hydrogen_exchange.",
)

HELIUM_HYDRIDE_HYDROGEN_EXCHANGE = ReactionTemplate(
    name="helium_hydride_hydrogen_exchange",
    # HeH+ carries its hydrogen as a count, so H0 takes it off the helium and
    # the unmapped [H] puts it back, here and in helium_hydride_h3_formation.
    reaction_smarts="[HeH+:1].[#1+0;X0:2]>>[HeH0+0:1].[H][H+:2]",
    reaction_class="proton_transfer",
    evidence="literature",
    confidence=0.7,
    conditions={"phase": "gas"},
    notes="HeH+ + H -> He + H2+, the main loss of HeH+ in the early universe.",
)

HELIUM_HYDRIDE_H3_FORMATION = ReactionTemplate(
    name="helium_hydride_h3_formation",
    reaction_smarts="[HeH+:1].[#1+0;X1:2][#1+0;X1:3]"
    ">>[HeH0+0:1].[H:2][H+:3][H]",
    reaction_class="proton_transfer",
    evidence="literature",
    confidence=0.7,
    conditions={"phase": "gas"},
    notes="HeH+ + H2 -> He + H3+. H3+ is a triangle with one shared electron "
    "pair; RDKit refuses the ring, so it is written as an open chain.",
)

HELIUM_HYDRIDE_WATER_PROTONATION = ReactionTemplate(
    name="helium_hydride_water_protonation",
    reaction_smarts="[HeH+:1].[OH2+0:2]>>[HeH0+0:1].[OH3+:2]",
    reaction_class="proton_transfer",
    evidence="literature",
    confidence=0.7,
    conditions={"phase": "gas"},
    notes="HeH+ + H2O -> He + H3O+. HeH+ protonates whatever it meets, so it "
    "exists only as a gas-phase ion and no solution of it does.",
)

HELIUM_HYDRIDE_AMMONIA_PROTONATION = ReactionTemplate(
    name="helium_hydride_ammonia_protonation",
    reaction_smarts="[HeH+:1].[NH3+0:2]>>[HeH0+0:1].[NH4+:2]",
    reaction_class="proton_transfer",
    evidence="literature",
    confidence=0.7,
    conditions={"phase": "gas"},
    notes="HeH+ + NH3 -> He + NH4+. Any break-up of the hot product is not "
    "represented.",
)

HELIUM_HYDRIDE_CO2_PROTONATION = ReactionTemplate(
    name="helium_hydride_co2_protonation",
    reaction_smarts="[HeH+:1].[O:2]=[C:3]=[O:4]"
    ">>[HeH0+0:1].[O:2]=[C:3]=[OH+:4]",
    reaction_class="proton_transfer",
    evidence="literature",
    confidence=0.6,
    conditions={"phase": "gas"},
    notes="HeH+ + CO2 -> He + HCO2+, protonated on oxygen.",
)

HELIUM_ION_N2_CHARGE_TRANSFER = ReactionTemplate(
    name="helium_ion_n2_charge_transfer",
    # H0 on the ion keeps HeH+ out, here and in the next three.
    reaction_smarts="[He+;H0;X0:1].[N+0:2]#[N+0:3]"
    ">>[He+0:1].[NH0+:2]#[N:3]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"phase": "gas"},
    notes="He+ + N2 -> He + N2+. Competes with "
    "helium_ion_n2_dissociation at a comparable rate; the ratio is not "
    "represented.",
)

HELIUM_ION_N2_DISSOCIATION = ReactionTemplate(
    name="helium_ion_n2_dissociation",
    # H0 on both nitrogens, or RDKit fills them up to NH4+ and NH3.
    reaction_smarts="[He+;H0;X0:1].[N+0:2]#[N+0:3]"
    ">>[He+0:1].[NH0+:2].[NH0:3]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"phase": "gas"},
    notes="He+ + N2 -> He + N+ + N, dissociative charge transfer.",
)

HELIUM_ISOTOPE_CHARGE_TRANSFER = ReactionTemplate(
    name="helium_isotope_charge_transfer",
    # !3He takes [He] as well as [4He]: a bare symbol states no isotope.
    reaction_smarts="[3He+;H0;X0:1].[He+0;!3He;X0:2]>>[He+0:1].[He+:2]",
    reaction_class="redox",
    reversible=True,
    reverse_smarts="[3He+0;X0:1].[He+;!3He;H0;X0:2]>>[He+:1].[He+0:2]",
    evidence="literature",
    confidence=0.6,
    conditions={"phase": "gas"},
    notes="3He+ + 4He -> 3He + 4He+. Close to thermoneutral, so it runs both "
    "ways. The electron moves and the nuclei do not. The other templates of "
    "the family take either isotope and keep its label.",
)

HELIUM_ION_CO_DISSOCIATION = ReactionTemplate(
    name="helium_ion_co_dissociation",
    reaction_smarts="[He+;H0;X0:1].[C-:2]#[O+:3]"
    ">>[He+0:1].[CH0+:2].[OH0+0:3]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    conditions={"phase": "gas"},
    notes="He+ + CO -> He + C+ + O, what destroys CO in clouds shielded from "
    "ultraviolet. Cosmic rays make the He+, which is not represented.",
)


# --- photosynthesis: Water oxidation, photophosphorylation, the Calvin cycle.
#     Written for tests/test_photosynthesis.py.

# Open-chain sugars, free acids, and H2 for NADPH + H+, as in krebs_cycle.
# A stereocentre is written into the product where a step creates one, so the
# RuBP that comes out of the cycle is the RuBP that went in. It is written
# into a reactant only where telling two epimers apart is the point.

PHOTOSYSTEM_II = ReactionTemplate(
    name="photosystem_ii_water_oxidation",
    # Plastoquinone carries the four electrons away as two quinols, so unlike
    # the half-reactions in DECOYS this one can be written in full.
    reaction_smarts="[OH2:1].[OH2:2]"
                    ".[O:3]=[C:4]1[C:5]=[C:6][C:7](=[O:8])[C:9]=[C:10]1"
                    ".[O:11]=[C:12]1[C:13]=[C:14][C:15](=[O:16])[C:17]=[C:18]1"
                    ">>[O:1]=[O:2]"
                    ".[OH:3][c:4]1[c:5][c:6][c:7]([OH:8])[c:9][c:10]1"
                    ".[OH:11][c:12]1[c:13][c:14][c:15]([OH:16])[c:17][c:18]1",
    reaction_class="redox",
    evidence="literature",
    confidence=0.5,
    conditions={"ec_number": "1.10.3.9", "wavelength_nm": "680",
                "photons_per_o2": "4", "cofactor": "Mn4CaO5"},
    notes="2 H2O + 2 PQ -> O2 + 2 PQH2. Uphill without light, and the photons "
          "are not reactants, so nothing here says so. Any 1,4-benzoquinone "
          "matches. Chlorophyll, the Mn4CaO5 cluster and the protons moved "
          "across the membrane are absent.",
)

ATP_SYNTHASE = ReactionTemplate(
    name="atp_synthase",
    # The [C:1] makes the acceptor a nucleoside diphosphate rather than free
    # pyrophosphate; the two [OH] on [P:6] exclude ATP itself.
    reaction_smarts="[C:1][O:2][P:3](=[O:4])[O:5][P:6](=[O:7])([OH:8])[OH:9]"
                    ".[OH:10][P:11](=[O:12])([OH:13])[OH:14]"
                    ">>[C:1][O:2][P:3](=[O:4])[O:5][P:6](=[O:7])([OH:8])[O:9]"
                    "[P:11](=[O:12])([OH:13])[OH:14].[OH2:10]",
    reaction_class="condensation",
    evidence="literature",
    confidence=0.5,
    conditions={"ec_number": "7.1.2.2", "driven_by": "proton gradient"},
    notes="ADP + Pi -> ATP + H2O. Uphill: the proton gradient that drives it "
          "is not representable. Which oxygen leaves as water is a mapping "
          "choice.",
)

RUBISCO_CARBOXYLATION = ReactionTemplate(
    name="rubisco_carboxylation",
    # CO2 bonds to C2 and water to C3, and the C2-C3 bond breaks. The phosphate
    # on C5 is spelled out because fructose bisphosphate matches without it.
    reaction_smarts="[O:1]=[C:2]([CH2:3][O:4][P:5])[CH1:6]([OH:7])"
                    "[CH1:8]([OH:9])[CH2:10][O:11][P:12]"
                    ".[O:13]=[C:14]=[O:15].[OH2:16]"
                    ">>[OH:13][C:14](=[O:15])[C@H:2]([OH:1])[CH2:3][O:4][P:5]"
                    ".[OH:16][CH0:6](=[O:7])[CH1:8]([OH:9])[CH2:10][O:11][P:12]",
    reaction_class="carboxylation",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "4.1.1.39", "enzyme": "RuBisCO"},
    notes="RuBP + CO2 + H2O -> 2 3-phosphoglycerate. The enediolate and the "
          "six-carbon intermediate are skipped. Competes with "
          "rubisco_oxygenation; the ratio is not represented.",
)

RUBISCO_OXYGENATION = ReactionTemplate(
    name="rubisco_oxygenation",
    reaction_smarts="[O:1]=[C:2]([CH2:3][O:4][P:5])[CH1:6]([OH:7])"
                    "[CH1:8]([OH:9])[CH2:10][O:11][P:12].[O:13]=[O:14]"
                    ">>[OH:13][C:2](=[O:1])[CH2:3][O:4][P:5]"
                    ".[OH:14][CH0:6](=[O:7])[CH1:8]([OH:9])[CH2:10][O:11][P:12]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.5,
    conditions={"ec_number": "4.1.1.39", "enzyme": "RuBisCO"},
    notes="RuBP + O2 -> 3-phosphoglycerate + 2-phosphoglycolate, the entry to "
          "photorespiration. The salvage pathway after it is not here. In the "
          "enzyme one O2 oxygen leaves as water and a water oxygen replaces "
          "it; this mapping puts both in the products.",
)

PHOSPHOGLYCERATE_KINASE = ReactionTemplate(
    name="phosphoglycerate_kinase",
    # Three phosphorus atoms in a row, so ADP is not taken for ATP.
    reaction_smarts="[OH:1][C:2](=[O:3])[CH1:4]([OH:5])[CH2:6][O:7][P:8]"
                    ".[OH:9][P:10](=[O:11])([OH:12])[O:13][P:14][O:15][P:16]"
                    ">>[OH:9][P:10](=[O:11])([OH:12])[O:1][C:2](=[O:3])"
                    "[CH1:4]([OH:5])[CH2:6][O:7][P:8]"
                    ".[OH:13][P:14][O:15][P:16]",
    reaction_class="phosphorylation",
    reversible=True,
    # ADP + the bisphosphoglycerate come back, arity 2. Near-equilibrium
    # enzyme, pulled over by the next step; that coupling is not here.
    reverse_smarts="[OH:9][P:10](=[O:11])([OH:12])[O:1][C:2](=[O:3])"
                   "[CH1:4]([OH:5])[CH2:6][O:7][P:8].[OH:13][P:14][O:15][P:16]"
                   ">>[OH:1][C:2](=[O:3])[CH1:4]([OH:5])[CH2:6][O:7][P:8]."
                   "[OH:9][P:10](=[O:11])([OH:12])[O:13][P:14][O:15][P:16]",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "2.7.2.3"},
    notes="3-phosphoglycerate + ATP -> 1,3-bisphosphoglycerate + ADP. An "
          "equilibrium that lies to the left; the next step pulls it over.",
)

GLYCERALDEHYDE_PHOSPHATE_DH = ReactionTemplate(
    name="glyceraldehyde_phosphate_dehydrogenase",
    reaction_smarts="[O:1]=[C:2]([O:3][P:4])[CH1:5]([OH:6])[CH2:7][O:8][P:9]"
                    ".[H:10][H:11]"
                    ">>[O:1]=[C:2]([H:10])[CH1:5]([OH:6])[CH2:7][O:8][P:9]"
                    ".[H:11][O:3][P:4]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "1.2.1.13", "cofactor": "NADPH"},
    notes="Surrogate: H2 stands in for NADPH + H+. "
          "1,3-bisphosphoglycerate -> glyceraldehyde 3-phosphate + Pi.",
)

TRIOSE_PHOSPHATE_ISOMERASE = ReactionTemplate(
    name="triose_phosphate_isomerase",
    reaction_smarts="[CH1:1](=[O:2])[CH1:3]([OH:4])[CH2:5][O:6][P:7]"
                    ">>[CH2:1]([OH:2])[CH0:3](=[O:4])[CH2:5][O:6][P:7]",
    reaction_class="isomerization",
    reversible=True,
    # The same edit read right to left; every atom is carried.
    reverse_smarts="[CH2:1]([OH:2])[CH0:3](=[O:4])[CH2:5][O:6][P:7]"
                   ">>[CH1:1](=[O:2])[CH1:3]([OH:4])[CH2:5][O:6][P:7]",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "5.3.1.1"},
    notes="Glyceraldehyde 3-phosphate -> dihydroxyacetone phosphate. An "
          "equilibrium, written in the direction the cycle runs.",
)

CALVIN_ALDOLASE = ReactionTemplate(
    name="calvin_aldolase",
    reaction_smarts="[OH:1][CH2:2][C:3](=[O:4])[CH2:5][O:6][P:7]"
                    ".[CH1:8](=[O:9])[CH1:10][OH:11]"
                    ">>[O:4]=[C:3]([CH2:5][O:6][P:7])[C@@H:2]([OH:1])"
                    "[C@H:8]([OH:9])[CH1:10][OH:11]",
    reaction_class="aldol_addition",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "4.1.2.13"},
    notes="DHAP + an aldose -> a ketose 1-phosphate: fructose bisphosphate "
          "from glyceraldehyde 3-phosphate, sedoheptulose bisphosphate from "
          "erythrose 4-phosphate. The 3S,4R outcome is the enzyme's, written "
          "in by hand; any alpha-hydroxy aldehyde matches.",
)

CALVIN_BISPHOSPHATASE = ReactionTemplate(
    name="calvin_bisphosphatase",
    # Three CHOH after the ketone: fructose and sedoheptulose bisphosphate
    # match, ribulose bisphosphate has two and does not.
    reaction_smarts="[P:1][O:2][CH2:3][C:4](=[O:5])[CH1:6]([OH:7])"
                    "[CH1:8]([OH:9])[CH1:10][OH:11].[OH2:12]"
                    ">>[OH:2][CH2:3][C:4](=[O:5])[CH1:6]([OH:7])"
                    "[CH1:8]([OH:9])[CH1:10][OH:11].[OH:12][P:1]",
    reaction_class="hydrolysis",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "3.1.3.11 and 3.1.3.37"},
    notes="Removes the 1-phosphate from fructose or sedoheptulose "
          "bisphosphate. Two enzymes, one graph edit.",
)

TRANSKETOLASE = ReactionTemplate(
    name="transketolase",
    # The donor's C3 is stereospecific: xylulose, fructose and sedoheptulose
    # share it, and ribulose 5-phosphate, its epimer there, is refused.
    reaction_smarts="[OH:1][CH2:2][C:3](=[O:4])[C@@H:5]([OH:6])[CH1:7][OH:8]"
                    ".[CH1:9](=[O:10])[CH1:11][OH:12]"
                    ">>[OH:1][CH2:2][C:3](=[O:4])[C@@H:9]([OH:10])[CH1:11][OH:12]"
                    ".[CH1:5](=[O:6])[CH1:7][OH:8]",
    reaction_class="group_transfer",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "2.2.1.1", "cofactor": "thiamine pyrophosphate"},
    notes="Moves C1-C2 of a ketose onto an aldose. The thiamine adduct that "
          "carries the fragment is skipped. Any alpha-hydroxy aldehyde "
          "accepts, so unwanted donor/acceptor pairs also fire.",
)

RIBOSE_PHOSPHATE_ISOMERASE = ReactionTemplate(
    name="ribose_phosphate_isomerase",
    # aldose_ketose_isomerization restricted to a pentose 5-phosphate, so
    # erythrose 4-phosphate and the hexoses do not fire.
    reaction_smarts="[CH1:1](=[O:2])[CH1:3]([OH:4])[CH1:5]([OH:6])"
                    "[CH1:7]([OH:8])[CH2:9][O:10][P:11]"
                    ">>[CH2:1]([OH:2])[CH0:3](=[O:4])[CH1:5]([OH:6])"
                    "[CH1:7]([OH:8])[CH2:9][O:10][P:11]",
    reaction_class="isomerization",
    reversible=True,
    # The same edit read right to left; every atom is carried.
    reverse_smarts="[CH2:1]([OH:2])[CH0:3](=[O:4])[CH1:5]([OH:6])"
                   "[CH1:7]([OH:8])[CH2:9][O:10][P:11]"
                   ">>[CH1:1](=[O:2])[CH1:3]([OH:4])[CH1:5]([OH:6])"
                   "[CH1:7]([OH:8])[CH2:9][O:10][P:11]",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "5.3.1.6"},
    notes="Ribose 5-phosphate -> ribulose 5-phosphate. An equilibrium, "
          "written in the direction the cycle runs.",
)

RIBULOSE_PHOSPHATE_EPIMERASE = ReactionTemplate(
    name="ribulose_phosphate_epimerase",
    # Only the parity at C3 changes, so without stereochemistry this template
    # would be a no-op.
    reaction_smarts="[OH:1][CH2:2][C:3](=[O:4])[C@@H:5]([OH:6])"
                    "[CH1:7]([OH:8])[CH2:9][O:10][P:11]"
                    ">>[OH:1][CH2:2][C:3](=[O:4])[C@H:5]([OH:6])"
                    "[CH1:7]([OH:8])[CH2:9][O:10][P:11]",
    reaction_class="epimerization",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "5.1.3.1"},
    # Reverse: an epimerization is its own reverse with the two
    # configurations swapped, and this one keeps its centre assigned because
    # the template names both.
    reversible=True,
    reverse_smarts="[OH:1][CH2:2][C:3](=[O:4])[C@H:5]([OH:6])[CH1:7]([OH:8])[CH2:9][O:10][P:11]"
                    ">>[OH:1][CH2:2][C:3](=[O:4])[C@@H:5]([OH:6])[CH1:7]([OH:8])[CH2:9][O:10][P:11]",
    notes="Xylulose 5-phosphate -> ribulose 5-phosphate. The enediolate is "
          "skipped, and so is the hydrogen exchange with solvent.",
)

PHOSPHORIBULOKINASE = ReactionTemplate(
    name="phosphoribulokinase",
    # C3 is stereospecific so that xylulose 5-phosphate is refused.
    reaction_smarts="[OH:1][CH2:2][C:3](=[O:4])[C@H:5]([OH:6])"
                    "[CH1:7]([OH:8])[CH2:9][O:10][P:11]"
                    ".[OH:12][P:13](=[O:14])([OH:15])[O:16][P:17][O:18][P:19]"
                    ">>[OH:12][P:13](=[O:14])([OH:15])[O:1][CH2:2][C:3](=[O:4])"
                    "[C@H:5]([OH:6])[CH1:7]([OH:8])[CH2:9][O:10][P:11]"
                    ".[OH:16][P:17][O:18][P:19]",
    reaction_class="phosphorylation",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "2.7.1.19"},
    notes="Ribulose 5-phosphate + ATP -> RuBP + ADP, which closes the cycle.",
)


# --- human_hormones: Three endocrine pathways, as far as each is one graph
#     edit. Written for tests/test_human_hormones.py.

# Cofactors are surrogates, as in krebs_cycle and photosynthesis: H2 stands in
# for the two-electron reductant the enzyme actually uses (tetrahydrobiopterin,
# ascorbate, NADPH), trimethylsulfonium for S-adenosylmethionine, and I2 for
# the oxidized iodine thyroid peroxidase delivers. Each one keeps the
# stoichiometry right and says nothing about the real cofactor.
#
# A stereocentre is written into the product where the step creates one and
# the enzyme is specific about it -- (R) at the benzylic carbon, 17-beta,
# 5-alpha. Those tags are a curator's claim about the enzyme, not something
# the engine derives, and the templates that carry them will hand the same
# configuration to any substrate that matches.
#
# What the family does not reach: nothing here is regulated, tissue-specific
# or rate-limited, no template knows which hormone its substrate is meant to
# become, and the pathways continue past where the single-edit rule stops
# them. Aromatase is absent for that reason -- turning androgen into estrogen
# is three oxidations and a C-C cleavage, not one edit -- so estradiol is
# reached here only from estrone.

TYROSINE_HYDROXYLASE = ReactionTemplate(
    name="tyrosine_hydroxylase",
    # Hydroxylation ortho to the phenol, which is where the catechol comes
    # from; the regiochemistry is in the SMARTS, not derived. The displaced
    # ring hydrogen ends up on the new oxygen, so both of H2's hydrogens are
    # free to leave as water.
    reaction_smarts="[OH:1][c:2][cH1:3].[O:4]=[O:5].[H:6][H:7]"
                    ">>[OH:1][c:2][c:3][OH:4].[H:6][O:5][H:7]",
    reaction_class="hydroxylation",
    evidence="literature",
    confidence=0.5,
    conditions={"ec_number": "1.14.16.2", "cofactor": "tetrahydrobiopterin",
                "metal": "Fe(II)"},
    notes="L-tyrosine + O2 + BH4 -> L-DOPA + 4a-hydroxy-BH4, with H2 as the "
          "pterin surrogate and the second oxygen leaving as water. Any "
          "phenol with a free ortho position matches, so the template is not "
          "specific to tyrosine. That this step paces the pathway in vivo is "
          "not something the template or the engine can express.",
)

AROMATIC_AMINO_ACID_DECARBOXYLASE = ReactionTemplate(
    name="aromatic_amino_acid_decarboxylase",
    # The carboxyl's hydroxyl hydrogen is what the alpha carbon picks up, so
    # the formula balances without a separate proton. [CH1:2] is the alpha
    # carbon: glycine has two hydrogens there and does not match.
    reaction_smarts="[NX3;H2:1][CH1:2][C:3](=[O:4])[OH:5]"
                    ">>[N:1][CH2:2].[O:4]=[C:3]=[O:5]",
    reaction_class="decarboxylation",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "4.1.1.28", "cofactor": "pyridoxal phosphate"},
    notes="L-DOPA -> dopamine + CO2, and 5-hydroxytryptophan -> serotonin by "
          "the same enzyme and the same edit. Every alpha-amino acid with one "
          "hydrogen on the alpha carbon matches, aromatic or not. The alpha "
          "carbon stops being a stereocentre, so the substrate's "
          "configuration is not carried anywhere -- it is destroyed.",
)

DOPAMINE_BETA_HYDROXYLASE = ReactionTemplate(
    name="dopamine_beta_hydroxylase",
    # The benzylic carbon, two bonds from the amine, is the one that is
    # hydroxylated. [C@H:3] writes the (R) configuration the enzyme gives;
    # see the note.
    reaction_smarts="[NX3;H2:1][CH2:2][CH2:3][c:4].[O:5]=[O:6].[H:7][H:8]"
                    ">>[N:1][CH2:2][C@H:3]([OH:5])[c:4].[H:7][O:6][H:8]",
    reaction_class="hydroxylation",
    evidence="literature",
    confidence=0.5,
    conditions={"ec_number": "1.14.17.1", "cofactor": "ascorbate",
                "metal": "Cu"},
    notes="Dopamine + O2 + ascorbate -> (R)-norepinephrine + "
          "dehydroascorbate + H2O, with H2 as the ascorbate surrogate. Any "
          "2-arylethylamine matches -- tyramine gives octopamine, which is "
          "real, and so does an arylethylamine the body never sees. The (R) "
          "tag is asserted from the enzyme, not worked out from the "
          "substrate, and it is applied to every match.",
)

PHENYLETHANOLAMINE_N_METHYLTRANSFERASE = ReactionTemplate(
    name="phenylethanolamine_n_methyltransferase",
    # A sulfonium is what SAM is, so the methyl transfer can be written with
    # the charge balancing: the proton the amine loses goes to water rather
    # than being left as a bare [H+], which would have no mapped origin.
    reaction_smarts="[NX3;H2:1][CH2:2].[CH3:3][S+:4]([CH3:5])[CH3:6].[OH2:7]"
                    ">>[N:1]([CH3:3])[CH2:2].[CH3:5][S+0:4][CH3:6].[OH3+:7]",
    reaction_class="methylation",
    evidence="literature",
    confidence=0.5,
    conditions={"ec_number": "2.1.1.28", "cofactor": "S-adenosylmethionine"},
    notes="Norepinephrine + SAM -> epinephrine + SAH, with trimethylsulfonium "
          "and dimethyl sulfide standing in for the two. The same graph edit "
          "as n_methylation in the organic set, which writes iodomethane as "
          "the donor instead; both ship, and neither knows which methyl "
          "source a given setting has. Any primary amine matches.",
)

HYDROXYSTEROID_17BETA_DEHYDROGENASE = ReactionTemplate(
    name="hydroxysteroid_17beta_dehydrogenase",
    # [CX4] on both sides of the carbonyl is what keeps this off the A-ring
    # 3-ketone of androstenedione, which is conjugated to the C4-C5 double
    # bond. It does not keep it off a saturated 3-ketone: see the note.
    reaction_smarts="[CX4;H2:1][CX3:2](=[O:3])[CX4:4].[H:5][H:6]"
                    ">>[C:1][C@:2]([H:5])([O:3][H:6])[C:4]",
    reaction_class="reduction",
    reversible=True,
    # The hydride source is not carried back: a disconnection names the bond
    # that changes, not where the two hydrogens came from. Same choice as
    # ketone_reduction. [CH0:2] is load-bearing -- writing the carbonyl as
    # [C:2](=[O:3]) leaves the carbon its hydrogen and makes it five-valent,
    # and the only symptom is a search that finds no route.
    # It disconnects either epimer: a chirality query here matched the
    # 17-alpha alcohol too, so the marker is left off rather than implying a
    # selectivity it does not have.
    reverse_smarts="[CX4:1][CH1:2]([OH:3])[CX4:4]"
                   ">>[CX4:1][CH0:2](=[O:3])[CX4:4]",
    evidence="literature",
    confidence=0.5,
    conditions={"ec_number": "1.1.1.62", "cofactor": "NAD(P)H"},
    notes="Androstenedione -> testosterone and estrone -> estradiol, the same "
          "edit on the same D-ring ketone. Named for the oxidation direction, "
          "which is the way several of these enzymes run in vivo; the reverse "
          "SMARTS is that direction. The 17-beta tag is asserted from the "
          "enzyme. Any ketone between two sp3 carbons matches, so on a "
          "5-alpha-reduced steroid the 3-ketone matches as well and the "
          "template cannot tell the two apart.",
)

STEROID_5ALPHA_REDUCTASE = ReactionTemplate(
    name="steroid_5alpha_reductase",
    # Conjugate reduction of the enone: the hydride goes to C5 and the proton
    # to C4, leaving the 3-ketone alone. [C@@:1] writes 5-alpha.
    reaction_smarts="[CX3:1]=[CH1:2][C:3]=[O:4].[H:5][H:6]"
                    ">>[C@@:1]([H:5])[C:2]([H:6])[C:3]=[O:4]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.5,
    conditions={"ec_number": "1.3.1.22", "cofactor": "NADPH"},
    notes="Testosterone -> 5-alpha-dihydrotestosterone. The 5-beta enzyme "
          "makes the other epimer from the same substrate and is not here. "
          "Any enone matches, including ones with no C5 to be alpha or beta "
          "about, and the tag is written into all of them.",
)

THYROID_PEROXIDASE_IODINATION = ReactionTemplate(
    name="thyroid_peroxidase_iodination",
    # Electrophilic substitution ortho to the phenol, as in the hydroxylase
    # above. I2 is the surrogate; the enzyme delivers iodine oxidized by
    # H2O2, not molecular iodine.
    reaction_smarts="[OH:1][c:2][cH1:3].[I:4][I:5]>>[OH:1][c:2][c:3][I:4].[I:5]",
    reaction_class="electrophilic_aromatic_substitution",
    evidence="literature",
    confidence=0.5,
    conditions={"ec_number": "1.11.1.8", "oxidant": "H2O2"},
    notes="L-tyrosine -> 3-iodo-L-tyrosine, the first committed step toward "
          "T4, with I2 standing in for the oxidized iodide and HI for what is "
          "released. The substrate is really a tyrosine residue in "
          "thyroglobulin, not the free amino acid. The coupling of two "
          "iodotyrosines that follows is a radical reaction moving a whole "
          "ring between residues, which is not one graph edit and is not "
          "here, so this family reaches no thyroid hormone.",
)


# --- discovery: Templates the discovery tests need and the organic set lacks.
#     Lifted from tests/test_discovery.py.

DEHYDRATION = ReactionTemplate(
    name="alcohol_dehydration",
    reaction_smarts="[CH3:1][CH2:2][OH:3]>>[CH2:1]=[CH2:2].[OH2:3]",
    reaction_class="elimination",
    evidence="literature", confidence=0.4)


# --- cumene_process: Benzene and propene to phenol and acetone, in three steps.
#     The organic counterpart of the industrial families above: almost all the
#     world's phenol comes this way, and acetone is the co-product rather than
#     a by-product -- the economics of the route turn on both selling.

CUMENE_ALKYLATION = ReactionTemplate(
    name="cumene_alkylation",
    # Markovnikov regiochemistry is written in, not derived: the aromatic
    # ring goes to the more substituted carbon, which is why this gives
    # cumene and not n-propylbenzene.
    reaction_smarts="[cH:1].[CH2:2]=[CH:3][CH3:4]"
                    ">>[c:1][CH1:3]([CH3:2])[CH3:4]",
    reaction_class="electrophilic_aromatic_substitution",
    evidence="literature",
    confidence=0.7,
    conditions={"catalyst": "zeolite (formerly solid phosphoric acid)",
                "temperature_C": "200-250", "pressure_atm": "20-30"},
    # Disconnection: An isopropylarene disconnects to the arene and propene.
    # The acid catalyst and the polyalkylation that competes with it are
    # absent.
    disconnection_smarts="[c:1][CH1:3]([CH3:2])[CH3:4]>>[cH:1].[CH2:2]=[CH:3][CH3:4]",
    notes="Friedel-Crafts alkylation with propene. Polyalkylation to "
          "di-isopropylbenzene is the real selectivity problem and is not "
          "represented.",
)

CUMENE_AUTOXIDATION = ReactionTemplate(
    name="cumene_autoxidation",
    # The tertiary benzylic C-H is the one that goes, which the SMARTS fixes
    # by requiring exactly that carbon: an aryl carbon bearing two methyls.
    reaction_smarts="[c:1][CH1:2]([CH3:3])[CH3:4].[O:5]=[O:6]"
                    ">>[c:1][C:2]([CH3:3])([CH3:4])[O:5][O:6]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "80-130", "oxidant": "air",
                "pH": "slightly alkaline"},
    # Disconnection: the hydroperoxide back to cumene and oxygen. A radical
    # chain written as one edit, in either direction.
    disconnection_smarts="[c:1][C:2]([CH3:3])([CH3:4])[O:5][O:6]"
                          ">>[c:1][CH1:2]([CH3:3])[CH3:4].[O:5]=[O:6]",
    notes="A radical chain, written as one graph edit: initiation, the "
          "peroxyl abstraction and the chain carriers are all absent. The "
          "hydroperoxide is shock-sensitive and is never isolated neat.",
)

HOCK_CLEAVAGE = ReactionTemplate(
    name="hock_cleavage",
    reaction_smarts="[c:1][C:2]([CH3:3])([CH3:4])[O:5][OH:6]"
                    ">>[c:1][OH:5].[CH3:3][C:2](=[O:6])[CH3:4]",
    reaction_class="rearrangement",
    evidence="literature",
    confidence=0.7,
    conditions={"catalyst": "H2SO4 (dilute)", "temperature_C": "50-90"},
    notes="The aryl migration to electron-deficient oxygen, and the "
          "hydrolysis that follows, written as one step. The protonated "
          "intermediates do not appear, and the migration's stereochemical "
          "course is not expressed.",
)


# --- solvay_process: Sodium carbonate from brine and limestone, with the
#     ammonia recovered. Every species is an ion, so each ion is its own
#     reactant template: `[Na+]` and `[Cl-]` are passed separately, not as
#     one "[Na+].[Cl-]" molecule, because a dot in a reaction SMARTS
#     separates reactant templates rather than fragments.
#
#     The hydroxide-to-water steps need the oxygen written `[OH2+0:]`.
#     Without the explicit +0 RDKit keeps the anion's charge and builds
#     `[OH2-]`, which fails sanitization -- the same trap
#     `acid_base_neutralization` documents.

SOLVAY_BICARBONATE = ReactionTemplate(
    name="solvay_bicarbonate",
    reaction_smarts="[Na+:1].[Cl-:2].[NH3:3].[O:4]=[C:5]=[O:6].[OH2:7]"
                    ">>[Na+:1].[O:4]=[C:5]([O-:6])[O:7].[NH4+:3].[Cl-:2]",
    reaction_class="precipitation",
    evidence="literature",
    confidence=0.7,
    conditions={"temperature_C": "30-40", "tower": "carbonating",
                "driving_force": "NaHCO3 is the least soluble species"},
    notes="The ammonia is a proton shuttle, not a reagent consumed: it comes "
          "back in `ammonia_recovery`. Nothing here represents solubility, "
          "which is the only reason the product separates.",
)

SODA_ASH_CALCINATION = ReactionTemplate(
    name="soda_ash_calcination",
    reaction_smarts="[Na+:1].[OH:2][C:3](=[O:4])[O-:5]"
                    ".[Na+:6].[OH:7][C:8](=[O:9])[O-:10]"
                    ">>[Na+:1].[Na+:6].[O-:5][C:3](=[O:4])[O-:2]"
                    ".[O:7]=[C:8]=[O:9].[OH2+0:10]",
    reaction_class="decomposition",
    evidence="literature",
    confidence=0.7,
    conditions={"temperature_C": "160-230"},
    notes="Two bicarbonates give one carbonate; the carbon dioxide released "
          "is returned to the carbonating tower, which the template cannot "
          "express.",
)

LIME_SLAKING = ReactionTemplate(
    name="lime_slaking",
    reaction_smarts="[O-2:1].[OH2:2]>>[OH-:1].[OH-:2]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.8,
    conditions={"enthalpy_kJ_per_mol": "-63", "hazard": "violently exothermic"},
    notes="Oxide takes a proton from water. Net ionic again: the calcium "
          "that makes this slaked lime rather than any other hydroxide is "
          "absent.",
)

AMMONIA_RECOVERY = ReactionTemplate(
    name="ammonia_recovery",
    reaction_smarts="[NH4+:1].[NH4+:2].[OH-:3].[OH-:4]"
                    ">>[NH3+0:1].[NH3+0:2].[OH2+0:3].[OH2+0:4]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.8,
    conditions={"temperature_C": "~90", "unit": "ammonia still"},
    notes="What closes the loop: the ammonia from the carbonating tower is "
          "driven back out with the lime, leaving calcium chloride as the "
          "process's one real waste stream. The calcium is a spectator here "
          "and is not written.",
)


# --- chlor_alkali: Electrolysis of brine, and what the chlorine is used for.
#     Distinct from the `electrolysis` family, which is water alone.

BRINE_ELECTROLYSIS = ReactionTemplate(
    name="brine_electrolysis",
    # Both sodiums are carried as spectators so the equation is neutral; the
    # hydrogen is created unmapped, as in `water_electrolysis`, because
    # water's hydrogens are implicit and cannot be carried across.
    reaction_smarts="[Na+:1].[Cl-:2].[Na+:3].[Cl-:4].[OH2:5].[OH2:6]"
                    ">>[Na+:1].[OH-:5].[Na+:3].[OH-:6]"
                    ".[Cl+0:2][Cl+0:4].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"cell": "membrane", "voltage_V": "3-4",
                "separation": "required: Cl2 and NaOH react"},
    notes="Net cell reaction. The membrane that keeps the products apart is "
          "the whole engineering problem and is not represented -- mix them "
          "and `hypochlorite_formation` is what you get.",
)

HYPOCHLORITE_FORMATION = ReactionTemplate(
    name="hypochlorite_formation",
    reaction_smarts="[Cl:1][Cl:2].[OH-:3].[OH-:4]"
                    ">>[Cl-:1].[O-:3][Cl+0:2].[OH2+0:4]",
    reaction_class="disproportionation",
    evidence="literature",
    confidence=0.7,
    conditions={"temperature_C": "cold", "note": "hot alkali gives chlorate"},
    notes="Chlorine disproportionates to -1 and +1; "
          "chemtrans.oxidation.analyze_redox reports that. Household bleach. "
          "Mixing it with acid regenerates chlorine gas, which the library "
          "has no way to warn about at the point of use.",
)


# --- metal_displacement: The activity series, as single-replacement
#     reactions. Written as net ionic equations -- the anion is a spectator
#     and is left out -- so the product set carries the reactants' charge
#     rather than being neutral, and charge conservation still holds.
#
#     Which metal displaces which is the whole content of these, and it is
#     curation: nothing in the engine knows the activity series, so a
#     template for the reverse direction would be accepted just as happily.

ZINC_DISPLACES_COPPER = ReactionTemplate(
    name="zinc_displaces_copper",
    reaction_smarts="[Zn:1].[Cu+2:2]>>[Zn+2:1].[Cu+0:2]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    conditions={"cell_potential_V": "+1.10", "form": "aqueous"},
    notes="The Daniell cell's chemistry, run in one beaker: two electrons "
          "move, the potential says it is favourable, and neither the rate "
          "nor the surface it happens on is modelled.",
)

IRON_DISPLACES_COPPER = ReactionTemplate(
    name="iron_displaces_copper",
    reaction_smarts="[Fe:1].[Cu+2:2]>>[Fe+2:1].[Cu+0:2]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    conditions={"cell_potential_V": "+0.78"},
    notes="Iron(II), not iron(III): the two-electron product is what forms "
          "with copper(II), and the template fixes it rather than deriving "
          "it. The version that writes Fe(III) is a decoy.",
)

COPPER_DISPLACES_SILVER = ReactionTemplate(
    name="copper_displaces_silver",
    reaction_smarts="[Cu:1].[Ag+:2].[Ag+:3]>>[Cu+2:1].[Ag+0:2].[Ag+0:3]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    conditions={"cell_potential_V": "+0.46"},
    notes="Two silvers for one copper, so the stoichiometry is written out. "
          "Copper below silver in the series is why this runs and the "
          "reverse does not; the template encodes the direction, it does not "
          "know it.",
)


# --- basic_chemistry: the introductory set -- general chemistry, Bronsted
#     acid-base, and the core organic transformations `_STANDARD` lacks.
#     Written for this family rather than lifted from a test file.
#
# A family, not an addition to `_STANDARD`, for the reason given above: seven
# of the twelve fire on bare ions, and folding them in would have every
# `explore` run sweep hydroxide and nitronium over organic substrates.
#
# Those seven are written as net ionic equations. Spectator ions are absent
# because a dissolved salt has no single graph: `[Na+].[Cl-]` is two fragments
# in one SMILES, which the engine would treat as one reactant molecule. So
# `carbonate_acidification` takes carbonate and two protons, not limestone and
# hydrochloric acid, and nothing here represents a counter-ion, a solvent or a
# phase.

# --- general chemistry ----------------------------------------------------

METHANE_COMBUSTION = ReactionTemplate(
    name="methane_combustion",
    # The product carbon needs CH0: without it RDKit keeps methane's four
    # hydrogens on an atom that already has two double bonds to oxygen.
    reaction_smarts="[CH4:1].[O:2]=[O:3].[O:4]=[O:5]"
                    ">>[O:2]=[CH0:1]=[O:4].[OH2:3].[OH2:5]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.8,
    notes="Complete combustion, methane only. Both oxygens must be supplied "
          "as separate molecules; the flame, the radical chain and the "
          "incomplete-combustion products (CO, soot) are not represented.",
)

SILVER_CHLORIDE_PRECIPITATION = ReactionTemplate(
    name="silver_chloride_precipitation",
    # Both product atoms need +0 explicitly, or each keeps the charge it
    # arrived with and the pair comes out as the two ions again.
    reaction_smarts="[Ag+:1].[Cl-:2]>>[Ag+0:1][Cl+0:2]",
    reaction_class="precipitation",
    evidence="literature",
    confidence=0.7,
    # Disconnection, not a reverse: silver chloride does not redissolve to
    # any useful extent, and a reverse would claim it does. The solid is a
    # lattice; this is one formula unit of it, and neither direction carries
    # the temperature.
    disconnection_smarts="[Ag+0:1][Cl+0:2]>>[Ag+:1].[Cl-:2]",
    notes="Net ionic. The product is a two-atom graph, not a lattice, and "
          "nothing here derives solubility: the engine cannot tell this from "
          "a metathesis that stays in solution.",
)

METAL_ACID_DISPLACEMENT = ReactionTemplate(
    name="metal_acid_displacement",
    # HCl is `Cl` in SMILES -- one chlorine with one implicit hydrogen -- so
    # the product chlorines need ClH0 or they keep it. The H2 is created
    # unmapped: implicit hydrogens cannot be carried across the arrow.
    reaction_smarts="[Zn:1].[ClH1:2].[ClH1:3]>>[ClH0:2][Zn:1][ClH0:3].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    notes="Zn + 2 HCl. The activity series that decides which metals do this "
          "is not represented, so the template fires on the zinc it was "
          "written for and says nothing about copper.",
)

CARBONATE_ACIDIFICATION = ReactionTemplate(
    name="carbonate_acidification",
    # CO2's atoms need +0 or they inherit the carboxylate's charge, the same
    # trap pyruvate_decarboxylase documents.
    reaction_smarts="[O-:1][C:2](=[O:3])[O-:4].[H+:5].[H+:6]"
                    ">>[O+0:1]([H+0:5])[H+0:6].[O+0:3]=[C+0:2]=[O+0:4]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.8,
    notes="Net ionic: carbonate plus two protons, not a carbonate salt plus "
          "an acid. Carbonic acid is skipped, and the CO2 is written as a "
          "molecule with no indication that it leaves as a gas.",
)

MINERAL_ACID_NEUTRALIZATION = ReactionTemplate(
    name="mineral_acid_neutralization",
    reaction_smarts="[H+:1].[OH-:2]>>[OH1+0:2][H+0:1]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.9,
    # Disconnection: water back to hydroxide and a proton. True of any water
    # in any route, so it is reachable from everything and informative about
    # nothing -- kept for the arithmetic, not as a plan.
    disconnection_smarts="[OX2H2:2]>>[OH-:2].[H+]",
    notes="H+ + OH- -> H2O, which is every strong acid with every strong base "
          "once the spectators are dropped. `acid_base_neutralization` is the "
          "carboxylic acid case, where the acid stays in the graph.",
)

# --- Bronsted base --------------------------------------------------------

ALKOXIDE_FORMATION = ReactionTemplate(
    name="alkoxide_formation",
    # The hydride's hydrogen needs +0 in the product or the evolved H2 comes
    # out as [H-][H]. The alcohol's hydrogen is implicit and cannot be
    # mapped, so H2's second atom is created unmapped.
    reaction_smarts="[C:1][OH1:2].[H-:3]>>[C:1][O-:2].[H+0:3][H]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.7,
    notes="Deprotonation by hydride, which is irreversible because the H2 "
          "leaves. The metal counter-ion and the solvent are absent, and no "
          "pKa is represented: hydroxide would not do this and the template "
          "cannot say so.",
)

E2_DEHYDROHALOGENATION = ReactionTemplate(
    name="e2_dehydrohalogenation",
    # Written for a primary bromide with a CH3 beta carbon: the hydrogen
    # counts have to be decremented by hand, so the regiochemistry is baked
    # into the SMARTS rather than derived, as in markovnikov_hydration.
    reaction_smarts="[CH3:1][CH2:2][Br:3]"
                    ".[OH-:4]>>[CH2:1]=[CH2:2].[OH2+0:4].[Br-:3]",
    reaction_class="elimination",
    evidence="literature",
    confidence=0.6,
    notes="E2 on a primary bromide. The anti-periplanar requirement, "
          "Zaitsev's rule and the competing SN2 are not represented -- and "
          "SN2 is what hydroxide mostly does to a primary bromide.",
)

# Enolate formation belongs in this section and is deliberately absent: it
# ships in `_STANDARD` as `enolate_formation`, so a family copy would be two
# templates under one name. The shipped one is the ketone case; an aldehyde
# alpha-deprotonation is still unwritten.

# --- core organic ---------------------------------------------------------

ALDOL_ADDITION = ReactionTemplate(
    name="aldol_addition",
    # The electrophile is written as what it is not -- an acid, ester or
    # amide carbon -- because `[C:4]=[O:5]` alone matched acetic acid's
    # carboxyl, and the aldol then fired on acetaldehyde with acetic acid to
    # give a geminal diol, which `explore` reported as a discovery.
    reaction_smarts=f"[CH3:1][CH:2]=[O:3].{_KETONE_OR_ALDEHYDE_C}:4]=[O:5]"
                    ">>[OH1:5][C:4][CH2:1][CH:2]=[O:3]",
    reaction_class="addition",
    reversible=True,
    # The retro-aldol: one bond breaks and both carbonyls come back, so this
    # disconnection carries every atom, unusually for this library.
    reverse_smarts=f"[OH1:5][C:4][CH2:1]{_KETONE_OR_ALDEHYDE_C};H1:2]=[O:3]"
                   ">>[CH3:1][CH:2]=[O:3].[C:4]=[O:5]",
    evidence="literature",
    confidence=0.6,
    notes="The addition, not the condensation: dehydration to the enone is a "
          "separate step and is not included. The enolate is implicit, the "
          "catalyst absent, and the new stereocentre unassigned.",
)

GRIGNARD_ADDITION = ReactionTemplate(
    name="grignard_addition",
    reaction_smarts="[C:1][Mg:2][Br:3].[C:4]=[O:5]>>[C:1][C:4][O:5][Mg:2][Br:3]",
    reaction_class="addition",
    evidence="literature",
    confidence=0.7,
    # Disconnection: The magnesium alkoxide, not the alcohol, is what
    # disconnects: the workup that frees the alcohol is a separate step and
    # is not here.
    disconnection_smarts="[C:1][C:4][O:5][Mg:2][Br:3]>>[C:1][Mg:2][Br:3].[C:4]=[O:5]",
    notes="Stops at the magnesium alkoxide, which is what the reaction "
          "produces; the aqueous workup that gives the alcohol is a separate "
          "step and is not here. The Schlenk equilibrium, the ether solvent "
          "and the reagent's intolerance of protic groups are not "
          "represented -- the template will happily add to a carbonyl in a "
          "molecule that also bears an OH.",
)

AROMATIC_NITRATION = ReactionTemplate(
    name="aromatic_nitration",
    # cH0 on the product carbon: the ring hydrogen has to be dropped by hand
    # or the substituted carbon ends up five-valent. It leaves as an unmapped
    # proton, implicit hydrogens being unmappable.
    reaction_smarts="[cH:1].[N+:2](=[O:3])=[O:4]"
                    ">>[cH0:1][N+:2](=[O:3])[O-:4].[H+]",
    reaction_class="electrophilic_aromatic_substitution",
    evidence="literature",
    confidence=0.7,
    notes="Nitronium is supplied ready-made; the mixed-acid equilibrium that "
          "generates it is not represented. Directing effects are absent, so "
          "every ring hydrogen is treated as equivalent and a substituted "
          "ring gives every position at once.",
)

NUCLEOPHILIC_AROMATIC_SUBSTITUTION = ReactionTemplate(
    name="nucleophilic_aromatic_substitution",
    # The methoxide oxygen needs +0 in the product or the ether carries the
    # negative charge.
    reaction_smarts="[c:1][Cl:2].[CH3:3][O-:4]>>[c:1][O+0:4][CH3:3].[Cl-:2]",
    reaction_class="substitution",
    evidence="literature",
    confidence=0.4,
    notes="Addition-elimination through the Meisenheimer complex, written as "
          "one step. The electron-withdrawing activation the mechanism "
          "requires is not represented at all, which is why the confidence is "
          "low: the template fires on chlorobenzene, where the reaction does "
          "not go.",
)

CARBOXYLIC_ACID_REDUCTION = ReactionTemplate(
    name="carboxylic_acid_reduction",
    # Two H2 written out, as ketone_reduction writes one: the reductant has to
    # be a graph node for the product hydrogens to have an origin.
    reaction_smarts="[C:1](=[O:2])[OH:3].[H:4][H:5].[H:6][H:7]"
                    ">>[C:1]([H:4])([H:5])[OH1:3].[O:2]([H:6])[H:7]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.5,
    notes="Acid to primary alcohol, via no intermediate: the aldehyde is "
          "skipped. H2 stands in for the hydride reagent this actually takes "
          "(LiAlH4; borohydride will not do it), so the stoichiometry is "
          "right and the reagent is a surrogate.",
)


# --- acid_base: proton transfer to and from the bases and acids organic
#     chemistry meets, written for tests/test_acid_base.py.
#
# A family, not an addition to `_STANDARD`, for the reason `basic_chemistry`
# gives: these fire on bare ions (hydroxide, a proton) and folding them in
# would have every `explore` run sweep those over organic substrates. The
# one organic-set neighbour, `acid_base_neutralization`, stays where it is.
#
# Net ionic equations, as in `basic_chemistry`: a counter-ion has no graph of
# its own here, so none is written. A proton is a mapped `[H+]` that ends up
# bonded in the product, the way `mineral_acid_neutralization` does it; an
# unmapped one would be an atom RDKit deletes. Each direction is its own
# template, not a `reverse_smarts`: the two sides take different partners (a
# hydroxide, a proton), so one is not the other run backwards. Strong acid
# with strong base is `mineral_acid_neutralization`'s and is not repeated.
#
# None carries a pKa, an equilibrium constant, a solvent or a counter-ion,
# and none says the transfer goes to completion.

#: A basic amine nitrogen: neutral, three-coordinate, and not an amide, urea,
#: sulfonamide or amidine nitrogen, whose lone pair is delocalized and which
#: protonates on the oxygen or the other nitrogen instead. `+0` also keeps
#: out a nitro group's nitrogen, which is `X3` and charged. Aniline passes: it
#: is a base, only a weak one. The map number is appended by the caller, so
#: this fragment is deliberately left unclosed.
_AMINE_N = "[NX3+0;!$([N][C,S]=[O,N,S])"

PHENOL_DEPROTONATION = ReactionTemplate(
    name="phenol_deprotonation",
    # `[c][OH]` only: an alcohol is not acidic enough for hydroxide to
    # deprotonate it, and the carboxylic acid is `acid_base_neutralization`'s.
    reaction_smarts="[c:1][OH1:2].[OH-:3]>>[c:1][O-:2].[OH2+0:3]",
    reaction_class="acid_base",
    reversible=True,
    # Protonation by the water the forward step made. Neither the water
    # nor the hydroxide is carried back, same choice as
    # `enolate_formation`; where the proton comes from is not in the graph.
    reverse_smarts="[c:1][O-:2]>>[c:1][OH1+0:2]",
    evidence="literature",
    confidence=0.7,
    notes="Phenol + hydroxide -> phenoxide + water. A phenol with strongly "
          "electron-withdrawing groups is far more acidic and a hindered or "
          "electron-rich one less; the SMARTS does not tell them apart.",
)

AMMONIUM_DEPROTONATION = ReactionTemplate(
    name="ammonium_deprotonation",
    # The four ammonium templates differ only in the hydrogen count. RDKit
    # keeps the explicit count a bracket atom was written with, so dropping
    # the charge alone leaves a four-valent neutral nitrogen and the product
    # does not sanitize (see the ammonium_deprotonation_charge_only decoy);
    # the product's count is the reactant's minus one.
    reaction_smarts="[NX4+;H4:1].[OH-:2]>>[NH3+0:1].[OH2+0:2]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.7,
    notes="Ammonium + hydroxide -> ammonia + water. The ammonia stays "
          "dissolved; its escape as a gas is not represented.",
)

PRIMARY_AMMONIUM_DEPROTONATION = ReactionTemplate(
    name="primary_ammonium_deprotonation",
    reaction_smarts="[NX4+;H3:1].[OH-:2]>>[NH2+0:1].[OH2+0:2]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.7,
    notes="Alkylammonium + hydroxide -> primary amine + water. The same edit "
          "frees the amine of an amino acid zwitterion.",
)

SECONDARY_AMMONIUM_DEPROTONATION = ReactionTemplate(
    name="secondary_ammonium_deprotonation",
    reaction_smarts="[NX4+;H2:1].[OH-:2]>>[NH1+0:1].[OH2+0:2]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.7,
    notes="Dialkylammonium + hydroxide -> secondary amine + water.",
)

TERTIARY_AMMONIUM_DEPROTONATION = ReactionTemplate(
    name="tertiary_ammonium_deprotonation",
    # A quaternary ammonium has no hydrogen to give and is not matched.
    reaction_smarts="[NX4+;H1:1].[OH-:2]>>[NH0+0:1].[OH2+0:2]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.7,
    notes="Trialkylammonium + hydroxide -> tertiary amine + water. A "
          "quaternary ammonium does not match.",
)

AMINE_PROTONATION = ReactionTemplate(
    name="amine_protonation",
    reaction_smarts=f"{_AMINE_N}:1].[H+:2]>>[NX4+:1][H+0:2]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.8,
    notes="Amine + proton -> ammonium, ammonia included. Not matched: an "
          "amide, urea, sulfonamide or amidine nitrogen, a nitro group, and "
          "a pyridine-type ring nitrogen. An enamine would protonate on "
          "carbon and is matched on nitrogen here. How strong an acid the "
          "amine needs, which is what pKa says, is not represented.",
)

CARBOXYLATE_PROTONATION = ReactionTemplate(
    name="carboxylate_protonation",
    reaction_smarts="[C:1](=[O:2])[O-:3].[H+:4]>>[C:1](=[O:2])[O+0:3][H+0:4]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.8,
    # Disconnection: the acid back to its carboxylate. Which way this sits
    # is pKa and pH, which `acid_base` answers and a template cannot.
    disconnection_smarts="[C:1](=[O:2])[OX2H1:3]"
                          ">>[C:1](=[O:2])[O-:3].[H+]",
    notes="Carboxylate + proton -> acid: what `acid_base_neutralization` "
          "does, run from the other side. A carbonate matches and gives the "
          "bicarbonate. A weak acid's carboxylate needs only a weak acid "
          "to be protonated, and the SMARTS does not say how weak.",
)

HYDROHALIC_ACID_NEUTRALIZATION = ReactionTemplate(
    name="hydrohalic_acid_neutralization",
    reaction_smarts="[F,Cl,Br,I;H1;+0:1].[OH-:2]>>[*-:1].[OH2+0:2]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.8,
    notes="Hydrogen halide + hydroxide -> halide + water. Hydrogen fluoride "
          "is a weak acid and matches all the same; the SMARTS does not say "
          "which of the four is strong.",
)

BICARBONATE_ACIDIFICATION = ReactionTemplate(
    name="bicarbonate_acidification",
    # The oxygen of the carbon dioxide that leaves is the one that carried
    # the hydrogen, and the water is built on the other: a mapping choice,
    # not a mechanism. The carbonic acid in between is skipped.
    reaction_smarts="[O-:1][C:2](=[O:3])[OH1:4].[H+:5]"
                    ">>[O:3]=[C:2]=[OH0:4].[OH1+0:1][H+0:5]",
    reaction_class="acid_base",
    reversible=True,
    # The closed system the notes set aside: CO2 + water back to the
    # bicarbonate and the proton, arity 2, every atom carried. The water's
    # implicit hydrogens are unmapped, so the proton is created.
    reverse_smarts="[O:3]=[C:2]=[OH0:4].[OH2+0:1]"
                   ">>[OH0-:1][C:2](=[O:3])[OH1:4].[H+]",
    evidence="literature",
    confidence=0.8,
    notes="Bicarbonate + proton -> carbon dioxide + water, the second step "
          "of `carbonate_acidification`. Written for the open system: the "
          "gas leaves, which is what drives it, and nothing here represents "
          "that or the dissolved CO2 that stays.",
)

AMMONIUM_CARBOXYLATE_FORMATION = ReactionTemplate(
    name="ammonium_carboxylate_formation",
    reaction_smarts=f"[C:1](=[O:2])[OH1:3].{_AMINE_N}:4]"
                    ">>[C:1](=[O:2])[O-:3].[NX4+:4]",
    reaction_class="acid_base",
    reversible=True,
    # The salt falls apart into the acid and the amine, arity 2. Primary
    # ammonium only: RDKit keeps a bracket atom's hydrogen count, so the
    # secondary, tertiary and ammonium salts would each need their own
    # rule, as the four deprotonation templates do.
    reverse_smarts="[C:1](=[O:2])[O-:3].[NX4+;H3:4]"
                   ">>[C:1](=[O:2])[OH1+0:3].[NX3;H2+0;!$([N][C,S]=[O,N,S]):4]",
    evidence="literature",
    confidence=0.6,
    notes="Carboxylic acid + amine -> ammonium carboxylate: the salt that "
          "forms before any amide, which `amide_formation` and "
          "`primary_amide_formation` skip and heat then dehydrates. Whether "
          "the salt or the neutral pair is favoured depends on the pKa of "
          "each and on the solvent, neither of which is represented. An "
          "amino acid's own amine matches its own acid, which this does not "
          "tell from a second molecule's.",
)


# --- strong_acid_base: the strong acids and strong bases of general
#     chemistry, written for tests/test_strong_acid_base.py.
#
# Strong means fully ionized in water, and the SMARTS does not derive it: it
# names the acids and bases. Six acids (HCl, HBr, HI, HNO3, H2SO4 for its
# first proton, HClO4) and the hydroxides of the alkali metals and of
# calcium, strontium and barium. Hydrogen fluoride, a carboxylic acid,
# phosphoric acid and sulfurous acid do not match, and the notes say so.
#
# An acid ionizes into water, the proton acceptor, and the product is
# hydronium written `[OH3+]`: the proton then has a mapped origin and no bare
# `[H+]` is conjured. That makes each ionization a two-reactant template.
# `mineral_acid_neutralization` (basic_chemistry) is the spectator-free
# version, `[H+] + [OH-]`; the neutralization here keeps the acid's own graph.
#
# Nothing here carries a Ka, a concentration, an activity or a counter-ion.
# No template has a reverse: complete ionization is the claim, and the
# reverse would say the opposite. Hydronium is the representation of an
# aqueous proton, not its structure; the solvation shell is not represented.

HYDROHALIC_ACID_IONIZATION = ReactionTemplate(
    name="hydrohalic_acid_ionization",
    # `F` is left out on purpose: `hydrohalic_acid_neutralization` accepts all
    # four halides, and this one claims complete ionization, which fluoride
    # does not do. `H1` keeps an alkyl halide, whose halogen has no hydrogen.
    reaction_smarts="[Cl,Br,I;H1;+0:1].[OH2+0:2]>>[*-:1].[OH3+:2]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.9,
    conditions={"medium": "aqueous"},
    notes="HCl, HBr or HI + water -> halide + hydronium. Hydrogen fluoride "
          "is a weak acid and does not match. A hydrogen halide in the gas "
          "phase or in a non-aqueous solvent does not ionize like this, and "
          "the template does not say so.",
)

NITRIC_ACID_IONIZATION = ReactionTemplate(
    name="nitric_acid_ionization",
    reaction_smarts="[OH1:1][N+:2](=[O:3])[O-:4].[OH2+0:5]"
                    ">>[O-:1][N+:2](=[O:3])[O-:4].[OH3+:5]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.9,
    conditions={"medium": "aqueous"},
    notes="Nitric acid + water -> nitrate + hydronium. Concentrated nitric "
          "acid ionizes far less and is an oxidant; neither is "
          "represented. A nitro compound or a nitrate ester has no O-H and "
          "does not match.",
)

SULFURIC_ACID_IONIZATION = ReactionTemplate(
    name="sulfuric_acid_ionization",
    reaction_smarts="[OH1:1][S:2](=[O:3])(=[O:4])[OH1:5].[OH2+0:6]"
                    ">>[O-:1][S:2](=[O:3])(=[O:4])[OH1:5].[OH3+:6]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.9,
    conditions={"medium": "aqueous"},
    notes="Sulfuric acid + water -> hydrogen sulfate + hydronium: the first "
          "proton only. Hydrogen sulfate (pKa near 2) is not a strong acid, "
          "so it does not match, and a sulfonic acid, which has one O-H and "
          "no second, does not either. Both O-H groups match, so one "
          "reaction is found twice; the engine reports it once.",
)

PERCHLORIC_ACID_IONIZATION = ReactionTemplate(
    name="perchloric_acid_ionization",
    # RDKit sanitizes Cl(VII) to Cl+3 with three O-, so `OCl(=O)(=O)=O` is
    # stored as `[O-][Cl+3]([O-])([O-])O` and a SMARTS with chlorine double
    # bonds never matches it. Written for the form RDKit holds.
    reaction_smarts="[OH1:1][Cl+3:2]([O-:3])([O-:4])[O-:5].[OH2+0:6]"
                    ">>[O-:1][Cl+3:2]([O-:3])([O-:4])[O-:5].[OH3+:6]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.9,
    conditions={"medium": "aqueous"},
    notes="Perchloric acid + water -> perchlorate + hydronium. Chloric acid "
          "(one oxygen fewer) does not match. Hot concentrated perchloric "
          "acid is a strong oxidant and an explosion hazard with organics; "
          "neither is represented.",
)

HYDRONIUM_NEUTRALIZATION = ReactionTemplate(
    name="hydronium_neutralization",
    reaction_smarts="[OH3+:1].[OH-:2]>>[OH2+0:1].[OH2+0:2]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.9,
    conditions={"medium": "aqueous"},
    notes="Hydronium + hydroxide -> two waters: what is left of any strong "
          "acid with any strong base once the spectators are dropped, and "
          "what the ionization templates here write. The two waters are one "
          "species. The enthalpy is not represented.",
)

STRONG_OXOACID_NEUTRALIZATION = ReactionTemplate(
    name="strong_oxoacid_neutralization",
    # The centre atom is a recursive SMARTS because three acids share the one
    # edit. The sulfur clause asks for two single-bonded oxygens: the O-H
    # being matched is itself one, so asking for `[OH1]` would be satisfied
    # by it alone and a sulfonic acid would match.
    reaction_smarts="[OH1:1][$([N+](=O)[O-]),"
                    "$([SX4](=O)(=O)(-[OX2,OX1-])-[OX2,OX1-]),"
                    "$([Cl+3]([O-])([O-])[O-]):2].[OH-:3]"
                    ">>[O-:1][*:2].[OH2+0:3]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.8,
    conditions={"medium": "aqueous"},
    notes="Nitric, sulfuric or perchloric acid + hydroxide -> the anion + "
          "water. Hydrogen sulfate also matches, as the second step of "
          "sulfuric acid, though it is not itself a strong acid. An alkyl "
          "hydrogen sulfate matches too. Not matched: a sulfonic acid, a "
          "carboxylic acid, phosphoric acid, sulfurous acid and a peroxy "
          "acid. The hydrohalic acids are "
          "`hydrohalic_acid_neutralization`'s.",
)

ALKALI_HYDROXIDE_DISSOCIATION = ReactionTemplate(
    name="alkali_hydroxide_dissociation",
    # `[Na]O` parses as a covalent Na-O bond, which is how a metal hydroxide
    # is written here; the edit breaks it into the two ions. `+0` on the
    # metal keeps the ion from matching itself.
    reaction_smarts="[Li,Na,K,Rb,Cs;+0:1][OH1:2]>>[*+:1].[OH1-:2]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.9,
    conditions={"medium": "aqueous"},
    notes="LiOH, NaOH, KOH, RbOH or CsOH -> metal cation + hydroxide. The "
          "lattice, the solubility and the heat of solution are not "
          "represented, and one molecule of NaOH stands for the solid. The "
          "hydroxide is not told apart from any other source of it.",
)

ALKALINE_EARTH_HYDROXIDE_DISSOCIATION = ReactionTemplate(
    name="alkaline_earth_hydroxide_dissociation",
    reaction_smarts="[OH1:1][Ca,Sr,Ba;+0:2][OH1:3]"
                    ">>[*+2:2].[OH1-:1].[OH1-:3]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.8,
    conditions={"medium": "aqueous"},
    notes="Ca(OH)2, Sr(OH)2 or Ba(OH)2 -> dication + two hydroxides. All "
          "three are strong bases in what dissolves, and calcium hydroxide "
          "dissolves very little, which the template does not say. "
          "Magnesium hydroxide (weak, insoluble) and beryllium hydroxide "
          "(amphoteric) do not match.",
)

HYDROXIDE_CO2_ABSORPTION = ReactionTemplate(
    name="hydroxide_co2_absorption",
    # The hydroxide oxygen keeps its hydrogen and becomes one of the
    # bicarbonate's hydroxyls; the carbon dioxide's second oxygen takes the
    # charge. `+0` on the hydroxide oxygen or it keeps the minus.
    reaction_smarts="[O:1]=[C:2]=[O:3].[OH-:4]>>[OH1+0:4][C:2](=[O:1])[O-:3]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.8,
    conditions={"medium": "aqueous"},
    notes="Carbon dioxide + hydroxide -> bicarbonate, the first step of "
          "scrubbing CO2 with a strong base. The second step, bicarbonate "
          "to carbonate, is not written, and in excess hydroxide it is the "
          "one that happens. Carbonyl sulfide does not match. The rate and "
          "the CO2 hydration that competes with it are not represented.",
)


# --- petrochemistry: A refinery, from crude fractions to blendstock.
#     Written for tests/test_petrochemistry.py.

# Chain length is the recurring limitation. A refinery feed is a mixture over
# a carbon-number range; a SMARTS matches one motif. Where a template is
# written out atom by atom (dehydrocyclization, alkane_isomerization) it fires
# on that chain length and no other, and the note says which.
#
# `;!R` on the cracking templates is load-bearing: without it the pattern
# matches a cycloalkane, the engine breaks a ring bond, and the two products
# written are one molecule -- see the catalytic_cracking_ring_blind decoy.

STEAM_CRACKING = ReactionTemplate(
    name="steam_cracking",
    # The H2 is created unmapped, as in water_gas_shift: ethane's hydrogens
    # are implicit and cannot be carried across.
    reaction_smarts="[CH3:1][CH3:2]>>[CH2:1]=[CH2:2].[H][H]",
    reaction_class="dehydrogenation",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "~850", "diluent": "steam",
                "residence_time_s": "<1"},
    notes="Ethane to ethene, the ethylene plant's main reaction. Thermal and "
          "radical; the template is the net graph edit only. The coke that "
          "closes a furnace down, and the naphtha feed that gives a product "
          "slate rather than one product, are not represented.",
)

PARAFFIN_DEHYDROGENATION = ReactionTemplate(
    name="paraffin_dehydrogenation",
    reaction_smarts="[CH3:1][CH2;!R:2]>>[CH2:1]=[CH1:2].[H][H]",
    reaction_class="dehydrogenation",
    reversible=True,
    # Hydrogenation of the 1-alkene, arity 2; the H2 the forward step
    # released is consumed back. The ;!R keeps the reverse off ring
    # alkenes the forward rule never made.
    reverse_smarts="[CH2:1]=[CH1:2].[H][H]>>[CH3:1][CH2;!R:2]",
    evidence="literature",
    confidence=0.6,
    conditions={"catalyst": "Pt-Sn or Cr2O3", "temperature_C": "~600"},
    notes="Propane to propene and the rest of the on-purpose olefin route. "
          "Equilibrium-limited and endothermic, neither of which is here. "
          "Fires at any terminal methyl, so a long chain gives the "
          "1-alkene only.",
)

CATALYTIC_CRACKING = ReactionTemplate(
    name="catalytic_cracking",
    # Beta scission: the bond breaks and one hydrogen moves, so an alkene and
    # a shorter alkane come out. Writing two alkanes instead creates hydrogen.
    reaction_smarts="[CH2;!R:1][CH2;!R:2][CH2;!R:3]"
                    ">>[CH1:1]=[CH2:2].[CH3:3]",
    reaction_class="cracking",
    evidence="literature",
    confidence=0.6,
    conditions={"catalyst": "zeolite Y", "reactor": "fluidized riser",
                "temperature_C": "~520"},
    notes="Gas oil to gasoline: one C-C scission per application, every "
          "internal position at once. The carbenium-ion mechanism, the "
          "catalyst's acid sites and its coking and regeneration are absent, "
          "and nothing ranks the cuts by the gasoline they would make.",
)

HYDROCRACKING = ReactionTemplate(
    name="hydrocracking",
    reaction_smarts="[CH2;!R:1][CH2;!R:2].[H:3][H:4]"
                    ">>[CH2:1][H:3].[CH2:2][H:4]",
    reaction_class="cracking",
    evidence="literature",
    confidence=0.6,
    conditions={"catalyst": "bifunctional, metal on acidic support",
                "pressure_bar": "100-200"},
    notes="The same scission with hydrogen added, so both fragments leave "
          "saturated and no olefin is made. Written as the net edit; the "
          "isomerization that accompanies it on a real catalyst is a separate "
          "template here.",
)

NAPHTHENE_DEHYDROGENATION = ReactionTemplate(
    name="naphthene_dehydrogenation",
    reaction_smarts="[CH2:1]1[CH2:2][CH2:3][CH2:4][CH2:5][CH2:6]1"
                    ">>[cH:1]1[cH:2][cH:3][cH:4][cH:5][cH:6]1"
                    ".[H][H].[H][H].[H][H]",
    reaction_class="aromatization",
    evidence="literature",
    confidence=0.7,
    conditions={"catalyst": "Pt on alumina", "temperature_C": "~500"},
    notes="Cyclohexane to benzene, the fastest reaction in a reformer and "
          "where its hydrogen comes from. An unsubstituted six-ring only: a "
          "methylcyclohexane does not match, though in practice it "
          "aromatizes the same way.",
)

DEHYDROCYCLIZATION = ReactionTemplate(
    name="dehydrocyclization",
    reaction_smarts="[CH3:1][CH2:2][CH2:3][CH2:4][CH2:5][CH2:6][CH3:7]"
                    ">>[CH3:1][c:2]1[cH:3][cH:4][cH:5][cH:6][cH:7]1"
                    ".[H][H].[H][H].[H][H].[H][H]",
    reaction_class="aromatization",
    evidence="literature",
    confidence=0.6,
    conditions={"catalyst": "Pt on chlorided alumina", "temperature_C": "~500"},
    notes="n-Heptane to toluene: ring closure and aromatization in one edit, "
          "which is how an octane number is bought. Heptane exactly -- hexane "
          "and octane do not match -- and the ring it closes is written in, "
          "not chosen.",
)

ALKANE_ISOMERIZATION = ReactionTemplate(
    name="alkane_isomerization",
    reaction_smarts="[CH3:1][CH2:2][CH2:3][CH3:4]>>[CH3:1][CH:2]([CH3:3])[CH3:4]",
    reaction_class="isomerization",
    reversible=True,
    # The branched isomer read back to the straight one; every atom is
    # carried. n-Butane both ways, exactly.
    reverse_smarts="[CH3:1][CH:2]([CH3:3])[CH3:4]>>[CH3:1][CH2:2][CH2:3][CH3:4]",
    evidence="literature",
    confidence=0.7,
    conditions={"catalyst": "Pt on chlorided alumina", "temperature_C": "~150"},
    notes="n-Butane to isobutane, the feed for alkylation. An equilibrium "
          "that favours the branched isomer at low temperature; nothing here "
          "says so, and the reverse is not supplied. n-Butane exactly.",
)

REFINERY_ALKYLATION = ReactionTemplate(
    name="refinery_alkylation",
    reaction_smarts="[CH3:1][CH:2]([CH3:3])[CH3:4].[CH2:5]=[C:6]([CH3:7])[CH3:8]"
                    ">>[CH3:1][C:2]([CH3:3])([CH3:4])[CH2:5][CH:6]([CH3:7])[CH3:8]",
    reaction_class="alkylation",
    evidence="literature",
    confidence=0.6,
    conditions={"catalyst": "HF or H2SO4", "temperature_C": "~10"},
    notes="Isobutane + isobutene -> 2,2,4-trimethylpentane, the reference "
          "fuel octane 100 is defined by. The acid is a hazard the template "
          "does not express, and the other trimethylpentanes a real unit "
          "makes are not produced: only this regiochemistry is written.",
)

OLEFIN_DIMERIZATION = ReactionTemplate(
    name="olefin_dimerization",
    reaction_smarts="[CH2:1]=[CH2:2].[CH2:3]=[CH2:4]>>[CH2:1]=[CH:2][CH2:3][CH3:4]",
    reaction_class="oligomerization",
    evidence="literature",
    confidence=0.5,
    conditions={"catalyst": "nickel or titanium complex"},
    notes="Two ethene to 1-butene: the first step of oligomerization, and "
          "one of the two molecules reacts with a copy of itself. Stops at "
          "the dimer; a growing chain and the alpha-olefin distribution it "
          "gives are out of reach, and the 2-butenes that isomerize out of "
          "the product are not here.",
)

MTBE_ETHERIFICATION = ReactionTemplate(
    name="mtbe_etherification",
    reaction_smarts="[CH2:1]=[C:2]([CH3:3])[CH3:4].[CH3:5][OH:6]"
                    ">>[CH3:1][C:2]([CH3:3])([CH3:4])[O:6][CH3:5]",
    reaction_class="etherification",
    reversible=True,
    # Arity 1: the ether disconnects back to isobutene and methanol, which is
    # the cracking an MTBE unit runs when isobutene is what is wanted.
    reverse_smarts="[CH3:1][C:2]([CH3:3])([CH3:4])[O:6][CH3:5]"
                   ">>[CH2:1]=[C:2]([CH3:3])[CH3:4].[CH3:5][OH:6]",
    evidence="literature",
    confidence=0.6,
    conditions={"catalyst": "acidic ion-exchange resin", "temperature_C": "~60"},
    notes="Isobutene + methanol -> MTBE, the oxygenate blended for octane "
          "until groundwater contamination ended that in much of the world. "
          "Markovnikov addition of the alcohol; the acid-resin equilibrium "
          "and the water that kills the resin are not represented.",
)

THIOL_HYDRODESULFURIZATION = ReactionTemplate(
    name="thiol_hydrodesulfurization",
    reaction_smarts="[C:1][SH:2].[H:3][H:4]>>[C:1][H:3].[H:4][S:2][H]",
    reaction_class="hydrogenolysis",
    evidence="literature",
    confidence=0.7,
    conditions={"catalyst": "CoMo or NiMo sulfide", "pressure_bar": "30-100"},
    notes="A mercaptan to the alkane and H2S, the easy end of hydrotreating. "
          "The product's second hydrogen is implicit, so only one of the "
          "two hydride hydrogens is carried across by the mapping. H2S is "
          "acutely toxic; nothing here says so.",
)

THIOPHENE_HYDRODESULFURIZATION = ReactionTemplate(
    name="thiophene_hydrodesulfurization",
    # The four H2 are unmapped reactants: they are needed for the
    # stoichiometry, and the hydrogens they supply end up implicit.
    reaction_smarts="[cH:1]1[cH:2][cH:3][cH:4][s:5]1"
                    ".[H][H].[H][H].[H][H].[H][H]"
                    ">>[CH3:1][CH2:2][CH2:3][CH3:4].[SH2:5]",
    reaction_class="hydrogenolysis",
    evidence="literature",
    confidence=0.6,
    conditions={"catalyst": "CoMo sulfide", "temperature_C": "~340",
                "pressure_bar": "30-100"},
    notes="Thiophene + 4 H2 -> butane + H2S: the hard end, and what a "
          "10 ppm sulfur limit is fought over. Unsubstituted thiophene only; "
          "the substituted dibenzothiophenes that are the real problem do "
          "not match, and the hydrogenation and desulfurization routes "
          "through them are not distinguished.",
)

CLAUS_PROCESS = ReactionTemplate(
    name="claus_process",
    # [SH0:] on the released sulfur: a mapped S with no hydrogen count takes
    # implicit hydrogens and the product is H2S again, not sulfur.
    reaction_smarts="[SH2:1].[SH2:2].[O:3]=[S:4]=[O:5]"
                    ">>[SH0:1].[SH0:2].[SH0:4].[OH2:3].[OH2:5]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"catalyst": "alumina", "temperature_C": "~300"},
    notes="2 H2S + SO2 -> 3 S + 2 H2O, where the sulfur taken out upstream "
          "goes. The thermal stage that burns a third of the H2S to SO2 "
          "comes first and is not here; nor is S8, the sulfur being one atom "
          "per molecule as elsewhere in the library.",
)


# --- fertilizer: ammonia feed gas, the Ostwald step, and the N and P salts.
#     Written for tests/test_fertilizer.py.
#
# Only the steps no other family has. Ammonia itself is `haber_process`, the
# shift is `fischer_tropsch`, sulfuric acid is `contact_process`, and NO to
# nitric acid is `birkeland_eyde`: one name, one template.
#
# A salt comes out as its separate ions, as in `basic_chemistry`. Phosphate
# rock is written as bare PO4(3-), so calcium, the gypsum it forms and
# fluorapatite's fluoride are absent. Potash is mined, not made: no template.

STEAM_METHANE_REFORMING = ReactionTemplate(
    name="steam_methane_reforming",
    # H0 on both product atoms, or methane's and water's hydrogens stay on CO.
    # The H2 is created unmapped, as in water_gas_shift.
    reaction_smarts="[CH4:1].[OH2:2]>>[C-H0:1]#[O+H0:2].[H][H].[H][H].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    notes="CH4 + H2O -> CO + 3 H2. Endothermic equilibrium over nickel at "
    "~800-900 C. The methane burned to heat it is not represented.",
)

AMMONIA_OXIDATION = ReactionTemplate(
    name="ammonia_oxidation",
    # [NH0:] keeps the radical nitrogen from being filled up to HNO, as in
    # birkeland_eyde.
    reaction_smarts="[NH3:1].[NH3:2].[NH3:3].[NH3:4]"
    ".[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10].[O:11]=[O:12].[O:13]=[O:14]"
    ">>[NH0:1]=[O:5].[NH0:2]=[O:6].[NH0:3]=[O:7].[NH0:4]=[O:8]"
    ".[OH2:9].[OH2:10].[OH2:11].[OH2:12].[OH2:13].[OH2:14]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="Ostwald: 4 NH3 + 5 O2 -> 4 NO + 6 H2O. Pt-Rh gauze and a contact "
    "time of milliseconds select NO over N2, which is the stable product. "
    "Neither the catalyst nor the competing route to N2 is represented.",
)

AMMONIUM_NITRATE_FORMATION = ReactionTemplate(
    name="ammonium_nitrate_formation",
    reaction_smarts="[NH3:1].[OH1:2][N+:3](=[O:4])[O-:5]"
    ">>[NH4+:1].[OH0-:2][N+:3](=[O:4])[O-:5]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.8,
    notes="Ions only. The salt is an oxidizer that can detonate, and nothing "
    "here represents that hazard.",
)

AMMONIUM_SULFATE_FORMATION = ReactionTemplate(
    name="ammonium_sulfate_formation",
    reaction_smarts="[NH3:1].[NH3:2].[OH1:3][S:4](=[O:5])(=[O:6])[OH1:7]"
    ">>[NH4+:1].[NH4+:2].[OH0-:3][S:4](=[O:5])(=[O:6])[OH0-:7]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.8,
    notes="Both protons at once; the bisulfate stage is skipped.",
)

AMMONIUM_CARBAMATE_FORMATION = ReactionTemplate(
    name="ammonium_carbamate_formation",
    reaction_smarts="[NH3:1].[NH3:2].[O:3]=[C:4]=[O:5]"
    ">>[NH2:1][C:4](=[O:3])[O-:5].[NH4+:2]",
    reaction_class="addition",
    reversible=True,
    # The pressure let down: the salt falls apart to ammonia and CO2,
    # which is the recycle stream. Arity 2, every atom carried.
    reverse_smarts="[NH2:1][C:4](=[O:3])[O-:5].[NH4+:2]"
                   ">>[NH3:1].[NH3+0:2].[O:3]=[C:4]=[O+0:5]",
    evidence="literature",
    confidence=0.7,
    notes="First step of urea synthesis: fast and exothermic, ~150-200 bar.",
)

CARBAMATE_DEHYDRATION = ReactionTemplate(
    name="carbamate_dehydration",
    # +0 on the nitrogen and the leaving oxygen, or each keeps its ion's charge.
    reaction_smarts="[NH2:1][C:2](=[O:3])[O-:4].[NH4+:5]"
    ">>[NH2:1][C:2](=[O:3])[NH2+0:5].[OH2+0:4]",
    reaction_class="dehydration",
    reversible=True,
    # Hydrolysis of the urea back to the carbamate, arity 2: the water
    # returns. That the plant runs this way to recycle is not here.
    reverse_smarts="[NH2:1][C:2](=[O:3])[NH2+0:5].[OH2+0:4]"
                   ">>[NH2:1][C:2](=[O:3])[O-:4].[NH4+:5]",
    evidence="literature",
    confidence=0.6,
    notes="Second step of urea synthesis: slow, endothermic and incomplete, "
    "so a plant strips and recycles carbamate. Biuret, the by-product that "
    "harms crops, is not represented.",
)

WET_PROCESS_PHOSPHORIC_ACID = ReactionTemplate(
    name="wet_process_phosphoric_acid",
    reaction_smarts="[O-:1][P:2](=[O:3])([O-:4])[O-:5]"
    ".[O-:6][P:7](=[O:8])([O-:9])[O-:10]"
    ".[OH1:11][S:12](=[O:13])(=[O:14])[OH1:15]"
    ".[OH1:16][S:17](=[O:18])(=[O:19])[OH1:20]"
    ".[OH1:21][S:22](=[O:23])(=[O:24])[OH1:25]"
    ">>[OH1+0:1][P:2](=[O:3])([OH1+0:4])[OH1+0:5]"
    ".[OH1+0:6][P:7](=[O:8])([OH1+0:9])[OH1+0:10]"
    ".[OH0-:11][S:12](=[O:13])(=[O:14])[OH0-:15]"
    ".[OH0-:16][S:17](=[O:18])(=[O:19])[OH0-:20]"
    ".[OH0-:21][S:22](=[O:23])(=[O:24])[OH0-:25]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.6,
    notes="Net ionic: 2 PO4(3-) + 3 H2SO4 -> 2 H3PO4 + 3 SO4(2-). The gypsum "
    "that precipitates, and the HF that real rock (fluorapatite) releases, "
    "are absent.",
)

SINGLE_SUPERPHOSPHATE_FORMATION = ReactionTemplate(
    name="single_superphosphate_formation",
    reaction_smarts="[O-:1][P:2](=[O:3])([O-:4])[O-:5]"
    ".[OH1:6][S:7](=[O:8])(=[O:9])[OH1:10]"
    ">>[OH1+0:1][P:2](=[O:3])([OH1+0:4])[O-:5]"
    ".[OH0-:6][S:7](=[O:8])(=[O:9])[OH0-:10]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.6,
    notes="Net ionic: PO4(3-) + H2SO4 -> H2PO4(-) + SO4(2-). The wet process "
    "with less acid; the gypsum stays in the product. Fluoride is absent.",
)

TRIPLE_SUPERPHOSPHATE_FORMATION = ReactionTemplate(
    name="triple_superphosphate_formation",
    reaction_smarts="[O-:1][P:2](=[O:3])([O-:4])[O-:5]"
    ".[OH1:6][P:7](=[O:8])([OH1:9])[OH1:10]"
    ".[OH1:11][P:12](=[O:13])([OH1:14])[OH1:15]"
    ">>[OH1+0:1][P:2](=[O:3])([OH1+0:4])[O-:5]"
    ".[OH0-:6][P:7](=[O:8])([OH1:9])[OH1:10]"
    ".[OH0-:11][P:12](=[O:13])([OH1:14])[OH1:15]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.6,
    notes="Net ionic: PO4(3-) + 2 H3PO4 -> 3 H2PO4(-). Acidulating with "
    "phosphoric acid leaves no gypsum. Fluoride is absent.",
)

MONOAMMONIUM_PHOSPHATE_FORMATION = ReactionTemplate(
    name="monoammonium_phosphate_formation",
    # All three OH are required, so this stops at H2PO4(-).
    reaction_smarts="[NH3:1].[OH1:2][P:3](=[O:4])([OH1:5])[OH1:6]"
    ">>[NH4+:1].[OH0-:2][P:3](=[O:4])([OH1:5])[OH1:6]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.8,
    notes="MAP. The NH3:H3PO4 ratio that decides MAP against DAP is a plant "
    "setting, not something the template weighs.",
)

DIAMMONIUM_PHOSPHATE_FORMATION = ReactionTemplate(
    name="diammonium_phosphate_formation",
    # Written on MAP's anion, so DAP is reached through MAP.
    reaction_smarts="[NH3:1].[OH1:2][P:3](=[O:4])([OH1:5])[O-:6]"
    ">>[NH4+:1].[OH0-:2][P:3](=[O:4])([OH1:5])[O-:6]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.7,
    notes="DAP, from the anion of MAP; its ammonium is a spectator. DAP loses "
    "ammonia on heating, which is not represented.",
)


# --- wood_pyrolysis: what heat does to cellulose, xylan and lignin.
#     Written for tests/test_wood_pyrolysis.py.
#
# Wood has no single graph, so each polymer is stood in for by a fragment:
# cellobiose for cellulose, xylobiose for xylan, one beta-O-4 dimer for
# lignin. The patterns match a linkage, so a longer chain matches too.
#
# Char is bare carbon, [C;X0;H0:] as in `metallurgy`. Real char keeps some
# hydrogen and oxygen. Losing acetyl groups to acetic acid is
# `ester_hydrolysis` in `_STANDARD`: one name, one template.
#
# Where a carbon gains or loses a hydrogen the product states its count. A
# stereocentre keeps the hydrogen it was written with otherwise, which is what
# the furan_closure_aromatic_carbons and lignin_ketone_implicit_hydrogen
# decoys show.

CELLULOSE_TRANSGLYCOSYLATION = ReactionTemplate(
    name="cellulose_transglycosylation",
    # O6 takes the anomeric carbon from the next sugar's oxygen. The CH2OH is
    # required, so xylan, which has none, does not match.
    reaction_smarts="[OH1:1][CH2:2][CH1:3]1[O:4][CH1:5]([O;H0;!R:6][C;R:7])"
    "[CH1:8]([OH1:9])[CH1:10]([OH1:11])[CH1:12]1[O:13]"
    ">>[OH0:1]1[CH2:2][CH1:3]2[O:4][CH1:5]1"
    "[CH1:8]([OH1:9])[CH1:10]([OH1:11])[CH1:12]2[O:13].[OH1:6][C:7]",
    reaction_class="elimination",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "~300-500", "atmosphere": "no oxygen"},
    notes="Cellulose to levoglucosan, the main tar of clean cellulose. The "
    "mechanism is disputed and none is implied. Alkali metals in real wood "
    "ash divert it to char and small molecules; that is not represented.",
)

GLYCOSIDE_HYDROLYSIS = ReactionTemplate(
    name="glycoside_hydrolysis",
    reaction_smarts="[O;R:1][CH1;R:2][O;H0;X2;!R:3][C;R:4].[OH2:5]"
    ">>[O:1][CH1:2][OH1:5].[OH1:3][C:4]",
    reaction_class="hydrolysis",
    evidence="literature",
    confidence=0.6,
    notes="Between two rings only. The anomeric configuration is copied from "
    "the glycoside; the free sugar equilibrates, which is not represented.",
)

PYRANOSE_RING_OPENING = ReactionTemplate(
    name="pyranose_ring_opening",
    # The whole ring is mapped. Written as two fragments it duplicates the
    # rest of the ring: see the pyranose_opening_in_two_fragments decoy.
    reaction_smarts="[OH1:1][CH1:2]1[O:3][C:4][C:5][C:6][C:7]1"
    ">>[O:1]=[CH1:2][C:7][C:6][C:5][C:4][OH1:3]",
    reaction_class="isomerization",
    reversible=True,
    # Ring closure; the whole ring is mapped both ways, every atom carried.
    # An equilibrium that lies towards the ring says nothing about which
    # anomer closes.
    reverse_smarts="[O:1]=[CH1:2][C:7][C:6][C:5][C:4][OH1:3]"
                   ">>[OH1:1][CH1:2]1[O:3][C:4][C:5][C:6][C:7]1",
    evidence="literature",
    confidence=0.6,
    notes="Hemiacetal to open-chain aldehyde, the form the fragmentations "
    "below act on. An equilibrium that lies towards the ring; only the "
    "opening is written. Any six-membered lactol matches, not only a sugar.",
)

SUGAR_RETRO_ALDOL = ReactionTemplate(
    name="sugar_retro_aldol",
    reaction_smarts="[O:1]=[CH1:2][CH1:3]([OH1:4])[CH1:5]([OH1:6])[#6:7]"
    ">>[O:1]=[CH1:2][CH2:3][OH1:4].[O:6]=[CH1:5][#6:7]",
    reaction_class="fragmentation",
    evidence="literature",
    confidence=0.5,
    notes="An aldose loses its first two carbons as glycolaldehyde. Applied "
    "twice, glucose gives three.",
)

PENTOSE_TO_FURFURAL = ReactionTemplate(
    name="pentose_to_furfural",
    # Kekule form, or the ring carbons cannot state their hydrogen count.
    reaction_smarts="[O:1]=[CH1:2][CH1:3]([OH1:4])[CH1:5]([OH1:6])"
    "[CH1:7]([OH1:8])[CH2:9][OH1:10]"
    ">>[O:1]=[CH1:2][CH0:3]1=[CH1:5][CH1:7]=[CH1:9][O:10]1"
    ".[OH2:4].[OH2:6].[OH2:8]",
    reaction_class="dehydration",
    evidence="literature",
    confidence=0.6,
    notes="Xylose to furfural and 3 H2O, overall. The intermediates are "
    "collapsed, and which oxygen ends up in the ring is a choice.",
)

HEXOSE_TO_HMF = ReactionTemplate(
    name="hexose_to_hmf",
    reaction_smarts="[O:1]=[CH1:2][CH1:3]([OH1:4])[CH1:5]([OH1:6])"
    "[CH1:7]([OH1:8])[CH1:9]([OH1:10])[CH2:11][OH1:12]"
    ">>[O:1]=[CH1:2][CH0:3]1=[CH1:5][CH1:7]=[CH0:9]([CH2:11][OH1:12])[O:10]1"
    ".[OH2:4].[OH2:6].[OH2:8]",
    reaction_class="dehydration",
    evidence="literature",
    confidence=0.5,
    notes="Glucose to 5-hydroxymethylfurfural and 3 H2O, overall. The usual "
    "route is by way of fructose, which is not written.",
)

LEVOGLUCOSAN_CHARRING = ReactionTemplate(
    name="levoglucosan_charring",
    reaction_smarts="[CH2:1]1[O:2][CH1:3]2[O:4][CH1:5]1"
    "[CH1:6]([OH1:7])[CH1:8]([OH1:9])[CH1:10]2[OH1:11]"
    ">>[CH0:1].[CH0:3].[CH0:5].[CH0:6].[CH0:8].[CH0:10]"
    ".[OH2:2].[OH2:4].[OH2:7].[OH2:9].[OH2:11]",
    reaction_class="decomposition",
    evidence="literature",
    confidence=0.4,
    notes="C6H10O5 -> 6 C + 5 H2O: the stoichiometric limit, not a yield. "
    "Real pyrolysis leaves a fraction of this carbon, as aromatic sheets "
    "rather than separate atoms.",
)

LIGNIN_BETA_ETHER_CLEAVAGE = ReactionTemplate(
    name="lignin_beta_ether_cleavage",
    # H0 on the new carbonyl carbon and H2 on its neighbour: the hydrogen
    # moves from one to the other, so no hydrogen donor is needed.
    reaction_smarts="[c:1][CH1:2]([OH1:3])[CH1:4]([CH2:5][OH1:6])[O;H0:7][c:8]"
    ">>[c:1][CH0:2](=[O:3])[CH2:4][CH2:5][OH1:6].[OH1:7][c:8]",
    reaction_class="fragmentation",
    evidence="literature",
    confidence=0.5,
    notes="Beta-O-4, the commonest linkage in lignin, to a phenol and an aryl "
    "ketone. Radical products, recombination to char, and the other "
    "linkages are not represented.",
)

METHOXYARENE_DEMETHYLATION = ReactionTemplate(
    name="methoxyarene_demethylation",
    reaction_smarts="[c:1][O:2][CH3:3].[H][H]>>[c:1][OH1:2].[CH4:3]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.5,
    notes="Guaiacol to catechol and methane. H2 stands in for the hydrogen "
    "that radicals take from the surrounding tar.",
)

METHOXYARENE_DEMETHOXYLATION = ReactionTemplate(
    name="methoxyarene_demethoxylation",
    reaction_smarts="[c:1][O:2][CH3:3].[H][H]>>[cH1:1].[OH1:2][CH3:3]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.4,
    notes="Guaiacol to phenol and methanol. Competes with demethylation, and "
    "H2 is the same stand-in. Much of the methanol in wood distillate comes "
    "from hemicellulose and pectin instead, which is not represented.",
)

ACETIC_ACID_KETONIZATION = ReactionTemplate(
    name="acetic_acid_ketonization",
    reaction_smarts="[CH3:1][C:2](=[O:3])[OH1:4].[CH3:5][C:6](=[O:7])[OH1:8]"
    ">>[CH3:1][C:2](=[O:3])[CH3:5].[O:7]=[C:6]=[O:8].[OH2:4]",
    reaction_class="condensation",
    evidence="literature",
    confidence=0.5,
    notes="2 CH3COOH -> acetone + CO2 + H2O, over an oxide or by heating the "
    "calcium salt, as wood distillers did. Neither is represented.",
)

ALDEHYDE_DECARBONYLATION = ReactionTemplate(
    name="aldehyde_decarbonylation",
    reaction_smarts="[#6:1][CH1:2]=[O:3]>>[#6:1].[C-H0:2]#[O+H0:3]",
    reaction_class="fragmentation",
    evidence="literature",
    confidence=0.4,
    notes="RCHO -> RH + CO, one source of CO in pyrolysis gas: furfural gives "
    "furan. Hot vapour-phase cracking; any aldehyde matches.",
)


# --- syngas: making CO and H2 from char and methane, and methanol from them.
#     Written for tests/test_syngas.py.
#
# Only the steps no other family has. The shift, methanation and chain growth
# are `fischer_tropsch`, Boudouard is `metallurgy`, and steam reforming is
# `fertilizer`.
#
# Carbon is [C;X0;H0:]: a bare C in SMARTS also matches methane.

CARBON_STEAM_GASIFICATION = ReactionTemplate(
    name="carbon_steam_gasification",
    # The H2 is created unmapped, as in water_gas_shift.
    reaction_smarts="[C;X0;H0:1].[OH2:2]>>[C-H0:1]#[O+H0:2].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": ">700"},
    notes="C + H2O -> CO + H2, water gas. Endothermic; the char burned to "
    "heat it is not represented.",
)

CARBON_HYDROGASIFICATION = ReactionTemplate(
    name="carbon_hydrogasification",
    reaction_smarts="[C;X0;H0:1].[H:2][H:3].[H:4][H:5]>>[C:1]([H:2])([H:3])([H:4])[H:5]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.5,
    notes="C + 2 H2 -> CH4. Slow, and favoured by pressure.",
)

CARBON_PARTIAL_OXIDATION = ReactionTemplate(
    name="carbon_partial_oxidation",
    reaction_smarts="[C;X0;H0:1].[C;X0;H0:2].[O:3]=[O:4]>>[C-:1]#[O+:3].[C-:2]#[O+:4]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="2 C + O2 -> 2 CO. Exothermic. Fed with air, the nitrogen dilutes "
    "the gas; that is not represented.",
)

CARBON_COMBUSTION = ReactionTemplate(
    name="carbon_combustion",
    reaction_smarts="[C;X0;H0:1].[O:2]=[O:3]>>[O:2]=[C:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    # Disconnection: CO2 back to carbon and oxygen. A true plan for making
    # CO2 and a useless one for anything else, which no field here records.
    disconnection_smarts="[O:2]=[C:1]=[O:3]>>[C;X0;H0:1].[O:2]=[O:3]",
    notes="C + O2 -> CO2. Supplies a gasifier's heat and competes with "
    "partial oxidation; the oxygen supply that decides is not weighed.",
)

METHANE_DRY_REFORMING = ReactionTemplate(
    name="methane_dry_reforming",
    # H0 on methane's carbon, or its hydrogens stay on CO.
    reaction_smarts="[CH4:1].[O:2]=[C:3]=[O:4]"
    ">>[C-H0:1]#[O+:2].[C-:3]#[O+:4].[H][H].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.5,
    notes="CH4 + CO2 -> 2 CO + 2 H2. Endothermic, over nickel, which cokes; "
    "the coking is not represented.",
)

METHANE_PARTIAL_OXIDATION = ReactionTemplate(
    name="methane_partial_oxidation",
    reaction_smarts="[CH4:1].[CH4:2].[O:3]=[O:4]"
    ">>[C-H0:1]#[O+:3].[C-H0:2]#[O+:4].[H][H].[H][H].[H][H].[H][H]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.5,
    notes="2 CH4 + O2 -> 2 CO + 4 H2, overall. Full combustion competes and is "
    "`methane_combustion`.",
)

REVERSE_WATER_GAS_SHIFT = ReactionTemplate(
    name="reverse_water_gas_shift",
    reaction_smarts="[O:1]=[C:2]=[O:3].[H][H]>>[C-:2]#[O+:1].[OH2:3]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.5,
    notes="CO2 + H2 -> CO + H2O, `water_gas_shift` backwards. Favoured hot; "
    "where the equilibrium lies is not represented.",
)

METHANOL_SYNTHESIS = ReactionTemplate(
    name="methanol_synthesis",
    # +0 on both atoms, as in fischer_tropsch_n1.
    reaction_smarts="[C-:1]#[O+:2].[H:3][H:4].[H:5][H:6]"
    ">>[C+0:1]([H:3])([H:4])([H:5])[O+0:2][H:6]",
    reaction_class="reduction",
    reversible=True,
    # Methanol decomposition, arity 1; the H2 molecules are created
    # unmapped, as the hydrogens of a CH3 cannot be mapped back. The
    # low per-pass conversion is the equilibrium this rule claims.
    reverse_smarts="[CH3:1][OH:2]>>[C-:1]#[O+:2].[H][H].[H][H]",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "~200-300", "pressure_bar": "~50-100"},
    notes="CO + 2 H2 -> CH3OH, overall. Over Cu/ZnO the carbon comes mostly "
    "from CO2, by a route this does not show. Conversion per pass is low.",
)


# --- rare_earths: Ore to separated metal, and the +2 and +4 reagents.
#     Written for tests/test_rare_earths.py.
#
# Oxides, hydroxides and halides are one covalent formula unit, as in
# metallurgy; salts that go in as ions stay ions. Each template lists the
# elements it is written for, so cerium's +4 and the +2 of samarium, europium,
# thulium and ytterbium are exceptions a curator wrote, not ones the engine
# derives. Promethium is left out: it is radioactive and not mined.

#: Sc, Y and the lanthanides but Pm, as SMARTS atomic numbers.
_RARE_EARTH = "#21,#39,#57,#58,#59,#60,#62,#63,#64,#65,#66,#67,#68,#69,#70,#71"
#: Those whose oxalate burns to M2O3 in air. Ce, Pr and Tb give CeO2, Pr6O11
#: and Tb4O7 instead.
_SESQUIOXIDE_FORMER = "#21,#39,#57,#60,#62,#63,#64,#66,#67,#68,#69,#70,#71"
#: Those calcium takes from the fluoride to the metal. Sm, Eu and Yb stop at
#: the difluoride; Tm is volatile and made with lanthanum, as they are.
_CALCIUM_REDUCIBLE = "#21,#39,#57,#58,#59,#60,#64,#65,#66,#67,#68,#71"
#: All but Eu, which can stop at Eu(OH)2, and Sc, which passivates.
_WATER_REACTIVE = "#39,#57,#58,#59,#60,#62,#64,#65,#66,#67,#68,#69,#70,#71"

BASTNASITE_ROASTING = ReactionTemplate(
    name="bastnasite_roasting",
    reaction_smarts=f"[{_RARE_EARTH};+3:1].[F-:2].[O-:3][C:4](=[O:5])[O-:6]"
    ">>[O+0:3]=[*+0:1][F+0:2].[O:5]=[C:4]=[O+0:6]",
    reaction_class="decomposition",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "~400-600"},
    notes="LnFCO3 -> LnOF + CO2. The mineral is given as three ions. Roasted "
    "in air its cerium also goes to +4, which is not represented.",
)

RARE_EARTH_HYDROXIDE_PRECIPITATION = ReactionTemplate(
    name="rare_earth_hydroxide_precipitation",
    reaction_smarts=f"[{_RARE_EARTH};+3:1].[OH1-:2].[OH1-:3].[OH1-:4]"
    ">>[OH1+0:2][*+0:1]([OH1+0:3])[OH1+0:4]",
    reaction_class="precipitation",
    evidence="literature",
    confidence=0.7,
    # Disconnection: the hydroxide back to the aquo ion and three
    # hydroxides, which is how a rare earth is taken out of solution. The
    # solid is a lattice; this is one formula unit of it, and neither
    # direction carries the temperature.
    disconnection_smarts="[OH1+0:2][*+0:1]([OH1+0:3])[OH1+0:4]"
                          ">>[#21,#39,#57,#58,#59,#60,#62,#63,#64,#65,#66,#67,#68,#69,#70,#71;+3:1].[OH1-:2].[OH1-:3].[OH1-:4]",
    notes="Ln3+ + 3 OH- -> Ln(OH)3. Also the net change when monazite is "
    "cracked with hot NaOH, its phosphate a spectator. The thorium that "
    "monazite carries, and its radioactivity, are not represented.",
)

CERIUM_AIR_OXIDATION = ReactionTemplate(
    name="cerium_air_oxidation",
    reaction_smarts="[OH1:1][Ce+0:2]([OH1:3])[OH1:4].[OH1:5][Ce+0:6]([OH1:7])[OH1:8]"
    ".[OH1:9][Ce+0:10]([OH1:11])[OH1:12].[OH1:13][Ce+0:14]([OH1:15])[OH1:16]"
    ".[O:17]=[O:18]"
    ">>[OH0:1]=[Ce:2]=[OH0:3].[OH0:5]=[Ce:6]=[OH0:7]"
    ".[OH0:9]=[Ce:10]=[OH0:11].[OH0:13]=[Ce:14]=[OH0:15]"
    ".[OH2:4].[OH2:8].[OH2:12].[OH2:16].[OH2:17].[OH2:18]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="4 Ce(OH)3 + O2 -> 4 CeO2 + 6 H2O. Takes cerium out of the mixture, "
    "since dilute acid redissolves the +3 hydroxides and not CeO2. That "
    "solubility difference is not represented, nor is hydrated CeO2. Which "
    "oxygens end up in the water is a mapping choice.",
)

EUROPIUM_ZINC_REDUCTION = ReactionTemplate(
    name="europium_zinc_reduction",
    reaction_smarts="[Eu+3:1].[Eu+3:2].[Zn+0;X0:3]>>[Eu+2:1].[Eu+2:2].[Zn+2:3]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    conditions={"medium": "aqueous, acidic, deaerated"},
    notes="2 Eu3+ + Zn -> 2 Eu2+ + Zn2+. Eu2+ then precipitates as EuSO4, "
    "which is what separates it; that step is only ions here.",
)

RARE_EARTH_SOLVENT_EXTRACTION = ReactionTemplate(
    name="rare_earth_solvent_extraction",
    # Two ester oxygens on each phosphorus: a dialkyl phosphoric acid, D2EHPA
    # in practice, and not phosphoric acid itself.
    reaction_smarts=f"[{_RARE_EARTH};+3:1]"
    ".[OH1:2][P:3](=[O:4])([O:5][C:6])[O:7][C:8]"
    ".[OH1:9][P:10](=[O:11])([O:12][C:13])[O:14][C:15]"
    ".[OH1:16][P:17](=[O:18])([O:19][C:20])[O:21][C:22]"
    ">>[*+0:1]([OH0:2][P:3](=[O:4])([O:5][C:6])[O:7][C:8])"
    "([OH0:9][P:10](=[O:11])([O:12][C:13])[O:14][C:15])"
    "[OH0:16][P:17](=[O:18])([O:19][C:20])[O:21][C:22].[H+].[H+].[H+]",
    reaction_class="complexation",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "aqueous acid against kerosene"},
    notes="Ln3+ + 3 HA -> LnA3 + 3 H+. The extractant is written as a monomer; "
    "in kerosene it is a dimer. Neighbouring elements separate by a small "
    "factor per stage, so a plant runs many stages; the template treats every "
    "element alike.",
)

RARE_EARTH_OXALATE_CALCINATION = ReactionTemplate(
    name="rare_earth_oxalate_calcination",
    reaction_smarts=f"[{_SESQUIOXIDE_FORMER};+3:1].[{_SESQUIOXIDE_FORMER};+3:2]"
    ".[O-:3][C:4](=[O:5])[C:6](=[O:7])[O-:8]"
    ".[O-:9][C:10](=[O:11])[C:12](=[O:13])[O-:14]"
    ".[O-:15][C:16](=[O:17])[C:18](=[O:19])[O-:20]"
    ">>[O+0:3]=[*+0:1][O+0:9][*+0:2]=[O+0:15]"
    ".[C-:4]#[O+:5].[C-:10]#[O+:11].[C-:16]#[O+:17]"
    ".[O:7]=[C:6]=[O+0:8].[O:13]=[C:12]=[O+0:14].[O:19]=[C:18]=[O+0:20]",
    reaction_class="decomposition",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "~800-1000"},
    notes="Ln2(C2O4)3 -> Ln2O3 + 3 CO + 3 CO2, overall. The oxalate is given "
    "as ions, without its water; the carbonate stages are collapsed, and in "
    "air the CO burns.",
)

RARE_EARTH_OXIDE_FLUORINATION = ReactionTemplate(
    name="rare_earth_oxide_fluorination",
    reaction_smarts=f"[O:1]=[{_RARE_EARTH};+0:2][O:3][{_RARE_EARTH};+0:4]=[O:5]"
    ".[FH1:6].[FH1:7].[FH1:8].[FH1:9].[FH1:10].[FH1:11]"
    ">>[FH0:6][*:2]([FH0:7])[FH0:8].[FH0:9][*:4]([FH0:10])[FH0:11]"
    ".[OH2:1].[OH2:3].[OH2:5]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "~700"},
    notes="Ln2O3 + 6 HF -> 2 LnF3 + 3 H2O. HF is acutely toxic and corrosive, "
    "which the template does not express.",
)

CALCIOTHERMIC_REDUCTION = ReactionTemplate(
    name="calciothermic_reduction",
    reaction_smarts=f"[F:1][{_CALCIUM_REDUCIBLE};+0:2]([F:3])[F:4]"
    f".[F:5][{_CALCIUM_REDUCIBLE};+0:6]([F:7])[F:8]"
    ".[Ca+0;X0:9].[Ca+0;X0:10].[Ca+0;X0:11]"
    ">>[*H0:2].[*H0:6].[F:1][Ca:9][F:3].[F:4][Ca:10][F:5].[F:7][Ca:11][F:8]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.6,
    conditions={"atmosphere": "argon", "temperature_C": "~1000-1500"},
    notes="2 LnF3 + 3 Ca -> 2 Ln + 3 CaF2. Not written for Sm, Eu or Yb, which "
    "stop at LnF2. Most neodymium is made by fluoride-melt electrolysis "
    "instead. Which fluorides pair up is a mapping choice.",
)

LANTHANOTHERMIC_REDUCTION = ReactionTemplate(
    name="lanthanothermic_reduction",
    reaction_smarts="[O:1]=[Sm,Eu,Tm,Yb;+0:2][O:3][Sm,Eu,Tm,Yb;+0:4]=[O:5]"
    ".[La+0;X0:6].[La+0;X0:7]"
    ">>[*H0:2].[*H0:4].[O:1]=[La:6][O:3][La:7]=[O:5]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"atmosphere": "vacuum", "temperature_C": "~1200-1600"},
    notes="Ln2O3 + 2 La -> 2 Ln + La2O3. Runs because the product metal "
    "distils away from lanthanum; volatility is not represented.",
)

RARE_EARTH_METAL_HYDROLYSIS = ReactionTemplate(
    name="rare_earth_metal_hydrolysis",
    # Each water keeps one H; the other six are the unmapped H2, as in
    # water_gas_shift.
    reaction_smarts=f"[{_WATER_REACTIVE};+0;X0:1].[{_WATER_REACTIVE};+0;X0:2]"
    ".[OH2:3].[OH2:4].[OH2:5].[OH2:6].[OH2:7].[OH2:8]"
    ">>[OH1:3][*:1]([OH1:4])[OH1:5].[OH1:6][*:2]([OH1:7])[OH1:8]"
    ".[H][H].[H][H].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    notes="2 Ln + 6 H2O -> 2 Ln(OH)3 + 3 H2. Fast for lanthanum, slow for the "
    "heavy ones, which the template does not tell apart. Europium, which can "
    "give Eu(OH)2, and scandium, which passivates, are left out.",
)

RARE_EARTH_EDTA_COMPLEXATION = ReactionTemplate(
    name="rare_earth_edta_complexation",
    reaction_smarts=f"[{_RARE_EARTH};+3:1]"
    ".[O-:2][C:3](=[O:4])[CH2:5][N:6]([CH2:7][C:8](=[O:9])[O-:10])"
    "[CH2:11][CH2:12][N:13]([CH2:14][C:15](=[O:16])[O-:17])"
    "[CH2:18][C:19](=[O:20])[O-:21]"
    ">>[*-1:1]12345[O+0:2][C:3](=[O:4])[CH2:5][N:6]->1"
    "([CH2:7][C:8](=[O:9])[O+0:10]2)"
    "[CH2:11][CH2:12][N:13]->3([CH2:14][C:15](=[O:16])[O+0:17]4)"
    "[CH2:18][C:19](=[O:20])[O+0:21]5",
    reaction_class="complexation",
    evidence="literature",
    confidence=0.7,
    notes="Ln3+ + EDTA(4-) -> [Ln(EDTA)]-. The two or three waters that fill "
    "the metal's remaining sites are absent. Stability rises from La to Lu, "
    "which ion-exchange separation used; the template does not rank them.",
)

SAMARIUM_DIIODIDE_FORMATION = ReactionTemplate(
    name="samarium_diiodide_formation",
    reaction_smarts="[Sm+0;X0:1].[I:2][CH2:3][CH2:4][I:5]"
    ">>[I:2][Sm:1][I:5].[CH2:3]=[CH2:4]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    conditions={"solvent": "THF", "atmosphere": "inert"},
    notes="Kagan's reagent: Sm + ICH2CH2I -> SmI2 + C2H4. The THF bound to "
    "samarium is absent.",
)

SAMARIUM_PINACOL_COUPLING = ReactionTemplate(
    name="samarium_pinacol_coupling",
    # Carbon or hydrogen only on the carbonyl: no esters, acids or amides.
    reaction_smarts="[CX3;$([CH1][#6]),$([CH0]([#6])[#6]):1]=[O:2]"
    ".[CX3;$([CH1][#6]),$([CH0]([#6])[#6]):3]=[O:4]"
    ".[I:5][Sm+0;X2:6][I:7].[I:8][Sm+0;X2:9][I:10].[OH2:11].[OH2:12]"
    ">>[C:1]([OH1:2])[C:3][OH1:4]"
    ".[I:5][Sm:6]([I:7])[OH1:11].[I:8][Sm:9]([I:10])[OH1:12]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.5,
    conditions={"solvent": "THF"},
    notes="2 R2C=O + 2 SmI2 + 2 H2O -> vicinal diol + 2 SmI2(OH), work-up "
    "included. The ketyl radical is collapsed, simple reduction to the "
    "alcohol competes, and the diol's stereochemistry is unspecified.",
)

CERIMETRIC_IRON_OXIDATION = ReactionTemplate(
    name="cerimetric_iron_oxidation",
    reaction_smarts="[Ce+4:1].[Fe+2:2]>>[Ce+3:1].[Fe+3:2]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    conditions={"medium": "aqueous, acidic"},
    notes="Ce4+ + Fe2+ -> Ce3+ + Fe3+, the cerimetric titration. The anions "
    "that set cerium's potential are left out.",
)

CERIC_HYDROQUINONE_OXIDATION = ReactionTemplate(
    name="ceric_hydroquinone_oxidation",
    reaction_smarts="[OH1:1][c:2]1[c:3][c:4][c:5]([OH1:6])[c:7][c:8]1.[Ce+4:9].[Ce+4:10]"
    ">>[OH0:1]=[C:2]1[C:3]=[C:4][C:5](=[OH0:6])[C:7]=[C:8]1"
    ".[Ce+3:9].[Ce+3:10].[H+].[H+]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    notes="Hydroquinone + 2 Ce4+ -> quinone + 2 Ce3+ + 2 H+. In practice ceric "
    "ammonium nitrate; its nitrates and ammonium are spectators.",
)

LUCHE_REDUCTION = ReactionTemplate(
    name="luche_reduction",
    reaction_smarts="[C:1]=[C:2][CH0:3](=[O:4])[#6:5].[BH4-:6].[OH2:7]"
    ">>[C:1]=[C:2][CH1:3]([OH1:4])[#6:5].[BH3-:6][OH1:7]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.6,
    conditions={"additive": "CeCl3", "solvent": "methanol"},
    notes="1,2-reduction of an enone. Cerium(III) is what turns borohydride "
    "from 1,4 to 1,2, and it is in the conditions only. One hydride of four "
    "is used, water stands in for methanol, and no stereochemistry is set.",
)


# --- hydrogen: where H2 comes from besides reforming, how it is carried,
#     and what it gives its electrons to.
#     Written for tests/test_hydrogen.py.
#
# The reforming routes are elsewhere -- `steam_methane_reforming` in
# `fertilizer`, `carbon_steam_gasification` and `methane_partial_oxidation` in
# `syngas`, `water_electrolysis` in `electrolysis`, `brine_electrolysis` in
# `chlor_alkali` -- and are not repeated here. What this family adds is the
# carrier: a store charged with hydrogen, kept, and discharged on demand.
#
# Hydrogen's oxidation state is the thread through it. Bonded to a metal or to
# boron it is the hydride, H(-1); bonded to oxygen or nitrogen it is H(+1); as
# H2 it is H(0). So a store releases its gas either by oxidation (the metal
# hydride giving up its hydride) or by letting a hydridic and a protic hydrogen
# meet, and `oxidation.py` tells the two apart without being told which is
# which. See `tests/test_hydrogen.py`.
#
# H2 is written `[H][H]` throughout: the hydrogens have to be graph nodes to
# be mapped. Where a product's hydrogens are implicit -- MgH2, methane,
# water -- they cannot be mapped across and the H2 is created unmapped, as in
# `ammonia_decomposition`.

METHANE_PYROLYSIS = ReactionTemplate(
    name="methane_pyrolysis",
    reaction_smarts="[CH4:1]>>[C;X0;H0:1].[H][H].[H][H]",
    reaction_class="decomposition",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": ">1000"},
    notes="CH4 -> C + 2 H2. Hydrogen with the carbon taken as a solid rather "
    "than as CO2, which is why it is pursued. The carbon is one bare atom "
    "here and in practice is a fouling deposit on the reactor; the exact "
    "reverse, C + 2 H2 -> CH4, is `carbon_hydrogasification` in `syngas`.",
)

SODIUM_WATER_HYDROGEN = ReactionTemplate(
    name="sodium_water_hydrogen",
    reaction_smarts="[Na+0;X0:1].[Na+0;X0:2].[OH2:3].[OH2:4]"
    ">>[Na+:1].[Na+:2].[OH1-:3].[OH1-:4].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    notes="2 Na + 2 H2O -> 2 NaOH + H2. A demonstration, not a source: the "
    "sodium costs more energy to win than the hydrogen carries. The reaction "
    "ignites the gas it makes, which is not represented, and the template "
    "fires on sodium alone -- the rest of group 1 is not written in.",
)

ALUMINIUM_CAUSTIC_HYDROLYSIS = ReactionTemplate(
    name="aluminium_caustic_hydrolysis",
    # Six waters, two hydroxides: the hydroxide is a catalyst on paper but is
    # written as a reactant because the aluminate keeps it.
    reaction_smarts="[Al+0;X0:1].[Al+0;X0:2].[OH1-:3].[OH1-:4]"
    ".[OH2:5].[OH2:6].[OH2:7].[OH2:8].[OH2:9].[OH2:10]"
    ">>[Al-:1]([OH1+0:3])([OH1+0:5])([OH1+0:6])[OH1+0:7]"
    ".[Al-:2]([OH1+0:4])([OH1+0:8])([OH1+0:9])[OH1+0:10]"
    ".[H][H].[H][H].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"medium": "aqueous NaOH"},
    notes="2 Al + 2 OH- + 6 H2O -> 2 [Al(OH)4]- + 3 H2. Hydrogen on demand "
    "from a solid that is safe to carry. The oxide skin that otherwise stops "
    "it, and that the caustic strips, is not represented.",
)

MAGNESIUM_HYDRIDE_FORMATION = ReactionTemplate(
    name="magnesium_hydride_formation",
    reaction_smarts="[Mg+0;X0:1].[H:2][H:3]>>[H:2][Mg:1][H:3]",
    reaction_class="synthesis",
    reversible=True,
    # The store read the other way. MgH2's hydrogens are implicit, so they
    # cannot be mapped back and the H2 is created unmapped.
    reverse_smarts="[MgH2:1]>>[Mg+0;H0:1].[H][H]",
    evidence="literature",
    confidence=0.7,
    conditions={"temperature_C": "~300-400", "pressure_atm": "~10-100"},
    notes="Mg + H2 -> MgH2, charging the store. 7.6% hydrogen by mass, the "
    "reason it is studied; the slow kinetics and the catalysts used against "
    "them are the reason it is not used, and are not represented.",
)

MAGNESIUM_HYDRIDE_RELEASE = ReactionTemplate(
    name="magnesium_hydride_release",
    reaction_smarts="[MgH2:1]>>[Mg+0;H0:1].[H][H]",
    reaction_class="decomposition",
    evidence="literature",
    confidence=0.7,
    conditions={"temperature_C": "~300"},
    notes="MgH2 -> Mg + H2, discharging it. The same equilibrium as "
    "`magnesium_hydride_formation` read right to left, shipped forwards "
    "because `predict` runs forwards. About 75 kJ/mol of heat has to be put "
    "in, which is what makes the store hard to use and is not represented.",
)

CALCIUM_HYDRIDE_HYDROLYSIS = ReactionTemplate(
    name="calcium_hydride_hydrolysis",
    # CaH2's hydrogens are implicit and the released H2 is created unmapped,
    # so the template cannot say which hydrogen came from where. The
    # bookkeeping still does: see tests/test_hydrogen.py.
    reaction_smarts="[CaH2:1].[OH2:2].[OH2:3]"
    ">>[OH1:2][Ca:1][OH1:3].[H][H].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    notes="CaH2 + 2 H2O -> Ca(OH)2 + 2 H2. Each H2 is one hydride and one "
    "proton, so half the gas comes from the water. Sold as a drying agent "
    "and used to fill balloons; irreversible, so it is a one-shot store.",
)

BOROHYDRIDE_HYDROLYSIS = ReactionTemplate(
    name="borohydride_hydrolysis",
    reaction_smarts="[BH4-:1].[OH2:2].[OH2:3]"
    ">>[O:2]=[B-1:1]=[O:3].[H][H].[H][H].[H][H].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"catalyst": "Ru or Co", "medium": "aqueous, stabilized by base"},
    notes="BH4- + 2 H2O -> BO2- + 4 H2. Again half the gas is the water's. "
    "The metaborate is written bare; in water it is hydrated and the real "
    "product is a borate mixture. Regenerating BH4- from it is the step that "
    "keeps this off vehicles, and is not represented.",
)

AMMONIA_BORANE_DEHYDROGENATION = ReactionTemplate(
    name="ammonia_borane_dehydrogenation",
    # The zwitterion is how RDKit will take it: H3N+-B-H3. Aminoborane needs
    # the same charge separation, N having four bonds.
    reaction_smarts="[NH3+:1][BH3-:2]>>[NH2+:1]=[BH2-:2].[H][H]",
    reaction_class="decomposition",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "~100"},
    notes="NH3BH3 -> NH2BH2 + H2, the first of three releases; 19.6% hydrogen "
    "by mass counting all three. The protic N-H and the hydridic B-H leave "
    "together, which is the accepted mechanism and what the oxidation states "
    "show. The aminoborane in fact oligomerizes rather than standing alone, "
    "and the borazine and polymer that follow are not represented.",
)

TOLUENE_HYDROGENATION = ReactionTemplate(
    name="toluene_hydrogenation",
    # A substituted ring: the aromatic carbon with no hydrogen is what keeps
    # this off benzene, whose hydrogenation is not a carrier. Unsubstituted
    # cyclohexane to benzene is `naphthene_dehydrogenation` in
    # `petrochemistry`, written for the reformer rather than for a store.
    reaction_smarts="[cH0:1]1[cH:2][cH:3][cH:4][cH:5][cH:6]1"
    ".[H:7][H:8].[H:9][H:10].[H:11][H:12]"
    ">>[CH1:1]1[CH2:2][CH2:3][CH2:4][CH2:5][CH2:6]1",
    reaction_class="reduction",
    reversible=True,
    reverse_smarts="[CH1:1]1[CH2:2][CH2:3][CH2:4][CH2:5][CH2:6]1"
    ">>[c:1]1[cH:2][cH:3][cH:4][cH:5][cH:6]1.[H][H].[H][H].[H][H]",
    evidence="literature",
    confidence=0.7,
    conditions={"catalyst": "Ni or Ru", "pressure_atm": "~10-50"},
    notes="Toluene + 3 H2 -> methylcyclohexane, charging a liquid organic "
    "carrier that ships in an oil tanker. 6.2% hydrogen by mass. The twelve "
    "mapped hydrogens go onto the ring; which carbon each lands on is a "
    "mapping choice, and no stereochemistry is set.",
)

METHYLCYCLOHEXANE_DEHYDROGENATION = ReactionTemplate(
    name="methylcyclohexane_dehydrogenation",
    reaction_smarts="[CH1:1]1[CH2:2][CH2:3][CH2:4][CH2:5][CH2:6]1"
    ">>[c:1]1[cH:2][cH:3][cH:4][cH:5][cH:6]1.[H][H].[H][H].[H][H]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    conditions={"catalyst": "Pt/Al2O3", "temperature_C": "~300-400"},
    notes="Methylcyclohexane -> toluene + 3 H2, discharging the carrier where "
    "the hydrogen is wanted. Endothermic, about 205 kJ/mol, so the heat to "
    "run it comes off the hydrogen it releases; that cost is not represented.",
)

CO2_HYDROGENATION_TO_FORMIC_ACID = ReactionTemplate(
    name="co2_hydrogenation_to_formic_acid",
    reaction_smarts="[O:1]=[C:2]=[O:3].[H:4][H:5]>>[OH1:1][CH1:2]=[O:3]",
    reaction_class="reduction",
    reversible=True,
    reverse_smarts="[OH1:1][CH1:2]=[O:3]>>[O:1]=[C:2]=[O:3].[H][H]",
    evidence="literature",
    confidence=0.6,
    conditions={"catalyst": "Ru or Ir", "medium": "aqueous base"},
    notes="CO2 + H2 -> HCOOH. The thermodynamics only work with the acid "
    "taken off as formate by a base, which is in the conditions and not in "
    "the template. 4.4% hydrogen by mass, and liquid at room temperature.",
)

FORMIC_ACID_DEHYDROGENATION = ReactionTemplate(
    name="formic_acid_dehydrogenation",
    reaction_smarts="[OH1:1][CH1:2]=[O:3]>>[O:1]=[C:2]=[O:3].[H][H]",
    reaction_class="decomposition",
    evidence="literature",
    confidence=0.7,
    conditions={"catalyst": "Ru, Ir or Pd"},
    notes="HCOOH -> CO2 + H2, the carrier discharged. Dehydration to CO + "
    "H2O competes and poisons a fuel cell with the CO; which of the two runs "
    "is the catalyst's doing, and neither the competition nor the catalyst "
    "is represented.",
)

HYDROGEN_OXIDATION = ReactionTemplate(
    name="hydrogen_oxidation",
    reaction_smarts="[H:1][H:2].[H:3][H:4].[O:5]=[O:6]"
    ">>[H:1][O:5][H:2].[H:3][O:6][H:4]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.9,
    notes="2 H2 + O2 -> 2 H2O, where the hydrogen is finally spent. The same "
    "equation covers the flame and the fuel cell: -242 kJ/mol either way, and "
    "nothing here says which, or at what efficiency, or that a cell needs "
    "platinum and a membrane. Which oxygen each pair of hydrogens joins is a "
    "mapping choice.",
)

DEUTERIUM_COMBUSTION = ReactionTemplate(
    name="deuterium_combustion",
    reaction_smarts="[2H:1][2H:2].[2H:3][2H:4].[O:5]=[O:6]"
    ">>[2H:1][O:5][2H:2].[2H:3][O:6][2H:4]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.9,
    notes="2 D2 + O2 -> 2 D2O. hydrogen_oxidation already gives the same "
    "products from D2, since it names H and RDKit matches D for it; this "
    "template names the isotope, so it fires for D2 only and a library that "
    "holds both reports the one reaction twice. Flame or fuel cell, as for "
    "hydrogen_oxidation, and no isotope effect on rate or enthalpy is "
    "represented. Not a nuclear reaction: D-D fusion cannot be written.",
)

IRON_OXIDE_HYDROGEN_REDUCTION = ReactionTemplate(
    name="iron_oxide_hydrogen_reduction",
    reaction_smarts="[O:1]=[Fe:2][O:3][Fe:4]=[O:5]"
    ".[H:6][H:7].[H:8][H:9].[H:10][H:11]"
    ">>[FeH0:2].[FeH0:4].[H:6][O:1][H:7].[H:8][O:3][H:9].[H:10][O:5][H:11]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    conditions={"temperature_C": "~800-1000"},
    notes="Fe2O3 + 3 H2 -> 2 Fe + 3 H2O. Direct reduction with hydrogen in "
    "place of carbon monoxide, which makes the waste water instead of CO2; "
    "`iron_ore_reduction` in `metallurgy` is the CO route. Endothermic where "
    "the CO route is not, the steps through Fe3O4 and FeO are collapsed, and "
    "the sponge iron this gives is not the carbon-bearing pig iron.",
)

CO2_METHANATION = ReactionTemplate(
    name="co2_methanation",
    reaction_smarts="[O:1]=[C:2]=[O:3]"
    ".[H:4][H:5].[H:6][H:7].[H:8][H:9].[H:10][H:11]"
    ">>[C:2]([H:4])([H:5])([H:6])[H:7].[H:8][O:1][H:9].[H:10][O:3][H:11]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    conditions={"catalyst": "Ni", "temperature_C": "~300-400"},
    notes="CO2 + 4 H2 -> CH4 + 2 H2O, the Sabatier reaction: hydrogen put "
    "into a gas the existing pipes can carry. Eight electrons, the most of "
    "any step here. `fischer_tropsch_n1` is the same product from CO, and "
    "`methanol_synthesis` in `syngas` the same feed stopped one step short.",
)


# --- supercritical_co2: CO2 as reagent and solvent at once, above 304 K and
#     74 bar. Written for tests/test_supercritical_co2.py.
#
# The pressure is the point and no template can carry it: these are graph
# edits, and each fires the same at 1 bar as at 200. The fluid itself is
# `supercritical.py`. Only the steps no other family has: CO2 to formic acid,
# the reaction the solvent is best known for, is `hydrogen`; ammonium
# carbamate is `fertilizer`.
#
# An alcohol is [OH1][CX4], which leaves out acids and phenols.

#: A primary or secondary aliphatic amine nitrogen: no amide, no hydrazine.
_ALIPHATIC_AMINE_N = "[NX3;H1,H2;!$([N][!#6;!#1]);!$([N][#6]=[O,S,N]);!$([N]C#N)"

CARBONIC_ACID_FORMATION = ReactionTemplate(
    name="carbonic_acid_formation",
    reaction_smarts="[O:1]=[C:2]=[O:3].[OH2:4]>>[OH1:1][C:2](=[O:3])[OH1:4]",
    reaction_class="addition",
    reversible=True,
    reverse_smarts="[OH1:1][C:2](=[O:3])[OH1:4]>>[O:1]=[C:2]=[O:3].[OH2:4]",
    evidence="literature",
    confidence=0.6,
    notes="CO2 + H2O <=> H2CO3. Lies far to the left; the little that forms "
    "takes water under dense CO2 to about pH 3. The ionization is not here.",
)

ALKYLCARBONIC_ACID_FORMATION = ReactionTemplate(
    name="alkylcarbonic_acid_formation",
    reaction_smarts="[O:1]=[C:2]=[O:3].[OH1:4][CX4:5]>>[OH1:1][C:2](=[O:3])[O:4][C:5]",
    reaction_class="addition",
    reversible=True,
    reverse_smarts="[OH1:1][C:2](=[O:3])[OX2:4][CX4:5]>>[O:1]=[C:2]=[O:3].[OH1:4][C:5]",
    evidence="literature",
    confidence=0.5,
    notes="ROH + CO2 <=> ROCO2H. An alcohol cosolvent is not inert: this is a "
    "weak acid made in place. It reverts when the pressure is let down, and "
    "is not isolated that way.",
)

CARBAMIC_ACID_FORMATION = ReactionTemplate(
    name="carbamic_acid_formation",
    reaction_smarts="[O:1]=[C:2]=[O:3]."
    + _ALIPHATIC_AMINE_N
    + ":4][CX4:5]>>[OH1:1][C:2](=[O:3])[N:4][C:5]",
    reaction_class="addition",
    reversible=True,
    reverse_smarts="[OH1:1][C:2](=[O:3])[NX3:4][CX4:5]>>[O:1]=[C:2]=[O:3].[N:4][C:5]",
    evidence="literature",
    confidence=0.6,
    notes="R2NH + CO2 <=> R2NCO2H. Why an aliphatic amine is a poor substrate "
    "in this solvent, or a protected one. With amine to spare the product is "
    "the ammonium carbamate salt, often a solid; that is not represented.",
)

PEROXYCARBONIC_ACID_FORMATION = ReactionTemplate(
    name="peroxycarbonic_acid_formation",
    reaction_smarts="[O:1]=[C:2]=[O:3].[OH1:4][OH1:5]>>[OH1:1][C:2](=[O:3])[O:4][OH1:5]",
    reaction_class="addition",
    evidence="literature",
    confidence=0.4,
    notes="CO2 + H2O2 -> HOCO3H, a peracid made from the solvent. The oxidant "
    "proposed for alkene epoxidation in CO2/H2O2; inferred from what it does, "
    "not isolated. The next step is `epoxidation`.",
)

EPOXIDE_CARBONATION = ReactionTemplate(
    name="epoxide_carbonation",
    reaction_smarts="[O:1]=[C:2]=[O:3].[CX4:4]1[O:5][CX4:6]1>>[O:3]=[C:2]1[O:1][C:4][C:6][O:5]1",
    reaction_class="cycloaddition",
    evidence="literature",
    confidence=0.7,
    conditions={"catalyst": "halide salt or metal complex"},
    # Disconnection: a cyclic carbonate back to the epoxide and CO2. The
    # catalyst that opens the epoxide is absent in both directions.
    disconnection_smarts="[O:3]=[C:2]1[O:1][C:4][C:6][O:5]1"
                          ">>[O:1]=[C:2]=[O:3].[CX4:4]1[O:5][CX4:6]1",
    notes="Epoxide + CO2 -> cyclic carbonate. Needs a catalyst, not "
    "represented. Alternating copolymerization to the polycarbonate competes "
    "and cannot be written: a polymer has no single graph. Configuration is "
    "kept, which some catalysts do not do.",
)

DIALKYL_CARBONATE_FORMATION = ReactionTemplate(
    name="dialkyl_carbonate_formation",
    reaction_smarts="[O:1]=[C:2]=[O:3].[OH1:4][CX4:5].[OH1:6][CX4:7]"
    ">>[O:3]=[C:2]([O:4][C:5])[O:6][C:7].[OH2:1]",
    reaction_class="condensation",
    reversible=True,
    # Hydrolysis, arity 2: the water comes back to split the carbonate.
    # How poor the equilibrium is, is not represented.
    reverse_smarts="[O:3]=[C:2]([O:4][C:5])[O:6][C:7].[OH2:1]"
                   ">>[O:1]=[C:2]=[O:3].[OH1:4][CX4:5].[OH1:6][CX4:7]",
    evidence="literature",
    confidence=0.4,
    conditions={"catalyst": "dialkyltin oxide or alkoxide"},
    notes="2 ROH + CO2 -> (RO)2CO + H2O. The equilibrium is poor and the "
    "water has to be removed for a useful conversion; neither is represented.",
)

CO2_HYDROGENATION_TO_FORMATE_ESTER = ReactionTemplate(
    name="co2_hydrogenation_to_formate_ester",
    reaction_smarts="[O:1]=[C:2]=[O:3].[H:4][H:5].[OH1:6][CX4:7]"
    ">>[H:4][C:2](=[O:3])[O:6][C:7].[H:5][OH1:1]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.5,
    conditions={"catalyst": "Ru phosphine"},
    notes="CO2 + H2 + ROH -> HCO2R + H2O. Overall: formic acid forms first "
    "and is then esterified thermally. H2 mixes freely with the fluid, which "
    "is what the solvent is for; the base it also needs is not represented.",
)

CO2_HYDROGENATION_TO_FORMAMIDE = ReactionTemplate(
    name="co2_hydrogenation_to_formamide",
    reaction_smarts="[O:1]=[C:2]=[O:3].[H:4][H:5]."
    + _ALIPHATIC_AMINE_N
    + ":6][CX4:7]>>[H:4][C:2](=[O:3])[N:6][C:7].[H:5][OH1:1]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.6,
    conditions={"catalyst": "Ru phosphine"},
    notes="CO2 + H2 + R2NH -> HCONR2 + H2O; dimethylamine gives DMF. Overall: "
    "the amine is held as its carbamate and the formic acid step comes first. "
    "Neither is represented.",
)

KOLBE_SCHMITT_CARBOXYLATION = ReactionTemplate(
    name="kolbe_schmitt_carboxylation",
    # +0 on the phenol oxygen and H0 on the ring carbon, or the charge and
    # the hydrogen are each kept twice.
    reaction_smarts="[O:1]=[C:2]=[O:3].[O-:4][c:5][cH1:6]"
    ">>[OH1+0:4][c:5][cH0:6][C:2](=[O:3])[O-:1]",
    reaction_class="electrophilic_aromatic_substitution",
    reversible=True,
    # Decarboxylation of the salicylate: the CO2 comes back off, and the
    # hydrogen the forward step moved to the phenoxide returns to the
    # ring. Arity 1, every atom carried.
    reverse_smarts="[OH1+0:4][c:5][cH0:6][C:2](=[O:3])[O-:1]"
                   ">>[O+0:1]=[C:2]=[O:3].[O-:4][c:5][cH1:6]",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "~125", "pressure_bar": "~100"},
    notes="Phenoxide + CO2 -> salicylate, on the dry sodium salt. Older than "
    "the solvent and run as gas on solid, though past CO2's critical point. "
    "Ortho only; the potassium salt's para product is not represented.",
)


# --- sugars: what a free sugar does at the anomeric centre and at the
#     open-chain carbonyl. Written for tests/test_sugars.py.
#
# Carbohydrate chemistry is already scattered across four places and none of
# it is repeated here: the ring opens in `wood_pyrolysis`
# (`pyranose_ring_opening`), a glycoside between two rings hydrolyses there
# too (`glycoside_hydrolysis`), the aldose-ketose shift is in the organic set,
# the Schiff base and the Amadori product are `maillard`, and the Calvin cycle
# is `photosynthesis`. An open-chain aldose oxidizing to the aldonic acid is
# the organic set's `aldehyde_oxidation` and is not written again.
#
# What no template could do before: close a glycoside onto an alcohol or an
# amine, reduce the aldose to its alditol, or lengthen the chain.
#
# **Anomers are not represented anywhere in this family.** `RunReactants` does
# not match on stereochemistry, so a template cannot ask for alpha or beta,
# and each of these copies whatever configuration the substrate was written
# with. Mutarotation is therefore absent rather than approximated: a template
# that claimed to interconvert anomers would fire on either one and return the
# other unchanged in every respect a graph can see.

FISCHER_GLYCOSIDATION = ReactionTemplate(
    name="fischer_glycosidation",
    # The anomeric carbon is the ring CH between the ring oxygen and the free
    # OH. Any cyclic lactol matches, not only a sugar -- the same breadth
    # `pyranose_ring_opening` declares.
    reaction_smarts="[OH1:1][CH1;R:2][O;R:3].[OH1:4][CX4:5]"
                    ">>[O:4]([CX4:5])[CH1:2][O:3].[OH2:1]",
    reaction_class="substitution",
    reversible=True,
    # The anomeric hydroxyl's oxygen is not carried back, as in
    # `fischer_esterification`: the water is dropped and the sugar gets a new
    # OH. Only a glycoside with an acyclic alkyl aglycone matches, so a
    # glycoside between two rings is `glycoside_hydrolysis` territory.
    reverse_smarts="[CX4:5][O;H0;X2;!R:4][CH1;R:2][O;R:3]"
                   ">>[OH1:4][CX4:5].[OH1][CH1:2][O:3]",
    evidence="literature",
    confidence=0.5,
    notes="Sugar + alcohol -> alkyl glycoside + water, acid catalysed. The "
          "anomeric configuration is copied from the substrate: the real "
          "reaction returns both anomers and the furanoside as well, and "
          "nothing here says which. `glycoside_hydrolysis` in wood_pyrolysis "
          "is the reverse between two rings; this is the alkyl case.",
)

GLYCOSYLAMINE_FORMATION = ReactionTemplate(
    name="glycosylamine_formation",
    # Primary amines only. A secondary amine gives an N,N-glycoside that this
    # does not write.
    reaction_smarts="[OH1:1][CH1;R:2][O;R:3].[NX3;H2:4][CX4:5]"
                    ">>[N:4]([C:5])[CH1:2][O:3].[OH2:1]",
    reaction_class="substitution",
    reversible=True,
    # Hydrolysis, same choice as the glycosidation above: the anomeric
    # oxygen is not carried back. Glycosylamines are labile to exactly
    # this, which is why the Amadori step competes.
    reverse_smarts="[N:4]([C:5])[CH1:2][O:3]"
                   ">>[OH][CH1:2][O:3].[NX3;H2:4][CX4:5]",
    evidence="literature",
    confidence=0.5,
    notes="Sugar + primary amine -> N-glycoside + water. This is the step "
          "`maillard_schiff_base` skips: that template condenses the "
          "open-chain aldehyde straight to the imine, and says so. What "
          "happens next -- the Amadori rearrangement -- is in `maillard`.",
)

ALDOSE_REDUCTION_TO_ALDITOL = ReactionTemplate(
    name="aldose_reduction_to_alditol",
    # H2 written out: a hydride from nowhere is the defect three decoys in
    # this file record. The alpha carbon is [CH1], so the substrate is an
    # aldose from glyceraldehyde up; glycolaldehyde's CH2 does not match.
    reaction_smarts="[CH1:1](=[O:2])[CH1:3][OH1:4].[H:5][H:6]"
                    ">>[CH1:1]([H:5])([OH0:2][H:6])[CH1:3][OH1:4]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.5,
    # Disconnection: An alditol has two CH2OH ends and both disconnect, so
    # two aldoses come back -- for glucitol, glucose and gulose. Both are
    # correct and the template does not choose.
    disconnection_smarts="[CH2:1]([OH1:2])[CH1:3][OH1:4]>>[CH1:1](=[O:2])[CH1:3][OH1:4].[H][H]",
    notes="Open-chain aldose + H2 -> alditol, over nickel. Runs on the open "
          "form, which `pyranose_ring_opening` supplies and which is a few "
          "tenths of a percent of the sugar in water -- that equilibrium is "
          "not represented. The catalyst is absent, and so is the "
          "borohydride route.",
)

KILIANI_CYANOHYDRIN = ReactionTemplate(
    name="kiliani_cyanohydrin",
    # HCN as the neutral molecule, so the proton it gives the new hydroxyl is
    # in the equation. The cyanide anion does not match, and would leave a
    # charge the product cannot carry.
    reaction_smarts="[CH1:1](=[O:2])[CH1:3][OH1:4].[CH1:5]#[N:6]"
                    ">>[CH1:1]([OH1:2])([C:5]#[N:6])[CH1:3][OH1:4]",
    reaction_class="addition",
    evidence="literature",
    confidence=0.5,
    # Disconnection: The cyanohydrin disconnects to the shorter aldose: a
    # chain-shortening disconnection, which is the only way the search can
    # lose a carbon.
    disconnection_smarts="[CH1:1]([OH1:2])([C:5]#[N:6])[CH1:3][OH1:4]>>[CH1:1](=[O:2])[CH1:3][OH1:4].[CH1:5]#[N:6]",
    notes="Kiliani-Fischer, first step only: the aldose gains one carbon as "
          "a cyanohydrin. The new centre is written unspecified because the "
          "reaction gives both epimers, and the hydrolysis and reduction "
          "that finish the synthesis are not here.",
)


# --- steam: water above its boiling point as a reagent, not as a solvent.
#     Written for tests/test_steam.py.
#
# Most of the industrial steam chemistry was already here and none of it is
# repeated: methane reforming is `fertilizer` (`steam_methane_reforming`),
# coke to water gas is `syngas` (`carbon_steam_gasification`), the shift in
# both directions is `syngas` and `fischer_tropsch` (`water_gas_shift`,
# `reverse_water_gas_shift`), dry reforming is `syngas`, and thermal
# cracking -- which uses steam as a diluent and not as a reagent -- is
# `petrochemistry` (`steam_cracking`). Slaking quicklime is
# `solvay_process` (`lime_slaking`) and calcium metal in liquid water is
# `elements` (`calcium_water_hydrogen`).
#
# What was missing: reforming an oxygenate or a higher alkane, a metal
# reduced by steam rather than by liquid water, dealkylation, and the
# carbide route to acetylene.
#
# **No template here carries its conditions.** Every one of these needs a
# temperature between 300 and 1100 C and most need a catalyst -- copper-zinc
# for methanol, nickel for the alkanes -- and the SMARTS says none of it. A
# match is the stoichiometry and nothing else. The equilibria are not
# represented either: reforming is run with excess steam and the shift that
# follows it is a separate template.

METHANOL_STEAM_REFORMING = ReactionTemplate(
    name="methanol_steam_reforming",
    # CH3OH + H2O -> CO2 + 3 H2. Matches methanol alone: [CH3][OH] with
    # nothing else on the carbon. A longer alcohol is a different
    # stoichiometry, which is why ethanol gets its own template below.
    reaction_smarts="[CH3:1][OH:2].[OH2:3]"
                    ">>[O:2]=[C:1]=[O:3].[H][H].[H][H].[H][H]",
    reaction_class="reforming",
    evidence="literature",
    confidence=0.8,
    conditions={"temperature_C": "250-300", "catalyst": "Cu/ZnO/Al2O3",
                "pressure_bar": "1-25"},
    notes="The hydrogen route for a fuel cell that carries methanol rather "
          "than hydrogen. Written as the overall reaction: the usual path "
          "is decomposition to CO and H2 and then the shift, which are two "
          "other templates, so a library holding all three reports the "
          "same hydrogen twice. CO at the ppm level is what poisons the "
          "fuel cell and no graph shows it.",
)

ETHANOL_STEAM_REFORMING = ReactionTemplate(
    name="ethanol_steam_reforming",
    # C2H5OH + 3 H2O -> 2 CO2 + 6 H2. Both carbons end up as CO2, which is
    # the complete reaction and not what a real reformer returns.
    reaction_smarts="[CH3:1][CH2:2][OH:3].[OH2:4].[OH2:5].[OH2:6]"
                    ">>[O:3]=[C:2]=[O:4].[O:5]=[C:1]=[O:6]"
                    ".[H][H].[H][H].[H][H].[H][H].[H][H].[H][H]",
    reaction_class="reforming",
    evidence="literature",
    confidence=0.7,
    conditions={"temperature_C": "400-700", "catalyst": "Ni, Co or Rh"},
    notes="Six hydrogens per ethanol is the thermodynamic limit, not a "
          "yield: real reformers return CO, methane and acetaldehyde too, "
          "and coke on the catalyst is the reason this is hard. Ethanol "
          "from fermentation is why it is attempted. Matches ethanol only.",
)

ETHANE_STEAM_REFORMING = ReactionTemplate(
    name="ethane_steam_reforming",
    # C2H6 + 2 H2O -> 2 CO + 5 H2. The alkane analogue of
    # `steam_methane_reforming`, which matches CH4 alone.
    reaction_smarts="[CH3:1][CH3:2].[OH2:3].[OH2:4]"
                    ">>[C-:1]#[O+:3].[C-:2]#[O+:4]"
                    ".[H][H].[H][H].[H][H].[H][H].[H][H]",
    reaction_class="reforming",
    evidence="literature",
    confidence=0.7,
    conditions={"temperature_C": "700-900", "catalyst": "Ni on alumina",
                "steam_to_carbon": "2-3, to suppress coking"},
    notes="Ethane alone: a propane or naphtha feed is the same chemistry "
          "with different numbers and is not written. Ends at CO, as "
          "`steam_methane_reforming` does -- the CO2 comes from the shift "
          "afterwards. Says nothing about the coking that sets the real "
          "steam-to-carbon ratio.",
)

TOLUENE_STEAM_DEALKYLATION = ReactionTemplate(
    name="toluene_steam_dealkylation",
    # ArCH3 + H2O -> ArH + CO + 2 H2. The methyl leaves as CO; the ring is
    # untouched, which is the point of doing it with steam rather than
    # cracking.
    reaction_smarts="[c:1][CH3:2].[OH2:3]"
                    ">>[cH:1].[C-:2]#[O+:3].[H][H].[H][H]",
    reaction_class="dealkylation",
    evidence="literature",
    confidence=0.6,
    conditions={"temperature_C": "400-650", "catalyst": "Rh or Ni"},
    notes="Any aromatic methyl matches, not toluene only: xylene would be "
          "dealkylated twice by two applications, and a methyl on a "
          "heteroarene matches as readily as one on benzene. Selectivity "
          "between the two methyls of a xylene is not represented. The "
          "hydrodealkylation that industry actually runs uses H2, not "
          "steam, and is a different reaction.",
)

IRON_STEAM_OXIDATION = ReactionTemplate(
    name="iron_steam_oxidation",
    # Fe + H2O -> FeO + H2, and back again: the steam-iron process, which
    # is a hydrogen store rather than a one-way reaction.
    reaction_smarts="[Fe+0;X0:1].[OH2:2]>>[Fe:1]=[O:2].[H][H]",
    reaction_class="oxidation",
    reversible=True,
    # Reverse, arity 2: the regeneration half, FeO + H2 -> Fe + H2O. Both
    # halves are run in the same vessel at temperature, which is the whole
    # idea, so this is a reverse and not a disconnection.
    reverse_smarts="[Fe:1]=[O:2].[H][H]>>[Fe+0;X0;H0:1].[OH2:2]",
    evidence="literature",
    confidence=0.7,
    conditions={"temperature_C": "500-800"},
    notes="Written as FeO because the real product is magnetite, Fe3O4, "
          "which is three iron atoms in two oxidation states and not "
          "something this template represents. The ratio of the two halves "
          "and where the equilibrium sits are both absent. Iron in liquid "
          "water rusts instead, which is a different reaction and not "
          "here.",
)

ZINC_STEAM_OXIDATION = ReactionTemplate(
    name="zinc_steam_oxidation",
    # Zn + H2O -> ZnO + H2. Not reversible: hydrogen does not reduce zinc
    # oxide back at any temperature a vessel survives.
    reaction_smarts="[Zn+0;X0:1].[OH2:2]>>[Zn:1]=[O:2].[H][H]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    conditions={"temperature_C": "500-700"},
    notes="Zinc reduces steam and not cold water, which is the distinction "
          "this family exists for. The oxide is a lattice; this is one "
          "formula unit. Carbon reduces the oxide back industrially, which "
          "is `metallurgy`, not a reverse of this.",
)

MAGNESIUM_STEAM_OXIDATION = ReactionTemplate(
    name="magnesium_steam_oxidation",
    # Mg + H2O -> MgO + H2. The schoolroom demonstration, and the reason
    # burning magnesium must not be put out with water.
    reaction_smarts="[Mg+0;X0:1].[OH2:2]>>[Mg:1]=[O:2].[H][H]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.8,
    conditions={"temperature_C": "> 100, as steam"},
    notes="Magnesium reacts with cold water only very slowly and with "
          "steam vigorously; the template carries neither rate. The oxide "
          "is a lattice, written here as one formula unit.",
)

CALCIUM_CARBIDE_HYDROLYSIS = ReactionTemplate(
    name="calcium_carbide_hydrolysis",
    # CaC2 + 2 H2O -> C2H2 + Ca(OH)2. The carbide is written as the ions it
    # is: an acetylide dianion and Ca2+, both of which must be neutralized
    # in the products or the acetylene carbons carry a charge they cannot.
    reaction_smarts="[C-:1]#[C-:2].[Ca+2:3].[OH2:4].[OH2:5]"
                    ">>[C+0H1:1]#[C+0H1:2].[OH1:4][Ca+0:3][OH1:5]",
    reaction_class="hydrolysis",
    evidence="literature",
    confidence=0.8,
    conditions={"temperature_C": "ambient; strongly exothermic"},
    notes="The acetylene lamp and the old route to vinyl chloride. Runs "
          "with liquid water as readily as with steam and is here because "
          "the carbide is what the water attacks: the reaction is violent "
          "and self-heating, which no field records. Technical carbide "
          "also releases phosphine and ammonia from its impurities, which "
          "is why the gas smells, and that is not represented.",
)


# --- elements: what the bare elements do with the usual partners ----------
#
# H, P, K, Fe, Cu, Ag, Li, Na, Mg, Ca, Al, Zn, Si, S and the halogens, then
# Be, B, Ba, Ti, Cr, Mn, Co, Ni, Sn, Pb and Hg, then Rb, Cs, Sr, Ga, In, Ge,
# Se, Te, Sb, Bi, Zr, Cd, Mo and W, then As, V, Hf, Y, Sc, Tl, Xe, Ru, Rh, Ir
# and Os, then Nb, Ta, Re, Pd and Pt, then the trivalent lanthanides, cerium
# and thorium, then Pr, Tb, Pm, Tc, Po, Ra and Fr, then At, Ac and Pa, with
# Cl2, O2, water and acid. N, C, O, Au and U are not here because they were
# already covered: `birkeland_eyde` and `haber_process` (N2), `syngas`
# (carbon burning), `hydrogen` (`hydrogen_oxidation`), `ozone` (O3),
# `precious_metals` (gold with Cl2, aqua regia, cyanide) and the `uranium`
# family (uranium). A second copy would be two templates for one reaction.
#
# A family, not `_STANDARD`: every one takes a bare atom or ion, and the
# organic set should not sweep metals over organic substrates. Written the
# way the neighbours are: a metal is `[M+0;X0]`, H2 is `[H][H]`, an ionic
# product is its ions (no lattice, no counter-ion), a covalent oxide is a
# graph. Each is the net equation with its stoichiometry written out, so the
# arity is high; the guided pass in `explore` is what reaches them.
#
# Whether a metal reacts is a fact about the activity series, not about the
# graph, and nothing here carries it: `iron_acid_displacement` is written for
# iron and will not fire on copper only because the SMARTS says [Fe].

# P4 as RDKit sees it: an aromatic tetrahedron, matched by atomic number.
P4_PATTERN = "[#15:1]12[#15:2]3[#15:3]1[#15:4]23"

#: Lanthanides that burn to the sesquioxide Ln2O3:
#: La, Nd, Sm, Eu, Gd, Dy, Ho, Er, Tm, Yb, Lu. Ce gives CeO2, Pr and Tb
#: give mixed-valence oxides (not written), and Pm is radioactive.
_TRIVALENT_LANTHANIDES = "#57,#60,#62,#63,#64,#66,#67,#68,#69,#70,#71"

HYDROGEN_CHLORINE_COMBUSTION = ReactionTemplate(
    name="hydrogen_chlorine_combustion",
    reaction_smarts="[H:1][H:2].[Cl:3][Cl:4]>>[H:1][Cl:3].[H:2][Cl:4]",
    reaction_class="synthesis",
    evidence="literature",
    confidence=0.8,
    conditions={"initiation": "light or a spark", "hazard": "explosive"},
    notes="H2 + Cl2 -> 2 HCl, the industrial hydrogen chloride synthesis. A "
          "radical chain that explodes once started; neither the chain nor "
          "the initiation is represented. HCl is the molecule, not the "
          "ions it gives in water.",
)

PHOSPHORUS_COMBUSTION = ReactionTemplate(
    name="phosphorus_combustion",
    # RDKit reads `P12P3P1P23` as an aromatic cage, so a bare `P` never
    # matches it; the atomic number does.
    reaction_smarts=f"{P4_PATTERN}.[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10]"
                    ".[O:11]=[O:12].[O:13]=[O:14]"
                    ">>[P:1]1(=[O:5])([O:9][P:2]2(=[O:6])[O:12][P:3]3(=[O:7])"
                    "[O:10]1)[O:11][P:4](=[O:8])([O:13]2)[O:14]3",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.8,
    conditions={"hazard": "white phosphorus ignites in air"},
    notes="P4 + 5 O2 -> P4O10. The cage has one bridging oxygen on each of "
          "the six edges and one terminal oxygen per phosphorus. Limited "
          "oxygen gives P4O6, which is not written. Takes the P4 molecule: "
          "red phosphorus is a polymer with no graph here.",
)

PHOSPHORUS_PENTOXIDE_HYDRATION = ReactionTemplate(
    name="phosphorus_pentoxide_hydration",
    reaction_smarts="[P:1]1(=[O:5])([O:9][P:2]2(=[O:6])[O:12][P:3]3(=[O:7])"
                    "[O:10]1)[O:11][P:4](=[O:8])([O:13]2)[O:14]3"
                    ".[OH2:15].[OH2:16].[OH2:17].[OH2:18].[OH2:19].[OH2:20]"
                    ">>[P:1](=[O:5])([OH1:9])([OH1:10])[OH1:11]"
                    ".[P:2](=[O:6])([OH1:15])([OH1:12])[OH1:13]"
                    ".[P:3](=[O:7])([OH1:16])([OH1:18])[OH1:14]"
                    ".[P:4](=[O:8])([OH1:17])([OH1:19])[OH1:20]",
    reaction_class="hydrolysis",
    evidence="literature",
    confidence=0.8,
    conditions={"enthalpy": "violently exothermic"},
    notes="P4O10 + 6 H2O -> 4 H3PO4. Each of the six bridging oxygens takes "
          "one water: the cage opens at every edge, which is why the "
          "reactant is the cage and not P2O5. The pyro- and polyphosphoric "
          "acids that form with less water are not written, and phosphoric "
          "acid is the neutral molecule, not its ions.",
)

POTASSIUM_WATER_HYDROGEN = ReactionTemplate(
    name="potassium_water_hydrogen",
    reaction_smarts="[K+0;X0:1].[K+0;X0:2].[OH2:3].[OH2:4]"
                    ">>[K+:1].[K+:2].[OH1-:3].[OH1-:4].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    notes="2 K + 2 H2O -> 2 KOH + H2, the potassium counterpart of "
          "`sodium_water_hydrogen`. Faster and more violent: the hydrogen "
          "ignites, lilac with potassium vapour, which is not represented. "
          "Net ionic, no lattice.",
)

POTASSIUM_CHLORINATION = ReactionTemplate(
    name="potassium_chlorination",
    reaction_smarts="[K+0;X0:1].[K+0;X0:2].[Cl:3][Cl:4]"
                    ">>[K+:1].[K+:2].[Cl-:3].[Cl-:4]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    notes="2 K + Cl2 -> 2 KCl, written as the ions with nothing to say they "
          "form one lattice. Burns with a lilac flame; the heat released "
          "and the flame are not represented.",
)

IRON_OXIDATION = ReactionTemplate(
    name="iron_oxidation",
    reaction_smarts="[Fe+0;X0:1].[Fe+0;X0:2].[Fe+0;X0:3].[Fe+0;X0:4]"
                    ".[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10]"
                    ">>[O:5]=[Fe:1][O:6][Fe:2]=[O:7]"
                    ".[O:8]=[Fe:3][O:9][Fe:4]=[O:10]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="4 Fe + 3 O2 -> 2 Fe2O3, with Fe2O3 as the graph `thermite` uses. "
          "Rust is hydrated iron(III) oxide, formed through Fe2+ in the "
          "presence of water, and dry oxidation gives Fe3O4 as well; "
          "neither is written, and the water that rusting needs is absent.",
)

IRON_ACID_DISPLACEMENT = ReactionTemplate(
    name="iron_acid_displacement",
    reaction_smarts="[Fe+0;X0:1].[H+:2].[H+:3]>>[Fe+2:1].[H+0:2][H+0:3]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    conditions={"cell_potential_V": "+0.44"},
    notes="Fe + 2 H+ -> Fe2+ + H2, the iron counterpart of "
          "`metal_acid_displacement`. Gives iron(II) with a non-oxidising "
          "acid; nitric acid gives iron(III) and no hydrogen, which this "
          "does not say. Net ionic, no counter-ion.",
)

COPPER_OXIDATION = ReactionTemplate(
    name="copper_oxidation",
    reaction_smarts="[Cu+0;X0:1].[Cu+0;X0:2].[O:3]=[O:4]"
                    ">>[O:3]=[Cu:1].[O:4]=[Cu:2]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    conditions={"temperature_C": ">~200"},
    notes="2 Cu + O2 -> 2 CuO. Below about 200 C the product is Cu2O, which "
          "is not written, and CuO is the graph O=Cu, not a lattice. The "
          "patina of damp air (a basic carbonate) is another reaction.",
)

COPPER_CHLORINATION = ReactionTemplate(
    name="copper_chlorination",
    reaction_smarts="[Cu+0;X0:1].[Cl:2][Cl:3]>>[Cl:2][Cu:1][Cl:3]",
    reaction_class="synthesis",
    evidence="literature",
    confidence=0.7,
    # Disconnection: copper(II) chloride back to the metal and chlorine. The
    # solid is a lattice; this is one formula unit of it, and neither
    # direction carries the temperature.
    disconnection_smarts="[Cl:2][Cu:1][Cl:3]>>[Cu+0;X0:1].[Cl:2][Cl:3]",
    notes="Cu + Cl2 -> CuCl2, as the covalent graph `metal_acid_displacement` "
          "uses for ZnCl2. Copper(II) chloride is a polymeric solid. The "
          "chloride goes to CuCl on heating, and neither the heat nor that "
          "step is represented.",
)

COPPER_NITRIC_ACID_DISSOLUTION = ReactionTemplate(
    name="copper_nitric_acid_dissolution",
    reaction_smarts="[Cu+0;X0:1].[O:2]=[N+:3]([O-:4])[O-:5]"
                    ".[O:6]=[N+:7]([O-:8])[O-:9]"
                    ".[H+:10].[H+:11].[H+:12].[H+:13]"
                    ">>[Cu+2:1].[O:2]=[NH0+:3][O-:4].[O:6]=[NH0+:7][O-:8]"
                    ".[O+0:5]([H+0:10])[H+0:11].[O+0:9]([H+0:12])[H+0:13]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    conditions={"medium": "concentrated nitric acid",
                "hazard": "brown NO2 gas"},
    notes="Cu + 4 H+ + 2 NO3- -> Cu2+ + 2 NO2 + 2 H2O, the copper "
          "counterpart of `nitric_acid_parting`. Dilute acid gives NO "
          "instead, which is not written. NO2 is the neutral radical "
          "graph, as in the silver template, and dimerises to N2O4.",
)

SILVER_TARNISH = ReactionTemplate(
    name="silver_tarnish",
    reaction_smarts="[Ag+0;X0:1].[Ag+0;X0:2].[Ag+0;X0:3].[Ag+0;X0:4]"
                    ".[SH2:5].[SH2:6].[O:7]=[O:8]"
                    ">>[Ag:1][SH0:5][Ag:2].[Ag:3][SH0:6][Ag:4]"
                    ".[OH2+0:7].[OH2+0:8]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    notes="4 Ag + 2 H2S + O2 -> 2 Ag2S + 2 H2O. Silver does not react with "
          "dry O2 or with H2S in its absence; the oxygen is what oxidises "
          "it, and the hundredths of a ppm of sulfide in air are what "
          "tarnish it. Ag2S is the graph Ag-S-Ag, not a lattice.",
)

LITHIUM_WATER_HYDROGEN = ReactionTemplate(
    name="lithium_water_hydrogen",
    reaction_smarts="[Li+0;X0:1].[Li+0;X0:2].[OH2:3].[OH2:4]>>[Li+:1].[Li+:2]."
                    "[OH1-:3].[OH1-:4].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    notes="2 Li + 2 H2O -> 2 LiOH + H2, the lithium counterpart of "
          "`sodium_water_hydrogen`. Steadier than sodium: it does not "
          "ignite the hydrogen. Net ionic, no lattice.",
)

LITHIUM_CHLORINATION = ReactionTemplate(
    name="lithium_chlorination",
    reaction_smarts="[Li+0;X0:1].[Li+0;X0:2].[Cl:3][Cl:4]>>[Li+:1].[Li+:2]."
                    "[Cl-:3].[Cl-:4]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    notes="2 Li + Cl2 -> 2 LiCl, as the ions. Direct synthesis, not how "
          "lithium chloride is made; the heat and the flame are not "
          "represented.",
)

SODIUM_CHLORINATION = ReactionTemplate(
    name="sodium_chlorination",
    reaction_smarts="[Na+0;X0:1].[Na+0;X0:2].[Cl:3][Cl:4]>>[Na+:1].[Na+:2]."
                    "[Cl-:3].[Cl-:4]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    notes="2 Na + Cl2 -> 2 NaCl, as the ions. Burns with a yellow flame; "
          "the industrial source of both elements is the electrolysis of "
          "brine, which `brine_electrolysis` writes. Heat and flame are "
          "not represented.",
)

MAGNESIUM_COMBUSTION = ReactionTemplate(
    name="magnesium_combustion",
    reaction_smarts="[Mg+0;X0:1].[Mg+0;X0:2].[O:3]=[O:4]>>[O:3]=[Mg:1].[O:4]=[Mg:2]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.8,
    notes="2 Mg + O2 -> 2 MgO, with MgO as the graph O=Mg, not a "
          "lattice. Magnesium burning in air also takes up nitrogen to "
          "give Mg3N2, which is not written, and the bright white light "
          "is not represented.",
)

MAGNESIUM_ACID_DISPLACEMENT = ReactionTemplate(
    name="magnesium_acid_displacement",
    reaction_smarts="[Mg+0;X0:1].[H+:2].[H+:3]>>[Mg+2:1].[H+0:2][H+0:3]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    conditions={"cell_potential_V": "+2.37"},
    notes="Mg + 2 H+ -> Mg2+ + H2, the magnesium counterpart of "
          "`iron_acid_displacement` and `metal_acid_displacement`. Net "
          "ionic, no counter-ion; the activity series that lets "
          "magnesium do this is not represented.",
)

CALCIUM_WATER_HYDROGEN = ReactionTemplate(
    name="calcium_water_hydrogen",
    reaction_smarts="[Ca+0;X0:1].[OH2:2].[OH2:3]>>[Ca+2:1].[OH1-:2].[OH1-:3].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    notes="Ca + 2 H2O -> Ca(OH)2 + H2, written as the ions. Calcium "
          "hydroxide is sparingly soluble and precipitates, which is not "
          "represented; `lime_slaking` is the oxide's route to the same "
          "hydroxide.",
)

CALCIUM_COMBUSTION = ReactionTemplate(
    name="calcium_combustion",
    reaction_smarts="[Ca+0;X0:1].[Ca+0;X0:2].[O:3]=[O:4]>>[O:3]=[Ca:1].[O:4]=[Ca:2]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    notes="2 Ca + O2 -> 2 CaO, with CaO as the graph O=Ca that "
          "`slag_formation` uses. Calcium in air also forms the nitride, "
          "which is not written.",
)

ALUMINIUM_OXIDATION = ReactionTemplate(
    name="aluminium_oxidation",
    reaction_smarts="[Al+0;X0:1].[Al+0;X0:2].[Al+0;X0:3].[Al+0;X0:4]."
                    "[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10]>>"
                    "[O:5]=[Al:1][O:6][Al:2]=[O:7]."
                    "[O:8]=[Al:3][O:9][Al:4]=[O:10]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="4 Al + 3 O2 -> 2 Al2O3, with Al2O3 as the graph `thermite` "
          "uses. Bulk aluminium does not burn: the oxide film it forms "
          "stops further reaction, and that passivation is not "
          "represented. Powder does burn.",
)

ALUMINIUM_ACID_DISPLACEMENT = ReactionTemplate(
    name="aluminium_acid_displacement",
    reaction_smarts="[Al+0;X0:1].[Al+0;X0:2].[H+:3].[H+:4].[H+:5].[H+:6]."
                    "[H+:7].[H+:8]>>[Al+3:1].[Al+3:2].[H+0:3][H+0:4]."
                    "[H+0:5][H+0:6].[H+0:7][H+0:8]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    notes="2 Al + 6 H+ -> 2 Al3+ + 3 H2. Net ionic. The oxide film "
          "delays the reaction with some acids and the template cannot "
          "say which; `aluminium_caustic_hydrolysis` is the reaction "
          "with base.",
)

ZINC_OXIDATION = ReactionTemplate(
    name="zinc_oxidation",
    reaction_smarts="[Zn+0;X0:1].[Zn+0;X0:2].[O:3]=[O:4]>>[O:3]=[Zn:1].[O:4]=[Zn:2]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    notes="2 Zn + O2 -> 2 ZnO, with ZnO as the graph O=Zn, not a "
          "lattice. Zinc burns with a bluish-white flame above its "
          "boiling point; the flame and the heat are not represented.",
)

SILICON_OXIDATION = ReactionTemplate(
    name="silicon_oxidation",
    reaction_smarts="[Si+0;X0:1].[O:2]=[O:3]>>[O:2]=[Si:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    # Disconnection: the oxide back to the element and oxygen, which is how
    # it is made. The solid is a lattice; this is one formula unit of it,
    # and neither direction carries the temperature.
    disconnection_smarts="[O:2]=[Si:1]=[O:3]"
                          ">>[Si+0;X0;H0:1].[O:2]=[O:3]",
    notes="Si + O2 -> SiO2, with silica as the molecule O=Si=O, which it "
          "is not: it is a network solid with four-coordinate silicon, "
          "and a graph cannot hold that. The oxide layer on a wafer is "
          "this reaction at a surface.",
)

IRON_SULFIDE_FORMATION = ReactionTemplate(
    name="iron_sulfide_formation",
    reaction_smarts="[Fe+0;X0:1].[S+0;X0:2]>>[Fe:1]=[S:2]",
    reaction_class="synthesis",
    evidence="literature",
    confidence=0.7,
    # Disconnection: iron sulfide back to the elements. The solid is a
    # lattice; this is one formula unit of it, and neither direction carries
    # the temperature.
    disconnection_smarts="[Fe:1]=[S:2]>>[Fe+0;X0;H0:1].[S+0;X0;H0:2]",
    notes="Fe + S -> FeS, written Fe=S. Sulfur is the atom, not the S8 "
          "ring, and iron sulfide is a non-stoichiometric lattice. The "
          "reaction needs heating to start and then sustains itself; "
          "neither is represented.",
)

HYDROGEN_SULFIDE_FORMATION = ReactionTemplate(
    name="hydrogen_sulfide_formation",
    reaction_smarts="[H:1][H:2].[S+0;X0:3]>>[H:1][S:3][H:2]",
    reaction_class="synthesis",
    evidence="literature",
    confidence=0.6,
    notes="H2 + S -> H2S, with sulfur as the atom. A reversible "
          "equilibrium at the temperatures where it runs, and it lies "
          "towards H2S only in part; the equilibrium is not represented.",
)

CHLORINE_DISPLACES_BROMIDE = ReactionTemplate(
    name="chlorine_displaces_bromide",
    reaction_smarts="[Cl:1][Cl:2].[Br-:3].[Br-:4]>>[Cl-:1].[Cl-:2].[Br+0:3][Br+0:4]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    notes="Cl2 + 2 Br- -> 2 Cl- + Br2. The direction is the halogens' "
          "reactivity series, which is not represented: bromine does not "
          "displace chloride, and the template is silent on that only "
          "because no reverse is written. Excess chlorine oxidises "
          "bromine further, which is not written.",
)

CHLORINE_DISPLACES_IODIDE = ReactionTemplate(
    name="chlorine_displaces_iodide",
    reaction_smarts="[Cl:1][Cl:2].[I-:3].[I-:4]>>[Cl-:1].[Cl-:2].[I+0:3][I+0:4]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    notes="Cl2 + 2 I- -> 2 Cl- + I2. As for bromide, the direction is "
          "the reactivity series. Excess chlorine takes iodine on to "
          "iodate, which is not written.",
)

BROMINE_DISPLACES_IODIDE = ReactionTemplate(
    name="bromine_displaces_iodide",
    reaction_smarts="[Br:1][Br:2].[I-:3].[I-:4]>>[Br-:1].[Br-:2].[I+0:3][I+0:4]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    notes="Br2 + 2 I- -> 2 Br- + I2. The direction is the reactivity "
          "series, not represented.",
)

HYDROGEN_BROMINE_COMBUSTION = ReactionTemplate(
    name="hydrogen_bromine_combustion",
    reaction_smarts="[H:1][H:2].[Br:3][Br:4]>>[H:1][Br:3].[H:2][Br:4]",
    reaction_class="synthesis",
    evidence="literature",
    confidence=0.7,
    notes="H2 + Br2 -> 2 HBr. A radical chain like the chlorine reaction "
          "but far slower and not explosive: it needs heat or a "
          "catalyst. Neither is represented. HBr is the molecule, not "
          "the ions it gives in water.",
)

BERYLLIUM_OXIDATION = ReactionTemplate(
    name="beryllium_oxidation",
    reaction_smarts="[Be+0;X0:1].[Be+0;X0:2].[O:3]=[O:4]"
                    ">>[O:3]=[Be:1].[O:4]=[Be:2]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    conditions={"hazard": "beryllium and its compounds are acutely toxic"},
    notes="2 Be + O2 -> 2 BeO, with BeO as the graph O=Be, not a lattice. "
          "The passivating oxide film is real, and beryllium's toxicity is "
          "the hazard this does not represent.",
)

BORON_OXIDATION = ReactionTemplate(
    name="boron_oxidation",
    reaction_smarts="[B+0;X0:1].[B+0;X0:2].[B+0;X0:3].[B+0;X0:4]"
                    ".[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10]"
                    ">>[O:5]=[B:1][O:9][B:2]=[O:6]"
                    ".[O:7]=[B:3][O:10][B:4]=[O:8]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="4 B + 3 O2 -> 2 B2O3, with B2O3 as a B-O-B graph of two "
          "three-coordinate borons, not the glass network. Crystalline "
          "boron ignites only when heated; the heat and ignition are not "
          "represented.",
)

BARIUM_OXIDATION = ReactionTemplate(
    name="barium_oxidation",
    reaction_smarts="[Ba+0;X0:1].[Ba+0;X0:2].[O:3]=[O:4]"
                    ">>[O:3]=[Ba:1].[O:4]=[Ba:2]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    notes="2 Ba + O2 -> 2 BaO, with BaO as the graph O=Ba, not a lattice. "
          "Barium also forms the peroxide BaO2 with excess oxygen, which is "
          "not written.",
)

BARIUM_WATER_HYDROGEN = ReactionTemplate(
    name="barium_water_hydrogen",
    reaction_smarts="[Ba+0;X0:1].[OH2:2].[OH2:3]"
                    ">>[Ba+2:1].[OH1-:2].[OH1-:3].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    notes="Ba + 2 H2O -> Ba(OH)2 + H2, written as the ions. Barium "
          "hydroxide is a soluble strong base, unlike the sparingly "
          "soluble calcium one; the heat and violence of the reaction are "
          "not represented.",
)

TITANIUM_OXIDATION = ReactionTemplate(
    name="titanium_oxidation",
    reaction_smarts="[Ti+0;X0:1].[O:2]=[O:3]>>[O:2]=[Ti:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    # Disconnection: the oxide back to the metal and oxygen, which is how it
    # is made. The solid is a lattice; this is one formula unit of it, and
    # neither direction carries the temperature.
    disconnection_smarts="[O:2]=[Ti:1]=[O:3]"
                          ">>[Ti+0;X0;H0:1].[O:2]=[O:3]",
    notes="Ti + O2 -> TiO2, with TiO2 as the graph O=Ti=O, not the rutile "
          "lattice. Bulk titanium passivates; powder can burn. The Kroll "
          "reduction of the chloride is `kroll_reduction`.",
)

CHROMIUM_OXIDATION = ReactionTemplate(
    name="chromium_oxidation",
    reaction_smarts="[Cr+0;X0:1].[Cr+0;X0:2].[Cr+0;X0:3].[Cr+0;X0:4]"
                    ".[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10]"
                    ">>[O:5]=[Cr:1][O:9][Cr:2]=[O:6]"
                    ".[O:7]=[Cr:3][O:10][Cr:4]=[O:8]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="4 Cr + 3 O2 -> 2 Cr2O3, with Cr2O3 as the graph "
          "O=Cr-O-Cr=O, not a lattice. This compact oxide is the "
          "passivating layer on chromium; the alloy chemistry that makes "
          "stainless steel is not represented.",
)

MANGANESE_ACID_DISPLACEMENT = ReactionTemplate(
    name="manganese_acid_displacement",
    reaction_smarts="[Mn+0;X0:1].[H+:2].[H+:3]>>[Mn+2:1].[H+0:2][H+0:3]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    notes="Mn + 2 H+ -> Mn2+ + H2, with a non-oxidising acid. Stronger "
          "oxidants take manganese to MnO2 or permanganate, which are not "
          "written. Net ionic, no counter-ion.",
)

COBALT_ACID_DISPLACEMENT = ReactionTemplate(
    name="cobalt_acid_displacement",
    reaction_smarts="[Co+0;X0:1].[H+:2].[H+:3]>>[Co+2:1].[H+0:2][H+0:3]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    notes="Co + 2 H+ -> Co2+ + H2, with a non-oxidising acid. Cobalt(III) "
          "needs strong oxidation or complexation, which is not written. "
          "Net ionic, no counter-ion.",
)

NICKEL_OXIDATION = ReactionTemplate(
    name="nickel_oxidation",
    reaction_smarts="[Ni+0;X0:1].[Ni+0;X0:2].[O:3]=[O:4]"
                    ">>[O:3]=[Ni:1].[O:4]=[Ni:2]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    notes="2 Ni + O2 -> 2 NiO, with NiO as the graph O=Ni, not a lattice. "
          "The oxide film forms slowly; nickel carbonyl is "
          "`mond_carbonylation` and is a separate route.",
)

TIN_OXIDATION = ReactionTemplate(
    name="tin_oxidation",
    reaction_smarts="[Sn+0;X0:1].[O:2]=[O:3]>>[O:2]=[Sn:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    # Disconnection: the oxide back to the metal and oxygen, which is how it
    # is made. The solid is a lattice; this is one formula unit of it, and
    # neither direction carries the temperature.
    disconnection_smarts="[O:2]=[Sn:1]=[O:3]"
                          ">>[Sn+0;X0;H0:1].[O:2]=[O:3]",
    notes="Sn + O2 -> SnO2, with SnO2 as the graph O=Sn=O, not the "
          "cassiterite lattice. Tin also forms SnO at lower oxygen "
          "activity, which is not written; heating is required.",
)

LEAD_OXIDATION = ReactionTemplate(
    name="lead_oxidation",
    reaction_smarts="[Pb+0;X0:1].[Pb+0;X0:2].[O:3]=[O:4]"
                    ">>[O:3]=[Pb:1].[O:4]=[Pb:2]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    notes="2 Pb + O2 -> 2 PbO, with PbO as the graph O=Pb, not a lattice. "
          "Higher oxides (PbO2, Pb3O4) and the insoluble sulfate crust that "
          "stops lead in sulfuric acid are not written.",
)

MERCURY_OXIDATION = ReactionTemplate(
    name="mercury_oxidation",
    reaction_smarts="[Hg+0;X0:1].[Hg+0;X0:2].[O:3]=[O:4]"
                    ">>[O:3]=[Hg:1].[O:4]=[Hg:2]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    notes="2 Hg + O2 -> 2 HgO, with HgO as the graph O=Hg. The reaction "
          "runs on heating and reverses at higher temperature; neither is "
          "represented. Mercury is below hydrogen in the activity series, "
          "so no acid template is written for it.",
)

MERCURY_SULFIDE_FORMATION = ReactionTemplate(
    name="mercury_sulfide_formation",
    reaction_smarts="[Hg+0;X0:1].[S+0;X0:2]>>[Hg:1]=[S:2]",
    reaction_class="synthesis",
    evidence="literature",
    confidence=0.7,
    # Disconnection: mercury sulfide back to the elements -- cinnabar, which
    # is where the metal comes from. The solid is a lattice; this is one
    # formula unit of it, and neither direction carries the temperature.
    disconnection_smarts="[Hg:1]=[S:2]>>[Hg+0;X0;H0:1].[S+0;X0;H0:2]",
    notes="Hg + S -> HgS, written Hg=S. Sulfur is the atom, not the S8 "
          "ring, and the red and black polymorphs are not represented. "
          "The reaction is why sulfur is used on mercury spills, but its "
          "rate is not represented.",
)

RUBIDIUM_WATER_HYDROGEN = ReactionTemplate(
    name="rubidium_water_hydrogen",
    reaction_smarts="[Rb+0;X0:1].[Rb+0;X0:2].[OH2:3].[OH2:4]"
                    ">>[Rb+:1].[Rb+:2].[OH1-:3].[OH1-:4].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    conditions={"hazard": "reacts explosively with water"},
    notes="2 Rb + 2 H2O -> 2 RbOH + H2, the rubidium counterpart of "
          "`potassium_water_hydrogen`. Faster still: the hydrogen ignites, "
          "which is not represented. Net ionic, no lattice.",
)

RUBIDIUM_CHLORINATION = ReactionTemplate(
    name="rubidium_chlorination",
    reaction_smarts="[Rb+0;X0:1].[Rb+0;X0:2].[Cl:3][Cl:4]"
                    ">>[Rb+:1].[Rb+:2].[Cl-:3].[Cl-:4]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    conditions={"hazard": "ignites in chlorine"},
    notes="2 Rb + Cl2 -> 2 RbCl, written as the ions with nothing to say "
          "they form one lattice. The heat released and the flame are not "
          "represented.",
)

CAESIUM_WATER_HYDROGEN = ReactionTemplate(
    name="caesium_water_hydrogen",
    reaction_smarts="[Cs+0;X0:1].[Cs+0;X0:2].[OH2:3].[OH2:4]"
                    ">>[Cs+:1].[Cs+:2].[OH1-:3].[OH1-:4].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    conditions={"hazard": "reacts explosively with water"},
    notes="2 Cs + 2 H2O -> 2 CsOH + H2, the caesium counterpart of "
          "`potassium_water_hydrogen`. One of the most violent metal-water "
          "reactions; the explosion is not represented. Net ionic, no lattice.",
)

CAESIUM_CHLORINATION = ReactionTemplate(
    name="caesium_chlorination",
    reaction_smarts="[Cs+0;X0:1].[Cs+0;X0:2].[Cl:3][Cl:4]"
                    ">>[Cs+:1].[Cs+:2].[Cl-:3].[Cl-:4]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    conditions={"hazard": "ignites in chlorine"},
    notes="2 Cs + Cl2 -> 2 CsCl, written as the ions with nothing to say "
          "they form one lattice. The heat released and the flame are not "
          "represented.",
)

STRONTIUM_OXIDATION = ReactionTemplate(
    name="strontium_oxidation",
    reaction_smarts="[Sr+0;X0:1].[Sr+0;X0:2].[O:3]=[O:4]"
                    ">>[O:3]=[Sr:1].[O:4]=[Sr:2]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    notes="2 Sr + O2 -> 2 SrO, with SrO as the graph O=Sr, not a lattice. "
          "Strontium also forms the peroxide SrO2 with excess oxygen, which "
          "is not written.",
)

STRONTIUM_WATER_HYDROGEN = ReactionTemplate(
    name="strontium_water_hydrogen",
    reaction_smarts="[Sr+0;X0:1].[OH2:2].[OH2:3]"
                    ">>[Sr+2:1].[OH1-:2].[OH1-:3].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    notes="Sr + 2 H2O -> Sr(OH)2 + H2, written as the ions. Strontium "
          "hydroxide is more soluble than calcium's; the heat and the "
          "vapour of the reaction are not represented.",
)

GALLIUM_ACID_DISPLACEMENT = ReactionTemplate(
    name="gallium_acid_displacement",
    reaction_smarts="[Ga+0;X0:1].[Ga+0;X0:2].[H+:3].[H+:4].[H+:5].[H+:6]."
                    "[H+:7].[H+:8]>>[Ga+3:1].[Ga+3:2].[H+0:3][H+0:4]."
                    "[H+0:5][H+0:6].[H+0:7][H+0:8]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    notes="2 Ga + 6 H+ -> 2 Ga3+ + 3 H2, the gallium counterpart of "
          "`aluminium_acid_displacement`. Gallium is also amphoteric and "
          "dissolves in base, which is not written. Net ionic, no "
          "counter-ion.",
)

INDIUM_ACID_DISPLACEMENT = ReactionTemplate(
    name="indium_acid_displacement",
    reaction_smarts="[In+0;X0:1].[In+0;X0:2].[H+:3].[H+:4].[H+:5].[H+:6]."
                    "[H+:7].[H+:8]>>[In+3:1].[In+3:2].[H+0:3][H+0:4]."
                    "[H+0:5][H+0:6].[H+0:7][H+0:8]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    notes="2 In + 6 H+ -> 2 In3+ + 3 H2, with a non-oxidising acid. "
          "Indium also dissolves in alkali and gives the +1 state in some "
          "salts; neither is written. Net ionic, no counter-ion.",
)

GERMANIUM_OXIDATION = ReactionTemplate(
    name="germanium_oxidation",
    reaction_smarts="[Ge+0;X0:1].[O:2]=[O:3]>>[O:2]=[Ge:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    # Disconnection: the oxide back to the element and oxygen, which is how
    # it is made. The solid is a lattice; this is one formula unit of it,
    # and neither direction carries the temperature.
    disconnection_smarts="[O:2]=[Ge:1]=[O:3]"
                          ">>[Ge+0;X0;H0:1].[O:2]=[O:3]",
    notes="Ge + O2 -> GeO2, with GeO2 as the graph O=Ge=O, not the "
          "germania network. Germanium also forms GeO, which is not "
          "written; heating is required.",
)

SELENIUM_OXIDATION = ReactionTemplate(
    name="selenium_oxidation",
    reaction_smarts="[Se+0;X0:1].[O:2]=[O:3]>>[O:2]=[Se:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    conditions={"hazard": "selenium dioxide is toxic"},
    # Disconnection: the oxide back to the element and oxygen, which is how
    # it is made. The solid is a lattice; this is one formula unit of it,
    # and neither direction carries the temperature.
    disconnection_smarts="[O:2]=[Se:1]=[O:3]"
                          ">>[Se+0;X0;H0:1].[O:2]=[O:3]",
    notes="Se + O2 -> SeO2, with SeO2 as the graph O=Se=O, not the "
          "polymeric solid. Selenium burns with a blue flame; the flame "
          "and the toxicity of the dioxide are not represented.",
)

TELLURIUM_OXIDATION = ReactionTemplate(
    name="tellurium_oxidation",
    reaction_smarts="[Te+0;X0:1].[O:2]=[O:3]>>[O:2]=[Te:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    # Disconnection: the oxide back to the element and oxygen, which is how
    # it is made. The solid is a lattice; this is one formula unit of it,
    # and neither direction carries the temperature.
    disconnection_smarts="[O:2]=[Te:1]=[O:3]"
                          ">>[Te+0;X0;H0:1].[O:2]=[O:3]",
    notes="Te + O2 -> TeO2, with TeO2 as the graph O=Te=O, not the "
          "polymeric solid. Tellurium also forms TeO3 under strong "
          "oxidants, which is not written.",
)

ANTIMONY_OXIDATION = ReactionTemplate(
    name="antimony_oxidation",
    reaction_smarts="[Sb+0;X0:1].[Sb+0;X0:2].[Sb+0;X0:3].[Sb+0;X0:4]"
                    ".[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10]"
                    ">>[O:5]=[Sb:1][O:9][Sb:2]=[O:6]"
                    ".[O:7]=[Sb:3][O:10][Sb:4]=[O:8]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    notes="4 Sb + 3 O2 -> 2 Sb2O3, with Sb2O3 as a two-antimony graph, "
          "not the Sb4O6 cage or the lattice. Antimony also forms Sb2O4 "
          "and Sb2O5, which are not written.",
)

BISMUTH_OXIDATION = ReactionTemplate(
    name="bismuth_oxidation",
    reaction_smarts="[Bi+0;X0:1].[Bi+0;X0:2].[Bi+0;X0:3].[Bi+0;X0:4]"
                    ".[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10]"
                    ">>[O:5]=[Bi:1][O:9][Bi:2]=[O:6]"
                    ".[O:7]=[Bi:3][O:10][Bi:4]=[O:8]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    notes="4 Bi + 3 O2 -> 2 Bi2O3, with Bi2O3 as a two-bismuth graph, not "
          "the lattice. Bismuth also dissolves in nitric acid to Bi3+, "
          "which is not written.",
)

ZIRCONIUM_OXIDATION = ReactionTemplate(
    name="zirconium_oxidation",
    reaction_smarts="[Zr+0;X0:1].[O:2]=[O:3]>>[O:2]=[Zr:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    # Disconnection: the oxide back to the metal and oxygen, which is how it
    # is made. The solid is a lattice; this is one formula unit of it, and
    # neither direction carries the temperature.
    disconnection_smarts="[O:2]=[Zr:1]=[O:3]"
                          ">>[Zr+0;X0;H0:1].[O:2]=[O:3]",
    notes="Zr + O2 -> ZrO2, with ZrO2 as the graph O=Zr=O, not the "
          "zirconia lattice. Bulk zirconium passivates; powder can burn. "
          "Heating is required.",
)

CADMIUM_OXIDATION = ReactionTemplate(
    name="cadmium_oxidation",
    reaction_smarts="[Cd+0;X0:1].[Cd+0;X0:2].[O:3]=[O:4]"
                    ">>[O:3]=[Cd:1].[O:4]=[Cd:2]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    conditions={"hazard": "cadmium and its compounds are toxic"},
    notes="2 Cd + O2 -> 2 CdO, with CdO as the graph O=Cd, not a lattice. "
          "Cadmium vapour is toxic; the vapour and its hazard are not "
          "represented.",
)

CADMIUM_ACID_DISPLACEMENT = ReactionTemplate(
    name="cadmium_acid_displacement",
    reaction_smarts="[Cd+0;X0:1].[H+:2].[H+:3]>>[Cd+2:1].[H+0:2][H+0:3]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.8,
    conditions={"hazard": "cadmium and its compounds are toxic"},
    notes="Cd + 2 H+ -> Cd2+ + H2, with a non-oxidising acid. Cadmium is "
          "below zinc and above copper in the activity series; the series "
          "itself is not represented. Net ionic, no counter-ion.",
)

MOLYBDENUM_OXIDATION = ReactionTemplate(
    name="molybdenum_oxidation",
    reaction_smarts="[Mo+0;X0:1].[Mo+0;X0:2].[O:3]=[O:4].[O:5]=[O:6]."
                    "[O:7]=[O:8]>>[O:3]=[Mo:1](=[O:5])=[O:7]."
                    "[O:4]=[Mo:2](=[O:6])=[O:8]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="2 Mo + 3 O2 -> 2 MoO3, with MoO3 as a three-oxygen graph, not "
          "the layered lattice. Molybdenum also forms MoO2 under limited "
          "oxygen, which is not written.",
)

TUNGSTEN_OXIDATION = ReactionTemplate(
    name="tungsten_oxidation",
    reaction_smarts="[W+0;X0:1].[W+0;X0:2].[O:3]=[O:4].[O:5]=[O:6]."
                    "[O:7]=[O:8]>>[O:3]=[W:1](=[O:5])=[O:7]."
                    "[O:4]=[W:2](=[O:6])=[O:8]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="2 W + 3 O2 -> 2 WO3, with WO3 as a three-oxygen graph, not the "
          "lattice. Tungsten also forms WO2 under limited oxygen, which is "
          "not written; heating is required.",
)

ARSENIC_OXIDATION = ReactionTemplate(
    name="arsenic_oxidation",
    reaction_smarts="[As+0;X0:1].[As+0;X0:2].[As+0;X0:3].[As+0;X0:4]"
                    ".[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10]"
                    ">>[O:5]=[As:1][O:9][As:2]=[O:6]"
                    ".[O:7]=[As:3][O:10][As:4]=[O:8]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    conditions={"hazard": "arsenic and its oxides are acutely toxic"},
    notes="4 As + 3 O2 -> 2 As2O3, written as a two-arsenic graph; the "
          "molecular vapour is As4O6 and the solid is a glass. Both, and "
          "the toxicity, are not represented.",
)

VANADIUM_ACID_DISPLACEMENT = ReactionTemplate(
    name="vanadium_acid_displacement",
    reaction_smarts="[V+0;X0:1].[H+:2].[H+:3]>>[V+2:1].[H+0:2][H+0:3]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    notes="V + 2 H+ -> V2+ + H2, the violet vanadium(II) ion from a "
          "non-oxidising acid. Air oxidises V2+ onwards to V3+, VO2+ and "
          "VO2+, which are not written. Net ionic, no counter-ion.",
)

HAFNIUM_OXIDATION = ReactionTemplate(
    name="hafnium_oxidation",
    reaction_smarts="[Hf+0;X0:1].[O:2]=[O:3]>>[O:2]=[Hf:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.7,
    # Disconnection: the oxide back to the metal and oxygen, which is how it
    # is made. The solid is a lattice; this is one formula unit of it, and
    # neither direction carries the temperature.
    disconnection_smarts="[O:2]=[Hf:1]=[O:3]"
                          ">>[Hf+0;X0;H0:1].[O:2]=[O:3]",
    notes="Hf + O2 -> HfO2, with HfO2 as the graph O=Hf=O, not the hafnia "
          "lattice. Bulk hafnium passivates; powder can burn. Heating is "
          "required.",
)

YTTRIUM_OXIDATION = ReactionTemplate(
    name="yttrium_oxidation",
    reaction_smarts="[Y+0;X0:1].[Y+0;X0:2].[Y+0;X0:3].[Y+0;X0:4]"
                    ".[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10]"
                    ">>[O:5]=[Y:1][O:9][Y:2]=[O:6]"
                    ".[O:7]=[Y:3][O:10][Y:4]=[O:8]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="4 Y + 3 O2 -> 2 Y2O3, with Y2O3 as the graph O=Y-O-Y=O, not "
          "the lattice. Yttrium also forms the fluoride and the oxide "
          "handled by the rare_earths family; neither is this template.",
)

SCANDIUM_OXIDATION = ReactionTemplate(
    name="scandium_oxidation",
    reaction_smarts="[Sc+0;X0:1].[Sc+0;X0:2].[Sc+0;X0:3].[Sc+0;X0:4]"
                    ".[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10]"
                    ">>[O:5]=[Sc:1][O:9][Sc:2]=[O:6]"
                    ".[O:7]=[Sc:3][O:10][Sc:4]=[O:8]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="4 Sc + 3 O2 -> 2 Sc2O3, with Sc2O3 as the graph O=Sc-O-Sc=O, "
          "not the lattice. The rare_earths templates cover scandium "
          "compounds separately; this is the bare metal.",
)

THALLIUM_ACID_DISPLACEMENT = ReactionTemplate(
    name="thallium_acid_displacement",
    reaction_smarts="[Tl+0;X0:1].[Tl+0;X0:2].[H+:3].[H+:4]"
                    ">>[Tl+:1].[Tl+:2].[H+0:3][H+0:4]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    conditions={"hazard": "thallium and its compounds are acutely toxic"},
    notes="2 Tl + 2 H+ -> 2 Tl+ + H2, the thallium(I) ion from a "
          "non-oxidising acid. Thallium(III) and the toxicity are not "
          "represented. Net ionic, no counter-ion.",
)

THALLIUM_OXIDATION = ReactionTemplate(
    name="thallium_oxidation",
    reaction_smarts="[Tl+0;X0:1].[Tl+0;X0:2].[Tl+0;X0:3].[Tl+0;X0:4]"
                    ".[O:5]=[O:6]>>[Tl:1][O:5][Tl:2].[Tl:3][O:6][Tl:4]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    conditions={"hazard": "thallium and its compounds are acutely toxic"},
    notes="4 Tl + O2 -> 2 Tl2O, with Tl2O as the graph Tl-O-Tl, not a "
          "lattice. Thallium(III) oxide Tl2O3 is also formed under "
          "oxidising conditions and is not written.",
)

XENON_DIFLUORIDE_FORMATION = ReactionTemplate(
    name="xenon_difluoride_formation",
    reaction_smarts="[Xe+0;X0:1].[F:2][F:3]>>[F:2][Xe:1][F:3]",
    reaction_class="synthesis",
    evidence="literature",
    confidence=0.6,
    conditions={"hazard": "xenon difluoride is a strong fluorinating agent"},
    # Disconnection: xenon difluoride back to xenon and fluorine, which is
    # how it is made -- heat and a nickel vessel, neither represented.
    disconnection_smarts="[F:2][Xe:1][F:3]>>[Xe+0;X0:1].[F:2][F:3]",
    notes="Xe + F2 -> XeF2, the first binary noble-gas compound to be made. "
          "It needs heat or ultraviolet light and a sealed vessel; none of "
          "that is represented. Xenon tetrafluoride and hexafluoride are "
          "not written.",
)

RUTHENIUM_OXIDATION = ReactionTemplate(
    name="ruthenium_oxidation",
    reaction_smarts="[Ru+0;X0:1].[O:2]=[O:3]>>[O:2]=[Ru:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    # Disconnection: the oxide back to the metal and oxygen, which is how it
    # is made. The solid is a lattice; this is one formula unit of it, and
    # neither direction carries the temperature.
    disconnection_smarts="[O:2]=[Ru:1]=[O:3]"
                          ">>[Ru+0;X0;H0:1].[O:2]=[O:3]",
    notes="Ru + O2 -> RuO2, with RuO2 as the graph O=Ru=O, not the rutile "
          "lattice. Heating is required; ruthenium tetroxide is a separate "
          "oxidant and is not written.",
)

RHODIUM_OXIDATION = ReactionTemplate(
    name="rhodium_oxidation",
    reaction_smarts="[Rh+0;X0:1].[Rh+0;X0:2].[Rh+0;X0:3].[Rh+0;X0:4]"
                    ".[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10]"
                    ">>[O:5]=[Rh:1][O:9][Rh:2]=[O:6]"
                    ".[O:7]=[Rh:3][O:10][Rh:4]=[O:8]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="4 Rh + 3 O2 -> 2 Rh2O3, with Rh2O3 as the graph "
          "O=Rh-O-Rh=O, not a lattice. Heating is required, and the higher "
          "oxide is not written.",
)

IRIDIUM_OXIDATION = ReactionTemplate(
    name="iridium_oxidation",
    reaction_smarts="[Ir+0;X0:1].[O:2]=[O:3]>>[O:2]=[Ir:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    # Disconnection: the oxide back to the metal and oxygen, which is how it
    # is made. The solid is a lattice; this is one formula unit of it, and
    # neither direction carries the temperature.
    disconnection_smarts="[O:2]=[Ir:1]=[O:3]"
                          ">>[Ir+0;X0;H0:1].[O:2]=[O:3]",
    notes="Ir + O2 -> IrO2, with IrO2 as the graph O=Ir=O, not the rutile "
          "lattice. Heating is required.",
)

OSMIUM_OXIDATION = ReactionTemplate(
    name="osmium_oxidation",
    reaction_smarts="[Os+0;X0:1].[O:2]=[O:3].[O:4]=[O:5]"
                    ">>[O:2]=[Os:1](=[O:3])(=[O:4])=[O:5]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    conditions={"hazard": "osmium tetroxide is volatile and acutely toxic"},
    # Disconnection: osmium tetroxide back to the metal and oxygen. This one
    # is a molecule rather than a lattice, and it is volatile and poisonous
    # -- neither fact is represented.
    disconnection_smarts="[O:2]=[Os:1](=[O:3])(=[O:4])=[O:5]"
                          ">>[Os+0;X0:1].[O:2]=[O:3].[O:4]=[O:5]",
    notes="Os + 2 O2 -> OsO4, with OsO4 as the graph O=Os(=O)(=O)=O. "
          "Finely divided osmium oxidises in air; the volatile, toxic "
          "tetroxide is the hazard and is not represented.",
)

NIOBIUM_CHLORINATION = ReactionTemplate(
    name="niobium_chlorination",
    reaction_smarts="[Nb+0;X0:1].[Nb+0;X0:2].[Cl:3][Cl:4].[Cl:5][Cl:6]."
                    "[Cl:7][Cl:8].[Cl:9][Cl:10].[Cl:11][Cl:12]"
                    ">>[Cl:3][Nb:1]([Cl:4])([Cl:5])([Cl:6])[Cl:7]"
                    ".[Cl:8][Nb:2]([Cl:9])([Cl:10])([Cl:11])[Cl:12]",
    reaction_class="synthesis",
    evidence="literature",
    confidence=0.6,
    notes="2 Nb + 5 Cl2 -> 2 NbCl5, with NbCl5 as a five-coordinate graph, "
          "not the dimeric liquid. Heating is required.",
)

TANTALUM_CHLORINATION = ReactionTemplate(
    name="tantalum_chlorination",
    reaction_smarts="[Ta+0;X0:1].[Ta+0;X0:2].[Cl:3][Cl:4].[Cl:5][Cl:6]."
                    "[Cl:7][Cl:8].[Cl:9][Cl:10].[Cl:11][Cl:12]"
                    ">>[Cl:3][Ta:1]([Cl:4])([Cl:5])([Cl:6])[Cl:7]"
                    ".[Cl:8][Ta:2]([Cl:9])([Cl:10])([Cl:11])[Cl:12]",
    reaction_class="synthesis",
    evidence="literature",
    confidence=0.6,
    notes="2 Ta + 5 Cl2 -> 2 TaCl5, with TaCl5 as a five-coordinate graph, "
          "not the dimeric liquid. Heating is required.",
)

RHENIUM_OXIDATION = ReactionTemplate(
    name="rhenium_oxidation",
    reaction_smarts="[Re+0:1].[Re+0:2].[Re+0:3].[Re+0:4]"
                    ".[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10].[O:11]=[O:12]."
                    "[O:13]=[O:14].[O:15]=[O:16].[O:17]=[O:18]"
                    ">>[O:5]=[Re:1](=[O:7])(=[O:9])[O:11][Re:2](=[O:6])"
                    "(=[O:8])=[O:10].[O:12]=[Re:3](=[O:14])(=[O:16])[O:18]"
                    "[Re:4](=[O:13])(=[O:15])=[O:17]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    conditions={"hazard": "rhenium(VII) oxide is corrosive"},
    notes="4 Re + 7 O2 -> 2 Re2O7, with Re2O7 as a bridged pair of "
          "seven-coordinate graphs. Rhenium also forms ReO3 and ReO2, "
          "which are not written; heating is required.",
)

PALLADIUM_OXIDATION = ReactionTemplate(
    name="palladium_oxidation",
    reaction_smarts="[Pd+0;X0:1].[Pd+0;X0:2].[O:3]=[O:4]"
                    ">>[O:3]=[Pd:1].[O:4]=[Pd:2]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="2 Pd + O2 -> 2 PdO, with PdO as the graph O=Pd, not a lattice. "
          "The precious_metals family writes palladium chlorination, which "
          "is a different reaction; PdO is reduced back to Pd on heating.",
)

PLATINUM_OXIDATION = ReactionTemplate(
    name="platinum_oxidation",
    reaction_smarts="[Pt+0;X0:1].[O:2]=[O:3]>>[O:2]=[Pt:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    # Disconnection: the oxide back to the metal and oxygen, which is how it
    # is made. The solid is a lattice; this is one formula unit of it, and
    # neither direction carries the temperature.
    disconnection_smarts="[O:2]=[Pt:1]=[O:3]"
                          ">>[Pt+0;X0;H0:1].[O:2]=[O:3]",
    notes="Pt + O2 -> PtO2, with PtO2 as the graph O=Pt=O, not a lattice. "
          "The precious_metals family writes platinum chlorination, which "
          "is a different reaction; PtO2 decomposes on strong heating.",
)

LANTHANIDE_OXIDATION = ReactionTemplate(
    name="lanthanide_oxidation",
    reaction_smarts=f"[{_TRIVALENT_LANTHANIDES};+0;X0:1]."
                    f"[{_TRIVALENT_LANTHANIDES};+0;X0:2]."
                    f"[{_TRIVALENT_LANTHANIDES};+0;X0:3]."
                    f"[{_TRIVALENT_LANTHANIDES};+0;X0:4]."
                    "[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10]"
                    ">>[O:5]=[*:1][O:9][*:2]=[O:6]"
                    ".[O:7]=[*:3][O:10][*:4]=[O:8]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    notes="4 Ln + 3 O2 -> 2 Ln2O3 for La, Nd, Sm, Eu, Gd, Dy, Ho, Er, Tm, "
          "Yb and Lu, with Ln2O3 as the graph O=Ln-O-Ln=O, not a lattice. "
          "Ce gives CeO2 (`cerium_oxidation`); Pr and Tb give mixed-valence "
          "oxides, which are not written, and Pm is radioactive. Sc and Y "
          "have their own oxidation templates.",
)

CERIUM_OXIDATION = ReactionTemplate(
    name="cerium_oxidation",
    reaction_smarts="[Ce+0;X0:1].[O:2]=[O:3]>>[O:2]=[Ce:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    # Disconnection: the oxide back to the metal and oxygen, which is how it
    # is made. The solid is a lattice; this is one formula unit of it, and
    # neither direction carries the temperature.
    disconnection_smarts="[O:2]=[Ce:1]=[O:3]"
                          ">>[Ce+0;X0;H0:1].[O:2]=[O:3]",
    notes="Ce + O2 -> CeO2, with CeO2 as the graph O=Ce=O, not the fluorite "
          "lattice. Cerium is the exception among the lanthanides: it "
          "oxidises to Ce(IV) in air, and `cerium_air_oxidation` in "
          "rare_earths writes the hydroxide route.",
)

THORIUM_OXIDATION = ReactionTemplate(
    name="thorium_oxidation",
    reaction_smarts="[Th+0;X0:1].[O:2]=[O:3]>>[O:2]=[Th:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.6,
    conditions={"hazard": "thorium is radioactive and finely divided metal "
                           "is pyrophoric"},
    # Disconnection: the oxide back to the metal and oxygen, which is how it
    # is made. The solid is a lattice; this is one formula unit of it, and
    # neither direction carries the temperature.
    disconnection_smarts="[O:2]=[Th:1]=[O:3]"
                          ">>[Th+0;X0;H0:1].[O:2]=[O:3]",
    notes="Th + O2 -> ThO2, with ThO2 as the graph O=Th=O, not the lattice. "
          "Thorium is a naturally occurring radioactive actinide; its "
          "decay and the radiation are not represented. Uranium has its own "
          "family.",
)

PRASEODYMIUM_ACID_DISPLACEMENT = ReactionTemplate(
    name="praseodymium_acid_displacement",
    reaction_smarts="[Pr+0;X0:1].[Pr+0;X0:2].[H+:3].[H+:4].[H+:5].[H+:6]."
                    "[H+:7].[H+:8]>>[Pr+3:1].[Pr+3:2].[H+0:3][H+0:4]."
                    "[H+0:5][H+0:6].[H+0:7][H+0:8]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    notes="2 Pr + 6 H+ -> 2 Pr3+ + 3 H2, with a non-oxidising acid. "
          "Praseodymium burns to Pr6O11, not the simple sesquioxide, so the "
          "oxide is not written; the metal's acid chemistry is. Net ionic, "
          "no counter-ion.",
)

TERBIUM_ACID_DISPLACEMENT = ReactionTemplate(
    name="terbium_acid_displacement",
    reaction_smarts="[Tb+0;X0:1].[Tb+0;X0:2].[H+:3].[H+:4].[H+:5].[H+:6]."
                    "[H+:7].[H+:8]>>[Tb+3:1].[Tb+3:2].[H+0:3][H+0:4]."
                    "[H+0:5][H+0:6].[H+0:7][H+0:8]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    notes="2 Tb + 6 H+ -> 2 Tb3+ + 3 H2, with a non-oxidising acid. "
          "Terbium burns to Tb4O7, not the simple sesquioxide, so the oxide "
          "is not written; the metal's acid chemistry is. Net ionic, no "
          "counter-ion.",
)

PROMETHIUM_ACID_DISPLACEMENT = ReactionTemplate(
    name="promethium_acid_displacement",
    reaction_smarts="[Pm+0;X0:1].[Pm+0;X0:2].[H+:3].[H+:4].[H+:5].[H+:6]."
                    "[H+:7].[H+:8]>>[Pm+3:1].[Pm+3:2].[H+0:3][H+0:4]."
                    "[H+0:5][H+0:6].[H+0:7][H+0:8]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.5,
    conditions={"hazard": "promethium is radioactive"},
    notes="2 Pm + 6 H+ -> 2 Pm3+ + 3 H2, by analogy with the other "
          "lanthanides. Promethium has no stable isotope; its radiation and "
          "decay are not represented. Net ionic, no counter-ion.",
)

TECHNETIUM_OXIDATION = ReactionTemplate(
    name="technetium_oxidation",
    reaction_smarts="[Tc+0:1].[Tc+0:2].[Tc+0:3].[Tc+0:4]"
                    ".[O:5]=[O:6].[O:7]=[O:8].[O:9]=[O:10].[O:11]=[O:12]."
                    "[O:13]=[O:14].[O:15]=[O:16].[O:17]=[O:18]"
                    ">>[O:5]=[Tc:1](=[O:7])(=[O:9])[O:11][Tc:2](=[O:6])"
                    "(=[O:8])=[O:10].[O:12]=[Tc:3](=[O:14])(=[O:16])[O:18]"
                    "[Tc:4](=[O:13])(=[O:15])=[O:17]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.5,
    conditions={"hazard": "technetium is radioactive"},
    notes="4 Tc + 7 O2 -> 2 Tc2O7, the heptoxide, written as a bridged "
          "graph like rhenium's. Technetium has no stable isotope; its "
          "radiation and decay are not represented.",
)

POLONIUM_OXIDATION = ReactionTemplate(
    name="polonium_oxidation",
    reaction_smarts="[Po+0:1].[O:2]=[O:3]>>[O:2]=[Po:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.5,
    conditions={"hazard": "polonium is intensely radioactive and acutely toxic"},
    # Disconnection: the oxide back to the element and oxygen, which is how
    # it is made. The solid is a lattice; this is one formula unit of it,
    # and neither direction carries the temperature.
    disconnection_smarts="[O:2]=[Po:1]=[O:3]"
                          ">>[Po+0;X0;H0:1].[O:2]=[O:3]",
    notes="Po + O2 -> PoO2, with PoO2 as the graph O=Po=O, not a lattice. "
          "Polonium is a rare, intensely radioactive element; its radiation "
          "and decay are not represented.",
)

RADIUM_WATER_HYDROGEN = ReactionTemplate(
    name="radium_water_hydrogen",
    reaction_smarts="[Ra+0;X0:1].[OH2:2].[OH2:3]"
                    ">>[Ra+2:1].[OH1-:2].[OH1-:3].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.6,
    conditions={"hazard": "radium is radioactive and reacts vigorously with water"},
    notes="Ra + 2 H2O -> Ra(OH)2 + H2, written as the ions. Radium is an "
          "alkaline earth, more reactive than barium; its radiation and "
          "decay are not represented.",
)

NEON_PROTONATION = ReactionTemplate(
    name="neon_protonation",
    reaction_smarts="[Ne:1].[H+:2]>>[NeH+:1]",
    reaction_class="association",
    evidence="literature",
    confidence=0.5,
    conditions={"phase": "gas"},
    # Disconnection: protonated neon back to the gas and a proton. The
    # proton is written bare, which is not a species that exists on its own.
    disconnection_smarts="[Ne+;H1:1]>>[Ne+0;H0:1].[H+]",
    notes="Ne + H+ -> NeH+, radiative association: a photon carries the energy off and is not represented. Neon has no stable neutral compounds, so only this gas-phase ion exists.",
)

ARGON_PROTONATION = ReactionTemplate(
    name="argon_protonation",
    reaction_smarts="[Ar:1].[H+:2]>>[ArH+:1]",
    reaction_class="association",
    evidence="literature",
    confidence=0.5,
    conditions={"phase": "gas"},
    # Disconnection: protonated argon back to the gas and a proton. The
    # proton is written bare, which is not a species that exists on its own.
    disconnection_smarts="[Ar+;H1:1]>>[Ar+0;H0:1].[H+]",
    notes="Ar + H+ -> ArH+, radiative association: a photon carries the energy off and is not represented. Argon has no stable neutral compounds, so only this gas-phase ion exists.",
)

KRYPTON_PROTONATION = ReactionTemplate(
    name="krypton_protonation",
    reaction_smarts="[Kr:1].[H+:2]>>[KrH+:1]",
    reaction_class="association",
    evidence="literature",
    confidence=0.5,
    conditions={"phase": "gas"},
    # Disconnection: protonated krypton back to the gas and a proton. The
    # proton is written bare, which is not a species that exists on its own.
    disconnection_smarts="[Kr+;H1:1]>>[Kr+0;H0:1].[H+]",
    notes="Kr + H+ -> KrH+, radiative association: a photon carries the energy off and is not represented. Krypton has no stable neutral compounds under standard conditions; only this gas-phase ion exists.",
)

RADON_PROTONATION = ReactionTemplate(
    name="radon_protonation",
    reaction_smarts="[Rn:1].[H+:2]>>[RnH+:1]",
    reaction_class="association",
    evidence="literature",
    confidence=0.5,
    conditions={"phase": "gas"},
    # Disconnection: protonated radon back to the gas and a proton. The
    # proton is written bare, which is not a species that exists on its own.
    disconnection_smarts="[Rn+;H1:1]>>[Rn+0;H0:1].[H+]",
    notes="Rn + H+ -> RnH+, radiative association: a photon carries the energy off and is not represented. Radon is radioactive and has no stable neutral compounds; its radiation and decay are not represented.",
)

FRANCIUM_WATER_HYDROGEN = ReactionTemplate(
    name="francium_water_hydrogen",
    reaction_smarts="[Fr+0;X0:1].[Fr+0;X0:2].[OH2:3].[OH2:4]"
                    ">>[Fr+:1].[Fr+:2].[OH1-:3].[OH1-:4].[H][H]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.5,
    conditions={"hazard": "francium is highly radioactive"},
    notes="2 Fr + 2 H2O -> 2 FrOH + H2, written as the ions. Francium is an "
          "alkali metal and the most unstable of the naturally occurring "
          "elements; its radiation and decay are not represented.",
)

HYDROGEN_ASTATIDE_FORMATION = ReactionTemplate(
    name="hydrogen_astatide_formation",
    reaction_smarts="[At-:1].[H+:2]>>[H+0:1][At+0:2]",
    reaction_class="acid_base",
    evidence="literature",
    confidence=0.4,
    conditions={"hazard": "astatine is intensely radioactive"},
    notes="At- + H+ -> HAt, net ionic. Astatine is the heaviest halogen and "
          "has no stable isotope; only tracer chemistry is known, so this "
          "is the protonation of the astatide ion and not a preparation. "
          "Its radiation and decay are not represented.",
)

ACTINIUM_ACID_DISPLACEMENT = ReactionTemplate(
    name="actinium_acid_displacement",
    reaction_smarts="[Ac+0;X0:1].[Ac+0;X0:2].[H+:3].[H+:4].[H+:5].[H+:6]."
                    "[H+:7].[H+:8]>>[Ac+3:1].[Ac+3:2].[H+0:3][H+0:4]."
                    "[H+0:5][H+0:6].[H+0:7][H+0:8]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.5,
    conditions={"hazard": "actinium is highly radioactive"},
    notes="2 Ac + 6 H+ -> 2 Ac3+ + 3 H2, by analogy with the lanthanides. "
          "Actinium is a radioactive actinide; its radiation and decay are "
          "not represented. Net ionic, no counter-ion.",
)

PROTACTINIUM_CHLORINATION = ReactionTemplate(
    name="protactinium_chlorination",
    reaction_smarts="[Pa+0;X0:1].[Pa+0;X0:2].[Cl:3][Cl:4].[Cl:5][Cl:6]."
                    "[Cl:7][Cl:8].[Cl:9][Cl:10].[Cl:11][Cl:12]"
                    ">>[Cl:3][Pa:1]([Cl:4])([Cl:5])([Cl:6])[Cl:7]"
                    ".[Cl:8][Pa:2]([Cl:9])([Cl:10])([Cl:11])[Cl:12]",
    reaction_class="synthesis",
    evidence="literature",
    confidence=0.5,
    conditions={"hazard": "protactinium is highly radioactive and toxic"},
    notes="2 Pa + 5 Cl2 -> 2 PaCl5, with PaCl5 as a five-coordinate graph, "
          "not the solid. Protactinium is a rare radioactive actinide; its "
          "radiation and decay are not represented.",
)

# --- uranium: the conversion chemistry, oxide to fluorides to metal ---
#
# Five graph edits, from the metal to uranyl fluoride and back from the
# tetrafluoride. A family, not part of `elements`: a different part of the
# periodic table with its own hazards, and a reader who wants it should be
# able to ask for it by name.
#
# What is NOT here, on purpose: the hydride route and anything nuclear. The
# hydride route is not basic chemistry of the element. The nuclear part
# cannot be written at all: fission, decay and enrichment change nuclei and
# isotope ratios, not bonds, and a reaction SMARTS edits bonds. Nothing in
# this family sees an isotope, so nothing in it is separation, and a template
# that fires here says nothing about enrichment or about a reactor.

URANIUM_OXIDATION = ReactionTemplate(
    name="uranium_oxidation",
    reaction_smarts="[U+0;X0:1].[O:2]=[O:3]>>[O:2]=[U:1]=[O:3]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.5,
    conditions={"hazard": "finely divided uranium is pyrophoric and toxic"},
    # Disconnection: the oxide back to the metal and oxygen, which is how it
    # is made. The solid is a lattice; this is one formula unit of it, and
    # neither direction carries the temperature.
    disconnection_smarts="[O:2]=[U:1]=[O:3]>>[U+0;X0;H0:1].[O:2]=[O:3]",
    notes="U + O2 -> UO2, with UO2 as the graph O=U=O. Uranium in air "
          "mostly gives U3O8, which is not written, and the graph says "
          "nothing about a lattice or a stoichiometry range. Nothing "
          "here is nuclear: the template does not see isotopes.",
)

URANIUM_DIOXIDE_HYDROFLUORINATION = ReactionTemplate(
    name="uranium_dioxide_hydrofluorination",
    reaction_smarts="[O:1]=[U;X2:2]=[O:3].[FH1:4].[FH1:5].[FH1:6].[FH1:7]>>"
                    "[F:4][U:2]([F:5])([F:6])[F:7].[OH2:1].[OH2:3]",
    reaction_class="synthesis",
    evidence="literature",
    confidence=0.8,
    conditions={"hazard": "hydrogen fluoride is acutely toxic"},
    notes="UO2 + 4 HF -> UF4 + 2 H2O, the step that makes the "
          "tetrafluoride. HF is the neutral molecule. Hydrogen fluoride "
          "is acutely toxic and corrosive, and nothing here represents "
          "that; neither the conditions nor the lattice are written. The "
          "uranium is capped at two neighbours, so uranyl fluoride, which "
          "also holds an O=U=O, is refused.",
)

URANIUM_TETRAFLUORIDE_FLUORINATION = ReactionTemplate(
    name="uranium_tetrafluoride_fluorination",
    reaction_smarts="[F:1][U;X4:2]([F:3])([F:4])[F:5].[F:6][F:7]>>"
                    "[F:1][U:2]([F:3])([F:4])([F:5])([F:6])[F:7]",
    reaction_class="synthesis",
    evidence="literature",
    confidence=0.8,
    conditions={"hazard": "fluorine and uranium hexafluoride are corrosive and toxic"},
    # Disconnection: the hexafluoride back to the tetrafluoride and
    # fluorine. Says nothing about the enrichment this compound exists for.
    disconnection_smarts="[F:1][U:2]([F:3])([F:4])([F:5])([F:6])[F:7]"
                          ">>[F:1][U;X4:2]([F:3])([F:4])[F:5].[F:6][F:7]",
    notes="UF4 + F2 -> UF6. The hexafluoride is the volatile compound; "
          "the template is a graph edit and says nothing of its "
          "volatility, its corrosiveness or the fluorine it needs. "
          "Isotopes are not seen, so nothing here is separation. The "
          "uranium is capped at four neighbours, so the UF4 inside UF6 is "
          "not read as a UF4.",
)

URANIUM_HEXAFLUORIDE_HYDROLYSIS = ReactionTemplate(
    name="uranium_hexafluoride_hydrolysis",
    reaction_smarts="[F:1][U;X6:2]([F:3])([F:4])([F:5])([F:6])[F:7].[OH2:8]."
                    "[OH2:9]>>[O:8]=[U:2](=[O:9])([F:1])[F:3].[FH1:4].[FH1:5]."
                    "[FH1:6].[FH1:7]",
    reaction_class="hydrolysis",
    evidence="literature",
    confidence=0.8,
    conditions={"hazard": "releases hydrogen fluoride"},
    notes="UF6 + 2 H2O -> UO2F2 + 4 HF. Uranyl fluoride as the graph "
          "O=U(=O)(F)F, the ion pair and the hydration are not written. "
          "Which two fluorines stay is arbitrary; they are equivalent. "
          "The hydrogen fluoride released is the hazard and is not "
          "represented. The uranium is capped at six neighbours.",
)

URANIUM_TETRAFLUORIDE_REDUCTION = ReactionTemplate(
    name="uranium_tetrafluoride_reduction",
    reaction_smarts="[F:1][U;X4:2]([F:3])([F:4])[F:5].[Mg+0;X0:6].[Mg+0;X0:7]"
                    ">>[UH0:2].[F:1][Mg:6][F:3].[F:4][Mg:7][F:5]",
    reaction_class="reduction",
    evidence="literature",
    confidence=0.6,
    conditions={"hazard": "highly exothermic; finely divided uranium is "
                           "pyrophoric and toxic"},
    notes="UF4 + 2 Mg -> U + 2 MgF2, the magnesiothermic reduction that makes "
          "uranium metal. The sealed bomb, the MgF2 slag and the conditions "
          "are not represented, nor is the pyrophoric and toxic nature of the "
          "product. Which fluorines pair with which magnesium is a mapping "
          "choice. The uranium is capped at four neighbours, so the UF4 inside "
          "UF6 is not read as a UF4. Nothing here is nuclear: isotopes are "
          "not seen.",
)

#: Reaction families, each registered from the tests that exercise it.
GROUPS: dict[str, tuple[ReactionTemplate, ...]] = {
    "haber_process": (
        HABER,
        AMMONIA_DECOMPOSITION,
        HABER_REVERSIBLE,
    ),
    "contact_process": (
        BURN_SULFUR,
        SO2_OXIDATION,
        OLEUM_FORMATION,
        OLEUM_DILUTION,
        DIRECT_HYDRATION,
    ),
    "fischer_tropsch": (
        FT_METHANATION,
        FT_CHAIN_GROWTH_N2,
        WATER_GAS_SHIFT,
    ),
    "birkeland_eyde": (
        ARC,
        NO_OXIDATION,
        DISPROPORTIONATION,
        ZELDOVICH_1,
        ZELDOVICH_2,
    ),
    "enzyme_reactions": (
        FUMARASE,
        PROTEASE,
        DECARBOXYLASE,
    ),
    "metal_catalysis": (
        OXIDATIVE_ADDITION,
        TRANSMETALATION,
        REDUCTIVE_ELIMINATION,
    ),
    "metal_chelation": (
        COMPLEXATION,
        CHELATION,
    ),
    "krebs_cycle": (
        CITRATE_SYNTHASE,
        ACONITASE_DEHYDRATION,
        ISOCITRATE_DH,
        SUCCINATE_DH,
        MALATE_DH,
    ),
    "nitrogenase": (
        NITROGENASE,
        ATP_HYDROLYSIS,
    ),
    "electrolysis": (
        WATER_ELECTROLYSIS,
        DEUTERIUM_OXIDE_ELECTROLYSIS,
        TRITIUM_OXIDE_ELECTROLYSIS,
    ),
    "gold_chloride": (
        GOLD_CHLORIDE_COMPLEXATION,
    ),
    "cumene_process": (
        CUMENE_ALKYLATION,
        CUMENE_AUTOXIDATION,
        HOCK_CLEAVAGE,
    ),
    "solvay_process": (
        SOLVAY_BICARBONATE,
        SODA_ASH_CALCINATION,
        LIME_SLAKING,
        AMMONIA_RECOVERY,
    ),
    "chlor_alkali": (
        BRINE_ELECTROLYSIS,
        HYPOCHLORITE_FORMATION,
    ),
    "metal_displacement": (
        ZINC_DISPLACES_COPPER,
        IRON_DISPLACES_COPPER,
        COPPER_DISPLACES_SILVER,
    ),
    "ozone": (
        OZONE_FORMATION,
        OZONE_PHOTOLYSIS,
        OZONE_RECOMBINATION,
        NO_OZONE_DEPLETION,
        NO2_PHOTOLYSIS_BY_OXYGEN,
        OZONIDE_FORMATION,
        OZONIDE_REDUCTIVE_CLEAVAGE,
    ),
    "maillard": (
        MAILLARD_SCHIFF_BASE,
        AMADORI_REARRANGEMENT,
    ),
    "metallurgy": (
        SULFIDE_ROASTING,
        LIMESTONE_CALCINATION,
        SLAG_FORMATION,
        BOUDOUARD,
        IRON_ORE_REDUCTION,
        CARBOTHERMIC_REDUCTION,
        OXIDE_REDUCTION_BY_CO,
        MATTE_CONVERTING,
        THERMITE,
        HALL_HEROULT,
        KROLL,
        COPPER_CEMENTATION,
        GOLD_ZINC_PRECIPITATION,
        MOND_DECOMPOSITION,
        MOND_CARBONYLATION,
    ),
    "precious_metals": (
        CYANIDE_LEACH_OXYGEN,
        CYANIDE_LEACH_PEROXIDE,
        SILVER_SULFIDE_CYANIDATION,
        SILVER_ZINC_PRECIPITATION,
        CYANIDE_PEROXIDE_DETOXIFICATION,
        SILVER_CHLORIDE_THIOSULFATE_LEACH,
        AQUA_REGIA_DISSOLUTION,
        GOLD_CHLORINATION,
        PLATINUM_CHLORINATION,
        PALLADIUM_CHLORINATION,
        GOLD_FERROUS_REDUCTION,
        PLATINUM_ZINC_CEMENTATION,
        PALLADIUM_ZINC_CEMENTATION,
        PALLADIUM_AMMINE_FORMATION,
        NITRIC_ACID_PARTING,
        SILVER_COPPER_CEMENTATION,
        SILVER_CHLORIDE_ZINC_REDUCTION,
        MILLER_CHLORINATION,
    ),
    "helium": (
        HELIUM_PROTONATION,
        HELIUM_DIHYDROGEN_CATION_EXCHANGE,
        HELIUM_HYDRIDE_HYDROGEN_EXCHANGE,
        HELIUM_HYDRIDE_H3_FORMATION,
        HELIUM_HYDRIDE_WATER_PROTONATION,
        HELIUM_HYDRIDE_AMMONIA_PROTONATION,
        HELIUM_HYDRIDE_CO2_PROTONATION,
        HELIUM_ION_N2_CHARGE_TRANSFER,
        HELIUM_ION_N2_DISSOCIATION,
        HELIUM_ISOTOPE_CHARGE_TRANSFER,
        HELIUM_ION_CO_DISSOCIATION,
    ),
    "photosynthesis": (
        PHOTOSYSTEM_II,
        ATP_SYNTHASE,
        RUBISCO_CARBOXYLATION,
        RUBISCO_OXYGENATION,
        PHOSPHOGLYCERATE_KINASE,
        GLYCERALDEHYDE_PHOSPHATE_DH,
        TRIOSE_PHOSPHATE_ISOMERASE,
        CALVIN_ALDOLASE,
        CALVIN_BISPHOSPHATASE,
        TRANSKETOLASE,
        RIBOSE_PHOSPHATE_ISOMERASE,
        RIBULOSE_PHOSPHATE_EPIMERASE,
        PHOSPHORIBULOKINASE,
    ),
    "human_hormones": (
        TYROSINE_HYDROXYLASE,
        AROMATIC_AMINO_ACID_DECARBOXYLASE,
        DOPAMINE_BETA_HYDROXYLASE,
        PHENYLETHANOLAMINE_N_METHYLTRANSFERASE,
        HYDROXYSTEROID_17BETA_DEHYDROGENASE,
        STEROID_5ALPHA_REDUCTASE,
        THYROID_PEROXIDASE_IODINATION,
    ),
    "discovery": (
        DEHYDRATION,
    ),
    "petrochemistry": (
        STEAM_CRACKING,
        PARAFFIN_DEHYDROGENATION,
        CATALYTIC_CRACKING,
        HYDROCRACKING,
        NAPHTHENE_DEHYDROGENATION,
        DEHYDROCYCLIZATION,
        ALKANE_ISOMERIZATION,
        REFINERY_ALKYLATION,
        OLEFIN_DIMERIZATION,
        MTBE_ETHERIFICATION,
        THIOL_HYDRODESULFURIZATION,
        THIOPHENE_HYDRODESULFURIZATION,
        CLAUS_PROCESS,
    ),
    "basic_chemistry": (
        METHANE_COMBUSTION,
        SILVER_CHLORIDE_PRECIPITATION,
        METAL_ACID_DISPLACEMENT,
        CARBONATE_ACIDIFICATION,
        MINERAL_ACID_NEUTRALIZATION,
        ALKOXIDE_FORMATION,
        E2_DEHYDROHALOGENATION,
        ALDOL_ADDITION,
        GRIGNARD_ADDITION,
        AROMATIC_NITRATION,
        NUCLEOPHILIC_AROMATIC_SUBSTITUTION,
        CARBOXYLIC_ACID_REDUCTION,
    ),
    "acid_base": (
        PHENOL_DEPROTONATION,
        AMMONIUM_DEPROTONATION,
        PRIMARY_AMMONIUM_DEPROTONATION,
        SECONDARY_AMMONIUM_DEPROTONATION,
        TERTIARY_AMMONIUM_DEPROTONATION,
        AMINE_PROTONATION,
        CARBOXYLATE_PROTONATION,
        HYDROHALIC_ACID_NEUTRALIZATION,
        BICARBONATE_ACIDIFICATION,
        AMMONIUM_CARBOXYLATE_FORMATION,
    ),
    "elements": (
        HYDROGEN_CHLORINE_COMBUSTION,
        PHOSPHORUS_COMBUSTION,
        PHOSPHORUS_PENTOXIDE_HYDRATION,
        POTASSIUM_WATER_HYDROGEN,
        POTASSIUM_CHLORINATION,
        IRON_OXIDATION,
        IRON_ACID_DISPLACEMENT,
        COPPER_OXIDATION,
        COPPER_CHLORINATION,
        COPPER_NITRIC_ACID_DISSOLUTION,
        SILVER_TARNISH,
        LITHIUM_WATER_HYDROGEN,
        LITHIUM_CHLORINATION,
        SODIUM_CHLORINATION,
        MAGNESIUM_COMBUSTION,
        MAGNESIUM_ACID_DISPLACEMENT,
        CALCIUM_WATER_HYDROGEN,
        CALCIUM_COMBUSTION,
        ALUMINIUM_OXIDATION,
        ALUMINIUM_ACID_DISPLACEMENT,
        ZINC_OXIDATION,
        SILICON_OXIDATION,
        IRON_SULFIDE_FORMATION,
        HYDROGEN_SULFIDE_FORMATION,
        CHLORINE_DISPLACES_BROMIDE,
        CHLORINE_DISPLACES_IODIDE,
        BROMINE_DISPLACES_IODIDE,
        HYDROGEN_BROMINE_COMBUSTION,
        BERYLLIUM_OXIDATION,
        BORON_OXIDATION,
        BARIUM_OXIDATION,
        BARIUM_WATER_HYDROGEN,
        TITANIUM_OXIDATION,
        CHROMIUM_OXIDATION,
        MANGANESE_ACID_DISPLACEMENT,
        COBALT_ACID_DISPLACEMENT,
        NICKEL_OXIDATION,
        TIN_OXIDATION,
        LEAD_OXIDATION,
        MERCURY_OXIDATION,
        MERCURY_SULFIDE_FORMATION,
        RUBIDIUM_WATER_HYDROGEN,
        RUBIDIUM_CHLORINATION,
        CAESIUM_WATER_HYDROGEN,
        CAESIUM_CHLORINATION,
        STRONTIUM_OXIDATION,
        STRONTIUM_WATER_HYDROGEN,
        GALLIUM_ACID_DISPLACEMENT,
        INDIUM_ACID_DISPLACEMENT,
        GERMANIUM_OXIDATION,
        SELENIUM_OXIDATION,
        TELLURIUM_OXIDATION,
        ANTIMONY_OXIDATION,
        BISMUTH_OXIDATION,
        ZIRCONIUM_OXIDATION,
        CADMIUM_OXIDATION,
        CADMIUM_ACID_DISPLACEMENT,
        MOLYBDENUM_OXIDATION,
        TUNGSTEN_OXIDATION,
        ARSENIC_OXIDATION,
        VANADIUM_ACID_DISPLACEMENT,
        HAFNIUM_OXIDATION,
        YTTRIUM_OXIDATION,
        SCANDIUM_OXIDATION,
        THALLIUM_ACID_DISPLACEMENT,
        THALLIUM_OXIDATION,
        XENON_DIFLUORIDE_FORMATION,
        RUTHENIUM_OXIDATION,
        RHODIUM_OXIDATION,
        IRIDIUM_OXIDATION,
        OSMIUM_OXIDATION,
        NIOBIUM_CHLORINATION,
        TANTALUM_CHLORINATION,
        RHENIUM_OXIDATION,
        PALLADIUM_OXIDATION,
        PLATINUM_OXIDATION,
        LANTHANIDE_OXIDATION,
        CERIUM_OXIDATION,
        THORIUM_OXIDATION,
        PRASEODYMIUM_ACID_DISPLACEMENT,
        TERBIUM_ACID_DISPLACEMENT,
        PROMETHIUM_ACID_DISPLACEMENT,
        TECHNETIUM_OXIDATION,
        POLONIUM_OXIDATION,
        RADIUM_WATER_HYDROGEN,
        FRANCIUM_WATER_HYDROGEN,
        HYDROGEN_ASTATIDE_FORMATION,
        ACTINIUM_ACID_DISPLACEMENT,
        PROTACTINIUM_CHLORINATION,
        NEON_PROTONATION,
        ARGON_PROTONATION,
        KRYPTON_PROTONATION,
        RADON_PROTONATION,
    ),
    "uranium": (
        URANIUM_OXIDATION,
        URANIUM_DIOXIDE_HYDROFLUORINATION,
        URANIUM_TETRAFLUORIDE_FLUORINATION,
        URANIUM_HEXAFLUORIDE_HYDROLYSIS,
        URANIUM_TETRAFLUORIDE_REDUCTION,
    ),
    "strong_acid_base": (
        HYDROHALIC_ACID_IONIZATION,
        NITRIC_ACID_IONIZATION,
        SULFURIC_ACID_IONIZATION,
        PERCHLORIC_ACID_IONIZATION,
        HYDRONIUM_NEUTRALIZATION,
        STRONG_OXOACID_NEUTRALIZATION,
        ALKALI_HYDROXIDE_DISSOCIATION,
        ALKALINE_EARTH_HYDROXIDE_DISSOCIATION,
        HYDROXIDE_CO2_ABSORPTION,
    ),
    "fertilizer": (
        STEAM_METHANE_REFORMING,
        AMMONIA_OXIDATION,
        AMMONIUM_NITRATE_FORMATION,
        AMMONIUM_SULFATE_FORMATION,
        AMMONIUM_CARBAMATE_FORMATION,
        CARBAMATE_DEHYDRATION,
        WET_PROCESS_PHOSPHORIC_ACID,
        SINGLE_SUPERPHOSPHATE_FORMATION,
        TRIPLE_SUPERPHOSPHATE_FORMATION,
        MONOAMMONIUM_PHOSPHATE_FORMATION,
        DIAMMONIUM_PHOSPHATE_FORMATION,
    ),
    "wood_pyrolysis": (
        CELLULOSE_TRANSGLYCOSYLATION,
        GLYCOSIDE_HYDROLYSIS,
        PYRANOSE_RING_OPENING,
        SUGAR_RETRO_ALDOL,
        PENTOSE_TO_FURFURAL,
        HEXOSE_TO_HMF,
        LEVOGLUCOSAN_CHARRING,
        LIGNIN_BETA_ETHER_CLEAVAGE,
        METHOXYARENE_DEMETHYLATION,
        METHOXYARENE_DEMETHOXYLATION,
        ACETIC_ACID_KETONIZATION,
        ALDEHYDE_DECARBONYLATION,
    ),
    "hydrogen": (
        METHANE_PYROLYSIS,
        SODIUM_WATER_HYDROGEN,
        ALUMINIUM_CAUSTIC_HYDROLYSIS,
        MAGNESIUM_HYDRIDE_FORMATION,
        MAGNESIUM_HYDRIDE_RELEASE,
        CALCIUM_HYDRIDE_HYDROLYSIS,
        BOROHYDRIDE_HYDROLYSIS,
        AMMONIA_BORANE_DEHYDROGENATION,
        TOLUENE_HYDROGENATION,
        METHYLCYCLOHEXANE_DEHYDROGENATION,
        CO2_HYDROGENATION_TO_FORMIC_ACID,
        FORMIC_ACID_DEHYDROGENATION,
        HYDROGEN_OXIDATION,
        DEUTERIUM_COMBUSTION,
        IRON_OXIDE_HYDROGEN_REDUCTION,
        CO2_METHANATION,
    ),
    "syngas": (
        CARBON_STEAM_GASIFICATION,
        CARBON_HYDROGASIFICATION,
        CARBON_PARTIAL_OXIDATION,
        CARBON_COMBUSTION,
        METHANE_DRY_REFORMING,
        METHANE_PARTIAL_OXIDATION,
        REVERSE_WATER_GAS_SHIFT,
        METHANOL_SYNTHESIS,
    ),
    "rare_earths": (
        BASTNASITE_ROASTING,
        RARE_EARTH_HYDROXIDE_PRECIPITATION,
        CERIUM_AIR_OXIDATION,
        EUROPIUM_ZINC_REDUCTION,
        RARE_EARTH_SOLVENT_EXTRACTION,
        RARE_EARTH_OXALATE_CALCINATION,
        RARE_EARTH_OXIDE_FLUORINATION,
        CALCIOTHERMIC_REDUCTION,
        LANTHANOTHERMIC_REDUCTION,
        RARE_EARTH_METAL_HYDROLYSIS,
        RARE_EARTH_EDTA_COMPLEXATION,
        SAMARIUM_DIIODIDE_FORMATION,
        SAMARIUM_PINACOL_COUPLING,
        CERIMETRIC_IRON_OXIDATION,
        CERIC_HYDROQUINONE_OXIDATION,
        LUCHE_REDUCTION,
    ),
    "supercritical_co2": (
        CARBONIC_ACID_FORMATION,
        ALKYLCARBONIC_ACID_FORMATION,
        CARBAMIC_ACID_FORMATION,
        PEROXYCARBONIC_ACID_FORMATION,
        EPOXIDE_CARBONATION,
        DIALKYL_CARBONATE_FORMATION,
        CO2_HYDROGENATION_TO_FORMATE_ESTER,
        CO2_HYDROGENATION_TO_FORMAMIDE,
        KOLBE_SCHMITT_CARBOXYLATION,
    ),
    "sugars": (
        FISCHER_GLYCOSIDATION,
        GLYCOSYLAMINE_FORMATION,
        ALDOSE_REDUCTION_TO_ALDITOL,
        KILIANI_CYANOHYDRIN,
    ),
    "steam": (
        METHANOL_STEAM_REFORMING,
        ETHANOL_STEAM_REFORMING,
        ETHANE_STEAM_REFORMING,
        TOLUENE_STEAM_DEALKYLATION,
        IRON_STEAM_OXIDATION,
        ZINC_STEAM_OXIDATION,
        MAGNESIUM_STEAM_OXIDATION,
        CALCIUM_CARBIDE_HYDROLYSIS,
    ),
}


def group(name: str) -> list[ReactionTemplate]:
    """A fresh list of one family's templates."""
    try:
        return [replace(t) for t in GROUPS[name]]
    except KeyError:
        raise KeyError(f"No reaction family named {name!r}. "
                       f"Known: {', '.join(sorted(GROUPS))}") from None


def groups() -> list[str]:
    """Every reaction family the library defines."""
    return sorted(GROUPS)


def all_templates() -> list[ReactionTemplate]:
    """Every shipped template: the organic set plus every family.

    Decoys excluded, always. Useful for a coverage question ("what can this
    library express?"); a poor default for a search, which is why
    `default_engine()` does not use it.
    """
    return standard_templates() + [replace(t)
                                   for family in GROUPS.values()
                                   for t in family]


#: What the organic set is called where families are named by string: it is
#: not in `GROUPS`, and `chemtrans explore --family organic` has to mean
#: something.
ORGANIC_FAMILY = "organic"

#: Every family at once, the organic set included.
ALL_FAMILIES = "all"


def templates_for(families: Sequence[str]) -> list[ReactionTemplate]:
    """Fresh copies of the named families' templates, deduplicated.

    Names are `groups()`, `'organic'` for the standard set, or `'all'` for
    everything shipped. An empty sequence is the standard set, which is what
    every caller defaulted to when families could not be named at all.

    Deduplicated because the organic set and a family may both be asked for
    and `ChemTransEngine` refuses a duplicate name; first mention wins, so
    the order a caller gave is kept.
    """
    if not families:
        return standard_templates()
    if ALL_FAMILIES in families:
        return all_templates()
    chosen: list[ReactionTemplate] = []
    seen: set[str] = set()
    for name in families:
        family = (standard_templates() if name == ORGANIC_FAMILY
                  else group(name))
        for item in family:
            if item.name not in seen:
                seen.add(item.name)
                chosen.append(item)
    return chosen


def family_names() -> list[str]:
    """Every name `templates_for` accepts, in the order a help text wants
    them: the organic set, then the families, then everything."""
    return [ORGANIC_FAMILY, *groups(), ALL_FAMILIES]


# ==========================================================================
# Decoys: the templates curated to be WRONG
# ==========================================================================
#
# The engine's defences -- sanitization, charge conservation, atom
# accounting -- are exercised all over the suite by reactions that PASS
# them. That shows they do not reject good chemistry. It does not show they
# reject bad chemistry, and a validator never seen failing is not known to
# work.
#
# So the known-wrong templates are registered here, each with the check that
# catches it, the input that exposes it, and the stage it fails at --
# validation, or sanitization before validation ever runs. Three of them
# were defined twice in different test files before this registry existed,
# with the same SMARTS and different names.
#
# A decoy is NOT shipped: `_STANDARD` and `DECOYS` are disjoint, which
# `tests/test_decoys.py` checks. `decoy_templates()` is for tests and for a
# curator who wants to see what a broken template looks like.


@dataclass(frozen=True)
class Decoy:
    """One deliberately wrong template, and what rejects it.

    `caught_by` is the key in `ValidationReport.checks` that comes back
    False. A decoy whose check starts passing is either fixed chemistry
    recorded as broken, or a validator that has stopped working; both are
    failures and the test suite reports them as such.

    `stage` says where the defect surfaces, and the three cases need asking
    about differently. A decoy caught at `validation` produces a product
    set, so `predict` returns a prediction whose report names the failed
    check. One caught at `product_sanitization` never gets that far: RDKit
    refuses the product, `predict` returns nothing at all, and only
    `diagnose` distinguishes that from a template which matched nothing.

    A decoy at `scope` is caught by **nothing**, and carries an empty
    `caught_by` to say so. Its products sanitize, its charge balances and
    every atom is accounted for; what is wrong is which substrates the
    SMARTS accepts, and no validator has an opinion about that. Recording
    one asserts the gap rather than closing it: `tests/test_decoys.py`
    checks that the shipped template of the same transformation refuses the
    input this version accepts, and that it still fires on the sound one.
    Both were found by reading what `explore` returned, which is the only
    way either could have been found -- a conservation law cannot reject a
    finding that obeys it and is still wrong.

    A decoy at `product_connectivity` is also caught by nothing, and is a
    different mistake: the substrate is the right one and the graph written
    for it is wrong. Conservation is blind to this by construction -- moving
    a bond keeps every atom and every charge -- so a template that cleaves
    the chain it was meant to reduce passes all four checks and returns two
    radicals. What discriminates is the shipped template of the same
    transformation, on the same input, returning the intact molecule;
    `tests/test_decoys.py` asserts the fragment counts differ.
    """
    template: ReactionTemplate
    caught_by: str
    counterexample: str
    stage: str = "validation"

    @property
    def name(self) -> str:
        return self.template.name

    def build(self) -> ReactionTemplate:
        """A fresh template, for the same reason `standard_templates` does."""
        return replace(self.template)


#: Every known-wrong template, kept out of the shipped library.
DECOYS: tuple[Decoy, ...] = (
    Decoy(
        ReactionTemplate(
            name="ketone_reduction_implicit_hydride",
            reaction_smarts="[C:1][C:2](=[O:3])[C:4]>>[C:1][CH1:2]([OH:3])[C:4]",
            reaction_class="reduction",
            evidence="literature",
            confidence=0.5,
            notes="Not usable: the hydride source is implicit, so the "
                  "product's two hydrogens have no origin.",
        ),
        caught_by="no_atoms_created",
        counterexample="CC(C)=O alone gives CC(C)O: atom_delta {'H': 2}, two "
                       "hydrogens from nowhere. KETONE_REDUCTION ships "
                       "instead, with the reductant written out.",
    ),
    Decoy(
        ReactionTemplate(
            name="reduction_without_a_reductant",
            reaction_smarts="[C:1][C:2](=[O:3])[C:4]>>[C:1][CH1:2]([OH:3])[C:4]",
            reaction_class="reduction",
            evidence="hypothesis",
            confidence=0.3,
            notes="The same defect as ketone_reduction_implicit_hydride, "
                  "under the name tests/test_discovery.py gave it.",
        ),
        caught_by="no_atoms_created",
        counterexample="CC(C)=O alone gives CC(C)O: atom_delta {'H': 2}, so "
                       "explore(require_valid=True) returns nothing at all.",
    ),
    Decoy(
        ReactionTemplate(
            name="amide_activation_run_forwards",
            # ACTIVE_ESTER_AMINOLYSIS's reverse SMARTS, shipped as a forward
            # template. It is a sound disconnection and not a reaction: the
            # succinimidyl group it writes is a choice of reagent, so run
            # forwards it conjures one out of the amide.
            reaction_smarts="[C:1](=[O:2])[NX3:3]"
                            ">>[C:1](=[O:2])ON1C(=O)CCC1=O.[NX3:3]",
            reaction_class="acyl_substitution",
            evidence="hypothesis",
            confidence=0.1,
            notes="Not usable forwards: a reverse template names the bond "
                  "that breaks, not where the reagent came from.",
        ),
        caught_by="no_atoms_created",
        counterexample="N-methylacetamide alone gives succinimidyl acetate "
                       "and methylamine: atom_delta {'C': 4, 'H': 5, 'N': 1, "
                       "'O': 3}, a whole N-hydroxysuccinimide from nowhere. "
                       "Every species sanitizes and the charge balances.",
    ),
    Decoy(
        ReactionTemplate(
            name="anode_half_reaction_missing_electrons",
            # Should be 2 H2O -> O2 + 4 H+ + 4 e-
            reaction_smarts="[OH2:1].[OH2:2]>>[O+0:1]=[O+0:2].[H+].[H+].[H+].[H+]",
            reaction_class="oxidation",
            evidence="hypothesis",
            confidence=0.1,
            notes="Not usable: the four electrons cannot be written.",
        ),
        caught_by="charge_conserved",
        counterexample="Two waters give O2 and four protons: net charge +4 "
                       "against an expected 0, which is exactly the four "
                       "electrons that could not be written. Every species "
                       "sanitizes, so nothing else would catch it.",
    ),
    Decoy(
        ReactionTemplate(
            name="cathode_half_reaction_missing_electrons",
            # Should be 2 H2O + 2 e- -> H2 + 2 OH-
            reaction_smarts="[OH2:1].[OH2:2]>>[H][H].[OH-:1].[OH-:2]",
            reaction_class="reduction",
            evidence="hypothesis",
            confidence=0.1,
            notes="Not usable: the two electrons cannot be written.",
        ),
        caught_by="charge_conserved",
        counterexample="Two waters give H2 and two hydroxides: net charge -2 "
                       "against an expected 0, the two electrons the "
                       "half-reaction consumes.",
    ),
    Decoy(
        ReactionTemplate(
            name="nitrogenase_missing_electrons",
            reaction_smarts="[N:1]#[N:2].[H+:3].[H+:4].[H+:5].[H+:6].[H+:7]"
                            ".[H+:8].[H+:9].[H+:10]"
                            ">>[N+0:1]([H+0:3])([H+0:4])[H+0:5]"
                            ".[N+0:2]([H+0:6])([H+0:7])[H+0:8].[H+0:9][H+0:10]",
            reaction_class="reduction",
            evidence="literature",
            confidence=0.6,
            notes="Not usable: the eight electrons cannot be written.",
        ),
        caught_by="charge_conserved",
        counterexample="N#N with eight protons gives 2 NH3 and H2 at net "
                       "charge 0 where +8 was supplied: the right atoms, and "
                       "an imbalance of exactly the eight electrons.",
    ),
    Decoy(
        ReactionTemplate(
            name="grignard_addition_without_workup",
            # Should stop at the magnesium alkoxide; see GRIGNARD_ADDITION.
            reaction_smarts="[C:1]=[O:2].[C:3][Mg:4][Br:5]"
                            ">>[C:1]([C:3])[O:2].[Mg:4][Br:5]",
            reaction_class="addition",
            evidence="hypothesis",
            confidence=0.3,
            notes="Not usable: the alcohol's O-H comes from nowhere, and the "
                  "magnesium is left holding a hydrogen it was never given.",
        ),
        caught_by="no_atoms_created",
        counterexample="CC=O with C[Mg]Br gives CC(C)O and [MgH][Br]: "
                       "atom_delta {'H': 2}, both invented to fill the "
                       "valences the aqueous workup would have filled. "
                       "GRIGNARD_ADDITION ships instead and stops at the "
                       "alkoxide.",
    ),
    Decoy(
        ReactionTemplate(
            name="michael_addition_losing_the_charge",
            # Should give the adduct enolate; see MICHAEL_ADDITION.
            reaction_smarts="[C:1]=[C:2][C:3]=[O:4].[C-:5]#[N:6]"
                            ">>[N:6]#[C+0:5][C:1][CH1:2][C:3]=[O:4]",
            reaction_class="conjugate_addition",
            evidence="hypothesis",
            confidence=0.3,
            notes="Not usable: the nucleophile's negative charge is dropped "
                  "rather than ending up on the enolate oxygen.",
        ),
        caught_by="charge_conserved",
        counterexample="C=CC=O with [C-]#N gives neutral N#CC[CH]C=O from a "
                       "-1 reactant set: net charge 0 against an expected "
                       "-1, and the carbon left over is a carbene RDKit "
                       "sanitizes without complaint.",
    ),
    Decoy(
        ReactionTemplate(
            name="displacement_without_electron_balance",
            # Should be 2 Al + 3 Fe(II)... or, as THERMITE writes it,
            # 2 Al + 2 Fe(III) with six electrons moving.
            reaction_smarts="[Al:1].[Fe+3:2]>>[Al+3:1].[Fe+2:2]",
            reaction_class="redox",
            evidence="hypothesis",
            confidence=0.2,
            notes="Not usable: aluminium gives up three electrons and the "
                  "iron accepts one, so two have nowhere to go.",
        ),
        caught_by="charge_conserved",
        counterexample="[Al] with [Fe+3] gives [Al+3] and [Fe+2]: net charge "
                       "+5 against an expected +3. Both species sanitize and "
                       "both oxidation states are real, which is what makes "
                       "the equation look plausible.",
    ),
    Decoy(
        ReactionTemplate(
            name="methane_combustion_water_from_nowhere",
            # Should take two O2. Written with one, and the two waters
            # everyone knows appear written in as new atoms.
            reaction_smarts="[CH4:1].[O:2]=[O:3]"
                            ">>[O:2]=[CH0:1]=[O:3].[OH2].[OH2]",
            reaction_class="oxidation",
            evidence="literature",
            confidence=0.8,
            notes="Not usable: only one O2 is consumed, so the two waters are "
                  "conjured rather than formed.",
        ),
        caught_by="no_atoms_created",
        counterexample="C with one O=O gives CO2 and two waters: atom_delta "
                       "{'O': 2}, the oxygen of the second O2 that was never "
                       "supplied. The carbon and hydrogen balance, which is "
                       "what makes it look right. METHANE_COMBUSTION ships "
                       "instead, taking both oxygens as reactants.",
    ),
    Decoy(
        ReactionTemplate(
            name="enolate_formation_without_a_base",
            reaction_smarts="[CH3:1][C:2]=[O:3]>>[CH2-:1][C:2]=[O:3]",
            reaction_class="acid_base",
            evidence="literature",
            confidence=0.5,
            notes="Not usable: the proton has nowhere to go, so the product "
                  "is an anion made from a neutral reactant.",
        ),
        caught_by="charge_conserved",
        counterexample="CC(C)=O alone gives the enolate at net charge -1 "
                       "against an expected 0. A deprotonation needs the base "
                       "written out to balance; ENOLATE_FORMATION ships with "
                       "hydroxide and the water it becomes.",
    ),
    Decoy(
        ReactionTemplate(
            name="ozone_photolysis_implicit_hydrogen",
            # Should be [O+0:1]=[O+0:2].[OH0+0:3]
            reaction_smarts="[O:1]=[O+:2][O-:3]>>[O+0:1]=[O+0:2].[O+0:3]",
            reaction_class="dissociation",
            evidence="hypothesis",
            confidence=0.2,
            notes="Not usable: the oxygen atom is written without [OH0:], "
                  "so RDKit fills its valence and the product is water.",
        ),
        caught_by="no_atoms_created",
        counterexample="O=[O+][O-] alone gives O2 and water: atom_delta "
                       "{'H': 2}, two hydrogens out of a molecule that had "
                       "none. Charge is conserved and both products "
                       "sanitize, so the mass balance is the only check "
                       "that sees it. OZONE_PHOTOLYSIS ships instead.",
    ),
    Decoy(
        ReactionTemplate(
            name="ozonolysis_charges_dropped",
            # Should be the two-step route via the ozonide: OZONIDE_FORMATION
            # then OZONIDE_REDUCTIVE_CLEAVAGE.
            reaction_smarts="[C:1]=[C:2].[O:3]=[O+:4][O-:5]"
                            ">>[C:1]=[O:3].[C:2]=[O:4]",
            reaction_class="oxidation",
            evidence="hypothesis",
            confidence=0.2,
            notes="Not usable: ozone is charge-separated, and the [O-] is "
                  "dropped while the [O+] is carried into a carbonyl that "
                  "does not deserve it.",
        ),
        caught_by="charge_conserved",
        counterexample="CC=CC with O=[O+][O-] gives acetaldehyde and a "
                       "protonated one, net charge +1 from neutral "
                       "reactants: the cation keeps ozone's [O+] because "
                       "nothing wrote [O+0:], and RDKit satisfies its "
                       "valence with a hydrogen. The missing oxygen is only "
                       "a warning, so the charge check is what rejects it.",
    ),
    Decoy(
        ReactionTemplate(
            name="lead_smelting_implicit_hydrogen",
            # Should be >>[*H0:1].[O+0:2]=[C+0:3]=[O+0:4]
            reaction_smarts="[Zn,Pb:1]=[O:2].[C-:3]#[O+:4]"
                            ">>[*:1].[O+0:2]=[C+0:3]=[O+0:4]",
            reaction_class="reduction",
            evidence="hypothesis",
            confidence=0.2,
            notes="Not usable: the released metal is written without [H0:], "
                  "so RDKit fills lead's valence and the product is PbH2.",
        ),
        caught_by="no_atoms_created",
        counterexample="O=[Pb] with [C-]#[O+] gives PbH2 and CO2: atom_delta "
                       "{'H': 2}. The same template on O=[Zn] is sound, "
                       "because RDKit adds no hydrogen to zinc, so testing "
                       "one metal does not clear the other. "
                       "OXIDE_REDUCTION_BY_CO ships instead.",
    ),
    Decoy(
        ReactionTemplate(
            name="silver_parting_implicit_hydrogen",
            # Should be >>[Ag+:1].[O:2]=[NH0+:3][O-:4]...
            reaction_smarts="[Ag+0;X0:1].[O:2]=[N+:3]([O-:4])[O-:5].[H+:6].[H+:7]"
                            ">>[Ag+:1].[O:2]=[N+:3][O-:4].[O+0:5]([H+0:6])[H+0:7]",
            reaction_class="redox",
            evidence="hypothesis",
            confidence=0.2,
            notes="Not usable: NO2 is written without [NH0], so RDKit fills "
                  "the radical nitrogen's valence with a hydrogen.",
        ),
        caught_by="no_atoms_created",
        counterexample="[Ag] with nitrate and two [H+] gives Ag+, water and "
                       "O=[NH+][O-] instead of NO2: atom_delta {'H': 1}. "
                       "Charge is conserved and every product sanitizes. "
                       "NITRIC_ACID_PARTING ships instead.",
    ),
    Decoy(
        ReactionTemplate(
            name="helium_exchange_implicit_hydrogen",
            # Should be >>[He+:1][H+0:3].[#1;H0;+0:2]
            reaction_smarts="[He+0;X0:1].[H:2][H+:3]>>[He+:1][H+0:3].[H+0:2]",
            reaction_class="proton_transfer",
            evidence="hypothesis",
            confidence=0.2,
            notes="Not usable: the released hydrogen atom is written without "
                  "H0, so RDKit gives it a second hydrogen.",
        ),
        caught_by="no_atoms_created",
        counterexample="[He] and [H][H+] give HeH+ and H2 instead of a "
                       "hydrogen atom: atom_delta {'H': 1}. Charge is "
                       "conserved and every product sanitizes. "
                       "HELIUM_DIHYDROGEN_CATION_EXCHANGE ships instead.",
    ),
    Decoy(
        ReactionTemplate(
            name="glucose_isomerase_attempt",
            # Aldose -> ketose. [CH:3] keeps the stereocentre's implicit
            # hydrogen while [C:3](=[OH0:4]) makes it a carbonyl, so the
            # carbon ends up with five bonds.
            reaction_smarts="[CH:1](=[O:2])[CH:3]([OH:4])[#6:5]"
                            ">>[CH2:1]([OH0:2])[C:3](=[OH0:4])[#6:5]",
            reaction_class="isomerization",
            evidence="computational",
            confidence=0.3,
            notes="Not usable: the product carbon is five-valent. "
                  "ALDOSE_KETOSE_ISOMERIZATION ships instead, with "
                  "[CH0:3] in the product.",
        ),
        caught_by="rdkit_parse_and_sanitize",
        counterexample="Glucose OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O "
                       "matches and the product cannot be sanitized: "
                       "AtomValenceException on the carbonyl carbon that "
                       "kept its hydrogen. It fails before "
                       "validation runs, so `predict` returns "
                       "nothing and `diagnose` is what shows it.",
        stage="product_sanitization",
    ),
    Decoy(
        ReactionTemplate(
            name="catalytic_cracking_ring_blind",
            # Should be [CH2;!R:1][CH2;!R:2][CH2;!R:3]. Beta scission of a
            # chain gives two molecules; the same edit inside a ring opens it
            # and gives one, so the second product duplicates its atoms.
            reaction_smarts="[CH2:1][CH2:2][CH2:3]>>[CH1:1]=[CH2:2].[CH3:3]",
            reaction_class="cracking",
            evidence="hypothesis",
            confidence=0.2,
            notes="Not usable: the pattern matches a cycloalkane, where "
                  "breaking one bond leaves a single molecule. "
                  "CATALYTIC_CRACKING ships instead, with ;!R on all three "
                  "carbons.",
        ),
        caught_by="no_atoms_created",
        counterexample="Cyclohexane C1CCCCC1 matches and gives 1-pentene "
                       "plus butane: atom_delta {'C': 3, 'H': 8}, a whole "
                       "extra fragment. On hexane the same template is "
                       "sound, so testing an acyclic feed does not clear "
                       "it -- and a gas oil contains both.",
    ),
    Decoy(
        ReactionTemplate(
            name="pyranose_opening_in_two_fragments",
            # The ring bond is cut as if it joined two molecules, but C2 and
            # C5 are still connected through the rest of the ring.
            reaction_smarts="[OH1:1][CH1;R:2][O;R:3][C;R:4]>>[O:1]=[CH1:2].[OH1:3][C:4]",
            reaction_class="isomerization",
            evidence="hypothesis",
            confidence=0.3,
            notes="Not usable: each fragment carries its own copy of the "
            "ring. PYRANOSE_RING_OPENING ships instead, with the ring mapped.",
        ),
        caught_by="no_atoms_created",
        counterexample="Glucopyranose OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)"
        "[C@@H]1O gives two sugars from one: atom_delta "
        "{'C': 3, 'H': 6, 'O': 3}.",
    ),
    Decoy(
        ReactionTemplate(
            name="furan_closure_aromatic_carbons",
            # A bare aromatic c does not drop the hydrogen that a
            # stereocentre was written with.
            reaction_smarts="[O:1]=[CH1:2][CH1:3]([OH1:4])[CH1:5]([OH1:6])"
            "[CH1:7]([OH1:8])[CH2:9][OH1:10]"
            ">>[O:1]=[CH1:2][c:3]1[cH1:5][cH1:7][c:9][o:10]1"
            ".[OH2:4].[OH2:6].[OH2:8]",
            reaction_class="dehydration",
            evidence="hypothesis",
            confidence=0.3,
            notes="Not usable on a sugar with stereocentres. "
            "PENTOSE_TO_FURFURAL ships instead, in Kekule form with [CH0:3].",
        ),
        caught_by="rdkit_parse_and_sanitize",
        counterexample="Xylose OC[C@@H](O)[C@H](O)[C@@H](O)C=O matches and "
        "the ring cannot be kekulized: KekulizeException, C2 having kept its "
        "hydrogen. The same sugar without stereo marks is accepted.",
        stage="product_sanitization",
    ),
    Decoy(
        ReactionTemplate(
            name="lignin_ketone_implicit_hydrogen",
            # The same five-valent carbonyl as glucose_isomerase_attempt.
            reaction_smarts="[c:1][CH1:2]([OH1:3])[C;H1,H2:4][O;H0:5][c:6]"
            ">>[c:1][C:2](=[O:3])[C:4].[OH1:5][c:6]",
            reaction_class="fragmentation",
            evidence="hypothesis",
            confidence=0.3,
            notes="Not usable on a dimer with stereocentres. "
            "LIGNIN_BETA_ETHER_CLEAVAGE ships instead, with [CH0:2].",
        ),
        caught_by="rdkit_parse_and_sanitize",
        counterexample="A beta-O-4 dimer with its stereocentres marked "
        "matches and gives a five-valent carbon: AtomValenceException. "
        "Without the marks it is accepted.",
        stage="product_sanitization",
    ),
    Decoy(
        ReactionTemplate(
            name="ammonium_deprotonation_charge_only",
            # Should be [NH2+0:1]. A bracket atom keeps the explicit hydrogen
            # count it was written with: dropping the charge leaves the three
            # hydrogens and the carbon on a neutral nitrogen.
            reaction_smarts="[NX4+;H3:1].[OH-:2]>>[N+0:1].[OH2+0:2]",
            reaction_class="acid_base",
            evidence="literature",
            confidence=0.7,
            notes="Not usable: the nitrogen keeps its hydrogens. "
                  "PRIMARY_AMMONIUM_DEPROTONATION ships instead, with the "
                  "count written out.",
        ),
        caught_by="rdkit_parse_and_sanitize",
        counterexample="Methylammonium C[NH3+] and hydroxide match and the "
                       "product cannot be sanitized: AtomValenceException, a "
                       "four-valent neutral nitrogen. The same edit on an "
                       "amine written with implicit hydrogens is accepted, "
                       "which is why protonation needs no count and this "
                       "does.",
        stage="product_sanitization",
    ),
    Decoy(
        ReactionTemplate(
            name="tyrosine_hydroxylase_without_oxygen",
            # The hydroxylase written as if a phenol could grow a second
            # hydroxyl on its own. Every oxygenase in human_hormones needs
            # O2 written out as a reactant for the same reason.
            reaction_smarts="[OH:1][c:2][cH1:3]>>[OH:1][c:2][c:3][OH]",
            reaction_class="hydroxylation",
            evidence="hypothesis",
            confidence=0.2,
            notes="Not usable: the oxygen inserted has no source. "
            "TYROSINE_HYDROXYLASE ships instead, with O2 and the pterin "
            "surrogate written out.",
        ),
        caught_by="no_atoms_created",
        counterexample="L-tyrosine N[C@@H](Cc1ccc(O)cc1)C(=O)O alone gives "
        "L-DOPA: atom_delta {'O': 1}, one oxygen from nowhere. The product "
        "is the right molecule and sanitizes, which is what makes this worth "
        "recording -- a hydroxylation reads as sound until the oxygen is "
        "counted.",
    ),
    # The two below are a third kind, and the reason `caught_by` is allowed
    # to be empty: nothing in validation rejects them. Both were found by
    # running `explore` over a shelf and reading what came back, which is
    # the only way either could have been found.
    Decoy(
        ReactionTemplate(
            name="friedel_crafts_alkylation_any_chloride",
            reaction_smarts="[cH:1].[C:2][Cl:3]>>[c:1][C:2].[Cl:3]",
            reaction_class="electrophilic_aromatic_substitution",
            evidence="literature",
            confidence=0.4,
            notes="Not usable: the electrophile is any aliphatic carbon on a "
                  "chlorine, an acyl chloride's carbonyl carbon included.",
        ),
        caught_by="",
        stage="scope",
        counterexample="Benzene with acetyl chloride gives acetophenone and "
                       "HCl: the acylation's own product, under the "
                       "alkylation's name and its lower confidence, so "
                       "`explore` reported one finding twice with "
                       "contradictory atom accounting. Every check passes -- "
                       "the products sanitize, the charge balances, every "
                       "atom is accounted for. FRIEDEL_CRAFTS_ALKYLATION "
                       "ships instead, with the carbonyl carbon excluded.",
    ),
    Decoy(
        ReactionTemplate(
            name="acetal_formation_any_carbonyl",
            reaction_smarts="[C:1]=[O:2].[OH1:3][C:4].[OH1:5][C:6]"
                            ">>[C:1]([O:3][C:4])[O:5][C:6].[OH2:2]",
            reaction_class="protection",
            evidence="literature",
            confidence=0.5,
            notes="Not usable: `[C]=[O]` is any carbonyl, a carboxyl "
                  "included, so an acid is acetalized.",
        ),
        caught_by="",
        stage="scope",
        counterexample="Acetic acid with two ethanols gives CCOC(C)(O)OCC, "
                       "and with itself a diacylated orthoester. The aldol's "
                       "defect in the template nothing could reach: at arity "
                       "three it was invisible to `explore` until the "
                       "per-template enumeration landed. Balanced, "
                       "charge-conserving, every species sanitizing. "
                       "ACETAL_FORMATION ships instead, with the carbonyl "
                       "written as a ketone or aldehyde.",
    ),
    Decoy(
        ReactionTemplate(
            name="acetal_formation_any_hydroxyl",
            reaction_smarts=f"{_KETONE_OR_ALDEHYDE_C}:1]=[O:2]"
                            ".[OH1:3][C:4].[OH1:5][C:6]"
                            ">>[C:1]([O:3][C:4])[O:5][C:6].[OH2:2]",
            reaction_class="protection",
            evidence="literature",
            confidence=0.5,
            notes="Not usable: the carbonyl is right, but `[OH1][C]` is any "
                  "O-H on a carbon, so an acid or bicarbonate stands in for "
                  "an alcohol.",
        ),
        caught_by="",
        stage="scope",
        counterexample="Acetaldehyde with two acetic acids gives "
                       "CC(=O)OC(C)OC(C)=O, ethylidene diacetate -- a real "
                       "compound, made from the anhydride and not from the "
                       "acid, so the molecule is right and the route is "
                       "not. With bicarbonate it writes a product nobody "
                       "would. This shipped on purpose for a while, on the "
                       "argument that the esterification writes an "
                       "anhydride from two acids by the same licence; that "
                       "dehydration is real, so the analogy does not carry. "
                       "Balanced and sanitizing either way, which is why no "
                       "validator objects. ACETAL_FORMATION ships instead, "
                       "with both alcohols on an sp3 carbon.",
    ),
    Decoy(
        ReactionTemplate(
            name="amide_formation_any_carboxyl",
            reaction_smarts="[C:1](=[O:2])[OH:3].[NH2:4][C:5]"
                            ">>[C:1](=[O:2])[NH:4][C:5].[OH2:3]",
            reaction_class="condensation",
            evidence="literature",
            confidence=0.5,
            notes="Not usable: the acid is any carbon on a C=O and an OH, "
                  "carbonic acid's included. AMIDE_FORMATION ships instead, "
                  "with `_CARBOXYL_C`.",
        ),
        caught_by="",
        counterexample="Bicarbonate O=C([O-])O and methylamine give the "
                       "methylcarbamate CNC(=O)[O-] and water: balanced, "
                       "charge-conserving, every species sanitizing. "
                       "Found by a discovery run, not by a check. The same "
                       "SMARTS gave fischer_esterification a carbonate "
                       "anhydride and primary_amide_formation a carbamate.",
        stage="scope",
    ),
    Decoy(
        ReactionTemplate(
            name="no2_reduction_any_nitrogen_and_oxygen",
            reaction_smarts="[O:1]=[N+:2][O-:3].[O:4]"
                            ">>[NH0+0:2]=[O+0:1].[O+0:3]=[O+0:4]",
            reaction_class="reduction",
            evidence="literature",
            confidence=0.5,
            notes="Not usable: the nitrogen is any N+ with a double and a "
                  "single oxygen, nitrate and nitro compounds included, and "
                  "the oxygen atom is any oxygen, water's included. "
                  "NO2_PHOTOLYSIS_BY_OXYGEN ships instead, with the nitrogen "
                  "two-coordinate and the atom bare.",
        ),
        caught_by="",
        counterexample="Nitrate and an oxygen atom give nitrite and O2: "
                       "balanced, charge-conserving, every species "
                       "sanitizing. Nitric acid and water gave nitrous acid "
                       "and O2 with two hydrogens gone, which "
                       "atoms_conserved does flag; the nitrate case is the "
                       "one nothing flags. Found by the strong_acid_base "
                       "shelf, not by a check.",
        stage="scope",
    ),
    Decoy(
        ReactionTemplate(
            name="ozone_formation_any_oxygen",
            reaction_smarts="[O:1]=[O:2].[O:3]>>[O:1]=[O+:2][O-:3]",
            reaction_class="addition",
            evidence="literature",
            confidence=0.5,
            notes="Not usable: `[O:1]=[O:2]` matches ozone's own O=O+ pair "
                  "and `[O:3]` is any oxygen, water's included. "
                  "OZONE_FORMATION ships instead, with dioxygen two neutral "
                  "one-neighbour oxygens and the atom bare.",
        ),
        caught_by="",
        counterexample="Ozone and an oxygen atom give [O-][O+]=[O+][O-]: "
                       "balanced, neutral, every species sanitizing, and not "
                       "a molecule. O2 and water gave ozone with two "
                       "hydrogens gone, which atoms_conserved does flag; the "
                       "ozone case is the one nothing flags. Found by "
                       "writing the water regression test, after the redox "
                       "shelf found the water case.",
        stage="scope",
    ),
    Decoy(
        ReactionTemplate(
            name="fumarase_any_alkene",
            reaction_smarts="[C:1]=[C:2].[OH2:3]>>[C:1]([O:3])[C:2]",
            reaction_class="addition",
            evidence="literature",
            confidence=0.6,
            notes="Not usable: the alkene is any C=C, ethene and propene "
                  "included, and it collides with markovnikov_hydration at "
                  "the higher confidence. FUMARASE ships instead, with a "
                  "carboxyl on each carbon. Its reverse was as broad: any "
                  "alcohol dehydrated.",
        ),
        caught_by="",
        counterexample="Ethene and water give ethanol, and propene gives "
                       "1-propanol as well as 2-propanol: balanced, "
                       "charge-conserving, every species sanitizing. Found "
                       "by a discovery run over the unsaturated shelf, which "
                       "saw the collision with markovnikov_hydration, not by "
                       "a check.",
        stage="scope",
    ),
    Decoy(
        ReactionTemplate(
            name="carbamic_acid_any_nh",
            reaction_smarts="[O:1]=[C:2]=[O:3].[NX3;H1,H2:4][CX4:5]"
                            ">>[OH1:1][C:2](=[O:3])[N:4][C:5]",
            reaction_class="addition",
            evidence="literature",
            confidence=0.4,
            notes="Not usable: the nucleophile is any N-H nitrogen on a "
                  "saturated carbon, an amide's and a hydrazine's included.",
        ),
        caught_by="",
        stage="scope",
        counterexample="N-methylacetamide gives CC(=O)N(C)C(=O)O, carbamic "
                       "acid on an amide nitrogen that is not nucleophilic "
                       "enough to take CO2, and methylhydrazine is attacked "
                       "at either nitrogen. Both sanitize, the charge "
                       "balances and every atom is accounted for. "
                       "CARBAMIC_ACID_FORMATION ships instead, with the "
                       "amide and the heteroatom neighbour excluded.",
    ),
    Decoy(
        ReactionTemplate(
            name="aldose_reduction_fragmenting",
            reaction_smarts="[CH1:1](=[O:2])[CH1:3][OH1:4].[H:5][H:6]"
                            ">>[CH1:1]([H:5])[O:2][H:6].[CH1:3][OH1:4]",
            reaction_class="reduction",
            evidence="literature",
            confidence=0.5,
            notes="Not usable: the dot in the product puts C1 and C2 in "
                  "separate molecules, so the reduction cleaves the chain it "
                  "was written to reduce.",
        ),
        caught_by="",
        stage="product_connectivity",
        counterexample="Open-chain glucose with H2 gives [CH2]O and "
                       "O[CH][C@@H](O)[C@H](O)[C@H](O)CO -- the C1-C2 bond "
                       "broken and two radicals where sorbitol belongs. Every "
                       "check passes: both fragments sanitize, the charge "
                       "balances, the atom delta is empty, because a "
                       "fragmentation moves no atoms. Written while adding "
                       "the sugars family and caught by reading the product, "
                       "not by the suite. ALDOSE_REDUCTION_TO_ALDITOL ships "
                       "instead, with the hydroxyl on C1 rather than beside "
                       "it.",
    ),
)


def decoy_templates() -> list[ReactionTemplate]:
    """A fresh list of the known-wrong templates."""
    return [d.build() for d in DECOYS]


def decoy(name: str) -> Decoy:
    """One decoy by name."""
    for entry in DECOYS:
        if entry.name == name:
            return entry
    raise KeyError(f"No decoy named {name!r}. "
                   f"Known: {', '.join(d.name for d in DECOYS)}")


def template(name: str) -> ReactionTemplate:
    """One template by name: the organic set, any family, or a decoy.

    Decoys are reachable by name because that is how they get tested; they
    are never in `standard_templates()` or in a family.
    """
    for candidate in all_templates():          # already fresh copies
        if candidate.name == name:
            return candidate
    for entry in DECOYS:
        if entry.name == name:
            return entry.build()
    raise KeyError(f"No template named {name!r}. "
                   f"Known: {', '.join(sorted(t.name for t in all_templates()))}")
