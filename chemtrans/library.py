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

from dataclasses import dataclass, replace

from .engine import ChemTransEngine
from .models import ReactionTemplate

FISCHER_ESTERIFICATION = ReactionTemplate(
    name="fischer_esterification",
    reaction_smarts="[C:1](=[O:2])[OH:3].[OH1:4][C:5]>>[C:1](=[O:2])[O:4][C:5].[OH2:3]",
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
    reaction_smarts="[C:1](=[O:2])[OH:3].[NH2:4][C:5]>>[C:1](=[O:2])[NH:4][C:5].[OH2:3]",
    reaction_class="condensation",
    evidence="literature",
    confidence=0.5,
    notes="Direct thermal condensation is poor; real routes activate the acid.",
)

DIELS_ALDER = ReactionTemplate(
    name="diels_alder",
    reaction_smarts="[C:1]=[C:2][C:3]=[C:4].[C:5]=[C:6]>>[C:1]1[C:2]=[C:3][C:4][C:6][C:5]1",
    reaction_class="cycloaddition",
    evidence="literature",
    confidence=0.6,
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
    notes="SN2: needs the alkoxide, and fails on hindered/tertiary halides.",
)

SUZUKI_COUPLING = ReactionTemplate(
    name="suzuki_coupling",
    reaction_smarts="[c:1][B]([OH])[OH].[c:2][Br,I]>>[c:1][c:2]",
    reaction_class="cross_coupling",
    evidence="literature",
    confidence=0.6,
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
    reaction_smarts="[C:1]=[O:2].[NH2:3][C:4]>>[C:1]=[N:3][C:4].[OH2:2]",
    reaction_class="condensation",
    evidence="literature",
    confidence=0.5,
    notes="Schiff base. Acid catalysis and the carbinolamine step are absent.",
)

ACETAL_FORMATION = ReactionTemplate(
    name="acetal_formation",
    reaction_smarts="[C:1]=[O:2].[OH1:3][C:4].[OH1:5][C:6]"
                    ">>[C:1]([O:3][C:4])[O:5][C:6].[OH2:2]",
    reaction_class="protection",
    evidence="literature",
    confidence=0.5,
    notes="Both alcohol equivalents must be supplied; the hemiacetal is skipped.",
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
    notes="Anti addition via the bromonium ion is not modelled.",
)

MARKOVNIKOV_HYDRATION = ReactionTemplate(
    name="markovnikov_hydration",
    reaction_smarts="[CH2:1]=[C:2].[OH2:3]>>[CH3:1][C:2][OH:3]",
    reaction_class="addition",
    evidence="literature",
    confidence=0.5,
    notes="Regiochemistry is baked into the SMARTS, not derived.",
)

PRIMARY_ALCOHOL_OXIDATION = ReactionTemplate(
    name="primary_alcohol_oxidation",
    reaction_smarts="[CH2:1][OH:2]>>[CH1:1]=[O:2]",
    reaction_class="oxidation",
    evidence="literature",
    confidence=0.5,
    notes="Stops at the aldehyde by construction; over-oxidation to the acid "
          "is a separate template, and the oxidant is not represented.",
)

FRIEDEL_CRAFTS_ACYLATION = ReactionTemplate(
    name="friedel_crafts_acylation",
    reaction_smarts="[cH:1].[C:2](=[O:3])[Cl]>>[c:1][C:2]=[O:3]",
    reaction_class="electrophilic_aromatic_substitution",
    evidence="literature",
    confidence=0.5,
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


#: A ketone or aldehyde carbonyl carbon, written as what it is not: an acid,
#: ester or amide carbon. Without the exclusions `[C]=[O]` matches the
#: carboxyl of acetic acid, and the aldol fired on acetic acid with itself to
#: give a geminal diol -- a discovery run reported it as a finding. The map
#: number is appended by the caller, so this fragment is deliberately left
#: unclosed.
_KETONE_OR_ALDEHYDE_C = "[C;!$([CX3](=[OX1])[OX2]);!$([CX3](=[OX1])[NX3])"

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
    notes="The over-oxidation `primary_alcohol_oxidation` stops short of. "
          "The oxidant is not represented, so the equation is two hydrogens "
          "short on purpose and validation reports that as a warning.",
)

GRIGNARD_ADDITION = ReactionTemplate(
    name="grignard_addition",
    # Stops at the magnesium alkoxide, which is what the addition produces.
    # Going straight to the alcohol would invent a proton; that version is
    # kept as a decoy.
    reaction_smarts="[C:1]=[O:2].[C:3][Mg:4][Br:5]>>[C:1]([C:3])[O:2][Mg:4][Br:5]",
    reaction_class="addition",
    evidence="literature",
    confidence=0.5,
    notes="The aqueous workup that frees the alcohol is a separate step, and "
          "no solvent, Schlenk technique or ether coordination is modelled.",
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

ALDOL_ADDITION = ReactionTemplate(
    name="aldol_addition",
    reaction_smarts=f"[CH3:1]{_KETONE_OR_ALDEHYDE_C}:2]=[O:3]"
                    f".{_KETONE_OR_ALDEHYDE_C}:4]=[O:5]"
                    ">>[O:3]=[C:2][CH2:1][C:4][O:5]",
    reaction_class="addition",
    reversible=True,
    # The retro-aldol: one bond breaks and both carbonyls come back, so the
    # disconnection carries every atom, unusually for this library.
    reverse_smarts=f"[O:3]={_KETONE_OR_ALDEHYDE_C}:2][CH2:1][C:4][OH:5]"
                   ">>[CH3:1][C:2]=[O:3].[C:4]=[O:5]",
    evidence="literature",
    confidence=0.5,
    notes="Enolisable methyl ketones and acetaldehyde only, and the enolate "
          "is never written: the base, the equilibrium and which partner "
          "enolises are all absent. Stops at the aldol; dehydration to the "
          "enone is `alcohol_dehydration`.",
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

SNAR_METHOXYLATION = ReactionTemplate(
    name="snar_methoxylation",
    reaction_smarts="[c:1][F:4].[OH1:2][C:3]>>[c:1][O:2][C:3].[F:4]",
    reaction_class="nucleophilic_aromatic_substitution",
    evidence="literature",
    confidence=0.4,
    notes="SNAr needs the ring activated by electron-withdrawing groups, "
          "which the SMARTS does not require and cannot check: it fires on "
          "unactivated fluoroarenes, where the reaction does not run.",
)

FRIEDEL_CRAFTS_ALKYLATION = ReactionTemplate(
    name="friedel_crafts_alkylation",
    # Unlike the acylation above, the halide is mapped and leaves as HX, so
    # the equation balances on every atom.
    reaction_smarts="[cH:1].[C:2][Cl:3]>>[c:1][C:2].[Cl:3]",
    reaction_class="electrophilic_aromatic_substitution",
    evidence="literature",
    confidence=0.4,
    notes="Carbocation rearrangement and polyalkylation -- the two reasons "
          "acylation is preferred -- are not represented.",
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

BENZENE_NITRATION = ReactionTemplate(
    name="benzene_nitration",
    reaction_smarts="[cH:1].[OH:2][N+:3](=[O:4])[O-:5]"
                    ">>[c:1][N+:3](=[O:4])[O-:5].[OH2:2]",
    reaction_class="electrophilic_aromatic_substitution",
    evidence="literature",
    confidence=0.6,
    notes="The sulfuric acid that makes the nitronium ion is not written, "
          "and the nitronium ion itself never appears.",
)

BENZENE_SULFONATION = ReactionTemplate(
    name="benzene_sulfonation",
    reaction_smarts="[cH:1].[OH:2][S:3](=[O:4])(=[O:5])[OH:6]"
                    ">>[c:1][S:3](=[O:4])(=[O:5])[OH:6].[OH2:2]",
    reaction_class="electrophilic_aromatic_substitution",
    evidence="literature",
    confidence=0.5,
    notes="Reversible in practice -- steam desulfonates -- and the template "
          "carries no reverse, so that is not expressed.",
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
    ALDEHYDE_OXIDATION,
    GRIGNARD_ADDITION,
    WITTIG_OLEFINATION,
    ALDOL_ADDITION,
    MICHAEL_ADDITION,
    EPOXIDATION,
    ALKYNE_SEMIHYDROGENATION,
    AMIDE_HYDROLYSIS,
    NITRILE_HYDROLYSIS,
    SNAR_METHOXYLATION,
    FRIEDEL_CRAFTS_ALKYLATION,
    AROMATIC_BROMINATION,
    BENZENE_NITRATION,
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
    KnownReaction("amide_formation", ("CC(=O)O", "CN"),
                  ("CNC(C)=O", "O"),
                  "acetic acid + methylamine -> N-methylacetamide. The same "
                  "graph edit forms a peptide bond, a peptide bond being an "
                  "amide bond, which is why no separate template ships."),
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

    # --- the second organic batch, each product read back off RDKit
    KnownReaction("aldehyde_oxidation", ("CC=O", "O"), ("CC(=O)O",),
                  "acetaldehyde -> acetic acid. Two hydrogens short, like "
                  "primary_alcohol_oxidation: the oxidant is not written."),
    KnownReaction("grignard_addition", ("CC=O", "C[Mg]Br"),
                  ("CC(C)[O][Mg][Br]",),
                  "acetaldehyde + methylmagnesium bromide -> the magnesium "
                  "alkoxide, not the alcohol"),
    KnownReaction("wittig_olefination",
                  ("CC=O", "[CH2-][P+](c1ccccc1)(c1ccccc1)c1ccccc1"),
                  ("C=CC", "O=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
                  "acetaldehyde + methylenetriphenylphosphorane -> propene "
                  "and triphenylphosphine oxide"),
    KnownReaction("aldol_addition", ("CC=O", "CC=O"), ("CC(O)CC=O",),
                  "acetaldehyde with itself -> 3-hydroxybutanal. A third "
                  "self-reaction, and the one the aldol is named for."),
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
    KnownReaction("snar_methoxylation",
                  ("Fc1ccc([N+](=O)[O-])cc1", "CO"),
                  ("COc1ccc([N+](=O)[O-])cc1", "F"),
                  "4-fluoronitrobenzene + methanol -> the aryl methyl ether "
                  "and HF. The activating nitro group is present here but "
                  "the template does not require it."),
    KnownReaction("friedel_crafts_alkylation", ("c1ccccc1", "CCl"),
                  ("Cc1ccccc1", "Cl"), "benzene + chloromethane -> toluene"),
    KnownReaction("aromatic_bromination", ("c1ccccc1", "BrBr"),
                  ("Br", "Brc1ccccc1"), "benzene -> bromobenzene + HBr"),
    KnownReaction("benzene_nitration", ("c1ccccc1", "O[N+](=O)[O-]"),
                  ("O", "O=[N+]([O-])c1ccccc1"),
                  "benzene + nitric acid -> nitrobenzene"),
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
)


def known_molecules() -> list[str]:
    """Every molecule appearing in `KNOWN_REACTIONS`.

    Intended for `explore(..., known=known_molecules())`, so that a run
    reports only what the library has not already catalogued.
    """
    seen: list[str] = []
    for reaction in KNOWN_REACTIONS:
        for smiles in reaction.reactants + reaction.products:
            if smiles not in seen:
                seen.append(smiles)
    return seen


def reactions_for(template_name: str) -> list[KnownReaction]:
    """The recorded reactions of one template."""
    return [r for r in KNOWN_REACTIONS if r.template_name == template_name]


# ==========================================================================
# Reaction families beyond the organic set
# ==========================================================================
#
# The templates above are the general-purpose organic set: `_STANDARD`, what
# `default_engine()` loads, and what `explore` sweeps with by default. The
# families below are specific -- one industrial process, one metabolic cycle,
# one catalytic cycle each -- and were defined inside the test file that
# exercised them, which meant a caller could not reach them without importing
# from `tests/`.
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
    notes="S(0) to S(IV). Elemental sulfur is modelled as a single atom; the "
          "S8 ring it really burns as is not.",
)

SO2_OXIDATION = ReactionTemplate(
    name="so2_catalytic_oxidation",
    reaction_smarts="[O:1]=[S:2]=[O:3].[O:4]=[S:5]=[O:6].[O:7]=[O:8]"
                    ">>[O:1]=[S:2](=[O:3])=[O:7].[O:4]=[S:5](=[O:6])=[O:8]",
    reaction_class="oxidation",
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
    reaction_smarts="[C:1]=[C:2].[OH2:3]>>[C:1]([O:3])[C:2]",
    evidence="literature",
    confidence=0.6,
    conditions={"ec_number": "4.2.1.2", "enzyme": "fumarase", "medium": "aqueous"},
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
                "ligands": "PPh3 (not represented)"})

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
    conditions={"medium": "aqueous", "log_K": "4.1"})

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


# --- gold_chloride: Gold(III) chloride complexation.
#     Lifted from tests/test_gold_chloride.py.

GOLD_CHLORIDE_COMPLEXATION = ReactionTemplate(
    name="gold_chloride_complexation",
    reaction_smarts="[Au:1].[Cl:2].[Cl:3].[Cl:4].[Cl:5]"
                    ">>[Cl:2][Au-:1]([Cl:3])([Cl:4])[Cl:5]",
    reaction_class="coordination",
    evidence="literature",
    confidence=0.3,
    notes="Connectivity of the aurate only. The Au(0) -> Au(III) oxidation "
          "that makes dissolution happen is absent, as is the oxidant.",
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

LIMESTONE_CALCINATION = ReactionTemplate(
    name="limestone_calcination",
    # Net ionic: the calcium is a spectator and is not written, so the
    # equation carries the carbonate's charge rather than being neutral.
    reaction_smarts="[O-:1][C:2](=[O:3])[O-:4]>>[O-2:1].[O+0:4]=[C:2]=[O:3]",
    reaction_class="decomposition",
    evidence="literature",
    confidence=0.8,
    conditions={"temperature_C": "900-1100", "kiln": "lime"},
    notes="Strongly endothermic and the process's main energy cost. Oxide "
          "and carbonate are written as free ions; a lattice is not a "
          "molecular graph and nothing here models one.",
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

THERMITE = ReactionTemplate(
    name="thermite",
    reaction_smarts="[Al:1].[Al:2].[Fe+3:3].[Fe+3:4]"
                    ">>[Al+3:1].[Al+3:2].[Fe+0:3].[Fe+0:4]",
    reaction_class="redox",
    evidence="literature",
    confidence=0.7,
    conditions={"enthalpy_kJ_per_mol": "-850", "ignition": "required",
                "hazard": "molten iron at ~2500 C"},
    notes="Aluminothermic reduction, net ionic: the oxide ions are "
          "spectators and are not written, which is also why nothing here "
          "represents the solid-state lattice the reaction actually runs in. "
          "Six electrons move. Not a procedure: this is a thermal hazard, "
          "and the library supplies no conditions for running it.",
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
        LIMESTONE_CALCINATION,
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
        THERMITE,
    ),
    "discovery": (
        DEHYDRATION,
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
# catches it and the input that exposes it, and `tests/test_decoys.py`
# asserts every one is still caught. Three of them were defined twice in
# different test files before this registry existed, with the same SMARTS
# and different names.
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
    """
    template: ReactionTemplate
    caught_by: str
    counterexample: str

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
