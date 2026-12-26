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

from dataclasses import dataclass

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
)


def standard_templates() -> list[ReactionTemplate]:
    """A fresh list of the shipped templates.

    A new list each call: `ReactionTemplate` is a mutable dataclass, and
    handing out the module-level sequence would let one caller's edit
    reach every other.
    """
    return list(_STANDARD)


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
