"""Inputs the fuzzer draws from: molecules, and engines built from the library.

The SMILES below are small, cheap to sanitize, and chosen to hit the
functional groups the curated templates actually match -- a corpus of
molecules no template touches would exercise the enumeration and nothing
else.
"""
from __future__ import annotations

import random

from chemtrans import ChemTransEngine, ReactionTemplate, library
from chemtrans.chemistry import parse_molecule

#: Substrates, by the group the templates key on.
ACIDS = ["CC(=O)O", "OC(=O)CC", "OC(=O)c1ccccc1"]
ALCOHOLS = ["CO", "CCO", "CC(C)O", "OCCO"]
AMINES = ["CN", "CCN", "NCCN"]
CARBONYLS = ["CC=O", "CC(C)=O", "CCC(C)=O"]
ALKENES = ["C=C", "CC=C", "C=CC=C"]
HALIDES = ["CCBr", "CCl", "CCCBr"]
SMALL = ["O", "N", "[H][H]", "N#N", "O=O", "[H+]", "[OH-]"]
AROMATIC = ["c1ccccc1", "Oc1ccccc1", "Nc1ccccc1"]

CORPUS = ACIDS + ALCOHOLS + AMINES + CARBONYLS + ALKENES + HALIDES + SMALL + AROMATIC

#: Substrates that no curated template should transform at all, which is
#: what makes "nothing was found" a meaningful outcome rather than a bug.
INERT = ["C", "CC", "FC(F)(F)F"]


def molecules(rng: random.Random, count: int, pool: list[str] | None = None
              ) -> list[str]:
    """`count` substrates drawn with repetition: a molecule reacting with a
    second copy of itself is an input the engine has to handle."""
    return [rng.choice(pool or CORPUS) for _ in range(count)]


def engine(rng: random.Random, size: int = 6) -> ChemTransEngine:
    """An engine holding a random subset of the curated library.

    A subset rather than the whole library, so that a failure names few
    enough templates to read, and because template interaction is itself
    worth varying.
    """
    shipped = library.standard_templates()
    return ChemTransEngine(rng.sample(shipped, min(size, len(shipped))))


def reversible_engine(rng: random.Random) -> ChemTransEngine:
    """An engine whose templates can all run backwards.

    `synthesize` skips a template without `reverse_smarts` at every
    expansion, so an engine of forward-only templates fuzzes the search loop
    without ever entering its interesting half.
    """
    reversible = [t for t in library.standard_templates() if t.reversible]
    return ChemTransEngine(rng.sample(reversible, rng.randint(1, len(reversible))))


#: Shelf the forward-built cases draw from: the corpus molecules the
#: reversible templates key on, so that one forward sweep finds something.
#: A wider pool costs `len(shelf) ** 2` matches per sweep and finds no more.
RETRO_SHELF = ["CC(=O)O", "CCO", "CC=O", "CO", "CN", "N", "O", "CC(C)=O",
               "c1ccccc1", "[OH-]", "CCBr", "C=C", "CCN"]

#: How a retro case was built, carried so a failure says which.
RetroCase = tuple[ChemTransEngine, list[str], str, str]


def _reversible_library() -> list:
    """Every shipped template that runs backwards, organic set and families.

    `reversible_engine` samples the organic set alone; a route of more than
    one step needs two reverse templates that chain, and only one such pair
    exists in the whole library.
    """
    return [t for t in library.all_templates() if t.reversible]


def _known_reaction_case(rng: random.Random) -> RetroCase | None:
    """A target the library is recorded as making from the given reactants.

    `KNOWN_REACTIONS` is a replayed, curated list, so the forward direction
    is certain; whether `synthesize` finds its way back is the question. The
    target is the heaviest product, because the light one is usually water
    and water is a starting material.
    """
    reversible = {t.name: t for t in _reversible_library()}
    entries = [k for k in library.KNOWN_REACTIONS if k.template_name in reversible]
    if not entries:
        return None
    entry = rng.choice(entries)
    others = [t for name, t in reversible.items() if name != entry.template_name]
    templates = [reversible[entry.template_name],
                 *rng.sample(others, min(rng.randint(0, 4), len(others)))]
    target = max(entry.products,
                 key=lambda s: len(parse_molecule(s).formula or ""))
    return (ChemTransEngine(templates), list(entry.reactants), target,
            f"known reaction {entry.template_name}")


def _forward_built_case(rng: random.Random) -> RetroCase | None:
    """A target reached by running the engine forwards one or two steps.

    Built forwards so the answer exists before the question is asked: the
    shelf really does make the target, by applications of templates this
    engine holds. Two steps where a second sweep finds anything that
    consumes the first product -- the only generator here that produces a
    route whose steps have to chain.
    """
    from chemtrans import explore

    eng = ChemTransEngine(_reversible_library())
    shelf = [rng.choice(RETRO_SHELF) for _ in range(rng.randint(3, 5))]
    steps = 0
    target = None
    pool = list(shelf)
    for _ in range(rng.randint(1, 2)):
        found = [d for d in explore(eng, pool, max_reactants=2)
                 if target is None
                 or any(m.canonical_smiles == target for m in d.reactants)]
        if not found:
            break
        products = rng.choice(found).products
        target = max((m.canonical_smiles for m in products), key=len)
        pool = [*shelf, target]
        steps += 1
    if target is None:
        return None
    return eng, shelf, target, f"{steps} forward step(s)"


def _toy_reverse_template(name: str, leaving: str, confidence: float
                          ) -> ReactionTemplate:
    """An esterification-shaped template that runs backwards.

    `leaving` is what the acyl donor carries -- `OH` for the acid, `Cl` for
    the chloride -- so two of these disconnect one ester into two different
    precursor sets. Toy chemistry, deliberately: these exist to give the
    search two answers to one question and are not claimed as anything else,
    which is why they are here and not in `library.py`.
    """
    return ReactionTemplate(
        name=name,
        reaction_smarts=(f"[C:1](=[O:2])[{leaving}:3].[OH1:4][C:5]>>"
                         f"[C:1](=[O:2])[O:4][C:5].[{leaving}:3]"),
        reverse_smarts=(f"[C:1](=[O:2])[O:3][C:4]>>"
                        f"[C:1](=[O:2])[{leaving}].[OH:3][C:4]"),
        reversible=True,
        reaction_class="toy_acylation",
        evidence="hypothesis",
        confidence=confidence,
        notes="Fuzzer scaffolding, not a chemical claim: it exists to give "
              "the search two routes to one target.",
    )


def _branching_case(rng: random.Random) -> RetroCase:
    """One target, two precursor sets, so more than one route exists.

    The shipped library gives at most one route per target -- two
    disconnections of the same bond reach the same frontier and the second
    is skipped as visited -- so `top_k`'s cap, the ordering of routes against
    each other, and anything that compares two routes were never exercised
    by a case from the library. Two toy templates with different leaving
    groups are the smallest thing that produces two.
    """
    acyl = rng.choice(["C", "CC", "CCC", "c1ccccc1"])
    alkyl = rng.choice(["C", "CC", "CCC"])
    shelf = [f"{acyl}C(=O)O", f"{alkyl}O", f"{acyl}C(=O)Cl"]
    rng.shuffle(shelf)
    eng = ChemTransEngine([
        _toy_reverse_template("toy_ester_from_acid", "OH", 0.5),
        _toy_reverse_template("toy_ester_from_acid_chloride", "Cl", 0.4),
    ])
    target = parse_molecule(f"{acyl}C(=O)O{alkyl}").canonical_smiles
    return eng, shelf, target, "toy branching"


def _chaining_case(rng: random.Random) -> RetroCase:
    """A target two disconnections from the shelf, so the steps must chain.

    The shipped library has exactly one pair of reverse templates that
    chain, and no case built from it produced a route longer than one step,
    so the frontier bookkeeping `route_connectivity` exists to check was
    never reached: a route of one step chains trivially. Two toy templates
    where one's precursor is the other's product give a route of two.
    """
    acyl = rng.choice(["C", "CC", "CCC", "c1ccccc1"])
    alkyl = rng.choice(["C", "CC", "CCC"])
    eng = ChemTransEngine([
        _toy_reverse_template("toy_ester_from_acid", "OH", 0.5),
        ReactionTemplate(
            name="toy_alcohol_from_bromide",
            reaction_smarts="[C:1][Br:2].[OH2:3]>>[C:1][O:3].[Br:2]",
            reverse_smarts="[CX4:1][OX2H1:2]>>[C:1][Br].[OH2:2]",
            reversible=True,
            reaction_class="toy_substitution",
            evidence="hypothesis",
            confidence=0.45,
            notes="Fuzzer scaffolding, not a chemical claim: it exists so "
                  "that a route needs two steps.",
        ),
    ])
    shelf = [f"{acyl}C(=O)O", f"{alkyl}Br", "O"]
    rng.shuffle(shelf)
    target = parse_molecule(f"{acyl}C(=O)O{alkyl}").canonical_smiles
    return eng, shelf, target, "toy chaining"


#: Validation-stage decoys whose trigger is already in `CORPUS`, with it.
#: `tests/test_decoys.py` holds `TRIGGERS`, the input for every decoy; these
#: are the few a corpus sweep can reach, which is all this needs. A decoy
#: that stops firing on its trigger fails there, not here.
DECOYS_ON_CORPUS: dict[str, list[str]] = {
    "reduction_without_a_reductant": ["CC(C)=O"],
    "ketone_reduction_implicit_hydride": ["CC(C)=O"],
    "enolate_formation_without_a_base": ["CC(C)=O"],
    "anode_half_reaction_missing_electrons": ["O", "O"],
    "cathode_half_reaction_missing_electrons": ["O", "O"],
}


#: Substituted arenes whose Friedel-Crafts alkylation has more than one
#: product: ortho, meta and para. The only input in the library where one
#: template and one reactant set give several distinct product sets, which
#: is the only input where the product half of the deduplication key does
#: any work.
REGIO_ARENES = ["Oc1ccccc1", "Nc1ccccc1", "OC(=O)c1ccccc1", "Cc1ccccc1"]


def variant_case(rng: random.Random, size: int = 4
                 ) -> tuple[ChemTransEngine, list[str]]:
    """An engine and substrates that produce several products from one
    template and one reactant set."""
    templates = [*engine(rng, size).templates]
    names = {t.name for t in templates}
    if "friedel_crafts_alkylation" not in names:
        templates.append(library.template("friedel_crafts_alkylation"))
    substrates = [rng.choice(REGIO_ARENES), "CCl"]
    rng.shuffle(substrates)
    return ChemTransEngine(templates), substrates


def decoy_case(rng: random.Random, size: int = 5
               ) -> tuple[ChemTransEngine, list[str]]:
    """An engine that will produce a failing validation report, and the
    substrates that make it.

    A report can only contradict itself where a check fails, and the curated
    library produces no such report: 60 seeds of corpus sweeps returned 12
    findings and not one failing a check. One decoy and its trigger is the
    cheapest way to get one. The rest of the engine and a little corpus
    noise are still random, because what the property checks is the whole
    sweep's reports and not the decoy's.
    """
    name = rng.choice(sorted(DECOYS_ON_CORPUS))
    templates = [*engine(rng, size).templates, library.template(name)]
    substrates = [*DECOYS_ON_CORPUS[name], *molecules(rng, rng.randint(0, 2))]
    rng.shuffle(substrates)
    return ChemTransEngine(templates), substrates


def retro_case(rng: random.Random) -> RetroCase:
    """A `synthesize` question: (engine, starting materials, target, how).

    Guided, because the blind version was vacuous. Drawing an engine and a
    target independently out of the corpus produced a route in 21 of 200
    seeds and a route of more than one step in none of them, so the
    properties over routes -- that the steps chain, that budgets bound, that
    two searches agree -- mostly examined an empty list. A target the
    library is recorded as making, or one reached by running the engine
    forwards, gives those properties something to check.

    One case in five is a toy case -- the only shapes that produce more than
    one route, or a route of more than one step -- and one in five is still
    blind: a question with no answer exercises the search's exhaustion path,
    and that path returning no route is as much a property as the rest.
    """
    draw = rng.random()
    if draw < 0.1:
        return _branching_case(rng)
    if draw < 0.2:
        return _chaining_case(rng)
    builders = [_known_reaction_case, _forward_built_case]
    rng.shuffle(builders)
    if draw > 0.8:
        builders = []
    for builder in builders:
        case = builder(rng)
        if case is not None:
            return case
    eng = reversible_engine(rng)
    return (eng, molecules(rng, rng.randint(1, 4)), rng.choice(CORPUS),
            "unguided")
