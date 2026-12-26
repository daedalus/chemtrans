"""Inputs the fuzzer draws from: molecules, and engines built from the library.

The SMILES below are small, cheap to sanitize, and chosen to hit the
functional groups the curated templates actually match -- a corpus of
molecules no template touches would exercise the enumeration and nothing
else.
"""
from __future__ import annotations

import random

from chemtrans import ChemTransEngine, library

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
