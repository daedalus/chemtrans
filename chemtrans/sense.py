"""Does a product survive as drawn?

A template application can balance every atom and charge and still name a
structure nobody could hold: vinyl alcohol from ethanol, an imidic acid from
acetic acid and methylamine. Conservation checks cannot see that, because
the atoms are all there. This module looks at one thing they do not: whether
a product carries a motif that rearranges or falls apart on its own.

`UNSTABLE_MOTIFS` is a short curated list. Each entry is a graph pattern for
a structure that collapses to something else without a reagent:

- an enol tautomerises to the carbonyl (vinyl alcohol -> acetaldehyde);
- an imidic acid tautomerises to the amide;
- a geminal diol loses water to the carbonyl (acetaldehyde hydrate);
- a carbon radical or carbene has no valence satisfied, so it is an
  intermediate and never a product.

Three things follow from it being a curated list:

- **A clean result is not a stable molecule.** It says no listed motif
  matched. Peroxides, strained rings, acyl azides and the rest of what
  chemists avoid are not listed, and nothing here estimates stability,
  energy or hazard.
- **A flag is a graph match.** Stabilised cases exist and the patterns carve
  out the common ones -- a 1,3-dicarbonyl enol, a trihalomethyl hydrate --
  but not all of them. A flagged product is one to look at, not one that
  cannot exist.
- **It cannot see a wrong template that makes a stable product.** The
  `paraffin_dehydrogenation` template applied to ethanol is caught only
  because vinyl alcohol is an enol. Applied to something whose product is
  stable, the same mistake passes. Substrate scope is not checked here.

Carbonic, alkylcarbonic and carbamic acids are deliberately not listed. They
decompose to CO2 but they are real species in solution, and the library
ships templates for them on purpose.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

from .chemistry import Chem, require_rdkit, to_rdkit
from .models import Molecule


@dataclass(frozen=True)
class UnstableMotif:
    """One curated motif, and what it collapses to. `smarts` is None for a
    motif decided from an atom property, which SMARTS cannot express."""
    name: str
    smarts: str | None
    note: str


#: The motifs, in a stable order. Patterns are written against RDKit's
#: sanitised graph, where aromatic atoms are lowercase: `[CX3]` is never
#: part of an aromatic ring, which keeps phenol out of the enol pattern.
UNSTABLE_MOTIFS: tuple[UnstableMotif, ...] = (
    UnstableMotif(
        "enol",
        # The first carbon must not sit next to a C=O/C=N/C=S: a 1,3-dicarbonyl
        # enol is stabilised by that conjugation and isolates.
        "[CX3;!$([CX3]-[CX3]=[O,N,S])]=[CX3]-[OX2H]",
        "tautomerises to the carbonyl; stabilised enols, such as the enol "
        "of a 1,3-diketone, are excluded",
    ),
    UnstableMotif(
        "gem_diol",
        # Two hydroxyls on one sp3 carbon. A trihalomethyl neighbour (chloral
        # hydrate) pulls the equilibrium to the hydrate, so it is excluded.
        "[CX4;!$(C-C([F,Cl,Br])([F,Cl,Br])[F,Cl,Br])]([OX2H])[OX2H]",
        "loses water to the carbonyl; hydrates held by a trihalomethyl "
        "group are excluded",
    ),
    UnstableMotif(
        "imidic_acid",
        "[CX3](=[NX2])[OX2H]",
        "tautomerises to the amide",
    ),
    UnstableMotif(
        "carbon_radical",
        # Radical electrons are an atom property, so no SMARTS; see
        # `_has_carbon_radical`. Carbon only: nitric oxide is a stable
        # radical and a bare metal atom carries radical electrons in RDKit's
        # accounting, so a general radical check flags both for nothing.
        None,
        "a carbon radical or carbene is an intermediate, not a product",
    ),
)


@lru_cache(maxsize=64)
def _pattern(smarts: str):
    """One compiled query, shared across calls."""
    require_rdkit()
    query = Chem.MolFromSmarts(smarts)
    if query is None:
        raise ValueError(f"Invalid motif SMARTS: {smarts}")
    return query


def _has_carbon_radical(mol) -> bool:
    return any(atom.GetAtomicNum() == 6 and atom.GetNumRadicalElectrons() > 0
               for atom in mol.GetAtoms())


def unstable_motifs(molecule: Molecule | str) -> tuple[str, ...]:
    """Names of the listed motifs the molecule carries, once each, in
    `UNSTABLE_MOTIFS` order. Empty means none of them matched, which is not
    a finding that the molecule is stable.

    Raises ValueError for an empty or unparseable SMILES rather than
    returning the empty tuple: "could not read it" and "nothing wrong" are
    different answers.
    """
    require_rdkit()
    if isinstance(molecule, str) and not molecule.strip():
        raise ValueError("SMILES must be a non-empty string")
    mol = to_rdkit(molecule)
    found: list[str] = []
    for motif in UNSTABLE_MOTIFS:
        if motif.smarts is None:
            hit = _has_carbon_radical(mol)
        else:
            hit = mol.HasSubstructMatch(_pattern(motif.smarts))
        if hit:
            found.append(motif.name)
    return tuple(found)
