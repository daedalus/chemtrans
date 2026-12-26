"""Bond polarity, coordination number, and the shape VSEPR predicts.

The questions an inorganic course asks of a structure, as far as a molecular
graph can answer them. Three of them:

- **How ionic is this bond?** From the electronegativity difference, using
  the table `chemtrans.oxidation` already keeps -- the same numbers the
  oxidation states are assigned with, so the two cannot disagree.
- **How many things are bound to this atom?** Counting coordinate bonds,
  which `chemtrans.chelation` explains RDKit's ring finder ignores.
- **What shape is it?** Steric number from sigma bonds and lone pairs, then
  the VSEPR table.

**What a lattice is not.** Sodium chloride is not a molecule and this
package cannot represent one. Written as `[Na+].[Cl-]` it is two ions with
no bond between them, so `classify_bonds` reports nothing at all -- not an
ionic bond, nothing -- and `bond_character("Na", "Cl")` has to be asked
directly, as a question about the pair of elements rather than about a
structure. Several templates in `library.group("solvay_process")` are net
ionic equations for exactly this reason.

**What VSEPR is worth.** It predicts the shape of a main-group centre from
electron-pair repulsion and gets the common cases right. It says nothing
about bond lengths or precise angles, it has no account of transition metal
geometry -- where d-electron configuration and ligand field decide -- and
this module refuses rather than guesses there. Geometry is also only
computable from the structure as drawn: a complex written as separate ions
has no coordination to count.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import exp

# The optional import lives in chemistry.py and is re-exported from there:
# every module that repeated the try/except added the same mypy finding to
# the baseline, which is a cost paid per copy for nothing.
from .chemistry import Chem, require_rdkit, to_rdkit
from .models import Molecule
from .oxidation import electronegativity

#: Electronegativity difference above which a bond is conventionally called
#: ionic, and below which it is called non-polar. The boundaries are a
#: teaching convention, not physics: the character varies continuously and
#: 1.7 corresponds to roughly 50% ionic character on Pauling's own estimate.
IONIC_DIFFERENCE = 1.7
NONPOLAR_DIFFERENCE = 0.4

#: Atomic number ranges of the d- and f-block. VSEPR is not applied to these.
_TRANSITION_RANGES = ((21, 30), (39, 48), (57, 80), (89, 112))

#: Shape by (bonding domains, lone pairs). Only the filled cells exist: a
#: combination absent here has no accepted VSEPR name, which is an answer
#: rather than a gap.
VSEPR_SHAPES: dict[tuple[int, int], str] = {
    (1, 0): "terminal", (1, 1): "terminal", (1, 2): "terminal",
    (1, 3): "terminal",
    (2, 0): "linear", (2, 1): "bent", (2, 2): "bent", (2, 3): "linear",
    (3, 0): "trigonal planar", (3, 1): "trigonal pyramidal",
    (3, 2): "T-shaped",
    (4, 0): "tetrahedral", (4, 1): "seesaw", (4, 2): "square planar",
    (5, 0): "trigonal bipyramidal", (5, 1): "square pyramidal",
    (6, 0): "octahedral",
}


@dataclass(frozen=True)
class BondCharacter:
    """How polar one bond is, from the two elements alone."""
    first: str
    second: str
    difference: float
    character: str
    ionic_percent: float
    indices: tuple[int, int] | None = None

    def to_dict(self) -> dict:
        return {"first": self.first, "second": self.second,
                "difference": self.difference, "character": self.character,
                "ionic_percent": self.ionic_percent,
                "indices": list(self.indices) if self.indices else None}


@dataclass
class GeometryReport:
    """One centre's coordination and the shape VSEPR gives it."""
    symbol: str
    index: int
    bonding_domains: int
    lone_pairs: int | None
    steric_number: int | None
    shape: str | None
    coordinate_bonds: int
    warnings: list[str]
    limitations: list[str]

    def to_dict(self) -> dict:
        return {"symbol": self.symbol, "index": self.index,
                "bonding_domains": self.bonding_domains,
                "lone_pairs": self.lone_pairs,
                "steric_number": self.steric_number, "shape": self.shape,
                "coordinate_bonds": self.coordinate_bonds,
                "warnings": self.warnings, "limitations": self.limitations}


def _is_transition_or_f_block(atomic_number: int) -> bool:
    return any(low <= atomic_number <= high for low, high in _TRANSITION_RANGES)


def bond_character(first: str, second: str,
                   indices: tuple[int, int] | None = None) -> BondCharacter:
    """Classify a bond between two elements by electronegativity difference.

    A question about a pair of elements, not about a structure: it answers
    for Na-Cl whether or not any molecule with that bond can be written.
    `ionic_percent` is Pauling's estimate, 1 - exp(-(dX/2)^2), which is a
    smooth function -- the three names this returns are cuts through it.

    Raises `ElectronegativityUnknown` for an element not in the table.
    """
    difference = abs(electronegativity(first) - electronegativity(second))
    if difference >= IONIC_DIFFERENCE:
        character = "ionic"
    elif difference > NONPOLAR_DIFFERENCE:
        character = "polar_covalent"
    else:
        character = "nonpolar_covalent"
    return BondCharacter(
        first=first, second=second, difference=round(difference, 2),
        character=character,
        ionic_percent=round(100.0 * (1.0 - exp(-((difference / 2.0) ** 2))), 1),
        indices=indices,
    )


def classify_bonds(molecule: Molecule | str) -> tuple[BondCharacter, ...]:
    """Every bond the structure actually draws, classified.

    Bonds, not contacts: ions written as separate fragments are not bonded
    and are not reported. An empty result for `[Na+].[Cl-]` means the
    structure has no bonds, not that it has no ionic character.

    Hydrogens are included even where the SMILES leaves them implicit, since
    a C-H or O-H is usually the most polar bond in an organic molecule and
    omitting it would make the answer misleading.
    """
    require_rdkit()
    mol = to_rdkit(molecule)
    found: list[BondCharacter] = []
    for bond in mol.GetBonds():
        begin, end = bond.GetBeginAtom(), bond.GetEndAtom()
        found.append(bond_character(begin.GetSymbol(), end.GetSymbol(),
                                    indices=(begin.GetIdx(), end.GetIdx())))
    for atom in mol.GetAtoms():
        for _ in range(atom.GetTotalNumHs()):
            found.append(bond_character(atom.GetSymbol(), "H",
                                        indices=(atom.GetIdx(), -1)))
    return tuple(found)


def coordination_number(molecule: Molecule | str, index: int) -> int:
    """How many atoms are bound to one centre, coordinate bonds included.

    Implicit hydrogens count. Bond order does not: a double bond is one
    neighbour, because this is a count of what is attached and not of the
    electrons doing the attaching.
    """
    require_rdkit()
    mol = to_rdkit(molecule)
    if not 0 <= index < mol.GetNumAtoms():
        raise IndexError(f"No atom {index} in a molecule of "
                         f"{mol.GetNumAtoms()} atoms")
    atom = mol.GetAtomWithIdx(index)
    return atom.GetDegree() + atom.GetTotalNumHs()


def vsepr_shape(bonding_domains: int, lone_pairs: int) -> str | None:
    """The VSEPR name for a steric arrangement, or None if it has none.

    A pure lookup in `VSEPR_SHAPES`, exposed because the table is worth
    asking directly -- "what is four domains and two lone pairs called" is a
    question about VSEPR, not about any molecule.
    """
    if bonding_domains < 0 or lone_pairs < 0:
        raise ValueError("Domain counts cannot be negative")
    return VSEPR_SHAPES.get((bonding_domains, lone_pairs))


def analyze_geometry(molecule: Molecule | str, index: int) -> GeometryReport:
    """Coordination and VSEPR shape for one atom.

    Lone pairs are counted as (valence electrons - formal charge - bond
    orders - hydrogens) / 2, which is the electron bookkeeping every VSEPR
    exercise does by hand. Where that leaves an odd electron the count is
    reported anyway, with a warning: a radical has no VSEPR shape in the
    ordinary sense.

    For a d- or f-block centre `lone_pairs`, `steric_number` and `shape` come
    back None. VSEPR has no account of transition metal geometry, and
    inventing one from the same arithmetic would be wrong rather than
    approximate.
    """
    require_rdkit()
    mol = to_rdkit(molecule)
    if not 0 <= index < mol.GetNumAtoms():
        raise IndexError(f"No atom {index} in a molecule of "
                         f"{mol.GetNumAtoms()} atoms")
    atom = mol.GetAtomWithIdx(index)
    hydrogens = atom.GetTotalNumHs()
    domains = atom.GetDegree() + hydrogens
    coordinate = sum(1 for b in atom.GetBonds()
                     if b.GetBondType() == Chem.BondType.DATIVE)

    warnings: list[str] = []
    limitations = [
        "VSEPR predicts a shape from electron-pair repulsion. It gives no "
        "bond lengths and no precise angles; the deviations -- water's "
        "104.5 degrees against a tetrahedral 109.5 -- are exactly what it "
        "cannot quantify.",
        "Coordination has to be drawn to be counted. A complex written as "
        "separate ions has no bonds to its centre and reports none.",
    ]

    if _is_transition_or_f_block(atom.GetAtomicNum()):
        warnings.append(
            f"{atom.GetSymbol()} is a d- or f-block element: VSEPR does not "
            f"apply, and ligand field effects decide the geometry. Only the "
            f"coordination number is reported."
        )
        return GeometryReport(
            symbol=atom.GetSymbol(), index=index, bonding_domains=domains,
            lone_pairs=None, steric_number=None, shape=None,
            coordinate_bonds=coordinate, warnings=warnings,
            limitations=limitations)

    outer = Chem.GetPeriodicTable().GetNOuterElecs(atom.GetAtomicNum())
    # Electrons this atom put into bonds. A dative bond is the exception
    # twice over: the donor supplies the whole pair, so it spends two, and
    # the acceptor spends none while still gaining a domain.
    spent = float(hydrogens)
    for bond in atom.GetBonds():
        if bond.GetBondType() != Chem.BondType.DATIVE:
            spent += bond.GetBondTypeAsDouble()
        elif bond.GetBeginAtomIdx() == index:
            spent += 2.0
    # No branch for a negative remainder: sanitization refuses a structure
    # that overfills a valence shell, so one cannot reach this function.
    nonbonding = outer - atom.GetFormalCharge() - spent
    if int(nonbonding) % 2:
        warnings.append(
            "An odd electron is left over: this centre is a radical, and the "
            "lone pair count rounds it down."
        )
    lone_pairs = int(nonbonding) // 2
    shape = vsepr_shape(domains, lone_pairs)
    if shape is None:
        warnings.append(
            f"{domains} bonding domains with {lone_pairs} lone pairs has no "
            f"accepted VSEPR name; VSEPR_SHAPES lists the ones that do."
        )

    return GeometryReport(
        symbol=atom.GetSymbol(), index=index, bonding_domains=domains,
        lone_pairs=lone_pairs, steric_number=domains + lone_pairs,
        shape=shape, coordinate_bonds=coordinate, warnings=warnings,
        limitations=limitations)
