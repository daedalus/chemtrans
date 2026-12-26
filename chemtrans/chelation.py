"""Perceiving the rings that coordinate bonds close.

A bidentate ligand gripping a metal forms a ring, and that ring is the
whole subject of chelation. RDKit will not see it: ring perception ignores
dative bonds, so ethylenediamine on nickel -- five atoms joined by five
bonds, which by Euler's formula is unambiguously one cycle -- reports
`NumRings() == 0`, and not one of its bonds answers `IsInRing()`.

The fix turned out to be smaller than expected. It is not that RDKit
cannot see the ring but that the ring finder run during sanitization
leaves dative bonds out, while `FastFindRings` does not. Calling that
explicitly on a copy is the whole of it -- no rewriting of bonds, which an
earlier version of this module did on the assumption that coordinate bonds
had to be disguised as ordinary ones. They do not, and the test suite
noticed the step was doing nothing.

The copy is still needed: `FastFindRings` writes ring information into the
molecule it is given, and the molecule the caller passed is left alone.

**What this does and does not establish.** It finds the ring. It says
nothing about the chelate effect, which is why a bidentate ligand binds
orders of magnitude more tightly than two separate monodentate ones. That
effect is largely entropic -- one ligand displacing two raises the particle
count -- and it is thermodynamics, not topology. Nothing here computes it,
and `chemtrans/thermo.py` has no data for complexes.

Nor can it infer coordination that was never drawn. A complex written as
separate ions has no bonds between metal and ligand and therefore no ring,
and no amount of perception will supply one.
"""
from __future__ import annotations

from dataclasses import dataclass

# The optional import lives in chemistry.py and is re-exported from there:
# every module that repeated the try/except added the same mypy finding to
# the baseline, which is a cost paid per copy for nothing.
from .chemistry import Chem, require_rdkit, to_rdkit
from .models import Molecule

#: Elements treated as non-metals when naming the acceptor of a dative
#: bond. Everything else counts as a metal. Coordination chemistry is
#: mostly about metals, but a dative bond can end on boron or phosphorus,
#: and calling those metals would be wrong.
NON_METALS = frozenset({
    "H", "He", "B", "C", "N", "O", "F", "Ne", "Si", "P", "S", "Cl", "Ar",
    "Ge", "As", "Se", "Br", "Kr", "Sb", "Te", "I", "Xe", "At", "Rn",
})

#: Ring sizes that chelates overwhelmingly adopt. Reported as context,
#: never used to accept or reject a ring: an unusual size is a fact about
#: the structure, not an error.
FAVOURED_RING_SIZES = (5, 6)


@dataclass(frozen=True)
class ChelateRing:
    """One ring closed with the help of at least one coordinate bond."""
    atoms: tuple[int, ...]
    size: int
    dative_bonds: int
    acceptor_index: int | None
    acceptor_symbol: str | None
    donor_indices: tuple[int, ...]
    donor_symbols: tuple[str, ...]

    @property
    def acceptor_is_metal(self) -> bool:
        return (self.acceptor_symbol is not None
                and self.acceptor_symbol not in NON_METALS)

    @property
    def favoured_size(self) -> bool:
        """Whether the ring is one of the sizes chelates usually adopt.

        Context only. A seven-membered chelate is unusual, not invalid.
        """
        return self.size in FAVOURED_RING_SIZES

    def to_dict(self) -> dict:
        return {"atoms": list(self.atoms), "size": self.size,
                "dative_bonds": self.dative_bonds,
                "acceptor_index": self.acceptor_index,
                "acceptor_symbol": self.acceptor_symbol,
                "donor_indices": list(self.donor_indices),
                "donor_symbols": list(self.donor_symbols),
                "acceptor_is_metal": self.acceptor_is_metal,
                "favoured_size": self.favoured_size}


@dataclass
class ChelationReport:
    """Every ring found once coordinate bonds are counted."""
    rings: tuple[ChelateRing, ...]
    covalent_ring_count: int
    denticity: dict[int, int]
    warnings: list[str]
    limitations: list[str]

    @property
    def chelate_rings(self) -> tuple[ChelateRing, ...]:
        """Rings that a coordinate bond helped to close."""
        return tuple(r for r in self.rings if r.dative_bonds)

    @property
    def is_chelated(self) -> bool:
        return bool(self.chelate_rings)

    def to_dict(self) -> dict:
        return {"rings": [r.to_dict() for r in self.rings],
                "chelate_rings": [r.to_dict() for r in self.chelate_rings],
                "covalent_ring_count": self.covalent_ring_count,
                "denticity": dict(self.denticity),
                "is_chelated": self.is_chelated,
                "warnings": self.warnings, "limitations": self.limitations}


def _perceive(mol):
    """Ring perception with dative bonds counted as connections.

    `FastFindRings` counts them; the ring finder that runs during
    sanitization does not, which is the entire reason a chelate reports no
    rings. Done on a copy because it writes its findings into the molecule
    it is handed.
    """
    perceived = Chem.Mol(mol)
    Chem.FastFindRings(perceived)
    return perceived


def analyze_chelation(molecule: Molecule | str) -> ChelationReport:
    """Find the rings in a molecule, coordinate bonds included.

    `covalent_ring_count` is what RDKit saw unaided, so the difference
    between it and the rings reported here is exactly what counting dative
    bonds bought.
    """
    require_rdkit()
    mol = to_rdkit(molecule)

    dative_pairs: dict[frozenset[int], tuple[int, int]] = {}
    denticity: dict[int, int] = {}
    for bond in mol.GetBonds():
        if bond.GetBondType() != Chem.BondType.DATIVE:
            continue
        donor = bond.GetBeginAtomIdx()
        acceptor = bond.GetEndAtomIdx()
        dative_pairs[frozenset((donor, acceptor))] = (donor, acceptor)
        denticity[acceptor] = denticity.get(acceptor, 0) + 1

    covalent_ring_count = mol.GetRingInfo().NumRings()
    perceived = _perceive(mol)

    rings: list[ChelateRing] = []
    for atom_ring in perceived.GetRingInfo().AtomRings():
        size = len(atom_ring)
        donors: list[int] = []
        acceptors: list[int] = []
        dative_in_ring = 0
        for position, atom in enumerate(atom_ring):
            neighbour = atom_ring[(position + 1) % size]
            pair = dative_pairs.get(frozenset((atom, neighbour)))
            if pair is None:
                continue
            dative_in_ring += 1
            donors.append(pair[0])
            acceptors.append(pair[1])

        # One acceptor is the ordinary case; a ring bridging two metals
        # has more, and naming one of them would be arbitrary.
        acceptor_index = acceptors[0] if len(set(acceptors)) == 1 else None
        rings.append(ChelateRing(
            atoms=tuple(atom_ring), size=size, dative_bonds=dative_in_ring,
            acceptor_index=acceptor_index,
            acceptor_symbol=(mol.GetAtomWithIdx(acceptor_index).GetSymbol()
                             if acceptor_index is not None else None),
            donor_indices=tuple(sorted(set(donors))),
            donor_symbols=tuple(mol.GetAtomWithIdx(i).GetSymbol()
                                for i in sorted(set(donors))),
        ))

    warnings: list[str] = []
    if dative_pairs and not any(r.dative_bonds for r in rings):
        warnings.append(
            "Coordinate bonds are present but close no ring, so the ligands "
            "here are monodentate as drawn. A chelate needs one ligand "
            "bound through two or more donor atoms."
        )
    unusual = [r.size for r in rings if r.dative_bonds and not r.favoured_size]
    if unusual:
        warnings.append(
            f"Chelate ring sizes {unusual} are outside the five- and "
            f"six-membered rings chelates almost always adopt. That is a "
            f"remark about the structure, not an error."
        )

    return ChelationReport(
        rings=tuple(rings), covalent_ring_count=covalent_ring_count,
        denticity=denticity, warnings=warnings,
        limitations=[
            "Topology only. The chelate effect -- why a bidentate ligand "
            "binds far more tightly than two monodentate ones -- is "
            "largely entropic and is not computed anywhere in this "
            "package.",
            "Coordination has to be drawn to be seen. A complex written "
            "as separate ions has no metal-ligand bonds and so no ring.",
            "Rings come from FastFindRings, which is a quick ring finder "
            "rather than a symmetrized smallest-set: the count is "
            "reliable, the particular rings chosen for a fused system "
            "need not be.",
        ],
    )


def chelate_rings(molecule: Molecule | str) -> tuple[ChelateRing, ...]:
    """The rings that coordinate bonds close, and nothing else."""
    return analyze_chelation(molecule).chelate_rings


def denticity(molecule: Molecule | str) -> dict[int, int]:
    """How many donor atoms each acceptor carries, by atom index.

    Counts coordinate bonds arriving at an atom, so it reports two for a
    bidentate ligand and also two for two monodentate ones: denticity of
    the *centre*, not of any single ligand.
    """
    return analyze_chelation(molecule).denticity


def is_chelated(molecule: Molecule | str) -> bool:
    """Whether any ligand grips through two or more donors."""
    return analyze_chelation(molecule).is_chelated
