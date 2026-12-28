"""Perceiving the rings that coordinate bonds close.

A bidentate ligand gripping a metal forms a ring, and that ring is the
whole subject of chelation. RDKit will not see it: ring perception ignores
dative bonds, so ethylenediamine on nickel -- five atoms joined by five
bonds, which by Euler's formula is unambiguously one cycle -- reports
`NumRings() == 0`, and not one of its bonds answers `IsInRing()`.

`FastFindRings` does count dative bonds, and an earlier version of this
module used it. It finds *a* cycle basis, not the smallest one, and which
cycles it picks depends on atom order. That is harmless for one bidentate
ligand and wrong for anything bigger: on HOPO 14-1, an octadentate chelator
with four arms on one Zr, it returned rings of 9, 20, 21 and 29 atoms
beside a single correct 5, and returned a different set again when the same
complex was written in a different atom order.

So the rings are not perceived at all now; they are constructed from the
coordinate bonds, which is what the question was. For two donors on one
acceptor, the chelate ring is the shortest path between them through the
ligand, plus the acceptor. A pair is reported when no third donor lies on
that path -- so the outer nitrogens of a linear tetraamine, whose loop runs
through the two between them, are not counted as making a ring of their own
-- and when the ring is no larger than `MAX_CHELATE_RING_SIZE`. Both tests
are needed, and the second is the only place in this module where ring size
decides rather than describes.

The search runs over the molecule as given and writes nothing to it.

**What this does and does not establish.** It finds the ring, and counts
the donors each ligand binds through. It says nothing about the chelate
effect, which is why a bidentate ligand binds orders of magnitude more
tightly than two separate monodentate ones. That effect is largely entropic
-- one ligand displacing two raises the particle count -- and it is
thermodynamics, not topology. Nothing here computes it, and
`chemtrans/thermo.py` has no data for complexes. Denticity is a count of
donors, not a stability constant: whether a chelator holds one metal more
tightly than another has no representation in this package.

Nor can it infer coordination that was never drawn. A complex written as
separate ions has no bonds between metal and ligand and therefore no ring,
and no amount of perception will supply one.
"""
from __future__ import annotations

from collections import deque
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

#: The largest ring reported as a chelate ring. Four- and seven-membered
#: chelates exist -- a carboxylate bound through both oxygens gives four --
#: so the cap is above them rather than at the favoured sizes. Beyond it a
#: loop through the metal is the ligand's own framework: two arms of a
#: polydentate ligand are joined by its backbone whether or not either arm
#: is bound, and that loop is not a ring the grip creates. This is the one
#: place where ring size decides anything.
MAX_CHELATE_RING_SIZE = 8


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


@dataclass(frozen=True)
class LigandBinding:
    """One ligand's grip on one acceptor.

    Denticity here is of the *ligand*: how many of its own atoms donate to
    that acceptor. One octadentate ligand reports eight; eight monodentate
    ligands report one each. `ChelationReport.denticity` cannot tell those
    apart, because it counts bonds arriving at the acceptor.
    """
    acceptor_index: int
    acceptor_symbol: str | None
    donor_indices: tuple[int, ...]
    donor_symbols: tuple[str, ...]

    @property
    def denticity(self) -> int:
        return len(self.donor_indices)

    def to_dict(self) -> dict:
        return {"acceptor_index": self.acceptor_index,
                "acceptor_symbol": self.acceptor_symbol,
                "donor_indices": list(self.donor_indices),
                "donor_symbols": list(self.donor_symbols),
                "denticity": self.denticity}


@dataclass
class ChelationReport:
    """Every ring found once coordinate bonds are counted."""
    rings: tuple[ChelateRing, ...]
    covalent_ring_count: int
    denticity: dict[int, int]
    ligands: tuple[LigandBinding, ...]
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
                "ligands": [x.to_dict() for x in self.ligands],
                "is_chelated": self.is_chelated,
                "warnings": self.warnings, "limitations": self.limitations}


def _paths_within(mol, start: int, acceptors: frozenset[int],
                  max_distance: int) -> dict[int, tuple[int, ...]]:
    """Shortest paths from `start` to every atom at most `max_distance`
    bonds away that stays inside the ligand.

    Breadth-first, with every acceptor excluded, so the path cannot take a
    short cut back through a metal: that would make a two-donor ring out of
    two ligands that are not joined to each other. `max_distance` bounds the
    BFS: a chelate ring is no larger than `MAX_CHELATE_RING_SIZE`, so atoms
    beyond that radius can never be part of a reported ring.
    """
    previous: dict[int, int | None] = {start: None}
    queue = deque([(start, 0)])
    while queue:
        current, distance = queue.popleft()
        if distance >= max_distance:
            continue
        for neighbour in mol.GetAtomWithIdx(current).GetNeighbors():
            index = neighbour.GetIdx()
            if index in previous or index in acceptors:
                continue
            previous[index] = current
            queue.append((index, distance + 1))
    paths: dict[int, tuple[int, ...]] = {}
    for atom in previous:
        path = [atom]
        parent = previous[atom]
        while parent is not None:
            path.append(parent)
            parent = previous[parent]
        paths[atom] = tuple(reversed(path))
    return paths


def _chelate_rings(mol, donors_by_acceptor: dict[int, list[int]]):
    """The rings two donors on one acceptor close through the ligand.

    A pair qualifies on two counts, and both are needed. The path between
    the donors must carry no third donor of the same acceptor, which is
    what makes them neighbours along the ligand: the first and last
    nitrogens of a linear tetraamine are joined, but the loop they close
    runs through the two between them and is not a ring either of them
    makes. And the ring must be no larger than `MAX_CHELATE_RING_SIZE`,
    which is what separates a chelate ring from the ligand's own
    framework: on HOPO 14-1 the four arms close five-membered rings, while
    an arm paired with the next one across the spermine backbone closes a
    loop of twenty-odd atoms that no one would call a chelate ring.
    """
    acceptors = frozenset(donors_by_acceptor)
    rings = []
    # Length of the path between two donors is at most MAX - 1 atoms, i.e.
    # MAX - 2 bonds, since the acceptor adds one atom to the ring.
    max_distance = MAX_CHELATE_RING_SIZE - 2
    for acceptor, donors in sorted(donors_by_acceptor.items()):
        donor_set = frozenset(donors)
        ordered = sorted(donors)
        for i, first in enumerate(ordered):
            if i + 1 >= len(ordered):
                break
            # One BFS per first donor, shared by every second donor, rather
            # than one BFS per pair; and each unordered pair once.
            paths = _paths_within(mol, first, acceptors, max_distance)
            for second in ordered[i + 1:]:
                path = paths.get(second)
                if path is None:
                    continue
                # +1 for the acceptor, which closes the path into a ring.
                size = len(path) + 1
                if size > MAX_CHELATE_RING_SIZE:
                    continue
                # Any third donor of this acceptor on the path means the loop
                # is the larger one, not a ring of its own.
                if not donor_set.isdisjoint(path[1:-1]):
                    continue
                rings.append(_ring(mol, size, acceptor, path))
    # Sorted so the report does not depend on the order the bonds were
    # written in: FastFindRings returned a different set for the same
    # complex written two ways.
    return tuple(sorted(rings, key=lambda r: (r.size, r.atoms)))


def _ligand_components(mol, acceptors: frozenset[int]) -> dict[int, int]:
    """Component of every non-acceptor atom in the graph with acceptors
    removed. Two atoms share a component exactly when a path that never
    enters an acceptor joins them."""
    component_of: dict[int, int] = {}
    next_component = 0
    for atom in mol.GetAtoms():
        start = atom.GetIdx()
        if start in acceptors or start in component_of:
            continue
        component_of[start] = next_component
        queue = deque([start])
        while queue:
            current = queue.popleft()
            for neighbour in mol.GetAtomWithIdx(current).GetNeighbors():
                index = neighbour.GetIdx()
                if index in acceptors or index in component_of:
                    continue
                component_of[index] = next_component
                queue.append(index)
        next_component += 1
    return component_of


def _donors_together(mol, first: int, remaining: list[int],
                     acceptors: frozenset[int],
                     component_of: dict[int, int]) -> list[int]:
    """The donors of `remaining` that one path, never through an acceptor,
    joins to `first`."""
    if first in acceptors:
        # A donor that is itself an acceptor cannot be entered by the path;
        # it only gathers the components its own non-acceptor neighbours
        # belong to.
        adjacent: set[int] = set()
        for neighbour in mol.GetAtomWithIdx(first).GetNeighbors():
            index = neighbour.GetIdx()
            if index not in acceptors:
                adjacent.add(component_of[index])
        return [
            d for d in remaining
            if d == first
            or (d not in acceptors and component_of[d] in adjacent)
        ]
    component = component_of[first]
    return [
        d for d in remaining
        if d not in acceptors and component_of[d] == component
    ]


def _ligand_bindings(mol, donors_by_acceptor: dict[int, list[int]]):
    """Group each acceptor's donors into the ligands they belong to.

    Two donors are on the same ligand when a path joins them that does not
    pass through an acceptor -- the same test the rings use, so the two
    answers cannot disagree. A ligand bridging two metals is reported once
    per metal, with the donors it gives that one.
    """
    acceptors = frozenset(donors_by_acceptor)
    # Components are computed once for the whole molecule instead of running
    # a BFS for every donor pair (the old O(donors^2) path checks).
    component_of = _ligand_components(mol, acceptors)
    bindings = []
    for acceptor, donors in sorted(donors_by_acceptor.items()):
        remaining = sorted(donors)
        while remaining:
            together = _donors_together(mol, remaining[0], remaining,
                                       acceptors, component_of)
            grouped = set(together)
            remaining = [d for d in remaining if d not in grouped]
            bindings.append(LigandBinding(
                acceptor_index=acceptor,
                acceptor_symbol=mol.GetAtomWithIdx(acceptor).GetSymbol(),
                donor_indices=tuple(together),
                donor_symbols=tuple(mol.GetAtomWithIdx(i).GetSymbol()
                                    for i in together),
            ))
    return tuple(bindings)


def _ring(mol, size: int, acceptor: int, path: tuple[int, ...]) -> ChelateRing:
    """One chelate ring, from the ligand path and the acceptor closing it.

    `dative_bonds` is how many of the two closing bonds are dative. Glycinate
    drawn with one dative bond and one ordinary one gives 1, and is a chelate
    ring all the same.
    """
    donors = (path[0], path[-1])
    dative = sum(1 for d in donors
                 if mol.GetBondBetweenAtoms(d, acceptor).GetBondType()
                 == Chem.BondType.DATIVE)
    return ChelateRing(
        atoms=(*path, acceptor), size=size, dative_bonds=dative,
        acceptor_index=acceptor,
        acceptor_symbol=mol.GetAtomWithIdx(acceptor).GetSymbol(),
        donor_indices=tuple(sorted(donors)),
        donor_symbols=tuple(mol.GetAtomWithIdx(i).GetSymbol()
                            for i in sorted(donors)),
    )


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

    # Ordinary rings are RDKit's own smallest set, which was never wrong:
    # it simply left the dative bonds out. The chelate rings are built from
    # those bonds and added to it.
    covalent = tuple(
        ChelateRing(atoms=tuple(atom_ring), size=len(atom_ring),
                    dative_bonds=0, acceptor_index=None, acceptor_symbol=None,
                    donor_indices=(), donor_symbols=())
        for atom_ring in mol.GetRingInfo().AtomRings()
    )
    # A centre is an atom that receives at least one coordinate bond, and
    # every atom bonded to it is then a donor -- including one whose bond is
    # drawn as an ordinary bond. Glycinate on copper is written with a
    # dative bond from nitrogen and a ring-closure bond from the carboxylate
    # oxygen, and it is bidentate either way: which bonds get the arrow is a
    # drawing convention, not chemistry.
    donors_by_acceptor: dict[int, list[int]] = {
        acceptor: [n.GetIdx() for n in mol.GetAtomWithIdx(acceptor).GetNeighbors()]
        for acceptor in denticity
    }
    rings = covalent + _chelate_rings(mol, donors_by_acceptor)
    ligands = _ligand_bindings(mol, donors_by_acceptor)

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
        rings=rings, covalent_ring_count=covalent_ring_count,
        denticity=denticity, ligands=ligands, warnings=warnings,
        limitations=[
            "Topology only. The chelate effect -- why a bidentate ligand "
            "binds far more tightly than two monodentate ones -- is "
            "largely entropic and is not computed anywhere in this "
            "package.",
            "Coordination has to be drawn to be seen. A complex written "
            "as separate ions has no metal-ligand bonds and so no ring.",
            "A chelate ring is the shortest ligand path between two donors "
            "on one acceptor. Where several paths tie, which one is "
            "reported need not be the one a crystal structure would show.",
            f"Loops larger than {MAX_CHELATE_RING_SIZE} atoms through the "
            f"metal are the ligand's own framework and are not reported as "
            f"chelate rings. A genuinely macrocyclic grip would be missed "
            f"by that cut.",
            "Denticity is a count of donor atoms. It is not affinity: "
            "nothing here says whether a ligand holds one metal more "
            "tightly than another, which is what a chelator is chosen on.",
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


def ligand_denticity(molecule: Molecule | str) -> tuple[LigandBinding, ...]:
    """How many donors each ligand binds its acceptor through.

    One entry per ligand per acceptor, so a bridging ligand appears once
    for each metal it binds. This is the count `denticity` cannot give:
    eight donors at a centre are one octadentate ligand or eight separate
    ones, and only the ligand's own connectivity says which.
    """
    return analyze_chelation(molecule).ligands


def is_chelated(molecule: Molecule | str) -> bool:
    """Whether any ligand grips through two or more donors."""
    return analyze_chelation(molecule).is_chelated
