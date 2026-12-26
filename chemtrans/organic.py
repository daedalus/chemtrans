"""Which functional groups a molecule carries, and how unsaturated it is.

The engine answers questions about reactions. This module answers the
question that comes before one: what is this molecule, in the terms an
organic chemist would use? A caller assembling a shelf for `explore`, or
reading a route's intermediates, otherwise has to pattern-match SMILES by
eye.

Groups are found by substructure match against the curated patterns in
`GROUP_PATTERNS`, and three things follow from that:

- **Groups overlap, and are all reported.** An ester contains a carbonyl and
  a C-O single bond; ethyl acetate therefore comes back as ester *and*
  carbonyl, not as ester alone. Nothing here ranks them or picks a
  "principal" group, because which group is principal depends on the
  question being asked.
- **A match is a graph pattern, not a prediction.** Finding an ester says the
  atoms are connected like an ester. It says nothing about whether that
  ester hydrolyses, or how fast, or under what conditions -- the same
  caution that applies to a template application.
- **What is absent was not asked about.** `GROUP_PATTERNS` is a curated list
  of common groups, not a taxonomy of organic chemistry. A group that is not
  there is a group nobody has added.

`degree_of_unsaturation` is counted from the atoms rather than matched, and
is the one number here that is derived rather than looked up.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

# The optional import lives in chemistry.py and is re-exported from there:
# every module that repeated the try/except added the same mypy finding to
# the baseline, which is a cost paid per copy for nothing.
from .chemistry import Chem, require_rdkit, to_rdkit
from .models import Molecule

#: Valences used to count rings and pi bonds. Hydrogen and the halogens end a
#: chain, nitrogen extends it, and everything else -- oxygen and sulfur above
#: all -- is divalent and contributes nothing either way, which is why
#: `degree_of_unsaturation` ignores them.
_MONOVALENT = frozenset({"H", "F", "Cl", "Br", "I"})
_TRIVALENT = frozenset({"N"})
#: The elements `degree_of_unsaturation` will count. Oxygen is divalent and
#: contributes nothing; carbon and nitrogen extend the chain; hydrogen and
#: the halogens end it. Anything else makes the count decline.
_COUNTED = _MONOVALENT | _TRIVALENT | frozenset({"C", "O"})


@dataclass(frozen=True)
class FunctionalGroup:
    """One curated pattern, and what matching it does not establish."""
    name: str
    smarts: str
    note: str = ""


#: The groups this module recognises, in a stable order. Patterns are
#: deliberately plain: an acid is a carboxyl, not a carboxyl in any
#: particular electronic environment.
GROUP_PATTERNS: tuple[FunctionalGroup, ...] = (
    FunctionalGroup("carboxylic_acid", "[CX3](=O)[OX2H1]"),
    FunctionalGroup("ester", "[CX3](=O)[OX2H0][#6]"),
    FunctionalGroup("amide", "[CX3](=O)[NX3]"),
    FunctionalGroup("acid_halide", "[CX3](=O)[F,Cl,Br,I]"),
    FunctionalGroup("anhydride", "[CX3](=O)[OX2H0][CX3](=O)"),
    FunctionalGroup("aldehyde", "[CX3H1](=O)[#6,#1]",
                    "Formaldehyde and formic acid both have a CHO; the "
                    "pattern requires a carbon or hydrogen neighbour, so "
                    "formic acid is excluded and formaldehyde is not."),
    FunctionalGroup("ketone", "[#6][CX3](=O)[#6]"),
    FunctionalGroup("carbonyl", "[CX3]=[OX1]",
                    "Matched by every group above it. Reported because a "
                    "caller asking 'is there a C=O here' should not have to "
                    "enumerate the specific cases."),
    FunctionalGroup("alcohol", "[CX4][OX2H1]",
                    "sp3 carbon only, so a carboxylic acid's OH and a "
                    "phenol's do not match. An enol does not either."),
    FunctionalGroup("phenol", "[c][OX2H1]"),
    FunctionalGroup("ether", "[#6][OX2H0][#6]",
                    "An ester's C-O-C matches this too."),
    FunctionalGroup("peroxide", "[OX2][OX2]"),
    FunctionalGroup("primary_amine", "[NX3;H2;!$(NC=O)][#6]"),
    FunctionalGroup("secondary_amine", "[NX3;H1;!$(NC=O)]([#6])[#6]",
                    "Amide nitrogens are excluded: an N-H next to a carbonyl "
                    "is an amide, and reporting it as an amine as well would "
                    "be an overlap that misleads rather than informs."),
    FunctionalGroup("nitrile", "[NX1]#[CX2]"),
    FunctionalGroup("nitro", "[$([NX3](=O)=O),$([NX3+](=O)[O-])]"),
    FunctionalGroup("imine", "[CX3]=[NX2]"),
    FunctionalGroup("alkene", "[CX3]=[CX3]"),
    FunctionalGroup("alkyne", "[CX2]#[CX2]"),
    FunctionalGroup("aromatic_ring", "c1ccccc1",
                    "Benzene rings only. A five-membered heteroaromatic is "
                    "aromatic and does not match this."),
    FunctionalGroup("alkyl_halide", "[CX4][F,Cl,Br,I]"),
    FunctionalGroup("aryl_halide", "[c][F,Cl,Br,I]"),
    FunctionalGroup("thiol", "[#6][SX2H1]"),
    FunctionalGroup("sulfonic_acid", "[SX4](=O)(=O)[OX2H1]"),
    FunctionalGroup("phosphate", "[PX4](=O)([OX2,OX1-])[OX2,OX1-]"),
    FunctionalGroup("epoxide", "[OX2r3]1[#6r3][#6r3]1"),
    FunctionalGroup("organometallic", "[#6][Li,Na,K,Mg,Zn,Cu,Al,Sn,Hg,Pd,Pt]",
                    "Carbon bonded to a metal, written as a covalent bond. A "
                    "complex drawn as separate ions does not match."),
)


@dataclass(frozen=True)
class GroupMatch:
    """One group found, and where."""
    name: str
    atom_indices: tuple[int, ...]
    smarts: str

    def to_dict(self) -> dict:
        return {"name": self.name, "atom_indices": list(self.atom_indices),
                "smarts": self.smarts}


@dataclass
class OrganicProfile:
    """What a molecule is, in functional-group terms."""
    matches: tuple[GroupMatch, ...]
    carbon_count: int
    degree_of_unsaturation: int | None
    warnings: list[str]
    limitations: list[str]

    @property
    def names(self) -> tuple[str, ...]:
        """Each group found once, in `GROUP_PATTERNS` order."""
        seen: list[str] = []
        for match in self.matches:
            if match.name not in seen:
                seen.append(match.name)
        return tuple(seen)

    def count(self, name: str) -> int:
        """How many times one group was matched.

        Matches, not groups: a symmetric pattern can match the same atoms in
        both directions, and a diester reports two esters because there are
        two of them.
        """
        return sum(1 for m in self.matches if m.name == name)

    def to_dict(self) -> dict:
        return {"matches": [m.to_dict() for m in self.matches],
                "names": list(self.names),
                "carbon_count": self.carbon_count,
                "degree_of_unsaturation": self.degree_of_unsaturation,
                "warnings": self.warnings, "limitations": self.limitations}


@lru_cache(maxsize=256)
def _pattern(smarts: str):
    """One compiled query, shared. Compiled here rather than in the loop over
    a molecule's groups, which would recompile the whole list per call."""
    require_rdkit()
    query = Chem.MolFromSmarts(smarts)
    if query is None:
        raise ValueError(f"Invalid group SMARTS: {smarts}")
    return query


def functional_groups(molecule: Molecule | str) -> tuple[GroupMatch, ...]:
    """Every curated group the molecule matches, overlaps included."""
    require_rdkit()
    mol = to_rdkit(molecule)
    found: list[GroupMatch] = []
    for group in GROUP_PATTERNS:
        for match in mol.GetSubstructMatches(_pattern(group.smarts),
                                             uniquify=True):
            found.append(GroupMatch(name=group.name, atom_indices=match,
                                    smarts=group.smarts))
    return tuple(found)


def group_names(molecule: Molecule | str) -> tuple[str, ...]:
    """The names alone, deduplicated, in `GROUP_PATTERNS` order."""
    return analyze_groups(molecule).names


def has_group(molecule: Molecule | str, name: str) -> bool:
    """Whether one named group is present.

    Raises if the name is not one this module knows, rather than answering
    False: a typo and an absence are different answers.
    """
    known = {g.name for g in GROUP_PATTERNS}
    if name not in known:
        raise KeyError(f"No group pattern named {name!r}. "
                       f"Known: {', '.join(sorted(known))}")
    return any(m.name == name for m in functional_groups(molecule))


def degree_of_unsaturation(molecule: Molecule | str) -> int | None:
    """Rings plus pi bonds, counted from the atoms.

    C - H/2 - X/2 + N/2 + 1, with hydrogen counted however it is written.
    Benzene gives 4: three double bonds and a ring, which the formula cannot
    tell apart -- that is the point of it, and also its limit.

    Returns None rather than a wrong number when the molecule carries an
    element whose valence the count cannot assume: sulfur and phosphorus in
    their expanded valences, every metal, and anything charged. A molecule
    of carbon, hydrogen, nitrogen, oxygen and halogen is the case it is
    right for.
    """
    require_rdkit()
    mol = to_rdkit(molecule)
    if any(atom.GetFormalCharge() for atom in mol.GetAtoms()):
        return None

    counts: dict[str, int] = {}
    for atom in mol.GetAtoms():
        symbol = atom.GetSymbol()
        # Sulfur is divalent in a thiol and six-coordinate in a sulfonic
        # acid, and phosphorus is the same story; the formula cannot tell
        # which without looking at the bonds, so anything outside the
        # counted set declines rather than guessing.
        if symbol not in _COUNTED:
            return None
        counts[symbol] = counts.get(symbol, 0) + 1
        hydrogens = atom.GetTotalNumHs()
        if hydrogens:
            counts["H"] = counts.get("H", 0) + hydrogens

    monovalent = sum(n for s, n in counts.items() if s in _MONOVALENT)
    trivalent = sum(n for s, n in counts.items() if s in _TRIVALENT)
    doubled = 2 * counts.get("C", 0) + 2 + trivalent - monovalent
    return doubled // 2


def analyze_groups(molecule: Molecule | str) -> OrganicProfile:
    """Groups, carbon count and unsaturation in one report.

    `carbon_count` is just the carbons. It is not a verdict on whether the
    molecule is organic: carbon dioxide and the carbonates have carbon and
    are conventionally inorganic, and this module does not adjudicate that.
    """
    require_rdkit()
    mol = to_rdkit(molecule)
    matches = functional_groups(molecule)
    carbon_count = sum(1 for a in mol.GetAtoms() if a.GetSymbol() == "C")
    unsaturation = degree_of_unsaturation(molecule)

    warnings: list[str] = []
    if carbon_count == 0:
        warnings.append(
            "No carbon: the patterns here are organic ones and will mostly "
            "find nothing. See chemtrans.inorganic for bonding and geometry."
        )
    if unsaturation is None:
        warnings.append(
            "Degree of unsaturation not counted: the molecule is charged or "
            "carries an element whose valence the formula cannot assume."
        )
    overlapping = [n for n in ("ester", "amide", "carboxylic_acid",
                               "acid_halide", "anhydride")
                   if any(m.name == n for m in matches)]
    if overlapping and any(m.name == "carbonyl" for m in matches):
        warnings.append(
            f"Groups overlap, as they are meant to: {', '.join(overlapping)} "
            f"also match the general carbonyl pattern. Nothing here picks a "
            f"principal group."
        )

    return OrganicProfile(
        matches=matches, carbon_count=carbon_count,
        degree_of_unsaturation=unsaturation,
        warnings=warnings,
        limitations=[
            "A group match is a graph pattern. It does not establish that "
            "the group reacts as that group does, or under what conditions.",
            "GROUP_PATTERNS is a curated list of common groups, not a "
            "taxonomy: a group that is absent is one nobody has added.",
            "Tautomers and resonance forms match as drawn. An enol does not "
            "report a ketone; chemtrans.resonance canonicalizes resonance "
            "systems, tautomers are not handled anywhere.",
        ],
    )
