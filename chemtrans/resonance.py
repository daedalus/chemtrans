"""Treating resonance forms of one species as one molecule.

A molecule drawn two ways is still one molecule, but two SMILES strings
are two dictionary keys, so an enolate written `CC(=O)[CH2-]` and the same
anion written `CC([O-])=C` count as separate species everywhere the engine
keeps a set or a visited list.

The problem is narrower than it first looks, and worth stating precisely
because the obvious examples are not the real ones. Canonical SMILES
already collapses resonance that is related by symmetry: carboxylate,
nitro, nitrate and the allyl cation each give one string however they are
written, because the alternatives are the same graph with the atoms
relabelled. What survives is *asymmetric* resonance, where the forms are
genuinely different graphs:

    enolate       [CH2-]C(C)=O    and   C=C(C)[O-]
    amide         CC(N)=O         and   CC(=[NH2+])[O-]
    thiocyanate   N#C[S-]         and   [N-]=C=S

`canonical_resonance` maps every form of one species to the same string by
enumerating the forms and taking the lexicographic minimum. That choice is
arbitrary but *deterministic*, which is the only property a canonical form
needs. It emphatically does not identify the major contributor: the
minimum of a sorted list is not a statement about which structure carries
the most weight, and nothing here ranks them.

**Resonance is not tautomerism.** Acetone and prop-1-en-2-ol differ by
where a hydrogen sits, which makes them different compounds that
interconvert, not two drawings of one. Nothing here merges them, and a
test holds that line.
"""
from __future__ import annotations

from dataclasses import dataclass

# The optional import lives in chemistry.py and is re-exported from there:
# every module that repeated the try/except added the same mypy finding to
# the baseline, which is a cost paid per copy for nothing.
from .chemistry import Chem, parse_molecule, require_rdkit, to_rdkit
from .models import Molecule

#: Ceiling on enumerated structures. A large conjugated system can have a
#: great many resonance forms, and an enumeration that stopped early
#: without saying so would make the "canonical" answer depend on which
#: forms happened to be generated first.
DEFAULT_MAX_STRUCTURES = 1000


@dataclass(frozen=True)
class ResonanceResult:
    """The resonance forms of one species, and whether they are all of them."""
    canonical: str
    forms: tuple[str, ...]
    truncated: bool
    note: str = ""

    def to_dict(self) -> dict:
        return {"canonical": self.canonical, "forms": list(self.forms),
                "truncated": self.truncated, "note": self.note}


def _enumerate(molecule: Molecule | str,
               max_structures: int) -> tuple[set[str], bool]:
    """Every resonance form RDKit will produce, plus a truncation flag.

    The molecule's own form is deliberately *not* added to the result,
    only used as a fallback when the enumeration yields nothing. The
    supplier normalizes some inputs rather than echoing them -- given the
    charge-separated amide it returns the neutral form alone -- and
    folding the input back in would reintroduce exactly the difference
    this module exists to remove.

    The fallback matters because RDKit's supplier returns nothing at all
    for some inputs, and answering "no forms" for a molecule that plainly
    exists would be worse than useless.
    """
    require_rdkit()
    mol = to_rdkit(molecule)
    own = Chem.MolToSmiles(mol)
    found: set[str] = set()
    try:
        supplier = Chem.ResonanceMolSupplier(mol, 0, max_structures)
        produced = 0
        for structure in supplier:
            if structure is None:
                continue
            produced += 1
            try:
                found.add(Chem.MolToSmiles(structure))
            except Exception:
                continue
    except Exception:
        # An enumeration that fails leaves the molecule as its own form,
        # which is the honest answer rather than an error the caller
        # cannot act on.
        return {own}, False
    return (found or {own}), produced >= max_structures


def resonance_forms(molecule: Molecule | str,
                    max_structures: int = DEFAULT_MAX_STRUCTURES
                    ) -> ResonanceResult:
    """The resonance forms of a species, with a deterministic representative.

    `truncated` says the enumeration hit its ceiling. The representative
    then falls back to the molecule's own canonical SMILES, because a
    minimum taken over an arbitrary subset of the forms would depend on
    generation order and so would not be canonical at all.
    """
    if max_structures < 1:
        raise ValueError("max_structures must be at least 1.")
    forms, truncated = _enumerate(molecule, max_structures)
    own = parse_molecule(
        molecule if isinstance(molecule, str) else molecule.canonical_smiles
    ).canonical_smiles

    if truncated:
        return ResonanceResult(
            canonical=own, forms=tuple(sorted(forms)), truncated=True,
            note=(f"Enumeration stopped at {max_structures} structures, so "
                  f"the forms below are a subset and the minimum over them "
                  f"would depend on generation order. Falling back to the "
                  f"molecule's own canonical SMILES, which is stable but "
                  f"does not unify resonance forms."),
        )
    return ResonanceResult(canonical=min(forms), forms=tuple(sorted(forms)),
                           truncated=False)


def canonical_resonance(molecule: Molecule | str,
                        max_structures: int = DEFAULT_MAX_STRUCTURES) -> str:
    """One string for every resonance form of a species.

    The representative is the lexicographic minimum of the enumerated
    forms: deterministic, and carrying no claim about which form
    contributes most.
    """
    return resonance_forms(molecule, max_structures).canonical


def same_resonance_system(first: Molecule | str, second: Molecule | str,
                          max_structures: int = DEFAULT_MAX_STRUCTURES
                          ) -> bool:
    """Whether two SMILES describe one species drawn two ways.

    False for anything that differs in composition or charge, and false
    for tautomers, which are different compounds.
    """
    return (canonical_resonance(first, max_structures)
            == canonical_resonance(second, max_structures))


def unify(molecules: list[Molecule | str],
          max_structures: int = DEFAULT_MAX_STRUCTURES) -> list[str]:
    """Collapse a list to one entry per species, order preserved."""
    seen: dict[str, str] = {}
    for item in molecules:
        key = canonical_resonance(item, max_structures)
        seen.setdefault(key, key)
    return list(seen)
