from __future__ import annotations

from collections import Counter
from .models import Molecule, ValidationReport

try:
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors
    from rdkit.Chem import rdChemReactions
except ImportError:  # optional dependency
    Chem = None
    rdMolDescriptors = None
    rdChemReactions = None


class ChemistryUnavailable(RuntimeError):
    pass


def require_rdkit() -> None:
    if Chem is None:
        raise ChemistryUnavailable(
            "RDKit is required for molecular parsing/reaction execution. "
            'Install with: pip install -e ".[chemistry]"'
        )


def parse_molecule(smiles: str) -> Molecule:
    require_rdkit()
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("SMILES must be a non-empty string")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid or unsupported SMILES: {smiles!r}")
    Chem.SanitizeMol(mol)
    canonical = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    return Molecule(
        input_smiles=smiles,
        canonical_smiles=canonical,
        formula=rdMolDescriptors.CalcMolFormula(mol),
        formal_charge=sum(a.GetFormalCharge() for a in mol.GetAtoms()),
        atom_count=mol.GetNumAtoms(),
    )


def to_rdkit(molecule: Molecule | str):
    require_rdkit()
    smiles = molecule.canonical_smiles if isinstance(molecule, Molecule) else molecule
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Cannot parse molecule: {smiles!r}")
    return mol


def validate_molecules(molecules: list[Molecule]) -> ValidationReport:
    errors: list[str] = []
    warnings: list[str] = []
    sanitized = True
    for item in molecules:
        try:
            mol = to_rdkit(item)
            Chem.SanitizeMol(mol)
        except Exception as exc:
            sanitized = False
            errors.append(f"{item.input_smiles}: {exc}")
    if any("*" in m.canonical_smiles for m in molecules):
        warnings.append("Wildcard atoms are present; chemical identity is underspecified.")
    return ValidationReport(
        valid=sanitized,
        checks={"rdkit_parse_and_sanitize": sanitized},
        warnings=warnings,
        errors=errors,
    )


def atom_inventory(molecules: list[Molecule]) -> Counter:
    """Count elements across molecules; hydrogens implicit in SMILES are not expanded."""
    require_rdkit()
    total = Counter()
    for item in molecules:
        mol = to_rdkit(item)
        total.update(a.GetSymbol() for a in mol.GetAtoms())
    return total


def execute_reaction(reaction_smarts: str, reactants: list[Molecule],
                     max_products: int = 100) -> list[list[Molecule]]:
    require_rdkit()
    rxn = rdChemReactions.ReactionFromSmarts(reaction_smarts)
    if rxn is None:
        raise ValueError(f"Invalid reaction SMARTS: {reaction_smarts}")
    rxn.Initialize()
    reactant_mols = tuple(to_rdkit(m) for m in reactants)
    expected = rxn.GetNumReactantTemplates()
    if len(reactant_mols) != expected:
        return []
    raw_sets = rxn.RunReactants(reactant_mols, maxProducts=max_products)
    output: list[list[Molecule]] = []
    seen: set[tuple[str, ...]] = set()
    for product_set in raw_sets:
        products: list[Molecule] = []
        try:
            for product in product_set:
                Chem.SanitizeMol(product)
                smi = Chem.MolToSmiles(product, canonical=True, isomericSmiles=True)
                products.append(parse_molecule(smi))
        except Exception:
            continue
        key = tuple(sorted(p.canonical_smiles for p in products))
        if products and key not in seen:
            seen.add(key)
            output.append(products)
    return output
