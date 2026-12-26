from __future__ import annotations

from collections import Counter
from functools import lru_cache

from .models import Molecule, TemplateFailure, ValidationReport

try:
    from rdkit import Chem
    from rdkit.Chem import rdChemReactions, rdMolDescriptors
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


def validate_molecules(molecules: list[Molecule],
                       expected_charge: int | None = None,
                       expected_atoms: Counter | None = None) -> ValidationReport:
    """Check a set of molecules, and optionally that it conserves charge.

    `expected_charge` is the total formal charge the set ought to carry --
    for a template application, the total formal charge of the reactants.
    Pass it and a mismatch is recorded as an error and makes the report
    invalid: a template that turns neutral reactants into an ion has dropped
    a counter-ion, a leaving group or a redox partner.

    Without `expected_charge` nothing is checked but parsing and
    sanitization, because a product set on its own carries no information
    about what its charge should have been.

    `expected_atoms` is the element count the set ought to carry -- for a
    template application, `atom_inventory` of the reactants. Pass it and the
    two are compared, which is the only way to notice that a template has
    conjured atoms out of nothing or quietly dropped them.

    The two directions are not treated alike, because they are not alike:

    - **Atoms appearing** is recorded as an error and makes the report
      invalid. Nothing justifies it. The usual cause is RDKit satisfying an
      open valence with implicit hydrogen, which turns NO into HNO without
      a word (see `tests/test_birkeland_eyde.py`).
    - **Atoms going missing** is recorded as a warning only. A template that
      omits a spectator or a leaving group -- an unmapped halide, say -- is
      a deliberate and common piece of curation, not a mistake, so it would
      be wrong to call the result invalid.

    `checks["atoms_conserved"]` reports the strict question either way;
    `checks["no_atoms_created"]` is the one that governs validity.

    Conserving charge and mass is necessary, not sufficient. A template can
    balance both across the arrow and still produce chemically wrong
    species; see `tests/test_gold_chloride.py` for a worked example that
    passes every check here.
    """
    errors: list[str] = []
    warnings: list[str] = []
    sanitized = True
    net_charge: int | None = 0
    for item in molecules:
        try:
            mol = to_rdkit(item)
            Chem.SanitizeMol(mol)
        except Exception as exc:
            sanitized = False
            # The total is now unknowable; stop accumulating it.
            net_charge = None
            errors.append(f"{item.input_smiles}: {exc}")
            continue
        if net_charge is not None:
            net_charge += sum(a.GetFormalCharge() for a in mol.GetAtoms())
    if any("*" in m.canonical_smiles for m in molecules):
        warnings.append("Wildcard atoms are present; chemical identity is underspecified.")

    checks = {"rdkit_parse_and_sanitize": sanitized}
    charge_conserved = True
    if expected_charge is not None and net_charge is not None:
        charge_conserved = net_charge == expected_charge
        checks["charge_conserved"] = charge_conserved
        if not charge_conserved:
            errors.append(
                f"Net formal charge {net_charge:+d} does not match the expected "
                f"{expected_charge:+d}; the transformation changes total charge "
                f"by {net_charge - expected_charge:+d}, so a counter-ion, "
                f"leaving group or redox partner is unaccounted for."
            )
    atom_delta: dict[str, int] | None = None
    atoms_created: dict[str, int] = {}
    if expected_atoms is not None and sanitized:
        delta = Counter(atom_inventory(molecules))
        delta.subtract(expected_atoms)
        atom_delta = {el: n for el, n in sorted(delta.items()) if n}
        atoms_created = {el: n for el, n in atom_delta.items() if n > 0}
        atoms_lost = {el: -n for el, n in atom_delta.items() if n < 0}
        checks["atoms_conserved"] = not atom_delta
        checks["no_atoms_created"] = not atoms_created
        if atoms_created:
            appeared = ", ".join(f"{n} {el}" for el, n in atoms_created.items())
            errors.append(
                f"Atoms appeared that no reactant supplied: {appeared}. A "
                f"template cannot create matter; the usual cause is an open "
                f"valence being filled with implicit hydrogen."
            )
        if atoms_lost:
            missing = ", ".join(f"{n} {el}" for el, n in atoms_lost.items())
            warnings.append(
                f"Atoms are unaccounted for in the products: {missing}. This "
                f"is a warning, not an error: a template may legitimately "
                f"omit a spectator or leaving group."
            )

    return ValidationReport(
        valid=sanitized and charge_conserved and not atoms_created,
        checks=checks,
        warnings=warnings,
        errors=errors,
        net_charge=net_charge,
        atom_delta=atom_delta,
    )


def atom_inventory(molecules: list[Molecule]) -> Counter:
    """Count elements across molecules, hydrogen included.

    Hydrogen is counted whether a SMILES leaves it implicit (``Cl`` for HCl) or
    writes it as an atom (``[H+]``), so inventories are comparable across the
    two sides of an equation however each side happens to spell its hydrogens.
    The counts agree with RDKit's own molecular formula.

    Note for callers: a balanced inventory means the atoms on each side match.
    It says nothing about charge balance, oxidation state or whether the
    transformation is chemically real.
    """
    require_rdkit()
    total = Counter()
    for item in molecules:
        mol = to_rdkit(item)
        for atom in mol.GetAtoms():
            total[atom.GetSymbol()] += 1
            # Hydrogens carried as a count on a heavy atom. Hydrogens that are
            # graph nodes in their own right are already counted by the line
            # above, which is why includeNeighbors stays at its default of
            # False here -- passing True would count those twice.
            hydrogens = atom.GetTotalNumHs()
            if hydrogens:
                total["H"] += hydrogens
    return total


@lru_cache(maxsize=1024)
def _compiled_reaction(reaction_smarts: str):
    """The initialized reaction, and which reactant templates need a
    stereochemistry check.

    A search applies the same few templates to many reactant sets, so each
    SMARTS is compiled once. The reaction is shared between callers, who must
    not modify it. Invalid SMARTS raises, and is not cached.
    """
    require_rdkit()
    rxn = rdChemReactions.ReactionFromSmarts(reaction_smarts)
    if rxn is None:
        raise ValueError(f"Invalid reaction SMARTS: {reaction_smarts}")
    rxn.Initialize()
    stereo_indices = tuple(
        index for index in range(rxn.GetNumReactantTemplates())
        if _specifies_stereochemistry(rxn.GetReactantTemplate(index))
    )
    return rxn, stereo_indices


def reaction_arity(reaction_smarts: str) -> int:
    """How many reactant molecules a reaction SMARTS consumes.

    `execute_reaction` returns nothing unless it is handed exactly this many
    molecules, so callers that assemble reactant sets need to know it up
    front rather than discovering it as an empty result.
    """
    require_rdkit()
    rxn = rdChemReactions.ReactionFromSmarts(reaction_smarts)
    if rxn is None:
        raise ValueError(f"Invalid reaction SMARTS: {reaction_smarts}")
    return rxn.GetNumReactantTemplates()


def matching_reactant_positions(reaction_smarts: str,
                                molecules: list[Molecule]
                                ) -> tuple[tuple[int, ...], ...]:
    """For each reactant position of the SMARTS, which molecules can fill it.

    Indices into `molecules`, one tuple per reactant template, in the order
    the SMARTS declares them. A caller assembling reactant sets for a
    template of arity n needs this to avoid enumerating every n-tuple of a
    pool: `discovery.explore` would otherwise never reach a template that
    consumes ten molecules.

    An empty tuple anywhere means the template cannot fire on this pool at
    all, whatever the rest matches. Matching a position is necessary for the
    reaction to fire there and not sufficient: these are the sets worth
    trying, not the sets that will produce anything. Stereochemistry is
    deliberately ignored here, so the answer stays a superset of what
    `execute_reaction` will accept.
    """
    rxn, _ = _compiled_reaction(reaction_smarts)
    mols = [to_rdkit(m) for m in molecules]
    return tuple(
        tuple(index for index, mol in enumerate(mols)
              if mol.HasSubstructMatch(rxn.GetReactantTemplate(position)))
        for position in range(rxn.GetNumReactantTemplates())
    )


def _raw_smiles(mol) -> str:
    """The product as RDKit built it, before sanitization, so that a broken
    template can be read off the diagnosis directly."""
    try:
        return Chem.MolToSmiles(mol, canonical=False)
    except Exception:
        return "<unrepresentable>"


def _specifies_stereochemistry(pattern) -> bool:
    """Whether a reactant template asks for any stereochemistry at all.

    Checked so that the filter in `execute_reaction` costs nothing for the
    overwhelming majority of templates, which say nothing about stereo and
    must keep matching every stereoisomer.
    """
    for bond in pattern.GetBonds():
        if bond.GetStereo() != Chem.BondStereo.STEREONONE:
            return True
        if bond.GetBondDir() != Chem.BondDir.NONE:
            return True
    for atom in pattern.GetAtoms():
        if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            return True
    return False


def execute_reaction(reaction_smarts: str, reactants: list[Molecule],
                     max_products: int = 100,
                     failures: list[TemplateFailure] | None = None
                     ) -> list[list[Molecule]]:
    """Apply a reaction SMARTS to an ordered list of reactants.

    `RunReactants` does not match on stereochemistry: a template written for
    the E isomer fires on the Z isomer just the same, which makes substrate
    specificity -- the whole of what an enzyme does -- inexpressible. Where a
    reactant template does specify stereochemistry, each reactant is
    therefore checked against it with `useChirality=True` before the
    reaction is run, and a reactant that cannot match that way is refused.

    Pass a list as `failures` to be told about product sets that were
    built and then discarded because they would not sanitize. Without it
    those are dropped silently, and an empty result is indistinguishable
    from the template not matching at all -- which is how a curator loses an
    afternoon to a template that was firing the whole time.

    Two honest limits on that filter. It is per reactant rather than per
    match, so a template with several possible matches, one of them
    stereochemically valid, admits the whole application. And tetrahedral
    chirality only discriminates when the query fixes enough neighbours for
    a parity to be determined; double-bond geometry is reliable, atom
    chirality written loosely is not. Templates that say nothing about
    stereochemistry are untouched and still match every stereoisomer.
    """
    rxn, stereo_indices = _compiled_reaction(reaction_smarts)
    # Checked before the reactants are parsed: a search hands every template
    # every combination, and most are the wrong size.
    if len(reactants) != rxn.GetNumReactantTemplates():
        return []
    reactant_mols = tuple(to_rdkit(m) for m in reactants)
    for index in stereo_indices:
        pattern = rxn.GetReactantTemplate(index)
        if not reactant_mols[index].HasSubstructMatch(pattern,
                                                      useChirality=True):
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
        except Exception as exc:
            if failures is not None:
                failures.append(TemplateFailure(
                    template_name="",
                    stage="product_sanitization",
                    detail=f"{type(exc).__name__}: {exc}",
                    raw_smiles=[_raw_smiles(p) for p in product_set],
                ))
            continue
        key = tuple(sorted(p.canonical_smiles for p in products))
        if products and key not in seen:
            seen.add(key)
            output.append(products)
    return output
