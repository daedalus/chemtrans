"""Oxidation states, and the redox bookkeeping they make possible.

An oxidation state is what an atom's charge would be if every bond were
fully ionic: the shared electrons are handed to whichever atom is more
electronegative, and homonuclear bonds are split evenly. That is the
definition implemented here, rather than the set of shortcut rules
("hydrogen is +1, oxygen is -2") taught alongside it. The rules are easier
to apply by hand but have ragged exceptions; the definition does not, and a
computer has no reason to prefer the shortcuts.

Working from the definition pays off immediately on the cases this engine
already contains. Peroxide oxygen comes out at -1 rather than -2, carbon in
CO at +2, chlorine in perchlorate at +7, and the six carbons of glucose at
-1, 0, 0, 0, 0 and +1 -- individually various, averaging the zero the
summary formula implies.

Two conventions are worth stating because they are choices, not
consequences:

- **Dative bonds contribute nothing to either atom.** This is the standard
  convention in coordination chemistry: a ligand donating a lone pair keeps
  it for bookkeeping purposes. It is what makes the copper in an
  ethylenediamine complex come out at +2 rather than some artefact of how
  the ligand was drawn.
- **Electronegativity is Pauling's**, and a few pairs sit close enough
  together for the ordering to decide an answer that convention decides
  differently. Phosphorus (2.19) and hydrogen (2.20) are the notable case;
  see `PHOSPHINE_NOTE`.
"""
from __future__ import annotations

# The optional import lives in chemistry.py and is re-exported from there:
# every module that repeated the try/except added the same mypy finding to
# the baseline, which is a cost paid per copy for nothing.
from .chemistry import Chem, require_rdkit, to_rdkit
from .models import AtomOxidation, Molecule, RedoxReport

#: Pauling electronegativities. Values are the standard tabulated ones; the
#: table is deliberately explicit rather than computed, so that an element
#: it does not cover fails loudly instead of being guessed at.
PAULING_ELECTRONEGATIVITY: dict[str, float] = {
    "H": 2.20,
    "Li": 0.98, "Be": 1.57, "B": 2.04, "C": 2.55, "N": 3.04, "O": 3.44,
    "F": 3.98,
    "Na": 0.93, "Mg": 1.31, "Al": 1.61, "Si": 1.90, "P": 2.19, "S": 2.58,
    "Cl": 3.16,
    "K": 0.82, "Ca": 1.00, "Sc": 1.36, "Ti": 1.54, "V": 1.63, "Cr": 1.66,
    "Mn": 1.55, "Fe": 1.83, "Co": 1.88, "Ni": 1.91, "Cu": 1.90, "Zn": 1.65,
    "Ga": 1.81, "Ge": 2.01, "As": 2.18, "Se": 2.55, "Br": 2.96,
    "Rb": 0.82, "Sr": 0.95, "Y": 1.22, "Zr": 1.33, "Nb": 1.60, "Mo": 2.16,
    "Tc": 1.90, "Ru": 2.20, "Rh": 2.28, "Pd": 2.20, "Ag": 1.93, "Cd": 1.69,
    "In": 1.78, "Sn": 1.96, "Sb": 2.05, "Te": 2.10, "I": 2.66,
    "Cs": 0.79, "Ba": 0.89, "La": 1.10, "Ce": 1.12, "Pr": 1.13, "Nd": 1.14,
    "Sm": 1.17, "Gd": 1.20, "Dy": 1.22, "Ho": 1.23, "Er": 1.24, "Tm": 1.25,
    "Lu": 1.27,
    # Two-figure estimates: tables disagree on these, though none puts them
    # near a non-metal, so no bond's assignment depends on it. Pm is absent.
    "Eu": 1.20, "Tb": 1.10, "Yb": 1.10,
    "Hf": 1.30, "Ta": 1.50,
    "W": 2.36, "Re": 1.90, "Os": 2.20, "Ir": 2.20, "Pt": 2.28, "Au": 2.54,
    "Hg": 2.00, "Tl": 1.62, "Pb": 2.33, "Bi": 2.02, "Po": 2.00, "At": 2.20,
    "Th": 1.30, "U": 1.38,
}

PHOSPHINE_NOTE = (
    "Phosphorus (2.19) and hydrogen (2.20) differ by 0.01 on the Pauling "
    "scale, so a P-H bond is assigned to hydrogen and phosphine comes out "
    "as P(+3), H(-1). The convention taught by the shortcut rules is "
    "P(-3), H(+1). Borohydride is the same near-tie resolved the other "
    "way, and there the electronegativity ordering gives the conventional "
    "answer -- B(+3), H(-1) -- which the shortcut rules get wrong. The two "
    "cannot both be satisfied by one consistent ordering."
)


class ElectronegativityUnknown(KeyError):
    """Raised for an element the table does not cover.

    Deliberately an error rather than a default: a silently guessed
    electronegativity would produce a confident and wrong oxidation state.
    """


def electronegativity(symbol: str) -> float:
    """One element's Pauling electronegativity.

    Public because `chemtrans.inorganic` classifies bond polarity from the
    same numbers these oxidation states are assigned with: two tables would
    be two tables to disagree.
    """
    try:
        return PAULING_ELECTRONEGATIVITY[symbol]
    except KeyError:
        raise ElectronegativityUnknown(
            f"No Pauling electronegativity for {symbol!r}. Add it to "
            f"chemtrans.oxidation.PAULING_ELECTRONEGATIVITY to support it."
        ) from None


def oxidation_states(molecule: Molecule | str) -> list[AtomOxidation]:
    """Every atom's oxidation state, implicit hydrogens included.

    The states sum to the molecule's formal charge; `sum_matches_charge`
    checks that, and it is the invariant worth leaning on.
    """
    require_rdkit()
    mol = Chem.Mol(to_rdkit(molecule))
    try:
        Chem.Kekulize(mol, clearAromaticFlags=True)
    except Exception:
        pass

    states: list[AtomOxidation] = []
    for atom in mol.GetAtoms():
        symbol = atom.GetSymbol()
        own = electronegativity(symbol)
        state = atom.GetFormalCharge()

        for bond in atom.GetBonds():
            if bond.GetBondType() == Chem.BondType.DATIVE:
                continue            # the donor keeps its lone pair
            other = bond.GetOtherAtom(atom)
            if other.GetSymbol() == symbol:
                continue            # split evenly, so neither atom moves
            order = bond.GetBondTypeAsDouble()
            if order != int(order):
                raise ValueError(
                    f"Bond order {order} in {Chem.MolToSmiles(mol)!r} is not "
                    f"a whole number, which means kekulization failed and an "
                    f"aromatic bond survived. Oxidation states cannot be "
                    f"assigned without resolving it."
                )
            theirs = electronegativity(other.GetSymbol())
            if own > theirs:
                state -= int(order)
            elif own < theirs:
                state += int(order)

        hydrogens = atom.GetTotalNumHs()
        if hydrogens:
            hydrogen_en = PAULING_ELECTRONEGATIVITY["H"]
            if own > hydrogen_en:
                state -= hydrogens
                hydrogen_state = 1
            elif own < hydrogen_en:
                state += hydrogens
                hydrogen_state = -1
            else:
                hydrogen_state = 0
            states.extend(
                AtomOxidation(symbol="H", state=hydrogen_state,
                              index=None, attached_to=atom.GetIdx())
                for _ in range(hydrogens)
            )

        states.append(AtomOxidation(symbol=symbol, state=state,
                                    index=atom.GetIdx()))
    return states


def sum_matches_charge(molecule: Molecule | str) -> bool:
    """Whether the oxidation states sum to the formal charge, as they must.

    This is the one self-check the definition affords, and it holds for
    every molecule the engine can parse.
    """
    require_rdkit()
    total = sum(a.state for a in oxidation_states(molecule))
    return total == Chem.GetFormalCharge(to_rdkit(molecule))


def state_summary(molecules: list[Molecule | str]) -> dict[str, list[int]]:
    """Oxidation states across a set of molecules, grouped by element."""
    grouped: dict[str, list[int]] = {}
    for item in molecules:
        for atom in oxidation_states(item):
            grouped.setdefault(atom.symbol, []).append(atom.state)
    return {element: sorted(states) for element, states in grouped.items()}


def _states_by_molecule(
        molecules: list[Molecule | str]) -> dict[str, list[tuple[int, int]]]:
    """Oxidation states grouped by element, each tagged with which
    molecule of the set it came from.

    Needed to tell a real disproportionation from an element that merely
    moved both ways inside one molecule.
    """
    grouped: dict[str, list[tuple[int, int]]] = {}
    for index, item in enumerate(molecules):
        for atom in oxidation_states(item):
            grouped.setdefault(atom.symbol, []).append((atom.state, index))
    for states in grouped.values():
        states.sort()
    return grouped


def _pair_states(before: list[int], after: list[int]) -> list[tuple[int, int]]:
    """Pair an element's states across a reaction, assuming least movement.

    Without atom mapping there is no way to know which product atom was
    which reactant atom. Sorting both sides and pairing in order is the
    assignment that moves the fewest electrons, which is the conservative
    reading of an ambiguous situation.
    """
    return list(zip(sorted(before), sorted(after)))


def analyze_redox(reactants: list[Molecule | str],
                  products: list[Molecule | str]) -> RedoxReport:
    """Identify the redox centres of a reaction.

    What this adds is *identification*: which element was oxidized, which
    reduced, whether an element did both, and how many electrons moved.

    An element whose atoms move in both directions within a single product
    molecule is reported as internally compensated instead. Adding water
    across a double bond formally oxidizes one carbon and reduces the
    other with no oxidant or reductant present, which is an artefact of
    the bookkeeping rather than a redox reaction.

    What it does not add is a conservation check. Oxidation states sum to
    total charge, so if charge and atom counts are conserved the electron
    bookkeeping balances automatically -- it is implied by the checks
    `validate_molecules` already performs, not an independent safeguard.
    Treating it as one would be double-counting.
    """
    before = state_summary(reactants)
    after = state_summary(products)
    after_by_molecule = _states_by_molecule(products)

    oxidized: list[str] = []
    reduced: list[str] = []
    disproportionated: list[str] = []
    internally_compensated: list[str] = []
    changes: dict[str, dict] = {}
    warnings: list[str] = []
    gained = 0

    for element in sorted(set(before) | set(after)):
        start = before.get(element, [])
        end = after.get(element, [])
        if start == end:
            continue
        if len(start) != len(end):
            warnings.append(
                f"{element} is not conserved: {len(start)} atoms in the "
                f"reactants and {len(end)} in the products. Oxidation "
                f"states cannot be paired across an unbalanced equation, "
                f"so {element} is reported but not interpreted."
            )
            changes[element] = {"reactants": start, "products": end,
                                "paired": None}
            continue

        pairs = _pair_states(start, end)
        # Pair each product state with the molecule it ended up in, in the
        # same sorted order the pairing used.
        hosts = [molecule for _state, molecule in after_by_molecule[element]]
        ups = [(a, b) for a, b in pairs if b > a]
        downs = [(a, b) for a, b in pairs if b < a]
        up_molecules = {hosts[i] for i, (a, b) in enumerate(pairs) if b > a}
        down_molecules = {hosts[i] for i, (a, b) in enumerate(pairs) if b < a}
        changes[element] = {
            "reactants": start, "products": end,
            "paired": [list(p) for p in pairs],
        }

        # Both directions inside one molecule is not a redox process. An
        # alkene taking on water formally oxidizes one carbon and reduces
        # the other, and no electron leaves the molecule: there is no
        # oxidant and no reductant. A real disproportionation separates
        # the two, which is what distinguishes nitrogen dioxide giving
        # nitrate and nitric oxide from ethene giving ethanol.
        if ups and downs and not up_molecules.isdisjoint(down_molecules):
            internally_compensated.append(element)
            changes[element]["internally_compensated"] = True
            continue

        if ups:
            oxidized.append(element)
            gained += sum(b - a for a, b in ups)
        if downs:
            reduced.append(element)
        if ups and downs:
            disproportionated.append(element)

    limitations = [
        "Electron balance is implied by charge and atom conservation, so "
        "it is not an independent check on a reaction's validity.",
        "An element moving both ways inside one product molecule is "
        "reported as internally compensated rather than as a redox "
        "change, since no electron leaves the molecule.",
        "States are paired across the reaction by sorted order, not by "
        "atom mapping, which assumes the least electron movement "
        "consistent with the two sets.",
        "An oxidation state is a bookkeeping device, not a measurable "
        "charge; it says nothing about where the electron density is.",
    ]
    if any(e == "P" for e in changes) or "P" in before or "P" in after:
        limitations.append(PHOSPHINE_NOTE)

    return RedoxReport(
        is_redox=bool(oxidized or reduced),
        oxidized=oxidized, reduced=reduced,
        disproportionated=disproportionated,
        internally_compensated=internally_compensated,
        electrons=gained if (oxidized or reduced) else None,
        changes=changes, warnings=warnings, limitations=limitations,
    )
