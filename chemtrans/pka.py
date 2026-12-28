"""Acid strength: which way a proton goes, and how far.

The `acid_base` templates say a proton *can* move. Whether it does is a
question of pKa, and a pKa is measured, not derived from a graph. So this
module follows `thermo.py`: **a table of measured values plus the textbook
equations that combine them**, and it refuses to answer for a species the
table does not cover.

    HA + B  <->  A- + BH+          K = Ka(HA) / Ka(BH+) = 10 ** (pKa(BH+) - pKa(HA))

    acetic acid + methylamine      pKa 4.76 vs 10.64   K = 7.6e5
    acetic acid + aniline          pKa 4.76 vs  4.60   K = 0.69

Those two are the pair `ammonium_carboxylate_formation` treats alike.

What the table is. Aqueous, 25 C, one entry per acidic site, each a
conjugate pair written as SMILES. The values are transcribed from commonly
tabulated data (CRC Handbook, Evans/Williams pKa tables) and are not
re-measured here; check one against its primary source before relying on it.

What it is not. No estimation from structure (a guessed pKa carries the
same false authority a guessed enthalpy would), no solvent or ionic-strength
correction, no site selection in a polyprotic molecule: an entry is the pKa
of the species as written, at the site its conjugate base names.

Strong acids are levelled by water, so only a bound is known. Those entries
carry `bound="<"`, and a result built on one is a bound too.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import asdict, dataclass, field

from .chemistry import parse_molecule, require_rdkit

#: Aqueous pKa of hydronium and of water, on the 55.5 M convention the
#: Evans/Williams tables use. With unit water activity they would be 0 and
#: 14.0; see `_CONVENTION`.
HYDRONIUM_PKA = -1.74
WATER_PKA = 15.74

_LEVELLED = "Stronger than hydronium, so water levels it; only a bound is known."
_CONVENTION = (
    "55.5 M convention, as in the Evans/Williams tables; on unit "
    "water activity the value is shifted by 1.74."
)


@dataclass(frozen=True)
class PkaData:
    """One conjugate pair and the pKa of its acid, in water at 25 C."""

    acid: str  # canonical SMILES
    base: str  # canonical SMILES, acid minus a proton
    pka: float
    name: str
    #: "" for a measured value; "<" when the acid is at least this strong
    #: and the true pKa is lower.
    bound: str = ""
    note: str = ""

    def to_dict(self) -> dict:
        return asdict(self)


# (acid, base, pKa, bound, name, note). Written by hand and canonicalized on
# first use, since a mistyped key would silently mean "species not covered".
_RAW_PKA: list[tuple[str, str, float, str, str, str]] = [
    # --- strong acids and hydronium
    ("Cl", "[Cl-]", HYDRONIUM_PKA, "<", "hydrochloric acid", _LEVELLED),
    ("Br", "[Br-]", HYDRONIUM_PKA, "<", "hydrobromic acid", _LEVELLED),
    ("I", "[I-]", HYDRONIUM_PKA, "<", "hydroiodic acid", _LEVELLED),
    ("OS(=O)(=O)O", "OS(=O)(=O)[O-]", HYDRONIUM_PKA, "<", "sulfuric acid, first proton", _LEVELLED),
    ("O[N+](=O)[O-]", "[O-][N+](=O)[O-]", -1.4, "", "nitric acid", ""),
    ("[OH3+]", "O", HYDRONIUM_PKA, "", "hydronium", _CONVENTION),
    # --- weak inorganic acids
    ("F", "[F-]", 3.17, "", "hydrofluoric acid", ""),
    ("OS(=O)(=O)[O-]", "[O-]S(=O)(=O)[O-]", 1.99, "", "hydrogen sulfate", ""),
    ("OP(=O)(O)O", "OP(=O)(O)[O-]", 2.15, "", "phosphoric acid, first proton", ""),
    ("OP(=O)(O)[O-]", "OP(=O)([O-])[O-]", 7.20, "", "dihydrogen phosphate", ""),
    ("OP(=O)([O-])[O-]", "[O-]P(=O)([O-])[O-]", 12.35, "", "hydrogen phosphate", ""),
    (
        "OC(=O)O",
        "OC(=O)[O-]",
        6.35,
        "",
        "carbonic acid",
        "Apparent value: counts dissolved CO2 as H2CO3. True H2CO3 is near 3.6.",
    ),
    ("OC(=O)[O-]", "[O-]C(=O)[O-]", 10.33, "", "bicarbonate", ""),
    ("C#N", "[C-]#N", 9.21, "", "hydrogen cyanide", ""),
    ("S", "[SH-]", 7.0, "", "hydrogen sulfide, first proton", ""),
    ("O", "[OH-]", WATER_PKA, "", "water", _CONVENTION),
    # --- carboxylic acids
    ("OC=O", "[O-]C=O", 3.75, "", "formic acid", ""),
    ("CC(=O)O", "CC(=O)[O-]", 4.76, "", "acetic acid", ""),
    ("CCC(=O)O", "CCC(=O)[O-]", 4.87, "", "propanoic acid", ""),
    ("ClCC(=O)O", "ClCC(=O)[O-]", 2.87, "", "chloroacetic acid", ""),
    ("OC(=O)c1ccccc1", "[O-]C(=O)c1ccccc1", 4.20, "", "benzoic acid", ""),
    # --- phenols and alcohols
    ("Oc1ccccc1", "[O-]c1ccccc1", 9.99, "", "phenol", ""),
    ("Oc1ccc([N+](=O)[O-])cc1", "[O-]c1ccc([N+](=O)[O-])cc1", 7.15, "", "4-nitrophenol", ""),
    (
        "CCO",
        "CC[O-]",
        15.9,
        "",
        "ethanol",
        "Approximate: alcohol acidity in water is hard to measure.",
    ),
    # --- ammonium ions and other protonated bases
    ("[NH4+]", "N", 9.25, "", "ammonium", ""),
    ("C[NH3+]", "CN", 10.64, "", "methylammonium", ""),
    ("C[NH2+]C", "CNC", 10.73, "", "dimethylammonium", ""),
    ("C[NH+](C)C", "CN(C)C", 9.80, "", "trimethylammonium", ""),
    ("[NH3+]c1ccccc1", "Nc1ccccc1", 4.60, "", "anilinium", ""),
    ("c1cc[nH+]cc1", "c1ccncc1", 5.23, "", "pyridinium", ""),
    ("c1c[nH]c[nH+]1", "c1c[nH]cn1", 6.95, "", "imidazolium", ""),
    # --- glycine: two sites, two entries
    ("[NH3+]CC(=O)O", "[NH3+]CC(=O)[O-]", 2.34, "", "glycine, carboxyl", "Cation to zwitterion."),
    ("[NH3+]CC(=O)[O-]", "NCC(=O)[O-]", 9.60, "", "glycine, ammonium", "Zwitterion to anion."),
]

_BY_ACID: dict[str, PkaData] | None = None
_BY_BASE: dict[str, PkaData] | None = None


def _canonical(smiles: str) -> str:
    return parse_molecule(smiles).canonical_smiles


def _build() -> tuple[dict[str, PkaData], dict[str, PkaData]]:
    require_rdkit()
    by_acid: dict[str, PkaData] = {}
    by_base: dict[str, PkaData] = {}
    for acid, base, pka, bound, name, note in _RAW_PKA:
        if bound not in ("", "<"):
            raise ValueError(f"{name}: bound must be '' or '<', not {bound!r}")
        entry = PkaData(_canonical(acid), _canonical(base), pka, name, bound, note)
        # Each species is the acid of at most one entry and the base of at
        # most one, so a lookup by role has one answer.
        for key, table in ((entry.acid, by_acid), (entry.base, by_base)):
            if key in table:
                raise ValueError(f"{name}: {key} is already tabulated as {table[key].name}")
            table[key] = entry
    return by_acid, by_base


def _tables() -> tuple[dict[str, PkaData], dict[str, PkaData]]:
    global _BY_ACID, _BY_BASE
    if _BY_ACID is None or _BY_BASE is None:
        _BY_ACID, _BY_BASE = _build()
    return _BY_ACID, _BY_BASE


def pka_table() -> dict[str, PkaData]:
    """The data table, keyed by the canonical SMILES of the acid.

    Built on first use so that importing this module does not require RDKit.
    """
    return _tables()[0]


class PkaDataUnknown(KeyError):
    """Raised for a species the table does not cover.

    Not a default, and deliberately so: an invented pKa would give a
    confident equilibrium for a transfer nobody has measured.
    """


class PkaBounded(ValueError):
    """Raised where an exact number is asked of an entry that is only a bound."""


def pka_data(smiles: str, role: str = "acid") -> PkaData:
    """The entry for a species, as the acid or as the base of its pair.

    `role="acid"`: the pKa of `smiles` itself (acetic acid, 4.76).
    `role="base"`: the pKa of its conjugate acid (methylamine, whose
    conjugate acid has 10.64).
    """
    if role not in ("acid", "base"):
        raise ValueError(f"role must be 'acid' or 'base', not {role!r}")
    by_acid, by_base = _tables()
    key = _canonical(smiles)
    table, other, other_role = (
        (by_acid, by_base, "base") if role == "acid" else (by_base, by_acid, "acid")
    )
    if key in table:
        return table[key]
    if key in other:
        raise PkaDataUnknown(
            f"{smiles!r} is tabulated, but as the {other_role} of "
            f"{other[key].name}, not as a{'n' if role == 'acid' else ''} "
            f"{role}. Pass role={other_role!r}."
        )
    raise PkaDataUnknown(
        f"No pKa for {smiles!r}. A pKa is measured, not derived from "
        f"structure, so this cannot be estimated; add it to "
        f"chemtrans.pka._RAW_PKA with a source if you have a value."
    )


_LIMITATIONS = (
    "Aqueous, 25 C, dilute. No solvent, ionic-strength or concentration correction.",
    "Tabulated values only; nothing is estimated from structure.",
    "One entry per site as written. A polyprotic molecule's other sites, "
    "and a second molecule's, are not considered.",
    "Thermodynamics only: says nothing about rate.",
)

#: Below this, both forms are present in quantity and the constant alone
#: does not say what a flask holds.
MIXED_BELOW = 1.0


@dataclass(frozen=True)
class ProtonTransfer:
    """HA + B <-> A- + BH+, judged by the two pKa values.

    `delta_pka` is pKa(BH+) - pKa(HA): positive favours the products.
    `delta_bound` is "" when it is exact, ">" or "<" when one pKa was only a
    bound, and "?" when both were and nothing follows. `favoured` is None
    wherever the bound leaves the sign open.
    """

    acid: str
    base: str
    acid_pka: float
    acid_bound: str
    base_pka: float  # of the base's conjugate acid
    base_bound: str
    delta_pka: float | None
    delta_bound: str
    favoured: bool | None
    warnings: list[str] = field(default_factory=list)
    limitations: list[str] = field(default_factory=lambda: list(_LIMITATIONS))

    @property
    def equilibrium_constant(self) -> float | None:
        """K = 10 ** delta_pka, or None when delta_pka is not exact."""
        if self.delta_pka is None or self.delta_bound:
            return None
        return float(10.0**self.delta_pka)

    def to_dict(self) -> dict:
        return {**asdict(self), "equilibrium_constant": self.equilibrium_constant}


def _delta(acid: PkaData, base: PkaData) -> tuple[float | None, str, bool | None]:
    """ΔpKa, its bound, and whether the products are favoured."""
    if acid.bound and base.bound:
        return None, "?", None
    delta = round(base.pka - acid.pka, 10)
    if acid.bound:
        # Acid at least this strong: the true delta is larger.
        return delta, ">", (True if delta >= 0 else None)
    if base.bound:
        # Conjugate acid at least this strong: the true delta is smaller.
        return delta, "<", (False if delta <= 0 else None)
    return delta, "", delta > 0


def proton_transfer(acid: str, base: str) -> ProtonTransfer:
    """Whether `acid` gives a proton to `base`, from their tabulated pKa.

    `acid` is HA as written (acetic acid); `base` is B as written
    (methylamine, not its ammonium). Raises `PkaDataUnknown` for either one
    the table does not cover.
    """
    ha = pka_data(acid, "acid")
    b = pka_data(base, "base")
    delta, bound, favoured = _delta(ha, b)

    warnings = []
    if {ha.acid, b.base} & {_canonical("O"), _canonical("[OH3+]")}:
        warnings.append(
            "Water or hydronium takes part: pKa(H2O) and pKa(H3O+) are on "
            "the 55.5 M convention, so the exponent shifts by 1.74 on unit "
            "water activity. The sign does not change."
        )
    if ha.bound or b.bound:
        warnings.append(
            "A strong acid is levelled by water, so its pKa is a bound and so is the result."
        )
    if bound == "" and delta is not None and abs(delta) < MIXED_BELOW:
        warnings.append(
            f"|delta pKa| = {abs(delta):.2f} is under {MIXED_BELOW:g}: both "
            f"sides are present in quantity, and concentration and solvent "
            f"decide."
        )

    return ProtonTransfer(
        acid=ha.acid,
        base=b.base,
        acid_pka=ha.pka,
        acid_bound=ha.bound,
        base_pka=b.pka,
        base_bound=b.bound,
        delta_pka=delta,
        delta_bound=bound,
        favoured=favoured,
        warnings=warnings,
    )


def transfer_between(reactants: Sequence[str],
                     products: Sequence[str]) -> ProtonTransfer | None:
    """Judge a finding as a proton transfer, if it is one and the table
    covers it.

    A transfer is two reactants, HA and B, whose products are exactly A- and
    BH+ as the table writes them (water for hydroxide's BH+). Tried in both
    orders, because a finding's reactants have no acid side.

    A bare `[H+]` among the reactants is the library's way of writing the
    proton (`amine_protonation`, `carboxylate_protonation`,
    `mineral_acid_neutralization`) and is read as what it is in water,
    hydronium: B + [H+] -> BH+ is judged as B + H3O+, with the water
    implicit on both sides, so BH+ must be the only product. The hydronium
    water-convention warning comes with it.

    Returns `None` for everything else -- an amide made from the same two
    molecules, a bare proton that ends in something other than BH+, a
    species the table does not cover -- and never raises: a finding that
    cannot be judged is simply not judged, which is not the same as being
    judged favoured.
    """
    if len(reactants) != 2:
        return None
    made = sorted(_canonical(s) for s in products)
    proton = _canonical("[H+]")
    for acid, base in (tuple(reactants), tuple(reversed(reactants))):
        try:
            if _canonical(acid) == proton:
                if made == [pka_data(base, "base").acid]:
                    return proton_transfer("[OH3+]", base)
                continue
            ha = pka_data(acid, "acid")
            b = pka_data(base, "base")
        except PkaDataUnknown:
            continue
        if sorted([ha.base, b.acid]) == made:
            return proton_transfer(acid, base)
    return None


def fraction_protonated(smiles: str, ph: float) -> float:
    """Fraction of a species present as the acid form at a given pH.

    Henderson-Hasselbalch for the one site the entry names:
    1 / (1 + 10 ** (pH - pKa)). `smiles` is the acid form (acetic acid, not
    acetate); at pH = pKa the answer is 0.5. Raises `PkaBounded` for a
    strong acid, whose pKa is not known well enough for a number.
    """
    entry = pka_data(smiles, "acid")
    if entry.bound:
        raise PkaBounded(
            f"{entry.name} has only a bound (pKa < {entry.pka:g}), so no "
            f"exact fraction can be given."
        )
    exponent = ph - entry.pka
    if exponent > 300:
        return 0.0
    return 1.0 / (1.0 + 10.0**exponent)
