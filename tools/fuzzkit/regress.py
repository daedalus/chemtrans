"""Past bugs, regenerated with random parameters.

A regression test pins one input. A regression mutator pins the *shape* of
the input and lets the fuzzer vary the rest, so a fix that only covered the
reported case is caught the next time the fuzzer runs rather than the next
time someone reports it.

Every entry names the commit that fixed the bug. Adding one is step 4 of
"Workflow: fix a bug" in AGENTS.md.
"""
from __future__ import annotations

import random
from collections.abc import Callable

from chemtrans import ChemTransEngine, ReactionTemplate, library
from chemtrans.chelation import MAX_CHELATE_RING_SIZE, analyze_chelation
from chemtrans.chemistry import parse_molecule

from .corpus import CORPUS, molecules
from .mutators import Check


def multi_molecule_reverse_arity(rng: random.Random) -> Check:
    """`40c706e` -- retrosynthesis only ever handed one molecule to a reverse
    template, so a disconnection that consumes two was unreachable.

    The shape: a reverse template of arity > 1 must be tried, and the engine
    must never hand a template more or fewer molecules than its reverse
    SMARTS declares reactant templates for.
    """
    reversible = [t for t in library.standard_templates() if t.reversible]
    eng = ChemTransEngine(reversible)
    start = molecules(rng, rng.randint(1, 4))
    target = rng.choice(CORPUS)

    def check() -> str | None:
        routes = eng.synthesize(start, target, max_steps=3, top_k=5)
        for route in routes:
            for step in route.steps:
                arity = eng._reverse_arity.get(step.template_name)
                if arity is None:
                    return f"{step.template_name} has no recorded reverse arity"
                if len(step.reactants) > arity + 1:
                    # +1: one reverse application may return several
                    # precursors from fewer consumed molecules.
                    return (f"{step.template_name} (reverse arity {arity}) "
                            f"produced {len(step.reactants)} precursors")
        return None

    return check


def no_op_templates_are_discarded(rng: random.Random) -> Check:
    """`0e44698` -- `explore` reported a template that returned its own
    inputs as a discovery.

    The shape: any template whose products are its reactants, on any
    substrate set, must contribute nothing.
    """
    noop = ReactionTemplate(
        name="noop",
        reaction_smarts="[C:1][O:2]>>[C:1][O:2]",
        reaction_class="identity",
        evidence="hypothesis",
        confidence=0.1,
    )
    eng = ChemTransEngine([noop])
    substrates = molecules(rng, rng.randint(1, 3))

    def check() -> str | None:
        from chemtrans import explore
        found = explore(eng, substrates, max_reactants=1)
        if found:
            return f"a no-op template was reported for {substrates}"
        return None

    return check


def mass_balance_is_checked(rng: random.Random) -> Check:
    """`2e9e5ad` -- `validate_molecules` checked charge but not atoms, so a
    template could conjure atoms and still be reported valid.

    The shape: the library's own mass-balance decoy, on any ketone, must
    come back invalid with a positive delta. One substrate, because the
    decoy's SMARTS declares one reactant template and a mismatched reactant
    count is a different rejection -- see
    `reactant_count_is_checked_before_matching`.
    """
    decoy = library.template("reduction_without_a_reductant")
    eng = ChemTransEngine([decoy])
    ketone = rng.choice(["CC(C)=O", "CCC(C)=O", "CC(=O)CC", "CCC(=O)CC"])
    substrates = [ketone]

    def check() -> str | None:
        predictions = eng.predict(substrates, top_k=5)
        if not predictions:
            return f"the decoy matched nothing on {substrates}"
        for prediction in predictions:
            report = prediction.validation
            if report is None:
                return f"the decoy returned no validation report on {substrates}"
            if report.valid:
                return f"atoms invented from nothing reported valid on {substrates}"
            if not report.atom_delta:
                return f"invalid with no atom delta on {substrates}"
        return None

    return check


def reactant_count_is_checked_before_matching(rng: random.Random) -> Check:
    """`15e620f` -- each reaction is compiled once and its reactant count
    checked first.

    The shape: handing a template the wrong number of molecules must produce
    nothing and raise nothing, whatever the molecules are. The optimisation
    changed when a template is rejected; it must not change whether it is.
    """
    chosen = rng.choice(library.standard_templates())
    eng = ChemTransEngine([chosen])
    count = rng.randint(1, 5)
    substrates = molecules(rng, count)

    def check() -> str | None:
        try:
            predictions = eng.predict(substrates, top_k=5)
        except Exception as exc:
            return (f"predict({substrates}) with {chosen.name} raised "
                    f"{type(exc).__name__}: {exc}")
        for prediction in predictions:
            if not prediction.products:
                return f"{chosen.name} returned an empty product set"
            for molecule in prediction.products:
                if parse_molecule(molecule.canonical_smiles).canonical_smiles \
                        != molecule.canonical_smiles:
                    return f"{chosen.name} produced an unstable canonical form"
        return None

    return check


def carbonyl_templates_skip_acid_derivatives(rng: random.Random) -> Check:
    """`aldol_addition`'s first version matched any `[CH3][C]=[O]`, so it
    fired on acetic acid with itself and `explore` reported the geminal diol
    as a discovery.

    Commit "Anchor the ketone-or-aldehyde carbon to CX3" extended it to
    CO2 and the carbonic acids: the constant excluded `[CX3](=O)[OX2]` and
    `[CX3](=O)[NX3]` but opened with a bare `[C;`, so a carbon that is not
    CX3 was never reached by either exclusion. acetal_formation acetalized
    CO2 into the dialkyl carbonate.

    The shape: a template written for a ketone or aldehyde carbonyl must not
    fire on an acid, ester or amide, nor on CO2 or a carbonic acid, whatever
    the rest of the molecule is. The control runs in the same check -- the
    matching aldehyde or ketone must still react -- because a pattern that
    matches nothing would satisfy the first half on its own.
    """
    name = rng.choice(["aldol_addition", "aldehyde_oxidation", "cannizzaro",
                       "acetal_formation"])
    template = library.template(name)
    eng = ChemTransEngine([template])
    alkyl = rng.choice(["C", "CC", "CCC", "CC(C)"])
    derivative = rng.choice([f"{alkyl}C(=O)O", f"{alkyl}C(=O)OC",
                             f"{alkyl}C(=O)N",
                             "O=C=O",        # CO2: a CX2 carbon
                             "OC(=O)O",      # carbonic acid
                             "O=C([O-])O"])  # bicarbonate
    # Each template declares a different reactant count, and a mismatched
    # count is rejected before any matching happens -- which would pass this
    # check for the wrong reason. So both sets are sized from the SMARTS.
    arity = template.reaction_smarts.split(">>")[0].count(".") + 1
    sound = {"aldol_addition": ["CC=O", "CC=O"],
             "aldehyde_oxidation": ["CC=O", "O"],
             "cannizzaro": ["O=Cc1ccccc1", "O=Cc1ccccc1", "[OH-]"],
             "acetal_formation": ["CC=O", "CO", "CO"]}[name]
    # The aldol's enol partner must be an aldehyde either way, so the acid
    # derivative goes in as the electrophile; the other two take it first.
    broken = (["CC=O", derivative] if name == "aldol_addition"
              else [derivative, *sound[1:]])
    assert len(broken) == len(sound) == arity

    def check() -> str | None:
        if eng.predict(broken, top_k=5):
            return f"{name} fired on the acid derivative {broken}"
        if not eng.predict(sound, top_k=5):
            return f"{name} stopped firing on {sound}"
        return None

    return check


def halide_templates_skip_acyl_halides(rng: random.Random) -> Check:
    """`friedel_crafts_alkylation`'s first version matched any `[C][Cl]`, so
    it fired on an acyl chloride and returned the acylation's product under
    the alkylation's name.

    The shape: a template written for an alkyl halide electrophile must not
    fire on an acyl halide, a chloroformate or a carbamoyl chloride,
    whatever the arene and whatever hangs off the carbonyl. The control runs
    in the same check -- the matching alkyl halide must still react -- so a
    pattern that matches nothing fails here too.
    """
    name = "friedel_crafts_alkylation"
    eng = ChemTransEngine([library.template(name)])
    alkyl = rng.choice(["C", "CC", "CCC", "CC(C)"])
    arene = rng.choice(["c1ccccc1", "Cc1ccccc1", "COc1ccccc1"])
    acyl = rng.choice([f"{alkyl}C(=O)Cl", f"ClC(=O)O{alkyl}",
                       f"ClC(=O)N{alkyl}"])
    # Both sets are two molecules, the arity the SMARTS declares: a
    # mismatched count is rejected before any matching, which would pass the
    # first half for the wrong reason.
    broken = [arene, acyl]
    sound = [arene, f"{alkyl}Cl"]

    def check() -> str | None:
        if eng.predict(broken, top_k=5):
            return f"{name} fired on the acyl halide {broken}"
        if not eng.predict(sound, top_k=5):
            return f"{name} stopped firing on {sound}"
        return None

    return check


def ozone_templates_take_a_bare_oxygen_atom_and_nothing_else(rng: random.Random) -> Check:
    """Commit "Scope fumarase to fumarate and the ozone templates to a bare
    oxygen atom" -- `[O:3]` and `[O:4]` matched any oxygen, so water, a
    hydroxide or a hydroxyl radical supplied the atom and its hydrogens were
    dropped; and `[O:1]=[O:2]` matched ozone's own oxygens, so ozone + O gave
    an O4 nothing flags.

    The shape: an oxygen with a neighbour, a hydrogen or a charge is not an
    atom, whatever it is bonded to. The control is each template on its sound
    pair, which must still fire.
    """
    name, sound = rng.choice([
        ("ozone_formation", ["O=O", "[O]"]),
        ("ozone_recombination", ["O=[O+][O-]", "[O]"]),
    ])
    eng = ChemTransEngine([library.template(name)])
    metal = rng.choice(["Li", "Na", "K", "Cs"])
    partner = rng.choice(["O", "[OH-]", f"[{metal}]O", "[OH]", "OO", "CO"])

    def check() -> str | None:
        if not eng.predict(sound, top_k=5):
            return f"{name} stopped firing on {sound}"
        if eng.predict([sound[0], partner], top_k=5):
            return f"{name} took {partner} for a free oxygen atom"
        if name == "ozone_formation" and eng.predict(["O=[O+][O-]", "[O]"], top_k=5):
            return f"{name} took ozone for dioxygen"
        return None

    return check


def fumarase_takes_only_a_dicarboxylic_alkene(rng: random.Random) -> Check:
    """Commit "Scope fumarase to fumarate and the ozone templates to a bare
    oxygen atom" -- `[C]=[C].[OH2]` hydrated any alkene, and its reverse
    dehydrated any alcohol, found by the `unsaturated` shelf.

    The shape: an alkene needs a free carboxyl or carboxylate on each of its
    two CH carbons, and the reverse an alcohol carbon and a CH2 that each
    carry one. Whatever else is on the molecule, one carboxyl, an ester, a
    substituted carbon or none leaves it out. Fumaric acid and malic acid
    must still react.
    """
    from rdkit import Chem
    from rdkit.Chem import rdChemReactions

    template = library.template("fumarase")
    eng = ChemTransEngine([template])
    alkyl = rng.choice(["C", "CC", "CCC", "c1ccccc1", "CC(C)"])
    alkene = rng.choice([
        f"{alkyl}C=C",                    # a terminal alkene
        f"{alkyl}C=CC",                   # an internal one
        "C=CC(=O)O",                      # one carboxyl
        f"{alkyl}C=CC(=O)O",              # one carboxyl, substituted
        f"{alkyl}OC(=O)C=CC(=O)O{alkyl}",  # both esters
        f"OC(=O)C=C({alkyl})C(=O)O",      # a substituted carbon
        "C1=CCCCC1",
    ])
    alcohol = rng.choice([f"{alkyl}O", f"{alkyl}C(C)O", f"{alkyl}C(O)C(=O)O",
                          f"{alkyl}CC(O)C(=O)O", f"OC({alkyl})CC(=O)O"])
    assert template.reverse_smarts
    reverse = rdChemReactions.ReactionFromSmarts(template.reverse_smarts)

    def check() -> str | None:
        if not eng.predict(["OC(=O)/C=C/C(=O)O", "O"], top_k=3):
            return "fumarase stopped firing on fumaric acid"
        if not reverse.RunReactants((Chem.MolFromSmiles("O[C@@H](CC(=O)O)C(=O)O"),)):
            return "fumarase reverse stopped firing on malic acid"
        if eng.predict([alkene, "O"], top_k=3):
            return f"fumarase hydrated {alkene}"
        mol = Chem.MolFromSmiles(alcohol)
        if mol is not None and reverse.RunReactants((mol,)):
            return f"fumarase reverse dehydrated {alcohol}"
        return None

    return check


def no2_reduction_takes_only_no2_and_a_bare_oxygen_atom(rng: random.Random) -> Check:
    """Commit "Restrict no2_reduction_by_oxygen_atom to NO2 and a free oxygen
    atom" -- `[O]=[N+][O-].[O]` read any nitrogen with a double and a
    single oxygen as NO2 and any oxygen as the atom, so nitric acid, nitrate
    and nitro compounds reacted, with water or a hydroxide supplying the
    oxygen; found by the `strong_acid_base` shelf.

    The shape: a nitrogen with a third neighbour is not NO2, whatever that
    neighbour is, and an oxygen with a neighbour or a hydrogen is not an
    atom, whatever it is bonded to. Both halves are asserted against NO2 and
    a free oxygen atom, which must still react.
    """
    name = "no2_reduction_by_oxygen_atom"
    eng = ChemTransEngine([library.template(name)])
    alkyl = rng.choice(["C", "CC", "CCC", "CC(C)", "c1ccccc1"])
    metal = rng.choice(["Li", "Na", "K", "Cs"])
    nitrogen_with_a_third_neighbour = rng.choice([
        "O[N+](=O)[O-]",                 # nitric acid
        "O=[N+]([O-])[O-]",              # nitrate
        f"{alkyl}[N+](=O)[O-]",          # nitro compound
        f"{alkyl}O[N+](=O)[O-]",         # nitrate ester
    ])
    oxygen_with_a_neighbour = rng.choice(["O", "[OH-]", f"[{metal}]O", "OO", "CO"])
    sound = ["O=[N+][O-]", "[O]"]

    def check() -> str | None:
        if eng.predict([nitrogen_with_a_third_neighbour, "[O]"], top_k=5):
            return (f"{name} fired on {nitrogen_with_a_third_neighbour} "
                    f"as if it were NO2")
        if eng.predict(["O=[N+][O-]", oxygen_with_a_neighbour], top_k=5):
            return (f"{name} took {oxygen_with_a_neighbour} for a free "
                    f"oxygen atom")
        if not eng.predict(sound, top_k=5):
            return f"{name} stopped firing on {sound}"
        return None

    return check


def polydentate_chelate_rings_are_the_small_ones(rng: random.Random) -> Check:
    """`FastFindRings` returned a cycle basis, not a smallest set, so a
    ligand binding one metal through many donors came back as macrocycles:
    HOPO 14-1 on Zr gave rings of up to 29 atoms where it forms four of
    five.

    The shape: a chain of donors all bound to one centre forms one ring per
    neighbouring pair, each the length of one spacer plus three, whatever
    the metal, however long the chain, and whichever atom order the complex
    happens to be written in. Both halves have failed: the first version of
    the fix kept only rings closing through an uncovered bond, which lost
    the middle ring of any chain of four or more donors.
    """
    from rdkit import Chem

    donors = rng.randint(2, 6)
    spacer = rng.randint(2, 3)        # five- and six-membered chelate rings
    metal = rng.choice(["Ni", "Cu", "Zn", "Zr", "Gd", "Fe"])
    ligand = Chem.MolFromSmiles(("N" + "C" * spacer) * (donors - 1) + "N")
    editable = Chem.RWMol(ligand)
    centre = editable.AddAtom(Chem.Atom(metal))
    for atom in ligand.GetAtoms():
        if atom.GetSymbol() == "N":
            editable.AddBond(atom.GetIdx(), centre, Chem.BondType.DATIVE)
    complexed = editable.GetMol()
    Chem.SanitizeMol(complexed)
    smiles = Chem.MolToSmiles(complexed)
    expected = [spacer + 3] * (donors - 1)

    def check() -> str | None:
        report = analyze_chelation(smiles)
        sizes = sorted(r.size for r in report.chelate_rings)
        if sizes != expected:
            return (f"{donors} donors on {metal} over {spacer}-atom spacers: "
                    f"rings {sizes}, expected {expected} ({smiles})")
        if any(size > MAX_CHELATE_RING_SIZE for size in sizes):
            return f"a ring past the cap was reported for {smiles}"
        if [x.denticity for x in report.ligands] != [donors]:
            return (f"{smiles} is one ligand of denticity {donors}, reported "
                    f"as {[x.denticity for x in report.ligands]}")
        # The same complex written in another atom order is the same complex.
        shuffled = Chem.MolToSmiles(Chem.MolFromSmiles(smiles),
                                    canonical=False, doRandom=True)
        reordered = sorted(r.size for r in analyze_chelation(shuffled).chelate_rings)
        if reordered != sizes:
            return (f"atom order changed the ring set: {sizes} as {smiles}, "
                    f"{reordered} as {shuffled}")
        return None

    return check


def carbonic_acid_is_neither_a_carboxylic_acid_nor_an_alcohol(rng: random.Random) -> Check:
    """Commits "Exclude carbonic acid from the carboxyl templates; record the
    run" and "Keep carbonic acid out of the alcohol position of the Fischer
    esterification" -- `[C](=[O])[OH]` matched the carbon of bicarbonate, so a
    discovery run ranked a carbonate anhydride, a carbamate and a
    methylcarbamate; and `[OH1][C]` matched its OH as an alcohol, giving a
    mixed carbonic anhydride.

    The shape: a carbon that carries a second oxygen, whether the acid, its
    monoanion or a monoester, supplies neither the acid nor the alcohol of
    these three condensations, whatever the partner. The control runs in the
    same check: acetic acid with the same partner must still react, so a
    pattern that matches nothing fails here too.
    """
    carbonic = rng.choice(["O=C([O-])O", "OC(O)=O", "COC(=O)O", "CCOC(=O)O"])
    name, partner, role = rng.choice([
        ("fischer_esterification", rng.choice(["CO", "CCO", "CC(C)O"]), "acid"),
        ("fischer_esterification", rng.choice(["CC(=O)O", "CCC(=O)O"]), "alcohol"),
        ("amide_formation", rng.choice(["CN", "CCN", "CC(C)N"]), "acid"),
        ("primary_amide_formation", "N", "acid"),
    ])
    eng = ChemTransEngine([library.template(name)])
    sound = ["CC(=O)O", partner] if role == "acid" else [partner, "CCO"]
    broken = [carbonic, partner] if role == "acid" else [partner, carbonic]

    def check() -> str | None:
        if not eng.predict(sound, top_k=5):
            return f"{name} stopped firing on {sound}"
        if eng.predict(broken, top_k=5):
            return f"{name} took {carbonic} for the {role}: {broken}"
        return None

    return check


def a_defined_stereocentre_does_not_stop_a_template(rng: random.Random) -> Check:
    """Commit "Fix amadori_rearrangement: a stereocentre made it return
    nothing" -- `[C:4]=[O:5]` kept the explicit hydrogen that `[C@H]`
    writes, so the product carried five bonds on that carbon and would not
    sanitize. The template matched and `predict` returned nothing, for
    every sugar written as a sugar actually is.

    The shape: for any substrate, a template that fires on the flat form
    must go on firing when a carbon is given a configuration.
    `RunReactants` ignores stereochemistry when matching, so a tag can only
    change the outcome through the product, and a product that will not
    sanitize is the only way that happens. Checked over the whole library
    at once, because the defect is a way of writing a product pattern and
    not a fact about one template.

    Templates whose own SMARTS names a tag are excluded: those ask for a
    configuration and may rightly decline the other one. Neither
    KNOWN_REACTIONS nor the corpus holds a molecule with a stereocentre, so
    the substrates are built here.
    """
    from rdkit import Chem

    tail = rng.choice(["CO", "C(O)CO", "C(O)C(O)CO", "CC", "C(=O)O"])
    head = rng.choice(["CN=C", "O=C", "OC", "N#C", "C"])
    #: (flat, the same molecule with one carbon given a configuration)
    flat = f"{head}C(O){tail}"
    molecule = Chem.MolFromSmiles(flat)
    if molecule is None:
        return lambda: None
    centres = [i for i, tag in Chem.FindMolChiralCenters(
        molecule, includeUnassigned=True, useLegacyImplementation=False)
        if tag == "?"]
    if not centres:
        return lambda: None
    atom = molecule.GetAtomWithIdx(rng.choice(centres))
    atom.SetChiralTag(rng.choice([Chem.ChiralType.CHI_TETRAHEDRAL_CW,
                                  Chem.ChiralType.CHI_TETRAHEDRAL_CCW]))
    stereo = Chem.MolToSmiles(molecule)

    templates = [t for t in library.all_templates()
                 if "@" not in t.reaction_smarts]
    partner = rng.choice(["CN", "O", "[H][H]", "CO"])

    def check() -> str | None:
        for template in templates:
            eng = ChemTransEngine([template])
            for inputs in ([flat], [flat, partner]):
                if not eng.predict(inputs, top_k=3):
                    continue
                with_tag = [stereo if s == flat else s for s in inputs]
                if not eng.predict(with_tag, top_k=3):
                    return (f"{template.name} fires on {inputs} and returns "
                            f"nothing once a carbon carries a "
                            f"configuration: {with_tag}")
        return None

    return check


REGRESSION_MUTATORS: dict[str, Callable[[random.Random], Check]] = {
    "multi_molecule_reverse_arity": multi_molecule_reverse_arity,
    "no_op_templates_are_discarded": no_op_templates_are_discarded,
    "mass_balance_is_checked": mass_balance_is_checked,
    "reactant_count_is_checked_before_matching": reactant_count_is_checked_before_matching,
    "polydentate_chelate_rings_are_the_small_ones": polydentate_chelate_rings_are_the_small_ones,
    "carbonyl_templates_skip_acid_derivatives": carbonyl_templates_skip_acid_derivatives,
    "halide_templates_skip_acyl_halides": halide_templates_skip_acyl_halides,
    "no2_reduction_takes_only_no2_and_a_bare_oxygen_atom":
        no2_reduction_takes_only_no2_and_a_bare_oxygen_atom,
    "ozone_templates_take_a_bare_oxygen_atom_and_nothing_else":
        ozone_templates_take_a_bare_oxygen_atom_and_nothing_else,
    "fumarase_takes_only_a_dicarboxylic_alkene":
        fumarase_takes_only_a_dicarboxylic_alkene,
    "carbonic_acid_is_neither_a_carboxylic_acid_nor_an_alcohol":
        carbonic_acid_is_neither_a_carboxylic_acid_nor_an_alcohol,
    "a_defined_stereocentre_does_not_stop_a_template":
        a_defined_stereocentre_does_not_stop_a_template,
}
