"""PubChem references: the table, the lookup, and the tool that keeps them.

The two CIDs on file were confirmed against pages that print them beside the
InChIKey; those keys are written out below as constants so that RDKit is
checked against PubChem and not against itself. Every other row has a key and
no CID, which is a complete reference (`lookup_url`), not a missing one.
"""

import pytest

from chemtrans import KNOWN_REACTIONS, SHELVES, pubchem
from chemtrans.chemistry import parse_molecule
from tools import pubchem_refs as tool

pytest.importorskip("rdkit")

LIBRARY = tool.LIBRARY.read_text()
TABLE = tool.TABLE.read_text()

# Printed by pubchemlite.lcsb.uni.lu/e/compound/702 and /962.
ETHANOL = ("CCO", "LFQSCWFLJHTTHZ-UHFFFAOYSA-N", 702)
WATER = ("O", "XLYOFNOQVPJJNP-UHFFFAOYSA-N", 962)


def runtime_molecules():
    named = set()
    for reaction in KNOWN_REACTIONS:
        named.update(reaction.reactants + reaction.products)
    for shelf in SHELVES:
        named.update(shelf.substrates)
    return {parse_molecule(s).canonical_smiles for s in named}


# ==========================================================================
# The table
# ==========================================================================


def test_the_table_agrees_with_the_library():
    assert tool.check(LIBRARY, TABLE) == []


def test_the_ast_scan_finds_what_the_registries_hold():
    """The control for the check above: the scan sees every molecule the
    running library exposes, and nothing else."""
    found, problems = tool.named_molecules(LIBRARY)
    assert problems == []
    assert set(found) == runtime_molecules() == {r.smiles for r in pubchem.refs()}


@pytest.mark.parametrize("smiles,key,cid", [ETHANOL, WATER])
def test_confirmed_rows_match_the_keys_pubchem_prints(smiles, key, cid):
    row = pubchem.ref(smiles)
    assert row.inchikey == key == tool.inchikey(smiles)
    assert row.cid == cid
    assert row.source == "web"
    assert row.page_url == f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}"


def test_a_row_without_a_cid_still_references_pubchem():
    row = pubchem.ref("C=CC")
    assert row.cid is None
    assert row.page_url is None
    assert row.lookup_url.endswith(f"/compound/inchikey/{row.inchikey}/cids/TXT")


def test_ref_canonicalizes_what_it_is_given():
    assert pubchem.ref("OCC") == pubchem.ref("CCO")
    assert pubchem.ref("[H]O[H]").cid == 962


def test_ref_refuses_a_molecule_the_library_does_not_name():
    with pytest.raises(KeyError, match="No PubChem reference"):
        pubchem.ref("CCCCCCCCCC")


def test_no_two_molecules_share_a_key_or_a_cid():
    rows = pubchem.refs()
    assert len({r.inchikey for r in rows}) == len(rows)
    cids = [r.cid for r in rows if r.cid is not None]
    assert len(cids) == len(set(cids))


# ==========================================================================
# check() sees drift. Each case first shows the clean table passes.
# ==========================================================================


def test_check_reports_a_missing_row():
    assert tool.check(LIBRARY, TABLE) == []
    row = next(line for line in TABLE.splitlines(True) if line.startswith('    "BrBr"'))
    [problem] = tool.check(LIBRARY, TABLE.replace(row, ""))
    assert problem.startswith("missing: BrBr (library.py:")


def test_check_reports_a_stale_row():
    extra = TABLE.replace(
        '    "BrBr"',
        '    "CCCCCCCC": ("TVMXDCGIABBOFY-UHFFFAOYSA-N", None, ""),\n    "BrBr"',
    )
    assert tool.check(LIBRARY, extra) == ["stale: CCCCCCCC is no longer named in library.py"]


def test_check_reports_a_wrong_inchikey():
    wrong = TABLE.replace("LFQSCWFLJHTTHZ-UHFFFAOYSA-N", "AAAAAAAAAAAAAA-UHFFFAOYSA-N")
    [problem] = tool.check(LIBRARY, wrong)
    assert problem.startswith("inchikey: CCO has AAAAAAAAAAAAAA")


def test_check_reports_a_cid_with_no_source_and_a_shared_cid():
    no_source = TABLE.replace('962, "web"', '962, ""')
    assert tool.check(LIBRARY, no_source) == ["source: O has CID 962 from ''"]
    shared = TABLE.replace(
        '("XLYOFNOQVPJJNP-UHFFFAOYSA-N", 962,', '("XLYOFNOQVPJJNP-UHFFFAOYSA-N", 702,'
    )
    assert tool.check(LIBRARY, shared) == ["cid: 702 is on both CCO and O"]


def test_the_scan_reports_what_it_cannot_read_with_a_line_number():
    source = (
        "A = KnownReaction('t', ('CC', FOO), ('not a molecule',))\n"
        "B = Shelf('s', ('CO',))\n"
        "C = Other('x', ('CC',))\n"
    )
    found, problems = tool.named_molecules(source)
    assert found == {"CC": [1], "CO": [2]}
    assert problems == [
        "library.py:1: KnownReaction holds 'FOO', not a string literal",
        "library.py:1: 'not a molecule' is not a molecule",
    ]


# ==========================================================================
# Rewriting the table
# ==========================================================================


def test_splice_of_the_current_table_changes_nothing():
    assert tool.splice(TABLE, tool.read_table(TABLE)) == TABLE


def test_splice_touches_only_the_table_lines():
    table = tool.read_table(TABLE)
    table["CCO"] = (table["CCO"][0], None, "")
    out = tool.splice(TABLE, table)
    before, after = TABLE.splitlines(), out.splitlines()
    changed = [i for i, (a, b) in enumerate(zip(before, after, strict=True)) if a != b]
    assert len(before) == len(after)
    assert len(changed) == 1 and '"CCO"' in before[changed[0]]


def test_rebuild_keeps_cids_adds_new_rows_and_drops_stale_ones():
    library = "A = Shelf('s', ('CCO', 'CCN'))\n"
    table = tool.rebuild(library, TABLE, {})
    assert table["CCO"] == ("LFQSCWFLJHTTHZ-UHFFFAOYSA-N", 702, "web")
    assert table["CCN"][1:] == (None, "")
    assert set(table) == {"CCO", "CCN"}


def test_rebuild_records_a_given_cid_under_the_canonical_smiles():
    library = "A = Shelf('s', ('CCO',))\n"
    given = tool._parse_cids(["OCC=702"], "web")
    assert tool.rebuild(library, TABLE, given)["CCO"][1:] == (702, "web")


# ==========================================================================
# resolve(), with a stand-in for PUG REST. The live service was not reached.
# ==========================================================================


def fake(replies):
    def get(url):
        return replies.get(url.rsplit("/compound/", 1)[1], [])

    return get


def test_resolve_takes_only_a_single_cid():
    table = {"CCO": ("K1", None, ""), "CC": ("K2", None, ""), "C": ("K3", None, "")}
    get = fake({"inchikey/K1/cids/TXT": ["702"], "inchikey/K2/cids/TXT": ["1", "2"]})
    out, notes = tool.resolve(table, get)
    assert out["CCO"] == ("K1", 702, "pug")
    assert out["CC"] == ("K2", None, "")
    assert out["C"] == ("K3", None, "")
    assert notes == [
        "C: 0 CIDs for K3, left empty",
        "CC: 2 CIDs for K2, left empty",
    ]


def test_resolve_verify_reports_a_mismatch_and_changes_nothing():
    table = {"CCO": ("K1", 702, "web"), "O": ("K2", 962, "web")}
    get = fake(
        {
            "cid/702/property/InChIKey/TXT": ["K1"],
            "cid/962/property/InChIKey/TXT": ["OTHER"],
        }
    )
    out, notes = tool.resolve(table, get, verify=True)
    assert out == table
    assert notes == ["O: CID 962 is ['OTHER'], table has K2"]
    assert tool.resolve(table, get)[1] == []
