import pytest

from chemtrans.cas import cas
from tools.cas_numbers import LIBRARY, TABLE, check, valid


def test_table_matches_library():
    assert check(LIBRARY.read_text(), TABLE.read_text()) == []


def test_check_digit():
    assert valid("64-17-5")
    assert not valid("64-17-4")


def test_lookup():
    assert cas("CCO") == cas("OCC") == "64-17-5"
    with pytest.raises(KeyError):
        cas("CCCCCCCCCC")
