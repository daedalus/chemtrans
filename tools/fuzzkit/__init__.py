"""Robustness fuzzer: metamorphic properties and past bugs, randomized.

`mutators.MUTATORS` holds the properties that must hold of any engine;
`regress.REGRESSION_MUTATORS` holds one entry per past bug, regenerating
its shape with random parameters. `tools/fuzz.py` is the entry point, and
`tests/test_metamorphic.py` runs a fixed, seeded slice of both in CI.
"""
from .mutators import MUTATORS
from .regress import REGRESSION_MUTATORS

ALL_MUTATORS = {**MUTATORS, **REGRESSION_MUTATORS}

__all__ = ["ALL_MUTATORS", "MUTATORS", "REGRESSION_MUTATORS"]
