"""The TLA+ model's configuration, checked without running TLC.

TLC itself runs in CI and takes minutes; these are the cheap invariants of
the spec directory that would otherwise only be caught there: a decoy cfg
that stopped setting its switch, a switch added to the module and missing
from a cfg, a coverage table claiming a spec that is not there.

Nothing here says the model is correct. It says the cfgs still describe the
experiment they claim to.
"""
import re
import subprocess
import sys
from pathlib import Path

import pytest

SPECS = Path(__file__).resolve().parent.parent / "specs"
ROOT = Path(__file__).resolve().parent.parent

DECOY_CFGS = sorted(SPECS.glob("*_decoy.cfg"))
MODEL_CFGS = sorted(p for p in SPECS.glob("MCRetrosynthesis*.cfg")
                    if not p.name.endswith("_decoy.cfg"))

#: The switches Retrosynthesis.tla declares, read from the module itself so
#: that adding one without configuring it fails here.
SWITCHES = ("KeyDropsDuplicates", "KeyDropsDepth", "DepthBeforeComplete",
            "CompleteOnFirstOnly", "DepthNotIncremented")


def settings(cfg: Path) -> dict[str, str]:
    """The switch assignments in one cfg."""
    text = cfg.read_text()
    return {name: value
            for name, value in re.findall(r"^\s*(\w+)\s*=\s*(TRUE|FALSE)\s*$",
                                          text, re.MULTILINE)}


def test_the_spec_declares_the_switches_this_file_knows_about():
    """If a switch is added to the module, the cases below must cover it."""
    declared = (SPECS / "Retrosynthesis.tla").read_text()
    for switch in SWITCHES:
        assert f"{switch} \\in BOOLEAN" in declared, switch


def test_there_are_decoys_at_all():
    """Every assertion below is vacuous without them, and a spec directory
    whose decoys were deleted looks exactly like one that never had any."""
    assert len(DECOY_CFGS) >= 4
    assert len(MODEL_CFGS) >= 1


@pytest.mark.parametrize("cfg", DECOY_CFGS, ids=[p.stem for p in DECOY_CFGS])
def test_a_decoy_cfg_sets_exactly_one_switch(cfg: Path):
    """One defect per decoy. Two at once and a violation no longer says
    which of them caused it."""
    chosen = settings(cfg)

    assert set(chosen) == set(SWITCHES), "a switch is unset in this cfg"
    enabled = [name for name, value in chosen.items() if value == "TRUE"]
    assert len(enabled) == 1, f"{cfg.name} enables {enabled}"


@pytest.mark.parametrize("cfg", MODEL_CFGS, ids=[p.stem for p in MODEL_CFGS])
def test_a_model_cfg_checks_the_full_safety_invariant(cfg: Path):
    """A model cfg must check everything; a decoy cfg may narrow to the one
    property it violates, which is why they are listed separately."""
    text = cfg.read_text()
    assert "INVARIANT Safety" in text
    assert "SPECIFICATION Spec" in text


@pytest.mark.parametrize("cfg", DECOY_CFGS, ids=[p.stem for p in DECOY_CFGS])
def test_a_decoy_cfg_says_what_it_expects(cfg: Path):
    """The comment at the top names the property TLC must report violated.
    Without it a failing decoy says nothing about why it was expected to
    fail."""
    header = [line for line in cfg.read_text().splitlines()
              if line.startswith("\\*")]
    assert header, f"{cfg.name} has no explanatory header"
    text = " ".join(header)
    assert "VIOLATE" in text
    assert any(prop in text for prop in
               ("RoutesFound", "RouteComplete", "RouteDepthSound",
                "NodesBounded", "Safety"))


def test_the_model_cfg_checks_completeness_not_only_safety():
    """Safety alone is satisfied by a search that records nothing at all,
    which is what RoutesFound exists to rule out."""
    text = (SPECS / "MCRetrosynthesis.cfg").read_text()
    assert "PROPERTY RoutesFound" in text
    assert "PROPERTY Termination" in text


def test_spec_coverage_lists_every_module():
    """`tools/spec_coverage.py --strict` fails when a module is missing from
    the coverage table or claims a spec that is not there. A new module
    therefore has to say, in one line, whether it is modelled."""
    result = subprocess.run(
        [sys.executable, "tools/spec_coverage.py", "--strict"],
        cwd=ROOT, capture_output=True, text=True, check=False,
    )
    assert result.returncode == 0, result.stderr
