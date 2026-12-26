import pytest

from chemtrans.models import ReactionTemplate


def test_template_confidence_bounds():
    with pytest.raises(ValueError):
        ReactionTemplate(name="bad", reaction_smarts="C>>C", confidence=1.1)


def test_reversible_requires_reverse_rule():
    with pytest.raises(ValueError):
        ReactionTemplate(name="bad", reaction_smarts="C>>C", reversible=True)
