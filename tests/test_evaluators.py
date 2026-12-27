"""Every evaluator says what the catalog and k4opt Studio show of it, and works on its own: a
physicist who adds one to a problem needs no other. Needs no Key4hep stack."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml
from k4opt.evaluation import (
    declared_collections,
    declared_labels,
    declared_roles,
)
from k4opt.hub.checkout import open_hub
from k4opt.hub.evaluators import load_evaluators

ROOT = Path(__file__).resolve().parents[1]
LABELS = yaml.safe_load((ROOT / "labels.yaml").read_text())
EVALUATORS = load_evaluators(open_hub(ROOT))
"""Those the catalog shows, by ``FILE.py:Class``."""


@pytest.fixture(params=EVALUATORS.values(), ids=EVALUATORS)
def evaluator(request) -> type:
    return request.param


def test_it_has_a_title_and_labels(evaluator: type) -> None:
    assert evaluator.title, 'title = "..."'
    labels = declared_labels(evaluator)
    assert labels.get("Detector"), 'labels = {"Detector": [...]}, from labels.yaml'
    for group, names in labels.items():
        assert group in LABELS, f"labels.yaml has no group {group}"
        assert set(names) <= set(LABELS[group]), f"{group} in labels.yaml: {LABELS[group]}"


def test_it_says_what_to_fill_in(evaluator: type) -> None:
    settings = evaluator.settings or {}
    plain = [key for key, each in settings.items() if not told(each)]
    assert not plain, "Setting(..., about=...) or Quantity(..., about=...)"
    given = {**declared_collections(evaluator), **(declared_roles(evaluator) or {})}
    assert not [key for key, each in given.items() if not told(each)], "about=..."


def test_it_says_how_it_measures_and_what(evaluator: type) -> None:
    assert told(evaluator), 'about = "..."'
    plain = [key for key, each in (evaluator.metrics or {}).items() if not told(each)]
    assert not plain, "Metric(unit, about=...)"


def told(declared: object) -> bool:
    return bool(getattr(declared, "about", None))


def test_it_needs_no_other_evaluator(evaluator: type) -> None:
    others = [key for key, role in (declared_roles(evaluator) or {}).items() if role.stage is None]
    assert not others, 'read the samples: Role(many=True, stage="simulation")'
