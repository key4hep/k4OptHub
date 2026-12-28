"""Every evaluator says what the catalog and k4opt Studio show of it, and works on its own: a
physicist who adds one to a problem needs no other. Needs no Key4hep stack."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml
from k4opt.evaluation import (
    Description,
    declared_artifacts,
    declared_collections,
    declared_roles,
    declared_settings,
    description_of,
    metric_units,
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


@pytest.fixture
def words(evaluator: type) -> Description:
    """The Markdown file beside the evaluator, whose names are those the class declares."""
    found = description_of(evaluator)
    assert found is not None, "add a Markdown file with the name of the evaluator's file"
    assert found.mistakes(evaluator) == []
    return found


def test_it_has_a_title_and_labels(words: Description) -> None:
    assert words.title, "title: ..."
    assert words.labels.get("Detector"), "labels: {Detector: [...]}, from labels.yaml"
    for group, names in words.labels.items():
        assert group in LABELS, f"labels.yaml has no group {group}"
        assert set(names) <= set(LABELS[group]), f"{group} in labels.yaml: {LABELS[group]}"


def test_it_says_how_it_measures_and_where_it_applies(words: Description) -> None:
    assert words.summary, "a first paragraph: what is measured, and how"
    assert words.applicability, "a section ## Applicability: for which detectors"


def test_it_has_a_line_for_each_name(evaluator: type, words: Description) -> None:
    declared = {
        "inputs": declared_roles(evaluator) or {},  # those a problem names
        "collections": declared_collections(evaluator),
        "settings": declared_settings(evaluator),
        "metrics": metric_units(evaluator) or {},
        "artifacts": declared_artifacts(evaluator) or (),
    }
    silent = {
        section: missing
        for section, names in declared.items()
        if (missing := [name for name in names if not words.of(section, name)])
    }
    assert not silent, f"{words.path.name} has no line for them"


def test_it_needs_no_other_evaluator(evaluator: type) -> None:
    others = [key for key, role in (declared_roles(evaluator) or {}).items() if role.stage is None]
    assert not others, 'read the samples: Events("simulation", many=True)'
