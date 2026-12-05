"""Every problem and study of k4OptHub is read and validated by k4opt as it would run it: the
schema, the composed fragments, the evaluator files they name. Needs no Key4hep stack."""

from __future__ import annotations

from pathlib import Path

import pytest
from k4opt.optimization import load_study
from k4opt.problem import read_problem

ROOT = Path(__file__).resolve().parents[1]
PROBLEMS = sorted((ROOT / "problems").rglob("*.yaml"))
STUDIES = sorted((ROOT / "studies").rglob("*.yaml"))


@pytest.mark.parametrize("path", PROBLEMS, ids=lambda p: str(p.relative_to(ROOT)))
def test_a_problem_is_valid(path: Path) -> None:
    spec = read_problem(path)
    for entry in spec.evaluators:
        file = entry.implementation.split(":")[0]
        assert (ROOT / file).is_file(), f"{entry.binding}: {file} does not exist"


@pytest.mark.parametrize("path", STUDIES, ids=lambda p: str(p.relative_to(ROOT)))
def test_a_study_is_valid(path: Path) -> None:
    study = load_study(path)  # the study and its problem, as k4opt optimize reads them
    assert set(study.statistics.events) == set(study.problem.samples)
