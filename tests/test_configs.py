"""Every problem and study of k4OptHub is read and validated by k4opt as it would run it: the
schema, the composed fragments, the evaluator files they name. Needs no Key4hep stack."""

from __future__ import annotations

from pathlib import Path

import pytest
from k4opt import K4OptError
from k4opt.evaluation import Declaration, load_evaluator, with_defaults
from k4opt.optimization import load_study
from k4opt.problem import Criteria, Objective, read_problem
from k4opt.problem.contract import check_bindings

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


@pytest.mark.parametrize("path", STUDIES, ids=lambda p: str(p.relative_to(ROOT)))
def test_what_a_study_judges_by_is_measured(path: Path) -> None:
    # k4opt's own check, as it is made when a session opens: every objective and constraint
    # names a metric its evaluator declares
    study = load_study(path)
    criteria = study.criteria()  # none for a study that evaluates one candidate
    check_bindings(
        study.problem, declarations(study.problem), K4OptError, [criteria] if criteria else []
    )


def test_every_declared_metric_can_be_an_objective() -> None:
    # the reference energies and geometry quantities the problem's settings name among them
    (path,) = [p for p in PROBLEMS if p.name == "ecal_plate_inclination.yaml"]
    spec = read_problem(path)
    declared = declarations(spec)
    names = set()
    for binding, declaration in declared.items():
        for stage, metric in declaration.metrics or {}:
            objective = Objective(binding, stage, metric, "minimize")
            check_bindings(spec, declared, K4OptError, [Criteria((objective,))])
            names.add(metric)
    assert {"resolution_at_45p6gev", "ECalBarrelNumPlanes"} <= names


def declarations(spec) -> dict:
    """What each binding declares, as a session finds it: its class's metrics, with those its
    settings add (metrics_for)."""
    found = {}
    for entry in spec.evaluators:
        cls = load_evaluator(str(ROOT / entry.implementation))
        settings = [
            with_defaults(cls, e.settings) for e in spec.evaluators if e.binding == entry.binding
        ]
        found[entry.binding] = Declaration.of(cls, settings)
    return found
