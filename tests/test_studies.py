"""Every problem and study of k4OptHub is read and planned by k4opt as `k4opt explain` reads it,
with the classes it names. Needs no Key4hep stack."""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest
from k4opt.plan import cost_of, explain, plan_of
from k4opt.study import load

ROOT = Path(__file__).resolve().parents[1]


def tracked(directory: str) -> list[Path]:
    """The YAML files git tracks: what lies beside them on someone's disk is no part of the Hub. In
    CI the checkout belongs to another user than the tests run as, hence safe.directory."""
    command = ["git", "-c", "safe.directory=*", "ls-files", "-z", "--", f"{directory}/*.yaml"]
    listed = subprocess.run(command, cwd=ROOT, check=True, capture_output=True, text=True).stdout
    return [ROOT / path for path in listed.split("\0") if path]


STUDIES = tracked("studies")


@pytest.mark.parametrize("path", STUDIES, ids=lambda p: str(p.relative_to(ROOT)))
def test_a_study_is_planned(path: Path) -> None:
    plan = plan_of(load(path))
    assert not plan.unknown, plan.unknown  # every class is found
    assert explain(plan, cost_of(plan)).startswith(path.relative_to(ROOT).as_posix())


@pytest.mark.parametrize("path", tracked("problems"), ids=lambda p: str(p.relative_to(ROOT)))
def test_a_problem_is_used_by_a_study(path: Path) -> None:
    name = path.relative_to(ROOT).as_posix()
    assert any(f"problem: {name}" in study.read_text() for study in STUDIES)
