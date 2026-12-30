"""Every measurement says what it is, beside its class and in a Markdown file of its own, so that a
physicist who adds one to a study needs no other. Needs no Key4hep stack."""

from __future__ import annotations

import re
from pathlib import Path

import pytest
from k4opt import Measurement
from k4opt.measurement import describe
from k4opt.usercode import load_class

ROOT = Path(__file__).resolve().parents[1]
CLASS = re.compile(r"^class (\w+)\(", re.M)
FILES = sorted(
    path for path in (ROOT / "measurements").rglob("*.py") if "Measurement" in path.read_text()
)


def classes(path: Path) -> list[type[Measurement]]:
    """The classes of measurements in ``path``, loaded as a study loads them."""
    found = [load_class(f"{path}:{name}", "class") for name in CLASS.findall(path.read_text())]
    return [each for each in found if isinstance(each, type) and issubclass(each, Measurement)]


@pytest.mark.parametrize("path", FILES, ids=lambda p: str(p.relative_to(ROOT)))
def test_each_has_words_for_what_it_takes_and_measures(path: Path) -> None:
    found = classes(path)
    assert found, "a file of measurements holds a class of k4opt.Measurement"
    for cls in found:
        assert cls.__doc__, f"{cls.__name__}: a docstring, what it measures"
        described = describe(cls)
        silent = [
            name
            for group in ("settings", "metrics")
            for name, entry in described.get(group, {}).items()
            if not entry.get("text")
        ]
        assert not silent, f"{cls.__name__}: no text for {', '.join(silent)}"


@pytest.mark.parametrize("path", FILES, ids=lambda p: str(p.relative_to(ROOT)))
def test_each_says_where_it_applies(path: Path) -> None:
    words = path.with_suffix(".md")
    assert words.is_file(), f"add {words.name}, what it measures and how"
    assert "## Applicability" in words.read_text(), (
        "a section ## Applicability: for which detectors"
    )
