"""The READMEs are the pages of k4OptHub's catalog in the k4Opt documentation, which is generated
from them: every study README has what the catalog shows (topics, title, status, question), and
every k4opt command and YAML block in the READMEs works with the k4opt this repository pins. Every
evaluator and problem has a title for it (titles.yaml), and every evaluator says where it applies.
With K4OPTHUB_GUIDES naming the k4OptHub pages of a k4Opt checkout (docs/hub), so do theirs: the
guides are written for the k4opt k4OptHub pins. Needs no Key4hep stack."""

from __future__ import annotations

import ast
import os
import re
import shlex
import subprocess
from pathlib import Path

import pytest
import yaml
from k4opt.cli import build_parser

ROOT = Path(__file__).resolve().parents[1]
STUDY_READMES = sorted((ROOT / "studies").rglob("README.md"))
GUIDES = os.environ.get("K4OPTHUB_GUIDES")
READMES = [
    ROOT / "README.md",
    *STUDY_READMES,
    *(sorted(Path(GUIDES).rglob("*.md")) if GUIDES else []),
]
# where a docstring says which detectors an evaluator applies to: a section, or a paragraph
APPLIES = re.compile(r"^Applicability\n-+$|^\*\*For which |^Works for ", re.M)
FENCE = re.compile(r"^```(?P<lang>[\w-]*)[^\n]*\n(?P<body>.*?)^```", re.M | re.S)


def name(path: Path) -> str:
    return str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)


def tracked(directory: str, pattern: str) -> list[Path]:
    """The files git tracks: what lies beside them on someone's disk is no part of the catalog.
    In CI the checkout belongs to another user than the tests run as, hence safe.directory."""
    pathspec = f":(glob){directory}/**/{pattern}"
    command = ["git", "-c", "safe.directory=*", "ls-files", "-z", "--", pathspec]
    listed = subprocess.run(command, cwd=ROOT, check=True, capture_output=True, text=True).stdout
    return [ROOT / path for path in listed.split("\0") if path]


def evaluators() -> list[tuple[str, str]]:
    """The name each evaluator declares and its module's docstring, read without importing it."""
    found = []
    for path in tracked("evaluators", "*.py"):
        module = ast.parse(path.read_text())
        for node in (n for n in module.body if isinstance(n, ast.ClassDef)):
            for statement in (s for s in node.body if isinstance(s, ast.Assign)):
                # name = "...", or name, version = "...", "..."
                target, value = statement.targets[0], statement.value
                names = target.elts if isinstance(target, ast.Tuple) else [target]
                values = value.elts if isinstance(value, ast.Tuple) else [value]
                for each, given in zip(names, values, strict=False):
                    if isinstance(each, ast.Name) and each.id == "name":
                        found.append((ast.literal_eval(given), ast.get_docstring(module) or ""))
    return found


@pytest.mark.parametrize("readme", STUDY_READMES, ids=name)
def test_a_study_readme_has_what_the_catalog_shows(readme: Path) -> None:
    text = readme.read_text()
    assert text.startswith("---\n"), "starts with its topics: ---\\ntopics: [...]\\n---"
    head, _, body = text[4:].partition("\n---\n")
    topics = yaml.safe_load(head).get("topics")
    assert isinstance(topics, list), "topics: a list, such as [calorimetry]"
    assert topics, "at least one topic"
    assert re.search(r"^# .+$", body, re.M), "a title: # ..."
    assert re.search(r"^\*\*Status:\*\* .+", body, re.M), "a status line: **Status:** ..."
    assert re.search(r"^## Question\n+\S", body, re.M), "a section ## Question"


def test_every_evaluator_and_problem_has_a_title() -> None:
    titles = yaml.safe_load((ROOT / "titles.yaml").read_text())
    problems = {path.relative_to(ROOT).as_posix() for path in tracked("problems", "*.yaml")}
    named = {name for name, _ in evaluators()} | problems
    missing, unused = sorted(named - set(titles)), sorted(set(titles) - named)
    assert not missing, f"add a title to titles.yaml for: {', '.join(missing)}"
    assert not unused, f"titles.yaml names what is not there: {', '.join(unused)}"
    assert all(isinstance(title, str) and title.strip() for title in titles.values())


def test_every_evaluator_says_where_it_applies() -> None:
    silent = [name for name, doc in evaluators() if not APPLIES.search(doc)]
    assert not silent, "a section Applicability in the module's docstring says for which detectors"


def blocks(language: str) -> list[tuple[str, str]]:
    return [
        (name(readme), match["body"])
        for readme in READMES
        for match in FENCE.finditer(readme.read_text())
        if match["lang"] == language
    ]


@pytest.mark.parametrize(
    ("readme", "line"),
    [
        (readme, line.split("  #")[0].strip().removeprefix("$ "))
        for readme, body in blocks("bash")
        for line in body.splitlines()
        if line.strip().removeprefix("$ ").startswith("k4opt ")
    ],
)
def test_every_k4opt_command_parses(readme: str, line: str) -> None:
    build_parser().parse_args(shlex.split(line)[1:])


@pytest.mark.parametrize(("readme", "body"), blocks("yaml"))
def test_every_yaml_block_parses(readme: str, body: str) -> None:
    loader = type("Loader", (yaml.SafeLoader,), {})
    loader.add_multi_constructor("!", lambda loader, suffix, node: None)
    yaml.load(body, Loader=loader)  # a SafeLoader that ignores k4opt's tags (!include)
