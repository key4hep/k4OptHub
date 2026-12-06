"""The READMEs are the pages of k4OptHub's catalog in the k4Opt documentation, which is generated
from them: every study README has what the catalog shows (topics, title, status, question), and
every k4opt command and YAML block in the READMEs works with the k4opt this repository pins. With
K4OPTHUB_GUIDES naming the k4OptHub pages of a k4Opt checkout (docs/hub), so do theirs: the guides
are written for the k4opt k4OptHub pins. Needs no Key4hep stack."""

from __future__ import annotations

import os
import re
import shlex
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
FENCE = re.compile(r"^```(?P<lang>[\w-]*)[^\n]*\n(?P<body>.*?)^```", re.M | re.S)


def name(path: Path) -> str:
    return str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)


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
