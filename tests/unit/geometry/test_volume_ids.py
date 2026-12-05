"""The check that every volume ID fits the readout's encoding, on placement trees whose answer is
known (no DD4hep needed)."""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "evaluators" / "geometry"))

from dd4hep_geometry import out_of_range

RANGES = {"system": (0, 15), "module": (0, 2047), "layer": (0, 255)}


@dataclass(eq=False)
class Volume:
    name: str
    placements: list[Node] = field(default_factory=list)


@dataclass(eq=False)
class Node:
    volume: Volume
    ids: list[tuple[str, int]] = field(default_factory=list)


def check(top: Node) -> dict[str, int]:
    return out_of_range(
        top,
        RANGES,
        ids=lambda node: node.ids,
        daughters=lambda node: node.volume.placements,
        volume=lambda node: id(node.volume),
    )


def calorimeter(modules: int, system: int = 4) -> Node:
    plate = Volume("plate", [Node(Volume("layer"), [("layer", i)]) for i in range(11)])
    bath = Volume("bath", [Node(plate, [("module", m)]) for m in range(modules)])
    return Node(bath, [("system", system)])


def test_ids_that_fit_are_accepted() -> None:
    assert check(calorimeter(1536)) == {}


def test_a_daughter_id_beyond_its_field_is_found() -> None:
    assert check(calorimeter(2254)) == {"module": 2253}


def test_the_subdetector_s_own_id_is_checked() -> None:
    assert check(calorimeter(10, system=16)) == {"system": 16}


def test_volumes_of_the_same_name_are_each_looked_into() -> None:
    # two distinct logical volumes named alike, the second holding an ID out of range
    good = Volume("plate", [Node(Volume("cell"), [("layer", 1)])])
    bad = Volume("plate", [Node(Volume("cell"), [("layer", 300)])])
    top = Node(Volume("bath", [Node(good, [("module", 0)]), Node(bad, [("module", 1)])]))
    assert check(top) == {"layer": 300}


def test_fields_the_encoding_does_not_hold_are_not_checked() -> None:
    top = Node(Volume("bath", [Node(Volume("x"), [("slice", 10**6)])]))
    assert check(top) == {}
