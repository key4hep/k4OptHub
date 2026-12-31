"""The energy in each longitudinal layer of a sampling calorimeter, event by event, from the hits of
an EDM4hep file: what the measurements here that measure layers share."""

from __future__ import annotations

from pathlib import Path

import numpy as np


def fields(encoding: str) -> dict[str, tuple[int, int, bool]]:
    """The fields of a DD4hep cell ID encoding (``name:width`` or ``name:offset:width``, a negative
    width for a signed field), by name: offset, width, signed."""
    found: dict[str, tuple[int, int, bool]] = {}
    offset = 0
    for item in encoding.split(","):
        parts = item.strip().split(":")
        if len(parts) == 3:
            offset, width = int(parts[1]), int(parts[2])
        elif len(parts) == 2:
            width = int(parts[1])
        else:
            raise ValueError(f"cannot read the field {item!r} of the encoding {encoding!r}")
        found[parts[0]] = (offset, abs(width), width < 0)
        offset += abs(width)
    return found


def decode(ids: np.ndarray, field: tuple[int, int, bool]) -> np.ndarray:
    """The value of ``field`` (offset, width, signed) in each cell ID of ``ids``."""
    offset, width, signed = field
    values = ((ids >> np.uint64(offset)) & np.uint64((1 << width) - 1)).astype(np.int64)
    if signed:
        values = np.where(values >= 1 << (width - 1), values - (1 << width), values)
    return values


def encoding(path: Path, hits: str) -> dict[str, tuple[int, int, bool]]:
    """The fields of the cell IDs of the collection ``hits``, as the simulation wrote them into the
    metadata of its file ``path``. Raises ``ValueError`` if it did not."""
    from podio.root_io import Reader

    for frame in Reader(str(path)).get("metadata"):
        try:
            return fields(frame.get_parameter(f"{hits}__CellIDEncoding"))
        except KeyError:  # not written in this one
            continue
    raise ValueError(f"the file does not say how the cell IDs of {hits!r} are encoded")


def same_layers(energies: list[np.ndarray]) -> list[np.ndarray]:
    """``energies`` (each events by layers) with as many layers as the one with the most: a layer
    that a sample never reached holds no energy there."""
    layers = max(e.shape[1] for e in energies)
    return [np.pad(e, ((0, 0), (0, layers - e.shape[1]))) for e in energies]


def read(path: Path, collections, settings, expected: int | None) -> dict[str, np.ndarray]:
    """The events of the file ``path``: the ``active`` and the ``passive`` energy of each layer
    (GeV; events by layers), and the ``energy`` (GeV), ``theta`` and ``phi`` (rad) of the generated
    particle. ``collections`` names the calorimeter's ``hits`` and the generated ``particles``;
    ``settings`` are those of the measurements here; ``expected`` is how many events there must be.
    The layers go up to the outermost one with a hit in this file.
    Raises ``ValueError`` for a file that does not hold what it should."""
    import uproot

    hits, particles = collections["hits"], collections["particles"]
    with uproot.open(path) as file:
        tree = file["events"]
        present = {key.split("/")[0] for key in tree.keys()}  # noqa: SIM118 (uproot)
        for name in (hits, particles):
            if name not in present:
                raise ValueError(f"the simulation holds no collection {name!r}")
        events = int(tree.num_entries)
        if expected is not None and events != expected:
            raise ValueError(f"the simulation holds {events} events, the stage made {expected}")
        known = encoding(path, hits)
        for key in ("layer_field", "active_field"):
            if settings[key] not in known:
                raise ValueError(
                    f"{key} {settings[key]!r} is no field of the cell IDs of {hits!r}, which have "
                    f"{', '.join(known)}"
                )
        columns = [f"{hits}.{k}" for k in ("cellID", "energy")]
        columns += [f"{particles}.{k}" for k in PARTICLE]
        # some events at a time: those of high energy hold millions of hits together
        parts = [
            _events(part, hits, particles, known, settings)
            for part in tree.iterate(columns, step_size=STEP, library="ak")
        ]
    if not parts:  # a file without events
        return {"active": np.zeros((0, 1)), "passive": np.zeros((0, 1)),
                "energy": np.zeros(0), "theta": np.zeros(0), "phi": np.zeros(0)}  # fmt: skip
    layers = {kind: same_layers([part[kind] for part in parts]) for kind in ("active", "passive")}
    return {key: np.concatenate(layers.get(key, [p[key] for p in parts])) for key in parts[0]}


STEP = "200 MB"
"""How much of a file :func:`read` holds in memory at a time."""

PARTICLE = ("generatorStatus", "momentum.x", "momentum.y", "momentum.z", "mass")


def _events(part, hits: str, particles: str, known, settings) -> dict[str, np.ndarray]:
    """What :func:`read` returns, of the events ``part``."""
    import awkward as ak

    events = len(part)
    # the generated particle of each event (generator status 1): exactly one
    status = part[f"{particles}.generatorStatus"]
    primary = status == 1
    if not ak.all(ak.sum(primary, axis=1) == 1):
        raise ValueError("an event does not hold exactly one generated particle")
    p = [ak.to_numpy(ak.flatten(part[f"{particles}.{k}"][primary])) for k in PARTICLE[1:]]
    momentum = np.sqrt(p[0] ** 2 + p[1] ** 2 + p[2] ** 2)
    energy = np.sqrt(momentum**2 + p[3] ** 2)
    theta, phi = np.arctan2(np.hypot(p[0], p[1]), p[2]), np.arctan2(p[1], p[0])

    # the hits: which event, which layer, active or not
    counts = ak.to_numpy(ak.num(part[f"{hits}.energy"]))
    event = np.repeat(np.arange(events), counts)
    ids = ak.to_numpy(ak.flatten(part[f"{hits}.cellID"])).astype(np.uint64)
    deposit = ak.to_numpy(ak.flatten(part[f"{hits}.energy"])).astype(float)
    layer = decode(ids, known[settings["layer_field"]])
    active = decode(ids, known[settings["active_field"]]) == settings["active_value"]
    if layer.size and layer.min() < 0:
        raise ValueError(f"hits in layer {int(layer.min())}: layers must be counted from 0")
    layers = int(layer.max(initial=0)) + 1
    energies = {}
    for name, selected in (("active", active), ("passive", ~active)):
        summed = np.zeros((events, layers))
        np.add.at(summed, (event[selected], layer[selected]), deposit[selected])
        energies[name] = summed
    return {**energies, "energy": energy, "theta": theta, "phi": phi}
