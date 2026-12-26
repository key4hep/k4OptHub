"""The energy in each longitudinal layer of a sampling calorimeter, event by event, from the hits of
an EDM4hep file: what the evaluators here that measure layers share."""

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


def mistake(settings) -> str | None:
    """What is wrong with the ``settings`` that say how to read the layers, if anything is."""
    try:
        known = fields(settings["cell_id_encoding"])
    except ValueError as exc:
        return str(exc)
    for key in ("layer_field", "active_field"):
        if settings[key] not in known:
            return f"{key} {settings[key]!r} is no field of the cell ID encoding"
    return "layers must be at least 1" if settings["layers"] < 1 else None


def read(path: Path, collections, settings, expected: int | None) -> dict[str, np.ndarray]:
    """The events of the file ``path``: the ``active`` and the ``passive`` energy of each layer
    (GeV; events by layers), and the ``energy`` (GeV), ``theta`` and ``phi`` (rad) of the generated
    particle. ``collections`` names the calorimeter's ``hits`` and the generated ``particles``;
    ``settings`` are those of the evaluators here; ``expected`` is how many events there must be.
    Raises ``ValueError`` for a file that does not hold what it should."""
    import awkward as ak
    import uproot

    hits, particles = collections["hits"], collections["particles"]
    with uproot.open(path) as file:
        tree = file["events"]
        present = {key.split("/")[0] for key in tree.keys()}  # noqa: SIM118 (uproot)
        for name in (hits, particles):
            if name not in present:
                raise ValueError(f"the simulation holds no collection {name!r}")
        cells = tree.arrays([f"{hits}.cellID", f"{hits}.energy"], library="ak")
        truth = tree.arrays(
            [
                f"{particles}.{k}"
                for k in ("generatorStatus", "momentum.x", "momentum.y", "momentum.z", "mass")
            ],
            library="ak",
        )
    events = len(cells)
    if expected is not None and events != expected:
        raise ValueError(f"the simulation holds {events} events, the stage made {expected}")
    # the generated particle of each event (generator status 1): exactly one
    status = truth[f"{particles}.generatorStatus"]
    primary = status == 1
    if not ak.all(ak.sum(primary, axis=1) == 1):
        raise ValueError("an event does not hold exactly one generated particle")
    p = [
        ak.to_numpy(ak.flatten(truth[f"{particles}.{k}"][primary]))
        for k in ("momentum.x", "momentum.y", "momentum.z", "mass")
    ]
    momentum = np.sqrt(p[0] ** 2 + p[1] ** 2 + p[2] ** 2)
    energy = np.sqrt(momentum**2 + p[3] ** 2)
    theta, phi = np.arctan2(np.hypot(p[0], p[1]), p[2]), np.arctan2(p[1], p[0])

    # the hits: which event, which layer, active or not
    counts = ak.to_numpy(ak.num(cells[f"{hits}.energy"]))
    event = np.repeat(np.arange(events), counts)
    ids = ak.to_numpy(ak.flatten(cells[f"{hits}.cellID"])).astype(np.uint64)
    deposit = ak.to_numpy(ak.flatten(cells[f"{hits}.energy"])).astype(float)
    encoding = fields(settings["cell_id_encoding"])
    layer = decode(ids, encoding[settings["layer_field"]])
    active = decode(ids, encoding[settings["active_field"]]) == settings["active_value"]
    layers = settings["layers"]
    if layer.size and (layer.min() < 0 or layer.max() >= layers):
        raise ValueError(
            f"hits in layer {int(layer.min())}..{int(layer.max())}, but the calorimeter has "
            f"{layers} layers (0..{layers - 1}); check layers and the cell ID encoding"
        )
    energies = {}
    for name, selected in (("active", active), ("passive", ~active)):
        summed = np.zeros((events, layers))
        np.add.at(summed, (event[selected], layer[selected]), deposit[selected])
        energies[name] = summed
    return {**energies, "energy": energy, "theta": theta, "phi": phi}
