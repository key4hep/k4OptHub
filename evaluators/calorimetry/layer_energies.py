"""``calo.layer_energies``: the energy each event deposits in each longitudinal layer of a sampling
calorimeter, in its active and in its passive material.

**For which calorimeters.** Layered sampling calorimeters whose readout records the passive
material too, in the same hit collection as the active material, with the layer and whether a
hit is active in the cell ID: in Key4hep today, the noble-liquid calorimeters of ALLEGRO once
their absorbers are made sensitive. It does not apply as it is to calorimeters that do not record
their passive deposits this way (CLD's silicon-tungsten ECAL, IDEA's dual-readout calorimeter,
crystals). It is meant for single-particle samples (one generated particle per event).

It reads the simulated hits of one calorimeter (``hits``) and the generated particle, and writes,
event by event, the active and the passive energy of every layer with the particle's true energy
and direction (artifact ``layers``, a NumPy ``.npz`` file). It calibrates nothing: a combined
evaluator (``calo.energy_resolution``) calibrates and measures from these.

What is active and which layer a hit is in come from the hit's cell ID, decoded with the readout's
ID encoding (``cell_id_encoding``, as in the compact file): a hit is active when its field
``active_field`` is ``active_value``, and passive otherwise, which needs the passive material to be
sensitive in the geometry. Settings, for ALLEGRO's ECAL barrel::

    cell_id_encoding: system:4,cryo:1,type:3,subtype:3,layer:8,module:11,theta:10
    layers: 11
    layer_field: layer     # the default
    active_field: type     # the default
    active_value: 0        # the default

An event without a hit in the calorimeter is an event that deposited nothing there, and is kept
with zero energy. A missing collection, a hit outside the declared layers, or an event that does
not hold exactly one generated particle fails the evaluation.
"""

from __future__ import annotations

import numpy as np
from k4opt.evaluation import Collection, EvaluationResult, Evaluator, Measurement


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


class LayerEnergies(Evaluator):
    name, version, stage = "calo.layer_energies", "1", "simulation"
    collections = {
        "hits": Collection("SimCalorimeterHit"),
        "particles": Collection("MCParticle", default="MCParticles"),
    }
    settings = {
        "cell_id_encoding": str,
        "layers": int,
        "layer_field": "layer",
        "active_field": "type",
        "active_value": 0,
    }
    metrics = {"active_energy": "GeV", "visible_fraction": "1"}
    artifacts = {
        "layers": "per event: active and passive energy per layer (GeV), true energy (GeV), "
        "polar and azimuthal angle (rad) of the generated particle; NumPy .npz"
    }

    @classmethod
    def check(cls, request):
        super().check(request)
        settings = request.settings
        try:
            known = fields(settings["cell_id_encoding"])
        except ValueError as exc:
            cls.reject(str(exc))
        for key in ("layer_field", "active_field"):
            if settings[key] not in known:
                cls.reject(f"{key} {settings[key]!r} is no field of the cell ID encoding")
        if settings["layers"] < 1:
            cls.reject("layers must be at least 1")

    def evaluate(self, request):
        import awkward as ak
        import uproot

        settings, hits = request.settings, request.collections["hits"]
        particles = request.collections["particles"]
        with uproot.open(request.inputs[self.stage]) as file:
            tree = file["events"]
            present = {key.split("/")[0] for key in tree.keys()}  # noqa: SIM118 (uproot)
            for name in (hits, particles):
                if name not in present:
                    self.fail(f"the simulation holds no collection {name!r}")
            cells = tree.arrays([f"{hits}.cellID", f"{hits}.energy"], library="ak")
            truth = tree.arrays(
                [
                    f"{particles}.{k}"
                    for k in ("generatorStatus", "momentum.x", "momentum.y", "momentum.z", "mass")
                ],
                library="ak",
            )
        events = len(cells)
        if request.events is not None and events != request.events:
            self.fail(f"the simulation holds {events} events, the stage made {request.events}")
        # the generated particle of each event (generator status 1): exactly one
        status = truth[f"{particles}.generatorStatus"]
        primary = status == 1
        if not ak.all(ak.sum(primary, axis=1) == 1):
            self.fail("an event does not hold exactly one generated particle")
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
            self.fail(
                f"hits in layer {int(layer.min())}..{int(layer.max())}, but the calorimeter has "
                f"{layers} layers (0..{layers - 1}); check layers and the cell ID encoding"
            )
        energies = {}
        for name, selected in (("active", active), ("passive", ~active)):
            summed = np.zeros((events, layers))
            np.add.at(summed, (event[selected], layer[selected]), deposit[selected])
            energies[name] = summed

        path = request.workdir / "layers.npz"
        np.savez_compressed(
            path,
            active=energies["active"],
            passive=energies["passive"],
            energy=energy,
            theta=theta,
            phi=phi,
        )
        visible = (energies["active"] + energies["passive"]).sum(axis=1) / energy
        return EvaluationResult.valid(
            [
                Measurement.from_values(
                    self.stage, "active_energy", energies["active"].sum(axis=1), "GeV"
                ),
                Measurement.from_values(self.stage, "visible_fraction", visible, "1"),
            ],
            artifacts={"layers": path},
        )
