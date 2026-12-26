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
and direction (artifact ``layers``, a NumPy ``.npz`` file). It calibrates nothing.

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
from k4opt.evaluation import Collection, EvaluationResult, Evaluator, Measurement, Setting

import calo_layers


class LayerEnergies(Evaluator):
    name, version, stage = "calo.layer_energies", "1", "simulation"
    title = "Energy deposited in each calorimeter layer"
    labels = {
        "Detector": ["ECAL"],
        "Technology": ["Noble liquid"],
        "Events": ["Single particles"],
        "Measures": ["Energy response"],
    }
    collections = {
        "hits": Collection("SimCalorimeterHit", about="The simulated hits of the calorimeter"),
        "particles": Collection(
            "MCParticle", default="MCParticles", about="The generated particles"
        ),
    }
    settings = {
        "cell_id_encoding": Setting(
            str,
            about="The readout's cell ID encoding, from the compact file (the id of its readout)",
        ),
        "layers": Setting(int, about="Number of longitudinal layers"),
        "layer_field": Setting("layer", about="Field of the cell ID that counts the layers"),
        "active_field": Setting(
            "type", about="Field of the cell ID that tells active from passive"
        ),
        "active_value": Setting(0, about="What that field is in the active material"),
    }
    metrics = {"active_energy": "GeV", "visible_fraction": "1"}
    artifacts = {
        "layers": "per event: active and passive energy per layer (GeV), true energy (GeV), "
        "polar and azimuthal angle (rad) of the generated particle; NumPy .npz"
    }

    @classmethod
    def check(cls, request):
        super().check(request)
        if wrong := calo_layers.mistake(request.settings):
            cls.reject(wrong)

    def evaluate(self, request):
        file = request.inputs[self.stage]
        try:
            found = calo_layers.read(file, request.collections, request.settings, request.events)
        except ValueError as exc:
            self.fail(str(exc))
        path = request.workdir / "layers.npz"
        np.savez_compressed(path, **found)
        active = found["active"].sum(axis=1)
        visible = (found["active"] + found["passive"]).sum(axis=1) / found["energy"]
        return EvaluationResult.valid(
            [
                Measurement.from_values(self.stage, "active_energy", active, "GeV"),
                Measurement.from_values(self.stage, "visible_fraction", visible, "1"),
            ],
            artifacts={"layers": path},
        )
