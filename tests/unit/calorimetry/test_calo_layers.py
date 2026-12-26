"""The layer energies of a small EDM4hep file, written here as ddsim writes one."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from k4opt.evaluation import (
    Artifact,
    EvaluationFailed,
    EvaluationRequest,
    RoleInput,
    collection_names,
    load_evaluator,
    with_defaults,
)

import calo_layers

edm4hep = pytest.importorskip("edm4hep")
podio = pytest.importorskip("podio")

ENCODING = "system:0:4,type:4:3,layer:7:8"
COLLECTIONS = {"hits": "Hits", "particles": "MCParticles"}
SETTINGS = {"layer_field": "layer", "active_field": "type", "active_value": 0}


def write(
    path: Path,
    events: list[list[tuple[int, int, float]]],
    encoding: str | None,
    energy: float = 3.0,
    hits_name: str = "Hits",
) -> Path:
    """One photon of ``energy`` GeV per event, and its hits: (layer, type, energy)."""
    from podio.root_io import Writer

    writer = Writer(str(path))
    metadata = podio.Frame()
    if encoding is not None:
        metadata.put_parameter(f"{hits_name}__CellIDEncoding", encoding)
    writer.write_frame(metadata, "metadata")
    for deposits in events:
        particles, hits = edm4hep.MCParticleCollection(), edm4hep.SimCalorimeterHitCollection()
        photon = particles.create()
        photon.setGeneratorStatus(1)
        photon.setMomentum(edm4hep.Vector3d(energy, 0.0, 0.0))
        for layer, kind, deposit in deposits:
            hit = hits.create()
            hit.setCellID(1 | kind << 4 | layer << 7)
            hit.setEnergy(deposit)
        frame = podio.Frame()
        frame.put(particles, "MCParticles")
        frame.put(hits, hits_name)
        writer.write_frame(frame, "events")
    writer._writer.finish()
    return path


def test_the_encoding_and_the_layers_come_from_the_file(tmp_path: Path) -> None:
    events = [[(0, 0, 0.5), (0, 0, 0.25), (2, 1, 1.0)], [], [(1, 0, 0.125)]]
    path = write(tmp_path / "events.root", events, ENCODING)
    found = calo_layers.read(path, COLLECTIONS, SETTINGS, 3)
    assert found["active"].tolist() == [[0.75, 0, 0], [0, 0, 0], [0, 0.125, 0]]
    assert found["passive"].tolist() == [[0, 0, 1.0], [0, 0, 0], [0, 0, 0]]
    assert found["energy"] == pytest.approx(3.0)


def test_events_without_any_hit_hold_no_energy(tmp_path: Path) -> None:
    path = write(tmp_path / "events.root", [[], []], ENCODING)
    assert calo_layers.read(path, COLLECTIONS, SETTINGS, 2)["active"].tolist() == [[0], [0]]


@pytest.mark.parametrize(
    ("encoding", "settings", "said"),
    [
        (None, {}, "does not say how the cell IDs of 'Hits' are encoded"),
        (ENCODING, {"layer_field": "depth"}, "no field of the cell IDs .* system, type, layer"),
    ],
)
def test_a_file_whose_layers_cannot_be_read_says_why(
    tmp_path: Path, encoding: str | None, settings: dict, said: str
) -> None:
    path = write(tmp_path / "events.root", [[(0, 0, 1.0)]], encoding)
    with pytest.raises(ValueError, match=said):
        calo_layers.read(path, COLLECTIONS, SETTINGS | settings, 1)


def test_a_file_read_in_parts_holds_the_same(tmp_path: Path, monkeypatch) -> None:
    events = [[(i % 3, i % 2, 0.5)] * (i % 4) for i in range(20)]
    path = write(tmp_path / "events.root", events, ENCODING)
    whole = calo_layers.read(path, COLLECTIONS, SETTINGS, 20)
    monkeypatch.setattr(calo_layers, "STEP", 3)
    parts = calo_layers.read(path, COLLECTIONS, SETTINGS, 20)
    assert {k: v.tolist() for k, v in parts.items()} == {k: v.tolist() for k, v in whole.items()}


def test_the_evaluators_read_the_files_of_the_samples(tmp_path: Path) -> None:
    """Both evaluators as k4opt runs them, on files with a collection of another name."""
    directory = Path(calo_layers.__file__).parent
    rng = np.random.default_rng(1)
    inputs, layers = [], load_evaluator(f"{directory}/layer_energies.py:LayerEnergies")
    resolution = load_evaluator(f"{directory}/energy_resolution.py:EnergyResolution")
    seen = {}
    for energy in (5.0, 20.0, 80.0):
        events = [
            [(layer, kind, energy * share * rng.normal(1, 0.05))
             for layer in range(2) for kind, share in ((0, 0.1), (1, 0.4))]
            for _ in range(60)
        ]  # fmt: skip
        file = write(tmp_path / f"{energy}.root", events, ENCODING, energy, "Cells")
        name = f"gamma_{energy:g}"
        artifact = Artifact(f"{name}/simulation#events", file, file.stat().st_size)
        inputs.append(
            RoleInput(name, stage="simulation", events=60, artifacts={"simulation": artifact})
        )
        (work := tmp_path / name).mkdir()
        found = layers().evaluate(
            EvaluationRequest(
                settings=with_defaults(layers, {}),
                collections=collection_names(layers, {"hits": "Cells"}),
                inputs={"simulation": file},
                events=60,
                workdir=work,
            )
        )
        seen[name] = np.load(found.artifacts["layers"])["active"].sum()
    given = {
        "settings": with_defaults(resolution, {"bootstrap": 20, "min_events": 20}),
        "collections": collection_names(resolution, {"hits": "Cells"}),
        "workdir": tmp_path,
    }
    request = EvaluationRequest(**given, roles={"energies": tuple(inputs)})
    points = resolution()._points(request)
    assert {p["sample"]: p["active"].sum() for p in points} == pytest.approx(seen)
    result = resolution().evaluate(request)
    values = {m.metric: m.value for m in result.measurements}
    assert result.status == "valid"
    assert values["mean_sampling_fraction"] == pytest.approx(0.2, rel=0.02)
    assert values["response_20gev"] == pytest.approx(1.0, rel=0.03)
    wrong = replace(inputs[0], events=61)
    with pytest.raises(EvaluationFailed, match="gamma_5: the simulation holds 60 events"):
        resolution().evaluate(EvaluationRequest(**given, roles={"energies": (wrong, *inputs[1:])}))


def test_layers_that_a_sample_does_not_reach_are_empty() -> None:
    short, long = calo_layers.same_layers([np.ones((2, 1)), np.ones((1, 3))])
    assert short.tolist() == [[1, 0, 0], [1, 0, 0]]
    assert long.tolist() == [[1, 1, 1]]
