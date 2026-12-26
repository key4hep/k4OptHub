"""The layer energies of a small EDM4hep file, written here as ddsim writes one."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

import calo_layers

edm4hep = pytest.importorskip("edm4hep")
podio = pytest.importorskip("podio")

ENCODING = "system:0:4,type:4:3,layer:7:8"
COLLECTIONS = {"hits": "Hits", "particles": "MCParticles"}
SETTINGS = {"layer_field": "layer", "active_field": "type", "active_value": 0}


def write(path: Path, events: list[list[tuple[int, int, float]]], encoding: str | None) -> Path:
    """One 3 GeV photon per event, and its hits: (layer, type, energy)."""
    from podio.root_io import Writer

    writer = Writer(str(path))
    metadata = podio.Frame()
    if encoding is not None:
        metadata.put_parameter("Hits__CellIDEncoding", encoding)
    writer.write_frame(metadata, "metadata")
    for deposits in events:
        particles, hits = edm4hep.MCParticleCollection(), edm4hep.SimCalorimeterHitCollection()
        photon = particles.create()
        photon.setGeneratorStatus(1)
        photon.setMomentum(edm4hep.Vector3d(3.0, 0.0, 0.0))
        for layer, kind, energy in deposits:
            hit = hits.create()
            hit.setCellID(1 | kind << 4 | layer << 7)
            hit.setEnergy(energy)
        frame = podio.Frame()
        frame.put(particles, "MCParticles")
        frame.put(hits, "Hits")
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


def test_layers_that_a_sample_does_not_reach_are_empty() -> None:
    short, long = calo_layers.same_layers([np.ones((2, 1)), np.ones((1, 3))])
    assert short.tolist() == [[1, 0, 0], [1, 0, 0]]
    assert long.tolist() == [[1, 1, 1]]
