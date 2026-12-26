"""The evaluators on a real detector, through k4opt: ALLEGRO o1_v03 is built and checked by
DD4hep, five photons are simulated by ddsim, and their hits read from the EDM4hep file. Needs the
Key4hep stack (a few minutes, most of it Geant4's start)."""

from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import numpy as np
import pytest

pytestmark = [
    pytest.mark.stack,
    pytest.mark.skipif(not os.environ.get("K4GEO"), reason="needs the Key4hep stack ($K4GEO)"),
]

ROOT = Path(__file__).resolve().parents[2]


def test_allegro_photons_are_measured(tmp_path: Path) -> None:
    study = ROOT / "tests/integration/allegro_photons_study.yaml"
    run = tmp_path / "run"
    done = subprocess.run(
        ["k4opt", "evaluate", str(study), "--output", str(run)],
        capture_output=True, text=True, check=False,
    )  # fmt: skip
    assert done.returncode == 0, done.stdout + done.stderr
    summary = json.loads((run / "summary.json").read_text())
    assert summary["status"] == "valid", summary

    geometry = summary["evaluations"]["geometry.check"]
    metrics = {m["metric"]: m["value"] for m in geometry["measurements"]}
    assert metrics == {"overlaps": 0, "volume_ids_out_of_range": 0, "ECalBarrelNumPlanes": 1536}

    layers = np.load(next(run.rglob("layers.npz")))
    events, reached = layers["active"].shape
    assert events == 5
    assert 1 < reached <= 11
    assert np.all(layers["energy"] == pytest.approx(10.0))
    # as ALLEGRO is (absorbers not read out): energy in the LAr only, about 16% of the photon's
    assert not layers["passive"].any()
    assert 0.10 < layers["active"].sum(axis=1).mean() / 10.0 < 0.20
