"""The evaluators on a real detector, through k4opt: ALLEGRO o1_v03 is built and checked by
DD4hep, 300 photons are simulated by ddsim, and their hits read from the EDM4hep file. Needs the
Key4hep stack (a few minutes, most of it Geant4's start)."""

from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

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

    resolution = summary["evaluations"]["calo.energy_resolution"]
    metrics = {m["metric"]: m["value"] for m in resolution["measurements"]}
    # the liquid argon holds about 16% of the energy, and nearly all of the photon's is recorded
    assert 0.14 < metrics["sampling_fraction"] < 0.18
    for energy in ("1gev", "2gev", "5gev"):
        assert 0.92 < metrics[f"response_{energy}"] < 1.04
