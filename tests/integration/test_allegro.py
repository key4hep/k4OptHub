"""The measurements on a real detector, through k4opt: ALLEGRO o1_v03 is built and checked by
DD4hep, 300 photons are simulated by ddsim, and their hits read from the EDM4hep files. Needs the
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
    study = ROOT / "tests/integration/allegro_photons.yaml"
    done = subprocess.run(
        ["k4opt", "run", str(study), "--output", str(tmp_path / "run"), "--workers", "3", "--json"],
        capture_output=True, text=True, check=False, cwd=ROOT,
    )  # fmt: skip
    assert done.returncode == 0, done.stdout + done.stderr
    [line] = json.loads(done.stdout)["candidates"]
    assert line["outcome"] == "complete", line["why"]
    metrics = {
        name: found["values"]
        for run in line["measured"].values()
        for name, found in run["metrics"].items()
    }
    assert metrics["overlaps"][0]["value"] == 0
    assert metrics["plates"][0]["value"] == 1536
    # the liquid argon holds about 16% of the energy, and nearly all of the photon's is recorded
    assert 0.14 < metrics["sampling_fraction"][0]["value"] < 0.18
    assert all(0.92 < each["value"] < 1.04 for each in metrics["response"])
