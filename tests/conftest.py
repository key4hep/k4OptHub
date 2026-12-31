"""The helpers of the measurements are imported by their names, as the classes import them. A test
that imports a class itself loads it with k4opt first, which refuses a helper imported before it
read it."""

from __future__ import annotations

import sys
from pathlib import Path

from k4opt.usercode import load_class

ROOT = Path(__file__).resolve().parents[1]

for directory in ("measurements/calorimetry", "measurements/geometry", "tests/unit/calorimetry"):
    sys.path.insert(0, str(ROOT / directory))
for each in (
    "calorimetry/energy_resolution.py:EnergyResolution",
    "geometry/geometry_check.py:PlateGeometry",
):
    load_class(f"{ROOT}/measurements/{each}", "class")
