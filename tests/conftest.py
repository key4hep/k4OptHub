"""k4opt loads every evaluator, and with it its helpers, before a test imports a helper itself:
it refuses a helper imported before it read it (which code runs would not be known)."""

from __future__ import annotations

import sys
from pathlib import Path

from k4opt.evaluation import load_evaluator

ROOT = Path(__file__).resolve().parents[1]

for reference in (
    "evaluators/calorimetry/energy_resolution.py:EnergyResolution",
    "evaluators/calorimetry/layer_energies.py:LayerEnergies",
    "evaluators/geometry/dd4hep_check.py:GeometryCheck",
):
    load_evaluator(str(ROOT / reference))
sys.path.insert(0, str(ROOT / "tests" / "unit" / "calorimetry"))  # toys.py
