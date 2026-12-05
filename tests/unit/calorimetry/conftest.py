from __future__ import annotations

import sys
from pathlib import Path

from k4opt.evaluation import load_evaluator

EVALUATORS = Path(__file__).resolve().parents[3] / "evaluators" / "calorimetry"

# k4opt loads the evaluators, and with them their helpers, before a test imports a helper itself:
# it refuses a helper that was imported before it read it (which code runs would not be known)
load_evaluator(f"{EVALUATORS / 'energy_resolution.py'}:EnergyResolution")
load_evaluator(f"{EVALUATORS / 'layer_energies.py'}:LayerEnergies")
sys.path.insert(0, str(Path(__file__).resolve().parent))  # toys.py
