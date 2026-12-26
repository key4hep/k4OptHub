"""k4opt loads every evaluator, and with it its helpers, before a test imports a helper itself:
it refuses a helper imported before it read it (which code runs would not be known)."""

from __future__ import annotations

import sys
from pathlib import Path

from k4opt.hub.checkout import open_hub
from k4opt.hub.evaluators import load_evaluators

ROOT = Path(__file__).resolve().parents[1]

load_evaluators(open_hub(ROOT))
sys.path.insert(0, str(ROOT / "tests" / "unit" / "calorimetry"))  # toys.py
