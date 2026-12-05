"""Toy calorimeter events with a known answer: a fixed longitudinal profile, known sampling
fractions per layer, and E_rec/E Gaussian with a known width sqrt(a^2/E + c^2)."""

from __future__ import annotations

from pathlib import Path

import numpy as np

SF = np.array([0.38, 0.135, 0.143, 0.148, 0.153, 0.157, 0.161, 0.164, 0.168, 0.171, 0.173])
PROFILE = np.array([0.01, 0.05, 0.10, 0.14, 0.15, 0.14, 0.12, 0.10, 0.08, 0.06, 0.05])


def events(energy: float, n: int, a: float, c: float, rng: np.random.Generator) -> dict:
    """``n`` events of ``energy`` GeV whose E_rec/E, calibrated with :data:`SF`, has the width
    sqrt(a^2/E + c^2) and mean 1."""
    width = np.sqrt(a**2 / energy + c**2)
    scale = rng.normal(1.0, width, n)
    deposit = energy * PROFILE * 0.97  # what the layers hold in all their material
    active = np.outer(scale, SF * deposit)
    passive = deposit - SF * deposit
    passive = np.broadcast_to(passive, active.shape).copy()
    # the true response of E_rec = sum active / SF is 0.97 * scale: keep the mean at 1
    active /= 0.97
    passive /= 0.97
    return {
        "active": active,
        "passive": passive,
        "energy": np.full(n, energy),
        "theta": np.full(n, np.pi / 2),
        "phi": rng.uniform(-np.pi, np.pi, n),
    }


def write(path: Path, data: dict) -> Path:
    np.savez(path, **data)
    return path
