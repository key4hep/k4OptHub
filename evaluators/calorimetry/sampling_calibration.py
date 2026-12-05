"""Calibration of a sampling calorimeter to the electromagnetic scale, layer by layer.

The sampling fraction of a layer is the energy deposited in its active material over the energy
deposited in all its material (active and passive), summed over the calibration events:

    SF_l = sum(E_active,l) / sum(E_active,l + E_passive,l)

and the reconstructed energy of an event is the sum over layers of its active energy divided by
the layer's sampling fraction, E_rec = sum_l E_active,l / SF_l. Energy lost before the
calorimeter, between its layers' sensitive parts and behind it is not corrected for.
"""

from __future__ import annotations

import numpy as np


def sampling_fractions(active: np.ndarray, passive: np.ndarray) -> np.ndarray:
    """The sampling fraction of each layer from ``active`` and ``passive`` energies (events x
    layers). Raises ``ValueError`` for a layer that holds no energy in these events, or none in
    its passive material (then the passive material is not read out)."""
    active, passive = np.asarray(active, dtype=float), np.asarray(passive, dtype=float)
    if active.shape != passive.shape or active.ndim != 2:
        raise ValueError(f"active {active.shape} and passive {passive.shape}: events x layers")
    total = (active + passive).sum(axis=0)
    empty = np.flatnonzero(total <= 0)
    if empty.size:
        raise ValueError(f"layer(s) {empty.tolist()} hold no energy in the calibration events")
    unread = np.flatnonzero(passive.sum(axis=0) <= 0)
    if unread.size:
        raise ValueError(
            f"layer(s) {unread.tolist()} recorded no energy in passive material: the passive "
            'material must be sensitive (sensitive="true" in the geometry) to measure its '
            "sampling fraction"
        )
    fractions = active.sum(axis=0) / total
    unusable = np.flatnonzero(~np.isfinite(fractions) | (fractions <= 0))
    if unusable.size:
        raise ValueError(
            f"layer(s) {unusable.tolist()} recorded no energy in their active material: no "
            "sampling fraction to calibrate them with"
        )
    return fractions


def reconstruct(active: np.ndarray, fractions: np.ndarray) -> np.ndarray:
    """The reconstructed energy of each event: its active energy per layer (events x layers)
    over each layer's sampling fraction."""
    return np.asarray(active, dtype=float) @ (1.0 / np.asarray(fractions, dtype=float))
