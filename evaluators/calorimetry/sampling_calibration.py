"""Calibration of a sampling calorimeter to the electromagnetic scale, layer by layer.

The sampling fraction of a layer is the energy deposited in its active material over the energy
deposited in all its material (active and passive), summed over the calibration events:

    SF_l = sum(E_active,l) / sum(E_active,l + E_passive,l)

and the reconstructed energy of an event is the sum over layers of its active energy divided by
the layer's sampling fraction, E_rec = sum_l E_active,l / SF_l. Energy lost before the
calorimeter, between its layers' sensitive parts and behind it is not corrected for.

Only a few showers reach the outermost layers of a deep calorimeter, too few to calibrate them each
on its own: those that hold less than ``LEAST`` of the energy are calibrated together with the
layer before them (``layer_groups``). Which layers are joined is decided once from all calibration
events, not for each bootstrap resampling. In toy calorimeters whose outermost layer holds about
``LEAST`` of the energy, joining it or not changes a and c by less than 0.1 of their uncertainty on
average (up to about 1 in single experiments), and their scatter stays the same.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

LEAST = 1e-3
"""The share of the deposited energy that the last layer calibrated on its own holds, at least."""


def layer_groups(energy: np.ndarray, reached: np.ndarray) -> list[list[int]]:
    """The layers calibrated together, from the inside out, for the ``energy`` each layer holds in
    the calibration events: each on its own, but the outermost ones joined until they hold
    :data:`LEAST` of it. ``reached`` says which layers hold energy in any event: one that holds none
    is left out, such as layer 0 of a calorimeter that counts from 1."""
    groups = [[int(layer)] for layer in np.flatnonzero(reached)]
    while len(groups) > 1 and energy[groups[-1]].sum() < LEAST * energy.sum():
        outermost = groups.pop()
        groups[-1] += outermost
    return groups


def joined(energies: np.ndarray, groups: list[list[int]]) -> np.ndarray:
    """``energies`` (events x layers) summed over the layers of each of ``groups``."""
    return np.stack([energies[:, group].sum(axis=1) for group in groups], axis=1)


def sampling_fractions(
    active: np.ndarray, passive: np.ndarray, names: Sequence[object] | None = None
) -> np.ndarray:
    """The sampling fraction of each layer from ``active`` and ``passive`` energies (events x
    layers), which messages call by ``names`` (by default their numbers from 0). Raises
    ``ValueError`` for a layer that holds no energy in these events, or none in its passive
    material (then the passive material is not read out)."""
    active, passive = np.asarray(active, dtype=float), np.asarray(passive, dtype=float)
    if active.shape != passive.shape or active.ndim != 2:
        raise ValueError(f"active {active.shape} and passive {passive.shape}: events x layers")
    names = list(range(active.shape[1])) if names is None else list(names)

    def named(layers: np.ndarray) -> str:
        return ", ".join(str(names[layer]) for layer in layers)

    total = (active + passive).sum(axis=0)
    empty = np.flatnonzero(total <= 0)
    if empty.size:
        raise ValueError(f"layer(s) {named(empty)} hold no energy in the calibration events")
    unread = np.flatnonzero(passive.sum(axis=0) <= 0)
    if unread.size:
        raise ValueError(
            f"layer(s) {named(unread)} recorded no energy in passive material: the passive "
            'material must be sensitive (sensitive="true" in the geometry) to measure its '
            "sampling fraction"
        )
    fractions = active.sum(axis=0) / total
    unusable = np.flatnonzero(~np.isfinite(fractions) | (fractions <= 0))
    if unusable.size:
        raise ValueError(
            f"layer(s) {named(unusable)} recorded no energy in their active material: no "
            "sampling fraction to calibrate them with"
        )
    return fractions


def reconstruct(active: np.ndarray, fractions: np.ndarray) -> np.ndarray:
    """The reconstructed energy of each event: its active energy per layer (events x layers)
    over each layer's sampling fraction."""
    return np.asarray(active, dtype=float) @ (1.0 / np.asarray(fractions, dtype=float))
