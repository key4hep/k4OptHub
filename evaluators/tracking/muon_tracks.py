"""The generated muon of each event and the track the reconstruction made of it."""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

AT_IP = 1  # edm4hep::TrackState::AtIP


@dataclass(frozen=True)
class Muons:
    """The muons of one sample, one entry per event. ``d0`` (mm) and ``omega`` (1/mm) are those of
    the matched track, NaN where there is none."""

    momentum: np.ndarray  # GeV
    theta: np.ndarray  # rad
    d0: np.ndarray
    omega: np.ndarray

    @property
    def found(self) -> np.ndarray:
        return np.isfinite(self.omega)


def read(events) -> Muons:
    """The muons of ``events``, whose collections are ``particles`` and ``links`` (track to
    generated particle). The muon is the first generated particle, as the particle gun writes it.
    If several tracks are linked to it, the one with the largest weight counts."""
    rows = []
    for event in events:
        muon = event.particles[0]
        p = muon.getMomentum()
        momentum = math.sqrt(p.x**2 + p.y**2 + p.z**2)
        links = [link for link in event.links if link.getTo().getObjectID() == muon.getObjectID()]
        d0 = omega = math.nan
        if links:
            track = max(links, key=lambda link: link.getWeight()).getFrom()
            states = [s for s in track.getTrackStates() if s.location == AT_IP]
            if states:
                d0, omega = states[0].D0, states[0].omega
        rows.append((momentum, math.acos(p.z / momentum), d0, omega))
    return Muons(*np.array(rows, float).reshape(-1, 4).T)
