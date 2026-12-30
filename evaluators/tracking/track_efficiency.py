"""The share of generated muons that the reconstruction finds. ``track_efficiency.md`` says how."""

from __future__ import annotations

import muon_tracks
import numpy as np
from k4opt.evaluation import Collection, Efficiency, Evaluator, Events, Result


class TrackEfficiency(Evaluator):
    muons = Events(
        "reconstruction",
        many=True,
        links="Link<Track,MCParticle>",
        particles=Collection("MCParticle", default="MCParticles"),
    )
    metrics = {"efficiency": "1", "lowest_efficiency": "1"}

    def evaluate(self):
        found = {sample.name: muon_tracks.read(sample).found for sample in self.muons}
        empty = [name for name, tracks in found.items() if not len(tracks)]
        if empty:
            self.invalid(f"no events in {', '.join(empty)}")
        lowest = min(found.values(), key=np.mean)
        return Result(
            {
                "efficiency": Efficiency(np.concatenate(list(found.values()))),
                "lowest_efficiency": Efficiency(lowest),
            },
            diagnostics={f"efficiency_{name}": Efficiency(t) for name, t in found.items()},
        )
