"""``geometry.check``: does the candidate's geometry build without overlaps, and what did DD4hep
make of the values the problem writes into it?

Works for any DD4hep geometry. Settings, for ALLEGRO's ECAL barrel::

    overlaps_in: ECalBarrel                                   # the subdetector to check
    quantities: {ECalBarrelNumPlanes: "1", planeLength: mm}   # reported as metrics, in these units

A geometry with an overlap is invalid; one that DD4hep cannot build fails the evaluation.
"""

from __future__ import annotations

import multiprocessing
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool

from k4opt.evaluation import EvaluationResult, Evaluator, Measurement

import dd4hep_geometry


class GeometryCheck(Evaluator):
    name, version = "geometry.check", "1"
    settings = {"overlaps_in": str, "quantities": {}, "tolerance": 0.01, "sampling": 200000}
    metrics = {("geometry", "overlaps"): "1"}

    def evaluate(self, request):
        s = request.settings
        quantities = dict(s["quantities"])
        # a new process for each geometry: DD4hep holds one detector per process
        with ProcessPoolExecutor(1, mp_context=multiprocessing.get_context("spawn")) as process:
            job = process.submit(
                dd4hep_geometry.inspect,
                str(request.inputs["geometry"]),
                quantities,
                s["overlaps_in"],
                s["tolerance"],
                s["sampling"],
            )
            try:
                values, overlaps = job.result()
            except (RuntimeError, BrokenProcessPool) as exc:
                self.fail(str(exc) or "DD4hep crashed while building the geometry")

        measurements = [Measurement("geometry", "overlaps", len(overlaps), "1")]
        measurements += [
            Measurement("geometry", name, value, quantities[name]) for name, value in values.items()
        ]
        if overlaps:
            return EvaluationResult.invalid(
                f"{len(overlaps)} overlaps in {s['overlaps_in']}: {'; '.join(overlaps[:5])}",
                measurements,
            )
        return EvaluationResult.valid(measurements)
