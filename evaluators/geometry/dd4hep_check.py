"""``geometry.check``: does the candidate's geometry build without overlaps, and what did DD4hep
make of the values the problem writes into it?

Works for any DD4hep geometry. Settings, for ALLEGRO's ECAL barrel::

    overlaps_in: ECalBarrel                                   # the subdetector to check
    quantities: {ECalBarrelNumPlanes: "1", planeLength: mm}   # reported as metrics, in these units

It also checks that every volume ID placed in the subdetector fits the field of its readout's
cell ID encoding (a geometry with more modules than the encoding holds builds, but cannot be
simulated). A geometry with an overlap or such an ID is invalid; one that DD4hep cannot build
fails the evaluation.

``overlaps``, ``volume_ids_out_of_range`` and each of the ``quantities`` (under the name the problem
gives it) are declared metrics: a study may constrain them (``ECalBarrelNumPlanes`` at most some
number, say; with a k4opt that knows ``metrics_for``).
"""

from __future__ import annotations

import multiprocessing
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool

from k4opt.evaluation import EvaluationResult, Evaluator, Measurement, Metric, Setting

import dd4hep_geometry


class GeometryCheck(Evaluator):
    name, version = "geometry.check", "1"
    title = "Geometry and overlap check"
    about = (
        "Builds the geometry with DD4hep and looks for overlaps in one subdetector, by the meshes "
        "of its volumes and by random points. A candidate with an overlap, or with a volume ID its "
        "readout cannot encode, is invalid."
    )
    labels = {"Detector": ["Whole detector"], "Measures": ["Geometry"]}
    required = True  # a candidate with overlaps is invalid, not measured
    settings = {
        "overlaps_in": Setting(
            str, about="The subdetector to check, by its name in the compact file"
        ),
        "quantities": Setting(
            {}, about="Expressions of the geometry to report, each with its unit"
        ),
        "tolerance": Setting(0.01, about="Overlaps up to this are ignored, in mm"),
        "sampling": Setting(200000, about="Random points per volume to look for overlaps with"),
    }
    metrics = {
        ("geometry", "overlaps"): Metric(
            "1", about="Overlaps larger than the tolerance, those of both searches added up"
        ),
        ("geometry", "volume_ids_out_of_range"): Metric(
            "1", about="Fields of the volume ID with a value the readout cannot encode"
        ),
    }

    @classmethod
    def metrics_for(cls, settings):
        """Each quantity the settings name, in its unit: a study may constrain it."""
        return {("geometry", name): unit for name, unit in settings["quantities"].items()}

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
                values, overlaps, unencodable = job.result()
            except (RuntimeError, BrokenProcessPool) as exc:
                self.fail(str(exc) or "DD4hep crashed while building the geometry")

        measurements = [
            Measurement("geometry", "overlaps", len(overlaps), "1"),
            Measurement("geometry", "volume_ids_out_of_range", len(unencodable), "1"),
        ]
        measurements += [
            Measurement("geometry", name, value, quantities[name]) for name, value in values.items()
        ]
        problems = []
        if overlaps:
            problems.append(f"{len(overlaps)} overlaps: {'; '.join(overlaps[:5])}")
        if unencodable:
            problems.append(f"volume IDs the readout cannot encode: {'; '.join(unencodable)}")
        if problems:
            return EvaluationResult.invalid(
                f"{s['overlaps_in']}: {' / '.join(problems)}", measurements
            )
        return EvaluationResult.valid(measurements)
