"""Does the candidate's geometry build without overlaps, and what did DD4hep make of the values the
problem writes into it? See ``dd4hep_check.md``."""

from __future__ import annotations

import multiprocessing
from collections.abc import Mapping
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool

from k4opt.evaluation import Evaluator, Geometry, Setting

import dd4hep_geometry


class GeometryCheck(Evaluator):
    required = True  # a candidate with overlaps is invalid, not measured
    geometry = Geometry()
    overlaps_in: str
    quantities: Mapping[str, str] = Setting({})
    tolerance: float = Setting(0.01, unit="mm", min=0)
    sampling: int = Setting(200_000, min=1)
    metrics = {"overlaps": "1", "volume_ids_out_of_range": "1"}

    def extra_metrics(self):
        """Each quantity the settings name, in its unit: a study may constrain it."""
        return self.quantities

    def evaluate(self):
        # a new process for each geometry: DD4hep holds one detector per process
        with ProcessPoolExecutor(1, mp_context=multiprocessing.get_context("spawn")) as process:
            job = process.submit(
                dd4hep_geometry.inspect,
                str(self.geometry),
                dict(self.quantities),
                self.overlaps_in,
                self.tolerance,
                self.sampling,
            )
            try:
                values, overlaps, unencodable = job.result()
            except (RuntimeError, BrokenProcessPool) as exc:
                self.fail(str(exc) or "DD4hep crashed while building the geometry")

        measured = {
            "overlaps": len(overlaps),
            "volume_ids_out_of_range": len(unencodable),
            **values,
        }
        problems = []
        if overlaps:
            problems.append(f"{len(overlaps)} overlaps: {'; '.join(overlaps[:5])}")
        if unencodable:
            problems.append(f"volume IDs the readout cannot encode: {'; '.join(unencodable)}")
        if problems:
            self.invalid(f"{self.overlaps_in}: {' / '.join(problems)}", measured)
        return measured
