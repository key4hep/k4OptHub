"""Does the candidate's geometry build without overlaps, and what did DD4hep make of the values the
study writes into it? See ``geometry_check.md``."""

from __future__ import annotations

import multiprocessing
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool
from typing import ClassVar

from k4opt import Geometry, Measurement, Metric, Setting

import dd4hep_geometry


class GeometryCheck(Measurement):
    """Builds the detector with DD4hep and checks one subdetector for overlaps and for volume IDs
    its readout cannot encode. A candidate with either is invalid, and is not simulated."""

    detector = Geometry()
    overlaps_in: str = Setting(text="the subdetector to check")
    tolerance: float = Setting("mm", "the overlap that counts", default="0.01 mm", min="0 mm")
    sampling: int = Setting(text="random points in each volume", default=200_000, min=1)
    overlaps = Metric("1", "overlaps found")
    volume_ids_out_of_range = Metric("1", "volume IDs the readout cannot encode")

    QUANTITIES: ClassVar[dict[str, tuple[str, str]]] = {}
    """Metrics of a subclass, each the value of an expression of the detector in a unit."""

    def measure(self):
        quantities = dict(self.QUANTITIES.values())
        # a new process for each geometry: DD4hep holds one detector per process
        with ProcessPoolExecutor(1, mp_context=multiprocessing.get_context("spawn")) as process:
            job = process.submit(
                dd4hep_geometry.inspect,
                str(self.detector),
                quantities,
                self.overlaps_in,
                self.tolerance,
                self.sampling,
            )
            try:
                values, overlaps, unencodable = job.result()
            except (RuntimeError, BrokenProcessPool) as exc:
                raise RuntimeError(
                    str(exc) or "DD4hep crashed while building the geometry"
                ) from None
        problems = []
        if overlaps:
            problems.append(f"{len(overlaps)} overlaps: {'; '.join(overlaps[:5])}")
        if unencodable:
            problems.append(f"volume IDs the readout cannot encode: {'; '.join(unencodable)}")
        if problems:
            self.invalid(f"{self.overlaps_in}: {' / '.join(problems)}")
        found = {name: values[expression] for name, (expression, _) in self.QUANTITIES.items()}
        return {"overlaps": 0, "volume_ids_out_of_range": 0, **found}


class PlateGeometry(GeometryCheck):
    """The same for the ECAL barrel of ALLEGRO, with what DD4hep made of its inclined plates."""

    overlaps_in: str = Setting(text="the subdetector to check", default="ECalBarrel")
    inclination = Metric("deg", "the inclination of the plates")
    plates = Metric("1", "the number of plates")
    plate_length = Metric("mm", "the length of a plate")

    QUANTITIES = {
        "inclination": ("InclinationAngle", "deg"),
        "plates": ("ECalBarrelNumPlanes", "1"),
        "plate_length": ("planeLength", "mm"),
    }
