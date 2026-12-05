"""Build a compact geometry with DD4hep, evaluate expressions in it, and check it for overlaps.

DD4hep holds one detector per process: call :func:`inspect` in a new process for each geometry.
"""

from __future__ import annotations


def inspect(
    compact: str, quantities: dict[str, str], subdetector: str, tolerance: float, sampling: int
) -> tuple[dict[str, float], list[str]]:
    """Build ``compact``; return the value of each expression of ``quantities`` in its unit
    (``{"planeLength": "mm"}``, ``"1"`` for a number) and the overlaps TGeo finds in
    ``subdetector`` within ``tolerance`` (mm), by its volumes' meshes and by ``sampling`` random
    points per volume."""
    import dd4hep
    import ROOT

    ROOT.gErrorIgnoreLevel = ROOT.kWarning
    detector = dd4hep.Detector.getInstance()
    try:
        detector.fromCompact(compact)
    except Exception as exc:  # a C++ exception: give back its message, which pickles
        raise RuntimeError(f"DD4hep could not build {compact}: {exc}") from None

    values = {
        name: float(ROOT.dd4hep._toDouble(name if unit == "1" else f"({name})/{unit}"))
        for name, unit in quantities.items()
    }

    manager = detector.manager()
    manager.SetTopVolume(detector.detector(subdetector).placement().ptr().GetVolume())
    overlaps = []
    for option in ("", f"s{sampling}"):  # meshes, then random points
        manager.ClearOverlaps()
        manager.CheckOverlaps(tolerance / 10.0, option)  # TGeo works in cm
        found = manager.GetListOfOverlaps()
        overlaps += [found.At(i).GetTitle() for i in range(found.GetEntries())]
    return values, overlaps
