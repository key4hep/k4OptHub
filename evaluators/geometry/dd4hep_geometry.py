"""Build a compact geometry with DD4hep, evaluate expressions in it, and check it for overlaps.

DD4hep holds one detector per process: call :func:`inspect` in a new process for each geometry.
"""

from __future__ import annotations


def inspect(
    compact: str, quantities: dict[str, str], subdetector: str, tolerance: float, sampling: int
) -> tuple[dict[str, float], list[str], list[str]]:
    """Build ``compact``; return the value of each expression of ``quantities`` in its unit
    (``{"planeLength": "mm"}``, ``"1"`` for a number), the overlaps TGeo finds in
    ``subdetector`` within ``tolerance`` (mm), by its volumes' meshes and by ``sampling`` random
    points per volume, and the volume IDs of ``subdetector`` that its readout's cell ID encoding
    cannot hold (each field, with the largest value placed and the largest it holds)."""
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
    return values, overlaps, unencodable(detector, subdetector)


def unencodable(detector, subdetector: str) -> list[str]:
    """The fields of the volume IDs placed in ``subdetector`` with a value outside what the
    field of its readout's ID encoding holds: such a geometry builds, but its hits cannot be
    told apart (Geant4 refuses it when the simulation starts)."""
    import dd4hep

    try:
        encoding = detector.sensitiveDetector(subdetector).readout().idSpec()
    except Exception:  # no readout: nothing is encoded
        return []
    ranges = {}
    for name, _ in encoding.fields():
        field = encoding.field(name)
        width = field.width()
        signed = field.isSigned()
        ranges[name] = (
            (-(1 << (width - 1)), (1 << (width - 1)) - 1) if signed else (0, (1 << width) - 1)
        )
    largest: dict[str, int] = {}
    seen, todo = set(), [detector.detector(subdetector).placement().ptr()]
    while todo:  # each logical volume once: its daughters carry the IDs of all its copies
        volume = todo.pop().GetVolume()
        if volume.GetName() in seen:
            continue
        seen.add(volume.GetName())
        for i in range(volume.GetNdaughters()):
            node = volume.GetNode(i)
            for pair in dd4hep.PlacedVolume(node).volIDs():
                name, value = str(pair.first), int(pair.second)
                low, high = ranges.get(name, (value, value))
                if not low <= value <= high:
                    largest[name] = max(largest.get(name, value), value)
            todo.append(node)
    return [
        f"{name} up to {value}, but the encoding holds {ranges[name][0]}..{ranges[name][1]}"
        for name, value in sorted(largest.items())
    ]
