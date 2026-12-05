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
    import ROOT

    try:
        encoding = detector.sensitiveDetector(subdetector).readout().idSpec()
    except Exception:  # no readout: nothing is encoded
        return []
    ranges = {}
    for name, _ in encoding.fields():
        field = encoding.field(name)
        width = field.width()
        ranges[name] = (
            (-(1 << (width - 1)), (1 << (width - 1)) - 1)
            if field.isSigned()
            else (0, (1 << width) - 1)
        )
    largest = out_of_range(
        detector.detector(subdetector).placement().ptr(),
        ranges,
        ids=lambda node: [
            (str(p.first), int(p.second)) for p in dd4hep.PlacedVolume(node).volIDs()
        ],
        daughters=lambda node: [
            node.GetVolume().GetNode(i) for i in range(node.GetVolume().GetNdaughters())
        ],
        volume=lambda node: ROOT.addressof(node.GetVolume()),
    )
    return [
        f"{name} up to {value}, but the encoding holds {ranges[name][0]}..{ranges[name][1]}"
        for name, value in sorted(largest.items())
    ]


def out_of_range(top, ranges, ids, daughters, volume) -> dict[str, int]:
    """The largest value of each field that leaves its range, among the IDs of ``top`` and of
    every placement below it: ``ids(node)`` gives a placement's ``(field, value)`` pairs,
    ``daughters(node)`` the placements inside it, ``volume(node)`` the identity of the logical
    volume it places. Each logical volume is looked into once: its daughters carry the IDs of
    all its copies. Fields the encoding does not hold are not checked."""
    largest: dict[str, int] = {}

    def check(node) -> None:
        for name, value in ids(node):
            low, high = ranges.get(name, (value, value))
            if not low <= value <= high:
                largest[name] = max(largest.get(name, value), value)

    check(top)
    seen, todo = set(), [top]
    while todo:
        node = todo.pop()
        if volume(node) in seen:
            continue
        seen.add(volume(node))
        for daughter in daughters(node):
            check(daughter)
            todo.append(daughter)
    return largest
