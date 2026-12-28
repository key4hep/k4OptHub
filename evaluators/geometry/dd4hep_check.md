---
title: Geometry and overlap check
labels:
  Detector: [Whole detector]
  Measures: [Geometry]
settings:
  overlaps_in: The subdetector to check, by its name in the compact file
  quantities: Expressions of the geometry to report, each with its unit
  tolerance: Overlaps up to this are ignored
  sampling: Random points per volume to look for overlaps with
metrics:
  overlaps: Overlaps larger than the tolerance, those of both searches added up
  volume_ids_out_of_range: Fields of the volume ID with a value the readout cannot encode
---
Builds the geometry with DD4hep and looks for overlaps in one subdetector, by the meshes of its
volumes and by random points. A candidate with an overlap, or with a volume ID its readout cannot
encode, is invalid.

## Applicability

Any DD4hep geometry. For ALLEGRO's ECAL barrel, the settings are:

```yaml
overlaps_in: ECalBarrel
quantities: {ECalBarrelNumPlanes: "1", planeLength: mm}
```

Each of the `quantities` is a metric under the name the problem gives it, so a study can limit it:
`ECalBarrelNumPlanes` at most some number, say.

## Volume IDs

A geometry with more modules than the cell ID encoding holds can be built, but not simulated.
Therefore every volume ID placed in the subdetector must fit its field of the readout's encoding. A
geometry that DD4hep cannot build fails the evaluation.
