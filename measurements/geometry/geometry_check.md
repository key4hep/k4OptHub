# Geometry and overlap check

Builds the geometry with DD4hep and looks for overlaps in one subdetector, by the meshes of its
volumes and by random points. A candidate with an overlap, or with a volume ID its readout cannot
encode, is invalid.

## Applicability

Any DD4hep geometry.

## ALLEGRO's plates

`PlateGeometry` checks ALLEGRO's ECAL barrel and also reports what DD4hep made of its plates: their
inclination, their number and their length. A study can limit any of them, the number of plates at
most some number, say.

## Volume IDs

A geometry with more modules than the cell ID encoding holds can be built, but not simulated.
Therefore every volume ID placed in the subdetector must fit its field of the readout's encoding. A
geometry that DD4hep cannot build fails the measurement.
