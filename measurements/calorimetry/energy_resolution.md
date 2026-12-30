# Calorimeter energy resolution

Half of the events calibrate the calorimeter layer by layer with its sampling fractions, the other
half are measured. Electronic noise and clustering are left out, and energy lost before,
between or behind the layers is not corrected for.

## Applicability

Layered sampling calorimeters whose readout records the passive material too, in the same hit
collection as the active material, with the layer and whether a hit is active in the cell ID: the
calibration is the sampling fraction of each layer, which needs the passive deposits. In Key4hep
today, these are the noble-liquid calorimeters of ALLEGRO once their absorbers are made sensitive;
not CLD's silicon-tungsten ECAL, IDEA's dual-readout calorimeter or crystals.

All cells of the collection are summed, so it measures single particles well inside one calorimeter,
not near a boundary to another one. The calibration is valid only for the candidate it was made on.

## Method

It reads the simulated hits of one particle at several energies, one sample per energy. How the cell
IDs are encoded is read from the simulation's file, and the layers go up to the outermost one hit in
any sample.

1. **Calibration**, on the even-numbered events of the samples whose energy is in
   `calibration_energies`: the sampling fraction SF of each layer. The outermost layers that hold less
   than 0.1% of the energy are calibrated together with the layer before them.
2. **Reconstruction**, of the odd-numbered events of every sample: the active energy of each layer
   divided by its SF, summed over the layers. Calibration and measurement never share an event; the
   true energy is used only to label each sample.
3. **Resolution** at each energy: the width of the Gaussian core of reconstructed over true energy,
   divided by its mean, the response.
4. **Fit** of σ/E = √(a²/E + c²) to the resolutions.
5. **Uncertainties**: everything above, the calibration included, is repeated on `bootstrap`
   resamplings of the events, and the spread of each result is its uncertainty. The energies share one
   calibration, so their resolutions are correlated: the fit takes their full covariance from the
   bootstrap, and its χ² is that of the correlated points.

## When there is no result

- Fewer than three energies refuses the study before anything is simulated.
- It is inconclusive if a sample has too few events in a half, if no energy is recorded in the
  passive material, or if the Gaussian core, the fit or more than 10% of the resamplings fail.
- It fails if one of the `calibration_energies` is no sample's energy, if two samples have the same
  energy or the events of one do not, if a file lacks the collections or the encoding of its cell IDs,
  or has an event without exactly one generated particle.

A fitted term at its bound of 0 is a result: the data do not resolve it. For the constant term,
`constant_term_upper_limit` is its one-sided 95% upper limit, from the resamplings; it is the number
to quote where c is not resolved.

`k4opt describe measurements/calorimetry/energy_resolution.py:EnergyResolution` lists its settings
and metrics.
