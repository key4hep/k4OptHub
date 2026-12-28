---
title: Calorimeter energy resolution
labels:
  Detector: [ECAL]
  Technology: [Noble liquid]
  Events: [Single particles]
  Measures: [Energy resolution]
inputs:
  energies: One particle at three or more energies
collections:
  hits: The simulated hits of the calorimeter
  particles: The generated particles
settings:
  layer_field: Field of the cell ID that counts the layers
  active_field: Field of the cell ID that tells active from passive
  active_value: What that field is in the active material
  calibration_energies: Sample energies to calibrate with; none for all
  reference_energies: Energies to report the fitted resolution at
  window: Half width of the Gaussian core, in standard deviations
  bootstrap: Number of resamplings for the uncertainties
  min_events: Fewest events per sample, in each half
metrics:
  stochastic_term: The part that falls with energy, a in σ/E = √(a²/E + c²)
  constant_term: The part that stays at high energy, c in σ/E = √(a²/E + c²)
  stochastic_constant_correlation: Correlation of the uncertainties of the stochastic and the constant term
  fit_chi2_per_ndf: Chi-square of the fit per degree of freedom; near 1 for a good fit
  sampling_fraction: Share of the energy deposited in the calorimeter that is in active material, in the calibration events
  linearity: Largest relative deviation of the response at one energy from the mean response
  resolution_at_*: Energy resolution σ/E at this energy, from the fit
diagnostics:
  constant_term_upper_limit: One-sided 95% upper limit, where the fit puts the constant term at 0
  measured_resolution_*: Energy resolution σ/E measured at this energy
  response_*: Mean reconstructed over true energy, at this energy
artifacts:
  summary: Every energy point with its distribution, the sampling fractions, the fit and the bootstrap, as JSON
---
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

- Fewer than three energies, or a sample of too few events, rejects the candidate before anything is
  simulated.
- The evaluation is invalid if one of the `calibration_energies` is no sample's energy, if two samples
  have the same energy or the events of one do not, if no energy is recorded in the passive material,
  or if the Gaussian core, the fit or more than 10% of the resamplings fail.
- It fails if a file lacks the collections or the encoding of its cell IDs, holds another number of
  events than simulated, or has an event without exactly one generated particle.

A fitted term at its bound of 0 is a valid result: the data do not resolve it. For the constant term,
the upper limit is reported with it.
