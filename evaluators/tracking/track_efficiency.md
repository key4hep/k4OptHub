---
title: Tracking efficiency for muons
labels:
  Detector: [Vertex detector, Tracker]
  Events: [Single particles, Muons]
  Measures: [Tracking efficiency]
inputs:
  muons: Single muons, any number of momenta and angles
collections:
  links: Links from the reconstructed tracks to the generated particles
  particles: The generated particles
metrics:
  efficiency: Share of all generated muons with a track linked to them
  lowest_efficiency: The same for the sample where it is lowest
diagnostics:
  efficiency_*: Share of the generated muons of this sample with a track
---
Counts the generated muons that a reconstructed track is linked to, over all samples and for each of
them. How good the track is does not matter.

## Applicability

Any tracker whose reconstruction links its tracks to the generated particles.

## Reading the lowest efficiency

It is the lowest of many measured values, so with few events it lies below the true lowest one. Compare
candidates only if they have the same samples and numbers of events.
