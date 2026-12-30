---
title: Impact-parameter and momentum resolution of tracks
labels:
  Detector: [Vertex detector, Tracker]
  Technology: [Silicon]
  Events: [Single particles, Muons]
  Measures: [Impact parameter, Momentum resolution]
inputs:
  muons: Single muons at one polar angle and four or more momenta
collections:
  links: Links from the reconstructed tracks to the generated particles
  particles: The generated particles
settings:
  min_tracks: Fewest reconstructed muons per momentum
  bootstrap: Number of resamplings for the uncertainties
metrics:
  impact_parameter_lowest_momentum: Transverse impact-parameter resolution at the lowest momentum
  impact_parameter_highest_momentum: Transverse impact-parameter resolution at the highest momentum
  impact_parameter_constant: The part that stays at high momentum, a in σ(d₀) = a ⊕ b/(p sin^3/2 θ)
  impact_parameter_scattering: The part from multiple scattering, b in σ(d₀) = a ⊕ b/(p sin^3/2 θ)
  impact_parameter_chi2_per_ndf: Chi-square of this fit per degree of freedom; near 1 for a good fit
  momentum_constant: The part from the hit resolution, a in σ(pT)/pT² = a ⊕ b/(p sin^3/2 θ)
  momentum_scattering: The part from multiple scattering, b in σ(pT)/pT² = a ⊕ b/(p sin^3/2 θ)
  momentum_chi2_per_ndf: Chi-square of this fit per degree of freedom; near 1 for a good fit
diagnostics:
  impact_parameter_*: Transverse impact-parameter resolution of this sample
  momentum_*: Relative transverse-momentum resolution of this sample
---
Each momentum gives the width of the central 68% of the transverse impact parameter d₀ and of the
transverse momentum; a fit over the momenta separates the hit resolution from multiple scattering.
Tails, and shifts of the mean, are left out.

## Applicability

Any tracker whose reconstruction links its tracks to the generated particles. The muons must come from
the origin, so that their true d₀ is 0. The formula is a rule of thumb: at low momentum the
innermost layers decide, at high momentum all of them do. Look at the chi-square before you read the
two terms. The resolutions at the lowest and the highest momentum do not depend on the formula.

## Method

1. The track of a muon is the one linked to it; if there are several, the one with the largest weight.
   Its parameters are those at the interaction point.
2. The resolution is half the width of the central 68.3% of the tracks of one momentum, with its uncertainty from
   bootstrap resamplings. For the momentum, the curvature times the true transverse momentum is
   used, relative to its median, so the magnetic field is not needed.
3. Both terms are fitted with least squares to the squared resolution. A term whose square would be
   negative is set to 0, without an uncertainty. The uncertainties of the terms hold if the formula does:
   they do not grow with a large chi-square.

A sample with fewer than `min_tracks` reconstructed muons makes the candidate invalid.
