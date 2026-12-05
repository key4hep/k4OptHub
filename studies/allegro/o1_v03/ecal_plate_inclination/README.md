# ALLEGRO ECAL barrel: energy resolution vs. absorber inclination

**Status:** geometry and calibration checked; full scan not yet run.

## Question

The absorber plates and readout electrodes of the ALLEGRO noble-liquid ECAL barrel are inclined
by 50.18° with respect to the radial direction. How does the electromagnetic energy resolution
change for other inclinations?

The 2017 FCC-hh studies found the resolution to improve with the inclination between 20° and 60°
(table below). This study asks the same question for ALLEGRO with the current Key4hep software.

## What is varied, what is kept fixed

The inclination cannot be changed on its own: the number of plates and the length of the
readout layers along the plate depend on it. The problem
([`ecal_plate_inclination.yaml`](../../../../problems/allegro/o1_v03/ecal_plate_inclination.yaml))
therefore defines a family of designs. For every inclination it keeps fixed:

- the LAr gap at the inner radius (1.246 mm), the absorber (1.8 mm Pb + 0.2 mm steel and glue)
  and the PCB (1.2 mm);
- the inner and outer radius of the calorimeter;
- the 11 readout layers, each the same fraction of the plate length as in ALLEGRO o1_v03.

The number of plates follows from the inclination. With it, other quantities change too:

| inclination | plates | plate length | LAr gap at outer radius | depth |
| ---: | ---: | ---: | ---: | ---: |
| 20° | 2254 | 427 mm | 1.84 mm | 22.7 X0 |
| 30° | 2078 | 457 mm | 1.94 mm | 21.9 X0 |
| 40° | 1838 | 503 mm | 2.11 mm | 21.4 X0 |
| 50° | 1542 | 572 mm | 2.42 mm | 20.6 X0 |
| 50.18° (ALLEGRO) | 1536 | 574 mm | 2.42 mm | 20.6 X0 |
| 60° | 1200 | 676 mm | 3.02 mm | 19.3 X0 |

(Built with DD4hep from k4geo 00-24; depth at θ = 90° from the ECAL constructor.)

A larger inclination therefore also means more liquid argon at large radius, less lead (−16%
from 20° to 60°), a thinner calorimeter in radiation lengths, fewer readout channels, and a
sampling fraction that changes more with depth. The study measures the resolution of this
design family; it does not isolate the effect of the angle alone.

At 50.18° the geometry is the production ALLEGRO o1_v03 geometry (same number of plates, gaps
and layer boundaries to 0.04 µm). Away from 50.18° the cell corners are no longer aligned
between layers (the nominal angle is chosen for that).

## What is measured

Single photons from 1 to 150 GeV, uniform in φ and with θ between 85° and 95°
([samples](../../../../samples/photons/barrel_energy_grid.yaml)).

For each inclination:

1. **Calibration**: the sampling fraction of each layer (active over total deposited energy),
   from half of the events. For this the absorbers and PCB are made sensitive in the simulation.
2. **Energy**: the other half of the events, E_rec = Σ E_active,layer / SF_layer.
3. **Resolution** at each energy: width of the Gaussian core of E_rec/E (iterated ±2σ window).
4. **Fit**: σ/E = √(a²/E + c²), stochastic term a and constant term c.
5. **Uncertainties**: everything (calibration included) repeated on 200 bootstrap resamplings.

This is the **simulation-level resolution of the energy deposited in the calorimeter, calibrated
per layer**: no electronic noise, no clustering (all ECAL barrel cells are summed), and no
correction for the energy lost in front of the calorimeter. It is not the resolution of the
ALLEGRO reconstruction.

Each candidate is also checked for overlaps in the ECAL barrel (`geometry.check`), which makes
the candidate invalid if one is found.

## Checks done so far

- **Geometry**: all six inclinations build and have no overlaps (TGeo, 10 µm, plus 200k random
  points per volume). Only these six angles were checked; other angles may build but have not
  been looked at.
- **Instrumented absorbers**: with sensitive absorbers the detector simulates the same active
  energy (2000 photons at 10 GeV: mean 1.5945 vs 1.5922 GeV, core width 45.7 vs 45.1 MeV,
  KS p = 0.15; 200 photons at 100 GeV: mean 16.41 vs 16.42 GeV). Events are not identical
  one by one: making the absorbers sensitive splits the PCB into one volume per layer, which
  changes the Geant4 stepping.
- **Per-layer calibration matters**: at 10 GeV, one sampling fraction for all layers gives
  σ/E = 3.5%, per-layer sampling fractions 2.3%. Showers that start late deposit ~10% more
  active energy, because the sampling fraction grows with depth (0.137 in layer 1 to 0.187 in
  layer 10); per-layer calibration corrects for this.
- **Sampling fractions** depend on energy (layer 10: 0.183 at 10 GeV, 0.193 at 100 GeV) and
  are 1–7% higher than the values in FCC-config's `run_digi_reco.py`, whose derivation is not
  documented. Not adjusted; open question below.
- **Response**: about 0.90 at 10 GeV (energy lost in front of the calorimeter and leakage; not
  corrected).
- **Evaluators**: tested on toy calorimeters with known resolution; over 40 toy experiments the
  quoted uncertainties of a and c cover the true values (pull width ≈ 1). The layer energies
  agree exactly with an independent extraction of the same files.

## Historical reference

A. Zaborowska et al., *Update on calorimetry*, FCC-hh detector meeting, 5 July 2017
([slides](https://indico.cern.ch/event/650511/contributions/2653409/)), slide 6: electrons, 4 T,
20–1250 GeV, per-layer sampling fractions (8 layers) and an upstream-material correction.

| inclination | a [% √GeV] | c [%] |
| ---: | ---: | ---: |
| 20° | 8.25 ± 0.11 | 0.68 ± 0.01 |
| 30° | 7.64 ± 0.11 | 0.73 ± 0.01 |
| 40° | 7.20 ± 0.10 | 0.66 ± 0.01 |
| 50° | 7.00 ± 0.10 | 0.60 ± 0.01 |
| 60° | 6.76 ± 0.10 | 0.62 ± 0.01 |

The FCC-hh calorimeter differs from ALLEGRO (inner radius 1.92 m, 65 cm deep, 1.4 mm Pb,
8 layers, electrons in 4 T), and the slide's sketches suggest that the number of plates also
changed with the angle. These numbers are a qualitative reference, not an expectation for
ALLEGRO. The FCC-hh calorimeter paper ([arXiv:1912.09962](https://arxiv.org/abs/1912.09962))
later states that the larger inclination lowered the constant term and left the sampling term
unchanged.

## Running

```bash
source setup.sh
k4opt explain  studies/allegro/o1_v03/ecal_plate_inclination/scan.yaml
k4opt optimize studies/allegro/o1_v03/ecal_plate_inclination/scan.yaml --workers 48 --output runs/scan
k4opt study show runs/scan
```

Cost per event with sensitive absorbers: about 0.05 s and 0.08 MB per GeV of photon energy
(e.g. 5 s and 8 MB at 100 GeV), plus about 3 minutes of Geant4 initialization per simulation.
The scan (6 inclinations × 8 energies × 2000 photons) needs about 120 CPU hours and 330 GB.

## Results

Not yet available.

## Open questions for ALLEGRO calorimeter experts

1. Which design family is most relevant: fixed inner gap (this study), fixed number of plates,
   or fixed mean sampling fraction?
2. Is scaling all 11 layers with the plate length acceptable, rather than keeping the cell
   corners aligned (which would change the number of layers)?
3. How were the sampling fractions in FCC-config derived (particle, energy, angle)?
4. Is a per-geometry noise model available to study the noise term?
5. Which inclinations are mechanically and electrically realistic (minimum gap, number of
   plates, HV, PCB routing)?
