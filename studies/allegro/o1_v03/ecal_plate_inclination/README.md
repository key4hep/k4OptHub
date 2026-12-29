---
topics: [calorimetry, energy resolution, geometry]
---

# ALLEGRO ECAL barrel: energy resolution vs. absorber inclination

**Status:** technically validated (calibration and the whole chain at the nominal inclination, at
low statistics); the scan is [published](https://k4opt-dashboard.app.cern.ch/?study=9b5f2893-8664-4e0e-b673-c6e2b5b94753),
with five of its six inclinations valid. Its results are not validated as physics.

## Question

The absorber plates and readout electrodes of the ALLEGRO noble-liquid ECAL barrel are inclined
by 50.18° with respect to the radial direction. How does the electromagnetic energy resolution
change for other inclinations?

## What is varied, what is kept fixed

The inclination cannot be changed on its own: the number of plates and the length of the
readout layers along the plate depend on it. The problem
([`ecal_plate_inclination.yaml`](../../../../problems/allegro/o1_v03/ecal_plate_inclination.yaml))
therefore defines a family of designs. These stay the same for every inclination:

- the absorber (1.8 mm Pb + 0.2 mm steel and glue; liquid argon instead of Pb in the first readout
  layer) and the PCB (1.2 mm);
- the inner and outer radius of the calorimeter;
- the 11 readout layers, each the same fraction of the plate length as in ALLEGRO o1_v03.

The LAr gap at the inner radius stays nearly the same: 1.246 mm on each side of the electrode,
within 3 µm per side from 35° to 60° (calculated). It cannot be exact, because the number of plates
is rounded to an even number.

The number of plates follows from the inclination. With it, other quantities change too:

| inclination | plates | plate length | LAr gap at outer radius | depth |
| ---: | ---: | ---: | ---: | ---: |
| 35° | 1964 | 477 mm | 2.01 mm | 21.2 X0 |
| 40° | 1838 | 503 mm | 2.11 mm | 21.4 X0 |
| 45° | 1696 | 534 mm | 2.24 mm | 21.1 X0 |
| 50° | 1542 | 572 mm | 2.42 mm | 20.6 X0 |
| 50.18° (ALLEGRO) | 1536 | 574 mm | 2.42 mm | 20.6 X0 |
| 60° | 1200 | 676 mm | 3.02 mm | 19.3 X0 |

(Built with DD4hep from k4geo 00-24; depth at θ = 90° as the ECAL constructor estimates it
from its layers.)

**Smaller inclinations cannot be simulated with this readout.** Below about 31.4° the ECAL needs
more than 2048 plates, and the readout numbers them in an 11-bit field (`module:11`): at 20°
(2254 plates) and 30° (2078) the plate numbers do not fit, and Geant4 refuses the geometry when
the simulation starts. `geometry.check` reports such a candidate as invalid. Studying them needs
a wider `module` field in k4geo.

**Above about 55° the plates do not fit into the cryostat.** The space between two plates widens with
the inclination, and its outer corners reach further out than the plates: 2.6 mm at 50.18°, 2.9 mm
at 55° and 3.4 mm at 60°, where the liquid-argon bath leaves 3 mm. At 60° `geometry.check` therefore
finds overlaps and the candidate is invalid. Studying larger inclinations needs a larger
`safeMargin` in k4geo.

A larger inclination therefore also means more liquid argon at large radius, less lead (−13%
from 35° to 60°), a thinner calorimeter in radiation lengths, fewer readout channels, and a
sampling fraction that changes more with depth. The study measures the resolution of this
design family; it does not isolate the effect of the angle alone.

At 50.18° the geometry is the production ALLEGRO o1_v03 geometry (same number of plates, gaps
and layer boundaries to 0.04 µm). Away from 50.18° the cell corners are no longer aligned
between layers (the nominal angle is chosen for that).

## What is measured

Single photons from 1 to 150 GeV, uniform in φ and with θ between 85° and 95°.

For each inclination:

1. **Calibration**: the sampling fraction of each layer (active over total deposited energy),
   from half of the events. For this the absorbers and PCB are made sensitive in the simulation.
2. **Energy**: the other half of the events, E_rec = Σ E_active,layer / SF_layer.
3. **Resolution** at each energy: width of the Gaussian core of E_rec/E (iterated ±2σ window).
4. **Fit**: σ/E = √(a²/E + c²), stochastic term a and constant term c.
5. **Uncertainties**: everything (calibration included) repeated on 200 bootstrap resamplings.
   The energies share one calibration, so the fit uses the full covariance of the points.

This is the **simulation-level resolution of the energy deposited in the calorimeter, calibrated
per layer**: no electronic noise, no clustering (all ECAL barrel cells are summed), and no
correction for the energy lost in front of the calorimeter. It is not the resolution of the
ALLEGRO reconstruction.

Each candidate is also checked (`geometry.check`): no overlaps in the ECAL barrel, and every plate
number fits the readout's cell ID; otherwise the candidate is invalid.

## Checks done so far

- **Geometry**: all six inclinations build, and their plate numbers fit the readout. Five have no
  overlaps (TGeo, 10 µm, plus 200k random points per volume). At 60° the liquid argon between the
  plates sticks out of its bath by up to 0.4 mm (see above). TGeo names only 2 of the 1200 volumes
  that do, so just above 55° it could miss such an overlap. Only these angles were checked.
- **Instrumented absorbers**: with sensitive absorbers the detector simulates the same active
  energy (2000 photons at 10 GeV: mean 1.5945 vs 1.5922 GeV, core width 45.7 vs 45.1 MeV,
  KS p = 0.15; 200 photons at 100 GeV: mean 16.41 vs 16.42 GeV). Events are not identical
  one by one: making the absorbers and the PCB sensitive splits them into one volume per layer, which
  changes the Geant4 stepping.
- **Per-layer calibration matters**: at 10 GeV (2000 photons, calibration and measurement on
  separate halves), one sampling fraction for all layers gives σ/E = 3.5%, per-layer sampling
  fractions 2.2%. Showers that start late deposit ~10% more
  active energy, because the sampling fraction grows with depth (0.137 in layer 1 to 0.187 in
  layer 10); per-layer calibration corrects for this.
- **Sampling fractions** depend on energy (layer 10: 0.183 at 10 GeV, 0.193 at 100 GeV) and
  are 1–7% higher than the values in FCC-config's `run_digi_reco.py`, whose derivation is not
  documented. Not adjusted; open question below.
- **Response**: 0.95–0.97 of the photon energy at every energy with the calibration of all
  energies together (the energy lost in front of the calorimeter and leaking out of it is not
  corrected for).
- **Every inclination simulates**: five 50 GeV photons at each of the six angles; every hit's
  plate number is below the geometry's number of plates and within the readout's 11 bits.
- **Evaluators**: tested on toy calorimeters with known resolution. Over 200 toy experiments with
  the scan's energies and numbers of events, a and c are right on average and scatter about 10%
  more than their quoted uncertainties. The layer energies
  agree exactly with an independent extraction of the same files.

## Running

```bash
source setup.sh
k4opt explain  studies/allegro/o1_v03/ecal_plate_inclination/scan.yaml
k4opt optimize studies/allegro/o1_v03/ecal_plate_inclination/scan.yaml --workers 8 --output runs/scan
k4opt study show runs/scan
```

Choose `--workers` by the memory of your machine: a simulation needs up to about 8.5 GB, so 8 workers
need about 70 GB. The scan has 48 simulations (6 inclinations × 8 energies), so more than 48 workers
do not make it faster.

Cost per event with sensitive absorbers: about 0.05 s and 0.08 MB per GeV of photon energy
(e.g. 5 s and 8 MB at 100 GeV), plus about 3 minutes of Geant4 initialization per simulation.
Low energies take longer than this: about 15 minutes for 2000 photons of 1 GeV.
The scan (6 inclinations × 8 energies × 2000 photons) needs about 330 GB of disk. The tasks of the
published scan took 64 hours together: allow 8 to 10 hours with 8 workers.

## Results

The [published scan](https://k4opt-dashboard.app.cern.ch/?study=9b5f2893-8664-4e0e-b673-c6e2b5b94753)
holds the numbers: the stochastic term a and the constant term c at each inclination, from 2000 photons
at each of the eight energies. Half of them calibrate, the other half measure. A new run fires other
photons than these results, so it agrees within the uncertainties, not digit by digit. To read them:

- 50° and 50.18° are almost the same detector. Their results differ by about 1σ in a and 1.5σ in c, so
  read differences of this size between other inclinations with caution.
- a and c are anticorrelated (correlation about −0.5): compare them together.
- The fit at 40° is poor (χ² / ndf = 2.4 for 6 degrees of freedom, p ≈ 0.03).
- The candidate at 60° is invalid. The page still shows numbers for it: do not use them, they come
  from a geometry with overlaps.

The smoke study (`smoke.yaml`: the nominal 50.18°, 100 photons per energy) runs the whole chain in
about 16 minutes on 8 cores and gives, as a check of the workflow and not a measurement:

| | smoke study (100 γ per energy) |
| --- | --- |
| stochastic term a | 8.1 ± 0.5 % √GeV |
| constant term c | 0.2 ± 0.3 % |
| σ/E at 10 / 45.6 / 100 GeV | 2.59 / 1.23 / 0.85 % |
| response | 0.95–0.97 |
| fit χ² / ndf | 1.3 / 6 |

## Open questions for ALLEGRO calorimeter experts

1. Which design family is most relevant: nearly constant inner gap (this study), fixed number of plates,
   or fixed mean sampling fraction?
2. Is scaling all 11 layers with the plate length acceptable, rather than keeping the cell
   corners aligned (which would change the number of layers)?
3. How were the sampling fractions in FCC-config derived (particle, energy, angle)?
4. Is a per-geometry noise model available to study the noise term?
5. Which inclinations are mechanically and electrically realistic (minimum gap, number of
   plates, HV, PCB routing)?
