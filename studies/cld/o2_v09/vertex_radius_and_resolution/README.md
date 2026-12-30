---
topics: [tracking, vertex detector, impact parameter]
---

# CLD vertex detector: impact parameter vs. radius and pixel resolution

**Status:** technically validated: the whole scan has run, and all twelve candidates are valid. It is
not published, and its results are not validated as physics.

## Question

The innermost layer of the CLD vertex detector sits at 13 mm, just outside the beam pipe, and its pixels
measure a hit to 3 µm. How much impact-parameter resolution is lost if the layer has to move
outwards, or if the pixels are less precise? Does the loss depend on the momentum of the track, and do
the momentum resolution and the tracking efficiency suffer too?

## What is varied, what is kept fixed

| parameter | values |
| --- | --- |
| radius of the innermost vertex layer | 13 mm (CLD), 15, 17 and 20 mm |
| resolution of the vertex pixels | 3 µm (CLD), 5 and 7 µm |

The problem
([`vertex_tracking.yaml`](../../../../problems/cld/o2_v09/vertex_tracking.yaml)) defines what moves with
the radius:

- The innermost layer is a double layer, and both of its sides move together.
- It keeps its 16 ladders, their length and their thickness. The ladders become wider in proportion to
  the radius, so they cover the same share of the circumference.
- The beam pipe, the two outer double layers and the disks stay where they are in CLD o2_v09.

There is no room for the layer below 13 mm: the beam pipe is in the way.

The resolution is the same in both directions and in all vertex layers, disks included. It is a
number that smears the hits; the size of the pixels, the thickness of the sensor and the noise do not
change with it. In a real detector, a coarser pixel would often come with less power and less
material, which this scan does not take into account.

## What is measured

Single muons from the interaction point with 1, 2, 5, 10, 20, 50 and 100 GeV, at 89° and at 30°, uniform
in φ: 1000 of each. They are simulated with ddsim and reconstructed with the tracking of CLDConfig.

- **Impact parameter:** half the width of the central 68% of the transverse impact parameter d₀, at each
  momentum. The scan compares the values at 1 GeV, where multiple scattering decides, and at 100 GeV,
  where the hits do, both at 89°.
- **Momentum:** the same for the transverse momentum.
- **Efficiency:** the share of the muons that have a reconstructed track.
- **Fit:** σ(d₀) = a ⊕ b/(p sin^3/2 θ) over the momenta, and the same form for the momentum, with their
  chi-squares.
- **Geometry:** no overlaps in the vertex barrel; otherwise the candidate is invalid.

## Checks done so far

- **Geometry**: none of the four radii has an overlap in the vertex barrel (TGeo, 10 µm, plus 200k random
  points per volume).
- **The resolution reaches the hits**: at 100 GeV, where hardly anything else matters, the impact
  parameter follows it (1.7, 2.8 and 3.7 µm for 3, 5 and 7 µm at 13 mm).
- **Same muons everywhere**: a sample has the same muons in every candidate, so differences between
  candidates are not due to the choice of muons.
- **Evaluators**: tested on toy tracks with a known resolution, with tails, with several tracks for one
  muon, and with lost tracks.

## Running

```bash
source setup.sh
k4opt explain  studies/cld/o2_v09/vertex_radius_and_resolution/scan.yaml
k4opt optimize studies/cld/o2_v09/vertex_radius_and_resolution/scan.yaml --workers 16 --output runs/vertex
k4opt study show runs/vertex
```

The scan has 56 simulations (4 radii × 14 samples) and 168 reconstructions. It took 28 minutes with 32
workers and needs 2 GB of disk.

## Results

To read them:

- **Do not use the two terms of the fit as the answer.** The formula does not describe these tracks: its
  chi-square per degree of freedom is between 8 and 46, and around 10 GeV the measured impact-parameter
  resolution is up to 48% worse than the fitted curve. Compare the resolution at each momentum; the page
  of a candidate lists all of them.
- At 1 GeV the radius matters more, at 100 GeV the resolution of the pixels.
- At 100 GeV and 89° the radius makes no difference within the uncertainties, which are about 3% of each
  value.
- Every muon has a track in every candidate, so the efficiency says nothing about the choice. Single
  muons without background are too easy for that question.
- At 30° the momentum resolution does not follow the formula at all: the term of the hits comes out as 0.

## Open questions for tracking experts

1. Should the thickness of the ladders change with their radius or with the pixels?
2. Which background has to be added before the efficiency and the pattern recognition say something about
   the radius? The beam-induced background is what limits the radius in the first place.
3. Which physics quantity should decide between the candidates: the tagging of b and c jets, or the
   lifetime resolution of a benchmark channel?
4. Should the outer double layers move too, so that the spacing stays even?
