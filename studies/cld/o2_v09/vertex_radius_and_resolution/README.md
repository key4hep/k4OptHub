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
  the radius. The inner side then always covers the full circumference; the outer side covers 96% of
  it at 13 mm, as in CLD, and 99% at 20 mm.
- The inner edge of the cable disk at the end of the barrel moves with the layer. Muons at 89° and 30° do
  not cross the part that moves.
- The beam pipe, the two outer double layers and the disks stay where they are in CLD o2_v09.

The layer cannot go below 13 mm: the volume of the vertex detector begins there, just outside the beam pipe.

The resolution is the same in both directions and in all vertex layers, disks included. It smears the
hits, and the track fit uses it as their uncertainty. The size of the pixels, the thickness of the
sensor and the noise do not change with it. In a real detector, a coarser pixel would often come with
less power and less material, which this scan does not take into account.

The pattern recognition keeps the cuts of CLDConfig, which were chosen for 3 µm. Which hits end up on a
track therefore changes with the resolution too, see below.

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
- **Hits on the tracks**: at 100 GeV, 89° and 13 mm, a track has all six vertex hits in 85% of the events
  with 3 µm, in 39% with 5 µm and in 21% with 7 µm. In 5% of the events the muon misses a layer; the
  other hits are there, but the pattern recognition leaves them out.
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
workers and needs 2 GB of disk. A simulation needs up to 2 GB of memory.

## Results

The impact-parameter resolution at 89°, from 1000 muons each, with an uncertainty of about 3%:

| | 13 mm, 3 µm (CLD) | 20 mm, 3 µm | 13 mm, 7 µm | 20 mm, 7 µm |
| --- | ---: | ---: | ---: | ---: |
| at 1 GeV | 15.4 µm | 21.5 µm | 16.5 µm | 23.6 µm |
| at 100 GeV | 1.74 µm | 1.76 µm | 3.75 µm | 3.78 µm |

- **At 1 GeV the radius decides:** moving the layer from 13 to 20 mm costs 40%, the worse pixels 8%.
- **At 100 GeV the pixels decide:** the radius makes no difference within the uncertainties. The
  candidates with 3 µm that are listed as the best ones differ only by chance there.
- **The momentum resolution** at 89° shows no clear trend with either parameter.
- **The efficiency** is 100% in every candidate. A track counts even with few vertex hits, so this says
  nothing about the choice, and single muons without background are too easy for that question.

What these numbers do not say:

- **The loss with worse pixels is partly the pattern recognition.** With all six vertex hits, the tracks
  at 100 GeV have 3.1 µm instead of 3.7 µm for pixels of 7 µm. They are only 21% of the tracks, perhaps
  those with small errors, so a better tracking would probably gain less than that.
- **Do not use the impact parameter at 30° at 1 and 2 GeV.** At 1 GeV, worse pixels seem to improve it
  (47 µm with 3 µm, 44 µm with 7 µm at 13 mm), because the tracking leaves out the hit closest to the
  beam: with 3 µm pixels, only 45% of the tracks at 1 GeV have it, with 7 µm pixels 77%. At 89° and 1
  GeV the same happens to a lesser extent: 85% of the tracks have the hit.
- **Do not use the momentum resolution at 30°.** It improves from 5 to 50 GeV by a third, and the tracks are
  up to five times further off than the uncertainty of the fit says. The reconstruction has a problem
  there that is not understood.
- **Do not use the two terms of the fit as the answer.** The formula does not describe the impact
  parameter: its chi-square per degree of freedom is between 8 and 46, and around 10 GeV the measured
  resolution is up to 48% worse than the fitted curve. Compare the resolution at each momentum at 89°; the
  page of a candidate lists all of them.
- **The impact parameter is shifted** by about 1 µm at 89° from 10 GeV on. The resolution is the width,
  which leaves a shift out. At 100 GeV and with 3 µm pixels, the shift is half as large as the resolution.

## Open questions for tracking experts

1. Which cuts of the conformal tracking have to follow the resolution of the pixels, and why does it leave
   out the innermost hit at 30° and low momentum?
2. Why does the momentum resolution at 30° improve with momentum, and where does the shift of the
   impact parameter come from?
3. Should the thickness of the ladders change with their radius or with the pixels?
4. Which background has to be added before the efficiency and the pattern recognition say something about
   the radius? The beam-induced background is what limits the radius in the first place.
5. Which physics quantity should decide between the candidates: the tagging of b and c jets, or the
   lifetime resolution of a benchmark channel?
6. Should the outer double layers move too, so that the spacing stays even?
