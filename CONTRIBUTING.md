# Contributing to k4OptHub

## Adding a study

A study needs:

- a **problem** in `problems/<detector>/<geometry version>/`: the k4geo geometry, the design
  parameters that are varied (with units), anything else written into the geometry
  (`geometry.set`), the particle samples and the measurements;
- a **study directory** in `studies/<detector>/<geometry version>/<name>/` with the study files
  (what is scanned or optimized, how many events) and a `README.md`;
- **tests** for any new measurement code.

The study README should say:

1. the question, what is kept fixed and what changes along with the varied parameters;
2. the geometry and every change made to it, and why;
3. samples, reconstruction and calibration, and exactly what is measured (e.g. "simulation
   level, no electronic noise");
4. earlier results it relates to;
5. how it was validated;
6. how to run it, how long it takes, and the results with the number of events behind them.

Report unexpected results as they are; do not adjust the code to match an expected answer.

Do not commit simulated events or study outputs; share results with `k4opt publish`.

## Geometries

Geometries come from [k4geo](https://github.com/key4hep/k4geo); do not copy them here. Find the
names of the values you can change with:

```bash
k4opt geometry inspect FCCee/ALLEGRO/compact/ALLEGRO_o1_v03/ALLEGRO_o1_v03.xml --filter InclinationAngle
```

If a design change needs code changes in the detector construction, propose them to k4geo.

## Measurements (evaluators)

- Keep detector specifics (collection names, cell ID fields, number of layers) in the problem as
  settings, so the same code can serve other detectors, and state in the evaluator's docstring
  which detectors it applies to and what it assumes of them.
- If a measurement cannot be made (missing collection, failed fit), report it as failed with a
  message instead of returning a number. An event that deposited no energy is a valid event.
- Test the code on inputs with a known answer (e.g. toy samples with a known resolution),
  including the failure cases, and check that the quoted uncertainties are right on many toy
  samples.

## Names and units

Use descriptive lower-case names: `ecal_plate_inclination`, `stochastic_term`,
`resolution_at_100gev`. Give every parameter and measurement a unit (`mm`, `deg`, `GeV`). Keep a
name for the same physical quantity across geometry versions, but compare results from different
versions only after checking that they are comparable.

## Another geometry version

Add a problem under the new version's directory and check with `k4opt geometry inspect` that
everything it changes still exists and means the same. Results of different versions are
separate studies.

## Before you push

```bash
source setup.sh
pre-commit run --all-files
python -m pytest tests
```

## Review

Each study is reviewed for its physics and its code; please ask someone working on the detector
concerned to review it. A study can be merged before its full scan is done, as long as its README
states how far it is.
