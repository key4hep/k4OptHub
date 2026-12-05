# k4OptHub

Detector optimization studies for the FCC detector concepts, run with
[k4Opt](https://github.com/key4hep/k4Opt) on the [Key4hep](https://key4hep.github.io/key4hep-doc/)
software stack.

Each study asks one detector design question, for example how the energy resolution of a
calorimeter changes with one of its design parameters. It contains everything needed to answer
that question again: the detector geometry and what is varied in it, the simulated events, the
measurements, and a README with the assumptions, the validation and the results.

## Studies

The studies are listed here as they are added.

## Getting started

On a machine with CVMFS (e.g. lxplus):

```bash
git clone https://github.com/key4hep/k4OptHub.git
cd k4OptHub
source setup.sh
```

This sets up the Key4hep release and the k4Opt version the studies were validated with. Source it
again in every new shell.

Then, for a study:

```bash
k4opt explain    studies/<study>/scan.yaml                                # what it will run
k4opt optimize   studies/<study>/scan.yaml --workers 32 --output runs/scan
k4opt study show runs/scan                                                 # the results
```

See the README of each study for what it measures and how long it takes.

## Repository layout

```
studies/      the studies, by detector and geometry version, each with its README
problems/     the detector, parameters, events and measurements a study runs on
evaluators/   the physics measurements (e.g. calorimeter energy resolution)
samples/      the simulated particle samples
tests/        tests of the measurements and configurations
```

## Contributing

New studies and improvements are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md).

## License

MIT, see [LICENSE](LICENSE).
