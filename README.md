<p align="center">
  <a href="https://github.com/key4hep/k4OptHub">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="assets/k4opthub-logo-dark.svg">
      <source media="(prefers-color-scheme: light)" srcset="assets/k4opthub-logo-light.svg">
      <img alt="k4OptHub — optimization studies for Key4hep" src="assets/k4opthub-logo-light.svg" width="560">
    </picture>
  </a>
  <br><br>
  <b>Detector optimization studies and reusable components for the FCC detector concepts</b><br>
  🔎 <a href="https://k4opt-dashboard.app.cern.ch/?hub">Explore the studies</a> &nbsp;·&nbsp; 📖 <a href="https://key4hep.github.io/k4Opt/">Read the docs of k4Opt</a> &nbsp;·&nbsp; ⚙️ <a href="https://github.com/key4hep/k4Opt">k4Opt</a>
</p>

<br>

**k4OptHub** collects detector design studies and the components they are built from:
measurements of physics performance, particle samples and detector problems. Each study
asks one question, such as how the energy resolution of a calorimeter changes with its absorber
geometry, and holds everything needed to answer it again, with its assumptions, validation and
results. Studies run with [k4Opt](https://github.com/key4hep/k4Opt) on the
[Key4hep](https://key4hep.github.io/key4hep-doc/) software stack.

## Run a study

On a machine with CVMFS, such as lxplus:

```bash
git clone https://github.com/key4hep/k4OptHub.git && cd k4OptHub
source setup.sh
k4opt explain studies/allegro/o1_v03/ecal_plate_inclination/scan.yaml
```

Every study's README says what it measures, how long it takes, and how to run it. To find one:
[explore the studies](https://k4opt-dashboard.app.cern.ch/?hub).
[The documentation of k4Opt](https://key4hep.github.io/k4Opt/) explains study files and measurements.

| Directory | Holds |
| --- | --- |
| `studies/` | One directory for each question: its study files and a README. |
| `problems/` | Questions that several studies answer alike: samples, detector and measurements. |
| `measurements/` | Classes that measure, each with a Markdown file that says how and for which detectors. |

## Contribute

New studies, measurements and corrections are welcome: [CONTRIBUTING.md](CONTRIBUTING.md).

## License

MIT, see [LICENSE](LICENSE).

<p align="center"><sub>Created by <b>Joshua Falco Beirer</b> (CERN) · © CERN for the benefit of the <a href="https://fcc.web.cern.ch/">FCC project</a></sub></p>
