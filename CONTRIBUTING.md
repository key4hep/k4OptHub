# Contributing to k4OptHub

1. Fork the repository, and `source setup.sh` in your clone on a machine with CVMFS.
2. Add your study as a directory of `studies/`: its study files and a `README.md` that says the
   question, what was measured, what to trust of the numbers, and how to run it.
3. A measurement of your own goes into `measurements/`, with a Markdown file of the same name beside
   it: what it measures, how, and a section `## Applicability` for which detectors. Give each setting
   and metric a text: `k4opt describe FILE.py:CLASS` shows them.
4. `python -m pytest tests` checks that every study is planned by k4opt and every measurement says
   what it is, without the Key4hep stack. `k4opt check STUDY` opens the detector and the files.
5. Open a pull request.

Once merged, what your study's README and your measurement's Markdown file say is shown in the
[Hub of k4Opt Studio](https://k4opt-dashboard.app.cern.ch/?hub), from `k4opt hub export`.
