"""calo.energy_resolution on toy calorimeters whose resolution is known: it finds the stochastic
and constant terms, its uncertainties cover the truth as often as they claim, and it says why
when it cannot measure."""

from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pytest
from k4opt.evaluation import (
    CandidateRejected,
    EvaluationContractError,
    EvaluationResult,
    Event,
    load_evaluator,
    measure,
)

import calo_layers
import toys

EVALUATOR = Path(__file__).resolve().parents[3] / "evaluators/calorimetry/energy_resolution.py"
ENERGIES = (1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 150.0)
A, C = 0.08, 0.006  # the toy calorimeter's terms


@pytest.fixture(autouse=True)
def read_toys(monkeypatch: pytest.MonkeyPatch) -> None:
    """The toys are arrays of layer energies: they are read as they are, not from hits."""
    monkeypatch.setattr(calo_layers, "read", lambda path, *_: dict(np.load(path)))


def resolution(
    tmp: Path, samples: dict[str, dict], settings: dict | None = None, seed: int = 1
) -> EvaluationResult:
    """What the evaluator measures on the toy ``samples``, in the directory ``tmp``."""
    return measure(
        load_evaluator(f"{EVALUATOR}:EnergyResolution"),
        inputs={"energies": {n: toys.write(tmp / f"{n}.npz", data) for n, data in samples.items()}},
        collections={"hits": "Hits"},
        settings=settings or {},
        seed=seed,
        workdir=tmp,
    )


def assert_invalid(result: EvaluationResult, why: str) -> None:
    assert result.status == "invalid"
    assert re.search(why, result.message), result.message


def toy_samples(rng: np.random.Generator, n: int = 2000) -> dict[str, dict]:
    return {f"gamma_{e:g}gev": toys.events(e, n, A, C, rng) for e in ENERGIES}


def value(result: EvaluationResult, metric: str) -> tuple[float, float | None]:
    return result[metric].value, result[metric].uncertainty


def test_the_terms_of_a_toy_calorimeter_are_found(tmp_path: Path) -> None:
    rng = np.random.default_rng(10)
    result = resolution(tmp_path, toy_samples(rng))
    assert result.status == "valid"
    a, sigma_a = value(result, "stochastic_term")
    c, sigma_c = value(result, "constant_term")
    assert abs(a - 100 * A) < 4 * sigma_a
    assert sigma_a < 0.05 * 100 * A
    assert abs(c - 100 * C) < 4 * sigma_c
    response, sigma_response = value(result, "response_10gev")
    assert abs(response - 1.0) < 4 * sigma_response
    assert value(result, "sampling_fraction")[0] == pytest.approx(
        np.sum(toys.SF * toys.PROFILE) / np.sum(toys.PROFILE), rel=1e-2
    )
    assert set(result.artifacts) == {"summary"}
    expected = 100 * np.sqrt(A**2 / 45.6 + C**2)
    found, sigma = value(result, "resolution_at_45p6gev")
    assert abs(found - expected) < 4 * sigma


@pytest.mark.slow
def test_the_bootstrap_uncertainties_cover_the_truth(tmp_path: Path) -> None:
    # over many toy experiments, the pulls of a and c have a width of about 1: the quoted
    # uncertainties, calibration included, are neither too small nor too large
    rng = np.random.default_rng(11)
    pulls = []
    for toy in range(40):
        directory = tmp_path / f"toy{toy}"
        directory.mkdir()
        result = resolution(directory, toy_samples(rng, 600), {"bootstrap": 60}, seed=toy)
        a, sigma_a = value(result, "stochastic_term")
        c, sigma_c = value(result, "constant_term")
        pulls.append(((a - 100 * A) / sigma_a, (c - 100 * C) / sigma_c))
    widths = np.std(pulls, axis=0)
    assert np.all((widths > 0.7) & (widths < 1.35)), widths
    assert np.all(np.abs(np.mean(pulls, axis=0)) < 0.5), np.mean(pulls, axis=0)


def test_without_passive_energy_it_says_how_to_calibrate(tmp_path: Path) -> None:
    samples = toy_samples(np.random.default_rng(12), 300)
    for data in samples.values():
        data["passive"][:] = 0
    assert_invalid(resolution(tmp_path, samples), "passive material must be sensitive")


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (
            lambda s: s["gamma_1gev"]["energy"].__setitem__(0, 2.0),
            "do not all have one true energy",
        ),
        (lambda s: s.update(more=dict(s["gamma_1gev"])), "two samples have the same energy"),
    ],
    ids=["mixed energies", "one energy twice"],
)
def test_samples_that_cannot_be_measured_are_refused(tmp_path: Path, change, message: str) -> None:
    samples = toy_samples(np.random.default_rng(13), 300)
    change(samples)
    assert_invalid(resolution(tmp_path, samples), message)


def test_a_sample_that_never_reaches_the_last_layer_is_measured_too(tmp_path: Path) -> None:
    samples = toy_samples(np.random.default_rng(17), 300)
    for kind in ("active", "passive"):
        samples["gamma_1gev"][kind][:, -1] = 0
    (whole := tmp_path / "whole").mkdir()
    (short := tmp_path / "short").mkdir()
    expected = resolution(whole, samples)
    for kind in ("active", "passive"):
        samples["gamma_1gev"][kind] = samples["gamma_1gev"][kind][:, :-1]
    found = resolution(short, samples)
    assert found.measurements == expected.measurements


@pytest.mark.parametrize(
    ("events", "active", "passive"),
    [([1], 1e-4, 6e-4), ([0], 1e-4, 6e-4), (range(0, 10, 2), 1e-4, 6e-4),
     (range(20), 0, 6e-4), (range(20), 1e-4, 0)],
    ids=["one measured event", "one calibration event", "five events", "passive", "active"],
)  # fmt: skip
def test_a_few_stray_hits_in_the_outermost_layer_change_nothing(
    tmp_path: Path, events, active: float, passive: float
) -> None:
    samples = toy_samples(np.random.default_rng(18), 300)
    for data in samples.values():
        data["active"][:, 10] = data["passive"][:, 10] = 0
    results = []
    for stray in (False, True):
        if stray:
            for kind, deposit in (("active", active), ("passive", passive)):
                samples["gamma_150gev"][kind][list(events), 10] = deposit
        (directory := tmp_path / str(stray)).mkdir()
        results.append(resolution(directory, samples, {"bootstrap": 50}))
    for metric in ("stochastic_term", "constant_term", "sampling_fraction"):
        without, with_stray = (value(result, metric)[0] for result in results)
        assert with_stray == pytest.approx(without, rel=2e-3)


def test_layers_counted_from_one_are_measured_alike(tmp_path: Path) -> None:
    samples = toy_samples(np.random.default_rng(19), 300)
    (first := tmp_path / "zero").mkdir()
    (second := tmp_path / "one").mkdir()
    expected = resolution(first, samples, {"bootstrap": 20})
    for data in samples.values():
        for kind in ("active", "passive"):
            data[kind] = np.pad(data[kind], ((0, 0), (1, 0)))
    found = resolution(second, samples, {"bootstrap": 20})
    assert found.measurements == expected.measurements
    summary = json.loads(found.artifacts["summary"].read_text())
    assert summary["layers"][0] == "1"


def test_too_few_events_are_refused(tmp_path: Path) -> None:
    samples = toy_samples(np.random.default_rng(14), 60)
    assert_invalid(resolution(tmp_path, samples), "fewer than 100")


def test_calibration_energies_must_be_sample_energies(tmp_path: Path) -> None:
    samples = toy_samples(np.random.default_rng(15), 300)
    assert_invalid(
        resolution(tmp_path, samples, {"calibration_energies": {"value": [30], "unit": "GeV"}}),
        r"calibration_energies \[30\.0\]",
    )


def test_bootstrap_resamplings_that_cannot_calibrate_are_counted(tmp_path: Path) -> None:
    # one layer holds active energy in a single calibration event: most resamplings lose it,
    # and the evaluation says so instead of failing without a word
    samples = toy_samples(np.random.default_rng(16), 300)
    for data in samples.values():
        data["active"][:, 10] = 0
    samples["gamma_150gev"]["active"][0, 10] = 1.0
    assert_invalid(
        resolution(tmp_path, samples, {"bootstrap": 50}),
        r"bootstrap resamplings failed \(\d+ in the calibration",
    )


def test_what_cannot_be_measured_is_refused_before_anything_is_simulated(tmp_path: Path) -> None:
    samples = toy_samples(np.random.default_rng(13), 300)
    with pytest.raises(CandidateRejected, match="2 energies; the fit of a and c needs at least 3"):
        resolution(tmp_path, dict(list(samples.items())[:2]))
    twice = {"reference_energies": {"value": [45.6, 45.600001], "unit": "GeV"}}
    with pytest.raises(
        EvaluationContractError, match=r"45\.6 \(resolution_at_45p6gev\), 45\.600001"
    ):
        resolution(tmp_path, samples, twice)
    zero = {"reference_energies": {"value": [10, 0], "unit": "GeV"}}
    with pytest.raises(EvaluationContractError, match="must be above 0 GeV, got 0"):
        resolution(tmp_path, samples, zero)
    few = {name: [Event(hits=[], particles=[])] * 60 for name in samples}
    with pytest.raises(CandidateRejected, match="gamma_1gev: 60 events, fewer than 100"):
        measure(load_evaluator(f"{EVALUATOR}:EnergyResolution"), inputs={"energies": few})
