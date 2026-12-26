"""calo.energy_resolution on toy calorimeters whose resolution is known: it finds the stochastic
and constant terms, its uncertainties cover the truth as often as they claim, and it says why
when it cannot measure."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from k4opt.evaluation import (
    Artifact,
    CandidateRejected,
    EvaluationContractError,
    EvaluationInvalid,
    EvaluationRequest,
    RoleInput,
    collection_names,
    load_evaluator,
    with_defaults,
)

import calo_layers
import toys

EVALUATOR = Path(__file__).resolve().parents[3] / "evaluators/calorimetry/energy_resolution.py"
ENERGIES = (1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 150.0)
A, C = 0.08, 0.006  # the toy calorimeter's terms


@pytest.fixture(scope="module")
def evaluator() -> type:
    return load_evaluator(f"{EVALUATOR}:EnergyResolution")


@pytest.fixture(autouse=True)
def read_toys(monkeypatch: pytest.MonkeyPatch) -> None:
    """The toys are arrays of layer energies: they are read as they are, not from hits."""
    monkeypatch.setattr(calo_layers, "read", lambda path, *_: dict(np.load(path)))


def request_for(
    tmp: Path, samples: dict[str, dict], settings: dict | None = None, seed: int = 1
) -> EvaluationRequest:
    inputs = []
    for name, data in samples.items():
        path = toys.write(tmp / f"{name}.npz", data)
        artifact = Artifact(f"{name}/simulation#events", path, path.stat().st_size)
        inputs.append(RoleInput(name, stage="simulation", artifacts={"simulation": artifact}))
    workdir = tmp / "work"
    workdir.mkdir(exist_ok=True)
    cls = load_evaluator(f"{EVALUATOR}:EnergyResolution")
    return EvaluationRequest(
        settings=with_defaults(cls, settings or {}),
        collections=collection_names(cls, {"hits": "Hits"}),
        workdir=workdir,
        seed=seed,
        roles={"energies": tuple(inputs)},
    )


def toy_samples(rng: np.random.Generator, n: int = 2000) -> dict[str, dict]:
    return {f"gamma_{e:g}gev": toys.events(e, n, A, C, rng) for e in ENERGIES}


def value(result, metric: str) -> tuple[float, float | None]:
    (found,) = [m for m in result.measurements if m.metric == metric]
    return found.value, found.uncertainty


def test_the_terms_of_a_toy_calorimeter_are_found(tmp_path: Path, evaluator: type) -> None:
    rng = np.random.default_rng(10)
    request = request_for(tmp_path, toy_samples(rng))
    result = evaluator().evaluate(request)
    assert result.status == "valid"
    a, sigma_a = value(result, "stochastic_term")
    c, sigma_c = value(result, "constant_term")
    assert abs(a - 100 * A) < 4 * sigma_a
    assert sigma_a < 0.05 * 100 * A
    assert abs(c - 100 * C) < 4 * sigma_c
    response, sigma_response = value(result, "response_10gev")
    assert abs(response - 1.0) < 4 * sigma_response
    assert value(result, "mean_sampling_fraction")[0] == pytest.approx(
        np.sum(toys.SF * toys.PROFILE) / np.sum(toys.PROFILE), rel=1e-2
    )
    assert set(result.artifacts) == {"summary"}
    expected = 100 * np.sqrt(A**2 / 45.6 + C**2)
    found, sigma = value(result, "resolution_at_45p6gev")
    assert abs(found - expected) < 4 * sigma
    # every metric it declares, a study may name, is measured
    returned = {(m.stage, m.metric) for m in result.measurements}
    declared = set(evaluator.metrics) | set(evaluator.metrics_for(request.settings))
    assert declared <= returned


@pytest.mark.slow
def test_the_bootstrap_uncertainties_cover_the_truth(tmp_path: Path, evaluator: type) -> None:
    # over many toy experiments, the pulls of a and c have a width of about 1: the quoted
    # uncertainties, calibration included, are neither too small nor too large
    rng = np.random.default_rng(11)
    pulls = []
    for toy in range(40):
        directory = tmp_path / f"toy{toy}"
        directory.mkdir()
        request = request_for(directory, toy_samples(rng, 600), {"bootstrap": 60}, seed=toy)
        result = evaluator().evaluate(request)
        a, sigma_a = value(result, "stochastic_term")
        c, sigma_c = value(result, "constant_term")
        pulls.append(((a - 100 * A) / sigma_a, (c - 100 * C) / sigma_c))
    widths = np.std(pulls, axis=0)
    assert np.all((widths > 0.7) & (widths < 1.35)), widths
    assert np.all(np.abs(np.mean(pulls, axis=0)) < 0.5), np.mean(pulls, axis=0)


def test_without_passive_energy_it_says_how_to_calibrate(tmp_path: Path, evaluator: type) -> None:
    samples = toy_samples(np.random.default_rng(12), 300)
    for data in samples.values():
        data["passive"][:] = 0
    with pytest.raises(EvaluationInvalid, match="passive material must be sensitive"):
        evaluator().evaluate(request_for(tmp_path, samples))


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (
            lambda s: [s.pop(k) for k in list(s)[2:]],
            "2 energies; the fit of a and c needs at least 3",
        ),
        (
            lambda s: s["gamma_1gev"]["energy"].__setitem__(0, 2.0),
            "do not all have one true energy",
        ),
        (lambda s: s.update(more=dict(s["gamma_1gev"])), "two samples have the same energy"),
    ],
    ids=["two energies", "mixed energies", "one energy twice"],
)
def test_samples_that_cannot_be_measured_are_refused(
    tmp_path: Path, evaluator: type, change, message: str
) -> None:
    samples = toy_samples(np.random.default_rng(13), 300)
    change(samples)
    with pytest.raises(EvaluationInvalid, match=message):
        evaluator().evaluate(request_for(tmp_path, samples))


def test_a_sample_that_never_reaches_the_last_layer_is_measured_too(
    tmp_path: Path, evaluator: type
) -> None:
    samples = toy_samples(np.random.default_rng(17), 300)
    for kind in ("active", "passive"):
        samples["gamma_1gev"][kind][:, -1] = 0
    (whole := tmp_path / "whole").mkdir()
    (short := tmp_path / "short").mkdir()
    expected = evaluator().evaluate(request_for(whole, samples))
    for kind in ("active", "passive"):
        samples["gamma_1gev"][kind] = samples["gamma_1gev"][kind][:, :-1]
    found = evaluator().evaluate(request_for(short, samples))
    assert found.measurements == expected.measurements


@pytest.mark.parametrize(
    ("events", "active", "passive"),
    [([1], 1e-4, 6e-4), ([0], 1e-4, 6e-4), (range(0, 10, 2), 1e-4, 6e-4),
     (range(20), 0, 6e-4), (range(20), 1e-4, 0)],
    ids=["one measured event", "one calibration event", "five events", "passive", "active"],
)  # fmt: skip
def test_a_few_stray_hits_in_the_outermost_layer_change_nothing(
    tmp_path: Path, evaluator: type, events, active: float, passive: float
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
        results.append(evaluator().evaluate(request_for(directory, samples, {"bootstrap": 50})))
    for metric in ("stochastic_term", "constant_term", "mean_sampling_fraction"):
        without, with_stray = (value(result, metric)[0] for result in results)
        assert with_stray == pytest.approx(without, rel=2e-3)


def test_layers_counted_from_one_are_measured_alike(tmp_path: Path, evaluator: type) -> None:
    samples = toy_samples(np.random.default_rng(19), 300)
    (first := tmp_path / "zero").mkdir()
    (second := tmp_path / "one").mkdir()
    expected = evaluator().evaluate(request_for(first, samples, {"bootstrap": 20}))
    for data in samples.values():
        for kind in ("active", "passive"):
            data[kind] = np.pad(data[kind], ((0, 0), (1, 0)))
    found = evaluator().evaluate(request_for(second, samples, {"bootstrap": 20}))
    assert found.measurements == expected.measurements
    summary = json.loads(found.artifacts["summary"].read_text())
    assert summary["layers"][0] == "1"


def test_too_few_events_are_refused(tmp_path: Path, evaluator: type) -> None:
    samples = toy_samples(np.random.default_rng(14), 60)
    with pytest.raises(EvaluationInvalid, match="fewer than 100"):
        evaluator().evaluate(request_for(tmp_path, samples))


def test_calibration_energies_must_be_sample_energies(tmp_path: Path, evaluator: type) -> None:
    samples = toy_samples(np.random.default_rng(15), 300)
    with pytest.raises(EvaluationInvalid, match=r"calibration_energies \[30\.0\]"):
        evaluator().evaluate(request_for(tmp_path, samples, {"calibration_energies": [30.0]}))


def test_bootstrap_resamplings_that_cannot_calibrate_are_counted(
    tmp_path: Path, evaluator: type
) -> None:
    # one layer holds active energy in a single calibration event: most resamplings lose it,
    # and the evaluation says so instead of failing without a word
    samples = toy_samples(np.random.default_rng(16), 300)
    for data in samples.values():
        data["active"][:, 10] = 0
    samples["gamma_150gev"]["active"][0, 10] = 1.0
    with pytest.raises(
        EvaluationInvalid, match=r"bootstrap resamplings failed \(\d+ in the calibration"
    ):
        evaluator().evaluate(request_for(tmp_path, samples, {"bootstrap": 50}))


@pytest.mark.parametrize(
    ("energies", "message"),
    [
        ([0], r"positive numbers \(GeV\), got \[0\]"),
        ([-1.0], r"positive numbers \(GeV\), got \[-1.0\]"),
        ([10, 10], r"10 \(10gev\) name the same metric"),
        ([45.6, 45.600001], r"name the same metric"),
    ],
    ids=["zero", "negative", "twice", "alike"],  # k4opt refuses an infinite setting itself
)
def test_reference_energies_that_name_no_metric_are_refused(
    tmp_path: Path, evaluator: type, energies: list, message: str
) -> None:
    # refused as the session opens (metrics_for), before anything is simulated, and by check
    request = request_for(tmp_path, {}, {"reference_energies": energies})
    with pytest.raises(EvaluationContractError, match=message):
        evaluator.metrics_for(request.settings)
    with pytest.raises(CandidateRejected, match=message):
        evaluator.check(request)
