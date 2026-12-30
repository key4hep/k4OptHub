"""EnergyResolution on toy calorimeters whose resolution is known: it finds the stochastic and
constant terms, its uncertainties cover the truth as often as they claim, and it says why when it
cannot measure."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from k4opt import Sample
from k4opt.measurement import InconclusiveError

import calo_layers
import toys
from energy_resolution import EnergyResolution

ENERGIES = (1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 150.0)
A, C = 0.08, 0.006  # the toy calorimeter's terms


@pytest.fixture(autouse=True)
def read_toys(monkeypatch: pytest.MonkeyPatch) -> None:
    """The toys are arrays of layer energies: they are read as they are, not from hits."""
    monkeypatch.setattr(calo_layers, "read", lambda path, *_: dict(np.load(path)))


def resolution(tmp: Path, samples: dict[str, dict], **settings: Any) -> Any:
    """What the class measures on the toy ``samples``, written into ``tmp``."""
    given = [
        Sample(
            [],
            name,
            files=toys.write(tmp / f"{name}.npz", data),
            energy=f"{data['energy'][0]:g} GeV",
        )
        for name, data in samples.items()
    ]
    return EnergyResolution(energies=given, **{"hits": "Hits", **settings})()


def toy_samples(rng: np.random.Generator, n: int = 2000) -> dict[str, dict]:
    return {f"gamma_{e:g}gev": toys.events(e, n, A, C, rng) for e in ENERGIES}


def test_the_terms_of_a_toy_calorimeter_are_found(tmp_path: Path) -> None:
    result = resolution(tmp_path, toy_samples(np.random.default_rng(10)))
    a, c = result.stochastic_term, result.constant_term
    assert abs(a.value - 100 * A) < 4 * a.uncertainty
    assert a.uncertainty < 0.05 * 100 * A
    assert abs(c.value - 100 * C) < 4 * c.uncertainty
    [response] = [v for s, v in result.response.items() if s.name == "gamma_10gev"]
    assert abs(response.value - 1.0) < 4 * response.uncertainty
    assert result.sampling_fraction.value == pytest.approx(
        np.sum(toys.SF * toys.PROFILE) / np.sum(toys.PROFILE), rel=1e-2
    )
    assert json.loads(Path(result.summary).read_text())["bootstrap"]["used"] == 200
    expected = 100 * np.sqrt(A**2 / 45.6 + C**2)
    found = result.resolution[45.6]
    assert abs(found.value - expected) < 4 * found.uncertainty


def test_the_energies_of_one_sample_keep_their_own_values(tmp_path: Path) -> None:
    # a sample of several energies gives points of one name: each keeps its own response
    rng = np.random.default_rng(12)
    given = [
        Sample([], "photons", files=toys.write(tmp_path / f"{e:g}.npz", data), energy=f"{e:g} GeV")
        for e, data in ((e, toys.events(e, 1000, A, C, rng)) for e in reversed(ENERGIES))
    ]
    result = EnergyResolution(energies=given, hits="Hits", bootstrap=40)()
    widths = {s.at("energy", "GeV"): v.value for s, v in result.measured_resolution.items()}
    assert len(set(widths.values())) == len(ENERGIES)
    assert widths[min(widths)] > widths[max(widths)]
    assert result.constant_term_upper_limit.value > result.constant_term.value


@pytest.mark.slow
def test_the_bootstrap_uncertainties_cover_the_truth(tmp_path: Path) -> None:
    # over many toy experiments, the pulls of a and c have a width of about 1: the quoted
    # uncertainties, calibration included, are neither too small nor too large
    rng = np.random.default_rng(11)
    pulls = []
    for toy in range(40):
        directory = tmp_path / f"toy{toy}"
        directory.mkdir()
        result = resolution(directory, toy_samples(rng, 600), bootstrap=60)
        a, c = result.stochastic_term, result.constant_term
        pulls.append(((a.value - 100 * A) / a.uncertainty, (c.value - 100 * C) / c.uncertainty))
    widths = np.std(pulls, axis=0)
    assert np.all((widths > 0.7) & (widths < 1.35)), widths
    assert np.all(np.abs(np.mean(pulls, axis=0)) < 0.5), np.mean(pulls, axis=0)


def test_without_passive_energy_it_says_how_to_calibrate(tmp_path: Path) -> None:
    samples = toy_samples(np.random.default_rng(12), 300)
    for data in samples.values():
        data["passive"][:] = 0
    with pytest.raises(InconclusiveError, match="passive material must be sensitive"):
        resolution(tmp_path, samples)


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
    with pytest.raises(ValueError, match=message):
        resolution(tmp_path, samples)


def numbers(result: Any) -> list[float]:
    return [
        each.value
        for each in (result.stochastic_term, result.constant_term, result.sampling_fraction)
    ]


def test_a_sample_that_never_reaches_the_last_layer_is_measured_too(tmp_path: Path) -> None:
    samples = toy_samples(np.random.default_rng(17), 300)
    for kind in ("active", "passive"):
        samples["gamma_1gev"][kind][:, -1] = 0
    (whole := tmp_path / "whole").mkdir()
    (short := tmp_path / "short").mkdir()
    expected = resolution(whole, samples)
    for kind in ("active", "passive"):
        samples["gamma_1gev"][kind] = samples["gamma_1gev"][kind][:, :-1]
    assert numbers(resolution(short, samples)) == numbers(expected)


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
        results.append(numbers(resolution(directory, samples, bootstrap=50)))
    assert results[1] == pytest.approx(results[0], rel=2e-3)


def test_layers_counted_from_one_are_measured_alike(tmp_path: Path) -> None:
    samples = toy_samples(np.random.default_rng(19), 300)
    (first := tmp_path / "zero").mkdir()
    (second := tmp_path / "one").mkdir()
    expected = resolution(first, samples, bootstrap=20)
    for data in samples.values():
        for kind in ("active", "passive"):
            data[kind] = np.pad(data[kind], ((0, 0), (1, 0)))
    found = resolution(second, samples, bootstrap=20)
    assert numbers(found) == numbers(expected)
    assert json.loads(Path(found.summary).read_text())["layers"][0] == "1"


def test_too_few_events_cannot_be_measured(tmp_path: Path) -> None:
    samples = toy_samples(np.random.default_rng(14), 60)
    with pytest.raises(InconclusiveError, match="fewer than 100"):
        resolution(tmp_path, samples)


def test_calibration_energies_must_be_sample_energies(tmp_path: Path) -> None:
    samples = toy_samples(np.random.default_rng(15), 300)
    with pytest.raises(TypeError, match="calibration_energies 30 GeV are no energy of a sample"):
        resolution(tmp_path, samples, calibration_energies=["30 GeV"])


def test_hits_are_one_collection(tmp_path: Path) -> None:
    samples = toy_samples(np.random.default_rng(15), 300)
    with pytest.raises(TypeError, match="hits takes one collection"):
        resolution(tmp_path, samples, hits=["Hits", "More"])


def test_bootstrap_resamplings_that_cannot_calibrate_are_counted(tmp_path: Path) -> None:
    # one layer holds active energy in a single calibration event: most resamplings lose it,
    # and the measurement says so instead of failing without a word
    samples = toy_samples(np.random.default_rng(16), 300)
    for data in samples.values():
        data["active"][:, 10] = 0
    samples["gamma_150gev"]["active"][0, 10] = 1.0
    with pytest.raises(
        InconclusiveError, match=r"bootstrap resamplings failed \(\d+ in the calibration"
    ):
        resolution(tmp_path, samples, bootstrap=50)


def test_what_cannot_be_measured_is_refused_before_anything_is_simulated(tmp_path: Path) -> None:
    samples = toy_samples(np.random.default_rng(13), 300)
    with pytest.raises(TypeError, match="needs at least 3 values of energy, got 2"):
        resolution(tmp_path, dict(list(samples.items())[:2]))
    with pytest.raises(TypeError, match="reference_energies name one energy twice"):
        resolution(tmp_path, samples, reference_energies=["45.6 GeV", "45.6 GeV"])
