"""The core width, the resolution fit and the sampling-fraction calibration, on inputs whose
answer is known."""

from __future__ import annotations

import numpy as np
import pytest

import resolution_fit
import sampling_calibration
import toys
from layer_energies import decode, fields


def test_a_gaussian_cut_at_two_sigma_keeps_0_774_of_its_variance() -> None:
    assert resolution_fit.kept_variance(2.0) == pytest.approx(0.7737, abs=1e-4)


def test_the_core_of_a_gaussian_is_its_sigma() -> None:
    rng = np.random.default_rng(1)
    found = resolution_fit.core(rng.normal(1.0, 0.02, 40_000))
    assert found.converged
    # the window follows the mean (0.774 of a shift), which amplifies the mean's noise by
    # 1 / (1 - 0.774): about 4e-4 here
    assert found.mean == pytest.approx(1.0, abs=1.5e-3)
    assert found.sigma == pytest.approx(0.02, rel=0.02)


def test_tails_do_not_widen_the_core_but_the_rms() -> None:
    rng = np.random.default_rng(2)
    core = rng.normal(1.0, 0.02, 40_000)
    tail = rng.normal(0.9, 0.1, 4_000)  # 10% of events lose energy, as before a calorimeter
    values = np.concatenate([core, tail])
    found = resolution_fit.core(values)
    assert found.sigma == pytest.approx(0.02, rel=0.05)
    assert np.std(values) > 2 * found.sigma


@pytest.mark.parametrize("values", [np.ones(5), np.full(100, 1.0), np.array([1.0] * 50 + [np.nan])])
def test_a_core_that_cannot_be_measured_does_not_converge(values: np.ndarray) -> None:
    assert not resolution_fit.core(values).converged


def test_the_fit_finds_the_terms_of_exact_points() -> None:
    energy = np.array([1, 2, 5, 10, 20, 50, 100, 150.0])
    resolution = resolution_fit.model(energy, 0.08, 0.006)
    found = resolution_fit.fit(energy, resolution, resolution * 0.01)
    assert (found.a, found.c) == (pytest.approx(0.08, rel=1e-5), pytest.approx(0.006, rel=1e-4))
    assert found.chi2 == pytest.approx(0, abs=1e-6)
    assert found.ndf == 6
    assert not found.c_at_zero


def test_a_constant_term_of_zero_is_a_result() -> None:
    energy = np.array([1, 5, 20, 100.0])
    found = resolution_fit.fit(energy, resolution_fit.model(energy, 0.08, 0.0), np.full(4, 1e-4))
    assert found.c_at_zero
    assert found.a == pytest.approx(0.08, rel=1e-3)


def test_a_fit_of_two_points_is_refused() -> None:
    with pytest.raises(ValueError, match="at least 3"):
        resolution_fit.fit(np.array([1, 2.0]), np.array([0.08, 0.06]), np.array([0.001, 0.001]))


def test_the_sampling_fractions_of_a_toy_are_its_own() -> None:
    rng = np.random.default_rng(3)
    data = toys.events(50.0, 500, 0.08, 0.005, rng)
    fractions = sampling_calibration.sampling_fractions(data["active"], data["passive"])
    assert fractions == pytest.approx(toys.SF, rel=1e-3)
    ratio = sampling_calibration.reconstruct(data["active"], fractions) / 50.0
    assert np.mean(ratio) == pytest.approx(1.0, abs=2e-3)


def test_without_passive_hits_no_calibration_is_made() -> None:
    active = np.ones((10, 3))
    with pytest.raises(ValueError, match="passive material must be sensitive"):
        sampling_calibration.sampling_fractions(active, np.zeros((10, 3)))


def test_an_empty_layer_is_said() -> None:
    active, passive = np.ones((10, 3)), np.ones((10, 3))
    active[:, 1] = passive[:, 1] = 0
    with pytest.raises(ValueError, match=r"layer\(s\) \[1\] hold no energy"):
        sampling_calibration.sampling_fractions(active, passive)


def test_the_cell_id_of_allegro_s_ecal_barrel_is_decoded() -> None:
    encoding = fields("system:4,cryo:1,type:3,subtype:3,layer:8,module:11,theta:10")
    assert encoding["layer"] == (11, 8, False)
    cell = np.array(
        [4 | (0 << 4) | (1 << 5) | (2 << 8) | (7 << 11) | (1535 << 19) | (803 << 30)],
        dtype=np.uint64,
    )
    assert [int(decode(cell, encoding[k])[0]) for k in ("system", "type", "subtype", "layer")] == [
        4,
        1,
        2,
        7,
    ]
    assert int(decode(cell, encoding["module"])[0]) == 1535
    assert int(decode(cell, encoding["theta"])[0]) == 803


def test_signed_and_offset_fields_are_decoded() -> None:
    encoding = fields("system:5,side:-2,layer:6")
    assert encoding["side"] == (5, 2, True)
    cell = np.array([(3 << 5)], dtype=np.uint64)  # 0b11 in a signed 2-bit field: -1
    assert int(decode(cell, encoding["side"])[0]) == -1
    assert fields("system:0:8,x:32:-16")["x"] == (32, 16, True)


def test_a_layer_without_active_energy_has_no_sampling_fraction() -> None:
    active, passive = np.ones((10, 3)), np.ones((10, 3))
    active[:, 2] = 0  # energy in the absorber only: SF = 0 would divide by zero
    with pytest.raises(ValueError, match=r"layer\(s\) \[2\] recorded no energy in their active"):
        sampling_calibration.sampling_fractions(active, passive)


def test_correlated_points_are_fitted_with_their_covariance() -> None:
    energy = np.array([1, 5, 20, 100.0])
    truth = resolution_fit.model(energy, 0.08, 0.006)
    sigma = truth * 0.02
    correlated = 0.5 * np.outer(sigma, sigma) + np.diag(0.5 * sigma**2)  # 50% common
    found = resolution_fit.fit(energy, truth, correlated)
    assert (found.a, found.c) == (pytest.approx(0.08, rel=1e-4), pytest.approx(0.006, rel=1e-3))
    # a common shift of every point costs less chi^2 when the points are correlated
    shifted = truth * 1.02
    assert (
        resolution_fit.fit(energy, shifted, correlated).chi2
        < resolution_fit.fit(energy, shifted, sigma).chi2
    )


def test_a_covariance_that_is_not_positive_definite_is_refused() -> None:
    energy = np.array([1, 5, 20.0])
    with pytest.raises(ValueError, match="not positive definite"):
        resolution_fit.fit(energy, resolution_fit.model(energy, 0.08, 0.0), np.ones((3, 3)))
