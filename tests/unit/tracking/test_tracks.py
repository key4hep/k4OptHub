"""The tracking evaluators on toy muons whose resolution is known."""

# ruff: noqa: N802  (the methods are called as in EDM4hep)

from __future__ import annotations

import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from k4opt.evaluation import CandidateRejected, Event, load_evaluator, measure
from track_resolution import core_width, two_terms

TRACKING = Path(__file__).resolve().parents[3] / "evaluators/tracking"
TrackResolution = load_evaluator(f"{TRACKING}/track_resolution.py:TrackResolution")
TrackEfficiency = load_evaluator(f"{TRACKING}/track_efficiency.py:TrackEfficiency")
FIELD = 0.299792458e-3 * 2  # GeV per mm at 2 T
MOMENTA = (1, 2, 5, 10, 20, 50, 100)
CENTRAL = math.radians(89)


class Particle:
    def __init__(self, p, theta, number=0):
        self.vector = SimpleNamespace(x=p * math.sin(theta), y=0.0, z=p * math.cos(theta))
        self.number = number

    def getMomentum(self):
        return self.vector

    def getObjectID(self):
        return self.number


class Link:
    def __init__(self, particle, d0, omega, weight=1.0):
        # the state at the first hit comes first, as a check that the one at the IP is read
        first = SimpleNamespace(location=2, D0=99.0, omega=99.0)
        at_ip = SimpleNamespace(location=1, D0=d0, omega=omega)
        self.track = SimpleNamespace(getTrackStates=lambda: [first, at_ip])
        self.particle, self.weight = particle, weight

    def getFrom(self):
        return self.track

    def getTo(self):
        return self.particle

    def getWeight(self):
        return self.weight


def muons(rng, p, n=1000, theta=CENTRAL, d0=(3e-3, 15e-3), pt=(2e-5, 1e-3), lost=0.0):
    """Events of one muon of momentum ``p``. ``d0`` (mm, mm GeV) and ``pt`` (1/GeV, 1) are the two
    terms of the resolutions."""
    scattering = 1 / (p * math.sin(theta) ** 1.5)
    transverse = p * math.sin(theta)
    sigma_d0 = math.hypot(d0[0], d0[1] * scattering)
    sigma_pt = transverse * math.hypot(pt[0], pt[1] * scattering)
    events = []
    for _ in range(n):
        particle = Particle(p, theta)
        omega = FIELD / transverse * (1 + rng.normal(0, sigma_pt))
        links = [] if rng.random() < lost else [Link(particle, rng.normal(0, sigma_d0), omega)]
        events.append(Event(links=links, particles=[particle, Particle(0.1, 1.0, 1)]))
    return events


def samples(rng, momenta=MOMENTA, **kwargs):
    return {f"muons_{p}gev": muons(rng, p, **kwargs) for p in momenta}


@pytest.mark.parametrize("angle", [89, 30])
def test_both_terms_of_both_resolutions_are_found(angle: float) -> None:
    theta = math.radians(angle)
    given = samples(np.random.default_rng(1), theta=theta)
    result = measure(TrackResolution, inputs={"muons": given})
    assert result.status == "valid", result.message
    expected = {
        "impact_parameter_constant": 3.0,
        "impact_parameter_scattering": 15.0,
        "momentum_constant": 2e-5,
        "momentum_scattering": 1e-3,
    }
    for name, truth in expected.items():
        found = result[name]
        assert abs(found.value - truth) < 4 * found.uncertainty, name
        assert found.uncertainty < 0.1 * truth, name
    for name, momentum in (("lowest", 1), ("highest", 100)):
        found = result[f"impact_parameter_{name}_momentum"]
        truth = math.hypot(3, 15 / momentum / math.sin(theta) ** 1.5)
        assert abs(found.value - truth) < 4 * found.uncertainty, name


def test_the_uncertainties_of_the_fit_cover_the_truth() -> None:
    x = 1 / np.array(MOMENTA, float)
    y = np.hypot(3, 15 * x)
    rng, pulls = np.random.default_rng(2), []
    for _ in range(500):
        dy = 0.03 * y
        a, b, _ = two_terms(x, rng.normal(y, dy), dy)
        pulls.append([(a[0] - 3) / a[1], (b[0] - 15) / b[1]])
    assert np.mean(pulls, axis=0) == pytest.approx([0, 0], abs=0.2)
    assert np.std(pulls, axis=0) == pytest.approx([1, 1], abs=0.12)


def test_a_term_that_is_not_there_is_zero_without_an_uncertainty() -> None:
    x = 1 / np.array(MOMENTA, float)
    y = 15 * x * np.array([1.01, 0.99, 1.01, 0.99, 1.0, 0.99, 0.98])  # below b x at high momentum
    a, b, _ = two_terms(x, y, 0.02 * y)
    assert a == (0.0, None)
    assert b[0] == pytest.approx(15, rel=0.03)


def test_tails_do_not_change_the_width() -> None:
    rng = np.random.default_rng(3)
    values = np.concatenate([rng.normal(0, 1, 50_000), rng.normal(0, 30, 1_000)])
    assert core_width(values) == pytest.approx(1, rel=0.05)
    assert np.std(values) > 3


def test_the_track_with_the_largest_weight_counts() -> None:
    rng = np.random.default_rng(4)
    given = samples(rng)
    for events in given.values():
        for event in events:
            event.links.append(Link(event.particles[0], 50.0, 1.0, weight=0.2))
            event.links.append(Link(event.particles[1], 50.0, 1.0, weight=2.0))  # another particle
    result = measure(TrackResolution, inputs={"muons": given})
    assert result["impact_parameter_constant"].value == pytest.approx(3, rel=0.2)


def test_what_the_fit_cannot_use_is_refused() -> None:
    rng = np.random.default_rng(5)
    with pytest.raises(CandidateRejected, match="at least 4"):
        measure(TrackResolution, inputs={"muons": samples(rng, momenta=(1, 2, 5), n=5)})
    lost = measure(TrackResolution, inputs={"muons": samples(rng, n=150, lost=0.8)})
    assert lost.status == "invalid"
    assert "needs 100" in lost.message
    angles = samples(rng, n=150)
    angles["muons_30deg"] = muons(rng, 7, n=150, theta=math.radians(30))
    mixed = measure(TrackResolution, inputs={"muons": angles})
    assert mixed.status == "invalid"
    assert "one polar angle" in mixed.message


def test_the_efficiency_counts_muons_not_tracks() -> None:
    rng = np.random.default_rng(6)
    good, bad = muons(rng, 10, n=400), muons(rng, 1, n=100, lost=0.5)
    stray = [Event(links=[Link(e.particles[1], 0.0, 1.0)], particles=e.particles) for e in bad]
    lost = sum(not e.links for e in bad)
    result = measure(TrackEfficiency, inputs={"muons": {"good": good, "bad": bad}})
    assert result["efficiency"].value == pytest.approx(1 - lost / 500)
    assert result["lowest_efficiency"].value == pytest.approx(1 - lost / 100)
    none = measure(TrackEfficiency, inputs={"muons": {"good": good, "stray": stray}})
    assert none["lowest_efficiency"].value == 0
