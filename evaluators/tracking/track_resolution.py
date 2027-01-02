"""The impact-parameter and momentum resolution of muon tracks at one polar angle, from a fit over
momenta. ``track_resolution.md`` says how."""

from __future__ import annotations

import muon_tracks
import numpy as np
from k4opt.evaluation import Collection, Evaluator, Events, Result, Setting, Value


def core_width(values: np.ndarray) -> float:
    """Half the width of the central 68.3%: the standard deviation of a Gaussian, with little
    weight for the tails."""
    low, high = np.quantile(values, [0.158655, 0.841345])
    return float(high - low) / 2


def width(values: np.ndarray, rng, replicas: int) -> tuple[float, float]:
    """The core width and its uncertainty, from ``replicas`` bootstrap resamplings."""
    n = len(values)
    again = [core_width(values[rng.integers(0, n, n)]) for _ in range(replicas)]
    return core_width(values), float(np.std(again, ddof=1))


def two_terms(x, y, dy):
    """The fit of y = sqrt(a^2 + b^2 x^2): ``(a, da), (b, db), chi2/ndf``. A term whose square comes
    out negative is 0, and the other is fitted alone; its uncertainty is then None."""
    x, y, dy = (np.asarray(v, float) for v in (x, y, dy))
    weight = 1 / (2 * y * dy)  # of y^2
    design = np.stack([np.ones_like(x), x**2], axis=1)
    use = [0, 1]
    while True:
        matrix = design[:, use] * weight[:, None]
        covariance = np.linalg.inv(matrix.T @ matrix)
        squares = covariance @ matrix.T @ (y**2 * weight)
        if (squares > 0).all() or len(use) == 1:
            break
        use.pop(int(np.argmin(squares)))
    terms: list[tuple[float, float | None]] = [(0.0, None), (0.0, None)]
    for i, k in enumerate(use):
        value = float(np.sqrt(squares[i]))
        terms[k] = (value, float(np.sqrt(covariance[i, i])) / (2 * value))
    pull = (np.sqrt(design[:, use] @ squares) - y) / dy
    return terms[0], terms[1], float(pull @ pull) / (len(x) - len(use))


class TrackResolution(Evaluator):
    muons = Events(
        "reconstruction",
        many=True,
        links="Link<Track,MCParticle>",
        particles=Collection("MCParticle", default="MCParticles"),
    )
    min_tracks: int = Setting(100, min=20)
    bootstrap: int = Setting(200, min=20)
    metrics = {
        "impact_parameter_lowest_momentum": "um",
        "impact_parameter_highest_momentum": "um",
        "impact_parameter_constant": "um",
        "impact_parameter_scattering": "um GeV",
        "impact_parameter_chi2_per_ndf": "1",
        "momentum_constant": "1/GeV",
        "momentum_scattering": "1",
        "momentum_chi2_per_ndf": "1",
    }

    def check(self):
        if len(self.muons) < 4:
            self.reject(f"{len(self.muons)} momenta; the fit of two terms needs at least 4")

    def evaluate(self):
        rng = np.random.default_rng(self.seed)
        momenta, thetas, d0, pt = [], [], [], []
        diagnostics = {}
        for sample in self.muons:
            muons = muon_tracks.read(sample)
            if not len(muons.momentum):
                self.invalid(f"sample {sample.name} holds no events")
            p, theta = float(np.median(muons.momentum)), float(np.median(muons.theta))
            if np.ptp(muons.momentum) > 1e-4 * p:
                self.invalid(f"sample {sample.name}: its muons do not all have one momentum")
            if muons.found.sum() < self.min_tracks:
                self.invalid(
                    f"sample {sample.name}: {muons.found.sum()} tracks, needs {self.min_tracks}"
                )
            good = muons.found
            # pT |omega| is the same for every track but for the resolution: no field is needed
            curvature = (muons.momentum * np.sin(muons.theta) * np.abs(muons.omega))[good]
            momenta.append(p)
            thetas.append(theta)
            d0.append(width(1e3 * muons.d0[good], rng, self.bootstrap))
            pt.append(width(curvature / np.median(curvature), rng, self.bootstrap))
            diagnostics[f"impact_parameter_{sample.name}"] = Value(*d0[-1], unit="um")
            diagnostics[f"momentum_{sample.name}"] = Value(*pt[-1], unit="1")
        if np.ptp(thetas) > np.radians(1):
            self.invalid("the samples are not at one polar angle: use one entry for each angle")
        momenta, sine = np.array(momenta), np.sin(thetas)
        if len(set(momenta.round(6))) != len(momenta):
            self.invalid("two samples have the same momentum")
        scattering = 1 / (momenta * sine**1.5)
        a, b, chi2_d0 = two_terms(scattering, *np.transpose(d0))
        # sigma(pT) / pT^2
        transverse = momenta * sine
        c, d, chi2_pt = two_terms(scattering, *(np.transpose(pt) / transverse))
        return Result(
            {
                "impact_parameter_lowest_momentum": Value(*d0[momenta.argmin()]),
                "impact_parameter_highest_momentum": Value(*d0[momenta.argmax()]),
                "impact_parameter_constant": Value(*a),
                "impact_parameter_scattering": Value(*b),
                "impact_parameter_chi2_per_ndf": chi2_d0,
                "momentum_constant": Value(*c),
                "momentum_scattering": Value(*d),
                "momentum_chi2_per_ndf": chi2_pt,
            },
            diagnostics=diagnostics,
        )
