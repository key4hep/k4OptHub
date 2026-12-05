"""The energy resolution of a calorimeter: the width of the core of a response distribution,
and the fit of its energy dependence.

Core width: the mean and standard deviation of the events within ``window`` standard deviations
of the mean, iterated until they no longer change, with the standard deviation corrected for the
truncation as for a Gaussian (a Gaussian cut at +-2 sigma keeps a variance of 0.774 sigma^2). For a
Gaussian distribution it is the Gaussian's sigma; tails beyond the window do not enter it.

Energy dependence: sigma/E = sqrt(a^2/E + c^2), the stochastic term ``a`` (in sqrt(GeV)) and the
constant term ``c``, fitted by least squares with the points' uncertainties, or their full
covariance where they are correlated.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2, norm


@dataclass(frozen=True)
class Core:
    """The core of a distribution: its mean, its width and how many values it holds."""

    mean: float
    sigma: float
    count: int
    converged: bool


def kept_variance(window: float) -> float:
    """The variance a unit Gaussian keeps within +-``window``: 1 - 2 w phi(w) / (2 Phi(w) - 1)."""
    return 1.0 - 2.0 * window * norm.pdf(window) / (2.0 * norm.cdf(window) - 1.0)


def core(values: np.ndarray, window: float = 2.0, iterations: int = 100) -> Core:
    """The Gaussian core of ``values`` (see the module): converged when the mean and width change
    by less than 1e-9 of the width from one iteration to the next."""
    x = np.asarray(values, dtype=float)
    if x.size < 10 or not np.all(np.isfinite(x)):
        return Core(math.nan, math.nan, int(x.size), False)
    correction = math.sqrt(kept_variance(window))
    q16, mean, q84 = np.percentile(x, [15.865, 50.0, 84.135])
    sigma = 0.5 * (q84 - q16)
    if sigma <= 0:
        return Core(float(mean), 0.0, int(x.size), False)
    for _ in range(iterations):
        kept = x[np.abs(x - mean) < window * sigma]
        if kept.size < 10:
            return Core(float(mean), float(sigma), int(kept.size), False)
        new_mean, new_sigma = float(kept.mean()), float(kept.std(ddof=1)) / correction
        done = abs(new_mean - mean) < 1e-9 * sigma and abs(new_sigma - sigma) < 1e-9 * sigma
        mean, sigma = new_mean, new_sigma
        if done:
            return Core(mean, sigma, int(kept.size), True)
    return Core(mean, sigma, int(kept.size), False)


def model(energy: np.ndarray, a: float, c: float) -> np.ndarray:
    """sigma/E at ``energy`` (GeV) for the stochastic term ``a`` and the constant term ``c``."""
    return np.sqrt(a**2 / np.asarray(energy, dtype=float) + c**2)


@dataclass(frozen=True)
class Fit:
    """The fit of sigma/E = sqrt(a^2/E + c^2): the terms (fractions; a in sqrt(GeV)), their
    covariance from the fit, chi^2, degrees of freedom and its p-value, and whether a term sits at
    its bound of 0 (the data do not resolve it)."""

    a: float
    c: float
    covariance: np.ndarray
    chi2: float
    ndf: int
    p_value: float
    a_at_zero: bool
    c_at_zero: bool


def fit(energy: np.ndarray, resolution: np.ndarray, uncertainty: np.ndarray) -> Fit:
    """Fit sigma/E = sqrt(a^2/E + c^2) to ``resolution`` (fractions) at ``energy`` (GeV).
    ``uncertainty`` is each point's uncertainty, or the covariance matrix of the points when
    they are correlated (generalized least squares). Raises ``ValueError`` with fewer than 3
    points, an unusable covariance, or a fit that does not converge."""
    e = np.asarray(energy, dtype=float)
    r = np.asarray(resolution, dtype=float)
    given = np.asarray(uncertainty, dtype=float)
    if e.size < 3:
        raise ValueError(f"{e.size} energy points; the fit of a and c needs at least 3")
    covariance = np.diag(given**2) if given.ndim == 1 else given
    if not (np.all(np.isfinite(r)) and np.all(np.isfinite(covariance))):
        raise ValueError("every point needs a finite resolution and uncertainty")
    try:
        whiten = np.linalg.inv(np.linalg.cholesky(covariance))  # residuals of unit covariance
    except np.linalg.LinAlgError:
        raise ValueError("the covariance of the points is not positive definite") from None

    def residuals(p: np.ndarray) -> np.ndarray:
        return whiten @ (r - model(e, p[0], p[1]))

    # start: a from the lowest energy, c from the highest
    start = [max(r[np.argmin(e)] * math.sqrt(e.min()), 1e-4), max(r[np.argmax(e)] * 0.5, 1e-5)]
    found = least_squares(residuals, start, bounds=([0, 0], [np.inf, np.inf]), x_scale="jac")
    if not found.success:
        raise ValueError(f"the fit of a and c did not converge: {found.message}")
    a, c = found.x
    try:
        parameters = np.linalg.inv(found.jac.T @ found.jac)
    except np.linalg.LinAlgError:
        parameters = np.full((2, 2), np.nan)
    chi_square, ndf = float(2 * found.cost), int(e.size - 2)
    tiny = 1e-6
    return Fit(
        a=float(a),
        c=float(c),
        covariance=parameters,
        chi2=chi_square,
        ndf=ndf,
        p_value=float(chi2.sf(chi_square, ndf)) if ndf > 0 else math.nan,
        a_at_zero=bool(a < tiny),
        c_at_zero=bool(c < tiny),
    )
