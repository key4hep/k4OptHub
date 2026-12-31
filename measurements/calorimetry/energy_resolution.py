"""The energy resolution of a sampling calorimeter for single particles, calibrated layer by layer
with events of the same candidate. ``energy_resolution.md`` says for which calorimeters and how."""

from __future__ import annotations

import json

import numpy as np
from k4opt import Artifact, Collection, Events, Measurement, Metric, Setting, Value

import calo_layers
import resolution_fit
import sampling_calibration


def energy_label(energy: float) -> str:
    """``10gev``, ``45p6gev``: an energy in a metric's name."""
    return f"{energy:g}".replace(".", "p") + "gev"


def calibrate(calibration, names=None):
    """Step 1 of the method: the sampling fraction of each layer, from the ``calibration`` events
    of all samples together, called by ``names`` in messages. Raises ``ValueError`` if it
    cannot be made."""
    return sampling_calibration.sampling_fractions(
        np.concatenate([c["active"] for c in calibration]),
        np.concatenate([c["passive"] for c in calibration]),
        names,
    )


def active_share(calibration) -> float:
    """The active over all deposited energy of the ``calibration`` events."""
    active, passive = (sum(float(c[k].sum()) for c in calibration) for k in ("active", "passive"))
    return active / (active + passive)


def measure(fractions, measurement, energies, window):
    """Steps 2 and 3 of the method: E_rec / E_true of each sample's ``measurement`` events,
    calibrated with ``fractions``, and the Gaussian core of its distribution."""
    ratios = [
        sampling_calibration.reconstruct(m["active"], fractions) / energy
        for m, energy in zip(measurement, energies, strict=True)
    ]
    cores = [resolution_fit.core(r, window) for r in ratios]
    return ratios, cores


def resample(events, rng):
    """As many events as ``events`` holds, drawn from it with replacement."""
    n = len(events["active"])
    pick = rng.integers(0, n, n)
    return {k: v[pick] for k, v in events.items()}


def linearity(response):
    """The largest deviation of the response at any energy from its mean over the energies: one
    number, or one per bootstrap replica (the energies along the last axis)."""
    return np.max(np.abs(response / response.mean(axis=-1, keepdims=True) - 1), axis=-1)


def spread(replicas, axis=0):
    """The standard deviation over the bootstrap replicas: the uncertainty."""
    return np.std(replicas, axis=axis, ddof=1)


def distribution(ratio: np.ndarray, bins: int = 100) -> dict[str, list[float]]:
    """E_rec / E as a histogram, for whoever draws it: bin edges and counts."""
    counts, edges = np.histogram(ratio, bins=bins)
    return {"edges": edges.tolist(), "counts": counts.tolist()}


MIN_EVENTS = 50
"""Events at least in each half of a sample."""


class EnergyResolution(Measurement):
    """sigma/E = sqrt(a^2/E + c^2) of single particles, from samples at three energies or more."""

    hits = Collection("SimCalorimeterHit")
    particles = Collection("MCParticle", default="MCParticles")
    # half of the events of each sample calibrate, the other half measure
    energies = Events(
        "simulation", hits, particles, along="energy", min_points=3, min_events=2 * MIN_EVENTS
    )
    layer_field: str = Setting(
        text="the field of the cell ID that numbers the layers", default="layer"
    )
    active_field: str = Setting(
        text="the field that tells active from passive cells", default="type"
    )
    active_value: int = Setting(text="its value in an active cell", default=0)
    calibration_energies: list[float] = Setting(
        "GeV", "the energies whose events calibrate; all if none", default=[]
    )
    reference_energies: list[float] = Setting(
        "GeV", "where the fit says the resolution", default=["10 GeV", "45.6 GeV", "100 GeV"]
    )
    window: float = Setting(text="the core, in standard deviations", default=2.0, min=0.5)
    bootstrap: int = Setting(text="resamplings for the uncertainties", default=200, min=20)

    stochastic_term = Metric("% sqrt(GeV)", "a")
    constant_term = Metric("%", "c")
    constant_term_upper_limit = Metric("%", "one-sided 95% upper limit of c")
    stochastic_constant_correlation = Metric("1", "correlation of a and c")
    fit_chi2_per_ndf = Metric("1", "chi2 / ndf of the fit")
    sampling_fraction = Metric("1", "active over all deposited energy")
    linearity = Metric("1", "the largest deviation of the response from its mean")
    resolution = Metric("%", "sigma/E of the fit", along="reference_energies")
    measured_resolution = Metric("%", "sigma/E of the core at each energy", along="energy")
    response = Metric("1", "E_rec / E at each energy", along="energy")
    summary = Artifact("all numbers of the fit and of each energy")

    def check(self):
        names = [energy_label(e) for e in self.reference_energies]
        if len(set(names)) != len(names):
            raise TypeError("reference_energies name one energy twice")
        if not isinstance(self.hits, str):
            raise TypeError("hits takes one collection")
        given = {round(sample.at("energy", "GeV"), 6) for sample in self.energies}
        if unknown := sorted(set(self.calibration_energies) - given):
            listed = ", ".join(f"{e:g} GeV" for e in unknown)
            raise TypeError(f"calibration_energies {listed} are no energy of a sample")

    def measure(self):
        points = self._points()
        energies = np.array([p["energy"] for p in points])
        calibration_energies = set(self.calibration_energies) or set(energies.tolist())
        unknown = calibration_energies - set(energies.tolist())
        if unknown:
            raise ValueError(f"calibration_energies {sorted(unknown)} GeV are no sample's energy")

        # even-numbered events calibrate, odd-numbered ones are measured
        halves = [self._halves(p, MIN_EVENTS) for p in points]
        layers = self._join_layers(halves, [p["energy"] in calibration_energies for p in points])
        calibration = [
            even
            for (even, _), p in zip(halves, points, strict=True)
            if p["energy"] in calibration_energies
        ]
        measurement = [odd for _, odd in halves]

        # calibration, reconstruction and resolution at each energy
        try:
            fractions = calibrate(calibration, layers)
        except ValueError as exc:
            self.inconclusive(f"no calibration: {exc}")
        ratios, cores = measure(fractions, measurement, energies, self.window)
        bad = [
            f"{p['energy']:g} GeV" for p, c in zip(points, cores, strict=True) if not c.converged
        ]
        if bad:
            at = ", ".join(bad)
            self.inconclusive(f"the core of the E_rec/E distribution did not converge at {at}")
        response = np.array([c.mean for c in cores])
        resolution = np.array([c.sigma / c.mean for c in cores])

        # the bootstrap: the same again on resampled events, the calibration included
        rng = self.rng
        failed = {"calibration": 0, "core": 0, "fit": 0}
        boot_response, boot_resolution = [], []
        for _ in range(self.bootstrap):
            try:
                replica_fractions = calibrate([resample(c, rng) for c in calibration])
            except ValueError:
                failed["calibration"] += 1
                continue
            _, replica = measure(
                replica_fractions, [resample(m, rng) for m in measurement], energies, self.window
            )
            if not all(c.converged for c in replica):
                failed["core"] += 1
                continue
            boot_response.append([c.mean for c in replica])
            boot_resolution.append([c.sigma / c.mean for c in replica])
        self._enough(self.bootstrap, failed)
        boot_response, boot_resolution = np.array(boot_response), np.array(boot_resolution)
        # the energies share one calibration: their resolutions are correlated, and the fit
        # takes their full covariance
        covariance = np.cov(boot_resolution.T)
        uncertainty = np.sqrt(np.diag(covariance))

        # the fit of sigma/E = sqrt(a^2/E + c^2), to the measurement and to every replica
        try:
            nominal = resolution_fit.fit(energies, resolution, covariance)
        except ValueError as exc:
            self.inconclusive(str(exc))
        terms = []  # (a, c) of each replica
        for replica in boot_resolution:
            try:
                f = resolution_fit.fit(energies, replica, covariance)
            except ValueError:
                failed["fit"] += 1
                continue
            terms.append((f.a, f.c))
        self._enough(self.bootstrap, failed)
        terms = np.array(terms)
        sigma_a, sigma_c = spread(terms)
        correlation = float(np.corrcoef(terms.T)[0, 1])

        # the points in the order of the study, whatever the order of the energies
        by_position = {p["position"]: i for i, p in enumerate(points)}
        index = [by_position[n] for n in range(len(self.energies))]
        summary = self._summary(
            points, halves, ratios, cores, resolution, uncertainty, layers, fractions,
            calibration_energies, nominal, (sigma_a, sigma_c, correlation), terms, failed,
            covariance,
        )  # fmt: skip
        path = self.workdir / "summary.json"
        path.write_text(json.dumps(summary, indent=1), encoding="utf-8")
        return {
            # a and c in % (a in % sqrt(GeV)), sigma/E in %
            "stochastic_term": Value(100 * nominal.a, 100 * sigma_a),
            "constant_term": Value(100 * nominal.c, 100 * sigma_c),
            "constant_term_upper_limit": Value(100 * np.quantile(terms[:, 1], 0.95)),
            "stochastic_constant_correlation": correlation,
            "fit_chi2_per_ndf": nominal.chi2 / max(nominal.ndf, 1),
            "sampling_fraction": active_share(calibration),
            "linearity": Value(linearity(response), spread(linearity(boot_response))),
            "resolution": {
                e: Value(
                    100 * resolution_fit.model(e, nominal.a, nominal.c),
                    100 * spread(resolution_fit.model(e, *terms.T)),
                )
                for e in self.reference_energies
            },
            "measured_resolution": {
                sample: Value(100 * resolution[i], 100 * uncertainty[i])
                for sample, i in zip(self.energies, index, strict=True)
            },
            "response": {
                sample: Value(response[i], spread(boot_response[:, i]))
                for sample, i in zip(self.energies, index, strict=True)
            },
            "summary": path,
        }

    def _summary(
        self, points, halves, ratios, cores, resolution, uncertainty, layers, fractions,
        calibration_energies, nominal, spreads, terms, failed, covariance,
    ):  # fmt: skip
        """All numbers of the measurement, for whoever looks at it closer."""
        sigma_a, sigma_c, correlation = spreads
        return {
            "measured": "simulation-level single-particle energy resolution, calibrated with "
            "per-layer sampling fractions; no electronic noise, no clustering, no correction "
            "for energy lost before the calorimeter",
            "layers": layers,  # calibrated together, by sampling fraction
            "sampling_fractions": fractions.tolist(),
            "calibration_energies_gev": sorted(calibration_energies),
            "points": [
                {
                    "sample": p["sample"],
                    "energy_gev": p["energy"],
                    "events_calibration": len(even["active"]),
                    "events_measurement": len(odd["active"]),
                    "events_in_core": c.count,
                    "response": c.mean,
                    "resolution": float(res),
                    "resolution_uncertainty": float(u),
                    "mean_ratio": float(np.mean(ratio)),
                    "rms_ratio": float(np.std(ratio)),
                    "distribution": distribution(ratio),
                }
                for p, (even, odd), ratio, c, res, u in zip(
                    points, halves, ratios, cores, resolution, uncertainty, strict=True
                )
            ],
            "fit": {
                "model": "sigma/E = sqrt(a^2/E + c^2), least squares with the bootstrap "
                "covariance of the points (correlated through the common calibration)",
                "a": nominal.a,
                "c": nominal.c,
                "a_bootstrap_sigma": float(sigma_a),
                "c_bootstrap_sigma": float(sigma_c),
                "correlation": correlation,
                "fit_covariance": nominal.covariance.tolist(),
                "chi2": nominal.chi2,
                "ndf": nominal.ndf,
                "p_value": nominal.p_value,
                "a_at_zero": nominal.a_at_zero,
                "c_at_zero": nominal.c_at_zero,
            },
            "bootstrap": {"requested": self.bootstrap, "used": len(terms), "failed": failed},
            "resolution_covariance": covariance.tolist(),
        }

    def _enough(self, requested, failed):
        """Invalid unless 90% of the bootstrap resamplings gave a result: too few events for a
        stable calibration, core width or fit otherwise."""
        lost = sum(failed.values())
        if lost > 0.1 * requested:
            reasons = ", ".join(f"{n} in the {k}" for k, n in failed.items() if n)
            self.inconclusive(
                f"{lost} of {requested} bootstrap resamplings failed ({reasons}): too few events "
                "for a stable calibration and width"
            )

    def _points(self):
        """Each sample's events, with its one true energy, sorted by energy."""
        points = []
        cells = {k: getattr(self, k) for k in ("layer_field", "active_field", "active_value")}
        collections = {"hits": self.hits, "particles": self.particles}
        for position, sample in enumerate(self.energies):
            if len(sample.files) != 1:
                raise ValueError(
                    f"sample {sample.name}: its events are in {len(sample.files)} files"
                )
            try:
                data = calo_layers.read(sample.files[0], collections, cells, None)
            except ValueError as exc:
                raise ValueError(f"sample {sample.name}: {exc}") from None
            active, passive, true = data["active"], data["passive"], data["energy"]
            if true.size == 0:
                self.inconclusive(f"sample {sample.name} holds no events")
            energy = float(np.median(true))
            if np.any(np.abs(true - energy) > 1e-6 * energy):
                raise ValueError(
                    f"sample {sample.name}: its events do not all have one true energy"
                )
            points.append(
                {
                    "sample": sample.name,
                    "position": position,  # the samples of one name differ by their energy
                    "energy": round(energy, 6),
                    "active": active,
                    "passive": passive,
                }
            )
        if points:
            for kind in ("active", "passive"):
                widened = calo_layers.same_layers([p[kind] for p in points])
                for point, energies in zip(points, widened, strict=True):
                    point[kind] = energies
        points.sort(key=lambda p: p["energy"])
        energies = [p["energy"] for p in points]
        if len(set(energies)) != len(energies):
            raise ValueError(f"two samples have the same energy: {energies}")
        return points

    def _join_layers(self, halves, calibrates) -> list[str]:
        """Joins, in the events of all ``halves``, the outermost layers that the calibration events
        (the even ones of the samples that ``calibrates`` marks) barely reach. Returns the layers
        of each sampling fraction, ``10`` or ``10+11``."""
        kinds = ("active", "passive")
        parts = [part for half in halves for part in half]
        reached = np.any([(part[k] > 0).any(axis=0) for part in parts for k in kinds], axis=0)
        energy = sum(
            even[k].sum(axis=0)
            for (even, _), used in zip(halves, calibrates, strict=True)
            if used
            for k in kinds
        )
        if not np.sum(energy) > 0:
            self.inconclusive("no calibration: the calibration events left no energy in it")
        groups = sampling_calibration.layer_groups(energy, reached)
        for part in parts:
            part.update({k: sampling_calibration.joined(part[k], groups) for k in kinds})
        return ["+".join(map(str, group)) for group in groups]

    def _halves(self, point, minimum):
        """The even-numbered events of ``point`` (calibration) and the odd-numbered ones
        (measurement), each with at least ``minimum``."""
        even = {k: point[k][0::2] for k in ("active", "passive")}
        odd = {k: point[k][1::2] for k in ("active", "passive")}
        if len(odd["active"]) < minimum or len(even["active"]) < minimum:
            self.inconclusive(
                f"{point['sample']} at {point['energy']:g} GeV: {len(point['active'])} events, "
                f"fewer than {2 * minimum} ({minimum} in each half)"
            )
        return even, odd
