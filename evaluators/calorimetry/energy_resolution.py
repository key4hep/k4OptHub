"""``calo.energy_resolution``: the energy resolution of a sampling calorimeter for single particles,
calibrated layer by layer from the same candidate's events, and its energy dependence.

**For which calorimeters.** Layered sampling calorimeters whose readout records the passive
material too, in the same hit collection as the active material, with the layer and whether a hit
is active in the cell ID: its calibration is the sampling fraction of each layer, which needs the
passive deposits. In Key4hep today, these are the noble-liquid calorimeters of ALLEGRO once their
absorbers are made sensitive; not CLD's silicon-tungsten ECAL, IDEA's dual-readout calorimeter or
crystals. All cells of the collection are summed (no clustering, no noise), so it measures single
particles well inside one calorimeter, not near a boundary to another one.

It reads the simulated hits of one particle at several energies, one sample per energy (role
``energies``), and needs no other evaluator. How the cell IDs are encoded is read from the
simulation's file, and the layers go up to the outermost one hit in any sample:

1. **Calibration**, on the even-numbered events of the samples whose energy is in
   ``calibration_energies`` (all, by default): the sampling fraction of each layer
   (``sampling_calibration.py``). The outermost layers that hold less than 0.1% of the energy are
   calibrated together with the layer before them.
2. **Reconstruction**, of the odd-numbered events of every sample: E_rec = sum_l E_active,l / SF_l.
   Calibration and measurement never share an event; the true energy is used only to label each
   sample.
3. **Resolution** at each energy: the width sigma of the Gaussian core of E_rec / E_true and its
   mean, the response (``resolution_fit.core``), with the plain mean and RMS beside them.
4. **Fit** of sigma/<E_rec> = sqrt(a^2/E + c^2) (``resolution_fit.fit``).
5. **Uncertainties**: the whole procedure (calibration included) repeated on ``bootstrap``
   resamplings of the events; the spread of each result over them is its uncertainty, and the
   correlation of a and c is theirs. The energies share one calibration, so their resolutions
   are correlated: the fit takes the full covariance of the points from the bootstrap, and its
   chi^2 is that of the correlated points.

**Metrics a study can use** (objectives, constraints): ``stochastic_term``, ``constant_term``,
their correlation, ``fit_chi2_per_ndf``, ``sampling_fraction`` (the active over all
deposited energy of the calibration events), ``linearity`` (the largest deviation of the response
at any energy from its mean) and sigma/E from the fit at each of the
``reference_energies`` (``resolution_at_10gev``, ``resolution_at_45p6gev``, ... by default; with
a k4opt that knows ``metrics_for``). The
resolution and response measured at each sample's energy (``measured_resolution_<E>gev``,
``response_<E>gev``) depend on the samples of the problem: they are recorded as diagnostics.

What it measures is the resolution of the deposited energy, calibrated with sampling fractions:
without electronic noise, clustering or a correction for the energy lost before the calorimeter.
The calibration is valid for the candidate it was made on only.

A sample whose events do not all have the same true energy, too few events, or a calibration that
cannot be made (no energy recorded in the passive material) makes the evaluation invalid with a
message. A file without the collections or the encoding of its cell IDs, with another number of
events than simulated, or with an event that does not hold exactly one generated particle fails
it. A fitted term at its bound of 0 is a valid result: the data do not resolve it, and its
one-sided 95% upper limit is reported with it.
"""

from __future__ import annotations

import json
import math

import numpy as np
from k4opt.evaluation import (
    Collection,
    EvaluationContractError,
    EvaluationResult,
    Evaluator,
    Measurement,
    Metric,
    Role,
    Setting,
)

import calo_layers
import resolution_fit
import sampling_calibration

STAGE = "analysis"


def energy_label(energy: float) -> str:
    """``10gev``, ``45p6gev``: an energy in a metric's name."""
    return f"{energy:g}".replace(".", "p") + "gev"


def unusable(energies) -> str | None:
    """Why ``energies`` cannot be reference energies, if they cannot: each must be a positive,
    finite number of GeV, and name a metric of its own (45.6 and 45.600001 would not)."""
    bad = [
        e
        for e in energies
        if isinstance(e, bool) or not isinstance(e, (int, float)) or not math.isfinite(e) or e <= 0
    ]
    if bad:
        return f"reference_energies must be positive numbers (GeV), got {bad}"
    labels = [energy_label(e) for e in energies]
    alike = sorted(
        {f"{e} ({lb})" for e, lb in zip(energies, labels, strict=True) if labels.count(lb) > 1}
    )
    if alike:
        return f"reference_energies {', '.join(alike)} name the same metric: give each energy once"
    return None


def calibrate(calibration, names=None):
    """Step 1 of the module: the sampling fraction of each layer, from the ``calibration`` events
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
    """Steps 2 and 3 of the module: E_rec / E_true of each sample's ``measurement`` events,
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


class EnergyResolution(Evaluator):
    name, version = "calo.energy_resolution", "1"
    title = "Calorimeter energy resolution"
    about = (
        "Half of the events calibrate the calorimeter layer by layer with its sampling fractions, "
        "the other half are measured. Electronic noise and clustering are left out, and energy "
        "lost before the calorimeter is not corrected for."
    )
    labels = {
        "Detector": ["ECAL"],
        "Technology": ["Noble liquid"],
        "Events": ["Single particles"],
        "Measures": ["Energy resolution"],
    }
    roles = {
        "energies": Role(
            many=True, stage="simulation", about="One particle at three or more energies"
        )
    }
    collections = {
        "hits": Collection("SimCalorimeterHit", about="The simulated hits of the calorimeter"),
        "particles": Collection(
            "MCParticle", default="MCParticles", about="The generated particles"
        ),
    }
    settings = {
        "layer_field": Setting("layer", about="Field of the cell ID that counts the layers"),
        "active_field": Setting(
            "type", about="Field of the cell ID that tells active from passive"
        ),
        "active_value": Setting(0, about="What that field is in the active material"),
        "calibration_energies": Setting([], about="Energies to calibrate with, in GeV; none: all"),
        "reference_energies": Setting(
            [10.0, 45.6, 100.0], about="Energies to report the fitted resolution at, in GeV"
        ),
        "window": Setting(2.0, about="Half width of the Gaussian core, in standard deviations"),
        "bootstrap": Setting(200, about="Number of resamplings for the uncertainties"),
        "min_events": Setting(50, about="Fewest events per sample, in each half"),
    }
    metrics = {
        (STAGE, "stochastic_term"): Metric(
            "% sqrt(GeV)",
            about="The part that falls with energy: a in sigma/E = sqrt(a^2/E + c^2)",
        ),
        (STAGE, "constant_term"): Metric(
            "%",
            about="The part that stays at high energy: c in sigma/E = sqrt(a^2/E + c^2)",
        ),
        (STAGE, "stochastic_constant_correlation"): Metric(
            "1", about="Correlation of the uncertainties of the stochastic and the constant term"
        ),
        (STAGE, "fit_chi2_per_ndf"): Metric(
            "1", about="Chi-square of the fit per degree of freedom; near 1 for a good fit"
        ),
        (STAGE, "sampling_fraction"): Metric(
            "1", about="Share of the energy deposited in the calorimeter that is in active material"
        ),
        (STAGE, "linearity"): Metric(
            "1",
            about="Largest relative deviation of the response at one energy from the mean response",
        ),
    }
    artifacts = {
        "summary": "every energy point (with its E_rec/E distribution), the sampling fractions, "
        "the fit and the bootstrap; JSON",
    }

    @classmethod
    def metrics_for(cls, settings):
        """sigma/E from the fit at each reference energy: resolution_at_10gev, ...; reference
        energies that name no metric of their own are refused as the session opens."""
        wrong = unusable(settings["reference_energies"])
        if wrong:
            raise EvaluationContractError(wrong)
        return {
            (STAGE, f"resolution_at_{energy_label(e)}"): Metric(
                "%", about=f"Energy resolution sigma/E at {e:g} GeV, from the fit"
            )
            for e in settings["reference_energies"]
        }

    @classmethod
    def check(cls, request):
        super().check(request)
        s = request.settings
        if s["bootstrap"] < 20:
            cls.reject("bootstrap must be at least 20 resamplings to estimate uncertainties")
        if s["window"] <= 0.5:
            cls.reject("window must be larger than 0.5 (standard deviations)")
        if s["min_events"] < 10:
            cls.reject("min_events must be at least 10")
        wrong = unusable(s["reference_energies"])
        if wrong:
            cls.reject(wrong)

    def evaluate(self, request):
        s = request.settings
        points = self._points(request)
        energies = np.array([p["energy"] for p in points])
        calibration_energies = set(map(float, s["calibration_energies"])) or set(energies.tolist())
        unknown = calibration_energies - set(energies.tolist())
        if unknown:
            self.invalid(f"calibration_energies {sorted(unknown)} GeV are no sample's energy")

        # even-numbered events calibrate, odd-numbered ones are measured
        halves = [self._halves(p, s["min_events"]) for p in points]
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
            self.invalid(f"no calibration: {exc}")
        ratios, cores = measure(fractions, measurement, energies, s["window"])
        bad = [p["sample"] for p, c in zip(points, cores, strict=True) if not c.converged]
        if bad:
            self.invalid(f"the core of the E_rec/E distribution did not converge for {bad}")
        response = np.array([c.mean for c in cores])
        resolution = np.array([c.sigma / c.mean for c in cores])

        # the bootstrap: the same again on resampled events, the calibration included
        rng = np.random.default_rng(request.seed if request.seed is not None else 0)
        failed = {"calibration": 0, "core": 0, "fit": 0}
        boot_response, boot_resolution = [], []
        for _ in range(s["bootstrap"]):
            try:
                replica_fractions = calibrate([resample(c, rng) for c in calibration])
            except ValueError:
                failed["calibration"] += 1
                continue
            _, replica = measure(
                replica_fractions, [resample(m, rng) for m in measurement], energies, s["window"]
            )
            if not all(c.converged for c in replica):
                failed["core"] += 1
                continue
            boot_response.append([c.mean for c in replica])
            boot_resolution.append([c.sigma / c.mean for c in replica])
        self._enough(s["bootstrap"], failed)
        boot_response, boot_resolution = np.array(boot_response), np.array(boot_resolution)
        # the energies share one calibration: their resolutions are correlated, and the fit
        # takes their full covariance
        covariance = np.cov(boot_resolution.T)
        uncertainty = np.sqrt(np.diag(covariance))

        # the fit of sigma/E = sqrt(a^2/E + c^2), to the measurement and to every replica
        try:
            nominal = resolution_fit.fit(energies, resolution, covariance)
        except ValueError as exc:
            self.invalid(str(exc))
        terms = []  # (a, c) of each replica
        for replica in boot_resolution:
            try:
                f = resolution_fit.fit(energies, replica, covariance)
            except ValueError:
                failed["fit"] += 1
                continue
            terms.append((f.a, f.c))
        self._enough(s["bootstrap"], failed)
        terms = np.array(terms)
        sigma_a, sigma_c = spread(terms)
        correlation = float(np.corrcoef(terms.T)[0, 1])

        def measured(metric, value, unit, uncertainty=None):
            return Measurement(STAGE, metric, value, unit, uncertainty)

        # a and c in % (a in % sqrt(GeV)), sigma/E in %
        measurements = [
            measured("stochastic_term", 100 * nominal.a, "% sqrt(GeV)", 100 * sigma_a),
            measured("constant_term", 100 * nominal.c, "%", 100 * sigma_c),
            measured("stochastic_constant_correlation", correlation, "1"),
            measured("fit_chi2_per_ndf", nominal.chi2 / max(nominal.ndf, 1), "1"),
            measured("sampling_fraction", active_share(calibration), "1"),
            measured(
                "linearity",
                float(linearity(response)),
                "1",
                float(spread(linearity(boot_response))),
            ),
        ]
        if nominal.c_at_zero:  # c not resolved: its one-sided 95% upper limit
            limit = float(np.quantile(terms[:, 1], 0.95))
            measurements.append(measured("constant_term_upper_limit", 100 * limit, "%"))
        for e in s["reference_energies"]:
            value = resolution_fit.model(e, nominal.a, nominal.c)
            replicas = resolution_fit.model(e, *terms.T)
            measurements.append(
                measured(
                    f"resolution_at_{energy_label(e)}",
                    100 * float(value),
                    "%",
                    100 * float(spread(replicas)),
                )
            )
        for i, e in enumerate(energies):  # diagnostics: they depend on the problem's samples
            measurements += [
                measured(
                    f"measured_resolution_{energy_label(e)}",
                    100 * resolution[i],
                    "%",
                    100 * uncertainty[i],
                ),
                measured(
                    f"response_{energy_label(e)}", response[i], "1", spread(boot_response[:, i])
                ),
            ]

        summary = {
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
            "bootstrap": {"requested": s["bootstrap"], "used": len(terms), "failed": failed},
            "resolution_covariance": covariance.tolist(),
        }
        summary_path = request.workdir / "summary.json"
        summary_path.write_text(json.dumps(summary, indent=1), encoding="utf-8")
        return EvaluationResult.valid(measurements, artifacts={"summary": summary_path})

    def _enough(self, requested, failed):
        """Invalid unless 90% of the bootstrap resamplings gave a result: too few events for a
        stable calibration, core width or fit otherwise."""
        lost = sum(failed.values())
        if lost > 0.1 * requested:
            reasons = ", ".join(f"{n} in the {k}" for k, n in failed.items() if n)
            self.invalid(
                f"{lost} of {requested} bootstrap resamplings failed ({reasons}): too few events "
                "for a stable calibration and width"
            )

    def _points(self, request):
        """Each sample's events, with its one true energy, sorted by energy."""
        points = []
        for item in request.roles["energies"]:
            file = item.artifacts[item.stage].path
            try:
                data = calo_layers.read(file, request.collections, request.settings, item.events)
            except ValueError as exc:
                self.fail(f"sample {item.sample}: {exc}")
            active, passive, true = data["active"], data["passive"], data["energy"]
            if true.size == 0:
                self.invalid(f"sample {item.sample} holds no events")
            energy = float(np.median(true))
            if np.any(np.abs(true - energy) > 1e-6 * energy):
                self.invalid(f"sample {item.sample}: its events do not all have one true energy")
            points.append(
                {
                    "sample": item.sample,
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
            self.invalid(f"two samples have the same energy: {energies}")
        if len(points) < 3:
            self.invalid(f"{len(points)} energies; the fit of a and c needs at least 3")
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
            self.invalid("no calibration: the calibration events left no energy in the calorimeter")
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
            self.invalid(
                f"sample {point['sample']}: {len(point['active'])} events, fewer than "
                f"{2 * minimum} (min_events {minimum} in each half)"
            )
        return even, odd
