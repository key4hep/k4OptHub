"""``calo.energy_resolution``: the energy resolution of a sampling calorimeter for single particles,
calibrated layer by layer from the same candidate's events, and its energy dependence.

**For which calorimeters.** Those ``calo.layer_energies`` applies to: its calibration is the
sampling fraction of each layer, which needs the passive deposits. All cells of the collection
are summed (no clustering, no noise), so it measures single particles well inside one
calorimeter, not near a boundary to another one.

It combines the samples of one particle at several energies, each measured by
``calo.layer_energies`` (role ``points``):

1. **Calibration**, on the even-numbered events of the samples whose energy is in
   ``calibration_energies`` (all, by default): the sampling fraction of each layer
   (``sampling_calibration.py``).
2. **Reconstruction**, of the odd-numbered events of every sample: E_rec = sum_l E_active,l / SF_l.
   Calibration and measurement never share an event; the true energy is used only to label each
   sample.
3. **Resolution** at each energy: the width sigma of the Gaussian core of E_rec / E_true and its
   mean, the response (``resolution_fit.core``), with the plain mean and RMS beside them.
4. **Fit** of sigma/<E_rec> = sqrt(a^2/E + c^2) (``resolution_fit.fit``).
5. **Uncertainties**: the whole procedure (calibration included) repeated on ``bootstrap``
   resamplings of the events; the spread of each result over them is its uncertainty, and the
   correlation of a and c is theirs.

What it measures is the resolution of the deposited energy, calibrated with sampling fractions:
without electronic noise, clustering or a correction for the energy lost before the calorimeter.
The calibration is valid for the candidate it was made on only.

A sample whose events do not all have the same true energy, too few events, or a calibration that
cannot be made (no energy recorded in the passive material) makes the evaluation invalid with a
message. A fitted term at its bound of 0 is a valid result: the data do not resolve it, and its
one-sided 95% upper limit is reported with it.
"""

from __future__ import annotations

import json

import numpy as np
from k4opt.evaluation import EvaluationResult, Evaluator, Measurement, Role

import resolution_fit
import sampling_calibration

STAGE = "analysis"


def energy_label(energy: float) -> str:
    """``10gev``, ``45p6gev``: an energy in a metric's name."""
    return f"{energy:g}".replace(".", "p") + "gev"


class EnergyResolution(Evaluator):
    name, version = "calo.energy_resolution", "1"
    roles = {"points": Role(many=True, artifacts=("layers",))}
    settings = {
        "calibration_energies": [],  # GeV; empty: every energy
        "reference_energies": [10.0, 45.6, 100.0],  # GeV: sigma/E from the fit is reported there
        "window": 2.0,  # the core: within +-window sigma
        "bootstrap": 200,
        "min_events": 50,  # per sample, in each half
    }
    metrics = {
        (STAGE, "stochastic_term"): "% sqrt(GeV)",
        (STAGE, "constant_term"): "%",
        (STAGE, "stochastic_constant_correlation"): "1",
        (STAGE, "fit_chi2_per_ndf"): "1",
        (STAGE, "mean_sampling_fraction"): "1",
    }
    artifacts = {
        "summary": "every energy point, the sampling fractions, the fit and the bootstrap; JSON",
        "figure": "resolution, response, sampling fractions and E_rec/E distributions; PNG",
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

    def evaluate(self, request):
        s = request.settings
        points = self._points(request)
        energies = np.array([p["energy"] for p in points])
        chosen = set(map(float, s["calibration_energies"])) or set(energies.tolist())
        unknown = chosen - set(energies.tolist())
        if unknown:
            self.invalid(f"calibration_energies {sorted(unknown)} GeV are no sample's energy")

        def calibrate(calibration):
            active = np.concatenate([c["active"] for c in calibration])
            passive = np.concatenate([c["passive"] for c in calibration])
            return sampling_calibration.sampling_fractions(active, passive)

        def measure(fractions, evaluation):
            cores = []
            for point, events in zip(points, evaluation, strict=True):
                ratio = sampling_calibration.reconstruct(events["active"], fractions)
                cores.append(resolution_fit.core(ratio / point["energy"], s["window"]))
            return cores

        halves = [self._halves(p, s["min_events"]) for p in points]
        calibration = [h[0] for h, p in zip(halves, points, strict=True) if p["energy"] in chosen]
        evaluation = [h[1] for h in halves]
        try:
            fractions = calibrate(calibration)
        except ValueError as exc:
            self.invalid(f"no calibration: {exc}")
        cores = measure(fractions, evaluation)
        bad = [p["sample"] for p, c in zip(points, cores, strict=True) if not c.converged]
        if bad:
            self.invalid(f"the core of the E_rec/E distribution did not converge for {bad}")
        response = np.array([c.mean for c in cores])
        resolution = np.array([c.sigma / c.mean for c in cores])

        # the bootstrap: everything again on resampled events, the calibration included
        rng = np.random.default_rng(request.seed if request.seed is not None else 0)

        def resample(events):
            pick = rng.integers(0, len(events["active"]), len(events["active"]))
            return {k: v[pick] for k, v in events.items()}

        replicas = []
        for _ in range(s["bootstrap"]):
            sf = calibrate([resample(c) for c in calibration])
            replica = measure(sf, [resample(e) for e in evaluation])
            if not all(c.converged for c in replica):
                continue
            replicas.append(
                (np.array([c.sigma / c.mean for c in replica]), np.array([c.mean for c in replica]))
            )
        if len(replicas) < 0.9 * s["bootstrap"]:
            self.invalid(
                f"the core did not converge in {s['bootstrap'] - len(replicas)} of "
                f"{s['bootstrap']} bootstrap resamplings: too few events for a stable width"
            )
        boot_resolution = np.array([r for r, _ in replicas])
        boot_response = np.array([m for _, m in replicas])
        uncertainty = boot_resolution.std(axis=0, ddof=1)

        try:
            nominal = resolution_fit.fit(energies, resolution, uncertainty)
        except ValueError as exc:
            self.invalid(str(exc))
        terms = []
        for r in boot_resolution:
            try:
                f = resolution_fit.fit(energies, r, uncertainty)
            except ValueError:
                continue
            terms.append((f.a, f.c))
        terms = np.array(terms)
        if len(terms) < 0.9 * len(boot_resolution):
            self.invalid("the fit of a and c failed in more than 10% of the bootstrap resamplings")
        sigma_a, sigma_c = terms.std(axis=0, ddof=1)
        correlation = float(np.corrcoef(terms.T)[0, 1])

        measurements = [
            Measurement(STAGE, "stochastic_term", 100 * nominal.a, "% sqrt(GeV)", 100 * sigma_a),
            Measurement(STAGE, "constant_term", 100 * nominal.c, "%", 100 * sigma_c),
            Measurement(STAGE, "stochastic_constant_correlation", correlation, "1"),
            Measurement(STAGE, "fit_chi2_per_ndf", nominal.chi2 / max(nominal.ndf, 1), "1"),
            Measurement(STAGE, "mean_sampling_fraction", float(np.mean(fractions)), "1"),
        ]
        if nominal.c_at_zero:
            measurements.append(
                Measurement(
                    STAGE,
                    "constant_term_upper_limit",
                    100 * float(np.quantile(terms[:, 1], 0.95)),
                    "%",
                )
            )
        for reference in s["reference_energies"]:
            at = resolution_fit.model(np.array([reference]), *terms.T)  # every replica
            value = float(resolution_fit.model(np.array([reference]), nominal.a, nominal.c)[0])
            measurements.append(
                Measurement(
                    STAGE,
                    f"resolution_at_{energy_label(reference)}",
                    100 * value,
                    "%",
                    100 * float(at.std(ddof=1)),
                )
            )
        for i, point in enumerate(points):
            label = energy_label(point["energy"])
            measurements += [
                Measurement(
                    STAGE,
                    f"measured_resolution_{label}",
                    100 * resolution[i],
                    "%",
                    100 * uncertainty[i],
                ),
                Measurement(
                    STAGE,
                    f"response_{label}",
                    response[i],
                    "1",
                    float(boot_response[:, i].std(ddof=1)),
                ),
            ]

        summary = {
            "measured": "simulation-level single-particle energy resolution, calibrated with "
            "per-layer sampling fractions; no electronic noise, no clustering, no correction "
            "for energy lost before the calorimeter",
            "sampling_fractions": fractions.tolist(),
            "calibration_energies_gev": sorted(chosen),
            "points": [
                {
                    "sample": p["sample"],
                    "energy_gev": p["energy"],
                    "events_calibration": len(h[0]["active"]),
                    "events_measurement": len(h[1]["active"]),
                    "events_in_core": c.count,
                    "response": c.mean,
                    "resolution": float(r),
                    "resolution_uncertainty": float(u),
                    "mean_ratio": float(
                        np.mean(sampling_calibration.reconstruct(h[1]["active"], fractions))
                        / p["energy"]
                    ),
                    "rms_ratio": float(
                        np.std(sampling_calibration.reconstruct(h[1]["active"], fractions))
                        / p["energy"]
                    ),
                }
                for p, h, c, r, u in zip(
                    points, halves, cores, resolution, uncertainty, strict=True
                )
            ],
            "fit": {
                "model": "sigma/E = sqrt(a^2/E + c^2)",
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
            "bootstrap": {"requested": s["bootstrap"], "used": len(terms)},
        }
        summary_path = request.workdir / "summary.json"
        summary_path.write_text(json.dumps(summary, indent=1), encoding="utf-8")
        figure_path = request.workdir / "resolution.png"
        self._figure(
            figure_path,
            points,
            halves,
            fractions,
            energies,
            resolution,
            uncertainty,
            response,
            nominal,
        )
        return EvaluationResult.valid(
            measurements, artifacts={"summary": summary_path, "figure": figure_path}
        )

    def _points(self, request):
        """Each sample's events (from ``calo.layer_energies``), with its one true energy."""
        points = []
        for item in request.roles["points"]:
            with np.load(item.artifacts["layers"].path) as data:
                events = {k: data[k] for k in ("active", "passive", "energy")}
            true = events["energy"]
            if true.size == 0:
                self.invalid(f"sample {item.sample} holds no events")
            energy = float(np.median(true))
            if np.any(np.abs(true - energy) > 1e-6 * energy):
                self.invalid(f"sample {item.sample}: its events do not all have one true energy")
            points.append(
                {
                    "sample": item.sample,
                    "energy": round(energy, 6),
                    "active": events["active"],
                    "passive": events["passive"],
                }
            )
        points.sort(key=lambda p: p["energy"])
        energies = [p["energy"] for p in points]
        if len(set(energies)) != len(energies):
            self.invalid(f"two samples have the same energy: {energies}")
        if len(points) < 3:
            self.invalid(f"{len(points)} energies; the fit of a and c needs at least 3")
        return points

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

    def _figure(
        self, path, points, halves, fractions, energies, resolution, uncertainty, response, nominal
    ):
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(2, 2, figsize=(11, 8.5))
        grid = np.geomspace(energies.min() * 0.8, energies.max() * 1.2, 200)
        ax[0, 0].errorbar(energies, 100 * resolution, 100 * uncertainty, fmt="o", color="k")
        ax[0, 0].plot(
            grid,
            100 * resolution_fit.model(grid, nominal.a, nominal.c),
            "-",
            label=f"a = {100 * nominal.a:.2f}% sqrt(GeV), c = {100 * nominal.c:.2f}%",
        )
        ax[0, 0].set(xscale="log", xlabel="E [GeV]", ylabel="sigma / <E_rec> [%]")
        ax[0, 0].legend()
        ax[0, 1].plot(energies, response, "o-", color="k")
        ax[0, 1].axhline(1.0, color="0.6", lw=0.8)
        ax[0, 1].set(xscale="log", xlabel="E [GeV]", ylabel="<E_rec> / E (core)")
        ax[1, 0].plot(np.arange(len(fractions)), fractions, "o-", color="k")
        ax[1, 0].set(xlabel="layer", ylabel="sampling fraction")
        for point, (_, odd) in zip(points, halves, strict=True):
            ratio = sampling_calibration.reconstruct(odd["active"], fractions) / point["energy"]
            ax[1, 1].hist(ratio, bins=60, histtype="step", label=f"{point['energy']:g} GeV")
        ax[1, 1].set(xlabel="E_rec / E", ylabel="events", yscale="log")
        ax[1, 1].legend(fontsize="small")
        fig.tight_layout()
        fig.savefig(path, dpi=110)
        plt.close(fig)
