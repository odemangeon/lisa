"""Characterize the legacy RV convention without changing production or references.

Run with the qualified reference environment. JSON goes to stdout. The
experimental comparison builds a separate WASP-151 posterior with a temporary
RV-emitter binding that interprets the named components in their physical order.
"""

from dataclasses import dataclass
from importlib.metadata import version
import json
from math import atan2, cos, degrees, hypot, pi, sin, sqrt
from unittest.mock import patch

import batman
import numpy as np
from numpy.typing import NDArray
from radvel.kepler import cext, rv_drive
from radvel.orbit import timeperi_to_timetrans, timetrans_to_timeperi
from scipy.optimize import minimize_scalar

from lisa import Posterior
from lisa.posterior.exoplanet.model.convert import gettp_fast
from lisa.posterior.exoplanet.model.gravgroup import datasim_creator_rv as rv_emitter
from lisa.tools.function_from_text_toolbox import FunctionBuilder

from .comparison import Tolerance, capture
from .legacy_probes import legacy_probes
from .legacy_reference import HERE, open_reference


RV_DATASETS = ("RV_WASP-151_CORALIE_0", "RV_WASP-151_SOPHIE_0")
LC_DATASET = "LC_WASP-151_EulerCam_0"
COMPONENTS = {
    "circular": (0.0, 0.0),
    "low_q1": (0.002, 0.009),
    "moderate_q2": (-0.12, 0.25),
    "moderate_q3": (-0.30, -0.07),
    "moderate_q4": (0.19, -0.34),
    "zero_cos_pos": (0.0, 0.2),
    "zero_cos_neg": (0.0, -0.2),
    "zero_sin_pos": (0.2, 0.0),
    "zero_sin_neg": (-0.2, 0.0),
    "equal_components": (0.15, 0.15),
}


@dataclass(frozen=True)
class Orbit:
    """Elliptic orbit with period and transit epoch in days, angle in radians,
    and positive receding stellar reflex semi-amplitude in km/s.
    """

    period: float
    tic: float
    eccentricity: float
    omega: float
    amplitude: float

    def mean_at_true(self, true: float) -> float:
        """Return the signed mean anomaly in radians for a true anomaly."""
        ecc = self.eccentricity
        eccentric = atan2(sqrt(1 - ecc * ecc) * sin(true), ecc + cos(true))
        return eccentric - ecc * sin(eccentric)

    @property
    def tp(self) -> float:
        """Return the periastron epoch nearest to the nominal transit, in days."""
        return self.tic - self.period / (2 * pi) * self.mean_at_true(pi / 2 - self.omega)

    def longitude_epoch(self, longitude: float) -> float:
        """Return the epoch in days of a longitude in the cycle from tic."""
        delta_mean = self.mean_at_true(longitude - self.omega) - self.mean_at_true(pi / 2 - self.omega)
        return self.tic + self.period * (delta_mean % (2 * pi)) / (2 * pi)

    def velocity(self, times: NDArray[np.float64]) -> NDArray[np.float64]:
        """Return one offset-free stellar RV per time, in km/s.

        Solve E - e sin(E) = M by monotonic bisection on [-pi, pi],
        then reconstruct the signed true anomaly by atan2.
        """
        ecc = self.eccentricity
        mean = (2 * pi * (times - self.tp) / self.period + pi) % (2 * pi) - pi
        lower = np.full_like(mean, -pi)
        upper = np.full_like(mean, pi)
        for _ in range(60):
            midpoint = (lower + upper) / 2
            below = midpoint - ecc * np.sin(midpoint) < mean
            lower = np.where(below, midpoint, lower)
            upper = np.where(below, upper, midpoint)
        eccentric = (lower + upper) / 2
        np.testing.assert_allclose(eccentric - ecc * np.sin(eccentric), mean, rtol=0, atol=2e-15)
        true = np.arctan2(np.sqrt(1 - ecc * ecc) * np.sin(eccentric), np.cos(eccentric) - ecc)
        return self.amplitude * (np.cos(true + self.omega) + ecc * cos(self.omega))


def rv_orbit(point: dict[str, float], *, swapped: bool = False) -> Orbit:
    """Reconstruct e and omega from the named vector, optionally emulating the observed swap."""
    x, y = point["b_ecosw"], point["b_esinw"]
    return Orbit(point["b_P"], point["b_tic"], hypot(x, y), atan2(x, y) if swapped else atan2(y, x), point["b_K"])


def difference(delta: NDArray[np.float64]) -> dict[str, float]:
    """Return maximum absolute and RMS differences in the input units."""
    return {"max": float(np.max(np.abs(delta))), "rms": float(np.sqrt(np.mean(delta**2)))}


def generated_component(posterior: Posterior, dataset: str, component: str, point: dict[str, float],
                        times: NDArray[np.float64]) -> NDArray[np.float64]:
    """Evaluate the public generated predictor using its own free parameter order."""
    model_key = posterior.model.get_instmod_fullname(dataset_name=dataset)
    entry = posterior.datasimulators.instrument_db[model_key][component]
    names = entry.param_model_names_list
    values, _ = posterior.compute_model(times, dataset, np.array([point[name] for name in names]), names, key_obj=component)
    return values


def projected_minimum(orbit: Orbit, cosinc: float) -> dict[str, float]:
    """Locate the front-hemisphere sky separation minimum near nominal transit.

    Returns the longitude in radians, projected separation in units of the
    semimajor axis, and time offset from the edge-on phase origin in days.
    """
    def separation_sq(longitude: float) -> float:
        """Evaluate (sky separation / semimajor axis) squared."""
        e = orbit.eccentricity
        radius = (1 - e * e) / (1 + e * cos(longitude - orbit.omega))
        return radius**2 * (cos(longitude)**2 + (cosinc * sin(longitude))**2)

    center = minimize_scalar(separation_sq, bounds=(pi / 4, 3 * pi / 4), method="bounded", options={"xatol": 1e-12})
    offset_mean = orbit.mean_at_true(center.x - orbit.omega) - orbit.mean_at_true(pi / 2 - orbit.omega)
    return {"longitude_rad": float(center.x), "separation_over_a": sqrt(center.fun),
            "offset_days": orbit.period * offset_mean / (2 * pi)}


def case_comparison(posterior: Posterior, point: dict[str, float], cosinc: float) -> dict:
    """Compare library and generated curves on a full orbit with exact event samples."""
    intended, legacy = rv_orbit(point), rv_orbit(point, swapped=True)
    longitudes = (0, pi / 2, pi, 3 * pi / 2)  # RV max, inferior, RV min, superior.
    events = [orbit.longitude_epoch(u) for orbit in (intended, legacy) for u in longitudes]
    grid = np.unique(np.r_[np.linspace(intended.tic, intended.tic + intended.period, 1025), events])
    expected, swapped = intended.velocity(grid), legacy.velocity(grid)
    generated = generated_component(posterior, RV_DATASETS[0], "b_keprv", point, grid)
    rtol, atol = Tolerance.MODEL.value
    np.testing.assert_allclose(generated, swapped, rtol=rtol, atol=atol)
    np.testing.assert_allclose(intended.velocity(np.array([intended.tic])),
                               [intended.amplitude * point["b_ecosw"]], rtol=rtol, atol=atol)
    if intended.eccentricity == 0:
        circular = -intended.amplitude * np.sin(2 * pi * (grid - intended.tic) / intended.period)
        np.testing.assert_allclose(expected, circular, rtol=rtol, atol=atol)

    details = {}
    for label, orbit, oracle in (("named", intended, expected), ("swapped", legacy, swapped)):
        rv_tp = timetrans_to_timeperi(orbit.tic, orbit.period, orbit.eccentricity, orbit.omega)
        library = rv_drive(grid, [orbit.period, rv_tp, orbit.eccentricity, orbit.omega, orbit.amplitude], use_c_kepler_solver=True)
        np.testing.assert_allclose(library, oracle, rtol=rtol, atol=atol)
        back = timeperi_to_timetrans(rv_tp, orbit.period, orbit.eccentricity, orbit.omega)
        params = batman.TransitParams()
        params.t0, params.per, params.ecc, params.w = orbit.tic, orbit.period, orbit.eccentricity, degrees(orbit.omega)
        params.inc, params.a, params.rp, params.limb_dark, params.u = 90., 8., 0.1, "uniform", []
        transit = batman.TransitModel(params, grid)
        tsec = transit.get_t_secondary(params)
        event_errors = {
            "radvel_tp_minus_oracle_days": float(rv_tp - orbit.tp),
            "lisa_tp_minus_oracle_days": gettp_fast(orbit.period, orbit.tic, orbit.eccentricity, orbit.omega) - orbit.tp,
            "batman_tp_minus_oracle_days": float(transit.get_t_periastron(params) - orbit.tp),
            "batman_secondary_minus_oracle_mod_days": float((tsec - orbit.longitude_epoch(3 * pi / 2) + orbit.period / 2) % orbit.period - orbit.period / 2),
            "radvel_roundtrip_tic_minus_input_days": float(back - orbit.tic),
        }
        np.testing.assert_allclose(list(event_errors.values()), 0., rtol=0, atol=4 * np.spacing(orbit.tic))
        details[label] = {"omega_deg": degrees(orbit.omega), "tp_days": orbit.tp,
                          "events_days": [orbit.longitude_epoch(u) for u in longitudes],
                          "rv_at_tic_km_s": float(oracle[np.searchsorted(grid, orbit.tic)]),
                          "library_minus_oracle_km_s": difference(library - oracle), "epoch_errors": event_errors}

    return {"inputs": {name: point[name] for name in ("b_P", "b_tic", "b_ecosw", "b_esinw", "b_K")},
            "eccentricity": intended.eccentricity, "angles_and_epochs": details, "grid_points": int(grid.size),
            "generated_minus_named_km_s": difference(generated - expected),
            "generated_minus_swapped_km_s": difference(generated - swapped),
            "projected_minimum": projected_minimum(intended, cosinc)}


def likelihoods(posterior: Posterior, point: dict[str, float]) -> dict:
    """Return R02 natural-log densities, including the actual shared RV GP group."""
    labels = ["posterior/all", "group/GP1D/RV", *[f"likelihood/{name}" for name in RV_DATASETS]]
    probes = legacy_probes(posterior)
    observed = capture({label: probes[label] for label in labels}, point)
    posterior_logp, joint_loglike, prior = observed["posterior/all"].value
    return {"posterior": posterior_logp, "joint_loglike": joint_loglike, "prior": prior,
            **{label: observed[label].value for label in labels[1:]}}


def main() -> None:
    """Print installed versions, generated code and fixed-point characterization as JSON."""
    fixture = json.loads((HERE / "reference_inputs.json").read_text())["cases"]["wasp-151"]
    point = fixture["named_vector"]
    full_text = FunctionBuilder.get_full_function_text
    generated = {}

    def capture_text(builder: FunctionBuilder, shortname: str) -> str:
        """Record the exact emitted single-dataset component text returned to exec."""
        code = full_text(builder, shortname)
        for label in ("RV_sim_b_keprv_RV_WASP151_CORALIE_0", "LC_sim_b_tr_LC_WASP151_EulerCam_0"):
            if code.lstrip().startswith(f"def {label}("):
                generated[label] = code
        return code

    with patch.object(FunctionBuilder, "get_full_function_text", capture_text), open_reference("wasp-151", fixture) as (posterior, options, _):
        representative = {
            label: case_comparison(posterior, dict(point, b_P=4.5, b_tic=100.25, b_K=0.086,
                                                 b_ecosw=x, b_esinw=y), 0.0)
            for label, (x, y) in COMPONENTS.items()
        }
        wasp = case_comparison(posterior, point, point["b_cosinc"])
        wasp["legacy_densities"] = likelihoods(posterior, point)
        observed = {}
        for dataset_name in RV_DATASETS:
            item = posterior.dataset_db[dataset_name]
            dates = item.get_time()
            observed[dataset_name] = (dates, item.get_data_err(), generated_component(posterior, dataset_name, "b_keprv", point, dates))
        times = point["b_tic"] + np.linspace(-0.2, 0.2, 101)
        lc = generated_component(posterior, LC_DATASET, "b_tr", point, times)
        lc_key = posterior.model.get_instmod_fullname(dataset_name=LC_DATASET)
        ns = posterior.datasimulators.instrument_db[lc_key]["b_tr"].function.__globals__
        bat_params = ns["params_b_LC_EulerCam_inst0"]
        wasp["generated_batman"] = {key: getattr(bat_params, key) for key in ("t0", "per", "w", "ecc", "inc", "a", "rp")}
        sampling = options["SuperSamps_LC"]["LC_EulerCam_inst0"]
        wasp["batman_flux_checks"] = {}
        for label, cosinc in (("qualified", point["b_cosinc"]), ("edge_on_control", 0.0)):
            flux = generated_component(posterior, LC_DATASET, "b_tr", dict(point, b_cosinc=cosinc), times)
            direct = batman.TransitModel(bat_params, times, supersample_factor=sampling["supersamp"],
                                         exp_time=sampling["exptime"]).light_curve(bat_params) - 1
            rtol, atol = Tolerance.MODEL.value
            np.testing.assert_allclose(flux, direct, rtol=rtol, atol=atol)
            wasp["batman_flux_checks"][label] = {"minimum_relative_flux": float(1 + np.min(flux)),
                                                "generated_minus_direct": difference(flux - direct)}

    def intended_angle(emitted_sine: float, emitted_cosine: float) -> float:
        """Use the named angle at the RV emitter's existing reversed call boundary."""
        return atan2(emitted_sine, emitted_cosine)

    with patch.object(rv_emitter, "getomega_fast", intended_angle), open_reference("wasp-151", fixture) as (alternative, _, _):
        wasp["experimental_densities"] = likelihoods(alternative, point)
        wasp["experimental_minus_legacy_lc_flux"] = difference(generated_component(alternative, LC_DATASET, "b_tr", point, times) - lc)
        oracle = rv_orbit(point)
        orbit_grid = np.linspace(oracle.tic, oracle.tic + oracle.period, 1025)
        experiment = generated_component(alternative, RV_DATASETS[0], "b_keprv", point, orbit_grid)
        rtol, atol = Tolerance.MODEL.value
        np.testing.assert_allclose(experiment, oracle.velocity(orbit_grid), rtol=rtol, atol=atol)
        wasp["experimental_minus_oracle_full_orbit_km_s"] = difference(experiment - oracle.velocity(orbit_grid))
        wasp["observed_rv"] = {}
        for label, (dates, errors, old) in observed.items():
            new = generated_component(alternative, label, "b_keprv", point, dates)
            np.testing.assert_allclose(new, oracle.velocity(dates), rtol=rtol, atol=atol)
            wasp["observed_rv"][label] = {
                "rows": int(dates.size), "experimental_minus_legacy_m_s": difference(1000 * (new - old)),
                "quoted_sigma_m_s_min_median_max": [1000 * float(f(errors)) for f in (np.min, np.median, np.max)],
                "difference_in_quoted_sigma": difference((new - old) / errors),
            }

    if len(generated) != 2:
        raise AssertionError(f"Expected both generated components, found {list(generated)}")
    print(json.dumps({"radvel": version("radvel"), "radvel_native_solver": cext, "batman_package": version("batman-package"),
                      "generated_source": generated, "representative": representative, "wasp-151": wasp}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
