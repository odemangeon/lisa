"""Qualify the corrected generated orbit and WASP-151 RV likelihood."""

from functools import partial
import json
from math import degrees, log, pi
from pathlib import Path
from pprint import pformat
from unittest import TestCase

import numpy as np
from numpy.typing import NDArray

from lisa import Posterior

from .comparison import Tolerance, capture
from .legacy_probes import legacy_probes
from .legacy_reference import HERE, open_reference, prepare_config
from .reader_compatibility import CORRECTED_REFERENCE
from .rv_orbital_convention import COMPONENTS, LC_DATASET, RV_DATASETS, generated_component, rv_orbit


FIXTURE = json.loads((HERE / "reference_inputs.json").read_text())["cases"]["wasp-151"]
MODEL_TOLERANCE = dict(zip(("rtol", "atol"), Tolerance.MODEL.value, strict=True))


def freeze_component(case: str, fixture: dict, scratch: Path, *, frozen: str) -> tuple[Path, dict]:
    """Freeze one named component and give the other an asymmetric informative prior."""
    config, options = prepare_config(case, fixture, scratch)
    name = f"b_{frozen}"
    options["frozens"].append(name)
    options["frozen_values"][name] = {"unit": "w/o unit", "value": fixture["named_vector"][name]}
    free = "esinw" if frozen == "ecosw" else "ecosw"
    options["individual_priors"]["planets"]["b"][free]["args"] = {"mu": 0.06, "sigma": 0.025, "lims": [-0.12, 0.19]}
    config.write_text("".join(f"{key} = {pformat(value, sort_dicts=False)}\n" for key, value in options.items()))
    return config, options


def rv_mean(posterior: Posterior, dataset_name: str, point: dict[str, float],
            grid: NDArray[np.float64]) -> NDArray[np.float64]:
    """Return the oracle Keplerian, stellar constant and instrument offset in km/s."""
    model = posterior.model.get_instmod_fullname(dataset_name=dataset_name)
    # SOPHIE is the fixed zero instrument offset in the hash-verified fixture.
    return rv_orbit(point).velocity(grid) + point["A_v0"] + point.get(f"{model}_DeltaRV", 0.)


def rv_gaussian_density(posterior: Posterior, members: tuple[str, ...], point: dict[str, float]) -> float:
    """Compute the normalized RV GP density with a dense covariance and independent RV mean.

    Times are in days. The covariance has shape (n_rows, n_rows) in squared
    km/s. The WASP-151 shared RV period is tied to LC_P. The diagonal adds the
    squared quoted errors, per-instrument squared jitter, and the qualified
    george 0.4.4 default white-noise variance (1.25e-12 squared km/s).
    """
    dates, residuals, variances = [], [], []
    for member in members:
        dataset = posterior.dataset_db[member]
        model = posterior.model.get_instmod_fullname(dataset_name=member)
        times = dataset.get_time()
        dates.append(times)
        residuals.append(dataset.get_data() - rv_mean(posterior, member, point, times))
        variances.append(dataset.get_data_err()**2 + point[f"{model}_jitter"]**2)
    times = np.concatenate(dates)
    delta = times[:, None] - times[None, :]
    covariance = point["RV_A"]**2 * np.exp(
        -0.5 * (delta / point["RV_tau"])**2
        -0.5 * (np.sin(pi * delta / point["LC_P"]) / point["RV_gamma"])**2
    )
    covariance[np.diag_indices_from(covariance)] += np.concatenate(variances) + 1.25e-12
    lower = np.linalg.cholesky(covariance)
    whitened = np.linalg.solve(lower, np.concatenate(residuals))
    return float(-0.5 * (whitened @ whitened + 2 * np.log(lower.diagonal()).sum() + len(times) * log(2 * pi)))


class RVOrbitalConventionTest(TestCase):
    """Check production bindings against the R15a mathematical oracle."""

    def test_components_and_shared_batman_convention(self) -> None:
        """Verify quadrant/axis controls, full-orbit velocities and the common angle."""
        with open_reference("wasp-151", FIXTURE) as (posterior, _, _):
            model_key = posterior.model.get_instmod_fullname(dataset_name=LC_DATASET)
            entry = posterior.datasimulators.instrument_db[model_key]["b_tr"]
            bat_params = entry.function.__globals__[f"params_b_{model_key}"]
            for label, (ecosw, esinw) in COMPONENTS.items():
                with self.subTest(case=label):
                    point = dict(FIXTURE["named_vector"], b_ecosw=ecosw, b_esinw=esinw, b_cosinc=0.)
                    orbit = rv_orbit(point)
                    extrema = [orbit.longitude_epoch(u) for u in (0., pi)]
                    grid = np.unique(np.r_[np.linspace(orbit.tic, orbit.tic + orbit.period, 129), extrema])
                    expected = orbit.velocity(grid)
                    for dataset in RV_DATASETS:
                        for component in ("b", "b_keprv"):
                            actual = generated_component(posterior, dataset, component, point, grid)
                            np.testing.assert_allclose(actual, expected, **MODEL_TOLERANCE)
                            np.testing.assert_allclose(actual[0], orbit.amplitude * ecosw, **MODEL_TOLERANCE)
                            np.testing.assert_allclose(actual[np.searchsorted(grid, extrema)],
                                                       orbit.amplitude * np.array([1 + ecosw, -1 + ecosw]), **MODEL_TOLERANCE)
                        composed = generated_component(posterior, dataset, "whole", point, grid)
                        np.testing.assert_allclose(composed, rv_mean(posterior, dataset, point, grid), **MODEL_TOLERANCE)

                    flux = generated_component(posterior, LC_DATASET, "b_tr", point, orbit.tic + np.array([-0.2, 0., 0.2]))
                    self.assertLess(float(flux[1]), min(flux[0], flux[2]))
                    self.assertEqual(bat_params.t0, orbit.tic)
                    np.testing.assert_allclose(bat_params.ecc, orbit.eccentricity, **MODEL_TOLERANCE)
                    np.testing.assert_allclose(bat_params.w, degrees(orbit.omega), **MODEL_TOLERANCE)

    def test_fixed_components_and_informative_prior(self) -> None:
        """Exercise each frozen axis through public configuration and retain the other prior."""
        point = FIXTURE["named_vector"]
        for frozen, free in (("ecosw", "esinw"), ("esinw", "ecosw")):
            with self.subTest(frozen=frozen), open_reference(
                "wasp-151", FIXTURE, prepare=partial(freeze_component, frozen=frozen),
            ) as (posterior, _, _):
                for category in ("RV_CORALIE_inst", "LC_EulerCam_inst0"):
                    component = "b_keprv" if category.startswith("RV") else "b_tr"
                    names = posterior.datasimulators.instrument_db[category][component].param_model_names_list
                    self.assertIn(f"b_{free}", names)
                    self.assertNotIn(f"b_{frozen}", names)
                alternate = dict(point, **{f"b_{free}": -0.02})
                for values in (point, alternate):
                    grid = values["b_tic"] + np.linspace(0., values["b_P"], 129)
                    actual = generated_component(posterior, RV_DATASETS[0], "b_keprv", values, grid)
                    np.testing.assert_allclose(actual, rv_orbit(values).velocity(grid), **MODEL_TOLERANCE)
                probe = legacy_probes(posterior)[f"prior_term/b_{free}"]
                value = alternate[f"b_{free}"]
                log_density = -log(0.025 * np.sqrt(2 * pi)) - 0.5 * ((value - 0.06) / 0.025)**2
                rtol, atol = Tolerance.PRIOR_OR_GAUSSIAN.value
                np.testing.assert_allclose(probe.evaluate(np.array([value])), log_density, rtol=rtol, atol=atol)
                self.assertEqual(probe.evaluate(np.array([0.3])), -np.inf)

    def test_wasp151_observations_and_gp_likelihood(self) -> None:
        """Compare observations and individual/shared RV densities with a dense oracle."""
        reference = json.loads(CORRECTED_REFERENCE.read_text())
        point = FIXTURE["named_vector"]
        with open_reference("wasp-151", FIXTURE) as (posterior, _, _):
            probes = legacy_probes(posterior)
            labels = ("observed", "group/GP1D/RV", *[f"likelihood/{name}" for name in RV_DATASETS])
            result = capture({label: probes[label] for label in labels}, point)
            rtol, atol = Tolerance.GP_OR_SPLINE.value
            for name in RV_DATASETS:
                grid = posterior.dataset_db[name].get_time()
                expected = rv_mean(posterior, name, point, grid)
                np.testing.assert_allclose(result["observed"].value[name]["mean"], expected, **MODEL_TOLERANCE)
                actual = result[f"likelihood/{name}"].value
                np.testing.assert_allclose(actual, rv_gaussian_density(posterior, (name,), point), rtol=rtol, atol=atol)
            shared = result["group/GP1D/RV"].value
            np.testing.assert_allclose(shared, rv_gaussian_density(posterior, RV_DATASETS, point), rtol=rtol, atol=atol)
            np.testing.assert_allclose(shared, reference["wasp_151_shared_rv_log_likelihood"], rtol=rtol, atol=atol)
