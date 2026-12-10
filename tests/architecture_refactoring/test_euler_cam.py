"""Validate the R03 EulerCam fixtures and their Gaussian likelihoods."""

from dataclasses import replace
import json
from math import fsum, log, pi
import unittest

import numpy as np
from numpy.typing import NDArray

from .comparison import assert_matches, capture
from .euler_cam import FILES, FREE_NAMES, INSTRUMENTS, nominal_points, open_euler_cam
from .legacy_probes import legacy_probes
from .legacy_reference import HERE


SOURCE = json.loads((HERE / "qualified_reference.json").read_text())["cases"]["wasp-151"]
OFFSET = "LC_EulerCam_inst0_DeltaF"
JITTER = "LC_EulerCam_inst0_jitter"
# (natural-log likelihood, natural-log prior), qualified on the R01 environment.
DENSITIES = {
    (1, "eccentric"): (-7066.8240034970295, 29.885287309773467),
    (1, "circular"): (-6892.131534510578, 31.227852021661135),
    (2, "eccentric"): (-15559.880156267442, 29.885287309773467),
    (2, "circular"): (-15111.199596024875, 31.227852021661135),
}


def gaussian_log_density(
    data: NDArray[np.float64],
    mean: NDArray[np.float64],
    sigma: NDArray[np.float64],
    jitter: float,
) -> float:
    """Evaluate the normalized independent Gaussian density in natural logs.

    Parameters
    ----------
    data, mean, sigma : ndarray
        Observations, transit plus offset predictions and quoted standard
        errors in native normalized-flux units. Each has shape (n_rows,).
    jitter : float
        Additive standard deviation in the same flux units.

    Returns
    -------
    float
        Sum over independent rows. For residual r and effective variance
        v = sigma**2 + jitter**2, each term is
        -0.5 * (r**2 / v + log(v) + log(2*pi)).
    """
    variance = np.square(sigma) + jitter**2
    chi_squared = np.sum(np.square(data - mean) / variance)
    return float(-0.5 * (chi_squared + np.sum(np.log(variance)) + data.size * log(2 * pi)))


class EulerCamReferenceTest(unittest.TestCase):
    """Check configuration provenance, orbital predictions and shared terms."""

    def test_retained_settings_aliases_and_frozen_parameters(self) -> None:
        """Both fixtures preserve the original retained settings and metadata."""
        original = SOURCE["configuration"]
        source_priors = original["individual_priors"]
        for visits in (1, 2):
            with self.subTest(visits=visits), open_euler_cam(visits) as (posterior, options, ingestion):
                self.assertEqual(ingestion, {name: SOURCE["public_ingestion"][name] for name in FILES[:visits]})
                instruments = INSTRUMENTS[:visits]
                for key in ("SuperSamps_LC", "gaussian_models", "decorrelation_model_LC"):
                    self.assertEqual(options[key], {name: original[key][name] for name in instruments})
                for key in ("orbital_model", "transit_model"):
                    self.assertEqual(options[key]["b"]["model_definitions"], original[key]["b"]["model_definitions"])
                priors = options["individual_priors"]
                planet_names = [name.removeprefix("b_") for name in FREE_NAMES if name.startswith("b_")]
                self.assertEqual(priors["planets"]["b"], {
                    name: source_priors["planets"]["b"][name] for name in planet_names
                })
                self.assertEqual(priors["stars"], {"A": {"rho": source_priors["stars"]["A"]["rho"]}})
                self.assertEqual(priors["LDs"], {"A_LDNG": source_priors["LDs"]["A_LDNG"]})
                self.assertEqual(priors["instruments"]["LC"]["EulerCam"], {
                    f"inst{index}": source_priors["instruments"]["LC"]["EulerCam"][f"inst{index}"]
                    for index in range(visits)
                })
                self.assertEqual(options["joint_priors"], {})
                self.assertEqual(priors["GP1D"], {})
                self.assertNotIn("GP1D_models", options)
                self.assertNotIn("keplerian_rv_model", options)
                for key in ("phasecurve_model", "occultation_model"):
                    self.assertEqual(options[key], {"b": {"do": False, "model_definitions": {}, "model4instrument": {}}})

                layout = posterior.lnposteriors.dataset_db["all"].param_model_names_list
                self.assertCountEqual(layout, FREE_NAMES)
                parameters = posterior.model.get_list_params(main=True, recursive=True, no_duplicate=False)
                fixed = {param.full_name: param.value for param in parameters if not param.free}
                self.assertEqual(fixed, {f"{name}_contam": 0.0 for name in instruments})
                aliases = {
                    param.get_name(include_prefix=True, recursive=True, force_no_duplicate=True): param.duplicate.full_name
                    for param in parameters if param.duplicate is not None
                }
                expected = {} if visits == 1 else {
                    "LC_EulerCam_inst1_DeltaF": OFFSET, "LC_EulerCam_inst1_jitter": JITTER,
                }
                self.assertEqual(aliases, expected)
                self.assertEqual(
                    {param.full_name: param.unit for param in parameters if param.free},
                    {entry["name"]: entry["unit"] for entry in SOURCE["ordered_parameters"] if entry["name"] in FREE_NAMES},
                )

    def test_transit_points_and_gaussian_normalization(self) -> None:
        """Compare circular/eccentric fluxes and verify each normalized density."""
        points = nominal_points()
        first_visit = "LC_WASP-151_EulerCam_0"
        with open_euler_cam(1) as (single, _, _), open_euler_cam(2) as (double, _, _):
            singles = legacy_probes(single)
            doubles = legacy_probes(double)
            for visits, posterior, probes in ((1, single, singles), (2, double, doubles)):
                snapshots = {}
                for orbit, point in points.items():
                    with self.subTest(visits=visits, orbit=orbit):
                        snapshot = capture(probes, point)
                        snapshots[orbit] = snapshot
                        observed = snapshot["observed"].value
                        direct = []
                        self.assertEqual(len(observed), visits)
                        for name, view in observed.items():
                            dataset = posterior.dataset_db[name]
                            mean = view["mean"]
                            data = dataset.get_data()
                            self.assertEqual(mean.shape, data.shape)
                            self.assertTrue(np.all(np.isfinite(mean)))
                            # Each actual observing window samples both a dip and its baseline.
                            self.assertGreater(float(np.ptp(mean)), 1e-3)
                            np.testing.assert_allclose(mean.max(), 1.0 + point[OFFSET], atol=1e-12, rtol=1e-11)
                            np.testing.assert_array_equal(view["residual"], data - mean)
                            density = gaussian_log_density(data, mean, dataset.get_data_err(), point[JITTER])
                            direct.append(density)
                            label = f"likelihood/{name}"
                            reference = snapshot[label]
                            assert_matches({label: reference}, {label: replace(reference, value=density)})
                        self.assertEqual(snapshot["likelihood_groups"].value, {
                            f"gaussian/{instrument}": (f"LC_WASP-151_EulerCam_{index}",)
                            for index, instrument in enumerate(INSTRUMENTS[:visits])
                        })
                        likelihood, prior = DENSITIES[visits, orbit]
                        likelihood_probe = snapshot["likelihood/all"]
                        prior_probe = snapshot["prior/all"]
                        blob = snapshot["posterior/all"]
                        for label, observation, expected in (
                            ("Gaussian sum", likelihood_probe, fsum(direct)),
                            ("legacy likelihood", likelihood_probe, likelihood),
                            ("legacy prior", prior_probe, prior),
                            ("legacy posterior blobs", blob, (likelihood + prior, likelihood, prior)),
                        ):
                            self.assertTrue(np.all(np.isfinite(observation.value)))
                            assert_matches({label: replace(observation, value=expected)}, {label: observation})
                assert_matches(snapshots["eccentric"], capture(probes, points["eccentric"]))
                for name, view in snapshots["eccentric"]["observed"].value.items():
                    circular = snapshots["circular"]["observed"].value[name]["mean"]
                    self.assertGreater(float(np.max(np.abs(circular - view["mean"]))), 1e-5)

            for point in points.values():
                label = f"likelihood/{first_visit}"
                assert_matches(capture({label: singles[label]}, point), capture({label: doubles[label]}, point))
                mean1 = capture({"observed": singles["observed"]}, point)["observed"]
                mean2 = capture({"observed": doubles["observed"]}, point)["observed"]
                view = {first_visit: mean2.value[first_visit]}
                assert_matches({"observed": mean1}, {"observed": replace(mean2, value=view)})

    def test_offset_and_jitter_aliases_affect_both_visits(self) -> None:
        """One shared offset moves both means and one jitter governs both variances."""
        a = nominal_points()["eccentric"]
        shift = 0.005
        with open_euler_cam(2) as (posterior, _, _):
            probes = legacy_probes(posterior)
            original = capture(probes, a)
            shifted = capture(probes, dict(a, **{OFFSET: a[OFFSET] + shift}))
            without_jitter = capture(probes, dict(a, **{JITTER: 0.0}))
            assert_matches({"observed": original["observed"]}, {"observed": without_jitter["observed"]})
            for name, view in original["observed"].value.items():
                mean = view["mean"]
                new_mean = shifted["observed"].value[name]["mean"]
                np.testing.assert_allclose(new_mean, mean + shift, atol=1e-12, rtol=1e-11)
                dataset = posterior.dataset_db[name]
                expected = gaussian_log_density(dataset.get_data(), mean, dataset.get_data_err(), 0.0)
                label = f"likelihood/{name}"
                changed = without_jitter[label]
                self.assertNotEqual(original[label].value, changed.value)
                assert_matches({label: replace(changed, value=expected)}, {label: changed})
