"""Independently qualify the public EulerCam proof and resolved reconstruction."""

from contextlib import chdir
from dataclasses import replace
from math import acos, atan2, degrees, erf, fsum, hypot, log, pi, sqrt
from pathlib import Path
import json
import pickle
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from astropy.constants import R_sun
import batman
from loguru import logger
import numpy as np

from lisa import Posterior
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.posterior.core.parameter_layout import FloatVector
from lisa.posterior.core.resolve_run import resolve_run

from .comparison import Tolerance, capture
from .euler_cam import INSTRUMENTS, nominal_points, open_euler_cam
from .euler_cam_independent import JITTERS, OFFSETS, independent_points, open_euler_cam_independent
from .test_configured_posterior import candidate_probes, compare_point, legacy_view, theta_for
from .test_resolve_run import _append, _stage


def transit_oracle(times: FloatVector, point: dict[str, float], supersampling: dict) -> FloatVector:
    """Return a fresh batman primary perturbation in normalized flux.

    Times and the named orbital period/epoch are in days. Recompute LISA's
    qualified orbit convention from the physical names without resolution
    bindings or LISA conversion helpers. The eccentric correction follows
    the existing transit-density definition and uses e*sin(omega) directly.
    """
    ec, es = point["b_ecosw"], point["b_esinw"]
    e = hypot(ec, es)
    period = point["b_P"]
    # Retain LISA's adopted solar GM (m^3/s^2) and nominal solar radius (m).
    axis = (point["A_rho"] * 1.32712440041e20 * (86400 * period)**2 / (4 * pi**2))**(1 / 3)
    params = batman.TransitParams()
    params.per, params.t0, params.rp = period, point["b_tic"], point["b_Rrat"]
    params.a = (axis / R_sun.value) * (1 + es) / sqrt(1 - e**2)
    params.inc = degrees(acos(point["b_cosinc"]))
    params.ecc, params.w = e, degrees(atan2(es, ec))
    params.limb_dark, params.u = "quadratic", [point["A_LDNG_ldc1"], point["A_LDNG_ldc2"]]
    return batman.TransitModel(params, times, supersample_factor=supersampling["supersamp"],
                               exp_time=supersampling["exptime"]).light_curve(params) - 1


def marginal_oracle(value: float, definition: dict) -> float:
    """Evaluate the fixture's scalar prior formula in natural-log units."""
    args = definition["args"]
    if definition["category"] == "uniform":
        low, high = args["vmin"], args["vmax"]
        return -log(high - low) if low <= value <= high else -np.inf
    if definition["category"] != "normal" or "sigma_lims" in args:
        raise ValueError(f"Unexpected fixture prior {definition}")
    low, high = args.get("lims", (-np.inf, np.inf))
    z = (value - args["mu"]) / args["sigma"]
    return -0.5 * (log(2 * pi) + z*z) - log(args["sigma"]) if low <= value <= high else -np.inf


def prior_definitions(options: dict, nuisance_count: int) -> dict[str, dict]:
    """Read priors from source fixture sections with explicit physical names."""
    priors = options["individual_priors"]
    return {
        "A_rho": priors["stars"]["A"]["rho"],
        **{f"b_{name}": prior for name, prior in priors["planets"]["b"].items()},
        **{f"A_LDNG_{name}": prior for name, prior in priors["LDs"]["A_LDNG"].items()},
        **{f"{INSTRUMENTS[i]}_{name}": priors["instruments"]["LC"]["EulerCam"][f"inst{i}"][name]
           for i in range(nuisance_count) for name in ("DeltaF", "jitter")},
    }


def check_point(
    engine: ConfiguredPosterior, legacy: Posterior, probes: dict, point: dict[str, float],
    options: dict, independent: bool, errors: dict[str, float],
) -> dict[str, float]:
    """Compare native and legacy predictions/densities to independently built outputs.

    The visit ordering comes from the staged fixture and nuisance identity
    is prescribed by its test case. Each Gaussian is summed row by row using
    quoted standard errors and jitter in normalized-flux units.
    """
    theta = theta_for(engine.layout, point)
    predictions = engine.predict(theta)
    legacy_whole = capture({"observed": probes["observed"]}, point)["observed"].value
    legacy_blob = capture({"blob": probes["posterior/all"]}, point)["blob"].value
    legacy_prior = capture({"prior": probes["prior/all"]}, point)["prior"].value
    legacy_likelihood = capture({"like": probes["likelihood/all"]}, point)["like"].value
    scalar = legacy.lnposteriors.dataset_db["all"]
    legacy_scalar = scalar.function(np.array([point[name] for name in scalar.param_model_names_list]))
    rtol, atol = Tolerance.PRIOR_OR_GAUSSIAN.value
    definitions = prior_definitions(options, 2 if independent else 1)
    terms = engine.prior_terms(theta)
    assert set(terms) == definitions.keys() == point.keys()

    def compare(key: str, expected: object, configured: object, reference: object,
                tolerance: Tolerance = Tolerance.PRIOR_OR_GAUSSIAN) -> None:
        """Check each comparison and accumulate its maximum absolute deviation."""
        relative, absolute = tolerance.value
        for label, actual, target in (("configured_vs_legacy", configured, reference),
                                      ("configured_vs_oracle", configured, expected),
                                      ("legacy_vs_oracle", reference, expected)):
            np.testing.assert_allclose(actual, target, rtol=relative, atol=absolute, err_msg=key)
            metric = f"{label}/{key}"
            errors[metric] = max(errors.get(metric, 0), float(np.max(np.abs(np.asarray(actual) - target))))

    for name, definition in definitions.items():
        key = f"prior_term/{name}"
        old = capture({key: probes[key]}, point)[key].value
        compare("marginal", marginal_oracle(point[name], definition), terms[name], old)
    expected_prior = fsum(marginal_oracle(point[name], definition) for name, definition in definitions.items())
    compare("prior", expected_prior, engine.log_prior(theta), legacy_prior)
    assert len(predictions) == len(options["l_dataset"])
    visits = engine.likelihood_terms(theta)
    expected_visits = {}
    for index, (prediction, filename) in enumerate(zip(predictions, options["l_dataset"], strict=True)):
        name = prediction.component.dataset
        assert legacy.dataset_db[name].filepath.endswith(filename)
        dataset = legacy.dataset_db[name]
        inst = INSTRUMENTS[index]
        nuisance = index if independent else 0
        component = transit_oracle(dataset.get_time(), point, options["SuperSamps_LC"][inst])
        contamination = options["frozen_values"][f"{inst}_contam"]["value"]
        mean = (component + 1) * (1 - contamination) + point[OFFSETS[nuisance]]
        residual = dataset.get_data() - mean
        jitter = point[JITTERS[nuisance]]
        normalized = []
        for r, err in zip(residual, dataset.get_data_err(), strict=True):
            variance = float(err)**2 + jitter**2
            normalized.append(-(float(r)**2 / variance + log(2*pi*variance)) / 2)
        expected_visits[name] = fsum(normalized)
        key = f"transit/{name}"
        compare("transit", component, prediction.transit, capture({key: probes[key]}, point)[key].value,
                Tolerance.MODEL)
        compare("mean", mean, prediction.mean, legacy_whole[name]["mean"], Tolerance.MODEL)
        compare("residual", residual, prediction.residual, legacy_whole[name]["residual"], Tolerance.MODEL)
        key = f"likelihood/{name}"
        compare("visit_likelihood", expected_visits[name], visits[name], capture({key: probes[key]}, point)[key].value)
    assert visits.keys() == expected_visits.keys() == legacy_whole.keys()
    expected_likelihood = fsum(expected_visits.values())
    compare("joint_likelihood", expected_likelihood, engine.log_likelihood(theta), legacy_likelihood)
    expected_posterior = expected_prior + expected_likelihood
    compare("scalar", expected_posterior, engine(theta), legacy_scalar)
    for key, expected, actual, old in zip(("blob_posterior", "blob_likelihood", "blob_prior"),
                                          (expected_posterior, expected_likelihood, expected_prior),
                                          engine.with_blobs(theta), legacy_blob, strict=True):
        compare(key, expected, actual, old)
    np.testing.assert_allclose(fsum(visits.values()), expected_likelihood, rtol=rtol, atol=atol)
    return {"configured": engine(theta), "legacy": legacy_scalar, "oracle": expected_posterior}


def qualify_science() -> dict:
    """Exercise all EulerCam references and quantify parity at nearby points."""
    cases = (("A", open_euler_cam(1), nominal_points()), ("B", open_euler_cam(2), nominal_points()),
             ("C", open_euler_cam_independent(), independent_points()))
    report = {}
    for case, context, points in cases:
        with context as (legacy, options, _):
            path = legacy.config_file.path
            with patch("builtins.input", side_effect=AssertionError("Unexpected authoring prompt")):
                engine = Posterior.from_config(path, backend="configured")
            assert isinstance(engine, ConfiguredPosterior)
            probes, reference = legacy_view(legacy, resolve_run(path))
            legacy.create_lnposteriors(with_blobs=False)
            eccentric = points["eccentric"]
            independent = case == "C"
            nuisance = 1 if independent else 0
            near = dict(eccentric, b_tic=eccentric["b_tic"] + 0.0007,
                        b_Rrat=eccentric["b_Rrat"] - 0.001,
                        A_LDNG_ldc1=eccentric["A_LDNG_ldc1"] + 0.002,
                        **{OFFSETS[nuisance]: eccentric[OFFSETS[nuisance]] + 0.001,
                           JITTERS[nuisance]: eccentric[JITTERS[nuisance]] + 0.0013})
            errors = {}
            totals = {label: check_point(engine, legacy, probes, point, options, independent, errors)
                      for label, point in dict(points, nearby=near).items()}
            deltas = {backend: totals["nearby"][backend] - totals["eccentric"][backend]
                      for backend in totals["eccentric"]}
            rtol, atol = Tolerance.PRIOR_OR_GAUSSIAN.value
            np.testing.assert_allclose(deltas["configured"], deltas["legacy"], rtol=rtol, atol=atol)
            np.testing.assert_allclose(deltas["configured"], deltas["oracle"], rtol=rtol, atol=atol)

            # Exercise real comparison assertions with scientific counterfactuals.
            candidate = candidate_probes(engine, reference)
            theta = theta_for(engine.layout, eccentric)
            p0 = engine.log_prior(theta)
            l0 = engine.log_likelihood(theta)
            first = engine.predict(theta)[0]
            r = first.residual
            quoted = legacy.dataset_db[first.component.dataset].get_data_err()
            unnormalized = float(-0.5 * np.sum(r*r / (quoted**2 + eccentric[JITTERS[0]]**2)))
            wrong = {
                "prior/all": lambda _: 2 * p0,
                "likelihood/all": lambda _: (l0 - engine.likelihood_terms(theta)[first.component.dataset]
                                             + unnormalized),
                "observed": lambda _: {**candidate["observed"].evaluate(theta),
                                       first.component.dataset: {"mean": first.mean + 0.001,
                                                                 "residual": first.residual - 0.001}},
                "transits": lambda _: candidate["transits"].evaluate(theta_for(engine.layout,
                    dict(eccentric, b_ecosw=eccentric["b_esinw"], b_esinw=eccentric["b_ecosw"]))),
            }
            if case != "A":
                wrong["visits"] = lambda _: {first.component.dataset: l0}
            for label, evaluate in wrong.items():
                changed = dict(candidate)
                changed[label] = replace(candidate[label], evaluate=evaluate)
                try:
                    compare_point(probes, reference, changed, eccentric)
                except AssertionError as exc:
                    if label not in str(exc):
                        raise
                else:
                    raise AssertionError(f"{case}: comparison missed deliberate {label} error")
            report[case] = {"max_absolute_error": errors, "scalar_by_point": totals,
                            "nearby_log_density_change": deltas, "detected_controls": sorted(wrong)}
    return report


class R09QualificationTests(unittest.TestCase):
    """Cover new public, numerical and fresh-interpreter acceptance checks."""

    def test_public_scientific_proof(self) -> None:
        """Check named circular/eccentric/nearby outputs against independent oracles."""
        qualify_science()

    def test_public_backend_selection_and_scope(self) -> None:
        """Keep legacy as default and reject unsupported active settings explicitly."""
        with _stage() as (path, _), patch("builtins.input", side_effect=AssertionError("Unexpected prompt")):
            legacy = Posterior.from_config(path)
            self.assertIsInstance(legacy, Posterior)
            entry = legacy.lnposteriors.dataset_db["all"]
            point = nominal_points()["eccentric"]
            self.assertTrue(np.isfinite(entry.function(np.array([point[name] for name in entry.param_model_names_list]))))
            _append(path, "from pathlib import Path\nwith Path('runs').open('a') as f: f.write('run\\n')")
            engine = Posterior.from_config(path, backend="configured")
            self.assertIsInstance(engine, ConfiguredPosterior)
            self.assertEqual(Path("runs").read_text(), "run\n")
            original = path.read_text()
            changes = {
                "phasecurve_model": "phasecurve_model['b']['do'] = True",
                "occultation_model": "occultation_model['b']['do'] = True",
                "decorrelation_model_LC": "decorrelation_model_LC['LC_EulerCam_inst0']['do'] = True",
                "decorrelation_likelihood_LC": "decorrelation_likelihood_LC['do'] = True",
                "joint_priors": "joint_priors['coupling'] = {}",
                "Gaussian noise": "d_noise_model_def['LC']['EulerCam']['inst0'] = 'GP1D'",
                "additive, linear Gaussian": "gaussian_models['LC_EulerCam_inst0']['args'] = {'jitter_type': 'multiplicative'}",
                "jointpriors": "del joint_priors",
            }
            for message, code in changes.items():
                with self.subTest(message=message):
                    path.write_text(original)
                    _append(path, code)
                    modified = path.read_bytes()
                    with self.assertRaisesRegex(ValueError, message):
                        Posterior.from_config(path, backend="configured")
                    self.assertEqual(path.read_bytes(), modified)
            with self.assertRaisesRegex(ValueError, "Unknown posterior backend"):
                Posterior.from_config(path, backend="unknown")

    def test_nonzero_contamination_and_offset_order(self) -> None:
        """Check the mean and density when both visit calibration terms are active."""
        with _stage() as (path, options):
            name = "LC_EulerCam_inst0_contam"
            options["frozen_values"][name]["value"] = 0.125
            _append(path, f"frozen_values[{name!r}]['value'] = 0.125")
            with patch("builtins.input", side_effect=AssertionError("Unexpected authoring prompt")):
                engine = Posterior.from_config(path, backend="configured")
                legacy = Posterior.from_config(path)
            legacy.create_lnposteriors(with_blobs=True)
            probes, _ = legacy_view(legacy, resolve_run(path))
            legacy.create_lnposteriors(with_blobs=False)
            point = dict(nominal_points()["eccentric"], **{OFFSETS[0]: 0.021})
            check_point(engine, legacy, probes, point, options, False, {})
            prediction, = engine.predict(theta_for(engine.layout, point))
            # Applying contamination after the offset would also dilute the offset.
            wrong_mean = (1 + prediction.transit + point[OFFSETS[0]]) * (1 - 0.125)
            self.assertGreater(float(np.max(np.abs(wrong_mean - prediction.mean))), 0.002)

    def test_bounded_normal_density_convention(self) -> None:
        """Verify finite support endpoints and the missing retained-mass divisor."""
        with _stage() as (path, options):
            engine = Posterior.from_config(path, backend="configured")
            point = nominal_points()["eccentric"]
            prior = prior_definitions(options, 1)["b_cosinc"]
        mu, sigma = (prior["args"][name] for name in ("mu", "sigma"))
        low, high = prior["args"]["lims"]
        for x in (low, high, 0.05, np.nextafter(low, -np.inf), np.nextafter(high, np.inf)):
            term = engine.prior_terms(theta_for(engine.layout, dict(point, b_cosinc=x)))["b_cosinc"]
            self.assertAlmostEqual(term, marginal_oracle(x, prior), places=12)
        retained = 0.5 * (erf((high - mu)/(sqrt(2)*sigma)) - erf((low - mu)/(sqrt(2)*sigma)))
        self.assertAlmostEqual(retained, 0.5, places=12)
        x = point["b_cosinc"]
        current = engine.prior_terms(theta_for(engine.layout, point))["b_cosinc"]
        self.assertAlmostEqual((marginal_oracle(x, prior) - log(retained)) - current, log(2), places=12)

    def test_reconstruct_and_evaluate_in_fresh_interpreter(self) -> None:
        """Build from standard pickle after deleting all sources and clearing registration."""
        with open_euler_cam_independent() as (legacy, _, _):
            path = Path(legacy.config_file.path)
            data = [Path(dataset.filepath) for dataset in legacy.dataset_db.get_datasets()]
            first = resolve_run(path)
            equivalent = resolve_run(path)
            self.assertEqual(first, equivalent)
            engine = ConfiguredPosterior(first)
            points = list(independent_points().values())
            vectors = tuple(theta_for(engine.layout, point) for point in points)
            expected = tuple(engine.with_blobs(theta) for theta in vectors)
            payload = pickle.dumps((equivalent, vectors))
        self.assertTrue(all(not source.exists() for source in (path, *data)))
        program = """
import json
import pickle
import sys
from unittest.mock import patch
from lisa.posterior.core.config_file import ConfigFile
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.posterior.core.dataset_and_instrument.dataset import Core_Dataset
from lisa.setup.dataset_inst import manager
from lisa.tools.function_from_text_toolbox import FunctionBuilder
spec, (a, b) = pickle.loads(sys.stdin.buffer.read())
manager._reset_manager()
unexpected = AssertionError("Unexpected legacy access")
with (patch.object(ConfigFile, "_read_configfile", side_effect=unexpected),
      patch.object(Core_Dataset, "load_dataset_content", side_effect=unexpected),
      patch.object(FunctionBuilder, "get_full_function_text", side_effect=unexpected),
      patch("builtins.input", side_effect=unexpected)):
    left, right = ConfiguredPosterior(spec), ConfiguredPosterior(spec)
    assert left._visits[0].transit._model is not right._visits[0].transit._model
    assert left._visits[0].transit._params is not right._visits[0].transit._params
    bad = a.copy()
    bad[left.layout.names.index("b_tic")] = float("nan")
    assert left.with_blobs(bad) == (-float("inf"), None, None)
    print(json.dumps({"names": left.layout.names, "left": [left.with_blobs(x) for x in (a, b, a)],
                      "right": [right.with_blobs(x) for x in (b, a, b)]}))
"""
        with TemporaryDirectory(prefix="lisa-r09-clean-") as directory, chdir(directory):
            result = subprocess.run([sys.executable, "-c", program], input=payload, check=True,
                                    capture_output=True, timeout=60)
            self.assertEqual(list(Path.cwd().iterdir()), [])
        actual = json.loads(result.stdout)
        self.assertEqual(tuple(actual["names"]), engine.layout.names)
        np.testing.assert_array_equal(actual["left"], (expected[0], expected[1], expected[0]))
        np.testing.assert_array_equal(actual["right"], (expected[1], expected[0], expected[1]))


if __name__ == "__main__":
    logger.remove()
    print(json.dumps(qualify_science(), allow_nan=False, indent=2))
