"""Qualify the complete configured EulerCam posterior against legacy functions."""

from dataclasses import replace
from math import fsum
from pathlib import Path
import pickle
import unittest
from unittest.mock import patch

import numpy as np

from lisa import Posterior
from lisa.posterior.core.config_file import ConfigFile
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.posterior.core.dataset_and_instrument.dataset import Core_Dataset
from lisa.posterior.core.parameter_layout import FloatVector, ParameterLayout
from lisa.posterior.core.prior.core_prior import Manager_Prior
from lisa.posterior.core.resolve_run import resolve_run
from lisa.posterior.core.run_spec import RunSpec
from lisa.posterior.exoplanet.model.gravgroup.configured_transit import BatmanTransit, build_transit
from lisa.setup.dataset_inst import manager
from lisa.tools.function_from_text_toolbox import FunctionBuilder

from .comparison import Probe, Tolerance, assert_matches, capture
from .euler_cam import nominal_points, open_euler_cam
from .euler_cam_independent import JITTERS, OFFSETS, independent_points, open_euler_cam_independent
from .legacy_probes import legacy_probes
from .test_euler_cam import gaussian_log_density
from .transit_reference import observed_transit


def theta_for(layout: ParameterLayout, point: dict[str, float]) -> FloatVector:
    """Pack named physical values into a float64 vector in layout order."""
    return np.array([point[name] for name in layout.names], dtype=np.float64)


def candidate_probes(posterior: ConfiguredPosterior, reference: dict[str, Probe]) -> dict[str, Probe]:
    """Expose the corresponding R08 diagnostics with their actual input order."""
    metadata = tuple((parameter.name, parameter.unit) for parameter in posterior.free_parameters)

    def observed(theta: FloatVector) -> dict:
        return {visit.component.dataset: {"mean": visit.mean, "residual": visit.residual}
                for visit in posterior.predict(theta)}

    def transits(theta: FloatVector) -> dict:
        return {visit.component.dataset: visit.transit for visit in posterior.predict(theta)}

    def marginal(theta: FloatVector) -> dict:
        return posterior.prior_terms(theta)

    def visits(theta: FloatVector) -> dict:
        return posterior.likelihood_terms(theta)

    functions = {
        "observed": observed, "transits": transits, "prior_terms": marginal, "visits": visits,
        "prior/all": posterior.log_prior, "likelihood/all": posterior.log_likelihood,
        "posterior/all": posterior.with_blobs, "scalar": posterior,
    }
    return {key: Probe(metadata, callback, reference[key].tolerance)
            for key, callback in functions.items()}


def legacy_view(legacy: Posterior, spec: RunSpec) -> tuple[dict[str, Probe], dict[str, Probe]]:
    """Collect actual legacy probes and named structural metadata.

    Direct observed-time transit functions use distinct native batman instances.
    Legacy unset display units are filled from the same resolved definitions.
    """
    units = {parameter.name: parameter.unit for parameter in spec.parameters}
    probes = legacy_probes(legacy)
    legacy_order = probes["posterior/all"].parameters
    full = tuple((name, units[name]) for name, _ in legacy_order)
    for dataset in spec.datasets:
        entry = observed_transit(legacy, dataset.name)
        probes[f"transit/{dataset.name}"] = Probe(tuple((name, units[name]) for name in entry.param_model_names_list),
                                                   entry.function, Tolerance.MODEL)
    for label, probe in tuple(probes.items()):
        probes[label] = replace(probe, parameters=tuple((name, units[name]) for name, _ in probe.parameters))
    keys = ("observed", "prior/all", "likelihood/all", "posterior/all")
    reference = {key: probes[key] for key in keys}
    reference.update({name: Probe(full, lambda _: None, tolerance)
                      for name, tolerance in (("transits", Tolerance.MODEL), ("prior_terms", Tolerance.PRIOR_OR_GAUSSIAN),
                                              ("visits", Tolerance.PRIOR_OR_GAUSSIAN),
                                              ("scalar", Tolerance.PRIOR_OR_GAUSSIAN))})
    return probes, reference


def compare_point(legacy: dict[str, Probe], reference: dict[str, Probe], candidate: dict[str, Probe],
                  point: dict[str, float]) -> dict:
    """Compare every R08 output against its legacy equivalent by physical name."""
    labels = set(reference) & legacy.keys()
    reference_output = capture({key: legacy[key] for key in labels}, point)
    details = capture({key: probe for key, probe in legacy.items()
                       if key.startswith(("transit/", "prior_term/", "likelihood/")) and key != "likelihood/all"}, point)
    actual = capture(candidate, point)
    blob = reference_output["posterior/all"].value
    for label, prefix in (("transits", "transit/"), ("prior_terms", "prior_term/"), ("visits", "likelihood/")):
        values = {key.removeprefix(prefix): probe.value for key, probe in details.items() if key.startswith(prefix)}
        reference_output[label] = replace(reference_output["posterior/all"], value=values,
                                          tolerance=reference[label].tolerance)
    reference_output["scalar"] = replace(reference_output["posterior/all"], value=blob[0])
    # Some legacy entries expose only their own inputs, while every R08
    # diagnostic receives a global vector. Check the subset before alignment.
    for key, expected in tuple(reference_output.items()):
        own = dict(actual[key].parameters)
        assert all(own[name] == unit for name, unit in expected.parameters)
        reference_output[key] = replace(expected, parameters=actual[key].parameters)
    assert_matches(reference_output, actual)
    return {key: result.value for key, result in actual.items()}


class ConfiguredPosteriorTests(unittest.TestCase):
    """Cover scientific parity, failure conventions and object independence."""

    def test_scientific_parity_all_three_fixtures(self) -> None:
        """Compare every output at named points and verify a Gaussian oracle."""
        cases = ((open_euler_cam(1), nominal_points(), 11), (open_euler_cam(2), nominal_points(), 11),
                 (open_euler_cam_independent(), independent_points(), 13))
        for context, points, count in cases:
            with self.subTest(count=count), context as (ref, _, _):
                spec = resolve_run(ref.config_file.path)
                engine = ConfiguredPosterior(spec)
                probes, reference = legacy_view(ref, spec)
                candidate = candidate_probes(engine, reference)
                self.assertEqual(len(engine.free_parameters), count)
                self.assertCountEqual(engine.layout.names, [name for name, _ in reference["posterior/all"].parameters])
                self.assertNotEqual(engine.layout.names, tuple(name for name, _ in reference["posterior/all"].parameters))
                original = points["eccentric"]
                variations = {
                    "orbit": dict(original, b_Rrat=original["b_Rrat"] + 0.007, b_tic=original["b_tic"] + 0.002),
                    "limb darkening": dict(original, A_LDNG_ldc2=original["A_LDNG_ldc2"] - 0.17),
                    "offset": dict(original, **{OFFSETS[0]: original[OFFSETS[0]] + 0.004}),
                    "jitter": dict(original, **{JITTERS[0]: original[JITTERS[0]] + 0.0015}),
                }
                results = {}
                definitions = {parameter.name: parameter for parameter in spec.parameters}
                for label, point in (points | variations).items():
                    with self.subTest(point=label):
                        result = compare_point(probes, reference, candidate, point)
                        results[label] = result
                        independent = []
                        self.assertEqual(len(result["prior_terms"]), count)
                        np.testing.assert_allclose(fsum(result["prior_terms"].values()), result["prior/all"],
                                                   rtol=1e-12, atol=1e-10)
                        for dataset, noise in zip(spec.datasets, spec.gaussians, strict=True):
                            columns = {column.name: column.values for column in dataset.columns}
                            jitter = point[definitions[noise.jitter_parameter].canonical_name]
                            mean = result["observed"][dataset.name]["mean"]
                            value = gaussian_log_density(columns[dataset.flux_column], mean,
                                                         columns[dataset.uncertainty_column], jitter)
                            independent.append(value)
                            np.testing.assert_allclose(value, result["visits"][dataset.name], rtol=1e-12, atol=1e-10)
                        np.testing.assert_allclose(fsum(independent), result["likelihood/all"], rtol=1e-12, atol=1e-10)

                base = results["eccentric"]
                for index, dataset in enumerate(spec.datasets):
                    name = dataset.name
                    baseline = base["observed"][name]["mean"]
                    self.assertGreater(float(np.ptp(base["transits"][name])), 1e-3)
                    self.assertGreater(float(np.max(np.abs(results["orbit"]["transits"][name] - base["transits"][name]))), 1e-6)
                    offset_shift = 0.004 if index == 0 or count == 11 else 0.0
                    np.testing.assert_allclose(results["offset"]["observed"][name]["mean"], baseline + offset_shift,
                                               rtol=1e-11, atol=1e-12)
                    np.testing.assert_array_equal(results["jitter"]["observed"][name]["mean"], baseline)
                    if index == 0 or count == 11:
                        self.assertNotEqual(results["jitter"]["visits"][name], base["visits"][name])
                    else:
                        self.assertEqual(results["jitter"]["visits"][name], base["visits"][name])
                ref.create_lnposteriors(with_blobs=False)
                scalar = legacy_probes(ref)["posterior/all"]
                for point in points.values():
                    actual = engine(theta_for(engine.layout, point))
                    expected = capture({"scalar": scalar}, point)["scalar"].value
                    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-10)

    def test_legacy_contamination_order_and_fixed_binding(self) -> None:
        """Check nonzero fixed and varying contamination against generated means."""
        with open_euler_cam(1) as (fixture, _, _):
            path = Path(fixture.config_file.path)
            contam = "LC_EulerCam_inst0_contam"
            for variation in (False, True):
                with self.subTest(varying=variation):
                    code = f"frozen_values[{contam!r}]['value'] = 0.125"
                    if variation:
                        code = (f"frozens.remove({contam!r})\ndel frozen_values[{contam!r}]\n"
                                "individual_priors['instruments']['LC']['EulerCam']['inst0']['contam'] = "
                                "{'category': 'uniform', 'args': {'vmin': 0.0, 'vmax': 1.0}, 'unit': None}")
                    with path.open("a") as source:
                        source.write("\n" + code + "\n")
                    legacy = Posterior()
                    legacy.configure_posterior(str(path))
                    legacy.create_allfunctions(with_blobs=True)
                    spec = resolve_run(path)
                    engine = ConfiguredPosterior(spec)
                    probes, reference = legacy_view(legacy, spec)
                    point = dict(nominal_points()["eccentric"], **{contam: 0.125})
                    compare_point(probes, reference, candidate_probes(engine, reference), point)
                    visit, = engine.predict(theta_for(engine.layout, point))
                    expected = (1 + visit.transit) * (1 - 0.125) + point[OFFSETS[0]]
                    np.testing.assert_array_equal(visit.mean, expected)
                    self.assertEqual(float(np.max(visit.mean)), 0.875 + point[OFFSETS[0]])
                    if variation:
                        close = theta_for(engine.layout, dict(point, A_rho=0.0001, **{contam: 1.0}))
                        self.assertTrue(np.isneginf(engine.predict(close)[0].mean).all())

    def test_invalid_prior_geometry_and_vector_contract(self) -> None:
        """Distinguish prior rejection, invalid geometry and valid missed transits."""
        with open_euler_cam(1) as (legacy, _, _):
            spec = resolve_run(legacy.config_file.path)
            engine = ConfiguredPosterior(spec)
            point = nominal_points()["eccentric"]
            invalid = theta_for(engine.layout, dict(point, **{JITTERS[0]: -0.02}))
            valid = theta_for(engine.layout, point)
            close = theta_for(engine.layout, dict(point, A_rho=0.0001))
            missed = theta_for(engine.layout, dict(point, b_cosinc=0.4))
            nonfinite = theta_for(engine.layout, dict(point, b_tic=np.nan))
            expected = engine.with_blobs(valid)
            with patch.object(BatmanTransit, "__call__", side_effect=AssertionError("Model reached")):
                for theta in (invalid, nonfinite):
                    self.assertEqual(engine(theta), -np.inf)
                    self.assertEqual(engine.with_blobs(theta), (-np.inf, None, None))
            self.assertTrue(np.isfinite(engine.log_likelihood(invalid)))
            self.assertEqual(engine.with_blobs(close), (-np.inf, -np.inf, engine.log_prior(close)))
            self.assertEqual(engine.log_likelihood(nonfinite), -np.inf)
            np.testing.assert_array_equal(engine.predict(missed)[0].transit, 0)
            for theta in (np.zeros(len(valid) - 1), valid.reshape(-1, 1), valid.astype(np.float32)):
                for entry in (engine, engine.with_blobs, engine.log_prior, engine.log_likelihood, engine.predict):
                    with self.assertRaisesRegex(ValueError, "Global theta"):
                        entry(theta)
            with patch.object(BatmanTransit, "__call__", return_value=np.full(148, np.nan)):
                self.assertEqual(engine.with_blobs(valid), (-np.inf, -np.inf, expected[2]))
            self.assertEqual(engine.with_blobs(valid), expected)
            probes = legacy_probes(legacy)
            for trial in (dict(point, A_rho=0.0001), dict(point, b_cosinc=0.4),
                          dict(point, **{JITTERS[0]: -0.02}), dict(point, b_tic=np.nan)):
                old = capture({"blob": probes["posterior/all"]}, trial)["blob"].value
                got = engine.with_blobs(theta_for(engine.layout, trial))
                self.assertEqual(tuple(x is None for x in got), tuple(x is None for x in old))
                np.testing.assert_allclose([x for x in got if x is not None], [x for x in old if x is not None],
                                           rtol=1e-12, atol=1e-10)

    def test_prior_endpoints_and_unsupported_definitions(self) -> None:
        """Retain inclusive scalar support and reject unsupported prior families."""
        with open_euler_cam(1) as (legacy, _, _):
            spec = resolve_run(legacy.config_file.path)
            engine = ConfiguredPosterior(spec)
            prior = legacy.lnpriors.individual["marginal"]
            point = nominal_points()["eccentric"]
            for name in (JITTERS[0], "b_cosinc"):
                definition = next(p for p in spec.parameters if p.name == name)
                args = dict(definition.prior.arguments)
                bounds = args.get("lims") or (args.get("vmin"), args.get("vmax"))
                for endpoint in bounds:
                    value = engine.prior_terms(theta_for(engine.layout, dict(point, **{name: endpoint})))[name]
                    self.assertTrue(np.isfinite(value))
                    self.assertAlmostEqual(value, prior[name](endpoint), places=12)
            unknown = replace(spec.parameters[0], prior=replace(spec.parameters[0].prior, category="joint"))
            with self.assertRaisesRegex(ValueError, "unsupported marginal prior"):
                ConfiguredPosterior(replace(spec, parameters=(unknown, *spec.parameters[1:])))
            with self.assertRaisesRegex(ValueError, "additive Gaussian"):
                ConfiguredPosterior(replace(spec, gaussians=(replace(spec.gaussian, use_baluev_factor=True),)))

    def test_all_fixed_empty_coordinates(self) -> None:
        """Bind the physical model and Gaussian with no sampled marginal terms."""
        with open_euler_cam(1) as (legacy, _, _):
            spec = resolve_run(legacy.config_file.path)
            point = nominal_points()["eccentric"]
            fixed = tuple(replace(p, prior=None, fixed_value=point[p.name]) if p.prior is not None else p
                          for p in spec.parameters)
            engine = ConfiguredPosterior(replace(spec, parameters=fixed))
            self.assertEqual(engine.free_parameters, ())
            empty = np.empty(0, dtype=np.float64)
            self.assertEqual(engine.prior_terms(empty), {})
            self.assertEqual(engine.log_prior(empty), 0.0)
            reference = legacy_probes(legacy)["likelihood/all"]
            expected = capture({"likelihood": reference}, point)["likelihood"].value
            np.testing.assert_allclose(engine.with_blobs(empty), (expected, expected, 0.0),
                                       rtol=1e-12, atol=1e-10)

    def test_owned_state_and_resolved_only_construction(self) -> None:
        """Interleave independent instances after removing sources and registrations."""
        with open_euler_cam_independent() as (fixture, _, _):
            config = Path(fixture.config_file.path)
            paths = [Path(dataset.filepath) for dataset in fixture.dataset_db.get_datasets()]
            spec = pickle.loads(pickle.dumps(resolve_run(config)))
        self.assertFalse(any(path.exists() for path in (config, *paths)))
        serialized = pickle.dumps(spec)
        unexpected = AssertionError("Unexpected legacy or file access")
        with manager._isolate_resolution():
            manager._reset_manager()
            with (patch.object(ConfigFile, "_read_configfile", side_effect=unexpected),
                  patch.object(Core_Dataset, "load_dataset_content", side_effect=unexpected),
                  patch.object(Manager_Prior, "__getattr__", side_effect=unexpected),
                  patch.object(FunctionBuilder, "get_full_function_text", side_effect=unexpected),
                  patch("builtins.exec", side_effect=unexpected),
                  patch("builtins.open", side_effect=unexpected)):
                first, second = ConfiguredPosterior(spec), ConfiguredPosterior(spec)
                a, b = [theta_for(first.layout, point) for point in independent_points().values()]
                saved_a, saved_b = a.copy(), b.copy()
                original = first.predict(a)
                saved_flux = tuple(visit.mean.copy() for visit in original)
                saved_residual = tuple(visit.residual.copy() for visit in original)
                expected_a, expected_b = first(a), second(b)
                self.assertEqual((first(b), first(a)), (expected_b, expected_a))
                self.assertEqual((second(a), second(b)), (expected_a, expected_b))
                self.assertEqual(first.likelihood_terms(a), second.likelihood_terms(a))
                for visit, flux, residual in zip(original, saved_flux, saved_residual, strict=True):
                    np.testing.assert_array_equal(visit.mean, flux)
                    np.testing.assert_array_equal(visit.residual, residual)
                np.testing.assert_array_equal(a, saved_a)
                np.testing.assert_array_equal(b, saved_b)
            self.assertEqual(manager.get_available_inst_cat(), [])
        self.assertEqual(pickle.dumps(spec), serialized)

    def test_independent_planetary_evaluators_on_one_grid(self) -> None:
        """Exercise shared stellar slots and separate planetary slots on one dataset."""
        with open_euler_cam(1) as (legacy, _, _):
            spec = resolve_run(legacy.config_file.path)
        planet = {parameter.name: parameter for parameter in spec.parameters if parameter.name.startswith("b_")}
        second_names = {name: "c" + name[1:] for name in planet}
        second = replace(spec.transit, planet="c", radius_ratio=second_names[spec.transit.radius_ratio],
                         orbital_parameters=tuple((role, second_names.get(name, name))
                                                  for role, name in spec.transit.orbital_parameters))
        second_parameters = tuple(replace(parameter, name=second_names[name], canonical_name=second_names[name])
                                  for name, parameter in planet.items())
        layout = ParameterLayout((*spec.parameters, *second_parameters))
        first_model = build_transit(spec.datasets[0], spec.transit, layout)
        second_model = build_transit(spec.datasets[0], second, layout)
        common = set(p.name for p in first_model.projection.free_parameters) & set(
            p.name for p in second_model.projection.free_parameters)
        self.assertEqual(common, {"A_rho", "A_LDNG_ldc1", "A_LDNG_ldc2"})
        self.assertIsNot(first_model._model, second_model._model)
        self.assertIsNot(first_model._params, second_model._params)
        point = nominal_points()["eccentric"]
        point.update({name: point[original] for original, name in second_names.items()})
        theta = theta_for(layout, point)
        changed = theta_for(layout, dict(point, c_Rrat=point["c_Rrat"] + 0.013))
        expected = first_model(first_model.projection.project(theta))
        saved = expected.copy()
        np.testing.assert_array_equal(second_model(second_model.projection.project(theta)), expected)
        self.assertGreater(np.ptp(second_model(second_model.projection.project(changed)) - expected), 1e-4)
        np.testing.assert_array_equal(first_model(first_model.projection.project(changed)), expected)
        # A stellar change must reach both independent instances on this grid.
        shared = theta_for(layout, dict(point, A_rho=point["A_rho"] * 1.1, A_LDNG_ldc1=0.25))
        first_shared = first_model(first_model.projection.project(shared))
        second_shared = second_model(second_model.projection.project(shared))
        self.assertGreater(np.ptp(first_shared - saved), 1e-4)
        np.testing.assert_array_equal(first_shared, second_shared)
        np.testing.assert_array_equal(second_model(second_model.projection.project(theta)), saved)
        np.testing.assert_array_equal(first_model(first_model.projection.project(theta)), saved)
        np.testing.assert_array_equal(expected, saved)
