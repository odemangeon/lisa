"""Qualify the configured B1a composition on maintained EulerCam observations."""

from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import replace
from pathlib import Path
import pickle
import unittest
from unittest.mock import patch

import numpy as np

from lisa import Posterior
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.posterior.core.parameter_layout import bind_visits
from lisa.posterior.core.resolve_run import resolve_run
from lisa.sampling.execution import build_serial_evaluator, evaluate_theta, spawn_posterior_pool

from .euler_cam import nominal_points, open_euler_cam
from .probe_b1a_photometry import physical_transit
from .transit_reference import observed_transit


_FIRST = "LC_EulerCam_inst0"
_SECOND = "LC_EulerCam_inst1"
_COLOR = '''
from copy import deepcopy
first, second = 'LC_EulerCam_inst0', 'LC_EulerCam_inst1'
bandpasses_LC = {first: 'blue', second: 'red'}
LDs['A']['LD_models'] = {'LDNG': 'nonlinear', 'LDRed': 'nonlinear'}
LDs['A'][second] = 'LDRed'
for band in ('A_LDNG', 'A_LDRed'):
    individual_priors['LDs'][band] = {
        f'ldc{i}': {'category': 'uniform', 'args': {'vmin': -1., 'vmax': 1.}, 'unit': None}
        for i in range(1, 5)
    }
duplicates['A_LDNG_ldc2'] = ['A_LDNG_ldc3']
frozens.append('A_LDNG_ldc4')
frozen_values['A_LDNG_ldc4'] = {'value': 0.1, 'unit': None}
red = deepcopy(transit_model['b']['model_definitions'][''])
red['param_extensions']['planet']['Rrat'] = 'Red'
transit_model['b']['model_definitions']['red'] = red
transit_model['b']['model4instrument'][second] = 'red'
frozens.append('b_RratRed')
frozen_values['b_RratRed'] = {'value': 0.097, 'unit': None}
frozen_values[first + '_contam']['value'] = 0.125
frozen_values[second + '_contam']['value'] = 0.07
polynomial_model_LC[first] = {'do': True, 'order': 1, 'tref': 57741.0}
individual_priors['instruments']['LC']['EulerCam']['inst0']['drift1'] = {
    'category': 'uniform', 'args': {'vmin': -0.02, 'vmax': 0.02}, 'unit': None,
}
SuperSamps_LC[first] = {'supersamp': 5, 'exptime': 0.007}
SuperSamps_LC[second] = {'supersamp': 1, 'exptime': 0.002}
del duplicates[first + '_jitter']
individual_priors['instruments']['LC']['EulerCam']['inst1']['jitter'] = deepcopy(
    individual_priors['instruments']['LC']['EulerCam']['inst0']['jitter']
)
l_dataset.insert(0, 'IND-ROLL_WASP-151_EulerCam_0.txt')
d_inst_model_def['IND-ROLL'] = {'EulerCam': {'0': 'inst'}}
d_noise_model_def['IND-ROLL'] = {'EulerCam': {'inst': None}}
auxiliary_units = {'IND-ROLL': 'degree'}
individual_priors['instruments']['IND-ROLL'] = {'EulerCam': {'inst': {}}}
ROLL = {key: {'polynomial': {'do': False, 'order': 0, 'tref': None}}
        for key in ('all', 'IND-ROLL_EulerCam_inst')}
'''
_SECOND_PLANET = '''
from copy import deepcopy
planets = ['b', 'c']
for model in (orbital_model, transit_model, phasecurve_model, occultation_model):
    model['c'] = deepcopy(model['b'])
individual_priors['planets']['c'] = {
    key: {'category': 'uniform', 'args': {'vmin': low, 'vmax': high}, 'unit': None}
    for key, low, high in [
        ('P', 1., 8.), ('tic', 57630., 57742.), ('cosinc', 0., 0.5),
        ('ecosw', -0.4, 0.4), ('esinw', -0.4, 0.4), ('Rrat', 0., 0.3),
    ]
}
'''


@contextmanager
def _color_fixture() -> Iterator[tuple[Path, Path]]:
    """Stage two passbands, an unaligned indicator, fixed and aliased LD, and drift."""
    with open_euler_cam(2) as (legacy, options, _):
        original = Path(legacy.config_file.path)
        auxiliary = Path(options["data_folder"]) / "IND-ROLL_WASP-151_EulerCam_0.txt"
        auxiliary.write_text("time ROLL\n57741.005 359.2\n57741.003 0.7\n")
        path = original.with_name("b1a_passbands.py")
        path.write_text(original.read_text() + "\n" + _COLOR)
        yield path, auxiliary


def _named() -> dict[str, float]:
    """Synthetic point in LISA physical units, with both transits on the observed grids."""
    point = nominal_points()["eccentric"]
    point.update({
        "A_LDNG_ldc1": 0.45, "A_LDNG_ldc2": 0.12, "A_LDRed_ldc1": 0.35,
        "A_LDRed_ldc2": 0.04, "A_LDRed_ldc3": 0.16, "A_LDRed_ldc4": 0.02,
        _FIRST + "_drift1": 0.004, _SECOND + "_jitter": 0.00017,
    })
    return point


def _theta(engine: ConfiguredPosterior, named: dict) -> np.ndarray:
    """Pack a named physical point in float64 canonical order."""
    return np.array([named[name] for name in engine.layout.names], dtype=np.float64)


def _physical(spec, point: dict) -> dict:
    """Expand aliases and fixed bindings for the independent oracle."""
    values = {**point, **{p.name: p.fixed_value for p in spec.parameters if p.fixed_value is not None}}
    return {p.name: values[p.canonical_name] for p in spec.parameters}


class B1aPhotometryTests(unittest.TestCase):
    """Primary model composition, model isolation and worker transport."""

    def test_passbands_calibration_and_likelihood(self) -> None:
        """Check nonlinear LD, time integration and calibration against direct equations."""
        with _color_fixture() as (path, _):
            spec = resolve_run(path)
            candidate = Posterior.from_config(path, backend="configured")
            # Supply the same LD values as independently free coordinates to
            # avoid the fixed and aliased legacy emitter defects in KI-22.
            free = path.with_name("b1a_free_ld_reference.py")
            free.write_text(path.read_text() + "\ndel duplicates['A_LDNG_ldc2']\n"
                            "frozens.remove('A_LDNG_ldc4')\ndel frozen_values['A_LDNG_ldc4']\n")
            legacy = Posterior.from_config(free)
            physical = _physical(spec, _named())
            old_transits = {}
            for dataset in spec.datasets:
                emitter = observed_transit(legacy, dataset.name)
                old_transits[dataset.name] = emitter.function(np.array(
                    [physical[name] for name in emitter.param_model_names_list]
                ))
        theta = _theta(candidate, _named())
        views = candidate.predict(theta)
        self.assertEqual([p.bandpass for p in views], ["blue", "red"])
        self.assertNotIn("A_LDNG_ldc3", candidate.layout.names)
        self.assertNotIn("A_LDNG_ldc4", candidate.layout.names)
        self.assertNotIn("b_RratRed", candidate.layout.names)
        self.assertEqual(physical["A_LDNG_ldc3"], physical["A_LDNG_ldc2"])
        self.assertEqual(physical["A_LDNG_ldc4"], 0.1)
        self.assertNotEqual(theta[candidate.layout.names.index(_FIRST + "_jitter")],
                            theta[candidate.layout.names.index(_SECOND + "_jitter")])
        total = 0.
        for dataset, transit, calibration, gaussian, view, mean in zip(
            spec.datasets, spec.transits, spec.calibrations, spec.gaussians, views, candidate.mean(theta), strict=True,
        ):
            direct, _ = physical_transit(dataset, transit, physical, {"fac": 0.005})
            np.testing.assert_allclose(view.transit, direct, atol=1e-6, rtol=0)
            np.testing.assert_allclose(view.transit, old_transits[dataset.name], atol=1e-12, rtol=0)
            np.testing.assert_array_equal(view.mean, mean)
            arrays = {column.name: column.values for column in dataset.columns}
            drift = ((arrays[dataset.time_column] - calibration.drift_reference_days) * physical[calibration.drift]
                     if calibration.drift else 0.)
            offset = physical[calibration.flux_offset]
            expected = (1 - physical[calibration.contamination]) * (1 + view.transit) + (offset + drift)
            np.testing.assert_array_equal(view.mean, expected)
            np.testing.assert_allclose(view.undilute(view.mean), view.transit, atol=2e-16, rtol=0)
            variance = arrays[dataset.uncertainty_column]**2 + physical[gaussian.jitter_parameter]**2
            score = -0.5 * np.sum((arrays[dataset.flux_column] - expected)**2 / variance + np.log(2 * np.pi * variance))
            np.testing.assert_allclose(view.effective_error, np.sqrt(variance), atol=1e-15, rtol=0)
            self.assertAlmostEqual(view.log_likelihood, score, places=10)
            total += score
        self.assertAlmostEqual(candidate.log_likelihood(theta), total, places=10)
        self.assertEqual(set(candidate.likelihood_terms(theta)), {p.dataset for p in views})

    def test_perturbations_and_invalid_then_valid_state(self) -> None:
        """Prove bandpass, nuisance and shared geometry perturbations have their intended scope."""
        with _color_fixture() as (path, _):
            spec = resolve_run(path)
        left = ConfiguredPosterior(spec)
        right = ConfiguredPosterior(spec)
        nominal = _named()
        a = _theta(left, nominal)
        b = _theta(left, {**nominal, "A_LDRed_ldc1": 0.39})
        expected_a, expected_b = left.mean(a), right.mean(b)
        for engine, order in ((left, (a, b, a)), (right, (b, a, b))):
            for point in order:
                for actual, expected in zip(engine.mean(point), expected_a if point is a else expected_b, strict=True):
                    np.testing.assert_array_equal(actual, expected)
        np.testing.assert_array_equal(expected_a[0], expected_b[0])
        self.assertGreater(np.max(abs(expected_a[1] - expected_b[1])), 1e-6)
        c = _theta(left, {**nominal, "b_tic": nominal["b_tic"] + 0.004})
        self.assertTrue(all(np.max(abs(x - y)) > 1e-6 for x, y in zip(left.mean(c), expected_a)))
        jitter = _theta(left, {**nominal, _SECOND + "_jitter": 0.00023})
        first, second = left.predict(a)
        changed_first, changed_second = left.predict(jitter)
        np.testing.assert_array_equal(first.mean, changed_first.mean)
        np.testing.assert_array_equal(second.mean, changed_second.mean)
        np.testing.assert_array_equal(first.effective_error, changed_first.effective_error)
        self.assertFalse(np.array_equal(second.effective_error, changed_second.effective_error))
        self.assertNotEqual(second.log_likelihood, changed_second.log_likelihood)

        bad = _theta(left, {**nominal, "A_rho": 0.0001})
        self.assertEqual(left.log_likelihood(bad), -np.inf)
        self.assertEqual(left(a), right(a))
        native = left._visits[0].transit._model
        with patch.object(native, "light_curve", side_effect=RuntimeError("native failure")):
            self.assertEqual(left.log_likelihood(a), -np.inf)
            with self.assertRaises(RuntimeError):
                left.with_blobs(a, strict_native_errors=True)
        with patch.object(native, "light_curve", side_effect=ValueError("incompatible input")):
            with self.assertRaisesRegex(ValueError, "incompatible input"):
                left.log_likelihood(a)
        self.assertEqual(left(a), right(a))

    def test_auxiliary_spawn_and_invalid_calibration_inverse(self) -> None:
        """Spawn from immutable resolved inputs after all source files are gone."""
        with _color_fixture() as (path, observation):
            spec = pickle.loads(pickle.dumps(resolve_run(path)))
            aux, = spec.auxiliary
            self.assertEqual(aux.companion_dataset, spec.datasets[0].name)
            self.assertEqual(aux.value_unit, "degree")
            np.testing.assert_array_equal(aux.columns[0].values, [57741.005, 57741.003])
            np.testing.assert_array_equal(aux.columns[1].values, [359.2, 0.7])
            self.assertFalse(aux.columns[1].values.flags.writeable)
            self.assertIsNone(aux.uncertainty_column)
        self.assertFalse(path.exists() or observation.exists())

        engine = ConfiguredPosterior(spec)
        view = engine.predict(_theta(engine, _named()))[0]
        with self.assertRaisesRegex(ValueError, "not invertible"):
            replace(view, dilution=0.).undilute(view.mean)
        with self.assertRaisesRegex(ValueError, "observed grid"):
            view.undilute(view.mean[:-1])

        named = _named()
        vectors = [_theta(engine, {**named, "b_tic": named["b_tic"] + shift})
                   for shift in (0., 0.000015, 0., -0.000015)]
        self.assertTrue(all(np.isfinite(engine(vector)) for vector in vectors))
        for mode in ("scalar", "blobs"):
            serial = build_serial_evaluator(spec, mode=mode)
            with spawn_posterior_pool(spec, workers=2, mode=mode) as pool:
                results = pool.map(evaluate_theta, vectors)
            self.assertEqual(results, [serial(vector) for vector in vectors])

    def test_two_planets_contribute_to_one_visit_density(self) -> None:
        """Compare a full configured two-planet visit with generated legacy flux."""
        with open_euler_cam(1) as (original, _, _):
            source = Path(original.config_file.path)
            config = source.with_name("b1a_two_planets.py")
            config.write_text(source.read_text() + "\n" + _SECOND_PLANET)
            spec = resolve_run(config)
            configured = Posterior.from_config(config, backend="configured")
            legacy = Posterior.from_config(config)
        point = nominal_points()["circular"]
        point.update(c_P=1.5, c_tic=57636.645, c_cosinc=0.065, c_ecosw=0.02, c_esinw=-0.06, c_Rrat=0.075)
        theta = _theta(configured, point)
        prediction, = configured.predict(theta)
        self.assertEqual([part.identity.planet for part in prediction.components], ["b", "c"])
        self.assertTrue(all(np.min(part.flux) < 0 for part in prediction.components))
        self.assertEqual(len(bind_visits(spec, configured.layout)), 1)
        direct = [physical_transit(spec.datasets[0], definition, _physical(spec, point))[0]
                  for definition in spec.transits]
        for part, expected in zip(prediction.components, direct, strict=True):
            np.testing.assert_allclose(part.flux, expected, atol=1e-12, rtol=0)
        np.testing.assert_array_equal(prediction.transit, prediction.components[0].flux + prediction.components[1].flux)
        mean = legacy.datasimulators.dataset_db["all"]
        np.testing.assert_allclose(prediction.mean, mean.function(np.array(
            [point[name] for name in mean.param_model_names_list]))[0], atol=1e-12, rtol=0)
        old = legacy.lnposteriors.dataset_db["all"]
        np.testing.assert_allclose(configured(theta), old.function(np.array(
            [point[name] for name in old.param_model_names_list])), atol=1e-8, rtol=0)
