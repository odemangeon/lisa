"""Independent numerical controls for analytic phase curves and eclipses."""

from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import replace
from math import acos, pi, sqrt
from pathlib import Path
import pickle
import unittest
from unittest.mock import patch

import batman
import numpy as np

from lisa import Posterior
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.posterior.core.parameter_layout import ParameterLayout
from lisa.posterior.core.resolve_run import resolve_run
from lisa.posterior.core.run_spec import ObservationColumn, ParameterSpec, PriorSpec, RunSpec, VisibilitySpec
from lisa.posterior.exoplanet.model.gravgroup.configured_occultation import BatmanVisibility, occultation_flux
from lisa.posterior.exoplanet.model.gravgroup.configured_transit import PhotometricDomainError
from lisa.sampling.execution import build_serial_evaluator, evaluate_theta, spawn_posterior_pool

from .euler_cam import nominal_points, open_euler_cam


def _overlap_visibility(separation: float, radius: float) -> float:
    """Compute the unhidden area fraction of a radius-r circle behind a unit circle."""
    if separation >= 1 + radius:
        return 1.0
    if separation <= 1 - radius:
        return 0.0
    x = (separation**2 + radius**2 - 1) / (2 * separation)
    y = separation - x
    overlap = radius**2 * acos(x / radius) + acos(y) - separation * sqrt(1 - y**2)
    return 1 - overlap / (pi * radius**2)


def _geometry(times: np.ndarray, *, samples: int = 1,
              duration: float | None = None) -> tuple[BatmanVisibility, ParameterLayout]:
    """Bind named test coordinates to an independently evaluated secondary grid."""
    roles = ("P", "tic", "rho", "cosinc", "ecosw", "esinw")
    spec = VisibilitySpec("test", "A", "b", "", tuple((role, role) for role in roles), "Rrat", samples)
    prior = PriorSpec("uniform", (("vmin", -1e5), ("vmax", 1e5)))
    layout = ParameterLayout(ParameterSpec(role, role, role, "dimensionless", None, prior)
                             for role in (*roles, "Rrat"))
    return BatmanVisibility(spec, layout, times, native_samples=samples, exposure_days=duration), layout


def _scaled_axis_oracle(period: float, density: float, e: float, omega: float) -> float:
    """Evaluate LISA's density conversion independently, with omega in radians."""
    from scipy.constants import day
    from astropy.constants import R_sun

    # Use the same nominal solar gravitational parameter as LISA's density scale.
    axis_metres = np.cbrt(1.32712440041e20 * density * (period * day / (2 * pi))**2)
    return axis_metres / R_sun.value * (1 + e * np.sin(omega)) / sqrt(1 - e**2)


def _reference_batman(times: np.ndarray, named: dict[str, float], depth: float = 1.0,
                      *, samples: int = 1, duration: float = 0.0) -> np.ndarray:
    """Calculate secondary timing via independent anomalies, then call batman."""
    e = np.hypot(named["ecosw"], named["esinw"])
    omega = np.arctan2(named["esinw"], named["ecosw"])
    true = np.array([pi / 2, 3 * pi / 2]) - omega
    anomaly = 2 * np.arctan2(sqrt(1 - e) * np.sin(true / 2), sqrt(1 + e) * np.cos(true / 2))
    mean = anomaly - e * np.sin(anomaly)
    params = batman.TransitParams()
    params.t0, params.per, params.rp = named["tic"], named["P"], named["Rrat"]
    params.t_secondary = params.t0 + ((mean[1] - mean[0]) % (2 * pi)) / (2 * pi) * params.per
    params.a = named["aR"] if "aR" in named else _scaled_axis_oracle(params.per, named["rho"], e, omega)
    params.inc, params.ecc, params.w = np.degrees(acos(named["cosinc"])), e, np.degrees(omega)
    params.limb_dark, params.u, params.fp = "uniform", [], depth
    return batman.TransitModel(params, times, transittype="secondary", supersample_factor=samples,
                               exp_time=duration).light_curve(params)


class StandaloneOccultationTests(unittest.TestCase):
    """Check normalized geometry, exposure, signed depth and native recovery."""

    def test_circular_contacts_and_grazing_against_disc_overlap(self) -> None:
        """Resolve total, partial and out-of-eclipse samples using circle areas."""
        times = np.r_[0.0, np.linspace(0.9, 1.1, 201)]
        evaluator, layout = _geometry(times)
        point = dict(P=2., tic=0., rho=1., cosinc=0.01, ecosw=0., esinw=0., Rrat=0.11)
        for grazing in (False, True):
            axis = _scaled_axis_oracle(point["P"], point["rho"], 0., 0.)
            point["cosinc"] = 1.02 / axis if grazing else 0.01
            phase = (times - 1.0) * pi
            distance = axis * np.hypot(np.sin(phase), point["cosinc"] * np.cos(phase))
            expected = np.array([_overlap_visibility(float(d), point["Rrat"]) if np.cos(p) > 0 else 1.0
                                 for p, d in zip(phase, distance, strict=True)])
            theta = np.array([point[name] for name in layout.names])
            visibility = evaluator(theta)
            np.testing.assert_allclose(visibility, expected, atol=1e-10, rtol=0)
            self.assertTrue(np.any((visibility > 0.001) & (visibility < 0.999)))
            self.assertEqual(visibility[0], 1.)
            self.assertEqual(visibility[101] > 0., grazing)
            for depth in (0.0007, -0.0002):
                np.testing.assert_allclose(occultation_flux(visibility, depth), depth * (expected - 1), atol=1e-13)

    def test_eccentric_exposure_and_native_guard(self) -> None:
        """Match direct integrated batman with independent eccentric timing and recover after errors."""
        times = np.linspace(0.7, 1.3, 73)
        samples, duration = 21, .026
        evaluator, layout = _geometry(times, samples=samples, duration=duration)
        named = dict(P=2., tic=0., rho=1., cosinc=0.048, ecosw=0.13, esinw=0.04, Rrat=0.10)
        theta = np.array([named[name] for name in layout.names])
        valid = evaluator(theta)
        for depth in (.00005, -.00015):
            actual = occultation_flux(valid, depth)
            expected = _reference_batman(times, named, depth, samples=samples, duration=duration) - 1 - depth
            np.testing.assert_allclose(actual, expected, atol=2e-12, rtol=0)
        changed = theta.copy()
        changed[layout.names.index("ecosw")] = -0.06
        self.assertGreater(np.max(np.abs(evaluator(changed) - valid)), .3)
        np.testing.assert_array_equal(evaluator(theta), valid)
        with patch.object(evaluator._model, "light_curve", side_effect=RuntimeError("native")):
            with self.assertRaises(PhotometricDomainError):
                evaluator(theta)
            with self.assertRaisesRegex(RuntimeError, "native"):
                evaluator(theta, strict_native_errors=True)
        with patch.object(evaluator._model, "light_curve", side_effect=ValueError("incompatible")):
            with self.assertRaisesRegex(ValueError, "incompatible"):
                evaluator(theta)
        np.testing.assert_array_equal(evaluator(theta), valid)


_FIRST = "LC_EulerCam_inst0"
_SECOND = "LC_EulerCam_inst1"
_PHASE_CONFIGURATION = '''
first, second = 'LC_EulerCam_inst0', 'LC_EulerCam_inst1'
bandpasses_LC = {first: 'blue', second: 'red'}
gaussian1 = {'category': 'gaussian', 'args': {'flux_offset': 'param', 'phase_offset': 'param', 'occultation': True},
             'param_extensions': {'planet': {'Rrat': '', 'A': '1', 'Foffset': '', 'Phi': '1', 'sigmaPhi': '1'}, 'star': {}}}
gaussian2 = {'category': 'gaussian', 'args': {'flux_offset': 'zero', 'phase_offset': 'param', 'occultation': True},
             'param_extensions': {'planet': {'Rrat': '', 'A': '2', 'Phi': '2', 'sigmaPhi': '2'}, 'star': {}}}
harmonic = {'category': 'sincos',
            'args': {'sincos': 'cos', 'factor_period': 1, 'flux_offset': 'param', 'phase_offset': 'param', 'occultation': False},
            'param_extensions': {'planet': {'A': 'Red', 'Phi': 'Red', 'Foffset': 'Red'}, 'star': {}}}
phasecurve_model['b'] = {'do': True, 'model_definitions': {'g1': gaussian1, 'g2': gaussian2, 'cos': harmonic},
                         'model4instrument': {first: ['g1', 'g2'], second: ['cos']}}
planet_priors = individual_priors['planets']['b']
for name in ('A1', 'A2', 'ARed', 'Foffset', 'FoffsetRed', 'Phi1', 'Phi2', 'PhiRed', 'sigmaPhi1', 'sigmaPhi2', 'Frat'):
    planet_priors[name] = {'category': 'uniform', 'args': {'vmin': -3., 'vmax': 3.}, 'unit': None}
'''
_OCCULTATION_CONFIGURATION = '''
eclipse = {'category': 'batman', 'param_extensions': {'planet': {'Rrat': '', 'Frat': ''}, 'star': {}}}
occultation_model['b'] = {'do': True, 'model_definitions': {'eclipse': eclipse},
                          'model4instrument': {first: 'eclipse', second: 'eclipse'}}
'''


@contextmanager
def _phase_fixture(extra: str = "") -> Iterator[Path]:
    """Use a scratch public-reader fixture with two bands and named phase bindings."""
    with open_euler_cam(2) as (legacy, _, _):
        original = Path(legacy.config_file.path)
        path = original.with_name("b1b_phases.py")
        path.write_text(original.read_text() + "\n" + _PHASE_CONFIGURATION + "\n" + extra)
        yield path


def _phase_point() -> dict[str, float]:
    """Return a named physical vector containing both positive and negative signals."""
    return {**nominal_points()["eccentric"], "b_A1": 0.00025, "b_A2": -0.00010, "b_ARed": 0.00018,
            "b_Foffset": 0.00004, "b_FoffsetRed": -0.00003, "b_Phi1": 0.16, "b_Phi2": -0.31,
            "b_PhiRed": 0.23, "b_sigmaPhi1": 0.07, "b_sigmaPhi2": -0.19, "b_Frat": -0.00012}


def _pack(engine: ConfiguredPosterior, named: dict[str, float]) -> np.ndarray:
    """Pack named values in the configured sampler's physical order."""
    return np.array([named[name] for name in engine.layout.names], dtype=np.float64)


def _same_grid(spec: RunSpec, grid: np.ndarray) -> RunSpec:
    """Replace observation columns for a bounded, independently chosen control grid."""
    datasets = []
    for dataset in spec.datasets:
        columns = tuple(ObservationColumn(column.name, grid if column.name == dataset.time_column else
                                          np.full(grid.shape, column.values[0], dtype=column.values.dtype))
                        for column in dataset.columns)
        datasets.append(replace(dataset, columns=columns))
    return replace(spec, datasets=tuple(datasets))


class AnalyticPhaseTests(unittest.TestCase):
    """Exercise the normal configured entry, diagnostics and worker transport."""

    def test_two_gaussians_shared_mask_and_unmasked_band(self) -> None:
        """Check wrap, signed amplitudes, fixed/alias binding and a single native call."""
        options = """
duplicates['b_Phi1'] = ['b_Phi2']
frozens.append('b_sigmaPhi2')
frozen_values['b_sigmaPhi2'] = {'value': -0.19, 'unit': None}
"""
        with _phase_fixture(options) as path:
            engine_spec = resolve_run(path)
        named = _phase_point()
        p, t0 = named["b_P"], named["b_tic"]
        relative = np.r_[np.linspace(-.9, .9, 81), -1e-8, 0., 1e-8, p - 1e-8, p + 1e-8]
        times = t0 + p / 2 + relative
        engine = ConfiguredPosterior(_same_grid(engine_spec, times))
        theta = _pack(engine, named)
        blue, _ = engine._visits
        native = blue.planetary._geometry[0][1]._model
        with patch.object(native, "light_curve", wraps=native.light_curve) as call:
            first, second = engine.predict(theta)
            self.assertEqual(call.call_count, 1)
        self.assertEqual((first.bandpass, second.bandpass), ("blue", "red"))
        self.assertEqual(len(first.visibility), 1)
        self.assertIs(first.phases[0].geometry, first.phases[1].geometry)
        self.assertFalse(second.visibility)
        x = 2*pi*(((times-t0)/p) % 1 - .5)
        a = named["b_Foffset"] + named["b_A1"]*np.exp(-.5*((x-named["b_Phi1"])/named["b_sigmaPhi1"])**2)
        b = named["b_A2"]*np.exp(-.5*((x-named["b_Phi1"])/-.19)**2)
        cosine = named["b_FoffsetRed"] + .5*named["b_ARed"]*(1+np.cos(2*pi*(times-t0)/p+named["b_PhiRed"]))
        np.testing.assert_allclose(first.phases[0].intrinsic, a, atol=1e-16, rtol=0)
        np.testing.assert_allclose(first.phases[1].intrinsic, b, atol=1e-16, rtol=0)
        np.testing.assert_allclose(first.intrinsic_planet_flux["A", "b"], a+b, atol=1e-16, rtol=0)
        np.testing.assert_allclose(second.phases[0].intrinsic, cosine, atol=1e-16, rtol=0)
        np.testing.assert_allclose(first.astrophysical, first.transit + (a+b)*first.visibility[0].fraction, atol=1e-16)
        for view, mean in zip((first, second), engine.mean(theta), strict=True):
            np.testing.assert_array_equal(view.mean, mean)
            np.testing.assert_allclose(view.undilute(view.mean), view.astrophysical, atol=2e-16)
        changed = _pack(engine, {**named, "b_A1": 0.0001, "b_tic": t0 + .003})
        expected_a, expected_b = engine.with_blobs(theta), engine.with_blobs(changed)
        alternate = ConfiguredPosterior(_same_grid(engine_spec, times))
        self.assertEqual([engine.with_blobs(value) for value in (theta, changed, theta)],
                         [expected_a, expected_b, expected_a])
        self.assertEqual([alternate.with_blobs(value) for value in (changed, theta, changed)],
                         [expected_b, expected_a, expected_b])
        invalid = _pack(engine, {**named, "b_sigmaPhi1": 0.})
        self.assertEqual(engine.log_likelihood(invalid), -np.inf)
        self.assertEqual(engine.with_blobs(theta), expected_a)

    def test_harmonic_modes_and_multiple_planet_geometries(self) -> None:
        """Check harmonic normalization and an independent epoch for a second planet."""
        with _phase_fixture() as path:
            spec = resolve_run(path)
        named = _phase_point()
        times = named["b_tic"] + named["b_P"] * np.linspace(-.15, 1.15, 181)
        grids = _same_grid(spec, times)
        blue, _, red = spec.phases
        for wave, baseline, family in (("sin", None, "sincos"), ("cos", 0., "beaming"),
                                       ("cos", -.000023, "ellipsoidal"), (None, None, "sincos")):
            component = replace(red, family=family, wave=wave, baseline=baseline, period_factor=.5)
            engine = ConfiguredPosterior(replace(grids, phases=(blue, component)))
            actual = engine.predict(_pack(engine, named))[1].phases[0].visible
            if wave is None:
                np.testing.assert_array_equal(actual, np.full_like(times, named["b_ARed"]))
            else:
                phase = 4*pi*(times-named["b_tic"])/named["b_P"] + named["b_PhiRed"]
                wave_function = np.sin if wave == "sin" else np.cos
                expected = named["b_ARed"] / 2 * wave_function(phase)
                if baseline is not None:
                    expected += named["b_ARed"] / 2 + baseline
                np.testing.assert_allclose(actual, expected, atol=1e-16, rtol=0)
        orbit = dict(blue.geometry.orbital_parameters)
        orbit["tic"] = "c_tic"
        second = replace(blue, planet="c", epoch="c_tic", geometry=replace(
            blue.geometry, planet="c", orbital_parameters=tuple(sorted(orbit.items()))))
        reference_epoch = next(parameter for parameter in spec.parameters if parameter.name == "b_tic")
        more = (*spec.parameters, replace(reference_epoch, name="c_tic", canonical_name="c_tic"))
        engine = ConfiguredPosterior(replace(grids, parameters=more, phases=(blue, second, red)))
        visit = engine.predict(_pack(engine, {**named, "c_tic": named["b_tic"] + .11}))[0]
        self.assertEqual([view.geometry.planet for view in visit.visibility], ["b", "c"])
        self.assertGreater(np.max(abs(visit.visibility[0].fraction - visit.visibility[1].fraction)), .9)
        np.testing.assert_allclose(visit.astrophysical, visit.transit + visit.phases[0].visible + visit.phases[1].visible,
                                   atol=1e-16, rtol=0)

    def test_explicit_stellar_phases_remain_visible_at_secondary(self) -> None:
        """Resolve two stellar harmonics alongside a fully occulted planet."""
        stellar = """
for family, extension in [('ellipsoidal', 'Ell'), ('beaming', 'Beam')]:
    phasecurve_model['b']['model_definitions'][family] = {
        'category': family, 'param_extensions': {'planet': {'A': extension}, 'star': {}}}
    phasecurve_model['b']['model4instrument'][first].append(family)
    planet_priors['A' + extension] = {'category': 'uniform', 'args': {'vmin': -1., 'vmax': 1.}, 'unit': None}
"""
        with _phase_fixture(stellar) as path:
            spec = resolve_run(path)
            path.write_text(path.read_text() + "\nphasecurve_model['b']['model_definitions']['beaming']['args'] = {'occultation': True}\n")
            with self.assertRaisesRegex(ValueError, "Stellar phase component.*planetary visibility"):
                resolve_run(path)
        named = {**_phase_point(), "b_tic": 0., "b_P": 2., "b_ecosw": 0., "b_esinw": 0.,
                 "b_AEll": .00013, "b_ABeam": .00020, "b_cosinc": .01}
        times = np.array([.99, 1., 1.01, 1.30])
        grid = _same_grid(spec, times)
        engine = ConfiguredPosterior(grid)
        view = engine.predict(_pack(engine, named))[0]
        gaussian1, gaussian2, ellipsoidal, beaming = view.phases
        total, = view.visibility
        np.testing.assert_array_equal(total.fraction[:3], np.zeros(3))
        np.testing.assert_array_equal(gaussian1.visible[:3] + gaussian2.visible[:3], np.zeros(3))
        for component in (ellipsoidal, beaming):
            self.assertTrue(component.definition.is_stellar)
            self.assertIsNone(component.geometry)
            np.testing.assert_array_equal(component.visible, component.intrinsic)
            self.assertTrue(np.any(component.visible[:3] != 0.))
        np.testing.assert_allclose(view.intrinsic_planet_flux["A", "b"], gaussian1.intrinsic + gaussian2.intrinsic)
        np.testing.assert_allclose(view.astrophysical[:3], ellipsoidal.visible[:3] + beaming.visible[:3])
        masked = replace(ellipsoidal.definition, geometry=gaussian1.geometry)
        with self.assertRaisesRegex(ValueError, "stellar phase component.*planetary visibility"):
            ConfiguredPosterior(replace(grid, phases=tuple(masked if phase == ellipsoidal.definition else phase
                                                           for phase in grid.phases)))

    def test_occultation_combinations_through_public_entry(self) -> None:
        """Reject duplicate masks, retain unmasked sums and allow eclipse-only visits."""
        with _phase_fixture(_OCCULTATION_CONFIGURATION) as path:
            with self.assertRaisesRegex(ValueError, "count the same occultation twice"):
                Posterior.from_config(str(path), backend="configured")
        unmasked = "\ngaussian1['args']['occultation'] = gaussian2['args']['occultation'] = False\n"
        unmasked += "\nfor model in (gaussian1, gaussian2):\n    del model['param_extensions']['planet']['Rrat']\n"
        for extras in (unmasked, "\nphasecurve_model['b']['do'] = transit_model['b']['do'] = False\n"):
            with _phase_fixture(_OCCULTATION_CONFIGURATION + extras) as path:
                engine = Posterior.from_config(str(path), backend="configured")
            named = _phase_point()
            for visit in engine.predict(_pack(engine, named)):
                self.assertEqual(len(visit.occultations), 1)
                self.assertEqual(len(visit.visibility), 1)
                eclipse, = visit.occultations
                expected = named["b_Frat"] * (visit.visibility[0].fraction - 1)
                np.testing.assert_array_equal(eclipse.flux, expected)
                self.assertEqual(bool(visit.phases), extras == unmasked)

    def test_standalone_direct_axis_binding(self) -> None:
        """Resolve the legacy direct a/Rstar option and independently check eclipse flux."""
        extra = _OCCULTATION_CONFIGURATION + """
phasecurve_model['b']['do'] = transit_model['b']['do'] = False
orbit = orbital_model['b']['model_definitions']['']
orbit['parametrisation']['use_aR'] = True
orbit['param_extensions']['planet']['aR'] = ''
orbit['param_extensions']['star'].pop('rho', None)
planet_priors['aR'] = {'category': 'uniform', 'args': {'vmin': 1., 'vmax': 30.}, 'unit': None}
"""
        with _phase_fixture(extra) as path:
            spec = resolve_run(path)
        named = {**_phase_point(), "b_tic": 0., "b_P": 2., "b_aR": 7.3}
        times = np.linspace(.7, 1.3, 83)
        engine = ConfiguredPosterior(_same_grid(spec, times))
        view = engine.predict(_pack(engine, named))[0]
        definition, = view.occultations
        values = {role: named[name] for role, name in definition.geometry.orbital_parameters}
        values["Rrat"] = named[definition.geometry.radius_ratio]
        depth = named[definition.definition.depth]
        expected = _reference_batman(times, values, depth) - 1 - depth
        self.assertNotIn("rho", values)
        self.assertGreater(np.max(np.abs(expected)), 1e-5)
        np.testing.assert_allclose(definition.flux, expected, atol=1e-12, rtol=0)

    def test_product_convergence_and_factor_one_equivalence(self) -> None:
        """Measure midpoint and product formulas against independent fine-grid integration."""
        named = {**_phase_point(), "b_tic": 0., "b_P": 2., "A_rho": 1., "b_cosinc": .035,
                 "b_ecosw": .10244, "b_esinw": .08004, "b_Rrat": .11}
        with _phase_fixture(f"phase_exposure_LC = {{'{_FIRST}': 'product'}}\n") as path:
            spec = resolve_run(path)
        times = np.r_[np.linspace(.81, 1.24, 111), 0.0, 0.25, 0.6]
        geometry = {role: named[name] for role, name in spec.phases[0].geometry.orbital_parameters}
        geometry["Rrat"] = named[spec.phases[0].geometry.radius_ratio]
        for duration in (.001, .02043402778, .06):
            fine_offsets = duration * ((np.arange(4096) + .5)/4096 - .5)
            fine = times[:, None] + fine_offsets
            fine_v = (_reference_batman(fine.ravel(), geometry)-1).reshape(fine.shape)
            fine_a = 2*pi*((fine/2) % 1-.5)
            fine_f = .00004 + .00025*np.exp(-.5*((fine_a-.16)/.07)**2)
            reference = (fine_f*fine_v).mean(axis=1)
            errors = []
            for samples in (1, 21, 101):
                dataset, *others = spec.datasets
                base = _same_grid(replace(spec, datasets=(replace(dataset, exposure_days=duration), *others)), times)
                views = {}
                for mode in ("product", "legacy"):
                    phases = tuple(replace(phase, supersampling=samples, integration=mode,
                                           geometry=replace(phase.geometry, supersampling=samples))
                                   if phase.geometry else phase for phase in base.phases)
                    candidate = ConfiguredPosterior(replace(base, phases=phases))
                    views[mode] = candidate.predict(_pack(candidate, named))[0]
                modern, legacy = views["product"], views["legacy"]
                if samples == 1:
                    np.testing.assert_array_equal(modern.mean, legacy.mean)
                    np.testing.assert_array_equal(modern.phases[0].visible, legacy.phases[0].visible)
                errors.append(float(np.max(abs(modern.phases[0].visible-reference))))
                np.testing.assert_allclose(legacy.phases[0].visible,
                                           legacy.phases[0].intrinsic * legacy.visibility[0].fraction, atol=1e-16)
            self.assertGreater(errors[0], errors[1])
            self.assertGreater(errors[1], errors[2])
            self.assertLess(errors[2], 2e-6)
            self.assertGreater(np.max(abs(modern.phases[0].visible-legacy.phases[0].visible)), 2e-8)

    def test_resolved_spec_serial_and_spawn(self) -> None:
        """Transport phase instances and worker-local batman state without their inputs."""
        exposure = f"SuperSamps_LC['{_FIRST}'] = dict(supersamp=5, exptime=.01)\n"
        exposure += f"phase_exposure_LC = {{'{_FIRST}': 'product'}}\n"
        with _phase_fixture(exposure) as path:
            resolved = pickle.loads(pickle.dumps(resolve_run(path)))
        self.assertFalse(path.exists())
        self.assertEqual(resolved.phases[0].integration, "product")
        self.assertEqual(resolved.phases[0].supersampling, 5)
        engine = ConfiguredPosterior(resolved)
        named = _phase_point()
        a = _pack(engine, named)
        b = _pack(engine, {**named, "b_Phi1": named["b_Phi1"] + .01, "b_tic": named["b_tic"] + .0001})
        points = [a, b, a, b]
        for mode in ("scalar", "blobs"):
            serial = build_serial_evaluator(resolved, mode=mode)
            with spawn_posterior_pool(resolved, workers=2, mode=mode) as pool:
                self.assertEqual(pool.map(evaluate_theta, points), [serial(point) for point in points])
