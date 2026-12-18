"""Independent qualification of configured ordered shared spline photometry."""

from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import replace
from pathlib import Path
import pickle
import runpy
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock, patch
import warnings

import numpy as np

from lisa import Posterior
from lisa.emcee_tools.configured_exploration import explore_configured, open_configured_chain
from lisa.emcee_tools.configured_initialization import initialize_walkers
from lisa.posterior.core.likelihood.decorrelation import configured_spline
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.posterior.core.likelihood.decorrelation.configured_spline import OrderedSpline, SplineDomainError
from lisa.posterior.core.resolve_run import resolve_run
from lisa.posterior.core.run_spec import ObservationColumn, RunSpec
from lisa.sampling.execution import build_serial_evaluator, evaluate_theta, spawn_posterior_pool

from .spline_reference import replay
from .test_b1b_photometry import _FIRST, _SECOND, _pack, _phase_fixture, _phase_point


_FIXTURE_CONFIG = '''
d = 'LC_WASP-151_EulerCam_'
i = 'IND-{}_WASP-151_EulerCam_{}'
for axis in ('ROLL', 'CX', 'CY'):
    category = 'IND-' + axis
    l_dataset.extend([i.format(axis, visit) + '.txt' for visit in (0, 1)])
    d_inst_model_def[category] = {'EulerCam': {'0': 'inst', '1': 'inst'}}
    d_noise_model_def[category] = {'EulerCam': {'inst': None}}
    individual_priors['instruments'][category] = {'EulerCam': {'inst': {}}}
    globals()[axis] = {key: {'polynomial': {'do': False, 'order': 0, 'tref': None}}
                       for key in ('all', category + '_EulerCam_inst')}
auxiliary_units = {'IND-ROLL': 'degree', 'IND-CX': 'pixel', 'IND-CY': 'pixel'}
def uni(visit):
    return {'category': 'spline', 'spline_type': 'UnivariateSpline', 'spline_kwargs': {'k': 3},
            'match datasets': {d + str(visit): i.format('ROLL', visit)}}
def xy(visits):
    return {'category': 'bispline', 'spline_type': 'SmoothBivariateSpline', 'spline_kwargs': {'kx': 3, 'ky': 3},
            'match datasets': {d + str(visit): {'X': i.format('CX', visit), 'Y': i.format('CY', visit)}
                               for visit in visits}}
decorrelation_likelihood_LC = {'do': True, 'model_definitions': {'R0': uni(0), 'R1': uni(1), 'XY': xy([1, 0]),
                                                                'XY0': xy([0])},
                              'order_models': ['R0', 'R1', 'XY', 'XY0']}
individual_priors['instruments']['LC']['EulerCam']['inst1']['jitter'] = (
    individual_priors['instruments']['LC']['EulerCam']['inst0']['jitter'].copy())
individual_priors['instruments']['LC']['EulerCam']['inst1']['DeltaF'] = (
    individual_priors['instruments']['LC']['EulerCam']['inst0']['DeltaF'].copy())
del duplicates[first + '_jitter'], duplicates[first + '_DeltaF']
frozen_values[first + '_contam']['value'] = .07
frozen_values[second + '_contam']['value'] = .03
polynomial_model_LC[first] = {'do': True, 'order': 1, 'tref': 57741.}
individual_priors['instruments']['LC']['EulerCam']['inst0']['drift1'] = {
    'category': 'uniform', 'args': {'vmin': -.5, 'vmax': .5}, 'unit': None}
'''


@contextmanager
def spline_fixture(extra: str = "") -> Iterator[tuple[Path, dict]]:
    """Stage two unequal synthetic visits with tied indicators and shared XY."""
    with _phase_fixture(_FIXTURE_CONFIG + extra) as path:
        sections = runpy.run_path(str(path))
        rng = np.random.default_rng(413)
        folder = Path(sections["data_folder"])
        for visit, size in enumerate((61, 73)):
            times = 57741. + .1*visit + np.linspace(-.04, .04, size)
            x, y = rng.uniform(-1, 1, (2, size))
            roll = np.round(x + .4*y, 1)
            observations = 1 - (.07 if visit == 0 else .03) + .002*roll**2 + .004*x*y + .001*y
            errors = .00045 + .00010*np.arange(size)/size
            filename = sections["l_dataset"][visit]
            np.savetxt(folder/filename, np.column_stack((times, observations, errors)),
                       header="time flux flux_err", comments="")
            for axis, values in (("ROLL", roll), ("CX", x), ("CY", y)):
                name = f"IND-{axis}_WASP-151_EulerCam_{visit}.txt"
                np.savetxt(folder/name, np.column_stack((times, values)), header=f"time {axis}", comments="")
        yield path, sections


def named_point() -> dict[str, float]:
    """Physical parameter point with nonzero phase, calibration and distinct jitter."""
    return {**_phase_point(), _FIRST+"_DeltaF": .0003, _SECOND+"_DeltaF": -.0004,
            _FIRST+"_jitter": .00015, _SECOND+"_jitter": .00023, _FIRST+"_drift1": .003}


def column(record, name: str) -> np.ndarray:
    """Read the named immutable observation column."""
    return next(col.values for col in record.columns if col.name == name)


def inputs(spec: RunSpec) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Extract native independent oracle flux and indicator arrays."""
    return ({d.name: column(d, d.flux_column) for d in spec.datasets},
            {a.name: column(a, a.value_column) for a in spec.auxiliary})


# SciPy 1.17.1 uses different capitalization and line breaks in curfit and surfit.
# Induce the documented warnings at the constructor boundary without relying on
# an unstable numerical search for an iteration-limit failure.
_MAXIT_WARNINGS = (
    (0, "UnivariateSpline", """
The maximal number of iterations maxit (set to 20 by the program)
allowed for finding a smoothing spline with fp=s has been reached: s
too small.
There is an approximation returned but the corresponding weighted sum
of squared residuals does not satisfy the condition abs(fp-s)/s < tol."""),
    (2, "SmoothBivariateSpline", """
the maximal number of iterations maxit (set to 20 by the program)
allowed for finding a smoothing spline with fp=s has been reached:
s too small.
Weighted sum of squared residuals does not satisfy abs(fp-s)/s < tol.
Try increasing maxit by passing it as a keyword argument."""),
)


class OrderedSplineTests(unittest.TestCase):
    """Validate joint fit order, public input checks and process isolation."""

    def test_independent_replay_and_joint_subset(self) -> None:
        """Compare every stage against direct FITPACK and qualify detrending."""
        with spline_fixture() as (path, sections):
            spec = resolve_run(path)
        reference = sections["decorrelation_likelihood_LC"]
        engine = ConfiguredPosterior(spec)
        base = ConfiguredPosterior(replace(spec, splines=()))
        named = named_point()
        theta = _pack(engine, named)
        flux, axes = inputs(spec)
        initial = dict(zip(flux, base.mean(theta), strict=True))
        expected, stages = replay(initial, flux, axes, reference)
        emitted_style, _ = replay(initial, flux, axes, reference, ["R0", "XY", "XY0", "R1"])
        self.assertGreater(max(np.max(abs(expected[name]-emitted_style[name])) for name in flux), .0003)
        for operation in engine.spline_diagnostics(theta):
            raw, centered, fit, deltas = stages[operation.definition.name]
            np.testing.assert_array_equal(operation.residuals, raw)
            np.testing.assert_array_equal(operation.centered_residuals, centered)
            for match, actual in zip(operation.definition.matches, operation.corrections, strict=True):
                np.testing.assert_array_equal(actual, deltas[match.dataset])
            x = operation.fitted.coordinates[0]
            if len(operation.fitted.coordinates) == 1:
                interior = np.array([(x[0]+x[-1])/2])
                np.testing.assert_array_equal(operation.fitted.predict(interior), fit(interior))
                with self.assertRaisesRegex(ValueError, "outside"):
                    operation.fitted.predict(np.array([x[-1]+1]))
            else:
                point = tuple(np.array([coordinate.mean()]) for coordinate in operation.fitted.coordinates)
                np.testing.assert_array_equal(operation.fitted.predict(*point), fit(*point, grid=False))
        result = engine.predict(theta)
        for index, view in enumerate(result):
            name = view.dataset
            np.testing.assert_array_equal(view.initial_mean, initial[name])
            np.testing.assert_array_equal(view.mean, expected[name])
            np.testing.assert_array_equal(engine.mean(theta)[index], view.mean)
            np.testing.assert_allclose(view.initial_mean+view.cumulative_spline, view.mean, atol=4e-16, rtol=0)
            np.testing.assert_allclose(view.undilute(view.mean), view.astrophysical, atol=4e-16, rtol=0)
            np.testing.assert_allclose(view.undiluted_error, view.effective_error/abs(view.dilution))
            np.testing.assert_array_equal(view.residual, flux[name] - expected[name])
            sigma = np.hypot(column(spec.datasets[index], spec.datasets[index].uncertainty_column),
                             named[spec.gaussians[index].jitter_parameter])
            manual = -.5*np.sum((view.residual/sigma)**2+np.log(2*np.pi*sigma*sigma))
            self.assertAlmostEqual(view.log_likelihood, manual, places=10)
        subset, = engine.predict(theta, datasets=[result[1].dataset])
        np.testing.assert_array_equal(subset.mean, result[1].mean)
        np.testing.assert_array_equal(subset.cumulative_spline, result[1].cumulative_spline)
        likelihood = sum(view.log_likelihood for view in result)
        self.assertEqual(likelihood, engine.log_likelihood(theta))
        self.assertEqual(engine.likelihood_terms(theta), {v.dataset: v.log_likelihood for v in result})

        # A dataset declaration permutation cannot reorder operation members.
        permuted = ConfiguredPosterior(replace(spec, datasets=spec.datasets[::-1]))
        new = {view.dataset: view.mean for view in permuted.predict(theta)}
        for view in result:
            np.testing.assert_array_equal(new[view.dataset], view.mean)

        shifted = _pack(engine, {**named, _FIRST+"_drift1": .013, "b_A1": named["b_A1"]+.0002})
        stage_a = engine.spline_diagnostics(theta)
        stage_b = engine.spline_diagnostics(shifted)
        np.testing.assert_array_equal(stage_a[1].corrections[0], stage_b[1].corrections[0])
        self.assertGreater(np.max(abs(stage_a[2].corrections[0] - stage_b[2].corrections[0])), 1e-6)
        alternate = ConfiguredPosterior(spec)
        baseline = engine.with_blobs(theta)
        varied = engine.with_blobs(shifted)
        self.assertEqual([alternate.with_blobs(v) for v in (shifted, theta, shifted)], [varied, baseline, varied])
        self.assertEqual([engine.with_blobs(v) for v in (theta, shifted, theta)], [baseline, varied, baseline])

    def test_invalid_associations_and_interpolating_ties(self) -> None:
        """Reject shifted, swapped, missing and ambiguous rows at the input boundary."""
        with spline_fixture() as (path, sections):
            spec = resolve_run(path)
            folder = Path(sections["data_folder"])
            filename = folder/"IND-ROLL_WASP-151_EulerCam_0.txt"
            original = filename.read_text()
            rows = original.splitlines()
            for broken in ("\n".join([rows[0], rows[2], rows[1], *rows[3:]]), "\n".join(rows[:-1])):
                filename.write_text(broken+"\n")
                with self.assertRaisesRegex(ValueError, "match every timestamp"):
                    resolve_run(path)
            filename.write_text(original)
            path.write_text(path.read_text()+"\ndecorrelation_likelihood_LC['order_models'] += ['R0']\n")
            with self.assertRaisesRegex(ValueError, "unique, defined order_models"):
                resolve_run(path)
        baseline = spec.splines[0]
        bad = replace(baseline, smoothing=0.)
        with self.assertRaisesRegex(ValueError, "tied interpolation"):
            ConfiguredPosterior(replace(spec, splines=(bad,)))
        foreign = replace(baseline.matches[0], indicators=spec.splines[1].matches[0].indicators)
        with self.assertRaisesRegex(ValueError, "not an auxiliary series for this visit"):
            ConfiguredPosterior(replace(spec, splines=(replace(baseline, matches=(foreign,)),)))

    def test_failure_policy_and_recovery(self) -> None:
        """Reject invalid fit results atomically and allow unexpected errors to escape."""
        with spline_fixture() as (path, _):
            engine = Posterior.from_config(path, backend="configured")
        theta = _pack(engine, named_point())
        valid = engine.with_blobs(theta)
        with patch.object(OrderedSpline, "fit", side_effect=SplineDomainError("recognized")):
            self.assertEqual(engine.with_blobs(theta)[0], -np.inf)
            self.assertEqual(set(engine.likelihood_terms(theta).values()), {-np.inf})
            with self.assertRaisesRegex(SplineDomainError, "recognized"):
                engine.predict(theta)
        with patch.object(OrderedSpline, "fit", side_effect=RuntimeError("unexpected")):
            with self.assertRaisesRegex(RuntimeError, "unexpected"):
                engine.log_likelihood(theta)
        self.assertEqual(engine.with_blobs(theta), valid)

    def test_maximum_iteration_warnings_reject_proposals(self) -> None:
        """Reject both FITPACK iteration failures before any correction or scoring."""
        with spline_fixture() as (path, _):
            spec = resolve_run(path)
        for index, constructor, message in _MAXIT_WARNINGS:
            with self.subTest(constructor=constructor):
                definition = spec.splines[index]
                engine = ConfiguredPosterior(replace(spec, splines=(definition,)))
                theta = _pack(engine, named_point())
                valid = engine.with_blobs(theta)
                self.assertTrue(np.isfinite(valid).all())
                means = engine._initial_means(theta)
                original = tuple(mean.copy() for mean in means)
                rejected_fit = Mock()
                trace = Mock()
                corrections = Mock()

                def failed_fit(*args, **kwargs):
                    """Emulate the FITPACK warning and unusable returned approximation."""
                    warnings.warn(message, UserWarning)
                    return rejected_fit

                with patch.object(configured_spline, constructor, side_effect=failed_fit):
                    with self.assertRaisesRegex(SplineDomainError, "requested smoothing"):
                        engine._splines[0].apply(engine._fluxes, means, record=trace,
                                                 record_corrections=corrections)
                    for mean, before in zip(means, original, strict=True):
                        np.testing.assert_array_equal(mean, before)
                    trace.assert_not_called()
                    corrections.assert_not_called()
                    self.assertEqual(engine.log_likelihood(theta), -np.inf)
                    self.assertEqual(engine(theta), -np.inf)
                    for strict in (False, True):
                        self.assertEqual(engine.with_blobs(theta, strict_native_errors=strict),
                                         (-np.inf, -np.inf, valid[2]))
                    self.assertEqual(set(engine.likelihood_terms(theta).values()), {-np.inf})
                    with self.assertRaisesRegex(SplineDomainError, "requested smoothing"):
                        engine.predict(theta)
                    count = 2 * len(theta)
                    with patch.object(engine.prior, "sample", return_value=np.tile(theta, (count, 1))):
                        with self.assertRaisesRegex(
                            ValueError, f"accepted 0/{count}.*nonfinite posterior: {count}"
                        ):
                            initialize_walkers(engine, nwalkers=count, rng=np.random.default_rng(7),
                                               max_attempts=count, mode="blobs")
                rejected_fit.assert_not_called()
                self.assertEqual(engine.with_blobs(theta), valid)

    def test_maximum_iteration_warnings_redraw_candidates(self) -> None:
        """Replace one warned candidate and retain the other valid rows and scores."""
        with spline_fixture() as (path, _):
            spec = resolve_run(path)
        for index, constructor, message in _MAXIT_WARNINGS:
            with self.subTest(constructor=constructor):
                engine = ConfiguredPosterior(replace(spec, splines=(spec.splines[index],)))
                theta = _pack(engine, named_point())
                count = 2 * len(theta) + 2
                positions = theta + np.random.default_rng(12).normal(size=(count, len(theta))) * 2e-7
                valid = np.array([engine.with_blobs(row) for row in positions])
                self.assertTrue(np.isfinite(valid).all())
                real_fit = getattr(configured_spline, constructor)
                rejected_fit = Mock()
                first = True

                def fail_once(*args, **kwargs):
                    """Warn for the first candidate and use actual FITPACK for replacements."""
                    nonlocal first
                    if first:
                        first = False
                        warnings.warn(message, UserWarning)
                        return rejected_fit
                    return real_fit(*args, **kwargs)

                with (patch.object(configured_spline, constructor, side_effect=fail_once),
                      patch.object(engine.prior, "sample", side_effect=[positions, positions[:1]]) as draw):
                    state = initialize_walkers(engine, nwalkers=count, rng=np.random.default_rng(7),
                                               max_attempts=count+1, mode="blobs", require_distinct=True)
                order = np.r_[1:count, 0]
                self.assertEqual([call.args[1] for call in draw.call_args_list], [count, 1])
                np.testing.assert_array_equal(state.coords, positions[order])
                np.testing.assert_array_equal(state.log_prob, valid[order, 0])
                np.testing.assert_array_equal(state.blobs["log_likelihood"], valid[order, 1])
                np.testing.assert_array_equal(state.blobs["log_prior"], valid[order, 2])
                rejected_fit.assert_not_called()

    def test_unexpected_fitpack_warnings_propagate(self) -> None:
        """Preserve explicit errors for unknown messages and warning categories."""
        with spline_fixture() as (path, _):
            spec = resolve_run(path)
        for index, constructor, maxit in _MAXIT_WARNINGS:
            engine = ConfiguredPosterior(replace(spec, splines=(spec.splines[index],)))
            theta = _pack(engine, named_point())
            count = 2 * len(theta)
            for message, category in (("Unclassified FITPACK status", UserWarning), (maxit, RuntimeWarning)):
                with self.subTest(constructor=constructor, category=category):
                    def unexpected_fit(*args, **kwargs):
                        """Emit a warning outside the accepted rejection classification."""
                        warnings.warn(message, category)
                        return Mock()

                    with patch.object(configured_spline, constructor, side_effect=unexpected_fit):
                        diagnostic = rf"unexpected spline warning \({category.__name__}\)"
                        with self.assertRaisesRegex(RuntimeError, diagnostic):
                            engine(theta)
                        with patch.object(engine.prior, "sample", return_value=np.tile(theta, (count, 1))):
                            with self.assertRaisesRegex(RuntimeError, diagnostic):
                                initialize_walkers(engine, nwalkers=count, rng=np.random.default_rng(7),
                                                   max_attempts=count)

    def test_native_rank_warning_and_unsatisfied_smoothing(self) -> None:
        """Qualify a usable rank-deficient fit and a real FITPACK storage failure."""
        with spline_fixture() as (path, _):
            spec = resolve_run(path)
        definition = spec.splines[-1]
        first = spec.datasets[0]
        count = 60
        dataset = replace(first, columns=tuple(ObservationColumn(col.name, col.values[:count]) for col in first.columns))
        selected = definition.matches[0].indicators

        def bind(x, y, smoothing):
            """Build a single observed group around the chosen numerical control."""
            aux = {}
            for identity, values in zip(selected, (x, y), strict=True):
                original = next(row for row in spec.auxiliary if row.name == identity)
                aux[identity] = replace(original, columns=(
                    ObservationColumn(original.time_column, column(dataset, dataset.time_column)),
                    ObservationColumn(original.value_column, values),
                ))
            return OrderedSpline(replace(definition, smoothing=smoothing), {dataset.name: dataset}, aux, {dataset.name: 0})

        # Pin the start of the selected PCG64 trial so the FITPACK status
        # remains reproducible without rerunning the exploratory search.
        rng = np.random.default_rng(591)
        rng.bit_generator.state = {**rng.bit_generator.state, "state": {
            "state": 229644494468573316388724152739470170853, "inc": 31886937427809880744903127807401013945}}
        x, y = np.round(2*rng.uniform(-1, 1, (2, count)))
        residual = np.sin(18*x+1.3*y)+.35*rng.normal(size=count)
        stage = bind(x, y, 4.5)
        observed = np.zeros(count)
        retained = []
        stage.apply((residual,), (observed,), record=retained.append)
        self.assertEqual(retained[0].fitted.status, "ier=-19")
        self.assertAlmostEqual(float(np.sum((retained[0].centered_residuals-observed)**2)), 4.499715068755052)

        rng = np.random.default_rng(42)
        x, y = rng.uniform(-1, 1, (2, count))
        rejected = bind(x, y, 1.e-10)
        untouched = np.zeros(count)
        with self.assertRaisesRegex(SplineDomainError, "requested smoothing"):
            rejected.apply((rng.normal(size=count),), (untouched,))
        np.testing.assert_array_equal(untouched, np.zeros(count))

    def test_spawn_without_sources(self) -> None:
        """Verify identical worker-local shared spline fitting after input deletion."""
        with spline_fixture() as (path, sections):
            spec = pickle.loads(pickle.dumps(resolve_run(path)))
            directory = Path(sections["data_folder"])
        self.assertFalse(path.exists() or directory.exists())
        engine = ConfiguredPosterior(spec)
        named = named_point()
        points = [_pack(engine, {**named, _FIRST+"_drift1": named[_FIRST+"_drift1"]+change})
                  for change in (0., .005, 0., -.003)]
        for mode in ("scalar", "blobs"):
            serial = build_serial_evaluator(spec, mode=mode)
            expected = [serial(point) for point in points]
            with spawn_posterior_pool(spec, workers=2, mode=mode) as pool:
                self.assertEqual(pool.map(evaluate_theta, points), expected)

    def test_bounded_emcee_smoke(self) -> None:
        """Write and reopen a short chain using the ordinary configured explorer."""
        with spline_fixture() as (config, _):
            spec = resolve_run(config)
        engine = ConfiguredPosterior(spec)
        center = _pack(engine, named_point())
        walkers = 2*len(center)+2
        positions = center + np.random.default_rng(12).normal(size=(walkers, len(center)))*2e-7
        with TemporaryDirectory() as working:
            output = Path(working)/"splines.h5"
            explore_configured(spec, output, positions=positions, parameter_names=engine.layout.names,
                               seed=35, mode="blobs", nsteps=2)
            reader = open_configured_chain(spec, output, mode="blobs")
            self.assertEqual(reader.get_chain().shape, (2, walkers, len(center)))
            self.assertTrue(np.isfinite(reader.get_log_prob()).all())
