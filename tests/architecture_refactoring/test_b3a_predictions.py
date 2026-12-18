"""Scientific reconstruction, grid conventions, joint batches and orbital outputs."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from lisa import Posterior
from lisa.analysis import ExternalInput, PredictionKey, open_run
from lisa.emcee_tools import explore
from lisa.posterior.core.likelihood.decorrelation.configured_spline import OrderedSpline
from lisa.posterior.core.photometric_grid import AstrophysicalGrid
from lisa.posterior.exoplanet.model.gravgroup.configured_occultation import BatmanVisibility

from .spline_reference import replay
from .test_b1b_photometry import _FIRST, _pack, _phase_fixture, _phase_point
from .test_b2a_spline import inputs, named_point, spline_fixture


def _spline_overrides(names: tuple[str, ...], center: np.ndarray) -> dict[str, dict[str, float]]:
    """Initialize the synthetic spline runs near the qualified physical point.

    Parameters
    ----------
    names, center : tuple of str, ndarray of shape (n_free,)
        Canonical names and matching values in physical units.

    Returns
    -------
    dict
        Narrow Gaussian initialization settings keyed by parameter name.
    """
    return {name: {"mu": value, "sigma": max(min(abs(value)*.01, .00001), 1e-8)}
            for name, value in zip(names, center, strict=True)}


class PredictionTests(unittest.TestCase):
    """Validate all forward and inverse arrays on known configured science."""

    def test_observed_shared_spline_and_batch(self) -> None:
        """Fit each shared operation once and preserve the joint model under subset selection."""
        with TemporaryDirectory() as output, spline_fixture() as (config, _):
            configured = Posterior.from_config(config, backend="configured")
            point = named_point()
            center = _pack(configured, point)
            saved = explore(posterior=configured, output_folder=output, run_name="spline", n_steps=2,
                            seed=7, initialization_overrides=_spline_overrides(configured.layout.names, center))
            run = open_run(saved.run)
            first = run.spec.datasets[0].name
            complete = run.predict(center)
            calls = []
            original = OrderedSpline.fit

            def counted(operation, *args, **kwargs):
                calls.append(operation.definition.name)
                return original(operation, *args, **kwargs)

            with patch.object(OrderedSpline, "fit", new=counted):
                subset = run.predict(center, datasets=[first], include_splines=True)
            self.assertEqual(len(calls), len(configured.spec.splines))
            self.assertEqual(calls, [stage.definition.name for stage in subset.splines])
            visit = subset.visit(first)
            model = visit.model
            np.testing.assert_array_equal(model.mean, complete.visit(first).model.mean)
            np.testing.assert_array_equal(model.mean, configured.mean(center)[0])
            corrected = visit.observation - (model.offset + model.drift) - model.cumulative_spline
            np.testing.assert_array_equal(visit.instrument_corrected_observation, corrected)
            np.testing.assert_array_equal(visit.astrophysical_observation, corrected/model.dilution - 1)
            np.testing.assert_array_equal(visit.astrophysical_observed_error, visit.observed_error/abs(model.dilution))
            np.testing.assert_array_equal(visit.astrophysical_effective_error, model.effective_error/abs(model.dilution))
            stage = subset.splines[0]
            self.assertTrue(np.isfinite(stage.fitted.predict(*(axis[:3] for axis in stage.fitted.coordinates))).all())
            with self.assertRaisesRegex(ValueError, "domain"):
                stage.fitted.predict(*(np.array([1000.]) for axis in stage.fitted.coordinates))

            # Each single-vector error must identify both valid access routes.
            observed_hint = r"omit components.*visit\(dataset\)\.model\.mean.*JointSamples.*draw_samples"
            with self.assertRaisesRegex(ValueError, observed_hint):
                run.predict(center, components=["mean"])
            with self.assertRaisesRegex(ValueError, r"omit components.*grid\.total.*JointSamples.*draw_samples"):
                run.predict_astrophysical(center, dataset=first, time=visit.time, components=["astrophysical"])

            joint = run.get_posterior().draw_samples(5, seed=3)
            batch = run.predict(joint, datasets=[first], components=["mean", "astrophysical_observation"])
            mean = batch.values[PredictionKey(first, ("mean",))]
            astro = batch.values[PredictionKey(first, ("astrophysical_observation",))]
            for i, vector in enumerate(joint.values):
                individual = run.predict(vector, datasets=[first]).visit(first)
                np.testing.assert_array_equal(mean[i], individual.model.mean)
                np.testing.assert_array_equal(astro[i], individual.astrophysical_observation)
            summary = batch.summary("mean", credible_levels=[.68])
            np.testing.assert_array_equal(summary.mean, mean.mean(axis=0))
            np.testing.assert_array_equal(summary.median, np.median(mean, axis=0))
            lo, hi = summary.credible_bands[.68]
            self.assertTrue(np.all(lo <= hi))
            selected = batch.representative_sample("mean", target=mean[2], weights=np.ones(mean.shape[1]))
            np.testing.assert_array_equal(selected.values[0], joint.values[2])
            self.assertEqual(selected.step[0], joint.step[2])
            self.assertEqual(selected.walker[0], joint.walker[2])
            with self.assertRaises(MemoryError):
                run.predict(joint, datasets=[first], max_bytes=1)

            external = ExternalInput(np.linspace(1., 1.2, 5), "solar_radius", {"source": "aligned control"},
                                     joint.step, joint.walker)
            derived = run.derive_orbit(joint, dataset=first, external={"stellar_radius": external},
                                      functions={"transit_depth": (lambda named, ext: named["radius_ratio"]**2,
                                                                  "dimensionless")})
            np.testing.assert_array_equal(derived.step, joint.step)
            np.testing.assert_array_equal(derived.transit_depth, derived.radius_ratio**2)
            np.testing.assert_allclose(derived.planet_radius / derived.radius_ratio,
                                       external.values * (derived.planet_radius[0]/derived.radius_ratio[0]).item())
            transit = run.posterior_model._visits[0].transit
            for i, vector in enumerate(joint.values):
                transit(transit.projection.project(vector))
                self.assertEqual(derived.scaled_semimajor_axis[i].item(), transit._params.a)
                self.assertEqual(derived.omega[i].item(), transit._params.w)
                b = abs(np.cos(np.deg2rad(transit._params.inc))) * transit._params.a * (1-transit._params.ecc**2)
                b /= 1 + transit._params.ecc*np.sin(np.deg2rad(transit._params.w))
                self.assertAlmostEqual(float(derived.impact_parameter[i]), b, places=14)
            wrong = ExternalInput(external.values, external.unit, external.provenance, joint.step, joint.walker+1)
            with self.assertRaisesRegex(ValueError, "step/walker"):
                run.derive_orbit(joint, dataset=first, external={"stellar_radius": wrong})

    def test_native_rows_and_shared_training_order(self) -> None:
        """Expose the mixed-order plot trap and replay unequal, tied, nonchronological visits."""
        # Keep R0 local, then train R1 and XY jointly in reverse visit order.
        extra = """
decorrelation_likelihood_LC['model_definitions']['R1']['match datasets'].update(
    uni(0)['match datasets'])
"""
        with TemporaryDirectory() as output, spline_fixture(extra) as (config, sections):
            for name in sections["l_dataset"]:
                path = Path(sections["data_folder"]) / name
                header, *rows = path.read_text().splitlines()
                # Move the first row to the end of every companion and light curve.
                path.write_text("\n".join([header, *rows[1:], rows[0]]) + "\n")
            engine = Posterior.from_config(config, backend="configured")
            theta = _pack(engine, named_point())
            saved = explore(posterior=engine, output_folder=output, run_name="aligned", n_steps=1,
                            seed=7, initialization_overrides=_spline_overrides(engine.layout.names, theta))
            run = open_run(saved.run)
            flux, axes = inputs(run.spec)
            first, second = flux
            complete = run.predict(theta)
            subset = run.predict(theta, datasets=[first], include_splines=True)
            self.assertEqual(len(subset.visits), 1)
            visit = subset.visit(first)
            self.assertLess(visit.time[-1], visit.time[0])
            np.testing.assert_array_equal(visit.observation, flux[first])
            self.assertEqual([len(flux[first]), len(flux[second])], [61, 73])
            baseline = {key: complete.visit(key).model.initial_mean for key in flux}
            expected, stages = replay(baseline, flux, axes, sections["decorrelation_likelihood_LC"])

            local, shared, xy, _ = subset.splines
            x = axes[local.definition.matches[0].indicators[0]]
            sorted_x, = local.fitted.coordinates
            correction, = local.corrections
            # As in T0, grouping native corrections by fit-order temperatures
            # invents dispersion. Grouping by the original indicator removes it.
            fit_values = local.fitted.predict(sorted_x)
            np.testing.assert_array_equal(fit_values, correction[np.argsort(x)])
            tied = np.diff(sorted_x) == 0
            self.assertGreater(np.max(np.abs(np.diff(correction)[tied])), 1e-6)
            for value in np.unique(x):
                self.assertEqual(np.ptp(correction[x == value]), 0.)
            for stage in (shared, xy):
                self.assertEqual([m.dataset for m in stage.definition.matches], [second, first])
            other = axes[shared.definition.matches[0].indicators[0]]
            self.assertGreater(np.intersect1d(x, other).size, 0)

            for stage in subset.splines:
                raw, centered, _, updates = stages[stage.definition.name]
                np.testing.assert_array_equal(stage.residuals, raw)
                np.testing.assert_array_equal(stage.centered_residuals, centered)
                members = stage.definition.matches
                for index, training in enumerate(stage.fitted.coordinates):
                    native = np.concatenate([axes[m.indicators[index]] for m in members])
                    if len(stage.definition.degrees) == 1:
                        native = np.sort(native)
                    np.testing.assert_array_equal(training, native)
                for match, actual in zip(members, stage.corrections, strict=True):
                    native_axes = tuple(axes[key] for key in match.indicators)
                    np.testing.assert_array_equal(stage.fitted.predict(*native_axes), actual)
                    np.testing.assert_array_equal(actual, updates[match.dataset])
                    model = complete.visit(match.dataset).model
                    captured = next(c.flux for c in model.spline_corrections if c.operation == stage.definition.name)
                    np.testing.assert_array_equal(actual, captured)

            np.testing.assert_array_equal(visit.model.mean, expected[first])
            score = 0.
            for record, mean in zip(run.spec.datasets, engine.mean(theta), strict=True):
                key = record.name
                np.testing.assert_array_equal(mean, expected[key])
                np.testing.assert_array_equal(complete.visit(key).model.mean, expected[key])
                sigma = complete.visit(key).model.effective_error
                residual = flux[key] - expected[key]
                score -= .5 * np.sum((residual / sigma)**2 + np.log(2 * np.pi * sigma**2))
            self.assertAlmostEqual(engine.log_likelihood(theta), score, places=10)

    def test_arbitrary_grid_product_exposure(self) -> None:
        """Reproduce native observed-grid exposure integration on a new grid."""
        extra = (f"SuperSamps_LC['{_FIRST}'] = dict(supersamp=5, exptime=.01)\n"
                 f"phase_exposure_LC = {{'{_FIRST}': 'product'}}\n")
        with _phase_fixture(extra) as path:
            configured = Posterior.from_config(path, backend="configured")
        theta = _pack(configured, _phase_point())
        dataset = configured.spec.datasets[0]
        self.assertEqual(dataset.instrument_model, _FIRST)
        times = next(column.values for column in dataset.columns if column.name == dataset.time_column)
        reference, = configured.predict(theta, datasets=[dataset.name])
        grid = AstrophysicalGrid(configured.spec, dataset.name, times[::-1]).predict(theta)
        np.testing.assert_array_equal(grid.time, times[::-1])
        np.testing.assert_allclose(grid.total, reference.astrophysical[::-1], atol=1e-14)
        for actual, expected in zip(grid.phases, reference.phases, strict=True):
            np.testing.assert_allclose(actual.intrinsic, expected.intrinsic[::-1], atol=1e-14)
            np.testing.assert_allclose(actual.visible, expected.visible[::-1], atol=1e-14)
        with patch.object(BatmanVisibility, "__init__", side_effect=AssertionError("unnecessary geometry")):
            intrinsic = AstrophysicalGrid(configured.spec, dataset.name, times[::-1], intrinsic_only=True).predict(theta)
        for (definition, actual), expected in zip(intrinsic.intrinsic_only, reference.phases, strict=True):
            self.assertEqual(definition, expected.definition)
            np.testing.assert_allclose(actual, expected.intrinsic[::-1], atol=1e-14)

    def test_batch_intrinsic_grid_skips_splines_and_geometry(self) -> None:
        """Evaluate batch intrinsic phase curves using only their configured functions."""
        with TemporaryDirectory() as tmp, spline_fixture() as (path, _):
            model = Posterior.from_config(path, backend="configured")
            theta = _pack(model, named_point())
            overrides = {name: {"mu": value, "sigma": 1e-6}
                         for name, value in zip(model.layout.names, theta, strict=True)}
            saved = explore(posterior=model, output_folder=Path(tmp), run_name="spline", n_steps=2,
                            seed=90, initialization_overrides=overrides)
            run = open_run(saved.run)
            joint = run.get_posterior().draw_samples(4, seed=42)
            time = np.linspace(57741.0, 57742.0, 83)
            second = run.spec.datasets[1].name
            phase = next(p for p in model.spec.phases if p.dataset == second and not p.is_stellar)
            key = ("phase_intrinsic", phase.star, phase.planet, phase.model)
            with (patch.object(OrderedSpline, "fit", side_effect=AssertionError("unnecessary fit")),
                  patch.object(BatmanVisibility, "__init__", side_effect=AssertionError("unnecessary geometry"))):
                batch = run.predict_astrophysical(joint, time=time, dataset=second, components=[key])
            actual = batch.values[PredictionKey(second, key)]
            for row, vector in zip(actual, joint.values, strict=True):
                individual = run.predict_astrophysical(vector, time=time, dataset=second)
                expected = next(view.intrinsic for view in individual.phases if view.definition == phase)
                np.testing.assert_array_equal(row, expected)
