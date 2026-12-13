"""Qualify configured prior distributions, canonical bindings and RNG ownership."""

from dataclasses import replace
from math import inf, pi, sqrt
import unittest

import numpy as np
from scipy.special import ndtr, ndtri

from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.posterior.core.parameter_layout import ParameterLayout
from lisa.posterior.core.prior.configured_prior import ConfiguredPrior
from lisa.posterior.core.run_spec import ParameterSpec, PriorSpec

from .test_configured_emcee import fixture


N_DRAWS = 65_536
DRAW_SEED = 2602


def marginal(name: str, unit: str, /, category: str, **arguments) -> ParameterSpec:
    """Supply one canonical free test definition using resolved arguments."""
    return ParameterSpec(name, name, name, unit, prior=PriorSpec(category, tuple(arguments.items())))


def normal_reference(mu: float, sigma: float, lower: float, upper: float) -> tuple:
    """Return analytic conditional Gaussian mean, variance and three quantiles."""
    a, b = (lower - mu) / sigma, (upper - mu) / sigma
    mass = ndtr(b) - ndtr(a)
    pa, pb = np.exp(-0.5 * np.square([a, b])) / sqrt(2 * pi)
    correction = (pa - pb) / mass
    a_pa = a * pa if np.isfinite(a) else 0.0
    b_pb = b * pb if np.isfinite(b) else 0.0
    variance = sigma**2 * (1 + (a_pa - b_pb) / mass - correction**2)
    quantiles = mu + sigma * ndtri(ndtr(a) + mass * np.array([0.1, 0.5, 0.9]))
    return mu + sigma * correction, variance, quantiles


class ConfiguredPriorTests(unittest.TestCase):
    """Check prior measures independently of emcee and scientific acceptance."""

    def assert_distribution(self, draws: np.ndarray, lower: float, upper: float,
                            mean: float, variance: float, quantiles: np.ndarray) -> None:
        """Check support and sampling error against analytic reference statistics."""
        size = len(draws)
        self.assertTrue(np.isfinite(draws).all())
        self.assertTrue(np.all((draws >= lower) & (draws <= upper)))
        self.assertFalse(np.any((draws == lower) | (draws == upper)))
        self.assertAlmostEqual(float(draws.mean()), mean, delta=6 * sqrt(variance / size))
        # The variance standard error is at most about 2.3 times this base
        # scale for the tested families; allow three times the base scale.
        self.assertAlmostEqual(float(draws.var()), variance, delta=18 * variance / sqrt(size))
        for probability, quantile in zip((0.1, 0.5, 0.9), quantiles):
            measured = float(np.mean(draws <= quantile))
            self.assertAlmostEqual(measured, probability, delta=6 * sqrt(probability * (1 - probability) / size))

    def test_uniform_unbounded_and_asymmetric_normal_moments(self) -> None:
        """Use independent moments and CDFs to distinguish truncation from clipping."""
        bounds = (3.0, 7.0)
        normal_cases = (
            (marginal("unbounded", "d", "normal", mu=-4.0, sigma=1.5), (-4.0, 1.5, -inf, inf)),
            (marginal("asymmetric", "K", "normal", mu=10.0, sigma=2.0, lims=(9.0, 14.0)),
             (10.0, 2.0, 9.0, 14.0)),
            (marginal("sigma_limits", "d", "normal", mu=0.5, sigma=2.0, sigma_lims=(inf, 1.0)),
             (0.5, 2.0, -inf, 2.5)),
        )
        uniform = marginal("uniform", "m/s", "uniform", vmin=bounds[0], vmax=bounds[1])
        prior = ConfiguredPrior(ParameterLayout([uniform, *(record for record, _ in normal_cases)]))
        samples = prior.sample(np.random.default_rng(DRAW_SEED), N_DRAWS)
        self.assertEqual(samples.shape, (N_DRAWS, 4))
        self.assertEqual(samples.dtype, np.dtype("float64"))
        uniform_draws = samples[:, prior.layout.names.index("uniform")]
        self.assert_distribution(uniform_draws, *bounds, 5.0, 16 / 12, np.array([3.4, 5.0, 6.6]))
        for parameter, (mu, sigma, lower, upper) in normal_cases:
            with self.subTest(parameter=parameter.name):
                values = samples[:, prior.layout.names.index(parameter.name)]
                self.assert_distribution(values, lower, upper, *normal_reference(mu, sigma, lower, upper))

    def test_eulercam_inclination_and_density_convention(self) -> None:
        """Check the resolved inclination draws while retaining the legacy density constant."""
        with fixture("B") as (_, _, spec, explicit, names):
            prior = ConfiguredPosterior(spec).prior
            draws = prior.sample(np.random.default_rng(DRAW_SEED), N_DRAWS)
            slot = names.index("b_cosinc")
            self.assertEqual(prior.layout.free_parameters[slot].unit, "dimensionless")
            self.assert_distribution(draws[:, slot], 0.0, 1.0, *normal_reference(0.0, 0.1, 0.0, 1.0))
            point = explicit[0].copy()
            point[slot] = 0.0
            self.assertAlmostEqual(prior.terms(point)["b_cosinc"], -np.log(0.1 * sqrt(2 * pi)))
            point[slot] = -1e-14
            self.assertEqual(prior(point), -inf)

    def test_canonical_shape_units_aliases_and_fully_fixed_rng(self) -> None:
        """Check sorted columns, shared physical projections and zero extra draws."""
        period = marginal("period", "d", "uniform", vmin=22.0, vmax=23.0)
        density = marginal("density", "rho_sun", "uniform", vmin=1.0, vmax=2.0)
        alias = ParameterSpec("other_period", "period", "shared period", "d")
        fixed = ParameterSpec("fixed", "fixed", "fixed flux", "normalized_flux", fixed_value=0.08)
        layout = ParameterLayout([period, fixed, alias, density])
        baseline = ConfiguredPrior(ParameterLayout([period, density]))
        with_alias = ConfiguredPrior(layout)
        self.assertEqual(layout.names, ("density", "period"))
        self.assertEqual(tuple(p.unit for p in layout.free_parameters), ("rho_sun", "d"))
        for size in (1, np.int64(37)):
            rng, control = np.random.default_rng(DRAW_SEED), np.random.default_rng(DRAW_SEED)
            sample = with_alias.sample(rng, size)
            self.assertEqual(sample.shape, (size, 2))
            self.assertEqual(sample.dtype, np.dtype("float64"))
            np.testing.assert_array_equal(sample, baseline.sample(control, size))
            self.assertEqual(rng.bit_generator.state, control.bit_generator.state)
            self.assertTrue(np.all((1 <= sample[:, 0]) & (sample[:, 0] <= 2)))
            self.assertTrue(np.all((22 <= sample[:, 1]) & (sample[:, 1] <= 23)))
            projection = layout.bind(("other_period", "fixed", "period", "density"))
            values = projection.physical_values(projection.project(sample[0]))
            np.testing.assert_array_equal(values, [sample[0, 1], 0.08, sample[0, 1], sample[0, 0]])
        prior = ConfiguredPrior(ParameterLayout([fixed, replace(alias, canonical_name="fixed", unit=fixed.unit)]))
        rng = np.random.default_rng(DRAW_SEED)
        before = rng.bit_generator.state
        for size in (1, 13):
            empty = prior.sample(rng, size)
            self.assertEqual(empty.shape, (size, 0))
            self.assertEqual(empty.dtype, np.dtype("float64"))
            self.assertEqual(prior(empty[0]), 0.0)
        self.assertEqual(rng.bit_generator.state, before)

    def test_prior_draws_include_scientifically_invalid_vectors(self) -> None:
        """Draw within a configured density range that always violates the orbit guard."""
        with fixture("A") as (_, _, spec, _, _):
            definition = marginal("A_rho", "solar_density", "uniform", vmin=0.0001, vmax=0.0002)
            records = tuple(replace(p, prior=definition.prior) if p.name == definition.name else p
                            for p in spec.parameters)
            engine = ConfiguredPosterior(replace(spec, parameters=records))
            draws = engine.prior.sample(np.random.default_rng(DRAW_SEED), 16)
            self.assertTrue(all(np.isfinite(engine.log_prior(row)) for row in draws))
            self.assertTrue(all(engine(row) == -inf for row in draws))

    def test_invalid_sample_requests(self) -> None:
        """Reject invalid row counts and RNGs without advancing caller state."""
        prior = ConfiguredPrior(ParameterLayout([]))
        rng = np.random.default_rng(DRAW_SEED)
        before = rng.bit_generator.state
        for size in (0, -3, True, np.bool_(True), 2.0, "2", None):
            with self.subTest(size=size), self.assertRaisesRegex(ValueError, "n_samples"):
                prior.sample(rng, size)
        for invalid in (None, 42, np.random.RandomState(42)):
            with self.subTest(rng=invalid), self.assertRaisesRegex(TypeError, "Generator"):
                prior.sample(invalid, 1)
        self.assertEqual(rng.bit_generator.state, before)
