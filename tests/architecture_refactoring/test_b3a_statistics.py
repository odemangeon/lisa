"""Controlled marginal and joint inference, plus sample-only exchange tests."""

import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from lisa.analysis import Circular, PosteriorSelection, open_run
from lisa.analysis.samples import SampleParameter, Selection
from lisa.analysis.statistics import interval, marginal
from lisa.emcee_tools import explore
from lisa.posterior.core.configured_posterior import ConfiguredPosterior

from .test_configured_emcee import fixture


def _samples(values: np.ndarray, density: np.ndarray, *, run_id: str = "controlled",
             scientific_identity: str = "synthetic") -> PosteriorSelection:
    """Create one controlled ensemble with a one-walker analysis axis."""
    parameters = tuple(SampleParameter(f"p_{i}", "synthetic", "unit") for i in range(values.shape[1]))
    selection = Selection(run_id, scientific_identity, len(values), 0, len(values), 1)
    return PosteriorSelection(values[:, None, :], density[:, None], None, None, parameters, selection)


class StatisticsTests(unittest.TestCase):
    """Check summaries against known distributions and committed sample coordinates."""

    def test_gaussian_and_asymmetric_intervals(self) -> None:
        """Distinguish ETI and HDI estimands and keep absolute bounds."""
        rng = np.random.default_rng(42)
        gaussian = rng.normal(3, 2, 50_000)
        stats = marginal(gaussian, mass=.03)
        self.assertAlmostEqual(stats["mean"], 3., delta=.03)
        self.assertAlmostEqual(stats["std"], 2., delta=.03)
        self.assertAlmostEqual(stats["median"], 3., delta=.03)
        self.assertAlmostEqual(stats["marginal_hdi_mean"], 3., delta=.32)
        np.testing.assert_allclose(interval(gaussian, .68, method="eti").regions, [(1., 5.)], atol=.05)
        skew = rng.exponential(size=50_000)
        hdi = interval(skew, .68).regions[0]
        eti = interval(skew, .68, method="eti").regions[0]
        self.assertLess(hdi[0], .005)
        self.assertGreater(eti[0], .15)
        self.assertGreater(eti[1], hdi[1] + .5)

    def test_multimodal_periodic_small_and_tied(self) -> None:
        """Keep disjoint modes, wrapping intervals and deterministic small-sample ties."""
        rng = np.random.default_rng(91)
        draws = np.r_[rng.normal(-3, .2, 2_000), rng.normal(3, .2, 2_000)]
        regions = interval(draws, .75, method="multimodal", bins=43).regions
        self.assertEqual(len(regions), 2)
        self.assertLess(regions[0][1], 0)
        self.assertGreater(regions[1][0], 0)
        domain = Circular(360., origin=0.)
        angles = np.r_[rng.normal(0, 3, 4_000), rng.normal(180, 3, 3_000)] % 360
        arcs = interval(angles, .68, method="multimodal", circular=domain).regions
        self.assertEqual(len(arcs), 2)
        self.assertGreater(arcs[-1][0], arcs[-1][1])
        selection = np.array([357., 358., 359., 1., 3., 4.])
        for method in ("eti", "hdi"):
            lower, upper = interval(selection, .8, circular=domain, method=method).regions[0]
            self.assertGreater(lower, upper)
        self.assertLess(abs(domain.difference(marginal(selection, circular=domain, mass=.8)["mean"], 0)), 1)
        self.assertEqual(interval(np.array([1., 2., 3.]), .1).regions, ((1., 1.),))
        self.assertEqual(interval(np.ones(5), .7, method="multimodal").regions, ((1., 1.),))
        self.assertEqual(marginal(np.ones(5))["std"], 0.)

    def test_joint_gaussian_curved_and_tied_rankings(self) -> None:
        """Qualify sample mode estimates and show averaging can leave a curved region."""
        rng = np.random.default_rng(7)
        values = rng.multivariate_normal([2., 1.], [[1., .8], [.8, 1.]], size=8000)
        diff = values - [2., 1.]
        density = -.5 * np.einsum("ni,ij,nj->n", diff, np.linalg.inv([[1., .8], [.8, 1.]]), diff)
        posterior = _samples(values, density)
        np.testing.assert_allclose(posterior.get_estimate("joint_hdr_mean"), [2., 1.], atol=.04)
        np.testing.assert_array_equal(posterior.get_estimate("max_posterior"), values[np.argmax(density)])
        x = np.r_[np.linspace(-2, -1, 200), np.linspace(1, 2, 200)]
        curved = _samples(np.column_stack([x, x*x]), np.ones_like(x))
        np.testing.assert_array_equal(curved.get_estimate("max_posterior"), [-2., 4.])
        np.testing.assert_allclose(curved.get_estimate("joint_hdr_mean", hdi_mass=.5),
                                   curved.get_chain(flat=True)[:200].mean(axis=0))
        constructed = curved.get_estimate("marginal_mean")
        self.assertGreater(constructed[1] - constructed[0]**2, 2.)

    def test_analysis_without_native_model_and_aligned_interchange(self) -> None:
        """Read a persisted subset, align blobs, export formats, and re-evaluate explicitly."""
        with TemporaryDirectory() as output, fixture("A") as (_, _, spec, _, _):
            configured = ConfiguredPosterior(spec)
            saved = explore(posterior=configured, output_folder=output, run_name="run", n_steps=7, seed=3)
            command = (
                "import sys; sys.modules['batman']=None; sys.modules['radvel']=None; "
                "from lisa.analysis import open_run; run=open_run(sys.argv[1]); "
                "assert len(run.get_posterior(discard=1,thin=2).to_dataframe()) == 3*run.shape[1]; "
                "assert 'lisa.posterior.core.configured_posterior' not in sys.modules"
            )
            subprocess.run([sys.executable, "-c", command, str(saved.run)], check=True, cwd=output)
            run = open_run(saved.run)
            posterior = run.get_posterior(discard=1, thin=2, stop=6)
            np.testing.assert_array_equal(posterior.steps, [1, 3, 5])
            self.assertFalse(posterior.diagnostics().reliable)
            draws = posterior.draw_samples(8, seed=92)
            np.testing.assert_array_equal(draws.values, posterior.draw_samples(8, seed=92).values)
            rechecked = run.evaluate_samples(draws)
            np.testing.assert_array_equal(rechecked["log_likelihood"], draws.log_likelihood)
            np.testing.assert_array_equal(rechecked["log_prior"], draws.log_prior)
            np.testing.assert_array_equal(posterior.to_xarray()["log_posterior"], posterior.log_posterior)
            np.testing.assert_array_equal(posterior.to_arviz().sample_stats.lp, posterior.log_posterior.T)
            compared = run.compare_estimators(posterior)
            self.assertTrue(compared.scores.loc["max_posterior", "valid"])
            self.assertEqual(compared.scores.loc["max_posterior", "delta_from_sample_max"], 0)
            self.assertEqual(compared.differences.shape, (6, 6, run.shape[2]))
            self.assertEqual(run.acceptance_fraction.shape, (run.shape[1],))

    def test_invalid_constructed_vector_and_unavailable_likelihood(self) -> None:
        """Identify a constructed point outside a curved support with tied draws."""
        samples = _samples(np.array([[-1., 1.], [1., 1.]]), np.array([0., 0.]))
        with self.assertRaisesRegex(ValueError, "requires stored"):
            samples.get_estimate("max_likelihood")
        from lisa.analysis.run import ExplorationRun

        class CurvedControl:
            def with_blobs(self, vector, *, strict_native_errors):
                valid = abs(vector[1] - vector[0]**2) < .02
                return (0., 0., 0.) if valid else (-np.inf, None, None)

        run = object.__new__(ExplorationRun)
        run.parameters = samples.parameters
        run._record = {"run_id": samples.selection.run_id}
        run._manifest = {"scientific_identity": samples.selection.scientific_identity}
        run.posterior_model = CurvedControl()
        result = run.compare_estimators(samples, methods=["max_posterior", "marginal_mean"])
        self.assertTrue(result.scores.loc["max_posterior", "valid"])
        self.assertFalse(result.scores.loc["marginal_mean", "valid"])
        self.assertEqual(result.scores.loc["marginal_mean", "empirical_fraction_at_or_below"], 0)
