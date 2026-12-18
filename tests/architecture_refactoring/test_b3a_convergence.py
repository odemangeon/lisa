"""Parameter-wise convergence reports and cumulative statistical histories."""

from math import ceil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from emcee.autocorr import integrated_time
from emcee.backends import HDFBackend
import numpy as np

from lisa.analysis import Circular, PosteriorSelection
from lisa.analysis.samples import SampleParameter, Selection
from lisa.analysis.statistics import interval, marginal
from lisa.emcee_tools import Convergence, explore
from lisa.emcee_tools import exploration
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.sampling.convergence import autocorrelation

from .test_configured_emcee import assert_chains_equal, fixture


def _selection(chain: np.ndarray, *, start: int = 0, stop: int | None = None,
               thin: int = 1, committed: int | None = None,
               names: tuple[str, ...] | None = None) -> PosteriorSelection:
    """Create aligned synthetic selection metadata for a (step, walker, parameter) chain."""
    end = start + len(chain) * thin if stop is None else stop
    names = names or tuple(f"p_{i}" for i in range(chain.shape[-1]))
    parameters = tuple(SampleParameter(name, f"synthetic {name}", "unit") for name in names)
    selection = Selection("controlled-run", "controlled-science", end if committed is None else committed,
                          start, end, thin)
    return PosteriorSelection(chain, np.zeros(chain.shape[:2]), None, None, parameters, selection)


def _mixed_selection() -> PosteriorSelection:
    """Generate a seeded independent and stationary AR(1) control, then discard and thin."""
    rng = np.random.default_rng(42)
    values = rng.normal(size=(2048, 4, 2))
    values[0, :, 1] /= np.sqrt(1 - .99**2)
    for i in range(1, len(values)):
        values[i, :, 1] += .99 * values[i-1, :, 1]
    return _selection(values[13:2040:3], start=13, stop=2040, thin=3, committed=len(values),
                      names=("white", "slow"))


class ConvergenceDiagnosticsTests(unittest.TestCase):
    """Verify opt-in diagnostics independently from the established stopping policy."""

    def test_mixed_qualified_and_provisional_with_original_units(self) -> None:
        """Check emcee estimates, formulas, identities and unchanged aggregate behavior."""
        selected = _mixed_selection()
        aggregate = selected.diagnostics()
        self.assertFalse(aggregate.reliable)
        self.assertIsNone(aggregate.tau)
        self.assertIsNone(aggregate.effective_samples)
        report = selected.parameter_diagnostics()
        self.assertEqual(report.selection, selected.selection)
        self.assertEqual(report.tol, 50.)
        self.assertEqual([row.status for row in report.parameters], ["qualified", "provisional"])
        # A separate emcee calculation returns the estimates before the length test.
        expected = integrated_time(selected.chain, tol=0)
        n_steps, n_walkers, _ = selected.chain.shape
        h = selected.selection.thin
        for slot, row in enumerate(report.parameters):
            tau = expected[slot]
            self.assertEqual(row.parameter, selected.parameters[slot])
            self.assertEqual(row.name, selected.parameters[slot].name)
            self.assertEqual(row.slot, slot)
            self.assertEqual((row.retained_steps, row.n_walkers, row.thin), (n_steps, n_walkers, h))
            self.assertEqual(row.tau_retained, tau)
            self.assertEqual(row.tau_original, tau*h)
            self.assertEqual(row.n_over_tau, n_steps/tau)
            self.assertEqual(row.effective_samples, n_steps*n_walkers/tau)
            self.assertEqual(row.projected_additional_steps, h*max(0, ceil(50*tau)-n_steps))
            self.assertEqual(row.qualified, n_steps >= 50*tau)
        self.assertEqual(selected.diagnostics(), aggregate)
        qualified = selected.diagnostics(tol=1)
        self.assertTrue(qualified.reliable)
        individual = selected.parameter_diagnostics(tol=1)
        self.assertTrue(all(row.qualified for row in individual.parameters))
        np.testing.assert_array_equal(qualified.tau, [row.tau_original for row in individual.parameters])
        np.testing.assert_array_equal(qualified.effective_samples,
                                      [row.effective_samples for row in individual.parameters])

    def test_constant_nonfinite_and_nonpositive_tau_are_local(self) -> None:
        """Identify affected walkers and retain unrelated finite parameter estimates."""
        chain = np.random.default_rng(9).normal(size=(256, 4, 4))
        chain[:, 1, 1] = 4.
        chain[:, 3, 1] = -1.
        chain[:, 1, 2] = 2.
        chain[8, 0, 2] = np.inf
        chain[11, 2, 2] = np.nan
        chain[..., 3] = (-1.)**np.arange(len(chain))[:, None]
        selected = _selection(chain)
        report = selected.parameter_diagnostics()
        valid, constant, nonfinite, invalid = report.parameters
        self.assertTrue(valid.qualified)
        self.assertEqual(valid.tau_retained, integrated_time(chain[..., 0], tol=0)[0])
        self.assertEqual(constant.status, "constant_series")
        self.assertEqual(constant.constant_walkers, (1, 3))
        self.assertEqual(nonfinite.status, "nonfinite_samples")
        self.assertEqual(nonfinite.nonfinite_walkers, (0, 2))
        self.assertEqual(nonfinite.constant_walkers, (1,))
        self.assertLessEqual(integrated_time(chain[..., 3], tol=0)[0], 0.)
        self.assertEqual(invalid.status, "invalid_tau")
        for row in (constant, nonfinite, invalid):
            self.assertIsNone(row.tau_retained)
            self.assertIsNone(row.tau_original)
            self.assertIsNone(row.n_over_tau)
            self.assertIsNone(row.effective_samples)
            self.assertIsNone(row.projected_additional_steps)
            self.assertFalse(row.qualified)
            self.assertEqual(row.n_walkers, 4)
            self.assertTrue(row.reason)
        self.assertFalse(selected.diagnostics().reliable)

    def test_very_short_chains_and_invalid_estimator_returns(self) -> None:
        """Preserve the minimum length and reject nonfinite/nonpositive estimator returns."""
        chain = np.random.default_rng(4).normal(size=(16, 3, 1))
        with patch("emcee.autocorr.integrated_time") as calculate:
            for count in (1, 2, 3):
                selected = _selection(chain[:count])
                row, = selected.parameter_diagnostics().parameters
                self.assertEqual(row.status, "insufficient_steps")
                self.assertIsNone(row.tau_retained)
                self.assertFalse(selected.diagnostics().reliable)
            calculate.assert_not_called()
        selected = _selection(chain)
        for estimate in (np.nan, np.inf, -np.inf, 0., -1.):
            with self.subTest(estimate=estimate), patch("emcee.autocorr.integrated_time",
                                                      return_value=np.array([estimate])):
                row, = selected.parameter_diagnostics().parameters
                self.assertEqual(row.status, "invalid_tau")
                self.assertIsNone(row.tau_retained)
        with patch("emcee.autocorr.integrated_time", side_effect=RuntimeError("unexpected")):
            with self.assertRaisesRegex(RuntimeError, "unexpected"):
                selected.parameter_diagnostics()

    def test_prefix_history_matches_independent_selections_and_intervals(self) -> None:
        """Check original endpoints, retained counts and unchanged marginal conventions."""
        raw = np.random.default_rng(5).normal(size=(80, 3, 4))
        raw[..., 1] = (360. + 2. * raw[..., 1]) % 360.
        raw[:, 1, 2] = 1.5
        raw[32, 2, 3] = np.nan
        start, stop, thin = 5, 76, 3
        selected = _selection(raw[start:stop:thin], start=start, stop=stop, thin=thin, committed=len(raw))
        stops = (6, 14, 32, 55, 76)
        domain = {selected.parameters[1].name: Circular(360.)}
        levels = (.5, .9)
        for method in ("eti", "hdi", "multimodal"):
            history = selected.diagnostic_history(stops=stops, tol=5, credible_levels=levels,
                                                  interval=method, circular=domain, bins=8)
            self.assertEqual(history.selection, selected.selection)
            self.assertEqual(history.tol, 5.)
            self.assertEqual(history.credible_levels, levels)
            self.assertEqual(history.circular, tuple(domain.items()))
            self.assertEqual(history.interval_method, method)
            for prefix, end in zip(history.prefixes, stops, strict=True):
                separate = _selection(raw[start:end:thin], start=start, stop=end, thin=thin,
                                      committed=len(raw))
                self.assertEqual(prefix.report, separate.parameter_diagnostics(tol=5))
                self.assertEqual(prefix.last_step, separate.steps[-1])
                self.assertEqual(prefix.retained_steps, len(separate.chain))
                self.assertEqual(prefix.retained_samples, len(separate.chain)*3)
                for diagnostic, median, bounds in zip(prefix.report.parameters, prefix.medians,
                                                       prefix.credible_intervals, strict=True):
                    column = separate.chain[..., diagnostic.slot]
                    if diagnostic.tau_retained is not None:
                        tau = integrated_time(column, tol=0)[0]
                        self.assertEqual(diagnostic.tau_retained, tau)
                        self.assertEqual(diagnostic.n_over_tau, len(column)/tau)
                    flat = column.reshape(-1)
                    if not np.isfinite(flat).all():
                        self.assertIsNone(median)
                        self.assertIsNone(bounds)
                    else:
                        circular = domain.get(diagnostic.name)
                        self.assertEqual(median, marginal(flat, circular=circular)["median"])
                        self.assertEqual(bounds, tuple(interval(flat, level, method=method, circular=circular,
                                                                bins=8) for level in levels))
        frequency = selected.diagnostic_history(every=7)
        self.assertEqual([p.retained_steps for p in frequency.prefixes], [7, 14, 21, 24])
        self.assertEqual([p.report.selection.stop for p in frequency.prefixes], [26, 47, 68, 76])
        self.assertEqual(frequency.prefixes[-1].report.selection, selected.selection)
        self.assertEqual(len(selected.diagnostic_history(every=100).prefixes), 1)

    def test_invalid_prefix_requests_and_thresholds(self) -> None:
        """Reject ambiguous prefix definitions and invalid interval/threshold requests."""
        selected = _selection(np.random.default_rng(8).normal(size=(5, 2, 1)), start=2, thin=3)
        for options in ({}, {"stops": (3,), "every": 1}, {"every": 0}, {"every": 1.5},
                        {"every": True}, {"stops": ()}, {"stops": (2,)}, {"stops": (18,)},
                        {"stops": (6, 3)}, {"stops": (3, 4)}, {"stops": (3, 3)}, {"stops": (3.5,)},
                        {"every": 1, "interval": "invalid"}, {"every": 1, "credible_levels": (0.,)},
                        {"every": 1, "interval": "multimodal", "bins": 1}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                selected.diagnostic_history(**options)
        for tol in (0., -1., np.nan, np.inf):
            with self.subTest(tol=tol):
                with self.assertRaises(ValueError):
                    selected.parameter_diagnostics(tol=tol)
                with self.assertRaises(ValueError):
                    selected.diagnostic_history(every=2, tol=tol)

    def test_persisted_analysis_and_automatic_stopping_are_separate(self) -> None:
        """Compare real sampler trajectories, then reopen statistics without source inputs."""
        with TemporaryDirectory() as output:
            with fixture("A") as (root, config, spec, _, _):
                configured = ConfiguredPosterior(spec)
                options = dict(posterior=configured, output_folder=output, n_steps=8, seed=3)
                baseline = explore(run_name="baseline", **options)
                checks = []

                def monitor(chain: np.ndarray, *, tol: float):
                    """Observe the actual unchanged aggregate decision at each step."""
                    estimate = autocorrelation(chain, tol=tol)
                    checks.append((len(chain), estimate.reliable))
                    return estimate

                with (patch.object(exploration, "autocorrelation", side_effect=monitor),
                      patch("lisa.analysis.convergence.parameter_report",
                            side_effect=AssertionError("Automatic stopping used an analysis report.")),
                      patch("lisa.analysis.convergence.prefix_history",
                            side_effect=AssertionError("Automatic stopping used a prefix report."))):
                    monitored = explore(run_name="monitored", convergence=Convergence(check_every=1, min_tau=1e6),
                                        **options)
            self.assertFalse(config.exists())
            self.assertFalse(root.exists())
            self.assertEqual(checks, [(i, False) for i in range(1, 9)])
            self.assertEqual(monitored.stopping_reason, "requested_steps")
            assert_chains_equal(HDFBackend(str(baseline.run / "chain.h5"), read_only=True),
                                HDFBackend(str(monitored.run / "chain.h5"), read_only=True))
            before = {p.relative_to(monitored.run): p.read_bytes()
                      for p in monitored.run.rglob("*") if p.is_file()}
            command = (
                "import sys; sys.modules['batman']=None; sys.modules['radvel']=None; "
                "sys.modules['matplotlib']=None; from lisa.analysis import open_run; "
                "run=open_run(sys.argv[1]); selection=run.get_posterior(discard=1,thin=2); "
                "report=selection.parameter_diagnostics(); history=selection.diagnostic_history(every=2); "
                "assert report.selection.run_id==run.run_id; "
                "assert tuple(p.name for p in report.parameters)==run.parameter_names; "
                "assert history.prefixes[-1].last_step==7; "
                "assert history.prefixes[-1].report==report; "
                "assert 'lisa.posterior.core.configured_posterior' not in sys.modules"
            )
            subprocess.run([sys.executable, "-c", command, str(monitored.run)], check=True, cwd=output)
            self.assertEqual(before, {p.relative_to(monitored.run): p.read_bytes()
                                      for p in monitored.run.rglob("*") if p.is_file()})
