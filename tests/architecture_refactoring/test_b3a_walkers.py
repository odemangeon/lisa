"""Explicit walker selections, original coordinates and analysis replay."""

from dataclasses import replace
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import h5py
import numpy as np

from lisa.analysis import ExternalInput, PredictionKey, open_run
from lisa.analysis.plotting import plot_traces
from lisa.emcee_tools import explore, resume
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.sampling.convergence import autocorrelation

from .test_b3a_convergence import _selection
from .test_configured_emcee import fixture


class WalkerSelectionTests(unittest.TestCase):
    """Qualify the analysis subset while preserving stored walker identities."""

    def test_ordered_subset_arrays_estimates_and_exchange(self) -> None:
        """Check HDF reading, flattened identities, statistics and both exchange axes."""
        with TemporaryDirectory() as output, fixture("A") as (_, _, spec, _, _):
            saved = explore(posterior=ConfiguredPosterior(spec), output_folder=output,
                            run_name="walkers", n_steps=12, seed=3)
            run = open_run(saved.run)
            before = (run.path / "chain.h5").read_bytes()
            options = dict(discard=1, thin=2, stop=11)
            full = run.get_posterior(**options)
            with h5py.File(run.path / "chain.h5", "r") as handle:
                group = handle["mcmc"]
                raw = group["chain"][1:11:2]
                scores = group["log_prob"][1:11:2]
                blobs = group["blobs"][1:11:2]
            np.testing.assert_array_equal(full.chain, raw)
            np.testing.assert_array_equal(full.log_posterior, scores)
            np.testing.assert_array_equal(full.log_likelihood, blobs["log_likelihood"])
            np.testing.assert_array_equal(full.log_prior, blobs["log_prior"])
            np.testing.assert_array_equal(full.walkers, np.arange(run.shape[1]))
            self.assertIsNone(full.selection.walkers)
            self.assertNotIn("walkers", full.selection.to_record())
            np.testing.assert_array_equal(run.get_posterior(walkers=None, **options).chain, raw)

            ids = np.array([11, 2, 7], dtype=np.int64)
            chosen = run.get_posterior(walkers=ids, walker_rationale="Explicit sensitivity control", **options)
            self.assertEqual(chosen.selection.walkers, (11, 2, 7))
            self.assertEqual(chosen.selection.walker_rationale, "Explicit sensitivity control")
            ids[0] = 0  # The selection owns an immutable copy of the original request.
            ids = [11, 2, 7]
            np.testing.assert_array_equal(chosen.walkers, ids)
            np.testing.assert_array_equal(chosen.steps, np.arange(1, 11, 2))
            chain = raw[:, ids, :]
            log_post = scores[:, ids]
            log_like = blobs["log_likelihood"][:, ids]
            log_prior = blobs["log_prior"][:, ids]
            for actual, expected in ((chosen.chain, chain), (chosen.log_posterior, log_post),
                                     (chosen.log_likelihood, log_like), (chosen.log_prior, log_prior)):
                self.assertFalse(actual.flags.writeable)
                np.testing.assert_array_equal(actual, expected)
            reverse = list(reversed(range(run.shape[1])))
            np.testing.assert_array_equal(run.get_posterior(walkers=reverse, **options).chain, raw[:, reverse])
            ordered = run.get_posterior(walkers=range(3), **options)
            np.testing.assert_array_equal(ordered.chain, raw[:, :3])

            flat = chain.reshape(-1, chain.shape[-1])
            steps = np.repeat(chosen.steps, len(ids))
            walkers = np.tile(ids, len(chosen.steps))
            frame = chosen.to_dataframe()
            np.testing.assert_array_equal(frame.index.get_level_values("step"), steps)
            np.testing.assert_array_equal(frame.index.get_level_values("walker"), walkers)
            np.testing.assert_array_equal(frame[list(run.parameter_names)], flat)
            np.testing.assert_array_equal(frame["log_posterior"], log_post.ravel())
            np.testing.assert_array_equal(frame["log_likelihood"], log_like.ravel())
            np.testing.assert_array_equal(frame["log_prior"], log_prior.ravel())
            xr = chosen.to_xarray()
            np.testing.assert_array_equal(xr.step, chosen.steps)
            np.testing.assert_array_equal(xr.walker, ids)
            np.testing.assert_array_equal(xr["value"], chain)
            np.testing.assert_array_equal(xr.log_likelihood, log_like)
            np.testing.assert_array_equal(xr.log_prior, log_prior)
            np.testing.assert_array_equal(xr.log_posterior, log_post)
            az = chosen.to_arviz()
            np.testing.assert_array_equal(az.posterior.chain, ids)
            np.testing.assert_array_equal(az.posterior.draw, chosen.steps)
            for slot, name in enumerate(run.parameter_names):
                np.testing.assert_array_equal(az.posterior[name], chain[..., slot].T)
            np.testing.assert_array_equal(az.sample_stats.lp, log_post.T)
            np.testing.assert_array_equal(az.sample_stats.log_likelihood, log_like.T)
            np.testing.assert_array_equal(az.sample_stats.log_prior, log_prior.T)

            summary = chosen.summary(credible_levels=(.8,), interval="eti")
            np.testing.assert_allclose(summary["median"], np.median(flat, axis=0))
            np.testing.assert_allclose(summary["mean"], np.mean(flat, axis=0))
            bounds = np.quantile(flat, [.1, .9], axis=0).T
            np.testing.assert_allclose([regions[0] for regions in summary["interval_0.8"]], bounds)
            np.testing.assert_array_equal(chosen.get_estimate("max_posterior"), flat[np.argmax(log_post)])
            np.testing.assert_array_equal(chosen.get_estimate("max_likelihood"), flat[np.argmax(log_like)])
            np.testing.assert_allclose(chosen.get_estimate("marginal_mean"), np.mean(flat, axis=0))
            np.testing.assert_array_equal(chosen.get_estimate(), np.median(flat, axis=0))
            rank = np.argsort(-log_post.ravel(), kind="stable")[:6]
            np.testing.assert_allclose(chosen.get_estimate("joint_hdr_mean", hdi_mass=.4), flat[rank].mean(axis=0))
            ordered_values = np.sort(flat, axis=0)
            starts = np.argmin(ordered_values[5:] - ordered_values[:-5], axis=0)
            narrow_means = [ordered_values[start:start+6, slot].mean() for slot, start in enumerate(starts)]
            np.testing.assert_allclose(chosen.get_estimate("marginal_hdi_mean", hdi_mass=.4), narrow_means)

            rng = np.random.default_rng(np.random.SeedSequence(42))
            indices = rng.choice(len(flat), 8, replace=False)
            draws = chosen.draw_samples(8, seed=42)
            np.testing.assert_array_equal(draws.values, flat[indices])
            np.testing.assert_array_equal(draws.step, steps[indices])
            np.testing.assert_array_equal(draws.walker, walkers[indices])
            np.testing.assert_array_equal(draws.log_posterior, log_post.ravel()[indices])
            np.testing.assert_array_equal(draws.log_likelihood, log_like.ravel()[indices])
            np.testing.assert_array_equal(draws.log_prior, log_prior.ravel()[indices])
            np.testing.assert_array_equal(draws.walker, chosen.draw_samples(8, seed=42).walker)

            # The existing trace helper plots selected columns in order.
            import matplotlib.pyplot as plt
            fig, axes = plot_traces(chosen, [run.parameter_names[0]])
            try:
                self.assertEqual(len(axes[0].lines), len(ids))
                for position, line in enumerate(axes[0].lines):
                    np.testing.assert_array_equal(line.get_xdata(), chosen.steps)
                    np.testing.assert_array_equal(line.get_ydata(), chain[:, position, 0])
            finally:
                plt.close(fig)
            self.assertEqual((run.path / "chain.h5").read_bytes(), before)

    def test_invalid_requests_and_single_walker_without_blobs(self) -> None:
        """Reject invalid IDs, including Boolean and unordered inputs, before selection."""
        with TemporaryDirectory() as output, fixture("A") as (_, _, spec, _, _):
            saved = explore(posterior=ConfiguredPosterior(spec), output_folder=output,
                            run_name="scalar", n_steps=4, seed=3, store_blobs=False)
            run = open_run(saved.run)
            before = (run.path / "chain.h5").read_bytes()
            full = run.get_posterior()
            for ids in ([], (), np.array([], dtype=int), [2, 2], [-1], [run.shape[1]], [1.0],
                        [True], [np.bool_(True)], "1", b"1", 1, {1, 2}, {"one": 1},
                        iter((1, 2)), np.array(1), np.array([[1, 2]])):
                with self.subTest(ids=ids), self.assertRaises(ValueError):
                    run.get_posterior(walkers=ids)
            with self.assertRaisesRegex(ValueError, "walker_rationale"):
                run.get_posterior(walkers=[1], walker_rationale=7)
            chosen = run.get_posterior(walkers=[np.int64(5)])
            self.assertEqual(chosen.chain.shape[1], 1)
            np.testing.assert_array_equal(chosen.chain, full.chain[:, [5]])
            draws = chosen.draw_samples(4, seed=3)
            np.testing.assert_array_equal(draws.walker, [5]*4)
            self.assertIsNone(chosen.log_likelihood)
            self.assertIsNone(chosen.log_prior)
            self.assertIsNone(draws.log_likelihood)
            self.assertIsNone(draws.log_prior)
            with self.assertRaisesRegex(ValueError, "requires stored likelihood"):
                chosen.get_estimate("max_likelihood")
            self.assertEqual((run.path / "chain.h5").read_bytes(), before)

    def test_selected_convergence_uses_original_walker_ids(self) -> None:
        """Compute both diagnostics on the actual subset and map problem columns to IDs."""
        chain = np.random.default_rng(42).normal(size=(256, 8, 2))
        ids = (7, 2, 5)
        finite = _selection(chain[:, ids, :], start=3, thin=2)
        finite = replace(finite, selection=replace(finite.selection, walkers=ids, walker_rationale="control"))
        expected = autocorrelation(chain[:, ids, :], thin=2, tol=1)
        actual = finite.diagnostics(tol=1)
        self.assertTrue(expected.reliable)
        self.assertTrue(actual.reliable)
        np.testing.assert_array_equal(actual.tau, expected.tau)
        np.testing.assert_array_equal(actual.effective_samples, expected.effective_samples)
        report = finite.parameter_diagnostics(tol=1)
        self.assertEqual(report.selection.walkers, ids)
        np.testing.assert_array_equal([row.tau_original for row in report.parameters], expected.tau)
        np.testing.assert_array_equal([row.effective_samples for row in report.parameters], expected.effective_samples)
        self.assertTrue(all(row.n_walkers == 3 for row in report.parameters))

        chain[:, 2, 1] = 1.5
        chain[6, 7, 1] = np.inf
        chain[8, 5, 1] = np.nan
        mixed = replace(finite, chain=chain[:, ids, :])
        report = mixed.parameter_diagnostics(tol=1)
        self.assertTrue(report.parameters[0].qualified)
        self.assertFalse(mixed.diagnostics().reliable)
        bad = report.parameters[1]
        self.assertEqual(bad.status, "nonfinite_samples")
        self.assertEqual(bad.constant_walkers, (2,))
        self.assertEqual(bad.nonfinite_walkers, (7, 5))
        history = mixed.diagnostic_history(stops=(11, mixed.selection.stop), tol=1)
        first = history.prefixes[0]
        self.assertEqual(first.retained_steps, 4)
        self.assertEqual(first.retained_samples, 12)
        self.assertEqual(first.report.selection.walkers, ids)
        self.assertEqual(first.report.parameters[1].status, "constant_series")
        self.assertEqual(first.report.parameters[1].constant_walkers, (2,))
        self.assertEqual(history.prefixes[-1].report, report)
        self.assertIsNone(history.prefixes[-1].medians[1])
        self.assertIsNone(history.prefixes[-1].credible_intervals[1])

    def test_scientific_products_export_replay_and_legacy_selection(self) -> None:
        """Retain selected draw identities through scientific products and extension."""
        with TemporaryDirectory() as output, fixture("A") as (_, _, spec, _, _):
            saved = explore(posterior=ConfiguredPosterior(spec), output_folder=output,
                            run_name="replay", n_steps=7, seed=3)
            run = open_run(saved.run)
            before = (run.path / "chain.h5").read_bytes()
            full = run.get_posterior(discard=1, thin=2)
            selected = run.get_posterior(discard=1, thin=2, walkers=[11, 2, 7],
                                         walker_rationale="Compare a specified subset.")
            draws = selected.draw_samples(selected.log_posterior.size, seed=42)
            rows = (draws.step - full.selection.start) // full.selection.thin
            np.testing.assert_array_equal(draws.values, full.chain[rows, draws.walker])
            np.testing.assert_array_equal(draws.log_posterior, full.log_posterior[rows, draws.walker])
            scores = run.evaluate_samples(draws)
            for name in ("log_posterior", "log_likelihood", "log_prior"):
                np.testing.assert_array_equal(scores[name], getattr(draws, name))
            self.assertEqual(list(scores.index), list(zip(draws.step, draws.walker, strict=True)))
            dataset = run.spec.datasets[0]
            time = next(column.values for column in dataset.columns if column.name == dataset.time_column)[:8]
            batch = run.predict_astrophysical(draws, time=time, dataset=dataset.name)
            observed = run.predict(draws, datasets=[dataset.name], components=["mean"])
            grid_key = PredictionKey(dataset.name, ("astrophysical",))
            mean_key = PredictionKey(dataset.name, ("mean",))
            for i, vector in enumerate(draws.values):
                np.testing.assert_array_equal(batch.values[grid_key][i],
                                              run.predict_astrophysical(vector, time=time, dataset=dataset.name).total)
                np.testing.assert_array_equal(observed.values[mean_key][i],
                                              run.predict(vector, datasets=[dataset.name]).visit(dataset.name).model.mean)
            radius = np.linspace(1., 1.1, len(draws.values))
            external = ExternalInput(radius, "solar_radius", {"source": "aligned control"}, draws.step, draws.walker)
            derived = run.derive_orbit(draws, dataset=dataset.name, external={"stellar_radius": external})
            np.testing.assert_array_equal(derived.step, draws.step)
            np.testing.assert_array_equal(derived.walker, draws.walker)
            reference = run.derive_orbit(full._joint(rows*full.chain.shape[1] + draws.walker),
                                         dataset=dataset.name, external={"stellar_radius": external})
            for name in derived.data_vars:
                np.testing.assert_array_equal(derived[name], reference[name])

            summary, comparison = selected.summary(), run.compare_estimators(selected)
            first = run.save_analysis("selected", selected, summary=summary, comparison=comparison,
                                      predictions={"primary": batch, "observed": observed},
                                      derived=derived, export_predictions=True)
            all_run = run.save_analysis("all", full, summary=full.summary())
            manifest = json.loads((first / "analysis.json").read_text())
            all_manifest = json.loads((all_run / "analysis.json").read_text())
            self.assertEqual(manifest["selection"], selected.selection.to_record())
            self.assertNotIn("walkers", all_manifest["selection"])
            self.assertNotIn("walker_rationale", all_manifest["selection"])
            record = manifest["predictions"]["primary"]["samples"]
            self.assertEqual(record["selection"], manifest["selection"])
            self.assertEqual(record["selection_seed"], 42)
            np.testing.assert_array_equal(record["step"], draws.step)
            np.testing.assert_array_equal(record["walker"], draws.walker)
            np.testing.assert_array_equal(manifest["derived"]["step"], draws.step)
            np.testing.assert_array_equal(manifest["derived"]["walker"], draws.walker)
            self.assertEqual(manifest["derived"]["settings"]["parent_selection"], manifest["selection"])
            self.assertNotIn("parent_selection", manifest["summary_settings"])
            self.assertNotIn("parent_selection", manifest["comparison_settings"])
            with np.load(first / "prediction_primary.npz") as arrays:
                np.testing.assert_array_equal(arrays["component_0"], batch.values[grid_key])
            with self.assertRaisesRegex(ValueError, "pinned posterior selection"):
                run.save_analysis("wrong-summary", selected, summary=full.summary())
            with self.assertRaisesRegex(ValueError, "pinned posterior selection"):
                run.save_analysis("wrong-comparison", full, comparison=comparison)
            with self.assertRaisesRegex(ValueError, "pinned posterior selection"):
                run.save_analysis("wrong-derived", selected, derived=derived.assign_coords(walker=("sample",
                                                                                                  np.zeros(len(radius), int))))
            self.assertEqual((run.path / "chain.h5").read_bytes(), before)

            before_analysis = {p.relative_to(first): p.read_bytes() for p in first.rglob("*") if p.is_file()}
            resume(run.path, target_steps=9)
            replay = run.replay_selection(manifest["selection"])
            self.assertEqual(replay.selection, selected.selection)
            for name in ("chain", "log_posterior", "log_likelihood", "log_prior", "steps", "walkers"):
                np.testing.assert_array_equal(getattr(replay, name), getattr(selected, name))
            replay_draws = replay.draw_samples(len(draws.values), seed=record["selection_seed"])
            np.testing.assert_array_equal(replay_draws.values, draws.values)
            np.testing.assert_array_equal(replay_draws.step, draws.step)
            np.testing.assert_array_equal(replay_draws.walker, draws.walker)
            replay_batch = run.predict_astrophysical(replay_draws, time=time, dataset=dataset.name)
            np.testing.assert_array_equal(replay_batch.values[grid_key], batch.values[grid_key])
            replay_derived = run.derive_orbit(replay_draws, dataset=dataset.name, external={"stellar_radius": external})
            for name in derived.data_vars:
                np.testing.assert_array_equal(replay_derived[name], derived[name])
            reproduced = run.save_analysis("replayed", replay, summary=replay.summary(), comparison=run.compare_estimators(replay),
                                           predictions={"primary": replay_batch}, derived=replay_derived)
            reproduced_info = json.loads((reproduced / "analysis.json").read_text())
            self.assertEqual(reproduced_info["selection"], manifest["selection"])
            self.assertEqual(reproduced_info["committed_steps_at_export"], 9)
            self.assertEqual({p.relative_to(first): p.read_bytes() for p in first.rglob("*") if p.is_file()},
                             before_analysis)
            legacy = run.replay_selection(all_manifest["selection"])
            self.assertEqual(legacy.selection, full.selection)
            np.testing.assert_array_equal(legacy.chain, full.chain)
            with self.assertRaisesRegex(ValueError, "different exploration"):
                run.replay_selection({**manifest["selection"], "run_id": "unrelated"})
            with self.assertRaisesRegex(ValueError, "fewer committed steps"):
                run.replay_selection({**manifest["selection"], "committed_steps": 99})
