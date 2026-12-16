"""Qualify named analysis export and reproducibility after chain extension."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from lisa.analysis import open_run
from lisa.emcee_tools import explore, resume
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.sampling.run_directory import publish_directory

from .test_configured_emcee import fixture


class AnalysisExportTests(unittest.TestCase):
    """Cover staged exports and immutable sample references."""

    def test_publish_restores_existing_directory_when_install_fails(self) -> None:
        """A late installation error leaves the previous complete directory intact."""
        with TemporaryDirectory() as output:
            root = Path(output)
            old, staged = root / "analysis", root / "new"
            old.mkdir()
            staged.mkdir()
            (old / "original").write_text("committed")
            rename = Path.rename

            def fail_install(path, destination):
                if path == staged:
                    raise OSError("installation control")
                return rename(path, destination)

            with patch.object(Path, "rename", new=fail_install):
                with self.assertRaisesRegex(OSError, "installation control"):
                    publish_directory(staged, old, overwrite=True)
            self.assertEqual((old / "original").read_text(), "committed")
            self.assertTrue(staged.is_dir())

    def test_analysis_is_pinned_before_and_after_extension(self) -> None:
        """Reproduce stored analysis products and joint identities after appending steps."""
        with TemporaryDirectory() as output, fixture("A") as (_, _, spec, _, _):
            configured = ConfiguredPosterior(spec)
            saved = explore(posterior=configured, output_folder=output, run_name="run", n_steps=5, seed=3)
            run = open_run(saved.run)
            science = (run.path / "manifest.json").read_bytes()
            posterior = run.get_posterior(discard=1, thin=2)
            summary = posterior.summary(estimator="marginal_hdi_mean", interval="eti")
            compared = run.compare_estimators(posterior)
            draws = posterior.draw_samples(5, seed=42)
            dataset = run.spec.datasets[0]
            time = next(column.values for column in dataset.columns if column.name == dataset.time_column)
            predictions = run.predict_astrophysical(draws, time=time[:8], dataset=dataset.name)
            derived = run.derive_orbit(draws, dataset=dataset.name)
            first = run.save_analysis("initial", posterior, summary=summary, comparison=compared,
                                      predictions={"primary": predictions}, derived=derived, export_predictions=True,
                                      settings={"credible_levels": [.68, .95]})
            before = (first / "analysis.json").read_bytes()
            manifest = json.loads(before)
            self.assertEqual(manifest["selection"]["committed_steps"], 5)
            self.assertEqual(manifest["selection"]["stop"], 5)
            self.assertEqual(manifest["summary_settings"]["estimator_mass"], .03)
            self.assertEqual(manifest["comparison_settings"]["methods"][0], "marginal_mean")
            self.assertEqual(manifest["predictions"]["primary"]["samples"]["selection_seed"], 42)
            np.testing.assert_array_equal(manifest["predictions"]["primary"]["samples"]["walker"], draws.walker)
            self.assertEqual(manifest["derived"]["units"]["inclination"], "deg")
            self.assertTrue((first / "prediction_primary.npz").is_file())
            with self.assertRaises(FileExistsError):
                run.save_analysis("initial", posterior)
            with self.assertRaises(TypeError):
                run.save_analysis("initial", posterior, settings={"unsupported": object()}, overwrite=True)
            self.assertEqual((first / "analysis.json").read_bytes(), before)
            resume(run.path, target_steps=8)
            choice = manifest["selection"]
            replay = run.get_posterior(discard=choice["start"], thin=choice["thin"], stop=choice["stop"])
            np.testing.assert_array_equal(replay.get_chain(), posterior.get_chain())
            np.testing.assert_array_equal(replay.log_prior, posterior.log_prior)
            later = run.save_analysis("after_extension", posterior)
            later_info = json.loads((later / "analysis.json").read_text())
            self.assertEqual(later_info["selection"]["committed_steps"], 5)
            self.assertEqual(later_info["committed_steps_at_export"], 8)
            self.assertEqual((run.path / "manifest.json").read_bytes(), science)
            self.assertEqual((first / "analysis.json").read_bytes(), before)
