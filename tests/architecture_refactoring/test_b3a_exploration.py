"""Qualify the high-level configured emcee directory workflow."""

from copy import deepcopy
from dataclasses import replace
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from emcee.backends import HDFBackend
from emcee.moves import DEMove, DESnookerMove, GaussianMove
import h5py
import numpy as np

from lisa.emcee_tools import Convergence, explore, resume
from lisa.emcee_tools import exploration
from lisa.analysis import open_run
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.sampling import execution
from lisa.sampling.convergence import Autocorrelation
from lisa.sampling.run_directory import run_lock

from .test_configured_emcee import assert_chains_equal, assert_state_equal, fixture
from .worker_faults import exit_worker


def _moves() -> list:
    """Return the production-weighted differential evolution move schedule."""
    return [(DEMove(), .8), (DESnookerMove(), .2)]


_EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "configured_emcee"


def _run_contents(run: Path) -> dict[Path, bytes]:
    """Capture every file of a small temporary run for rejection checks."""
    return {path.relative_to(run): path.read_bytes() for path in run.rglob("*") if path.is_file()}


class ExplorationTests(unittest.TestCase):
    """Cover new scientific ensembles, continuation and writer recovery."""

    def test_exact_fresh_continuation_serial_and_spawn(self) -> None:
        """Continue blobs in a new interpreter and compare full committed trajectories."""
        with TemporaryDirectory() as output:
            with fixture("A") as (_, config, spec, _, _):
                options = dict(posterior=ConfiguredPosterior(spec), output_folder=output,
                               seed=42, moves=_moves(), emcee_sample_kwargs={"tune": True})
                full = explore(run_name="full", n_steps=9, **options)
                split = explore(run_name="split", n_steps=4, **options)
            self.assertFalse(config.exists())
            subprocess.run([sys.executable, str(_EXAMPLES / "resume_photometry.py"), str(split.run),
                            "--target-steps", "9", "--n-workers", "2"],
                           cwd=output, check=True, timeout=60)
            reference, continued = [HDFBackend(str(result.run / "chain.h5"), read_only=True)
                                    for result in (full, split)]
            np.testing.assert_array_equal(reference.get_chain(), continued.get_chain())
            np.testing.assert_array_equal(reference.get_log_prob(), continued.get_log_prob())
            np.testing.assert_array_equal(reference.get_blobs(), continued.get_blobs())
            np.testing.assert_array_equal(reference.accepted, continued.accepted)
            assert_state_equal(reference.get_last_sample(), continued.get_last_sample())
            self.assertEqual(resume(split.run, target_steps=8).stopping_reason, "target_already_met")
            self.assertEqual(resume(split.run, n_steps=2).committed_steps, 11)
            events = [json.loads(line) for line in (split.run / "history.jsonl").read_text().splitlines()]
            self.assertEqual([event["committed_steps"] for event in events], [0, 4, 4, 9, 9, 11])
            self.assertEqual(events[2]["workers"], 2)

    def test_transfer_precedence_and_overwrite_failure(self) -> None:
        """Preserve joint source rows, use prior draws for new slots, and reject unsafe replacement."""
        with TemporaryDirectory() as output, fixture("A") as (_, _, spec, _, _):
            posterior = ConfiguredPosterior(spec)
            defaults = dict(posterior=posterior, output_folder=output, n_steps=5, seed=10, store_blobs=False)
            first = explore(run_name="first", **defaults)
            backend = HDFBackend(str(first.run / "chain.h5"), read_only=True)
            data = backend.get_chain()
            last = explore(run_name="last", initialize_from={"run": first.run, "method": "last_ensemble"}, **defaults)
            with np.load(last.run / "initial.npz") as initial:
                np.testing.assert_array_equal(initial["coords"], data[-1])
            alternate = replace(posterior.free_parameters[0], name="test_unmatched", canonical_name="test_unmatched")
            new = ConfiguredPosterior(replace(spec, parameters=(*spec.parameters, alternate)))
            name = posterior.layout.names[0]
            idx = new.layout.names.index(name)
            old_options = {key: value for key, value in defaults.items() if key != "posterior"}
            copied = explore(posterior=new, run_name="joint", initialize_from={"run": first.run, "thin": 2},
                             initialization_overrides={name: {"mu": data[-1, 0, 0], "sigma": .00001}},
                             **old_options)
            with np.load(copied.run / "initial.npz") as initial:
                coords = initial["coords"]
                valid_rows = {tuple(row[1:]) for row in data[::2].reshape(-1, data.shape[-1])}
                copied_slots = [new.layout.names.index(label) for label in posterior.layout.names[1:]]
                self.assertTrue(all(tuple(row) in valid_rows for row in coords[:, copied_slots]))
                self.assertGreater(np.std(coords[:, new.layout.names.index(alternate.name)]), 0)
                self.assertLess(np.std(coords[:, idx]), .00003)
                self.assertNotIn("blobs", initial)

            with self.assertRaisesRegex(ValueError, "explicit resample"):
                explore(run_name="smaller", n_walkers=2*len(posterior.layout.names),
                        initialize_from={"run": first.run, "method": "last_ensemble"}, **defaults)
            smaller = explore(run_name="smaller", n_walkers=2*len(posterior.layout.names),
                              initialize_from={"run": first.run, "method": "last_ensemble",
                                               "resample": "without_replacement"}, **defaults)
            with np.load(smaller.run / "initial.npz") as initial:
                self.assertEqual(len(initial["coords"]), 2*len(posterior.layout.names))
                valid_rows = {tuple(row) for row in data[-1]}
                self.assertTrue(all(tuple(row) in valid_rows for row in initial["coords"]))
            conflicting = ConfiguredPosterior(replace(spec, parameters=tuple(
                replace(p, meaning="Different physical meaning") if p.name == name else p for p in spec.parameters)))
            with self.assertRaisesRegex(ValueError, "Incompatible scientific definition"):
                explore(posterior=conflicting, output_folder=output, run_name="bad", n_steps=1,
                        initialize_from={"run": first.run})
            before = (first.run / "manifest.json").read_bytes()
            with self.assertRaises(FileExistsError):
                explore(run_name="first", **defaults)
            with self.assertRaisesRegex(ValueError, "exhausted|ensemble independence"):
                explore(run_name="first", overwrite=True, initialization_overrides={name: {"mu": -1e20, "sigma": 1}},
                        init_max_attempts=len(data[-1]), **defaults)
            with self.assertRaisesRegex(ValueError, "own|initialization source"):
                explore(run_name="first", overwrite=True, initialize_from={"run": first.run}, **defaults)
            self.assertEqual((first.run / "manifest.json").read_bytes(), before)
            with run_lock(first.run, purpose="test contention"):
                with self.assertRaises(FileExistsError):
                    resume(first.run, n_steps=1)
                with self.assertRaises(FileExistsError):
                    explore(run_name="first", overwrite=True, **defaults)
                process = subprocess.run(
                    [sys.executable, "-c", "import sys; from lisa.emcee_tools import resume; "
                     "resume(sys.argv[1], n_steps=1)", str(first.run)], text=True,
                    capture_output=True, timeout=30,
                )
                self.assertNotEqual(process.returncode, 0)
                self.assertIn("Run is reserved", process.stderr)
            # Even unique valid source rows can be scientifically rank deficient.
            with h5py.File(first.run / "chain.h5", "r+") as handle:
                handle["mcmc/chain"][4, :, 0] = data[-1, 0, 0]
            with self.assertRaisesRegex(ValueError, "ensemble independence"):
                explore(run_name="rank_deficient", initialize_from={"run": first.run, "method": "last_ensemble"},
                        **defaults)

    def test_committed_state_and_recovery(self) -> None:
        """Record failures and an ordinary interrupt, then restore exact scalar samples."""
        with TemporaryDirectory() as output, fixture("A") as (_, _, spec, _, _):
            options = dict(posterior=ConfiguredPosterior(spec), output_folder=output,
                           moves=_moves(), seed=87, store_blobs=False)
            full = explore(run_name="full", n_steps=6, **options)
            split = explore(run_name="split", n_steps=2, **options)
            with patch.object(exploration, "evaluate_theta", exit_worker):
                with self.assertRaises(TimeoutError):
                    resume(split.run, n_steps=2, n_workers=2, batch_timeout=1)
            backend = HDFBackend(str(split.run / "chain.h5"))
            self.assertEqual(backend.iteration, 2)

            original = exploration._CommittedBackend.save_step

            def interrupt_once(backend, state, accepted):
                original(backend, state, accepted)
                os.kill(os.getpid(), signal.SIGINT)

            with patch.object(exploration._CommittedBackend, "save_step", new=interrupt_once):
                with self.assertRaises(KeyboardInterrupt):
                    resume(split.run, n_steps=3)
            self.assertEqual(backend.iteration, 3)
            resume(split.run, target_steps=6)
            reference = HDFBackend(str(full.run / "chain.h5"))
            np.testing.assert_array_equal(backend.get_chain(), reference.get_chain())
            np.testing.assert_array_equal(backend.get_log_prob(), reference.get_log_prob())
            with h5py.File(split.run / "chain.h5", "r+") as handle:
                del handle["mcmc"].attrs["random_state_1"]
            with self.assertRaisesRegex(ValueError, "random state"):
                resume(split.run, n_steps=1)

    def test_resume_monitor_uses_accumulated_chain(self) -> None:
        """Check that the continued monitor sees the original steps after explicit burn-in."""
        with TemporaryDirectory() as output, fixture("A") as (_, _, spec, _, _):
            configured = ConfiguredPosterior(spec)
            saved = explore(posterior=configured, output_folder=output, run_name="monitor", n_steps=4, seed=3)
            lengths = []

            def control(chain, *, tol):
                lengths.append(len(chain))
                return Autocorrelation(True, np.ones(chain.shape[-1]), np.ones(chain.shape[-1]))

            with patch.object(exploration, "autocorrelation", side_effect=control):
                result = resume(saved.run, target_steps=10, convergence=Convergence(check_every=1, discard=2))
            self.assertEqual(lengths, [3, 4])
            self.assertEqual(result.committed_steps, 6)
            self.assertEqual(result.stopping_reason, "converged")

    def test_incompatible_settings(self) -> None:
        """Reject conflicting emcee options, unsupported moves and tampered settings."""
        with TemporaryDirectory() as output, fixture("A") as (_, _, spec, _, _):
            options = dict(posterior=ConfiguredPosterior(spec), output_folder=output, run_name="a", n_steps=1, seed=42)
            with self.assertRaisesRegex(ValueError, "qualified exact"):
                explore(moves=GaussianMove(np.ones(len(options["posterior"].layout.names))), **options)
            with self.assertRaisesRegex(ValueError, "emcee_sample_kwargs"):
                explore(emcee_sample_kwargs={"thin_by": 2}, **options)
            result = explore(**options)
            environment = exploration.software_environment()
            with patch.object(exploration, "software_environment", return_value={**environment, "platform": "other"}):
                with self.assertRaisesRegex(ValueError, "numerical compatibility"):
                    resume(result.run, n_steps=1)
            path = result.run / "exploration.json"
            record = json.loads(path.read_text())
            record["moves"][0]["weight"] += .001
            path.write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError, "HDF5 chain"):
                resume(result.run, n_steps=1)

    def test_environment_mismatches_report_values_without_writes(self) -> None:
        """Report all checked differences, preserve files and permit statistical reads."""
        with TemporaryDirectory() as output, fixture("A") as (_, _, spec, _, _):
            saved = exploration.software_environment()
            saved.update(source_sha256="a"*64, git_revision="1"*40, git_dirty=True,
                         numerical_settings={"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": None,
                                             "OPENBLAS_NUM_THREADS": "1", "NUMBA_NUM_THREADS": "1"})
            del saved["python_abi"]
            checked_dependencies = ("numpy", "scipy", "batman-package", "emcee", "h5py", "astropy")
            for name in checked_dependencies:
                saved["dependencies"][name] = "saved-version"
            saved["native_runtime"]["build_dependencies"]["numpy"] = {
                "blas": {"openblas configuration": "A"*3000 + "saved-end"},
            }
            options = dict(posterior=ConfiguredPosterior(spec), output_folder=output,
                           run_name="mismatch", n_steps=2, seed=42)
            # Bind the controlled environment through the normal publication path.
            with patch.object(exploration, "software_environment", return_value=saved):
                result = explore(**options)
            before = _run_contents(result.run)
            chain = open_run(result.run).get_posterior().get_chain()
            current = deepcopy(saved)
            current.update(source_sha256="b"*64, git_revision="2"*40, git_dirty=None,
                           python="3.0.0", python_abi="other-abi", platform="other-platform",
                           architecture="other-architecture",
                           byteorder="big" if saved["byteorder"] == "little" else "little",
                           numerical_settings={"MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "2",
                                               "NUMBA_NUM_THREADS": None, "BLIS_NUM_THREADS": None,
                                               "PYTHONHASHSEED": "77"})
            for name in checked_dependencies:
                current["dependencies"][name] = "current-version"
            current["dependencies"]["pandas"] = "unchecked"
            current["native_runtime"]["hdf5"] = "other-hdf5"
            current["native_runtime"]["build_dependencies"]["numpy"]["blas"]["openblas configuration"] = (
                "B"*3000 + "current-end"
            )
            with (patch.object(exploration, "software_environment", return_value=current),
                  patch.object(exploration, "_restart_state") as restart):
                with self.assertRaisesRegex(ValueError, "numerical compatibility") as error:
                    resume(result.run, n_steps=1)
                restart.assert_not_called()
                np.testing.assert_array_equal(open_run(result.run).get_posterior().get_chain(), chain)
                self.assertEqual(resume(result.run, target_steps=2, n_workers=2).stopping_reason,
                                 "target_already_met")
            message = str(error.exception)
            expected = [
                f"source_sha256 saved=\"{'a'*64}\" current=\"{'b'*64}\"",
                f"git_revision saved=\"{'1'*40}\" current=\"{'2'*40}\"",
                "git_dirty saved=true current=null",
                f'python saved="{saved["python"]}" current="3.0.0"',
                'python_abi saved=<missing> current="other-abi"',
                f'platform saved="{saved["platform"]}" current="other-platform"',
                f'architecture saved="{saved["architecture"]}" current="other-architecture"',
                f'byteorder saved="{saved["byteorder"]}" current="{current["byteorder"]}"',
                'numerical_settings.OMP_NUM_THREADS saved="1" current=<missing>',
                'numerical_settings.MKL_NUM_THREADS saved=null current="1"',
                'numerical_settings.OPENBLAS_NUM_THREADS saved="1" current="2"',
                'numerical_settings.NUMBA_NUM_THREADS saved="1" current=null',
                "numerical_settings.BLIS_NUM_THREADS saved=<missing> current=null",
                'numerical_settings.PYTHONHASHSEED saved=<missing> current="77"',
                "native_runtime.hdf5", "native_runtime.build_dependencies.numpy.blas.openblas configuration",
                "truncated", "saved-end", "current-end", str(result.run),
                "No sampling steps were appended.", "environment.json", "separate checkout",
            ]
            expected.extend(f'dependencies.{name} saved="saved-version" current="current-version"'
                            for name in checked_dependencies)
            for detail in expected:
                with self.subTest(detail=detail):
                    self.assertIn(detail, message)
            self.assertNotIn("dependencies.pandas", message)
            self.assertLess(len(message), 4500)
            self.assertEqual(_run_contents(result.run), before)
            self.assertEqual(list(Path(output).resolve().iterdir()), [result.run])

    def test_compatibility_criteria_are_unchanged(self) -> None:
        """Preserve the accepted equality tests and informational provenance exclusions."""
        with TemporaryDirectory() as output, fixture("A") as (_, _, spec, _, _):
            result = explore(posterior=ConfiguredPosterior(spec), output_folder=output,
                             run_name="same-source", n_steps=1, seed=42)
            current = exploration.software_environment()
            current.update(git_revision="informational", git_dirty=None, lisa_version="informational")
            current["dependencies"]["pandas"] = "informational"
            with patch.object(exploration, "software_environment", return_value=current):
                self.assertEqual(resume(result.run, n_steps=1).committed_steps, 2)

            # The original gate used saved.get for scalar entries and dependency
            # versions. Preserve absent versus null equivalence in those cases.
            saved = deepcopy(current)
            del saved["python_abi"], saved["dependencies"]["numpy"]
            current["python_abi"] = None
            current["dependencies"]["numpy"] = None
            exploration._compatible_environment(saved, current, run=result.run)

    def test_native_runtime_diagnostics_are_bounded(self) -> None:
        """Bound verbose nested differences while still reporting other checked fields."""
        saved = exploration.software_environment()
        current = deepcopy(saved)
        saved["native_runtime"] = {f"library_{i:02}": "A"*3000 for i in range(30)}
        current["native_runtime"] = {f"library_{i:02}": "B"*3000 for i in range(30)}
        current["dependencies"]["astropy"] = "other-version"
        with self.assertRaisesRegex(ValueError, "numerical compatibility") as error:
            exploration._compatible_environment(saved, current, run=Path("diagnostic-control"))
        message = str(error.exception)
        self.assertIn("native_runtime.library_00", message)
        self.assertIn("native_runtime.library_23", message)
        self.assertIn("6 further differences omitted", message)
        self.assertIn('dependencies.astropy', message)
        self.assertNotIn("A"*3000, message)
        self.assertLess(len(message), 14000)

    def test_missing_spawn_spec_preserves_existing_and_new_runs(self) -> None:
        """Require a launcher only for an actual extension or new spawn exploration."""
        with TemporaryDirectory() as output, fixture("A") as (_, _, spec, _, _):
            parent = Path(output).resolve() / "runs"
            options = dict(posterior=ConfiguredPosterior(spec), output_folder=parent,
                           run_name="serial", n_steps=1, seed=42)
            # IPython's repeated %run can delete this attribute altogether.
            with patch.object(sys.modules["__main__"], "__spec__", None):
                execution.check_spawn_launcher()
                self.assertIsNone(sys.modules["__main__"].__spec__)
                del sys.modules["__main__"].__spec__
                with patch.object(execution.mp, "get_context") as context:
                    with self.assertRaisesRegex(RuntimeError, r"__main__\.__spec__ is missing"):
                        with execution.spawn_posterior_pool(spec, workers=1):
                            self.fail("A pool must not start without the required main-module attribute.")
                    context.assert_not_called()
                with patch.object(exploration, "initialize_walkers") as initialize:
                    with self.assertRaisesRegex(RuntimeError, r"__main__\.__spec__ is missing") as error:
                        explore(n_workers=2, **options)
                    initialize.assert_not_called()
                self.assertIn("if __name__ == '__main__'", str(error.exception))
                self.assertIn("!{sys.executable} script.py", str(error.exception))
                self.assertFalse(parent.exists())

                result = explore(n_workers=0, **options)
                before = _run_contents(result.run)
                with self.assertRaisesRegex(RuntimeError, r"__main__\.__spec__"):
                    explore(n_workers=2, overwrite=True, **options)
                with self.assertRaisesRegex(RuntimeError, r"__main__\.__spec__"):
                    resume(result.run, n_steps=1, n_workers=1)
                with patch.object(exploration, "software_environment",
                                  side_effect=AssertionError("Already-met target must skip compatibility.")):
                    self.assertEqual(resume(result.run, target_steps=1, n_workers=2).stopping_reason,
                                     "target_already_met")
                self.assertEqual(_run_contents(result.run), before)
                self.assertEqual(list(parent.iterdir()), [result.run])
                with patch.dict(os.environ, {"SLURM_CPUS_PER_TASK": "1"}):
                    self.assertEqual(resume(result.run, n_steps=1, n_workers="auto").committed_steps, 2)
                self.assertEqual(resume(result.run, n_steps=1, n_workers=0).committed_steps, 3)

    def test_guarded_example_starts_spawn_run(self) -> None:
        """Run the actual editable guarded script and compare with serial samples."""
        with fixture("A") as (root, config, spec, _, _):
            script = root / "explore_photometry.py"
            source = (_EXAMPLES / script.name).read_text()
            source = source.replace('CONFIGURATION = Path("config_file.py").resolve()',
                                    f"CONFIGURATION = Path({str(config)!r})")
            script.write_text(source.replace("TARGET_STEPS = 100", "TARGET_STEPS = 2")
                              .replace("WORKERS = 0", "WORKERS = 2"))
            serial = explore(posterior=ConfiguredPosterior(spec), output_folder=root,
                             run_name="reference", n_steps=2, moves=_moves(), seed=42,
                             emcee_sample_kwargs={"tune": True})
            subprocess.run([sys.executable, str(script)], cwd=root, check=True, timeout=60)
            spawn = root / "explorations" / "photometry"
            self.assertEqual(open_run(spawn).shape[0], 2)
            events = [json.loads(line) for line in (spawn / "history.jsonl").read_text().splitlines()]
            self.assertEqual(events[0]["workers"], 2)
            assert_chains_equal(HDFBackend(str(spawn / "chain.h5"), read_only=True),
                                HDFBackend(str(serial.run / "chain.h5"), read_only=True))
