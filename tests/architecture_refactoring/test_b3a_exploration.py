"""Qualify the high-level configured emcee directory workflow."""

from dataclasses import replace
import json
import os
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
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.sampling.convergence import Autocorrelation
from lisa.sampling.run_directory import run_lock

from .test_configured_emcee import assert_state_equal, fixture
from .worker_faults import exit_worker


def _moves() -> list:
    """Return the production-weighted differential evolution move schedule."""
    return [(DEMove(), .8), (DESnookerMove(), .2)]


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
            command = (
                "import sys; from lisa.emcee_tools import resume; "
                "resume(sys.argv[1], target_steps=9, n_workers=2)"
            )
            subprocess.run([sys.executable, "-c", command, str(split.run)], cwd=output, check=True, timeout=60)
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
