"""Qualify local spawn execution with the hash-verified EulerCam configurations."""

from contextlib import chdir
from dataclasses import replace
from math import isinf
import multiprocessing as mp
from multiprocessing.queues import Queue
import os
from pathlib import Path
import pickle
import signal
from tempfile import TemporaryDirectory
from time import perf_counter_ns, sleep
import unittest
from unittest.mock import patch

import numpy as np

from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.posterior.core.parameter_layout import FloatVector, ParameterLayout
from lisa.posterior.core.resolve_run import resolve_run
from lisa.posterior.core.run_spec import RunSpec
from lisa.sampling import execution

from .benchmark_r09 import CASES, stage
from .euler_cam import nominal_points
from .euler_cam_independent import independent_points


_build_times: list[int] = []
_calls = 0


def staged_points(case: str) -> tuple[RunSpec, tuple[FloatVector, ...]]:
    """Resolve the unchanged fixture and pack named physical test points.

    Returns the resolved records and circular, eccentric, invalid-prior,
    nearby and invalid-model float64 vectors. Sources are removed before
    return, so all subsequent scientific construction uses only RunSpec.
    """
    with TemporaryDirectory(prefix="lisa-r25-fixture-") as directory, chdir(directory):
        path, hashes, (eccentric, nearby) = stage(case, Path.cwd())
        spec = resolve_run(path)
        # Fixture paths may be relative to the generated configuration.
        sources = (path, *[file for name in hashes for file in Path.cwd().rglob(name)])
        assert len(sources) == 1 + len(hashes) and all(file.exists() for file in sources)
    assert all(not file.exists() for file in sources)
    circular = (independent_points() if case == "C" else nominal_points())["circular"]
    bad_prior = dict(eccentric, b_tic=float("nan"))
    bad_model = dict(eccentric, A_rho=0.0001)
    names = ParameterLayout(spec.parameters).names
    points = circular, eccentric, bad_prior, nearby, bad_model
    return spec, tuple(np.array([point[name] for name in names], dtype=np.float64) for point in points)


def traced_initializer(spec: RunSpec, mode: execution.EvaluationMode, status: Queue) -> None:
    """Count and time actual worker scientific builds with legacy access denied."""
    from lisa.posterior.core.config_file import ConfigFile
    from lisa.posterior.core.dataset_and_instrument.dataset import Core_Dataset
    from lisa.setup.dataset_inst import manager
    from lisa.tools.function_from_text_toolbox import FunctionBuilder

    def build(resolved: RunSpec) -> ConfiguredPosterior:
        """Instrument exactly the production scientific construction call."""
        started = perf_counter_ns()
        engine = ConfiguredPosterior(resolved)
        _build_times.append(perf_counter_ns() - started)
        return engine

    manager._reset_manager()
    unexpected = AssertionError("Unexpected legacy access in worker")
    with (patch.object(execution, "ConfiguredPosterior", new=build),
          patch.object(ConfigFile, "_read_configfile", side_effect=unexpected),
          patch.object(Core_Dataset, "load_dataset_content", side_effect=unexpected),
          patch.object(FunctionBuilder, "get_full_function_text", side_effect=unexpected),
          patch("builtins.input", side_effect=unexpected)):
        execution._initialize_worker(spec, mode, status)


def worker_probe(theta: FloatVector) -> tuple[int, int, tuple[int, ...], execution.Evaluation]:
    """Return PID, local task count, build samples and the unmodified science result."""
    global _calls
    _calls += 1
    # Keep both ready workers occupied even for these very cheap evaluations.
    sleep(0.02)
    return os.getpid(), _calls, tuple(_build_times), execution.evaluate_theta(theta)


def unexpected_evaluation(theta: FloatVector) -> execution.Evaluation:
    """Inject a worker-side implementation failure through the actual callback."""
    with patch.object(execution, "_worker_evaluator", side_effect=RuntimeError("evaluation sentinel")):
        return execution.evaluate_theta(theta)


def silent_initializer(spec: RunSpec, mode: execution.EvaluationMode, status: Queue) -> None:
    """Simulate a worker that fails to report readiness within its deadline."""
    sleep(30)


def exit_worker(theta: FloatVector) -> None:
    """Simulate a native process exit before Pool can send a task result."""
    os._exit(73)


class SpawnExecutionTests(unittest.TestCase):
    """Cover ordered numerical transport, state isolation and pool ownership."""

    def test_science_matches_serial_in_two_workers(self) -> None:
        """Exercise all fixed points, both modes and repeated worker-local evaluation."""
        start_method = mp.get_start_method()
        for case in CASES:
            spec, points = staged_points(case)
            saved_spec = pickle.dumps(spec)
            a, b, bad_prior, near, bad_model = points
            vectors = [a, b, bad_prior, bad_model, near, b, b, a] * 2
            saved_vectors = [vector.copy() for vector in vectors]
            for mode in ("scalar", "blobs"):
                with self.subTest(case=case, mode=mode):
                    serial = execution.build_serial_evaluator(spec, mode=mode)
                    expected = list(map(serial, vectors))
                    if mode == "blobs":
                        self.assertEqual(expected[2], (-float("inf"), None, None))
                        self.assertEqual(expected[3], (-float("inf"), -float("inf"), expected[3][2]))
                        self.assertTrue(np.isfinite(expected[3][2]))
                    else:
                        self.assertTrue(all(isinf(value) and value < 0 for value in expected[2:4]))
                    with patch.object(execution, "_initialize_worker", new=traced_initializer):
                        with execution.spawn_posterior_pool(spec, workers=2, mode=mode) as pool:
                            processes = tuple(pool._pool)
                            self.assertEqual(pool._ctx.get_start_method(), "spawn")
                            expected_pids = {process.pid for process in processes}
                            probe = []
                            for block in ([a] * 4, [bad_prior, bad_model] * 2, [b] * 4):
                                observations = pool.map_async(worker_probe, block, chunksize=1).get(timeout=25)
                                self.assertEqual({row[0] for row in observations}, expected_pids)
                                self.assertEqual([row[3] for row in observations], list(map(serial, block)))
                                probe.extend(observations)
                            actual = pool.map_async(execution.evaluate_theta, vectors, chunksize=2).get(timeout=25)
                            self.assertEqual(actual, expected)
                            for process in processes:
                                records = [row for row in probe if row[0] == process.pid]
                                self.assertGreaterEqual(len(records), 2)
                                self.assertEqual([row[1] for row in records], list(range(1, len(records) + 1)))
                                self.assertEqual(len({row[2] for row in records}), 1)
                                self.assertEqual(len(records[0][2]), 1)
                            later = pool.map_async(execution.evaluate_theta, [b, a]).get(timeout=25)
                            self.assertEqual(later, [expected[1], expected[0]])
                    self.assertEqual([process.exitcode for process in processes], [0, 0])
                    self.assertEqual(actual, expected)
            self.assertEqual(pickle.dumps(spec), saved_spec)
            np.testing.assert_array_equal(vectors, saved_vectors)
        self.assertEqual(mp.get_start_method(), start_method)

    def test_initialization_errors_and_readiness_timeout(self) -> None:
        """Surface a scientific construction traceback and tear down a silent initializer."""
        spec, _ = staged_points("A")
        incomplete = replace(spec, gaussians=())
        with self.assertRaisesRegex(ValueError, "one Gaussian term"):
            execution.build_serial_evaluator(incomplete)
        baseline = {process.pid for process in mp.active_children()}
        started = perf_counter_ns()
        with self.assertRaisesRegex(execution.WorkerInitializationError, r"(?s)worker \d+.*one Gaussian term"):
            with execution.spawn_posterior_pool(incomplete, workers=2, startup_timeout=45):
                self.fail("A failed initializer made the pool available.")
        self.assertLess((perf_counter_ns() - started) / 1e9, 45)
        self.assertEqual({process.pid for process in mp.active_children()}, baseline)

        with patch.object(execution, "_initialize_worker", new=silent_initializer):
            with self.assertRaisesRegex(execution.WorkerInitializationError, "0/2"):
                with execution.spawn_posterior_pool(spec, workers=2, startup_timeout=0.2):
                    self.fail("A silent initializer made the pool available.")
        self.assertEqual({process.pid for process in mp.active_children()}, baseline)

    def test_unexpected_error_and_interrupt_join_children(self) -> None:
        """Propagate task exceptions and terminate the pool on parent interruption."""
        spec, points = staged_points("A")
        a = points[0]
        with self.assertRaisesRegex(RuntimeError, "evaluation sentinel"):
            with execution.spawn_posterior_pool(spec, workers=2) as pool:
                failed = tuple(pool._pool)
                with self.assertRaises(ValueError):
                    pool.map_async(execution.evaluate_theta, [a[:-1]]).get(timeout=25)
                self.assertEqual(pool.map(execution.evaluate_theta, [a]),
                                 [execution.build_serial_evaluator(spec)(a)])
                pool.map_async(unexpected_evaluation, [a]).get(timeout=25)
        self.assertTrue(all(process.exitcode is not None and not process.is_alive() for process in failed))

        with self.assertRaises(KeyboardInterrupt):
            with execution.spawn_posterior_pool(spec, workers=2) as pool:
                interrupted = tuple(pool._pool)
                pending = pool.map_async(sleep, [30, 30], chunksize=1)
                self.assertFalse(pending.ready())
                os.kill(os.getpid(), signal.SIGINT)
        self.assertTrue(all(process.exitcode is not None and not process.is_alive() for process in interrupted))

    def test_batch_watchdog_cleans_up_after_worker_exit(self) -> None:
        """Bound a lost result and join both surviving and replacement children."""
        spec, points = staged_points("A")
        baseline = {process.pid for process in mp.active_children()}
        with self.assertRaises(mp.TimeoutError):
            with execution.spawn_posterior_pool(spec, workers=2) as pool:
                original = tuple(pool._pool)
                pool.map_async(exit_worker, points[:1]).get(timeout=2)
        self.assertIn(73, [process.exitcode for process in original])
        self.assertEqual({process.pid for process in mp.active_children()}, baseline)

    def test_ctrl_c_during_pool_construction_joins_children(self) -> None:
        """Defer default Ctrl-C until the constructor hands ownership to the parent."""
        spec, _ = staged_points("A")
        context_type = type(mp.get_context("spawn"))
        start_pool = context_type.Pool
        children = []

        def interrupted_pool(context: object, *args: object, **kwargs: object) -> object:
            """Deliver SIGINT before the caller receives the newly created pool."""
            pool = start_pool(context, *args, **kwargs)
            children.extend(pool._pool)
            os.kill(os.getpid(), signal.SIGINT)
            return pool

        with (patch.object(context_type, "Pool", new=interrupted_pool),
              self.assertRaises(KeyboardInterrupt)):
            with execution.spawn_posterior_pool(spec, workers=2):
                self.fail("Startup ignored SIGINT.")
        self.assertEqual(len(children), 2)
        self.assertTrue(all(process.exitcode is not None and not process.is_alive() for process in children))
        self.assertIs(signal.getsignal(signal.SIGINT), signal.default_int_handler)

    def test_invalid_execution_options(self) -> None:
        """Reject invalid modes, counts and deadlines before starting any children."""
        spec, points = staged_points("A")
        for options in ({"workers": 0}, {"workers": True}, {"workers": 1, "mode": "bad"},
                        {"workers": 1, "startup_timeout": float("inf")}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                with execution.spawn_posterior_pool(spec, **options):
                    self.fail("Invalid setup started a pool.")
        with self.assertRaises(ValueError):
            execution.build_serial_evaluator(spec, mode="bad")
        with self.assertRaisesRegex(RuntimeError, "no initialized evaluator"):
            execution.evaluate_theta(points[0])
