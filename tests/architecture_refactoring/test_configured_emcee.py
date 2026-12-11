"""Qualify explicit configured emcee chains, restart, and R25 failure cleanup."""

from contextlib import chdir, contextmanager
from dataclasses import replace
import json
import multiprocessing as mp
import os
from pathlib import Path
import runpy
import signal
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock, patch

from emcee import EnsembleSampler
from emcee.backends import HDFBackend
from emcee.moves import DEMove, StretchMove
import numpy as np

from lisa.emcee_tools import configured_exploration as r26
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.posterior.core.resolve_run import resolve_run
from lisa.tools.output_folders import get_def_output_folders

from .benchmark_r09 import CASES, stage
from .legacy_reference import REPO
from .probe_prior_draws import ENSEMBLE_SEED


SAMPLER_SEED = 2601
DRIVER = REPO / "script_and_functions" / "script_EmceeExploration.py"


def explicit_positions(spec, point: dict[str, float]) -> tuple[np.ndarray, tuple[str, ...]]:
    """Pack the R25a seeded explicit ensemble in the qualified layout and units."""
    layout = r26.ParameterLayout(spec.parameters)
    center = np.array([point[name] for name in layout.names])
    scale = []
    for parameter in layout.free_parameters:
        prior = dict(parameter.prior.arguments)
        scale.append(prior["sigma"] if parameter.prior.category == "normal" else prior["vmax"] - prior["vmin"])
    rng = np.random.default_rng(ENSEMBLE_SEED)
    positions = center + rng.normal(size=(2 * len(center), len(center))) * np.array(scale) * 0.001
    return positions, layout.names


@contextmanager
def fixture(case: str):
    """Provide one resolved staged fixture, explicit positions and its source path."""
    with TemporaryDirectory(prefix="lisa-r26-fixture-") as directory, chdir(directory):
        root = Path.cwd()
        config, _, (eccentric, _) = stage(case, root)
        spec = resolve_run(config)
        positions, names = explicit_positions(spec, eccentric)
        yield root, config, spec, positions, names


def worker_error(theta: np.ndarray) -> float:
    """Raise an ordinary exception through emcee's actual spawn callback."""
    raise RuntimeError("R26 evaluation fault")


def worker_exit(theta: np.ndarray) -> float:
    """Lose an in-flight emcee proposal by abruptly exiting its worker."""
    os._exit(73)


def worker_stall(theta: np.ndarray) -> float:
    """Hold an active mapped proposal while the test interrupts its parent."""
    from time import sleep

    sleep(30)
    return 0.0


def moves() -> list:
    """Return fresh non-default move settings for exact serial/spawn comparisons."""
    return [(StretchMove(a=1.8), 0.7), (DEMove(), 0.3)]


def assert_state_equal(actual, expected) -> None:
    """Compare coords, log probability, named blobs and the complete RNG state."""
    np.testing.assert_array_equal(actual.coords, expected.coords)
    np.testing.assert_array_equal(actual.log_prob, expected.log_prob)
    np.testing.assert_array_equal(actual.blobs, expected.blobs)
    assert actual.random_state[0] == expected.random_state[0]
    np.testing.assert_array_equal(actual.random_state[1], expected.random_state[1])
    assert tuple(actual.random_state[2:]) == tuple(expected.random_state[2:])


def assert_chains_equal(actual: HDFBackend, expected: HDFBackend) -> None:
    """Compare committed chain, probabilities, blobs, acceptance and last state."""
    assert actual.iteration == expected.iteration
    np.testing.assert_array_equal(actual.get_chain(), expected.get_chain())
    np.testing.assert_array_equal(actual.get_log_prob(), expected.get_log_prob())
    np.testing.assert_array_equal(actual.get_blobs(), expected.get_blobs())
    np.testing.assert_array_equal(actual.accepted, expected.accepted)
    assert_state_equal(actual.get_last_sample(), expected.get_last_sample())


class ConfiguredEmceeTests(unittest.TestCase):
    """Exercise the opt-in sampler with resolved data and real HDF5 chains."""

    def test_exact_serial_spawn_chains(self) -> None:
        """Check each EulerCam shape, finite actual initial scores and both chain modes."""
        original = EnsembleSampler.compute_log_prob
        for case in CASES:
            with fixture(case) as (root, _, spec, positions, names):
                saved = positions.copy()
                for mode in ("scalar", "blobs"):
                    with self.subTest(case=case, mode=mode):
                        initial = []

                        def observe(sampler, coords):
                            """Keep the first actual emcee map results from each new run."""
                            result = original(sampler, coords)
                            if coords.shape == positions.shape and np.array_equal(coords, positions):
                                initial.append(result)
                            return result

                        options = dict(positions=positions, parameter_names=names, seed=SAMPLER_SEED,
                                       nsteps=5, mode=mode)
                        serial_path, parallel_path = root / f"{mode}-serial.h5", root / f"{mode}-spawn.h5"
                        with patch.object(EnsembleSampler, "compute_log_prob", new=observe):
                            serial_state = r26.explore_configured(spec, serial_path, moves=moves(), **options)
                            parallel_state = r26.explore_configured(spec, parallel_path, workers=2,
                                                                    batch_timeout=15, moves=moves(), **options)
                        self.assertEqual(len(initial), 2)
                        np.testing.assert_array_equal(initial[0][0], initial[1][0])
                        np.testing.assert_array_equal(initial[0][1], initial[1][1])
                        expected = ConfiguredPosterior(spec)
                        if mode == "blobs":
                            direct = np.array([expected.with_blobs(row) for row in positions])
                            np.testing.assert_array_equal(initial[0][0], direct[:, 0])
                            np.testing.assert_array_equal(initial[0][1]["log_likelihood"], direct[:, 1])
                            np.testing.assert_array_equal(initial[0][1]["log_prior"], direct[:, 2])
                        else:
                            np.testing.assert_array_equal(initial[0][0], [expected(row) for row in positions])
                        serial = r26.open_configured_chain(spec, serial_path, mode=mode)
                        parallel = r26.open_configured_chain(spec, parallel_path, mode=mode)
                        assert_chains_equal(serial, parallel)
                        assert_state_equal(serial_state, parallel_state)
                        self.assertEqual(serial.get_chain().shape, (5, *positions.shape))
                        self.assertEqual(serial.get_log_prob().shape, (5, len(positions)))
                        if mode == "blobs":
                            self.assertEqual(serial.get_blobs().shape, (5, len(positions)))
                            self.assertEqual(serial.get_blobs().dtype.names, ("log_likelihood", "log_prior"))
                        else:
                            self.assertIsNone(serial.get_blobs())
                        first, second = [Path(f"{path}.parameters.json").read_bytes()
                                         for path in (serial_path, parallel_path)]
                        self.assertEqual(first, second)
                        self.assertEqual(json.loads(first)["parameter_names"], list(names))
                np.testing.assert_array_equal(positions, saved)

    def test_guarded_fresh_driver_and_restart(self) -> None:
        """Compare a real CLI new run and fresh-interpreter spawn restart against continuity."""
        with fixture("B") as (root, config, spec, positions, names):
            driver_main = runpy.run_path(str(DRIVER))["main"]
            self.assertFalse((root / "outputs").exists())
            legacy = Mock()
            with patch.dict(driver_main.__globals__, {"_run_legacy": legacy}):
                driver_main([])
            legacy.assert_called_once_with("config_file.py")
            initial = root / "initial.npz"
            np.savez(initial, positions=positions, parameter_names=np.array(names))
            for mode in ("scalar", "blobs"):
                with self.subTest(mode=mode):
                    path = root / f"{mode}-reopen.h5"
                    argv = [sys.executable, str(DRIVER), "--backend", "configured", "--config", str(config),
                            "--chain", str(path), "--mode", mode]
                    subprocess.run([*argv, "--positions", str(initial), "--steps", "2", "--seed", str(SAMPLER_SEED)],
                                   check=True, capture_output=True, timeout=60)
                    self.assertEqual(HDFBackend(str(path)).iteration, 2)
                    subprocess.run([*argv, "--restart", "--steps", "3", "--workers", "2", "--batch-timeout", "15"],
                                   check=True, capture_output=True, timeout=60)
                    uninterrupted = root / f"{mode}-full.h5"
                    r26.explore_configured(spec, uninterrupted, nsteps=5, positions=positions, parameter_names=names,
                                           seed=SAMPLER_SEED, mode=mode)
                    assert_chains_equal(r26.open_configured_chain(spec, path, mode=mode),
                                        r26.open_configured_chain(spec, uninterrupted, mode=mode))
            paths = get_def_output_folders(root)
            self.assertEqual(Path(paths["pickles_explore"]), root / "outputs/exploration/pickles")
            self.assertEqual(Path(paths["pickles_analyze"]), root / "outputs/chain_analysis/pickles")

    def test_reject_invalid_ensembles_before_creating_output(self) -> None:
        """Reject wrong inputs, rank failure, inadequate moves, prior and model rejection."""
        with fixture("A") as (root, _, spec, positions, names):
            path = root / "invalid.h5"
            bad_prior, bad_model, nonfinite = [positions.copy() for _ in range(3)]
            bad_prior[0, names.index("b_Rrat")] = -1.0
            bad_model[0, names.index("A_rho")] = 0.0001
            nonfinite[0, 0] = np.nan
            checks = (
                ("float64", positions.astype(np.float32), names),
                ("float64", positions[:, :-1], names),
                ("canonical order", positions, names[::-1]),
                ("canonical order", positions, (*names[:-1], "unknown")),
                ("finite", nonfinite, names),
                ("twice", positions[:-1], names),
                ("independence", np.tile(positions[0], (len(positions), 1)), names),
                ("prior.*rows.*0", bad_prior, names),
                ("posterior.*rows.*0", bad_model, names),
            )
            for diagnostic, coords, labels in checks:
                with self.subTest(diagnostic=diagnostic), self.assertRaisesRegex(ValueError, diagnostic):
                    r26.explore_configured(spec, path, nsteps=1, positions=coords, parameter_names=labels)
                self.assertFalse(path.exists())
                self.assertFalse(Path(f"{path}.parameters.json").exists())
            with self.assertRaisesRegex(ValueError, "batch_timeout"):
                r26.explore_configured(spec, path, nsteps=1, positions=positions, parameter_names=names, batch_timeout=1)

    def test_restart_rejects_mismatched_metadata_without_writing(self) -> None:
        """Guard valid committed data against mismatched column semantics or HDF ownership."""
        with fixture("B") as (root, _, spec, positions, names):
            path = root / "chain.h5"
            r26.explore_configured(spec, path, nsteps=1, positions=positions, parameter_names=names)
            sidecar = Path(f"{path}.parameters.json")
            original = sidecar.read_bytes()
            data = path.read_bytes()
            alterations = {
                "parameter_names": list(reversed(names)),
                "parameters": [{"name": name, "unit": "changed", "meaning": "changed"} for name in names],
                "engine": "legacy", "n_walkers": len(positions) + 2,
                "mode": "blobs", "resolved_spec_sha256": "wrong", "run_name": "wrong",
            }
            for key, value in alterations.items():
                with self.subTest(key=key):
                    changed = dict(json.loads(original), **{key: value})
                    sidecar.write_text(json.dumps(changed))
                    diagnostic = "dimensions|different configured metadata" if key == "n_walkers" else key
                    with self.assertRaisesRegex(ValueError, diagnostic):
                        r26.explore_configured(spec, path, nsteps=1, restart=True)
                    self.assertEqual(path.read_bytes(), data)
            sidecar.write_bytes(original)
            changed = replace(spec, datasets=tuple(reversed(spec.datasets)))
            with self.assertRaisesRegex(ValueError, "resolved_spec_sha256"):
                r26.open_configured_chain(changed, path)
            with self.assertRaises(FileExistsError):
                r26.explore_configured(spec, path, nsteps=1, positions=positions, parameter_names=names)
            with self.assertRaisesRegex(ValueError, "seed state"):
                r26.explore_configured(spec, path, nsteps=1, restart=True, seed=2)
            self.assertEqual(path.read_bytes(), data)

            wrong_shape = root / "wrong-shape.h5"
            wrong_shape.write_bytes(data)
            Path(f"{wrong_shape}.parameters.json").write_bytes(original)
            with HDFBackend(str(wrong_shape)).open("a") as handle:
                handle["mcmc"].attrs["ndim"] = len(names) + 1
            with self.assertRaisesRegex(ValueError, "dimensions"):
                r26.open_configured_chain(spec, wrong_shape)

    def test_active_exploration_failure_and_recovery(self) -> None:
        """Lose a worker, raise a task error and interrupt after a committed emcee step."""
        from threading import Timer

        original_compute = EnsembleSampler.compute_log_prob
        original_pool = r26.spawn_posterior_pool

        with fixture("A") as (root, _, spec, positions, names):
            options = dict(positions=positions, parameter_names=names, seed=SAMPLER_SEED, mode="blobs")
            reference_path = root / "reference.h5"
            r26.explore_configured(spec, reference_path, nsteps=4, **options)
            reference = r26.open_configured_chain(spec, reference_path, mode="blobs")
            cases = (
                ("error", worker_error, RuntimeError, "R26 evaluation fault", None),
                ("abrupt", worker_exit, TimeoutError, "batch exceeded", 1.0),
                ("interrupt", worker_stall, KeyboardInterrupt, "", None),
            )
            for name, callback, error, diagnostic, deadline in cases:
                with self.subTest(name=name):
                    children = []
                    baseline = {child.pid for child in mp.active_children()}
                    path = root / f"{name}.h5"

                    @contextmanager
                    def watch_pool(*args, **kwargs):
                        """Capture the real child processes without changing lifecycle ownership."""
                        with original_pool(*args, **kwargs) as pool:
                            children.extend(pool._pool)
                            yield pool

                    def fault(sampler, coords):
                        """Inject only into a real proposal after HDF has one committed step."""
                        if not sampler.backend.initialized or sampler.backend.iteration < 1:
                            return original_compute(sampler, coords)
                        sampler.log_prob_fn = callback
                        if name != "interrupt":
                            return original_compute(sampler, coords)
                        timer = Timer(0.15, os.kill, args=(os.getpid(), signal.SIGINT))
                        timer.start()
                        try:
                            return original_compute(sampler, coords)
                        finally:
                            timer.cancel()
                            timer.join()

                    with (patch.object(EnsembleSampler, "compute_log_prob", new=fault),
                          patch.object(r26, "spawn_posterior_pool", new=watch_pool),
                          self.assertRaisesRegex(error, diagnostic)):
                        r26.explore_configured(spec, path, workers=2, batch_timeout=deadline, nsteps=4, **options)
                    self.assertEqual(len(children), 2)
                    self.assertTrue(all(child.exitcode is not None and not child.is_alive() for child in children))
                    self.assertEqual({child.pid for child in mp.active_children()}, baseline)
                    if name == "abrupt":
                        self.assertIn(73, [child.exitcode for child in children])
                    committed = r26.open_configured_chain(spec, path, mode="blobs")
                    self.assertEqual(committed.iteration, 1)
                    np.testing.assert_array_equal(committed.get_chain(), reference.get_chain()[:1])
                    np.testing.assert_array_equal(committed.get_log_prob(), reference.get_log_prob()[:1])
                    np.testing.assert_array_equal(committed.get_blobs(), reference.get_blobs()[:1])
                    r26.explore_configured(spec, path, nsteps=3, restart=True, mode="blobs")
                    assert_chains_equal(r26.open_configured_chain(spec, path, mode="blobs"), reference)
