"""Qualify configured walker placement and its serial, spawn and restart paths."""

import json
import multiprocessing as mp
from pathlib import Path
import runpy
import subprocess
import sys
import unittest
from unittest.mock import patch

from emcee import EnsembleSampler
from emcee.moves import StretchMove
import numpy as np

from lisa.emcee_tools import configured_exploration
from lisa.emcee_tools.configured_initialization import initialize_walkers
from lisa.posterior.core.configured_posterior import ConfiguredPosterior

from .test_configured_emcee import (
    CASES,
    DRIVER,
    SAMPLER_SEED,
    assert_chains_equal,
    assert_state_equal,
    fixture,
    moves,
)


INIT_SEED = 2603
OVERRIDES = {"b_tic": {"mu": 57741.04, "sigma": 0.001},
             "LC_EulerCam_inst0_jitter": {"mu": 0.014, "sigma": 0.0004}}


def rng() -> np.random.Generator:
    """Return a fresh generator at the qualified initialization seed."""
    return np.random.default_rng(INIT_SEED)


class ConfiguredInitializationTests(unittest.TestCase):
    """Check full candidate acceptance and the emcee ensemble requirements."""

    def test_seeded_prior_and_gaussian_initialization(self) -> None:
        """Check each layout with prior-only and ordered named Gaussian proposals."""
        for case in CASES:
            with self.subTest(case=case), fixture(case) as (_, _, spec, explicit, names):
                engine = ConfiguredPosterior(spec)
                count = len(explicit)
                prior = initialize_walkers(engine, nwalkers=count, rng=rng())
                gaussian = initialize_walkers(engine, nwalkers=count, rng=rng(), overrides=OVERRIDES, mode="blobs")
                permuted = initialize_walkers(engine, nwalkers=count, rng=rng(),
                                              overrides=dict(reversed(tuple(OVERRIDES.items()))), mode="blobs")
                self.assertEqual(gaussian.coords.shape, explicit.shape)
                self.assertEqual(gaussian.coords.dtype, np.dtype("float64"))
                np.testing.assert_array_equal(gaussian.coords, permuted.coords)
                np.testing.assert_array_equal(gaussian.log_prob, permuted.log_prob)
                np.testing.assert_array_equal(gaussian.blobs, permuted.blobs)
                self.assertIsNone(gaussian.random_state)
                self.assertIsNone(prior.blobs)
                raw = engine.prior.sample(rng(), count)
                # With this seed all prior rows already satisfy the EulerCam model.
                np.testing.assert_array_equal(prior.coords, raw)
                unchanged = [slot for slot, name in enumerate(names) if name not in OVERRIDES]
                np.testing.assert_array_equal(prior.coords[:, unchanged], gaussian.coords[:, unchanged])
                for name, normal in OVERRIDES.items():
                    slot = names.index(name)
                    values = gaussian.coords[:, slot]
                    self.assertTrue(np.all(np.abs(values - normal["mu"]) < 5 * normal["sigma"]))
                    self.assertGreater(float(values.std()), 0.4 * normal["sigma"])
                    self.assertGreater(float(prior.coords[:, slot].std()), 10 * normal["sigma"])
                expected = np.array([engine.with_blobs(theta) for theta in gaussian.coords])
                np.testing.assert_array_equal(gaussian.log_prob, expected[:, 0])
                np.testing.assert_array_equal(gaussian.blobs["log_likelihood"], expected[:, 1])
                np.testing.assert_array_equal(gaussian.blobs["log_prior"], expected[:, 2])

    def test_reject_and_redraw_complete_vectors(self) -> None:
        """Reject invalid coordinates, prior and model using real configured scores."""
        with fixture("A") as (_, _, spec, explicit, names):
            engine = ConfiguredPosterior(spec)
            bad = explicit.copy()
            bad[0, names.index("b_Rrat")] = -1.0
            bad[1, names.index("A_rho")] = 0.0001
            bad[2, names.index("b_tic")] = np.inf
            bad[3, [names.index("b_ecosw"), names.index("b_esinw")]] = 0.9
            self.assertTrue(np.isfinite(engine.log_prior(bad[1])))
            self.assertTrue(np.isfinite(engine.log_prior(bad[3])))
            with patch.object(engine.prior, "sample", side_effect=[bad, explicit[:4]]) as draw:
                state = initialize_walkers(engine, nwalkers=len(explicit), rng=rng(), max_attempts=len(explicit) + 4)
            np.testing.assert_array_equal(state.coords, np.concatenate((explicit[4:], explicit[:4])))
            self.assertEqual([call.args[1] for call in draw.call_args_list], [len(explicit), 4])
            with patch.object(engine.prior, "sample", return_value=bad):
                with self.assertRaisesRegex(ValueError, "accepted 18/22.*22 attempted draws.*"
                                                        "coordinates: 1.*prior: 1.*posterior: 2"):
                    initialize_walkers(engine, nwalkers=len(explicit), rng=rng(), max_attempts=len(explicit))

    def test_real_override_budget_and_rank_failures(self) -> None:
        """Bound unsuccessful proposals and reject an accepted but degenerate ensemble."""
        with fixture("A") as (_, _, spec, explicit, _):
            engine = ConfiguredPosterior(spec)
            nwalkers = len(explicit)
            for name, mu, sigma, category in (("b_Rrat", -1.0, 0.001, "prior"),
                                              ("A_rho", 0.0001, 0.000001, "posterior")):
                with self.subTest(name=name), self.assertRaisesRegex(
                    ValueError, f"max_attempts=30.*accepted 0/{nwalkers}.*30 attempted draws.*{category}: 30"
                ):
                    initialize_walkers(engine, nwalkers=nwalkers, rng=rng(), max_attempts=30,
                                       overrides={name: {"mu": mu, "sigma": sigma}})
            degenerate = np.tile(explicit[0], (nwalkers, 1))
            with patch.object(engine.prior, "sample", return_value=degenerate):
                with self.assertRaisesRegex(ValueError, "accepted 22/22.*22 attempted draws.*independence"):
                    initialize_walkers(engine, nwalkers=nwalkers, rng=rng())

    def test_unexpected_evaluation_exceptions_propagate(self) -> None:
        """Propagate implementation and native errors without redrawing or wrapping them."""
        with fixture("A") as (_, _, spec, explicit, _):
            engine = ConfiguredPosterior(spec)
            native = engine._visits[0].transit._model
            for error in (ValueError("native input bug"), RuntimeError("native failure"), OSError("I/O failure")):
                with self.subTest(error=error), patch.object(native, "light_curve", side_effect=error) as call:
                    with self.assertRaises(type(error)) as raised:
                        initialize_walkers(engine, nwalkers=len(explicit), rng=rng())
                    self.assertIs(raised.exception, error)
                    call.assert_called_once()

    def test_invalid_requests_leave_rng_untouched(self) -> None:
        """Reject malformed distribution, identity, RNG, budget and move requests before drawing."""
        with fixture("B") as (_, _, spec, explicit, _):
            engine = ConfiguredPosterior(spec)
            count = len(explicit)
            normal = {"mu": 0.01, "sigma": 0.001}
            invalid = (
                ("Unknown.*'b'", dict(overrides={"b": normal})),
                ("alias.*inst0_jitter", dict(overrides={"LC_EulerCam_inst1_jitter": normal})),
                ("fixed", dict(overrides={"LC_EulerCam_inst0_contam": normal})),
                ("canonical free name", dict(overrides={1: normal})),
                ("must map", dict(overrides=[("b_Rrat", normal)])),
                ("exactly mu and sigma", dict(overrides={"b_Rrat": {"sigma": 1.0}})),
                ("finite mu.*sigma", dict(overrides={"b_Rrat": {"mu": 0.1, "sigma": 0.0}})),
                ("finite mu.*sigma", dict(overrides={"b_Rrat": {"mu": 0.1, "sigma": -1.0}})),
                ("finite mu.*sigma", dict(overrides={"b_Rrat": {"mu": False, "sigma": np.inf}})),
                ("finite mu.*sigma", dict(overrides={"b_Rrat": {"mu": np.nan, "sigma": 0.01}})),
                ("finite mu.*sigma", dict(overrides={"b_Rrat": {"mu": 10**400, "sigma": 1.0}})),
                ("nwalkers", dict(nwalkers=True)),
                ("nwalkers", dict(nwalkers=0)),
                ("nwalkers", dict(nwalkers=22.0)),
                ("twice", dict(nwalkers=count - 1)),
                ("splits", dict(moves=StretchMove(nsplits=count + 1))),
                ("max_attempts", dict(max_attempts=count - 1)),
                ("max_attempts", dict(max_attempts=100.0)),
                ("mode", dict(mode="unknown")),
            )
            generator = rng()
            before = generator.bit_generator.state
            for diagnostic, options in invalid:
                with self.subTest(diagnostic=diagnostic), self.assertRaisesRegex(ValueError, diagnostic):
                    initialize_walkers(engine, **(dict(nwalkers=count, rng=generator) | options))
            self.assertEqual(generator.bit_generator.state, before)
            with self.assertRaisesRegex(TypeError, "Generator"):
                initialize_walkers(engine, nwalkers=count, rng=np.random.RandomState(INIT_SEED))


class AutomaticExplorationTests(unittest.TestCase):
    """Exercise automatic placement through the real configured exploration entry."""

    def test_automatic_serial_spawn_and_explicit_agreement(self) -> None:
        """Compare every fixture in both modes, including cached initial scores and metadata."""
        original = EnsembleSampler.compute_log_prob
        for case in CASES:
            with fixture(case) as (root, _, spec, explicit, names):
                for mode, overrides in (("scalar", None), ("blobs", OVERRIDES)):
                    with self.subTest(case=case, mode=mode):
                        count = len(explicit)
                        initial = initialize_walkers(ConfiguredPosterior(spec), nwalkers=count, rng=rng(),
                                                     overrides=overrides, mode=mode, moves=moves())
                        serial_path = root / f"{mode}-auto-serial.h5"
                        spawn_path = root / f"{mode}-auto-spawn.h5"
                        explicit_path = root / f"{mode}-explicit.h5"

                        def proposals_only(sampler, coords):
                            """Require emcee to use the automatic state's evaluated initial positions."""
                            self.assertLess(len(coords), count)
                            return original(sampler, coords)

                        options = dict(nsteps=3, nwalkers=count, init_overrides=overrides,
                                       seed=SAMPLER_SEED, mode=mode)
                        with patch.object(EnsembleSampler, "compute_log_prob", new=proposals_only):
                            serial_state = configured_exploration.explore_configured(
                                spec, serial_path, **options, init_rng=rng(), moves=moves())
                            spawn_state = configured_exploration.explore_configured(
                                spec, spawn_path, **options, init_rng=rng(), moves=moves(),
                                workers=2, batch_timeout=15)
                        assert_state_equal(serial_state, spawn_state)
                        configured_exploration.explore_configured(
                            spec, explicit_path, nsteps=3, positions=initial.coords, parameter_names=names,
                            seed=SAMPLER_SEED, mode=mode, moves=moves())
                        backends = [configured_exploration.open_configured_chain(spec, path, mode=mode)
                                    for path in (serial_path, spawn_path, explicit_path)]
                        assert_chains_equal(backends[0], backends[1])
                        assert_chains_equal(backends[0], backends[2])
                        self.assertEqual(backends[0].get_chain().shape, (3, *explicit.shape))
                        metadata = [Path(f"{path}.parameters.json").read_bytes()
                                    for path in (serial_path, spawn_path, explicit_path)]
                        self.assertEqual(metadata[0], metadata[1])
                        self.assertEqual(metadata[0], metadata[2])
                        records = json.loads(metadata[0])["parameters"]
                        self.assertEqual([(p["name"], p["unit"]) for p in records],
                                         [(p.name, p.unit) for p in ConfiguredPosterior(spec).free_parameters])

    def test_guarded_cli_automatic_and_restart(self) -> None:
        """Start with two spawn workers via the CLI and resume in a fresh interpreter."""
        with fixture("B") as (root, config, spec, explicit, _):
            path, override_path = root / "automatic.h5", root / "overrides.json"
            override_path.write_text(json.dumps(OVERRIDES), encoding="utf-8")
            argv = [sys.executable, str(DRIVER), "--backend", "configured", "--config", str(config),
                    "--chain", str(path), "--mode", "blobs", "--workers", "2", "--batch-timeout", "15"]
            subprocess.run([*argv, "--steps", "2", "--walkers", str(len(explicit)), "--seed", str(SAMPLER_SEED),
                            "--init-seed", str(INIT_SEED), "--init-overrides", str(override_path),
                            "--init-max-attempts", "100"], check=True, capture_output=True, timeout=60)
            override_path.unlink()
            self.assertEqual(configured_exploration.open_configured_chain(spec, path, mode="blobs").iteration, 2)
            subprocess.run([*argv, "--steps", "3", "--restart"], check=True, capture_output=True, timeout=60)

            # The guarded driver uses its own established template move schedule.
            driver_moves = runpy.run_path(str(DRIVER))["moves"]
            reference = root / "continuous.h5"
            configured_exploration.explore_configured(
                spec, reference, nsteps=5, nwalkers=len(explicit), init_rng=rng(), init_overrides=OVERRIDES,
                seed=SAMPLER_SEED, mode="blobs", moves=driver_moves)
            assert_chains_equal(configured_exploration.open_configured_chain(spec, path, mode="blobs"),
                                configured_exploration.open_configured_chain(spec, reference, mode="blobs"))

    def test_initialization_failure_has_no_workers_or_file_changes(self) -> None:
        """Protect committed data and reject impossible placement before workers or file creation."""
        with fixture("A") as (root, _, spec, explicit, names):
            saved = root / "committed.h5"
            configured_exploration.explore_configured(spec, saved, nsteps=1, positions=explicit,
                                                      parameter_names=names, seed=SAMPLER_SEED)
            sidecar = Path(f"{saved}.parameters.json")
            original = saved.read_bytes(), sidecar.read_bytes()
            new = root / "failed.h5"
            options = dict(nsteps=1, nwalkers=len(explicit), init_rng=rng(), init_max_attempts=len(explicit),
                           init_overrides={"b_Rrat": {"mu": -1.0, "sigma": 0.001}}, workers=2)
            baseline = {child.pid for child in mp.active_children()}
            with patch.object(configured_exploration, "spawn_posterior_pool") as pool:
                with self.assertRaises(FileExistsError):
                    configured_exploration.explore_configured(spec, saved, **options)
                with self.assertRaisesRegex(ValueError, "accepted 0/22.*prior: 22"):
                    configured_exploration.explore_configured(spec, new, **options)
                pool.assert_not_called()
            self.assertEqual((saved.read_bytes(), sidecar.read_bytes()), original)
            self.assertFalse(new.exists())
            self.assertFalse(Path(f"{new}.parameters.json").exists())
            self.assertEqual({child.pid for child in mp.active_children()}, baseline)
            for extra in (dict(nwalkers=len(explicit)), dict(init_rng=rng()), dict(init_max_attempts=20)):
                with self.subTest(extra=extra), self.assertRaisesRegex(ValueError, "restart.*saved run"):
                    configured_exploration.explore_configured(spec, saved, nsteps=1, restart=True, **extra)
            with self.assertRaisesRegex(ValueError, "caller-owned init_rng"):
                configured_exploration.explore_configured(spec, new, nsteps=1, nwalkers=len(explicit))
            with self.assertRaisesRegex(ValueError, "Choose explicit positions"):
                configured_exploration.explore_configured(
                    spec, new, nsteps=1, positions=explicit, parameter_names=names, nwalkers=len(explicit), init_rng=rng())
            with patch.object(configured_exploration, "initialize_walkers") as initialize:
                configured_exploration.explore_configured(spec, saved, nsteps=1, restart=True)
                initialize.assert_not_called()
