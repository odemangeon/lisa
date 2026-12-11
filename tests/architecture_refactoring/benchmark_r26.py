"""Measure short configured emcee explorations with the real local HDF5 backend."""

import argparse
from contextlib import chdir, contextmanager
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter_ns
from unittest.mock import patch

from .benchmark_legacy import THREADS, timed


def measure(case: str, mode: str, workers: int, nsteps: int) -> dict:
    """Collect parent timings for production resolution, pooling and emcee calls."""
    from emcee import EnsembleSampler
    from emcee.backends import HDFBackend
    from lisa.emcee_tools import configured_exploration as r26
    from lisa.posterior.core.resolve_run import resolve_run

    from .benchmark_r09 import stage
    from .test_configured_emcee import SAMPLER_SEED, explicit_positions, moves

    engine, new_backend, pool_context = r26.ConfiguredPosterior, r26._write_backend, r26.spawn_posterior_pool
    score, grow, save = EnsembleSampler.compute_log_prob, HDFBackend.grow, HDFBackend.save_step
    elapsed = {"full_emcee_map_ns": [], "save_step_ns": [], "step_end_ns": []}
    sizes = []

    def build(spec):
        """Measure the parent scientific construction."""
        result, elapsed["engine_ns"] = timed(engine, spec)
        return result

    @contextmanager
    def pool(*args, **kwargs):
        """Time R25 readiness and context shutdown without changing task dispatch."""
        start = perf_counter_ns()
        with pool_context(*args, **kwargs) as ready:
            elapsed["pool_ready_ns"] = perf_counter_ns() - start
            elapsed["worker_pids"] = [worker.pid for worker in ready._pool]
            yield ready
            shutdown = perf_counter_ns()
        elapsed["pool_shutdown_ns"] = perf_counter_ns() - shutdown

    def compute(sampler, coords):
        """Measure the actual emcee map and blob parsing for one input batch."""
        result, duration = timed(score, sampler, coords)
        elapsed["full_emcee_map_ns"].append(duration)
        sizes.append(len(coords))
        return result

    def initialize_files(*args, **kwargs):
        """Measure HDF5 initialization plus JSON sidecar creation."""
        _, elapsed["initialize_persistence_ns"] = timed(new_backend, *args, **kwargs)

    def allocate(backend, *args, **kwargs):
        """Measure HDF5 capacity reservation for the requested steps."""
        _, elapsed["grow_ns"] = timed(grow, backend, *args, **kwargs)
        elapsed["sampling_start_ns"] = perf_counter_ns()

    def commit(backend, *args, **kwargs):
        """Measure each emcee step commit and mark its completion."""
        _, duration = timed(save, backend, *args, **kwargs)
        elapsed["save_step_ns"].append(duration)
        elapsed["step_end_ns"].append(perf_counter_ns())

    with TemporaryDirectory(prefix="lisa-r26-timing-") as directory, chdir(directory):
        root = Path.cwd()
        config, _, (eccentric, _) = stage(case, root)
        spec, resolve_ns = timed(resolve_run, config)
        positions, names = explicit_positions(spec, eccentric)
        path = root / "benchmark.h5"
        deadline = 15 if workers else None
        with (patch.object(r26, "ConfiguredPosterior", new=build),
              patch.object(r26, "spawn_posterior_pool", new=pool),
              patch.object(r26, "_write_backend", new=initialize_files),
              patch.object(EnsembleSampler, "compute_log_prob", new=compute),
              patch.object(HDFBackend, "grow", new=allocate),
              patch.object(HDFBackend, "save_step", new=commit)):
            _, duration = timed(
                r26.explore_configured, spec, path, nsteps=nsteps, positions=positions, parameter_names=names,
                seed=SAMPLER_SEED, mode=mode, moves=moves(), workers=workers, batch_timeout=deadline,
            )
        assert HDFBackend(str(path)).iteration == nsteps
        assert sizes == [len(positions)] + [len(positions) // 2] * (2 * nsteps)
        endpoints = [elapsed.pop("sampling_start_ns"), *elapsed.pop("step_end_ns")]
        elapsed["iteration_ns"] = [right - left for left, right in zip(endpoints, endpoints[1:])]
        elapsed["initial_evaluation_ns"] = elapsed["full_emcee_map_ns"][0]
    return dict(elapsed, resolution_ns=resolve_ns, exploration_ns=duration, walkers=len(positions),
                dimensions=len(names), map_sizes=sizes, batch_timeout_seconds=deadline)


def main() -> None:
    """Run independent sample timings for A/B/C, both modes and both executors."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=12)
    parser.add_argument("--repeats", type=int, default=2)
    args = parser.parse_args()
    if args.steps < 2 or args.repeats < 1:
        parser.error("Use at least two steps and one repeat.")
    os.environ.update(dict.fromkeys(THREADS, "1"))
    os.environ.update(LOGURU_LEVEL="WARNING", PYTHONHASHSEED="77")
    from loguru import logger

    from .benchmark_r09 import CASES
    from .legacy_reference import environment

    logger.remove()
    report = {case: {mode: {execution: [] for execution in ("serial", "spawn")} for mode in ("scalar", "blobs")}
              for case in CASES}
    for repeat in range(args.repeats):
        for case in CASES if repeat % 2 == 0 else CASES[::-1]:
            for mode in report[case]:
                for workers in (0, 2) if repeat % 2 == 0 else (2, 0):
                    execution = "spawn" if workers else "serial"
                    report[case][mode][execution].append(measure(case, mode, workers, args.steps))
    print(json.dumps({"environment": environment(), "settings": vars(args),
                      "moves": [{"StretchMove": {"a": 1.8}, "weight": 0.7}, {"DEMove": {}, "weight": 0.3}],
                      "cases": report}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
