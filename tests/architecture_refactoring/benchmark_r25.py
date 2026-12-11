"""Measure resolved spawn startup, scientific mapping, and local transport."""

import argparse
import json
from multiprocessing.reduction import ForkingPickler
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter_ns
from unittest.mock import patch

from .benchmark_legacy import THREADS, batches, timed


def scalar_control(theta: object) -> float:
    """Return one scalar without scientific work for the transport control."""
    return 0.0


def blobs_control(theta: object) -> tuple[float, float, float]:
    """Return three scalars without scientific work for the transport control."""
    return 0.0, 0.0, 0.0


def wire_sizes(pool: object, evaluate: object, vectors: list) -> dict[str, list[int]]:
    """Capture actual pickled Pool message bodies, excluding pipe framing.

    The instrumentation is limited to a separate, untimed map. It observes
    the existing queue writer and reader in the parent and preserves bytes.
    """
    task_lengths, result_lengths = [], []
    capturing = False
    writer, reader = pool._inqueue._writer, pool._outqueue._reader
    send, receive = writer._send_bytes, reader._recv_bytes

    def send_counted(data: memoryview) -> None:
        """Measure the payload immediately before the pipe writes it."""
        if capturing:
            task_lengths.append(len(data))
        send(data)

    def receive_counted(*args: object, **kwargs: object) -> object:
        """Measure the original message body before result deserialization."""
        packet = receive(*args, **kwargs)
        if capturing:
            result_lengths.append(len(packet.getbuffer()))
        return packet

    with (patch.object(writer, "_send_bytes", new=send_counted),
          patch.object(reader, "_recv_bytes", new=receive_counted)):
        # Release the pending uninstrumented read before recording a batch.
        pool.map_async(evaluate, vectors[:1], chunksize=1).get(timeout=25)
        capturing = True
        try:
            pool.map_async(evaluate, vectors, chunksize=1).get(timeout=25)
        finally:
            capturing = False
    return {"task_bytes": task_lengths, "result_bytes": result_lengths}


def measure(case: str, mode: str, sizes: list[int], seconds: float, count: int) -> dict:
    """Time one configured two-worker pool and matched serial callbacks."""
    from loguru import logger

    from lisa.sampling import execution
    from .test_spawn_execution import staged_points, traced_initializer, worker_probe

    logger.remove()
    spec, (a, b, _, c, _) = staged_points(case)
    serial, preflight_ns = timed(execution.build_serial_evaluator, spec, mode=mode)
    control = scalar_control if mode == "scalar" else blobs_control
    context_type = type(execution.mp.get_context("spawn"))
    create_pool = context_type.Pool
    pool_creation_ns = []

    def measured_creation(context: object, *args: object, **kwargs: object) -> object:
        """Time the standard Pool constructor separately from readiness."""
        pool, elapsed = timed(create_pool, context, *args, **kwargs)
        pool_creation_ns.append(elapsed)
        return pool

    report = {}
    with (patch.object(execution, "_initialize_worker", new=traced_initializer),
          patch.object(context_type, "Pool", new=measured_creation)):
        start = perf_counter_ns()
        with execution.spawn_posterior_pool(spec, workers=2, mode=mode) as pool:
            ready_ns = perf_counter_ns() - start
            first, first_ns = timed(pool.map, execution.evaluate_theta, [a], 1)
            assert first == [serial(a)]
            probes = pool.map_async(worker_probe, [a, b] * 4, chunksize=1).get(timeout=25)
            workers = {pid: times for pid, _, times, _ in probes}
            assert len(workers) == 2 and all(len(times) == 1 for times in workers.values())
            assert [result for *_, result in probes] == list(map(serial, [a, b] * 4))
            for size in sizes:
                workload = [(a, b, c)[index % 3].copy() for index in range(size)]
                expected = list(map(serial, workload))
                assert pool.map(execution.evaluate_theta, workload, chunksize=1) == expected
                report[str(size)] = {
                    "serial": batches(lambda: list(map(serial, workload)), seconds, count),
                    "parallel": batches(lambda: pool.map(execution.evaluate_theta, workload, chunksize=1),
                                        seconds, count),
                    "transport_only": batches(lambda: pool.map(control, workload, chunksize=1), seconds, count),
                    "wire": wire_sizes(pool, execution.evaluate_theta, workload),
                }
                assert all(len(entry) == size for entry in report[str(size)]["wire"].values())
            shutdown_started = perf_counter_ns()
        shutdown_ns = perf_counter_ns() - shutdown_started
    return {
        "workers": 2, "pids": workers, "parent_preflight_ns": preflight_ns,
        "pool_creation_ns": pool_creation_ns[0], "pool_ready_ns": ready_ns,
        "first_map_one_vector_ns": first_ns, "shutdown_ns": shutdown_ns,
        "dimension": a.size, "observation_counts": [len(dataset.columns[0].values) for dataset in spec.datasets],
        "spec_pickle_bytes": len(ForkingPickler.dumps(spec)), "theta_pickle_bytes": len(ForkingPickler.dumps(a)),
        "result_pickle_bytes": len(ForkingPickler.dumps(first[0])), "batches": report,
    }


def main() -> None:
    """Launch controlled serial/spawn measurements and print the raw JSON."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument("--batches", type=int, default=5)
    parser.add_argument("--batch-seconds", type=float, default=0.03)
    parser.add_argument("--sizes", type=int, nargs="+", default=[1, 8, 32])
    args = parser.parse_args()
    if min(args.repeats, args.batches, args.batch_seconds, *args.sizes) <= 0:
        parser.error("Counts and duration must be positive.")
    os.environ.update(dict.fromkeys(THREADS, "1"))
    os.environ.update(PYTHONHASHSEED="77", LOGURU_LEVEL="WARNING")
    from .benchmark_r09 import CASES
    from .legacy_reference import environment

    script = ("from time import perf_counter_ns\nstart = perf_counter_ns()\n"
              "import lisa.sampling.execution\nprint(perf_counter_ns() - start)")
    import_ns = [int(subprocess.check_output([sys.executable, "-c", script])) for _ in range(3)]
    report = {case: {mode: [] for mode in ("scalar", "blobs")} for case in CASES}
    for repeat in range(args.repeats):
        for case in CASES if repeat % 2 == 0 else CASES[::-1]:
            for mode in report[case]:
                report[case][mode].append(measure(case, mode, args.sizes, args.batch_seconds, args.batches))
    print(json.dumps({"environment": environment(), "settings": vars(args),
                      "fresh_import_probe_ns": import_ns, "cases": report}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
