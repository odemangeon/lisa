"""Measure legacy fixture construction, bound evaluation and spawn controls.

Run this module with the R01 interpreter. The parent starts fresh interpreters
for initialization samples and runs a one-worker, non-scientific spawn control.
The JSON report keeps raw wall-clock samples. All model calls stay in-process.
"""

import argparse
from collections.abc import Callable
from contextlib import chdir
from importlib.machinery import EXTENSION_SUFFIXES
import json
from multiprocessing import get_context
from multiprocessing.reduction import ForkingPickler
from operator import pos
import os
from pathlib import Path
import pickle
import platform
import resource
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter_ns
from timeit import Timer
from unittest.mock import patch


CASES = ("euler-cam-1", "euler-cam-2", "helios", "wasp-151")
THREADS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
           "MKL_NUM_THREADS", "NUMBA_NUM_THREADS")


def timed(function: Callable, *args: object, **kwargs: object) -> tuple[object, int]:
    """Return a callable's result and one elapsed wall-time sample in ns."""
    start = perf_counter_ns()
    result = function(*args, **kwargs)
    return result, perf_counter_ns() - start


def batches(function: Callable[[], object], seconds: float, count: int) -> dict:
    """Warm a bound callback and collect calibrated batch durations in ns.

    Each batch uses the same iteration count. Timeit temporarily disables
    cyclic GC. The timeit loop and callback dispatch are part of the sample.
    """
    timer = Timer(function)
    loops = 8
    while timer.timeit(loops) < seconds:
        loops *= 2
    return {"iterations": loops, "elapsed_ns": [round(timer.timeit(loops) * 1e9) for _ in range(count)]}


def case_sample(case: str, seconds: float, count: int, hot: bool) -> dict:
    """Measure one fresh build and optionally its bound float64 evaluators.

    Initialization includes normal configuration parsing and data access.
    Public ingestion is also measured as an explicit diagnostic read. The
    scientific build can reread data, so its I/O appears in the stage totals.
    Scopes patch only this process and are restored before hot-path timing.
    """
    started = perf_counter_ns()
    from loguru import logger
    import numpy as np
    import pandas as pd
    from radvel import kepler

    from lisa import Posterior
    from lisa.posterior.core.config_file import ConfigFile
    from lisa.posterior.core.dataset_and_instrument.dataset import Core_Dataset

    from .euler_cam import FILES, _prepare_euler_cam, nominal_points
    from .legacy_reference import HERE, check_ingestion, environment, prepare_config

    stages = {"imports": perf_counter_ns() - started}
    logger.remove()
    if pd.__version__ != "2.3.3":
        raise RuntimeError(f"Use the qualified pandas 2.3.3 reference, found {pd.__version__}")
    inputs = json.loads((HERE / "reference_inputs.json").read_text())["cases"]
    prepare = prepare_config
    if case.startswith("euler-cam-"):
        source = inputs["wasp-151"]
        visits = int(case[-1])
        fixture = dict(source, data_sha256={name: source["data_sha256"][name] for name in FILES[:visits]})
        point = nominal_points()["eccentric"]
        prepare = _prepare_euler_cam
    else:
        fixture = inputs[case]
        point = fixture["named_vector"]

    config_reads = []
    dataset_reads = []
    original_config = ConfigFile._read_configfile
    original_data = Core_Dataset.load_dataset_content

    def read_config(instance: ConfigFile, *args: object, **kwargs: object) -> dict:
        """Measure each original config execution, retaining its full result."""
        result, elapsed = timed(original_config, instance, *args, **kwargs)
        config_reads.append(elapsed)
        return result

    def read_dataset(instance: Core_Dataset, *args: object, **kwargs: object) -> pd.DataFrame:
        """Measure original table parsing without installing a dataset cache."""
        result, elapsed = timed(original_data, instance, *args, **kwargs)
        dataset_reads.append(elapsed)
        return result

    with TemporaryDirectory(prefix="lisa-r04-") as directory, chdir(directory):
        (configuration, options), stages["fixture_staging"] = timed(prepare, case, fixture, Path(directory).resolve())
        original = configuration.read_bytes()
        with (
            patch("builtins.input", side_effect=RuntimeError("Benchmark configuration attempted to prompt")),
            patch.object(ConfigFile, "_read_configfile", read_config),
            patch.object(Core_Dataset, "load_dataset_content", read_dataset),
        ):
            posterior = Posterior()
            _, stages["configure"] = timed(posterior.configure_posterior, str(configuration))
            on_configure = len(dataset_reads)
            ingestion, stages["public_ingestion"] = timed(check_ingestion, posterior, fixture["data_sha256"])
            on_ingestion = len(dataset_reads)
            for name, build in (
                ("build_models", posterior.create_datasimulators),
                ("build_likelihoods", posterior.create_lnlikelihoods),
                ("build_priors", posterior.create_lnpriors),
                ("build_posteriors", posterior.create_lnposteriors),
            ):
                options_for_build = {"with_blobs": True} if name == "build_posteriors" else {}
                _, stages[name] = timed(build, **options_for_build)
        if configuration.read_bytes() != original:
            raise ValueError("LISA modified the staged configuration")

        entries = {
            "model": posterior.datasimulators.dataset_db["all"],
            "prior": posterior.lnpriors.dataset_db["all"],
            "likelihood": posterior.lnlikelihoods.dataset_db["all"],
            "posterior": posterior.lnposteriors.dataset_db["all"],
        }
        names = entries["posterior"].param_model_names_list
        if set(names) != point.keys() or len(names) != len(point):
            raise ValueError(f"{case}: fixture and posterior coordinates differ")
        theta = np.array([point[name] for name in names])
        first, stages["first_posterior"] = timed(entries["posterior"].function, theta)
        if not np.all(np.isfinite(first)):
            raise ValueError(f"{case}: invalid benchmark point {first}")

        sample = {
            "startup_ns": stages, "config_read_ns": config_reads,
            "dataset_read_ns": {
                "configure": dataset_reads[:on_configure],
                "public_check": dataset_reads[on_configure:on_ingestion],
                "function_build": dataset_reads[on_ingestion:],
            },
            "peak_rss_native": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        }
        if not hot:
            return sample

        second = dict(point)
        varying = "RV_A" if "RV_A" in point else "LC_EulerCam_inst0_jitter"
        second[varying] *= 0.9
        alternate = np.array([second[name] for name in names])
        projections = [np.array([names.index(name) for name in entry.param_model_names_list], dtype=int)
                       for entry in entries.values()]

        def project() -> tuple:
            """Gather four local vectors via precomputed positional indices."""
            return theta[projections[0]], theta[projections[1]], theta[projections[2]], theta[projections[3]]

        def bind(entry: object, indices: np.ndarray) -> Callable[[], object]:
            """Prebind both local vectors, then alternate them without data loading."""
            evaluate = entry.function
            vectors = theta[indices], alternate[indices]
            second_result = evaluate(vectors[1])
            if entry is entries["posterior"] and not np.all(np.isfinite(second_result)):
                raise ValueError(f"{case}: invalid second point {second_result}")
            index = 0

            def call() -> object:
                """Evaluate the next bound vector in a two-point cycle."""
                nonlocal index
                index ^= 1
                return evaluate(vectors[index])

            return call

        try:
            ForkingPickler.dumps(entries["posterior"].function)
        except (AttributeError, TypeError, pickle.PicklingError) as error:
            serialization = {"error_type": type(error).__name__, "message": str(error)}
        else:
            serialization = {"status": "serialized"}
        workloads = {name: bind(entry, indices) for (name, entry), indices in zip(entries.items(), projections)}
        workloads["four_projections"] = project
        sample["hot"] = {name: batches(fn, seconds, count) for name, fn in workloads.items()}
        sample["metadata"] = {
            "environment": environment(), "datasets": ingestion, "data_sha256": fixture["data_sha256"],
            "dimension": len(names), "ordered_parameters": names, "named_points": [point, second],
            "first_blobs": first, "radvel_compiled": kepler.cext,
            "radvel_extension_files": sorted(p.name for p in Path(kepler.__file__).parent.glob("_kepler*.so")),
            "extension_suffixes": EXTENSION_SUFFIXES,
            "components": {key: options[key] for key in ("transit_model", "keplerian_rv_model",
                            "polynomial_model_LC", "polynomial_model_RV", "d_noise_model_def", "GP1D_models")
                           if key in options},
            "legacy_posterior_pickle": serialization,
        }
        return sample


def control(rows: int, dimension: int, seconds: float, count: int) -> dict:
    """Measure one-worker spawn startup and map round trips without science.

    A read-only bytes payload represents three float64 arrays per row. The
    built-in initializer counts its bytes. Maps send a 32-vector batch of
    float64 values and return equally sized vectors using operator.pos.
    """
    import numpy as np

    payload = bytes(3 * rows * 8)
    vector = np.arange(dimension, dtype=np.float64)
    vectors = [vector.copy() for _ in range(32)]
    pickles = {}
    for name, obj in (("initializer", payload), ("vector", vector), ("scalar", 1.0), ("blobs", (1.0, 2.0, 3.0))):
        pickles[name] = {
            "bytes": len(ForkingPickler.dumps(obj)),
            "dump": batches(lambda obj=obj: ForkingPickler.dumps(obj), seconds, count),
        }
    context = get_context("spawn")
    startup, steady = [], []
    for _ in range(count):
        start = perf_counter_ns()
        pool = context.Pool(1, initializer=len, initargs=(payload,))
        try:
            first = pool.map(pos, [vector])
            startup.append(perf_counter_ns() - start)
            np.testing.assert_array_equal(first[0], vector)
            if not steady:
                steady = batches(lambda: pool.map(pos, vectors), seconds, count)
        finally:
            pool.close()
            pool.join()
    return {"rows": rows, "dimension": dimension, "batch_vectors": 32, "pickle": pickles,
            "startup_through_first_map_ns": startup, "steady_map": steady}


def main() -> None:
    """Run the benchmark CLI and write a machine-readable report to stdout."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASES, action="append")
    parser.add_argument("--init-repeats", type=int, default=5)
    parser.add_argument("--batches", type=int, default=7)
    parser.add_argument("--batch-seconds", type=float, default=0.1)
    parser.add_argument("--hardware", help="Record a hardware description in the report")
    parser.add_argument("--child", choices=CASES, help=argparse.SUPPRESS)
    parser.add_argument("--hot", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if min(args.init_repeats, args.batches, args.batch_seconds) <= 0:
        parser.error("repeat counts and batch duration must be positive")
    if args.child:
        print(json.dumps(case_sample(args.child, args.batch_seconds, args.batches, args.hot), allow_nan=False))
        return

    os.environ.update(dict.fromkeys(THREADS, "1"))
    os.environ["PYTHONHASHSEED"] = "77"
    os.environ["LOGURU_LEVEL"] = "WARNING"
    reports = {}
    for case in args.case or CASES:
        samples = []
        for index in range(args.init_repeats):
            command = [sys.executable, "-m", __spec__.name, "--child", case,
                       "--batch-seconds", str(args.batch_seconds), "--batches", str(args.batches)]
            if index == 0:
                command.append("--hot")
            samples.append(json.loads(subprocess.check_output(command)))
        reports[case] = samples
    print(json.dumps({
        "platform": platform.platform(), "logical_cpus": os.cpu_count(), "hardware": args.hardware,
        "settings": {"init_repeats": args.init_repeats, "batches": args.batches, "min_batch_seconds": args.batch_seconds},
        "cases": reports, "spawn_control": control(1701, 37, args.batch_seconds, args.batches),
    }, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
