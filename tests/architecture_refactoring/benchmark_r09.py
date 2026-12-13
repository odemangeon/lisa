"""Measure the serial R09 proof with matched named EulerCam workloads."""

import argparse
from contextlib import chdir
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter_ns
from unittest.mock import patch

from .benchmark_legacy import THREADS, batches, timed


CASES = ("A", "B", "C")
BACKENDS = ("legacy", "configured")


def stage(case: str, directory: Path) -> tuple[Path, dict[str, str], tuple[dict, dict]]:
    """Stage hash-verified input files and two finite, distinct physical points.

    Returns the Python path, the observation hashes and the two named points.
    """
    from .euler_cam import FILES, _prepare_euler_cam, nominal_points
    from .euler_cam_independent import _prepare_independent, independent_points
    from .legacy_reference import HERE

    source = json.loads((HERE / "reference_inputs.json").read_text())["cases"]["wasp-151"]
    hashes = {name: source["data_sha256"][name] for name in FILES[:1 if case == "A" else 2]}
    prepare = _prepare_independent if case == "C" else _prepare_euler_cam
    path, _ = prepare(case, dict(source, data_sha256=hashes), directory)
    point = (independent_points() if case == "C" else nominal_points())["eccentric"]
    alternate = dict(point, b_tic=point["b_tic"] + 0.002, b_Rrat=point["b_Rrat"] + 0.006,
                     LC_EulerCam_inst0_jitter=point["LC_EulerCam_inst0_jitter"] + 0.0015)
    return path, hashes, (point, alternate)


def build(path: Path, backend: str) -> tuple[object, dict]:
    """Build the public backend's stages and retain execution/read samples.

    The legacy construction includes its normal diagnostic family and data
    rereads. Configured construction consumes observations from resolution.
    """
    from lisa import Posterior
    from lisa.posterior.core.dataset_and_instrument.dataset import Core_Dataset

    executions, reads = [], []
    original_execution = runpy.run_path
    original_read = Core_Dataset.load_dataset_content

    def execute(*args: object, **kwargs: object) -> dict:
        """Time each actual configuration script execution."""
        result, elapsed = timed(original_execution, *args, **kwargs)
        executions.append(elapsed)
        return result

    def read(instance: Core_Dataset, *args: object, **kwargs: object) -> object:
        """Time each observation parse without caching or replacing the reader."""
        result, elapsed = timed(original_read, instance, *args, **kwargs)
        reads.append(elapsed)
        return result

    with (patch("builtins.input", side_effect=AssertionError("Unexpected authoring prompt")),
          patch("runpy.run_path", side_effect=execute),
          patch.object(Core_Dataset, "load_dataset_content", new=read)):
        if backend == "legacy":
            engine = Posterior()
            _, resolve_ns = timed(engine.configure_posterior, str(path))
            reads_in_resolution = len(reads)
            _, build_ns = timed(engine.create_allfunctions)
        else:
            from lisa.posterior.core.configured_posterior import ConfiguredPosterior
            from lisa.posterior.core.resolve_run import resolve_run

            spec, resolve_ns = timed(resolve_run, path)
            reads_in_resolution = len(reads)
            engine, build_ns = timed(ConfiguredPosterior, spec)
    return engine, {"resolve_ns": resolve_ns, "build_ns": build_ns, "config_execution_ns": executions,
                    "observation_read_ns": {"resolution": reads[:reads_in_resolution],
                                            "build": reads[reads_in_resolution:]}}


def cold_sample(case: str, backend: str) -> dict:
    """Measure package import and first scalar evaluation in a new interpreter."""
    began = perf_counter_ns()
    from lisa import Posterior
    import_ns = perf_counter_ns() - began
    began = perf_counter_ns()
    if backend == "configured":
        from lisa.posterior.core.configured_posterior import ConfiguredPosterior
        from lisa.posterior.core.resolve_run import resolve_run
    backend_import_ns = perf_counter_ns() - began
    from loguru import logger
    import numpy as np

    logger.remove()
    with TemporaryDirectory(prefix="lisa-r09-cold-") as directory, chdir(directory):
        (path, _, points), fixture_ns = timed(stage, case, Path.cwd())
        engine, samples = build(path, backend)
        if isinstance(engine, Posterior):
            entry = engine.lnposteriors.dataset_db["all"]
            callback, names = entry.function, entry.param_model_names_list
        else:
            callback, names = engine, engine.layout.names
        theta = np.array([points[0][name] for name in names])
        first, first_ns = timed(callback, theta)
        if not np.isfinite(first):
            raise ValueError(f"{case}/{backend}: nonfinite first posterior {first}")
    return dict(samples, package_import_ns=import_ns, backend_import_ns=backend_import_ns,
                fixture_staging_ns=fixture_ns, first_scalar_ns=first_ns, first_scalar=first)


def noise_controls(spec: object, candidate: object, vectors: tuple, seconds: float, count: int) -> dict:
    """Time a two-by-two variance calculation on frozen model predictions.

    Both axes vary independently: precompute quoted variance or square the
    quoted errors at evaluation, and score with variance or its square root.
    No model calls, parameter projections, or legacy group wrappers are timed.
    """
    from itertools import product
    from math import isfinite, pi

    import numpy as np

    from .benchmark_configured_transit import alternating

    controls = []
    means = [candidate.predict(theta) for theta in vectors]
    for index, (dataset, visit) in enumerate(zip(spec.datasets, candidate._visits, strict=True)):
        columns = {column.name: column.values for column in dataset.columns}
        errors = columns[dataset.uncertainty_column]
        pairs = tuple((rows[index].mean, float(visit.jitter.physical_values(visit.jitter.project(theta))[0]))
                      for rows, theta in zip(means, vectors, strict=True))
        controls.append((visit.gaussian, errors, np.square(errors), pairs))

    def make_score(precompute: bool, use_variance: bool) -> object:
        """Bind one arithmetic variant to the same observations and inputs."""
        def score(point_index: int) -> float:
            """Return the summed normalized log likelihood in natural logs."""
            terms = []
            for gaussian, errors, quoted, pairs in controls:
                mean, jitter = pairs[point_index]
                with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                    variance = (quoted if precompute else errors**2) + jitter * jitter
                    residual = gaussian.flux - mean
                    if use_variance:
                        term = -0.5 * np.sum(residual**2 / variance + np.log((2.0 * pi) * variance))
                    else:
                        sigma = np.sqrt(variance)
                        term = -0.5 * np.sum((residual / sigma)**2 + np.log((2.0 * pi) * sigma**2))
                terms.append(float(term) if isfinite(term) else -np.inf)
            return sum(terms)
        return score

    expected = [sum(gaussian(*pairs[index]) for gaussian, _, _, pairs in controls) for index in (0, 1)]
    report = {}
    for precompute, use_variance in product((False, True), repeat=2):
        score = make_score(precompute, use_variance)
        np.testing.assert_allclose([score(0), score(1)], expected, rtol=1e-12, atol=1e-10)
        label = f"{'precomputed' if precompute else 'recomputed'}_{'variance' if use_variance else 'sigma'}"
        report[label] = batches(alternating(score, (0, 1)), seconds, count)
    return report


def hot_sample(case: str, seconds: float, count: int, repeat: int, builds: int) -> dict:
    """Time model and density callbacks with matched prepacked sampler inputs.

    Each backend receives its own published joint order. Legacy suboperations
    use a gather when their own order/subset differs from the sampler order.
    Full posterior calls include only mapping actually needed by each backend.
    """
    from loguru import logger
    import numpy as np

    from lisa.posterior.core.resolve_run import resolve_run
    from .benchmark_configured_transit import alternating
    from .comparison import Tolerance
    from .legacy_reference import environment

    logger.remove()
    with TemporaryDirectory(prefix="lisa-r09-hot-") as directory, chdir(directory):
        path, hashes, points = stage(case, Path.cwd())
        engines = {}
        build_samples = {backend: [] for backend in BACKENDS}
        for index in range(builds):
            for backend in BACKENDS if (repeat + index) % 2 == 0 else BACKENDS[::-1]:
                engine, stage_samples = build(path, backend)
                build_samples[backend].append(stage_samples)
                engines[backend] = engine
        legacy, candidate = (engines[name] for name in BACKENDS)
        scalar = legacy.lnposteriors.dataset_db["all"]
        legacy.create_lnposteriors(with_blobs=True)
        blob = legacy.lnposteriors.dataset_db["all"]
        entries = {"model": legacy.datasimulators.dataset_db["all"],
                   "prior": legacy.lnpriors.dataset_db["all"],
                   "likelihood": legacy.lnlikelihoods.dataset_db["all"], "scalar": scalar, "blob": blob}
        names = tuple(scalar.param_model_names_list)
        assert set(names) == set(candidate.layout.names) == points[0].keys()
        global_vectors = {backend: tuple(np.array([point[name] for name in order]) for point in points)
                          for backend, order in zip(BACKENDS, (names, candidate.layout.names), strict=True)}
        gathers = {name: np.array([names.index(param) for param in entry.param_model_names_list], dtype=np.intp)
                   for name, entry in entries.items() if tuple(entry.param_model_names_list) != names}

        def global_entry(name: str) -> object:
            """Bind a legacy callback that accepts its native joint theta order."""
            function = entries[name].function
            if name not in gathers:
                return function
            slots = gathers[name]
            return lambda theta: function(theta[slots])

        def legacy_projection(theta: np.ndarray) -> tuple:
            """Measure the external suboperation gathers, when needed."""
            return tuple(theta[slots] for slots in gathers.values())

        bindings = tuple(binding for visit in candidate._visits
                         for binding in (visit.transit.projection, visit.baseline, visit.jitter))

        def projection(theta: np.ndarray) -> tuple:
            """Gather and expand the actual configured model and noise bindings."""
            return tuple(binding.physical_values(binding.project(theta)) for binding in bindings)

        def model(theta: np.ndarray) -> tuple:
            """Return each composed scientific mean through the actual scoring path."""
            return tuple(visit.compose(theta, visit.evaluate_transit(theta)) for visit in candidate._visits)

        configured = {"model": model, "prior": candidate.log_prior, "likelihood": candidate.log_likelihood,
                      "scalar": candidate, "blob": candidate.with_blobs}
        for name, callback in configured.items():
            evaluate_legacy = global_entry(name)
            for old, new in zip(*global_vectors.values(), strict=True):
                expected = evaluate_legacy(old)
                if name == "model":
                    rtol, atol = Tolerance.MODEL.value
                    if not entries[name].multi_output:
                        expected = (expected,)
                    for mean, target in zip(callback(new), expected, strict=True):
                        np.testing.assert_allclose(mean, target, rtol=rtol, atol=atol)
                else:
                    rtol, atol = Tolerance.PRIOR_OR_GAUSSIAN.value
                    np.testing.assert_allclose(callback(new), expected, rtol=rtol, atol=atol)

        workloads = [(name, (("legacy", global_entry(name)), ("configured", configured[name])))
                     for name in entries]
        workloads.append(("projection", (("legacy", legacy_projection), ("configured", projection))))
        results = {}
        for regime in (("repeat", "alternate") if repeat % 2 == 0 else ("alternate", "repeat")):
            results[regime] = {}
            for name, pair in workloads:
                for backend, callback in pair if repeat % 2 == 0 else pair[::-1]:
                    vectors = global_vectors[backend]
                    if regime == "repeat":
                        vectors = (vectors[0], vectors[0])
                    results[regime][f"{backend}_{name}"] = batches(alternating(callback, vectors), seconds, count)

        spec = resolve_run(path)
        controls = noise_controls(spec, candidate, global_vectors["configured"], seconds, count)
        conditions = environment()
        if conditions["versions"]["pandas"] != "2.3.3":
            raise RuntimeError("The serial reference timings require pandas 2.3.3.")
        return {"environment": conditions, "hot": results, "noise_controls": controls, "warm_builds": build_samples,
                "named_points": points, "input_sha256": hashes, "orders": {"legacy": names,
                "configured": candidate.layout.names}, "legacy_external_gathers": sorted(gathers),
                "rows": [len(dataset.columns[0].values) for dataset in spec.datasets]}


def model_profile(case: str, seconds: float, count: int) -> dict:
    """Isolate the repeated-vector model and prior costs for the two-visit cases.

    The configured model ablation bypasses only the transit gather and
    physical expansion. Native geometry, flux and dataset composition still
    execute. The unchecked prior control skips global vector validation.
    """
    from loguru import logger
    import numpy as np

    logger.remove()
    with TemporaryDirectory(prefix="lisa-r09-profile-") as directory, chdir(directory):
        path, _, points = stage(case, Path.cwd())
        point = points[0]
        legacy, _ = build(path, "legacy")
        candidate, _ = build(path, "configured")
        legacy_model = legacy.datasimulators.dataset_db["all"]
        legacy_prior = legacy.lnpriors.dataset_db["all"]
        legacy_names = legacy.lnposteriors.dataset_db["all"].param_model_names_list
        legacy_theta = np.array([point[name] for name in legacy_names])
        indices = np.array([legacy_names.index(name) for name in legacy_model.param_model_names_list])
        theta = np.array([point[name] for name in candidate.layout.names])
        physical = tuple(visit.transit.projection.physical_values(visit.transit.projection.project(theta))
                         for visit in candidate._visits)

        def standard_model() -> tuple:
            """Produce the ordinary configured model on the fixed global theta."""
            return tuple(visit.compose(theta, visit.evaluate_transit(theta)) for visit in candidate._visits)

        def preexpanded_model() -> tuple:
            """Use fixed transit inputs and the same configured native and baseline path."""
            return tuple(visit.compose(theta, visit.transit._evaluate_physical(values))
                         for visit, values in zip(candidate._visits, physical, strict=True))

        for standard, preexpanded, old in zip(standard_model(), preexpanded_model(),
                                               legacy_model.function(legacy_theta[indices]), strict=True):
            np.testing.assert_array_equal(standard, preexpanded)
            np.testing.assert_allclose(standard, old, rtol=1e-11, atol=1e-12)
        assert candidate.log_prior(theta) == candidate.prior._evaluate(theta)
        workloads = (
            ("legacy_model", lambda: legacy_model.function(legacy_theta[indices])),
            ("configured_model", standard_model),
            ("configured_preexpanded_transit", preexpanded_model),
            ("legacy_prior", lambda: legacy_prior.function(legacy_theta)),
            ("configured_prior", lambda: candidate.log_prior(theta)),
            ("configured_unchecked_prior", lambda: candidate.prior._evaluate(theta)),
        )
        assert tuple(legacy_names) == tuple(legacy_prior.param_model_names_list)
        return {name: batches(callback, seconds, count) for name, callback in workloads}


def main() -> None:
    """Run isolated startup samples and calibrated in-process serial timings."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--init-repeats", type=int, default=5)
    parser.add_argument("--hot-repeats", type=int, default=2)
    parser.add_argument("--batches", type=int, default=7)
    parser.add_argument("--batch-seconds", type=float, default=0.1)
    parser.add_argument("--cold", nargs=2, metavar=("CASE", "BACKEND"), help=argparse.SUPPRESS)
    parser.add_argument("--hot", nargs=2, metavar=("CASE", "REPEAT"), help=argparse.SUPPRESS)
    parser.add_argument("--model-profile", choices=("B", "C"), help="Isolate repeated-vector model and prior costs.")
    parser.add_argument("--case", choices=CASES, action="append")
    args = parser.parse_args()
    if min(args.init_repeats, args.hot_repeats, args.batches, args.batch_seconds) <= 0:
        parser.error("Repeat counts and batch duration must be positive.")
    if args.cold:
        print(json.dumps(cold_sample(*args.cold), allow_nan=False))
        return
    if args.hot:
        case, repeat = args.hot
        print(json.dumps(hot_sample(case, args.batch_seconds, args.batches, int(repeat), args.init_repeats),
                         allow_nan=False))
        return

    os.environ.update(dict.fromkeys(THREADS, "1"))
    os.environ.update(PYTHONHASHSEED="77", LOGURU_LEVEL="WARNING")
    if args.model_profile:
        print(json.dumps(model_profile(args.model_profile, args.batch_seconds, args.batches),
                         allow_nan=False, indent=2))
        return
    command = [sys.executable, "-m", __spec__.name, "--init-repeats", str(args.init_repeats),
               "--batch-seconds", str(args.batch_seconds),
               "--batches", str(args.batches)]
    bare = [timed(subprocess.run, [sys.executable, "-c", "pass"], check=True)[1]
            for _ in range(args.init_repeats)]
    cases = {}
    for case in args.case or CASES:
        cold = {backend: [] for backend in BACKENDS}
        for index in range(args.init_repeats):
            for backend in BACKENDS if index % 2 == 0 else BACKENDS[::-1]:
                result, parent_wall_ns = timed(subprocess.check_output, [*command, "--cold", case, backend])
                cold[backend].append(dict(json.loads(result), parent_wall_ns=parent_wall_ns))
        for old, new in zip(*cold.values(), strict=True):
            if abs(old["first_scalar"] - new["first_scalar"]) > 1e-10 + 1e-12 * abs(old["first_scalar"]):
                raise ValueError(f"{case}: cold scalar results differ")
        hot = [json.loads(subprocess.check_output([*command, "--hot", case, str(index)]))
               for index in range(args.hot_repeats)]
        cases[case] = {"cold": cold, "hot_runs": hot}
    print(json.dumps({"bare_interpreter_ns": bare, "settings": vars(args), "cases": cases},
                     allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
