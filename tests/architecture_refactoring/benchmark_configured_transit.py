"""Measure build and warmed primary transit costs at matched EulerCam points."""

import argparse
from collections.abc import Callable
import json

import numpy as np

from lisa import Posterior
from lisa.posterior.core.parameter_layout import FloatVector, ParameterLayout
from lisa.posterior.core.resolve_run import resolve_run
from lisa.posterior.exoplanet.model.gravgroup.configured_transit import build_transit

from .benchmark_legacy import batches, timed
from .comparison import Tolerance
from .euler_cam import nominal_points, open_euler_cam
from .legacy_reference import environment
from .transit_reference import observed_transit


def alternating(function: Callable[[FloatVector], FloatVector],
                vectors: tuple[FloatVector, FloatVector]) -> Callable[[], FloatVector]:
    """Bind and warm one numerical operation with two distinct inputs.

    Parameters
    ----------
    function : callable
        Bound mapping or transit computation with one float64 vector input.
    vectors : tuple of ndarray
        Prebuilt local, physical or global vectors for the operation.

    Returns
    -------
    callable
        No-argument callback alternating the two vectors. Dispatch is
        included in warm and timed calls for each implementation.
    """
    index = 0

    def call() -> FloatVector:
        """Evaluate the next vector in the alternating sequence."""
        nonlocal index
        index ^= 1
        return function(vectors[index])

    call()
    call()
    return call


def measure(posterior: Posterior, visit: int, seconds: float, count: int, builds: int) -> dict:
    """Compare local and composed execution after build on one EulerCam grid.

    Parameters
    ----------
    posterior : Posterior
        Staged legacy reference with the matching configuration and data.
    visit : int
        Position of the visit in RunSpec order.
    seconds, count : float, int
        Target batch duration in seconds and number of warmed samples.
    builds : int
        Number of repeated warm-process initialization samples.

    Returns
    -------
    dict
        Environment-independent dimensions, sampled inputs, initialization
        timings and raw batch durations in nanoseconds.
    """
    spec = resolve_run(posterior.config_file.path)
    layout = ParameterLayout(spec.parameters)
    dataset, definition = spec.datasets[visit], spec.transits[visit]
    build_ns = {"configured_from_resolved": [], "legacy_generated_family": []}
    for _ in range(builds):
        legacy, elapsed = timed(observed_transit, posterior, dataset.name)
        build_ns["legacy_generated_family"].append(elapsed)
        configured, elapsed = timed(build_transit, dataset, definition, layout)
        build_ns["configured_from_resolved"].append(elapsed)

    point = nominal_points()["eccentric"]
    alternate = dict(point, b_P=point["b_P"] + 0.0007, b_tic=point["b_tic"] + 0.003,
                     A_rho=point["A_rho"] + 0.08, b_Rrat=point["b_Rrat"] + 0.006,
                     A_LDNG_ldc2=point["A_LDNG_ldc2"] - 0.12)
    projection = configured.projection
    globals_ = tuple(np.array([value[name] for name in layout.names]) for value in (point, alternate))
    locals_ = tuple(projection.project(vector) for vector in globals_)
    physical = tuple(projection.physical_values(vector) for vector in locals_)
    legacy_slots = np.array([layout.names.index(name) for name in legacy.param_model_names_list])
    legacy_inputs = tuple(vector[legacy_slots] for vector in globals_)
    for local, reference in zip(locals_, legacy_inputs, strict=True):
        expected = legacy.function(reference)
        if not np.all(np.isfinite(expected)) or np.ptp(expected) < 1e-3:
            raise ValueError(f"{dataset.name}: a timed control does not sample a finite transit.")
        np.testing.assert_allclose(configured(local), expected,
                                   rtol=Tolerance.MODEL.value[0], atol=Tolerance.MODEL.value[1])

    def new_from_global(theta: FloatVector) -> FloatVector:
        """Gather the configured input and evaluate its transit."""
        return configured(projection.project(theta))

    def legacy_from_global(theta: FloatVector) -> FloatVector:
        """Gather a reference vector with precomputed indices and evaluate."""
        return legacy.function(theta[legacy_slots])

    workloads = {
        "configured_projection": (projection.project, globals_),
        "configured_physical_binding": (projection.physical_values, locals_),
        "configured_transform_and_transit": (configured._evaluate_physical, physical),
        "configured_from_local": (configured, locals_),
        "legacy_from_local": (legacy.function, legacy_inputs),
        "configured_from_global": (new_from_global, globals_),
        "legacy_from_global": (legacy_from_global, globals_),
    }
    # Keep the reference and candidate batches adjacent for matched workloads.
    samples = {name: batches(alternating(function, vectors), seconds, count)
               for name, (function, vectors) in workloads.items()}
    return {"dataset": dataset.name, "rows": configured.times.size, "global_size": len(layout.names),
            "configured_names": tuple(record.name for record in projection.free_parameters),
            "legacy_names": legacy.param_model_names_list, "points": [point, alternate],
            "build_ns": build_ns, "hot": samples}


def main() -> None:
    """Write initialization and warmed timing samples to standard output."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch-seconds", type=float, default=0.1)
    parser.add_argument("--batches", type=int, default=7)
    parser.add_argument("--builds", type=int, default=5)
    args = parser.parse_args()
    if args.batch_seconds <= 0 or min(args.batches, args.builds) < 1:
        parser.error("Batch duration and sample counts must be positive.")
    report = {}
    for label, visits, index in (("single_visit_0", 1, 0), ("shared_visit_1", 2, 1)):
        with open_euler_cam(visits) as (posterior, _, _):
            report[label] = measure(posterior, index, args.batch_seconds, args.batches, args.builds)
    print(json.dumps({"environment": environment(), "settings": vars(args), "cases": report}, indent=2))


if __name__ == "__main__":
    main()
