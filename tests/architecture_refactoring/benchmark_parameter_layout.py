"""Measure warmed R06 projection and physical-binding overhead on real layouts."""

import argparse
import json

import numpy as np
from numpy.typing import NDArray

from lisa.posterior.core.parameter_layout import ParameterProjection, ParameterLayout, bind_visits
from lisa.posterior.core.resolve_run import resolve_run

from .benchmark_legacy import batches
from .euler_cam import nominal_points, open_euler_cam
from .euler_cam_independent import independent_points, open_euler_cam_independent
from .legacy_reference import environment


def measure(projections: tuple[ParameterProjection, ...], theta: NDArray[np.float64],
            seconds: float, count: int) -> dict:
    """Time gathers and physical expansions for a prebuilt visit layout.

    Parameters
    ----------
    projections : tuple of ParameterProjection
        One precomputed mapping per visit.
    theta : ndarray, shape (global_size,), dtype float64
        Representative named point packed in global layout order.
    seconds : float
        Minimum target duration for calibration of each warmed callback.
    count : int
        Number of timed samples per callback.

    Returns
    -------
    dict
        Local dimensions and raw batch durations in nanoseconds.
        Each callback runs the indicated operation once per visit.
    """
    local = tuple(projection.project(theta) for projection in projections)
    pairs = tuple(zip(projections, local, strict=True))

    def gather() -> tuple[NDArray[np.float64], ...]:
        """Project the global vector once per visit."""
        return tuple(projection.project(theta) for projection in projections)

    def bind() -> tuple[NDArray[np.float64], ...]:
        """Expand pre-gathered inputs to required physical values per visit."""
        return tuple(projection.physical_values(vector) for projection, vector in pairs)

    def gather_and_bind() -> tuple[NDArray[np.float64], ...]:
        """Project and expand the global point once per visit."""
        return tuple(projection.physical_values(projection.project(theta)) for projection in projections)

    return {
        "global_free": theta.size,
        "visit_free": [len(projection.free_parameters) for projection in projections],
        "visit_physical": [len(projection.requirements) for projection in projections],
        "hot": {callback.__name__: batches(callback, seconds, count)
                for callback in (gather, bind, gather_and_bind)},
    }


def main() -> None:
    """Resolve A, B and C before timing and write a reproducible JSON report."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch-seconds", type=float, default=0.1)
    parser.add_argument("--batches", type=int, default=7)
    args = parser.parse_args()
    if args.batch_seconds <= 0 or args.batches < 1:
        parser.error("Batch duration and count must be positive.")
    nominal = nominal_points()["eccentric"]
    cases = (
        ("single", open_euler_cam(1), nominal),
        ("shared", open_euler_cam(2), nominal),
        ("independent", open_euler_cam_independent(), independent_points()["eccentric"]),
    )
    report = {}
    for name, context, point in cases:
        with context as (legacy, _, _):
            spec = resolve_run(legacy.config_file.path)
        layout = ParameterLayout(spec.parameters)
        theta = np.array([point[name] for name in layout.names], dtype=np.float64)
        report[name] = measure(bind_visits(spec, layout), theta, args.batch_seconds, args.batches)

    print(json.dumps({"environment": environment(), "settings": vars(args), "cases": report}, indent=2))


if __name__ == "__main__":
    main()
