"""Measure matched legacy and R08 EulerCam posterior workloads in a warm process."""

import argparse
import json

import numpy as np

from lisa import Posterior
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.posterior.core.parameter_layout import FloatVector
from lisa.posterior.core.resolve_run import resolve_run

from .benchmark_configured_transit import alternating
from .benchmark_legacy import batches, timed
from .euler_cam import nominal_points, open_euler_cam
from .euler_cam_independent import independent_points, open_euler_cam_independent
from .legacy_reference import environment


def measure(path: str, point: dict[str, float], seconds: float, count: int, builds: int) -> dict:
    """Collect build samples and alternating-input timings on one fixture.

    Parameters
    ----------
    path : str
        Staged EulerCam Python configuration.
    point : dict
        Named finite coordinates in native physical units.
    seconds, count, builds : float, int, int
        Calibration target in seconds, number of hot batches, and number
        of warm-process builds.

    Returns
    -------
    dict
        Build durations and raw hot batch samples in nanoseconds.
    """
    build_times = {name: [] for name in ("resolve", "configured_build", "legacy_configure", "legacy_build")}
    for _ in range(builds):
        legacy = Posterior()
        _, elapsed = timed(legacy.configure_posterior, path)
        build_times["legacy_configure"].append(elapsed)
        _, elapsed = timed(legacy.create_allfunctions, with_blobs=True)
        build_times["legacy_build"].append(elapsed)
        spec, elapsed = timed(resolve_run, path)
        build_times["resolve"].append(elapsed)
        candidate, elapsed = timed(ConfiguredPosterior, spec)
        build_times["configured_build"].append(elapsed)

    whole = legacy.datasimulators.dataset_db["all"]
    prior = legacy.lnpriors.dataset_db["all"]
    likelihood = legacy.lnlikelihoods.dataset_db["all"]
    blob = legacy.lnposteriors.dataset_db["all"]
    legacy.create_lnposteriors(with_blobs=False)
    scalar = legacy.lnposteriors.dataset_db["all"]
    alternate = dict(point, b_tic=point["b_tic"] + 0.002, b_Rrat=point["b_Rrat"] + 0.006,
                     LC_EulerCam_inst0_jitter=point["LC_EulerCam_inst0_jitter"] + 0.0015)
    points = point, alternate

    def vectors(names: tuple[str, ...]) -> tuple[FloatVector, FloatVector]:
        """Resolve the same two named points in an entry's own order."""
        first, second = (np.array([value[name] for name in names], dtype=np.float64) for value in points)
        return first, second

    global_vectors = vectors(candidate.layout.names)
    bindings = tuple(binding for visit in candidate._visits
                     for binding in (visit.transit.projection, visit.baseline, visit.jitter))

    def projection_binding(theta: FloatVector) -> tuple[FloatVector, ...]:
        """Project and expand the actual bindings with model evaluation omitted."""
        return tuple(binding.physical_values(binding.project(theta)) for binding in bindings)

    def model(theta: FloatVector) -> tuple[FloatVector, ...]:
        """Evaluate the model path used by the likelihood and return its means."""
        return tuple(visit.compose(theta, visit.evaluate_transit(theta)) for visit in candidate._visits)

    for theta, old in zip(global_vectors, vectors(blob.param_model_names_list), strict=True):
        expected = blob.function(old)
        if not np.isfinite(expected).all():
            raise ValueError("Both timed points must be finite.")
        np.testing.assert_allclose(candidate.with_blobs(theta), expected, atol=1e-10, rtol=1e-12)

    workloads = [
        ("projection_binding", projection_binding, global_vectors),
        ("configured_model", model, global_vectors),
        ("legacy_model", whole.function, vectors(whole.param_model_names_list)),
        ("configured_prior", candidate.log_prior, global_vectors),
        ("legacy_prior", prior.function, vectors(prior.param_model_names_list)),
        ("configured_likelihood", candidate.log_likelihood, global_vectors),
        ("legacy_likelihood", likelihood.function, vectors(likelihood.param_model_names_list)),
        ("configured_scalar", candidate, global_vectors),
        ("legacy_scalar", scalar.function, vectors(scalar.param_model_names_list)),
        ("configured_blob", candidate.with_blobs, global_vectors),
        ("legacy_blob", blob.function, vectors(blob.param_model_names_list)),
    ]
    return {"visits": len(spec.datasets), "ndim": len(candidate.layout.names), "points": points,
            "build_ns": build_times,
            "hot": {name: batches(alternating(function, values), seconds, count)
                    for name, function, values in workloads}}


def main() -> None:
    """Print a JSON report for the single, shared and independent visits."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch-seconds", type=float, default=0.1)
    parser.add_argument("--batches", type=int, default=7)
    parser.add_argument("--builds", type=int, default=5)
    args = parser.parse_args()
    if args.batch_seconds <= 0 or min(args.batches, args.builds) <= 0:
        parser.error("Batch duration and sample counts must be positive.")
    nominal = nominal_points()["eccentric"]
    cases = (("single", open_euler_cam(1), nominal), ("shared", open_euler_cam(2), nominal),
             ("independent", open_euler_cam_independent(), independent_points()["eccentric"]))
    report = {}
    for name, context, point in cases:
        with context as (fixture, _, _):
            report[name] = measure(fixture.config_file.path, point, args.batch_seconds, args.batches, args.builds)
    print(json.dumps({"environment": environment(), "settings": vars(args), "cases": report}, indent=2))


if __name__ == "__main__":
    main()
