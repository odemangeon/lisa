"""Reproduce B2a spline comparisons and time complete controlled workloads."""

import argparse
from collections import defaultdict
from contextlib import ExitStack, chdir
from dataclasses import replace
from importlib.metadata import version
import json
import os
from pathlib import Path
import platform
import resource
import runpy
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter_ns
from unittest.mock import patch

import numpy as np

from lisa import Posterior
from lisa.posterior.core.configured_posterior import ConfiguredPosterior, _Visit
from lisa.posterior.core.likelihood.decorrelation import configured_spline
from lisa.posterior.core.likelihood.decorrelation.configured_spline import OrderedSpline
from lisa.posterior.core.resolve_run import resolve_run
from lisa.sampling.execution import evaluate_theta, spawn_posterior_pool

from .probe_b0_photometry import fingerprint, vector
from .probe_b1a_photometry import DOCS, _values, manager, project
from .spline_reference import replay
from .test_b2a_spline import column, inputs, named_point, spline_fixture


def _theta(engine: ConfiguredPosterior, named: dict) -> np.ndarray:
    """Pack a scientific fixed point into the configured parameter order."""
    return np.array([named[name] for name in engine.layout.names])


def _score(mean: np.ndarray, flux: np.ndarray, variance: np.ndarray) -> float:
    """Independently evaluate the normalized Gaussian density on a scored grid."""
    return float(-.5*np.sum((flux-mean)**2/variance+np.log(2*np.pi*variance)))


def _max(left: np.ndarray, right: np.ndarray) -> float:
    """Largest absolute stage difference in the original numerical units."""
    return float(np.max(np.abs(left-right)))


def _comparison(spec, engine, base, old, sections, reference, named, emitted_order) -> dict:
    """Compare fitted stages, emitted and declared means, and normalized densities."""
    theta = _theta(engine, named)
    flux, axes = inputs(spec)
    initial = dict(zip(flux, base.mean(theta), strict=True))
    old_model = old.datasimulators.dataset_db["all"]
    old_initial = dict(zip(old_model.dataset_names_list, old_model.function(vector(old_model, named)), strict=True))
    initial_error = max(_max(initial[name], old_initial[name]) for name in flux)
    assert initial_error < 1e-12
    decorrelation = sections["decorrelation_likelihood_LC"]
    expected, frames = replay(initial, flux, axes, decorrelation)
    from_legacy, _ = replay(old_initial, flux, axes, decorrelation, trace=False)
    emitted, _ = replay(old_initial, flux, axes, decorrelation, emitted_order, trace=False)

    likelihood = old.lnlikelihoods.dataset_db["all"]
    environment = likelihood.function.__globals__
    legacy_final = {}
    original_format = environment["format_simdata_gaussian"]

    def capture(simulated):
        legacy_final.update(zip(environment["l_dataset_name"], simulated, strict=True))
        return original_format(simulated)

    with patch.dict(environment, {"format_simdata_gaussian": capture}):
        old_likelihood = float(likelihood.function(vector(likelihood, named)))
    old_blobs = old.lnposteriors.dataset_db["all"]
    np.testing.assert_allclose(old_likelihood, old_blobs.function(vector(old_blobs, named))[1], rtol=2e-12, atol=1e-8)
    np.testing.assert_allclose([_max(legacy_final[name], emitted[name]) for name in flux], 0, atol=1e-12)

    errors, visit_scores, stage_results = defaultdict(float), {}, {}
    buffers = {name: arr.copy() for name, arr in initial.items()}
    oracle_buffers = {name: arr.copy() for name, arr in initial.items()}
    for stage in engine.spline_diagnostics(theta):
        key = stage.definition.name
        residual, centered, _, corrections = frames[key]
        report = {"raw_input_error": _max(stage.residuals, residual),
                  "centered_input_error": _max(stage.centered_residuals, centered),
                  "max_correction_error": 0., "max_updated_mean_error": 0.,
                  "rows": residual.size, "status": stage.fitted.status, "max_abs_correction_ppm": {}}
        for match, actual in zip(stage.definition.matches, stage.corrections, strict=True):
            name = match.dataset
            report["max_correction_error"] = max(report["max_correction_error"], _max(actual, corrections[name]))
            buffers[name] += actual
            oracle_buffers[name] += corrections[name]
            report["max_updated_mean_error"] = max(report["max_updated_mean_error"],
                                                   _max(buffers[name], oracle_buffers[name]))
            report["max_abs_correction_ppm"][name] = float(np.max(abs(actual))*1e6)
        stage_results[key] = report

    physical = _values(spec, reference, named)
    final = engine.mean(theta)
    views = engine.predict(theta)
    for dataset, gaussian, view, mean in zip(spec.datasets, spec.gaussians, views, final, strict=True):
        name = dataset.name
        variance = column(dataset, dataset.uncertainty_column)**2 + physical[gaussian.jitter_parameter]**2
        expected_residual = flux[name] - expected[name]
        expected_total = expected[name] - initial[name]
        for stage, error in {
            "initial_mean": _max(view.initial_mean, initial[name]),
            "final_mean": _max(mean, expected[name]),
            "stage_reconstruction": _max(buffers[name], expected[name]),
            "diagnostic_mean": _max(view.mean, mean),
            "legacy_input_declared_mean": _max(mean, from_legacy[name]),
            "residual": _max(view.residual, expected_residual),
            "cumulative": _max(view.cumulative_spline, expected_total),
            "detrended_model": _max(view.undilute(view.mean), view.astrophysical),
            "effective_error": _max(view.effective_error, np.sqrt(variance)),
        }.items():
            errors[stage] = max(errors[stage], error)
        visit_scores[name] = _score(expected[name], flux[name], variance)
        np.testing.assert_allclose(view.log_likelihood, visit_scores[name], rtol=2e-12, atol=1e-8)
    blobs = engine.with_blobs(theta)
    np.testing.assert_allclose(blobs[1], sum(visit_scores.values()), rtol=2e-12, atol=1e-8)
    np.testing.assert_allclose(blobs[2], old_blobs.function(vector(old_blobs, named))[2], atol=1e-10, rtol=0)
    for name, prior in engine.prior_terms(theta).items():
        np.testing.assert_allclose(prior, old.lnpriors.individual["marginal"][name](named[name]), atol=1e-12, rtol=0)
    assert max(errors.values()) < 2e-12, dict(errors)
    for report in stage_results.values():
        assert max(report[key] for key in ("raw_input_error", "centered_input_error", "max_correction_error",
                                           "max_updated_mean_error")) < 2e-12
    return {"likelihood": blobs[1], "prior": blobs[2], "posterior": blobs[0], "legacy_gaussian_likelihood": old_likelihood,
            "delta_likelihood": blobs[1]-old_likelihood, "legacy_mean_delta_ppm": max(
            _max(view.mean, legacy_final[view.dataset]) for view in views)*1e6,
            "legacy_baseline_max_error": initial_error, "errors": dict(errors),
            "visit_likelihood": visit_scores, "stages": stage_results}


def _timed(call, points: tuple, *, calls: int = 5, batches: int = 5) -> dict:
    """Capture first call and raw fixed/varying nanoseconds per evaluation."""
    start = perf_counter_ns()
    call(points[0])
    result = {"first_ns": perf_counter_ns()-start}
    for mode, sequence in (("fixed", points[:1]), ("alternating", points)):
        elapsed = []
        for batch in range(batches):
            start = perf_counter_ns()
            for index in range(calls):
                call(sequence[(batch*calls+index) % len(sequence)])
            elapsed.append((perf_counter_ns()-start)/calls)
        result[mode] = {"ns": elapsed, "median_ns": median(elapsed)}
    return result


def _attribute(engine: ConfiguredPosterior, point: np.ndarray) -> dict:
    """Profile joint stages through the same configured likelihood implementation."""
    buckets = defaultdict(lambda: defaultdict(int))
    current_fit = None

    def wrap(method, stage, key):
        def measured(owner, *args, **kwargs):
            nonlocal current_fit
            group = key(owner)
            if stage == "fit":
                current_fit = group
            start = perf_counter_ns()
            value = method(owner, *args, **kwargs)
            buckets[group][stage] += perf_counter_ns()-start
            return value
        return measured

    def wrap_fitpack(constructor):
        def measured(*args, **kwargs):
            start = perf_counter_ns()
            fit = constructor(*args, **kwargs)
            buckets[current_fit]["fitpack"] += perf_counter_ns()-start
            return fit
        return measured

    with ExitStack() as stack:
        for method in ("apply", "residuals", "fit", "corrections"):
            stack.enter_context(patch.object(OrderedSpline, method, wrap(
                getattr(OrderedSpline, method), method, lambda operation: operation.definition.name)))
        for constructor in ("UnivariateSpline", "SmoothBivariateSpline"):
            stack.enter_context(patch.object(configured_spline, constructor, wrap_fitpack(
                getattr(configured_spline, constructor))))
        stack.enter_context(patch.object(ConfiguredPosterior, "_initial_means", wrap(
            ConfiguredPosterior._initial_means, "initial", lambda _: "photometry")))
        stack.enter_context(patch.object(_Visit, "score_at", wrap(
            _Visit.score_at, "gaussian", lambda _: "photometry")))
        engine.log_likelihood(point)
    for stages in buckets.values():
        if "apply" in stages:
            stages["center_and_warning_handling"] = stages.pop("fit")-stages["fitpack"]
            stages["scatter_and_dispatch"] = stages.pop("apply")-sum(stages.values())
    return dict(buckets)


def _measure(spec, engine, base, old, sections, points):
    """Time matching Gaussian work with either emitted or declared spline order."""
    theta = tuple(_theta(engine, point) for point in points)
    flux, axes = inputs(spec)
    decorrelation = sections["decorrelation_likelihood_LC"]
    variances = tuple({dataset.name: column(dataset, dataset.uncertainty_column)**2 +
                       point[engine.layout._definitions[noise.jitter_parameter].canonical_name]**2
                       for dataset, noise in zip(spec.datasets, spec.gaussians, strict=True)} for point in points)

    def numerical(arguments):
        values, variance = arguments
        initial = dict(zip(flux, base.mean(values), strict=True))
        means, _ = replay(initial, flux, axes, decorrelation, trace=False)
        return sum(_score(means[name], flux[name], variance[name]) for name in flux)

    entry = old.lnposteriors.dataset_db["all"]
    legacy_like = old.lnlikelihoods.dataset_db["all"]
    stages = ("scalar", engine), ("blobs", engine.with_blobs), ("mean", engine.mean)
    result = {label: _timed(call, theta) for label, call in (*stages, ("likelihood", engine.log_likelihood),
              ("visit_diagnostics", engine.predict), ("fitted_diagnostics", engine.spline_diagnostics))}
    result["legacy_emitted_blobs"] = _timed(entry.function, tuple(vector(entry, point) for point in points))
    result["legacy_emitted_likelihood"] = _timed(legacy_like.function, tuple(vector(legacy_like, point) for point in points))
    result["independent_declared_likelihood"] = _timed(numerical, tuple(zip(theta, variances, strict=True)))
    result["stage_fit_point_ns"] = [_attribute(engine, theta[0]) for _ in range(3)]
    result["stage_varying_ns"] = [_attribute(engine, point) for point in theta]
    return result


def _original(case: str, engine: ConfiguredPosterior, point: dict) -> dict:
    """Exercise the untouched science configuration directly and check its fingerprint."""
    item = json.loads((DOCS/"b0_input_manifest.json").read_text())["current"][case]
    path = Path(item["configuration_path"]).expanduser()
    with chdir(path.parent):
        try:
            direct = Posterior.from_config(path, backend="configured")
        except ValueError as exc:
            if case != "hd" or "GP1D" not in str(exc):
                raise
            return {"supported": False, "reason": str(exc).split(": ")[-1]}
        finally:
            assert fingerprint(path)["sha256"] == item["configuration"]["sha256"]
    assert case == "wasp" and direct.layout.names == engine.layout.names
    candidate = _theta(direct, point)
    result = direct.with_blobs(candidate)
    np.testing.assert_equal(result[1], engine.log_likelihood(candidate))
    return {"supported": True, "operations": len(direct._splines), "scores": result}


def _run(case: str, work: Path) -> dict:
    """Resolve the projection and compare declared, emitted and independent stages."""
    path, reference = project(case, work, include_phase=True, include_splines=True)
    sections = runpy.run_path(str(path))
    start = perf_counter_ns()
    spec = resolve_run(path)
    resolve_ns = perf_counter_ns()-start
    start = perf_counter_ns()
    engine = ConfiguredPosterior(spec)
    build_ns = perf_counter_ns()-start
    base = ConfiguredPosterior(replace(spec, splines=()))
    points = {name: value["named_vector"] for name, value in reference["points"].items()}
    fit = points["fit"]
    changes = {"phase_shape": ("b_sigmaPhi1" if case == "wasp" else "b_PhiCH", .004),
               "flux_baseline": ("b_Foffset" if case == "wasp" else "b_FoffsetCH", 2e-5),
               "contamination": ("LC_CHEOPS_inst0_contam" if case == "wasp" else "LC_CHEOPS_inst7_contam", 5e-6),
               "local_calibration": ("LC_CHEOPS_inst3_drift1" if case == "wasp" else "LC_CHEOPS_inst7_DeltaF", 3e-5),
               "jitter": ("LC_CHEOPS_inst3_jitter" if case == "wasp" else "LC_CHEOPS_inst7_jitter", 2e-6)}
    points.update({name: {**fit, parameter: fit[parameter]+step}
                   for name, (parameter, step) in changes.items()})
    with manager._isolate_resolution():
        old = Posterior()
        old.config_file._allow_authoring = False
        start = perf_counter_ns()
        old.configure_posterior(str(path))
        legacy_resolve_ns = perf_counter_ns()-start
        start = perf_counter_ns()
        old.create_allfunctions(with_blobs=True)
        legacy_build_ns = perf_counter_ns()-start
        emitted = tuple(name.removeprefix("spline_kargs_LC_")
                        for name in old.lnlikelihoods.dataset_db["all"].function.__code__.co_names
                        if name.startswith("spline_kargs_LC_"))
        assert emitted == tuple(reference["emitted_stage_order"])
        assert [step.name for step in spec.splines] == reference["declared_stage_order"]
        results = {label: _comparison(spec, engine, base, old, sections, reference, point, emitted)
                   for label, point in points.items()}
        timing = _measure(spec, engine, base, old, sections, tuple(points[key] for key in ("fit", "orbit_epoch", "phase_shape")))
    diagnostics = engine.predict(_theta(engine, fit))
    local = engine.predict(_theta(engine, points["local_calibration"]))
    jitter = engine.predict(_theta(engine, points["jitter"]))
    changed = {}
    for before, after, altered_errors in zip(diagnostics, local, jitter, strict=True):
        np.testing.assert_array_equal(altered_errors.mean, before.mean)
        subset, = engine.predict(_theta(engine, fit), datasets=[before.dataset])
        np.testing.assert_array_equal(subset.mean, before.mean)
        changed[before.dataset] = {"initial_ppm": _max(before.initial_mean, after.initial_mean)*1e6,
                                   "final_ppm": _max(before.mean, after.mean)*1e6}
    assert any(value["initial_ppm"] == 0 and value["final_ppm"] > 0.001 for value in changed.values())
    assert any(value["initial_ppm"] == 0 and value["final_ppm"] == 0 for value in changed.values())
    direct = _original(case, engine, fit)
    auxiliary = {record.name: record for record in spec.auxiliary}
    matches = {stage.name: {match.dataset: [{"indicator": axis, "unit": auxiliary[axis].value_unit}
                                           for axis in match.indicators] for match in stage.matches}
               for stage in spec.splines}
    return {"case": case, "platform": platform.platform(), "resolve_ns": resolve_ns, "build_ns": build_ns,
            "legacy_resolve_ns": legacy_resolve_ns, "legacy_build_ns": legacy_build_ns,
            "declared": [step.name for step in spec.splines], "emitted": emitted, "indicator_matches": matches,
            "comparisons": results, "local_calibration_scope": changed,
            "original_configuration": direct, "timing": timing,
            "peak_process_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "versions": {package: version(package) for package in ("numpy", "pandas", "scipy", "batman-package")}}


def _synthetic() -> dict:
    """Measure repeat and varying shared-operation fixture costs independently."""
    # Legacy per-visit function generation can fail when an unmasked phase
    # precedes a masked phase in a shared fit's selected visit order.
    masks = "\nharmonic['args']['occultation'] = True\n"
    masks += "harmonic['param_extensions']['planet']['Rrat'] = ''\n"
    with spline_fixture(masks) as (path, sections):
        start = perf_counter_ns()
        spec = resolve_run(path)
        resolve_ns = perf_counter_ns()-start
        start = perf_counter_ns()
        engine = ConfiguredPosterior(spec)
        build_ns = perf_counter_ns()-start
        base = ConfiguredPosterior(replace(spec, splines=()))
        named = named_point()
        varied = {**named, "LC_EulerCam_inst0_drift1": .009}
        old = Posterior()
        old.config_file._allow_authoring = False
        old.configure_posterior(str(path))
        old.create_allfunctions(with_blobs=True)
        measured = _measure(spec, engine, base, old, sections, (named, varied))
        points = (_theta(engine, named), _theta(engine, varied))
    with spawn_posterior_pool(spec, workers=2, mode="blobs") as pool:
        readings = dict(pool.map_async(_worker_rss, points*16, chunksize=1).get(timeout=30))
    return {"case": "synthetic", "resolve_ns": resolve_ns, "build_ns": build_ns,
            "timing": measured, "worker_peak_rss_bytes": readings,
            "peak_process_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}


def _worker_rss(theta: np.ndarray) -> tuple[int, int]:
    """Measure peak macOS RSS after a configured worker evaluates this point."""
    result = evaluate_theta(theta)
    assert np.isfinite(result).all()
    return os.getpid(), resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


def main() -> None:
    """Write scalar scientific evidence and raw timings without observation arrays."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("wasp", "hd", "synthetic"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="lisa-b2a-") as directory:
        work = Path(directory)/"run"
        work.mkdir()
        result = _synthetic() if args.case == "synthetic" else _run(args.case, work)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
