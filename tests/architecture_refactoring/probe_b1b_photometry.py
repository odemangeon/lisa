"""Reproduce B1b production projections and time equivalent photometric workloads."""

import argparse
from contextlib import chdir
from dataclasses import replace
import json
from pathlib import Path
import platform
import runpy
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter_ns

import numpy as np

from lisa import Posterior
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.posterior.core.resolve_run import resolve_run

from .probe_b0_photometry import array_summary, fingerprint, vector as legacy_vector
from .probe_b1a_photometry import DOCS, _values, manager, physical_transit, project
from .test_b1b_photometry import (
    _FIRST, _SECOND, _OCCULTATION_CONFIGURATION, _phase_fixture, _phase_point, _reference_batman,
)


def _time(call, points: tuple, *, calls: int = 65) -> dict:
    """Capture first evaluation and fixed/varying per-call batches in nanoseconds."""
    start = perf_counter_ns()
    call(points[0])
    result = {"first_ns": perf_counter_ns() - start}
    for point in points:
        call(point)
    for mode, sequence in (("fixed", points[:1]), ("alternating", points)):
        elapsed = []
        for _ in range(7):
            start = perf_counter_ns()
            for i in range(calls):
                call(sequence[i % len(sequence)])
            elapsed.append((perf_counter_ns() - start) / calls)
        result[mode] = {"ns": elapsed, "median_ns": median(elapsed)}
    return result


def _pack(engine: ConfiguredPosterior, named: dict) -> np.ndarray:
    """Pack a B0 point into canonical physical sampling order."""
    return np.array([named[name] for name in engine.layout.names])


def _direct_phase(definition, time: np.ndarray, physical: dict) -> np.ndarray:
    """Evaluate the two production phase formulas independently on the given rows."""
    period, epoch = physical[definition.period], physical[definition.epoch]
    def physical_value(value):
        return physical[value] if isinstance(value, str) else value

    amplitude = physical[definition.amplitude]
    offset, baseline = physical_value(definition.phase_offset), physical_value(definition.baseline)
    if definition.family == "gaussian":
        phase = np.remainder((time - epoch) / period, 1) * 2 * np.pi - np.pi
        width = physical[definition.width]
        return baseline + amplitude * np.exp(-((phase - offset)**2) / (2 * width**2))
    angle = 2*np.pi / period * (time - epoch) + offset
    return baseline + amplitude * np.cos(angle / 2)**2


def _compare(spec, engine: ConfiguredPosterior, legacy: Posterior, reference: dict,
             named: dict, b0_point: dict | None) -> dict:
    """Check all aligned model stages, normalized Gaussian terms and supported priors."""
    theta = _pack(engine, named)
    physical = _values(spec, reference, named)
    model = legacy.datasimulators.dataset_db["all"]
    old_means = dict(zip(model.dataset_names_list, model.function(legacy_vector(model, named)), strict=True))
    entry = legacy.lnposteriors.dataset_db["all"]
    scores = engine.with_blobs(theta)
    np.testing.assert_allclose(scores, entry.function(legacy_vector(entry, named)), atol=1e-8, rtol=2e-12)
    prior_terms = engine.prior_terms(theta)
    for parameter in engine.free_parameters:
        value = named[parameter.name]
        old_term = legacy.lnpriors.individual["marginal"][parameter.name](value)
        np.testing.assert_allclose(prior_terms[parameter.name], old_term, atol=1e-12, rtol=0)
        definition = reference["bindings"]["parameters"][parameter.name]
        assert definition["prior"] == parameter.prior.category
        for key, arg in parameter.prior.arguments:
            np.testing.assert_equal(arg, tuple(definition["args"][key]) if isinstance(arg, tuple)
                                    else definition["args"][key])

    errors = dict(transit=0., intrinsic=0., visibility=0., visible=0., mean=0., legacy_mean=0.)
    group_scores = {}
    for dataset, transit, calibration, gaussian, view in zip(
        spec.datasets, spec.transits, spec.calibrations, spec.gaussians, engine.predict(theta), strict=True,
    ):
        columns = {column.name: column.values for column in dataset.columns}
        times = columns[dataset.time_column]
        direct, _ = physical_transit(dataset, transit, physical)
        errors["transit"] = max(errors["transit"], float(np.max(abs(view.transit-direct))))
        geometry, = view.visibility
        values = {role: physical[name] for role, name in geometry.geometry.orbital_parameters}
        values["Rrat"] = physical[geometry.geometry.radius_ratio]
        visibility = _reference_batman(times, values)-1
        errors["visibility"] = max(errors["visibility"], float(np.max(abs(geometry.fraction-visibility))))
        astrophysical = direct.copy()
        for phase in view.phases:
            intrinsic = _direct_phase(phase.definition, times, physical)
            visible = intrinsic * visibility
            astrophysical += visible
            errors["intrinsic"] = max(errors["intrinsic"], float(np.max(abs(phase.intrinsic-intrinsic))))
            errors["visible"] = max(errors["visible"], float(np.max(abs(phase.visible-visible))))
        dilution = 1 - physical[calibration.contamination]
        offset = physical[calibration.flux_offset] if calibration.flux_offset else 0.
        drift = (physical[calibration.drift] * (times-calibration.drift_reference_days)
                 if calibration.drift else np.zeros_like(direct))
        mean = dilution*(1+astrophysical)+(offset+drift)
        variance = columns[dataset.uncertainty_column]**2 + physical[gaussian.jitter_parameter]**2
        residual = columns[dataset.flux_column] - mean
        group_scores[dataset.name] = float(-.5*np.sum(residual**2/variance+np.log(2*np.pi*variance)))
        np.testing.assert_allclose(view.log_likelihood, group_scores[dataset.name], atol=1e-8, rtol=2e-12)
        np.testing.assert_allclose(view.effective_error, np.sqrt(variance), atol=1e-15, rtol=0)
        np.testing.assert_allclose(view.residual, residual, atol=1e-12, rtol=0)
        np.testing.assert_allclose(view.undilute(view.mean), astrophysical, atol=1e-12, rtol=0)
        np.testing.assert_equal((view.dilution, view.offset), (dilution, offset))
        np.testing.assert_allclose(view.drift, drift, atol=1e-14, rtol=0)
        errors["mean"] = max(errors["mean"], float(np.max(abs(view.mean-mean))))
        errors["legacy_mean"] = max(errors["legacy_mean"], float(np.max(abs(view.mean-old_means[dataset.name]))))
        if b0_point and dataset.name in b0_point["selected_visits"]:
            selected = b0_point["selected_visits"][dataset.name]
            assert array_summary(view.transit) == selected["components"]["b_tr"]
            # The B0 hashes characterize the emitted code. Floating-point
            # reassociation in configured phases is checked by array tolerance.
            old_components = legacy.model._create_datasimulator(
                legacy.model.get_instmod(dataset_name=dataset.name), legacy.dataset_db[dataset.name],
                get_times_from_datasets=True, dataset_db=legacy.dataset_db,
            )
            old_phase = old_components["b_pc"]
            phase_sum = np.sum([phase.visible for phase in view.phases], axis=0)
            old_visible = old_phase.function(legacy_vector(old_phase, named))
            assert array_summary(old_visible) == selected["components"]["b_pc"]
            np.testing.assert_allclose(phase_sum, old_visible, atol=1e-12, rtol=0)
    for stage, error in errors.items():
        np.testing.assert_allclose(error, 0, atol=1e-9 if stage == "visibility" else 1e-12, rtol=0,
                                   err_msg=stage)
    np.testing.assert_allclose(sum(group_scores.values()), scores[1], atol=1e-8, rtol=2e-12)
    return {"posterior": scores[0], "likelihood": scores[1], "prior": scores[2],
            "visit_likelihood": group_scores, "max_absolute_errors": errors}


def _scope(case: str, engine: ConfiguredPosterior, fit: dict) -> tuple[dict, dict]:
    """Exercise one independently assigned phase coordinate plus shared geometry."""
    selected = "b_A2" if case == "wasp" else "b_AT"
    numerical = {"component": {**fit, selected: fit[selected] + 30e-6},
                 "shared_orbit": {**fit, "b_tic": fit["b_tic"] + 0.00013}}
    base = engine.predict(_pack(engine, fit))
    scope = {}
    for key, point in numerical.items():
        changed = engine.predict(_pack(engine, point))
        details = {}
        for a, b in zip(base, changed, strict=True):
            names = [new.definition.model for old, new in zip(a.phases, b.phases, strict=True)
                     if not np.array_equal(old.intrinsic, new.intrinsic)]
            geom = not np.array_equal(a.visibility[0].fraction, b.visibility[0].fraction)
            if key == "component":
                assert not geom and np.array_equal(a.transit, b.transit)
                if case == "wasp":
                    assert names == ["gauss2"]
                else:
                    assert bool(names) == ("_TESS_" in a.dataset)
                np.testing.assert_array_equal(a.effective_error, b.effective_error)
            details[a.dataset] = {"changed_intrinsic": names, "changed_visibility": geom,
                                  "changed_mean": not np.array_equal(a.mean, b.mean)}
        scope[key] = details
    return numerical, scope


def _timing(engine: ConfiguredPosterior, legacy: Posterior, points: tuple[dict, ...]) -> dict:
    """Measure equivalent hot callbacks and isolated configured stage costs."""
    theta = tuple(_pack(engine, point) for point in points)
    mean = legacy.datasimulators.dataset_db["all"]
    blob = legacy.lnposteriors.dataset_db["all"]
    timings = {}
    for name, callback in (("mean", engine.mean), ("scalar", engine), ("blobs", engine.with_blobs)):
        timings["configured_" + name] = _time(callback, theta)
    for name, entry in (("mean", mean), ("blobs", blob)):
        timings["legacy_" + name] = _time(entry.function, tuple(legacy_vector(entry, point) for point in points))
    timings["legacy_scalar_from_blob"] = _time(lambda x: blob.function(x)[0],
                                               tuple(legacy_vector(blob, point) for point in points))
    visits = engine._visits

    def transit(vector):
        return tuple(visit.evaluate_transit(vector) for visit in visits)

    def geometry(vector):
        return tuple(model(vector) for visit in visits for _, model, _ in visit.planetary._geometry)

    def cycles(vector):
        result = []
        for visit in visits:
            for timing in visit.planetary._timings:
                period, epoch = timing.physical_values(timing.project(vector))
                result.append((visit.planetary._times - epoch)/period)
        return tuple(result)

    arguments = []
    means = []
    for vector in theta:
        means.append(engine.mean(vector))
        arguments.append((vector, cycles(vector)))

    def intrinsic(args):
        vector, phase_cycles = args
        return tuple(phase.intrinsic(vector, local) for visit, local in zip(visits, phase_cycles, strict=True)
                     for phase in visit.planetary._phases)

    def scoring(args):
        vector, flux = args
        return tuple(visit.gaussian(local, visit.jitter.physical_values(visit.jitter.project(vector))[0])
                     for visit, local in zip(visits, flux, strict=True))

    def composition(args):
        vector, perturbations = args
        return tuple(visit.compose(vector, local) for visit, local in zip(visits, perturbations, strict=True))

    for name, callback, vectors in (("transit", transit, theta), ("geometry", geometry, theta),
                                    ("cycles", cycles, theta), ("intrinsic", intrinsic, tuple(arguments)),
                                    ("calibration", composition, tuple((vector, tuple(view.astrophysical for view in engine.predict(vector)))
                                                                       for vector in theta)),
                                    ("gaussian", scoring, tuple(zip(theta, means, strict=True)))):
        timings["configured_stage_" + name] = _time(callback, vectors)
    return timings


def _production(case: str, work: Path) -> dict:
    """Resolve and qualify one verified B1b production projection."""
    config, reference = project(case, work, include_phase=True)
    start = perf_counter_ns()
    spec = resolve_run(config)
    resolve_ns = perf_counter_ns() - start
    start = perf_counter_ns()
    engine = ConfiguredPosterior(spec)
    build_ns = perf_counter_ns() - start
    points = {name: data["named_vector"] for name, data in reference["points"].items()}
    assert len(spec.datasets) == (14 if case == "wasp" else 7)
    assert len(spec.auxiliary) == (112 if case == "wasp" else 24)
    assert len(spec.phases) == (28 if case == "wasp" else 7) and not spec.occultations
    with manager._isolate_resolution():
        old = Posterior()
        old.config_file._allow_authoring = False
        start = perf_counter_ns()
        old.configure_posterior(str(config))
        old_resolve_ns = perf_counter_ns() - start
        start = perf_counter_ns()
        old.create_allfunctions(with_blobs=True)
        old_build_ns = perf_counter_ns() - start
        timings = _timing(engine, old, (points["fit"], points["orbit_epoch"], points["phase_amplitude"]))
        extra, scope = _scope(case, engine, points["fit"])
        comparisons = {label: _compare(spec, engine, old, reference, point, reference["points"].get(label))
                       for label, point in (points | extra).items()}

    provenance = json.loads((DOCS/"b0_input_manifest.json").read_text())["current"][case]
    path = Path(provenance["configuration_path"]).expanduser()
    with chdir(path.parent):
        try:
            Posterior.from_config(str(path), backend="configured")
        except ValueError as exc:
            rejection = str(exc).split(": ")[-1]
            assert "active decorrelation_likelihood_LC" in rejection, rejection
        else:
            raise AssertionError("Original production configuration unexpectedly ran")
    assert fingerprint(path)["sha256"] == provenance["configuration"]["sha256"]
    return {"case": case, "platform": platform.platform(), "configured_resolve_ns": resolve_ns,
            "configured_build_ns": build_ns, "legacy_resolve_ns": old_resolve_ns, "legacy_build_ns": old_build_ns,
            "observations": sum(visit.gaussian.flux.size for visit in engine._visits),
            "free_parameters": len(engine.layout.names), "phase_instances": len(spec.phases),
            "native_visibility_models": sum(len(visit.planetary._geometry) for visit in engine._visits),
            "comparisons": comparisons, "perturbation_scope": scope, "original_rejection": rejection,
            "timing": timings}


def _integration_controls(spec, named: dict, times: np.ndarray) -> dict:
    """Quantify independent midpoint-rule convergence and the split-average error."""
    geometry = spec.phases[0].geometry
    bindings = {role: named[name] for role, name in geometry.orbital_parameters}
    bindings["Rrat"] = named[geometry.radius_ratio]
    timings = {}
    for duration in (.001, .02043402778, .06):
        fine = times[:, None] + duration*((np.arange(4096)+.5)/4096-.5)
        fraction = (_reference_batman(fine.ravel(), bindings)-1).reshape(fine.shape)
        intrinsic = _direct_phase(spec.phases[0], fine, named)
        oracle = (fraction * intrinsic).mean(axis=1)
        coarse = []
        for samples in (1, 21, 101):
            exposures = tuple(replace(dataset, exposure_days=duration) for dataset in spec.datasets)
            phases = tuple(replace(phase, supersampling=samples, integration="product",
                                   geometry=None if phase.geometry is None else
                                   replace(phase.geometry, supersampling=samples)) for phase in spec.phases)
            model = ConfiguredPosterior(replace(spec, datasets=exposures, phases=phases))
            visit, smooth = model.predict(_pack(model, named))
            prediction = visit.phases[0]
            standalone_average = visit.visibility[0].fraction * prediction.intrinsic
            sincos = smooth.phases[0].definition
            period, epoch = named[sincos.period], named[sincos.epoch]
            angle = 2*np.pi*(times-epoch)/period+named[sincos.phase_offset]
            exact = named[sincos.baseline] + named[sincos.amplitude]/2*(1+np.cos(angle)*np.sinc(duration/period))
            coarse.append({"samples": samples,
                           "max_product_integral_error_ppm": float(np.max(abs(prediction.visible-oracle))*1e6),
                           "max_product_of_averages_error_ppm": float(np.max(abs(prediction.visible-standalone_average))*1e6),
                           "max_smooth_integral_error_ppm": float(np.max(abs(smooth.phases[0].visible-exact))*1e6)})
        assert all(coarse[i]["max_product_integral_error_ppm"] > coarse[i+1]["max_product_integral_error_ppm"]
                   for i in range(len(coarse)-1))
        timings[str(duration)] = coarse
    return timings


def _controls() -> dict:
    """Time standalone eclipse, legacy phase integration and the opt-in correction."""
    named = {**_phase_point(), "b_tic": 57741., "b_P": 2., "A_rho": 1., "b_cosinc": .035,
             "b_ecosw": .10244, "b_esinw": .08004, "b_Rrat": .11}
    points = (named, {**named, "b_tic": named["b_tic"] + .002})
    times = named["b_tic"] + np.r_[np.linspace(-.035, .035, 51), np.linspace(.81, 1.24, 111), 0.6]
    exposure = f"\nfor selected in ('{_FIRST}', '{_SECOND}'):\n    SuperSamps_LC[selected] = dict(supersamp=21, exptime=.02043402778)\n"
    exposure += "\nfor key in ('P', 'tic'):\n    planet_priors[key] = dict(category='uniform', args=dict(vmin=0., vmax=1.e5), unit=None)\n"
    result = {}
    for label, config in (
        ("standalone", _OCCULTATION_CONFIGURATION+"\nphasecurve_model['b']['do'] = transit_model['b']['do'] = False\n"),
        ("unmasked_plus_eclipse", _OCCULTATION_CONFIGURATION+"""
for model in (gaussian1, gaussian2):
    model['args']['occultation'] = False
    del model['param_extensions']['planet']['Rrat']
"""),
        ("multi_phase_legacy", ""),
    ):
        with _phase_fixture(exposure+config) as path:
            sections = runpy.run_path(str(path))
            rows = np.column_stack((times, np.full_like(times, 1.0), np.full_like(times, .0005)))
            for filename in sections["l_dataset"]:
                np.savetxt(Path(sections["data_folder"])/filename, rows, header="time flux flux_err", comments="")
            start = perf_counter_ns()
            spec = resolve_run(path)
            resolve_ns = perf_counter_ns() - start
            start = perf_counter_ns()
            engine = ConfiguredPosterior(spec)
            build_ns = perf_counter_ns() - start
            with manager._isolate_resolution():
                old = Posterior()
                old.config_file._allow_authoring = False
                start = perf_counter_ns()
                old.configure_posterior(str(path))
                old_resolve_ns = perf_counter_ns() - start
                start = perf_counter_ns()
                old.create_allfunctions(with_blobs=True)
                old_build_ns = perf_counter_ns() - start
                mean = old.datasimulators.dataset_db["all"]
                blob = old.lnposteriors.dataset_db["all"]
                vectors = tuple(_pack(engine, point) for point in points)
                timings = {"configured_mean": _time(engine.mean, vectors), "configured_scalar": _time(engine, vectors),
                           "configured_blobs": _time(engine.with_blobs, vectors),
                           "legacy_mean": _time(mean.function, tuple(legacy_vector(mean, point) for point in points)),
                           "legacy_blobs": _time(blob.function, tuple(legacy_vector(blob, point) for point in points))}
                max_error = 0.
                for vector, point in zip(vectors, points, strict=True):
                    np.testing.assert_allclose(engine.with_blobs(vector), blob.function(legacy_vector(blob, point)),
                                               atol=1e-8, rtol=2e-12)
                    by_visit = dict(zip(mean.dataset_names_list, mean.function(legacy_vector(mean, point)), strict=True))
                    for prediction in engine.predict(vector):
                        error = float(np.max(np.abs(prediction.mean-by_visit[prediction.dataset])))
                        max_error = max(max_error, error)
                        np.testing.assert_allclose(error, 0, atol=1e-12, rtol=0)
                result[label] = {"max_legacy_mean_error": max_error, "timing": timings,
                                 "configured_resolve_ns": resolve_ns, "configured_build_ns": build_ns,
                                 "legacy_resolve_ns": old_resolve_ns, "legacy_build_ns": old_build_ns}
            if label == "multi_phase_legacy":
                phases = tuple(replace(phase, integration="product") for phase in spec.phases)
                start = perf_counter_ns()
                modern = ConfiguredPosterior(replace(spec, phases=phases))
                modern_build_ns = perf_counter_ns() - start
                result["multi_phase_product"] = {
                    "configured_build_ns": modern_build_ns,
                    "timing": {"configured_mean": _time(modern.mean, vectors),
                               "configured_scalar": _time(modern, vectors),
                               "configured_blobs": _time(modern.with_blobs, vectors)},
                }
                result["independent_integration"] = _integration_controls(spec, named, times)
    result["legacy_ambiguous_eclipse"] = _legacy_overlap_control()
    return {"observations": 2 * len(times), "sample_factor": 21, "exposure_days": .02043402778, **result}


def _legacy_overlap_control() -> dict:
    """Quantify the legacy mask/standalone state conflict at zero standalone depth."""
    named = {**_phase_point(), "b_Frat": 0.}
    times = named["b_tic"] + np.linspace(.2, 4.2, 413)
    rows = np.column_stack((times, np.full_like(times, 1.0), np.full_like(times, .0005)))
    outputs = []
    for config in ("", _OCCULTATION_CONFIGURATION):
        with _phase_fixture(config) as path, manager._isolate_resolution():
            sections = runpy.run_path(str(path))
            for filename in sections["l_dataset"]:
                np.savetxt(Path(sections["data_folder"])/filename, rows, header="time flux flux_err", comments="")
            old = Posterior()
            old.config_file._allow_authoring = False
            old.configure_posterior(str(path))
            old.create_allfunctions()
            mean = old.datasimulators.dataset_db["all"]
            outputs.append(mean.function(legacy_vector(mean, named))[0])
    shift = float(np.max(np.abs(outputs[0]-outputs[1]))*1e6)
    assert shift > 250
    return {"rows": len(times), "standalone_depth": named["b_Frat"], "max_mean_shift_ppm": shift}


def main() -> None:
    """Write a read-only comparison report, retaining no private observations."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("wasp", "hd", "controls"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.case == "controls":
        result = _controls()
    else:
        with TemporaryDirectory(prefix="lisa-b1b-") as directory:
            work = Path(directory) / "run"
            work.mkdir()
            result = _production(args.case, work)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
