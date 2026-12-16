"""Qualify equivalent B1a projections of the pin-verified private B0 runs.

The original configuration executes once in a scratch directory to recover
model choices. Both engines consume one reduced, static configuration with
the actual B0-resolved priors. The report stores summaries and timings only.
"""

import argparse
from dataclasses import replace
from contextlib import chdir
from importlib.metadata import version
import json
from pathlib import Path
import platform
from pprint import pformat
import runpy
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter_ns

import batman
from loguru import logger
import numpy as np

from lisa import Posterior
from lisa.posterior.core.configured_posterior import ConfiguredPosterior
from lisa.posterior.core.resolve_run import _SECTIONS, resolve_run
from lisa.posterior.core.run_spec import DatasetSpec, ObservationColumn, RunSpec, TransitSpec
from lisa.setup.dataset_inst import manager

from .probe_b0_photometry import ROOT, array_summary, fingerprint


DOCS = ROOT / "docs/architecture_refactoring"
_PHASE = {
    "wasp": {"b_A1", "b_A2", "b_Foffset", "b_Phi1", "b_Phi2", "b_sigmaPhi1", "b_sigmaPhi2"},
    "hd": {"b_ACH", "b_AT", "b_FoffsetCH", "b_FoffsetT", "b_PhiCH", "b_PhiT"},
}


def _pin_prior_groups(priors: dict, records: dict, excluded: set[str]) -> None:
    """Replace supported prior leaves in place with their captured B0 definitions."""
    def pin(entries: dict, prefix: str) -> None:
        for key in list(entries):
            name = prefix + "_" + key
            if name in excluded:
                del entries[key]
            else:
                record = records[name]
                if record.get("prior"):
                    entries[key] = {"category": record["prior"], "args": record["args"], "unit": record["unit"]}

    for category in ("stars", "planets", "LDs"):
        for prefix, entries in priors[category].items():
            pin(entries, prefix)
    for category, instruments in priors["instruments"].items():
        for instrument, models in instruments.items():
            for model, entries in models.items():
                pin(entries, f"{category}_{instrument}_{model}")
    priors["GP1D"] = {}


def project(case: str, work: Path, *, include_phase: bool = False, include_splines: bool = False) -> tuple[Path, dict]:
    """Stage an explicitly reduced configuration using the B0 scientific inputs.

    Parameters
    ----------
    case : {'wasp', 'hd'}
        Select the original and the corresponding verified B0 record.
    work : pathlib.Path
        Existing disposable run directory. The HD prior path is linked
        read-only from its parent to preserve the original relative path.
    include_phase : bool, optional
        Preserve the original analytic planetary light for the B1b projection.
    include_splines : bool, optional
        Preserve the declared residual model and frozen prior declarations
        for the B2a projection.

    Returns
    -------
    path : pathlib.Path
        Standalone static projected configuration.
    reference : dict
        B0 bindings and named points for the selected run.

    Raises
    ------
    ValueError
        If original byte fingerprints or retained prior identities disagree.
    """
    provenance = json.loads((DOCS / "b0_input_manifest.json").read_text())["current"][case]
    reference = json.loads((DOCS / "b0_reference.json").read_text())["cases"][case]
    original = Path(provenance["configuration_path"]).expanduser()
    data = Path(provenance["data_base"]).expanduser()
    for path, expected in [
        (original, provenance["configuration"]),
        *((data / name, record) for name, record in provenance["observations"].items()),
        *((original.parent.parent / name, record) for name, record in provenance["prior_dependency_files"].items()),
    ]:
        if fingerprint(path) != {key: expected[key] for key in ("bytes", "sha256")}:
            raise ValueError(f"B0 fingerprint mismatch: {path}")

    staged = work / "b0_original_config.py"
    staged.write_bytes(original.read_bytes())
    if case == "hd":
        (work.parent / "priors_definition").symlink_to(original.parent.parent / "priors_definition")
    with chdir(work):
        sink = logger.add(work / "config.log", level="WARNING")
        try:
            # The original stochastic prior locals are overwritten below.
            np.random.seed(42076)
            source = runpy.run_path(str(staged), init_globals={"logger": logger, "sinkid_file_config": sink})
        finally:
            logger.remove(sink)
    kept = (*_SECTIONS, *(key[4:] for key in source["d_inst_model_def"] if key.startswith("IND-")))
    sections = {key: source[key] for key in kept if key in source}
    sections.update(run_folder=str(work), data_folder=str(data))
    if not include_phase:
        sections["phasecurve_model"] = {"b": {"do": False, "model_definitions": {}, "model4instrument": {}}}
    if not include_splines:
        sections["decorrelation_likelihood_LC"] = {"do": False, "model_definitions": {}, "order_models": []}
        sections["joint_priors"] = {}

    records = reference["bindings"]["parameters"]
    excluded = {name for name in records if name.startswith(("GPCH_", "GPT_"))}
    if not include_phase:
        excluded |= _PHASE[case]
    for model_name, aliases in list(sections["duplicates"].items()):
        if model_name in excluded:
            del sections["duplicates"][model_name]
        elif any(alias in excluded for alias in aliases):
            raise ValueError(f"Unexpected active alias to an excluded parameter: {model_name}")
    if case == "hd":
        sections["gaussian_models"] = source["GP1D_models"]["jittermodel_definitions"]
        for assignments in sections["d_noise_model_def"]["LC"].values():
            for model in assignments:
                assignments[model] = "gaussian"
    _pin_prior_groups(sections["individual_priors"], records, excluded)
    # Legacy ignores inactive eccentricity joint refs. Omit those refs from the projection.
    if not include_splines:
        for category in sections["individual_priors"]["planets"].values():
            for name in tuple(category):
                if category[name].get("joint_prior_ref"):
                    del category[name]

    stage = "B2a" if include_splines else ("B1b" if include_phase else "B1a")
    science = "transits, analytic phases" if include_phase else "primary transits"
    if include_splines:
        science += ", ordered spline settings"
    output = work / (stage.lower() + "_projected_config.py")
    output.write_text(f"# {stage} projection: {science}, calibration and Gaussian noise only.\n"
                      "from math import inf\n" + "\n".join(
                          f"{key} = {pformat(value, sort_dicts=False)}" for key, value in sections.items()
                      ) + "\n")
    return output, reference


def physical_transit(
    dataset: DatasetSpec, transit: TransitSpec, point: dict, options: dict | None = None,
) -> tuple[np.ndarray, tuple[float, float, float, float]]:
    """Evaluate the primary transit directly with independent orbital arithmetic.

    Uses time in days, solar density and batman angles in degrees. At default
    integration fidelity, the deterministic constructor uses the same fixed
    stepping seed as the historical observed-grid emitter. The optional
    batman overrides support a tighter independent integration check.
    """
    roles = dict(transit.orbital_parameters)
    period, epoch, density, cosinc, ex, ey = (point[roles[k]] for k in ("P", "tic", "rho", "cosinc", "ecosw", "esinw"))
    radius = point[transit.radius_ratio]
    times = next(column.values for column in dataset.columns if column.name == dataset.time_column)
    eccentricity = np.hypot(ex, ey)
    omega = np.arctan2(ey, ex)
    # Use the IAU 2009 solar gravitational parameter retained by LISA and
    # Astropy's solar radius with the documented eccentricity correction.
    from astropy import constants as const
    axis = (1.32712440041e20 * density * (86400 * period)**2
            / (4 * np.pi**2))**(1 / 3) / const.R_sun.value
    axis *= (1 + eccentricity * np.sin(omega)) / np.sqrt(1 - eccentricity**2)
    params = batman.TransitParams()
    params.t0, params.per, params.rp = float(times.mean()), 1., 0.1
    params.a, params.inc, params.ecc, params.w = 15., 90., 0., 90.
    params.limb_dark = transit.limb_darkening_law
    params.u = [0.4, 0.2] if params.limb_dark == "quadratic" else [0.5, 0.1, 0.1, -0.1]
    constructor = dict(transit.batman_options)
    if transit.supersampling > 1:
        constructor.update(supersample_factor=transit.supersampling, exp_time=dataset.exposure_days)
    if options:
        constructor.update(options)
    native = batman.TransitModel(params, times, **constructor)
    params.t0, params.per, params.rp = epoch, period, radius
    geometry = float(axis), float(np.degrees(np.arccos(cosinc))), float(eccentricity), float(np.degrees(omega))
    params.a, params.inc, params.ecc, params.w = geometry
    params.u = [point[key] for key in transit.limb_darkening_parameters]
    return native.light_curve(params) - 1., geometry


def _values(spec: RunSpec, reference: dict, named: dict) -> dict:
    """Map named free coordinates and B0-verified fixed and alias values to local names."""
    return {p.name: named[p.canonical_name] if p.canonical_name in named else
            reference["bindings"]["parameters"][p.canonical_name]["value"] for p in spec.parameters}


def check_point(spec: RunSpec, engine: ConfiguredPosterior, legacy: Posterior, reference: dict,
                named: dict) -> dict:
    """Compare B1a diagnostics, group scores and physical values at one named point."""
    theta = np.array([named[name] for name in engine.layout.names], dtype=np.float64)
    physical = _values(spec, reference, named)
    model = legacy.datasimulators.dataset_db["all"]
    old = model.function(np.array([named[name] for name in model.param_model_names_list]))
    means = dict(zip(model.dataset_names_list, old, strict=True))
    entry = legacy.lnposteriors.dataset_db["all"]
    legacy_blobs = entry.function(np.array([named[name] for name in entry.param_model_names_list]))
    np.testing.assert_allclose(engine.with_blobs(theta), legacy_blobs, rtol=2e-12, atol=1e-8)
    np.testing.assert_allclose(engine.log_prior(theta), legacy_blobs[2], atol=1e-10, rtol=0)
    prior_terms = engine.prior_terms(theta)
    for name in engine.layout.names:
        np.testing.assert_allclose(prior_terms[name], legacy.lnpriors.individual["marginal"][name](named[name]),
                                   atol=1e-12, rtol=0)

    scores = {}
    mean_error = transit_error = geometry_error = 0.
    for dataset, transit, calibration, gaussian, visit, bound in zip(
        spec.datasets, spec.transits, spec.calibrations, spec.gaussians,
        engine.predict(theta), engine._visits, strict=True,
    ):
        legacy_components = legacy.model._create_datasimulator(
            legacy.model.get_instmod(dataset_name=dataset.name), legacy.dataset_db[dataset.name],
            get_times_from_datasets=True, dataset_db=legacy.dataset_db,
        )
        component = legacy_components[f"{transit.planet}_tr"]
        old_transit = component.function(np.array([named[name] for name in component.param_model_names_list]))
        direct, geometry = physical_transit(dataset, transit, physical)
        native = bound.transit._params
        geometry_error = max(geometry_error, float(np.max(np.abs(
            np.array(geometry) - np.array([native.a, native.inc, native.ecc, native.w])
        ))))
        np.testing.assert_allclose(geometry, [native.a, native.inc, native.ecc, native.w], atol=1e-12, rtol=0)
        np.testing.assert_allclose(visit.transit, old_transit, atol=1e-12, rtol=0)
        np.testing.assert_allclose(visit.transit, direct, atol=1e-12, rtol=0)
        transit_error = max(transit_error, float(np.max(np.abs(direct - visit.transit))))
        columns = {column.name: column.values for column in dataset.columns}
        dilution = 1 - physical[calibration.contamination]
        offset = physical[calibration.flux_offset] if calibration.flux_offset else 0.
        drift = (physical[calibration.drift] * (columns[dataset.time_column] - calibration.drift_reference_days)
                 if calibration.drift else np.zeros_like(direct))
        expected = dilution * (1 + direct) + (offset + drift)
        variance = columns[dataset.uncertainty_column]**2 + physical[gaussian.jitter_parameter]**2
        residual = columns[dataset.flux_column] - expected
        scored = -0.5 * np.sum(residual**2 / variance + np.log(2 * np.pi * variance))
        np.testing.assert_allclose(visit.mean, means[dataset.name], atol=1e-12, rtol=0)
        np.testing.assert_allclose(visit.mean, expected, atol=1e-12, rtol=0)
        np.testing.assert_allclose(visit.undilute(visit.mean), direct, atol=1e-12, rtol=0)
        np.testing.assert_equal(visit.dilution, dilution)
        np.testing.assert_equal(visit.offset, offset)
        np.testing.assert_allclose(visit.drift, drift, atol=1e-14, rtol=0)
        np.testing.assert_allclose(visit.effective_error, np.sqrt(variance), atol=1e-15, rtol=0)
        np.testing.assert_allclose(visit.residual, residual, atol=1e-12, rtol=0)
        np.testing.assert_allclose(visit.log_likelihood, scored, atol=1e-8, rtol=2e-12)
        scores[dataset.name] = float(scored)
        mean_error = max(mean_error, float(np.max(np.abs(visit.mean - expected))))

    logpost, loglike, logprior = engine.with_blobs(theta)
    np.testing.assert_allclose(sum(scores.values()), loglike, atol=1e-8, rtol=2e-12)
    return {"posterior": logpost, "likelihood": loglike, "prior": logprior, "visit_likelihood": scores,
            "max_mean_error": mean_error, "max_transit_error": transit_error, "max_geometry_error": geometry_error}


def perturbations(case: str, engine: ConfiguredPosterior, nominal: dict) -> tuple[dict, dict]:
    """Exercise one visit calibration, one jitter and one passband-specific binding."""
    local = ("LC_WASP-76_CHEOPS_0", "LC_CHEOPS_inst0") if case == "wasp" else (
        "LC_HD209458_CHEOPS_7", "LC_CHEOPS_inst7"
    )
    changes = {
        "visit_offset": (f"{local[1]}_DeltaF", 2.e-6),
        "visit_jitter": (f"{local[1]}_jitter", 2.e-6),
        "bandpass": ("A_LDC_ldc2", 0.001) if case == "wasp" else ("b_RratT", 0.0001),
    }
    base = engine.predict(np.array([nominal[name] for name in engine.layout.names]))
    points = {}
    evidence = {}
    for label, (parameter, step) in changes.items():
        point = {**nominal, parameter: nominal[parameter] + step}
        points[label] = point
        view = engine.predict(np.array([point[name] for name in engine.layout.names]))
        means = [v.dataset for a, v in zip(base, view, strict=True) if not np.array_equal(a.mean, v.mean)]
        errors = [v.dataset for a, v in zip(base, view, strict=True)
                  if not np.array_equal(a.effective_error, v.effective_error)]
        if label == "visit_offset":
            assert means == [local[0]] and not errors
        elif label == "visit_jitter":
            assert not means and errors == [local[0]]
        else:
            assert means and not errors
            if case == "hd":
                assert all("_TESS_" in name for name in means)
        evidence[label] = {"parameter": parameter, "step": step, "changed_means": means, "changed_errors": errors}
    return points, evidence


def scaling_controls(spec: RunSpec, nominal: dict) -> dict:
    """Time visit-count and row-count controls without regenerating scientific inputs."""
    result = {}
    for dimension, sizes in (("visits", (1, 2, 4)), ("rows", (4, 2, 1))):
        for size in sizes:
            count = size if dimension == "visits" else 1
            datasets = spec.datasets[:count]
            if dimension == "rows":
                dataset, = datasets
                datasets = (replace(dataset, columns=tuple(
                    ObservationColumn(column.name, column.values[::size]) for column in dataset.columns
                )),)
            selected = replace(spec, datasets=datasets, transits=spec.transits[:count],
                               gaussians=spec.gaussians[:count], calibrations=spec.calibrations[:count], auxiliary=())
            engine = ConfiguredPosterior(selected)
            theta = np.array([nominal[name] for name in engine.layout.names])
            samples = {}
            rows = sum(visit.gaussian.flux.size for visit in engine._visits)
            for label, evaluate in (("model", engine.mean), ("likelihood", engine.log_likelihood)):
                evaluate(theta)
                elapsed = []
                for _ in range(5):
                    start = perf_counter_ns()
                    for _ in range(75):
                        evaluate(theta)
                    elapsed.append((perf_counter_ns() - start) / 75)
                samples[label] = {"ns": elapsed, "median_ns": median(elapsed)}
            result[f"{dimension}_{count if dimension == 'visits' else rows}"] = {
                "visits": count, "rows": rows, **samples,
            }
    return result


def main() -> None:
    """Build matching projections, qualify their seeded points and time equivalent workloads."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("wasp", "hd"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    with TemporaryDirectory(prefix="lisa-b1a-") as directory:
        work = Path(directory) / "run"
        work.mkdir()
        config, reference = project(args.case, work)
        start = perf_counter_ns()
        spec = resolve_run(config)
        resolution = perf_counter_ns() - start
        start = perf_counter_ns()
        engine = ConfiguredPosterior(spec)
        configured_build = perf_counter_ns() - start
        with manager._isolate_resolution():
            legacy = Posterior()
            legacy.config_file._allow_authoring = False
            start = perf_counter_ns()
            legacy.configure_posterior(str(config))
            legacy_resolution = perf_counter_ns() - start
            start = perf_counter_ns()
            legacy.create_allfunctions(with_blobs=True)
            legacy_build = perf_counter_ns() - start
            points = {name: data["named_vector"] for name, data in reference["points"].items()}
            np.testing.assert_equal(len(spec.datasets), 14 if args.case == "wasp" else 7)
            np.testing.assert_equal(len(spec.auxiliary), 112 if args.case == "wasp" else 24)
            binding_records = reference["bindings"]["parameters"]
            for parameter in spec.parameters:
                b0 = binding_records[parameter.name]
                if parameter.prior is not None:
                    assert parameter.prior.category == b0["prior"]
                    for key, value in parameter.prior.arguments:
                        np.testing.assert_equal(value, tuple(b0["args"][key]) if isinstance(value, tuple) else b0["args"][key])
                elif parameter.canonical_name == parameter.name:
                    assert parameter.fixed_value == b0["value"]
                else:
                    assert parameter.canonical_name == b0["alias_of"]
            timings = time_points(engine, legacy, (points["fit"], points["orbit_epoch"]))
            extra, scope = perturbations(args.case, engine, points["fit"])
            points.update(extra)
            comparisons = {name: check_point(spec, engine, legacy, reference, point) for name, point in points.items()}
            for name in ("fit", "orbit_epoch", "phase_amplitude"):
                point = points[name]
                views = engine.predict(np.array([point[key] for key in engine.layout.names]))
                checks = reference["points"][name]["selected_visits"]
                for view in views:
                    if view.dataset in checks:
                        assert array_summary(view.transit) == checks[view.dataset]["components"]["b_tr"]
            scaling = scaling_controls(spec, points["fit"])
        report = {"case": args.case, "configured_resolve_ns": resolution, "configured_build_ns": configured_build,
                  "legacy_resolve_ns": legacy_resolution, "legacy_build_ns": legacy_build,
                  "scored_datasets": len(spec.datasets), "auxiliary_datasets": len(spec.auxiliary),
                  "free_parameters": len(engine.layout.names),
                  "observation_counts": {visit.dataset.name: visit.gaussian.flux.size for visit in engine._visits},
                  "compared": comparisons, "perturbation_scope": scope, "timing": timings,
                  "scaling": scaling, "platform": platform.platform(),
                  "versions": {package: version(package) for package in ("numpy", "pandas", "batman-package")}}
        with output.open("x") as stream:
            json.dump(report, stream, indent=2, allow_nan=False)
            stream.write("\n")


def time_points(engine: ConfiguredPosterior, legacy: Posterior, points: tuple[dict, ...]) -> dict:
    """Time isolated deterministic, Gaussian and posterior calls with prepacked vectors."""
    output = {}
    legacy_callbacks = (legacy.datasimulators.dataset_db["all"], legacy.lnlikelihoods.dataset_db["all"],
                        legacy.lnposteriors.dataset_db["all"])
    new = tuple(np.array([point[name] for name in engine.layout.names]) for point in points)
    for label, configured_call, old in zip(("model", "likelihood", "posterior"),
                                           (engine.mean, engine.log_likelihood, engine.with_blobs),
                                           legacy_callbacks, strict=True):
        prior = tuple(np.array([point[name] for name in old.param_model_names_list]) for point in points)
        for backend, call, vectors in (("configured", configured_call, new), ("legacy", old.function, prior)):
            start = perf_counter_ns()
            call(vectors[0])
            first = perf_counter_ns() - start
            for vector in vectors:
                call(vector)
            samples = {}
            for mode, sequence in (("fixed", vectors[:1]), ("alternating", vectors)):
                elapsed = []
                for _ in range(7):
                    start = perf_counter_ns()
                    for i in range(90):
                        call(sequence[i % len(sequence)])
                    elapsed.append((perf_counter_ns() - start) / 90)
                samples[mode] = {"ns": elapsed, "median_ns": median(elapsed)}
            output[f"{backend}_{label}"] = {"first_ns": first, **samples}
    return output


if __name__ == "__main__":
    main()
