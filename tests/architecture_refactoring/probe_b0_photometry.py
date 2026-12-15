"""Capture read-only Milestone B legacy photometry evidence in scratch.

Run one case per interpreter. The inputs are trusted local configuration and
prior files. Reports contain metadata and summaries of relative-flux arrays.
"""

import argparse
from collections import defaultdict
from contextlib import chdir
import csv
from hashlib import file_digest, sha256
from importlib.metadata import version
import inspect
import os
import json
from pathlib import Path
import platform
import resource
import runpy
import shutil
from statistics import median
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter
from unittest.mock import patch
import warnings

from celerite2 import GaussianProcess, terms
import dill
from loguru import logger
import numpy as np
from scipy.interpolate import SmoothBivariateSpline, UnivariateSpline

from lisa import Posterior
from lisa.posterior.core.config_file import ConfigFile
from lisa.posterior.core.model.datasim_docfunc import DatasimDocFunc


SEED = 42076
ROOT = Path(__file__).resolve().parents[2]


def fingerprint(path: Path) -> dict:
    """Return size in bytes and SHA-256 for a read-only input file."""
    with path.open("rb") as source:
        return {"bytes": path.stat().st_size, "sha256": file_digest(source, "sha256").hexdigest()}


def array_summary(values: np.ndarray) -> dict:
    """Summarize a one-dimensional float array and hash its little-endian bytes."""
    values = np.asarray(values, dtype="<f8")
    if values.ndim != 1 or not np.isfinite(values).all():
        raise ValueError(f"Expected a finite one-dimensional array, got {values.shape}")
    return {"size": values.size, "sha256": sha256(values.tobytes()).hexdigest(),
            "min": float(values.min()), "max": float(values.max()),
            "rms": float(np.sqrt(np.mean(values**2)))}


def fitted_vector(source: Path, case: str, names: list[str]) -> tuple[dict, dict]:
    """Read trusted named fit values and verify exploration identities.

    Parameters
    ----------
    source : pathlib.Path
        Original configuration path beside the existing analysis outputs.
    case : {'wasp', 'hd'}
        Select the current run's fit and exploration metadata formats.
    names : list of str
        Expected active legacy free-parameter identities.

    Returns
    -------
    values, provenance : dict
        Fit coordinates in physical model units keyed by name, and file hashes
        with any extra fit labels. Chain-era prior equality is unverified.

    Raises
    ------
    ValueError
        If identities differ or a fitted coordinate is absent or not finite.
    """
    outputs = source.parent / "outputs"
    exploration = outputs / "exploration/pickles"
    analysis = outputs / "chain_analysis"
    if case == "wasp":
        names_path = exploration / "WASP-76_param_names.json"
        values_path = analysis / "tables/fittedvalues_burninrun.tsv"
        saved_names = json.loads(names_path.read_text())
        with values_path.open() as stream:
            fitted = {row[""]: float(row["median"]) for row in csv.DictReader(stream, delimiter="\t")}
    else:
        names_path = exploration / "HD209458_l_param_name_initrun.pk"
        values_path = analysis / "pickles/HD209458_fitted_values_initrun.pk"
        saved_names = dill.loads(names_path.read_bytes())
        values = dill.loads(values_path.read_bytes())
        fitted = dict(zip(values["l_param"], values["array"], strict=True))
    if len(set(saved_names)) != len(saved_names) or set(saved_names) != set(names):
        raise ValueError("Saved exploration names differ from the current likelihood names")
    if set(names) - fitted.keys() or not all(np.isfinite(fitted[name]) for name in names):
        raise ValueError("Missing or nonfinite fitted coordinates")
    return ({name: float(fitted[name]) for name in sorted(names)},
            {"files": {p.name: fingerprint(p) for p in (names_path, values_path)},
             "extra_fit_names": sorted(fitted.keys() - set(names))})


def vector(entry: DatasimDocFunc, named: dict) -> np.ndarray:
    """Pack a named physical point in a generated entry's local order.

    Parameters
    ----------
    entry : DatasimDocFunc
        Generated callable with authoritative local parameter names.
    named : dict
        Model values indexed by canonical legacy physical name.

    Returns
    -------
    numpy.ndarray
        Float64 coordinates with shape (number of entry parameters,).
    """
    return np.array([named[name] for name in entry.param_model_names_list])


def capture_parameters(posterior: Posterior, options: dict) -> dict:
    """Record actual legacy names, units, fixed bindings and active prior records."""
    parameters = {}
    for parameter in posterior.model.get_list_params(main=True, no_duplicate=False, recursive=True):
        record = {"unit": parameter.unit, "free": parameter.free}
        if parameter.is_a_duplicate:
            # full_name follows the duplicate, so use the local configured name.
            name = parameter.get_name(include_prefix=True, recursive=True, force_no_duplicate=True)
            record["alias_of"] = parameter.duplicate.full_name
        else:
            name = parameter.full_name
            if parameter.free:
                record.update(prior=parameter.prior_category, args=parameter.prior_args,
                              joint=parameter.joint_prior_ref)
            else:
                record["value"] = parameter.value
        parameters[name] = record
    return {"parameters": parameters, "configured_aliases": options["duplicates"],
            "configured_frozen": options["frozen_values"],
            "configured_joint_priors": options["joint_priors"]}


def reconstruct_stages(base: dict, data: dict, indicators: dict, decor: dict) -> tuple[dict, dict]:
    """Apply the legacy cubic fits independently to observed residuals.

    Parameters
    ----------
    base, data, indicators : dict
        Aligned observed-coordinate arrays keyed by visit or indicator. Flux
        is dimensionless relative flux. Indicator coordinates use file units.
    decor : dict
        Visit matches, SciPy spline methods and execution order.

    Returns
    -------
    corrected, stages : dict
        Final means keyed by visit and summary statistics for each added
        correction keyed by stage and visit. The input base arrays are retained.
    """
    corrected = {name: values.copy() for name, values in base.items()}
    stages = {}
    for name in decor["order_models"]:
        stage = decor["model_definitions"][name]
        matches = stage["match datasets"]
        residual = np.concatenate([data[visit]["data"] - corrected[visit] for visit in matches])
        centered = residual - residual.mean()
        kwargs = stage["spline_kwargs"]
        if stage["spline_type"] == "UnivariateSpline":
            x = np.concatenate([indicators[ind]["data"] for ind in matches.values()])
            order = np.argsort(x)
            spline = UnivariateSpline(x[order], (residual[order] - residual[order].mean()), **kwargs)
            updates = {visit: spline(indicators[ind]["data"]) for visit, ind in matches.items()}
        elif stage["spline_type"] == "SmoothBivariateSpline":
            x, y = (np.concatenate([indicators[ind[axis]]["data"] for ind in matches.values()])
                    for axis in ("X", "Y"))
            spline = SmoothBivariateSpline(x, y, centered, **kwargs)
            updates = {visit: spline(indicators[ind["X"]]["data"],
                                     indicators[ind["Y"]]["data"], grid=False)
                       for visit, ind in matches.items()}
        else:
            raise ValueError(f"Unexpected reference stage {stage['spline_type']}")
        stages[name] = {}
        for visit, delta in updates.items():
            stages[name][visit] = array_summary(delta)
            corrected[visit] += delta
    return corrected, stages


def inspect_point(posterior: Posterior, options: dict, named: dict) -> dict:
    """Capture component and likelihood diagnostics at one named point.

    Parameters
    ----------
    posterior : Posterior
        Generated legacy entry points and datasets for one current run.
    options : dict
        Loaded scientific configuration sections.
    named : dict
        Free-parameter values keyed by legacy name in physical model units.

    Returns
    -------
    dict
        Scalar log densities, relative-flux component summaries, independent
        checks of group scoring and the declared-order experiment.

    Raises
    ------
    ValueError
        For unsupported probe inputs or nonfinite model evaluations.
    AssertionError
        If replayed models or scores disagree with the emitted likelihood.
    """
    entry = posterior.lnposteriors.dataset_db["all"]
    joint = posterior.lnlikelihoods.dataset_db["all"]
    function = joint.function
    env = function.__globals__
    labels = env["l_dataset_name"]
    like_theta = vector(joint, named)
    base = dict(zip(labels, env["datasim_func_alldst"](like_theta[env["l_idx_param_dtsim"]]), strict=True))
    data = env["dataset_kwargs"]
    decor = options["decorrelation_likelihood_LC"]
    stage_order = [key.removeprefix("spline_kargs_LC_") for key in function.__code__.co_names
                   if key.startswith("spline_kargs_LC_")]
    if set(stage_order) != set(decor["order_models"]):
        raise ValueError(f"Unexpected emitted stage names: {stage_order}")
    corrected, stages = reconstruct_stages(base, data, env["inddataset_kwargs"],
                                          {**decor, "order_models": stage_order})
    declared_mean, _ = reconstruct_stages(base, data, env["inddataset_kwargs"], decor)
    noise = [key.removeprefix("format_simdata_") for key in env if key.startswith("format_simdata_")]
    if len(noise) != 1:
        raise ValueError(f"Unexpected noise configuration: {noise}")
    category = noise[0]
    format_key = f"format_simdata_{category}"
    original_format = env[format_key]
    actual = {}

    def record_simdata(sim_data):
        actual.update(zip(labels, sim_data, strict=True))
        return original_format(sim_data)

    with patch.dict(env, {format_key: record_simdata}):
        logpost, loglike, logprior = map(float, entry.function(vector(entry, named)))
    if not np.isfinite([logpost, loglike, logprior]).all():
        raise ValueError(f"Nonfinite reference point: {logpost}, {loglike}, {logprior}")
    for visit in labels:
        np.testing.assert_allclose(actual[visit], corrected[visit], atol=2e-13, rtol=0)
    residuals = {visit: data[visit]["data"] - corrected[visit] for visit in labels}
    component_summaries = {}
    for visit in labels:
        component_summaries[visit] = {}
        models = posterior.model._create_datasimulator(
            posterior.model.get_instmod(dataset_name=visit), posterior.dataset_db[visit],
            get_times_from_datasets=True, dataset_db=posterior.dataset_db,
        )
        for part in ("b", "b_tr", "b_pc", "b_occ", "contam", "inst_var"):
            if part in models:
                component = models[part]
                values = np.broadcast_to(component.function(vector(component, named)), base[visit].shape)
                component_summaries[visit][part] = array_summary(values)
                if part == "b_pc" and "b_A2" in named:
                    first = component.function(vector(component, {**named, "b_A2": 0.0}))
                    second = component.function(vector(component, {**named, "b_A1": 0.0, "b_Foffset": 0.0}))
                    np.testing.assert_allclose(first + second, values, atol=2e-15, rtol=0)
                    component_summaries[visit].update(gauss1=array_summary(first), gauss2=array_summary(second))
    loglike_groups = {}
    gp_predictions = {}
    subset_differences = {}
    for visit in labels:
        key = f"{visit}_decorr_like"
        if key in posterior.datasimulators.dataset_db:
            diagnostic = posterior.datasimulators.dataset_db[key]
            correction = diagnostic.function(vector(diagnostic, named))
            if correction is not None:
                subset_differences[visit] = float(np.max(np.abs(correction - (corrected[visit] - base[visit]))))
    if category == "GP1D":
        grouped = inspect.getclosurevars(env["lnlike_GP1D"]).nonlocals["dico_func"]
        simulated = original_format(list(corrected.values()))
        params = env["format_param_GP1D"](like_theta)
        observed = env["format_datasetkwargs_GP1D"](data)
        loglike_groups = {name: float(term(params[name], simulated[name], observed[name]))
                          for name, term in grouped.items()}
        group_indices = inspect.getclosurevars(original_format).nonlocals["dico_idx_datasim"]
        for name, indices in group_indices.items():
            members = [labels[i] for i in indices]
            times, errors, residual = [], [], []
            for visit in members:
                times.append(data[visit]["time"])
                instrument_model = posterior.model.get_instmod_fullname(dataset_name=visit)
                errors.append(data[visit]["data_err"]**2 + named[f"{instrument_model}_jitter"]**2)
                residual.append(residuals[visit])
            time = np.concatenate(times)
            order = np.argsort(time)
            gp = GaussianProcess(terms.RotationTerm(
                sigma=named[f"{name}_A"], period=named["GPCH_P"], Q0=named[f"{name}_Q0"],
                dQ=named[f"{name}_dQ"], f=named[f"{name}_f"],
            ))
            gp.compute(time[order], diag=np.concatenate(errors)[order])
            y = np.concatenate(residual)[order]
            np.testing.assert_allclose(gp.log_likelihood(y), loglike_groups[name], atol=1e-8, rtol=0)
            grid = np.linspace(times[0][0], times[0][-1], 17)
            mean, variance = gp.predict(y, grid, return_var=True)
            legacy, legacy_std = posterior.compute_model(
                grid, members[0], vector(entry, named), entry.param_model_names_list, key_obj="GP",
            )
            gp_predictions[name] = {
                "grid_visit": members[0], "grid_days": array_summary(grid),
                "mean": array_summary(mean), "variance": array_summary(variance),
                "legacy_mean_max_difference": float(np.max(np.abs(legacy - mean))),
                "legacy_std_max_difference": float(np.max(np.abs(legacy_std - np.sqrt(variance)))),
            }
    else:
        noise_config = options["gaussian_models"]
        for visit, residual in residuals.items():
            binding = f"LC_CHEOPS_inst{visit.rsplit('_', 1)[1]}"
            if noise_config[binding]["args"]["jitter_type"] != "additive":
                raise ValueError("Expected additive Gaussian jitter")
            variance = data[visit]["data_err"]**2 + named[f"{binding}_jitter"]**2
            loglike_groups[visit] = float(-0.5 * np.sum(residual**2 / variance + np.log(2 * np.pi * variance)))
    np.testing.assert_allclose(sum(loglike_groups.values()), loglike, atol=1e-8, rtol=1e-12)
    prior_terms = {name: float(term(named[name])) for name, term in
                   posterior.lnpriors.individual["marginal"].items() if name in named}
    np.testing.assert_allclose(sum(prior_terms.values()), logprior, atol=1e-10, rtol=0)
    declared_like = env[f"lnlike_{category}"](
        sim_data=original_format(list(declared_mean.values())),
        param_noisemodel=env[f"format_param_{category}"](like_theta),
        datasets_kwargs=env[f"format_datasetkwargs_{category}"](data),
    )
    return {
        "emitted_stage_order": stage_order, "declared_stage_order": decor["order_models"],
        "declared_order_likelihood": float(declared_like),
        "declared_order_max_difference": max(float(np.max(np.abs(declared_mean[visit] - corrected[visit])))
                                             for visit in labels),
        "prior_terms": prior_terms, "gp_predictions": gp_predictions,
        "subset_correction_max_differences": subset_differences,
        "named_vector": named, "posterior": logpost, "likelihood": loglike, "prior": logprior,
        "likelihood_groups": loglike_groups, "components": component_summaries, "stages": stages,
        "base_mean": {visit: array_summary(values) for visit, values in base.items()},
        "corrected_mean": {visit: array_summary(values) for visit, values in corrected.items()},
        "residuals": {visit: array_summary(values) for visit, values in residuals.items()},
    }


def benchmark(posterior: Posterior, vectors: list[np.ndarray], samples: int) -> dict:
    """Time the real generated posterior and attribute native fit and noise costs.

    Parameters
    ----------
    posterior : Posterior
        Configured legacy entry producing likelihood and prior blobs.
    vectors : list of numpy.ndarray
        Valid float64 physical points in the joint entry's parameter order.
    samples : int
        Number of repeated and alternating evaluations in each timing pass.

    Returns
    -------
    dict
        Wall-clock samples and medians in seconds for warmed calls. The
        separately instrumented pass measures calls inside the joint likelihood.
    """
    entry = posterior.lnposteriors.dataset_db["all"]
    joint = posterior.lnlikelihoods.dataset_db["all"]
    env = joint.function.__globals__
    for item in vectors:
        entry.function(item)

    def time_calls(sequence: list[np.ndarray]) -> list[float]:
        times = []
        for i in range(samples):
            start = perf_counter()
            entry.function(sequence[i % len(sequence)])
            times.append(perf_counter() - start)
        return times

    fixed = time_calls(vectors[:1])
    varying = time_calls(vectors)
    within = defaultdict(float)
    stage_order = [key.removeprefix("spline_kargs_LC_") for key in joint.function.__code__.co_names
                   if key.startswith("spline_kargs_LC_")]
    stage_index = 0

    def watcher(key, original):
        def measured(*args, **kwargs):
            nonlocal stage_index
            start = perf_counter()
            result = original(*args, **kwargs)
            elapsed = perf_counter() - start
            within[key] += elapsed
            if key in ("UnivariateSpline", "SmoothBivariateSpline"):
                within[f"fit_{stage_order[stage_index]}"] = elapsed
                stage_index += 1
            return result
        return measured

    keys = [key for key in env if key in ("datasim_func_alldst", "UnivariateSpline", "SmoothBivariateSpline")
            or key.startswith("lnlike_") and callable(env[key])]
    attribution = defaultdict(list)
    with patch.dict(env, {key: watcher(key, env[key]) for key in keys}):
        for i in range(samples):
            within.clear()
            stage_index = 0
            entry.function(vectors[i % len(vectors)])
            if stage_index != len(stage_order):
                raise ValueError(f"Expected {len(stage_order)} fits, observed {stage_index}")
            for key, elapsed in within.items():
                attribution[key].append(elapsed)
    return {"fixed_seconds": fixed, "varying_seconds": varying,
            "attributed_seconds": dict(attribution),
            "medians_seconds": {"fixed": median(fixed), "varying": median(varying),
                                **{key: median(values) for key, values in attribution.items()}}}


def capture(source: Path, case: str, samples: int) -> dict:
    """Run a seeded read-only probe of a reviewed current configuration.

    Parameters
    ----------
    source : pathlib.Path
        Trusted analysis configuration. Its bytes are copied into scratch.
    case : {'wasp', 'hd'}
        Select the expected input provenance and point perturbations.
    samples : int
        Number of warmed evaluations per timing mode.

    Returns
    -------
    dict
        Input provenance, resolved scientific records, numeric scores and timing.

    Notes
    -----
    Owns the scratch run directory and config log sink. It temporarily changes
    the current directory and consumes NumPy's global RNG as legacy config does.
    Run one case per interpreter.
    """
    with TemporaryDirectory(prefix="lisa-b0-") as directory:
        root = Path(directory)
        work = root / "run"
        work.mkdir()
        relative_priors = source.parent.parent / "priors_definition"
        if relative_priors.is_dir():
            (root / "priors_definition").symlink_to(relative_priors)
        staged = work / source.name
        shutil.copyfile(source, staged)
        config_hash = fingerprint(source)
        calls = 0

        def read_config(config, **kwargs):
            nonlocal calls, options
            calls += 1
            options = runpy.run_path(config.path, init_globals={
                "logger": logger, "sinkid_file_config": sink,
            })
            options["run_folder"] = str(work)
            return options

        options = {}
        np.random.seed(SEED)
        with chdir(work), logger.contextualize(probe="b0"):
            sink = logger.add(work / "config.log", level="WARNING")
            try:
                with patch.object(ConfigFile, "_read_configfile", read_config):
                    posterior = Posterior()
                    posterior.config_file._allow_authoring = False
                    start = perf_counter()
                    posterior.configure_posterior(str(staged))
                    resolve_seconds = perf_counter() - start
                start = perf_counter()
                posterior.create_allfunctions(with_blobs=True)
                build_seconds = perf_counter() - start
                entry = posterior.lnposteriors.dataset_db["all"]
                named, fit = fitted_vector(source, case, entry.param_model_names_list)
                points = {"fit": named}
                changes = (("orbit_epoch", "b_tic", 2e-5), (
                    "phase_amplitude", "b_A1" if case == "wasp" else "b_ACH", 3e-6))
                for label, key, delta in changes:
                    points[label] = {**named, key: named[key] + delta}
                with warnings.catch_warnings(record=True) as captured:
                    warnings.simplefilter("always")
                    results = {label: inspect_point(posterior, options, point)
                               for label, point in points.items()}
                    timing = benchmark(posterior, [vector(entry, point) for point in points.values()], samples)
                if fingerprint(staged) != config_hash:
                    raise RuntimeError("Staged configuration changed")
                data_folder = Path(options["data_folder"]).expanduser()
                paths = {Path(options[key]).resolve() for key in
                         ("pk_file", "filepath_planet_parameters", "filepath_stellar_parameters") if key in options}
                inputs = {name: fingerprint(data_folder / name) for name in sorted(options["l_dataset"])}
                for name, info in inputs.items():
                    dataset = posterior.dataset_db[Path(name).stem]
                    info["rows"] = len(dataset.get_time())
                return {
                    "revision": subprocess.check_output(["git", "-C", str(ROOT), "rev-parse", "HEAD"], text=True).strip(),
                    "platform": platform.platform(), "python": platform.python_version(),
                    "versions": {package: version(package) for package in
                                 ("numpy", "pandas", "scipy", "astropy", "dill", "uncertainties",
                                  "batman-package", "celerite2", "emcee", "h5py", "kelp", "jax")},
                    "configuration": config_hash, "config_executions": calls, "seed": SEED,
                    "hash_seed": os.environ.get("PYTHONHASHSEED"),
                    "dependencies": {path.name: fingerprint(path) for path in sorted(paths)},
                    "fit_source": fit, "data": inputs,
                    "bindings": capture_parameters(posterior, options),
                    "results": results, "timing": {**timing, "configure_seconds": resolve_seconds,
                        "build_seconds": build_seconds, "max_rss_native": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss},
                    "warnings": sorted({f"{item.category.__name__}: {item.message}" for item in captured}),
                }
            finally:
                logger.remove(sink)


def main() -> None:
    """Write a JSON report to the explicitly selected scratch destination."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("wasp", "hd"))
    parser.add_argument("config", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--samples", type=int, default=13)
    args = parser.parse_args()
    if args.samples < 1:
        parser.error("--samples must be positive")
    result = capture(args.config.resolve(strict=True), args.case, args.samples)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False, default=str)
        stream.write("\n")


if __name__ == "__main__":
    main()
