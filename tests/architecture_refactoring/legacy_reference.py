"""Reproduce the two R01 legacy posteriors through the public LISA reader."""

import argparse
from collections.abc import Callable, Iterator
from contextlib import chdir, contextmanager
from hashlib import sha256
from importlib.metadata import PackageNotFoundError, version
import json
from math import fsum
import os
from pathlib import Path
import platform
from pprint import pformat
import runpy
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

from loguru import logger
import numpy as np
import pandas as pd
import scipy

from lisa import Posterior


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def read_verified(path, expected):
    content = path.read_bytes()
    actual = sha256(content).hexdigest()
    if actual != expected:
        raise ValueError(f"{path}: expected SHA-256 {expected}, found {actual}")
    return content


def prepare_config(case, fixture, scratch):
    """Make a current-syntax configuration from a verified example in scratch."""
    example = REPO / fixture["example"]
    data = scratch / "data"
    data.mkdir()
    for filename, digest in fixture["data_sha256"].items():
        source = example / "data" / filename
        (data / filename).write_bytes(read_verified(source, digest))

    source_config = scratch / "example_config.py"
    source_config.write_bytes(read_verified(example / "config_file.py", fixture["config_sha256"]))
    # HELIOS computes data-dependent prior bounds relative to its working directory.
    options = runpy.run_path(str(source_config))
    helpers = {"pd", "np", "os", "dico_df", "datatype", "file_name", "path_data_folder"}
    options = {
        name: value for name, value in options.items()
        if not name.startswith("__") and name not in helpers
    }
    options.update(run_folder=str(scratch), data_folder=str(data))
    if case == "wasp-151":
        priors = options.pop("priors")
        options["joint_priors"] = priors.pop("joint_prior")

        def remove_empty_joint_refs(section):
            for value in section.values():
                if isinstance(value, dict):
                    if "joint_prior_ref" in value:
                        if value.pop("joint_prior_ref") is not None:
                            raise ValueError("Unexpected nonempty legacy joint_prior_ref")
                    else:
                        remove_empty_joint_refs(value)

        remove_empty_joint_refs(priors)
        options["individual_priors"] = priors

    # NumPy scalar bounds from HELIOS are literal Python numbers in the generated file.
    options = json.loads(json.dumps(options, default=lambda scalar: scalar.item(), allow_nan=False))
    config = scratch / "config_file.py"
    config.write_text("".join(f"{key} = {pformat(value, sort_dicts=False)}\n" for key, value in options.items()))
    return config, options


def check_ingestion(posterior, expected_files):
    """Exercise the normal table reader directly before building the evaluators."""
    observed = {}
    for dataset in posterior.dataset_db.get_datasets():
        table = dataset.load_dataset_content()
        columns = [dataset.time_column_name, dataset.data_column_name, dataset.data_err_column_name]
        if table.empty or not np.isfinite(table[columns].to_numpy(dtype=float)).all():
            raise ValueError(f"{dataset.filename}: empty table or nonfinite observations")
        if "inst_flag" not in table or dataset.is_dataset_content_stored:
            raise ValueError(f"{dataset.filename}: unexpected public reader metadata")
        observed[dataset.filename] = {
            "dataset": dataset.dataset_name,
            "instrument_category": dataset.instrument.full_category,
            "rows": len(table),
            "columns": list(table.columns),
            "observation_columns": columns,
        }
    if set(observed) != set(expected_files):
        raise ValueError(f"Unexpected ingested files: {list(observed)}")
    return observed


@contextmanager
def open_reference(
    case: str,
    fixture: dict,
    *,
    with_blobs: bool = True,
    prepare: Callable[[str, dict, Path], tuple[Path, dict]] = prepare_config,
) -> Iterator[tuple[Posterior, dict, dict]]:
    """Build a legacy posterior and keep its verified scratch data alive.

    Parameters
    ----------
    case : str
        Key of the R01 fixture.
    fixture : dict
        Configuration path, hashes, named free values and expected densities
        from reference_inputs.json.
    with_blobs : bool, optional
        Select the legacy posterior return convention.
    prepare : callable, optional
        Stage the fixture and return its configuration path and resolved
        options. Derived fixtures can use the same public construction path.

    Yields
    ------
    posterior : Posterior
        Configured evaluators with their own mutable state.
    options : dict
        Resolved configuration, with absolute temporary paths.
    ingestion : dict
        Public-reader observations by input filename.

    Raises
    ------
    ValueError
        If provenance, ingestion metadata or configuration integrity differs.
    RuntimeError
        If configuration attempts to prompt.

    Notes
    -----
    Changes the process working directory for the context and restores it
    on exit. Use in serial or in separate processes.
    """
    with TemporaryDirectory(prefix=f"lisa-{case}-") as directory, chdir(directory):
        # macOS may report the same temporary path through /var or /private/var.
        scratch = Path(directory).resolve()
        config, options = prepare(case, fixture, scratch)
        original_config = config.read_bytes()
        with patch("builtins.input", side_effect=RuntimeError("Reference config attempted to prompt")):
            posterior = Posterior()
            posterior.configure_posterior(str(config))
            ingestion = check_ingestion(posterior, fixture["data_sha256"])
            posterior.create_allfunctions(with_blobs=with_blobs)
        if config.read_bytes() != original_config:
            raise ValueError("LISA modified the staged configuration")
        yield posterior, options, ingestion


def evaluate(case: str, fixture: dict) -> dict:
    """Return the R01 report for one case and enforce its planning references.

    Parameters
    ----------
    case : str
        Fixture key.
    fixture : dict
        Verified input manifest fields for this case.

    Returns
    -------
    dict
        Configuration, ingestion metadata, ordered unit-bearing parameters
        and natural-log densities at the stored named vector.

    Raises
    ------
    ValueError
        If the input provenance or active free-parameter layout changed.
    AssertionError
        If reference densities exceed the approved tolerances.
    """
    with open_reference(case, fixture) as (posterior, options, ingestion):
        scratch = Path.cwd()

        named_values = fixture["named_vector"]
        entry = posterior.lnposteriors.dataset_db["all"]
        names = entry.param_model_names_list
        if set(names) != set(named_values) or len(names) != len(named_values):
            raise ValueError(f"{case}: unexpected free-parameter layout: {names}")
        theta = np.array([named_values[name] for name in names])
        logp, loglike, logprior = entry.function(theta)
        per_dataset = {
            label: float(callable_entry.function(
                np.array([named_values[name] for name in callable_entry.param_model_names_list])
            ))
            for label, callable_entry in sorted(posterior.lnlikelihoods.dataset_db.items())
            if label != "all"
        }
        results = {
            "posterior": float(logp),
            "likelihood": float(loglike),
            "prior": float(logprior),
            "sum_of_dataset_likelihoods": fsum(per_dataset.values()),
        }
        for key, reference in fixture["planning_results"].items():
            atol = 1e-10 if key == "prior" else 1e-8
            rtol = 1e-12 if key == "prior" else 1e-11
            np.testing.assert_allclose(results[key], reference, atol=atol, rtol=rtol, err_msg=f"{case} {key}")

        units = {
            parameter.full_name: parameter.unit
            for parameter in posterior.model.get_list_params(main=True, free=True, recursive=True)
        }
        for key in ("run_folder", "data_folder"):
            options[key] = str(Path(options[key]).relative_to(scratch))
        return {
            "configuration": options,
            "public_ingestion": ingestion,
            "ordered_parameters": [
                {"name": name, "unit": units[name], "value": named_values[name]} for name in names
            ],
            "results": results,
            "dataset_log_likelihoods": per_dataset,
        }


def environment():
    packages = (
        "numpy", "scipy", "pandas", "george", "celerite2", "batman-package", "radvel",
        "emcee", "astropy", "loguru", "dill", "PyAstronomy", "PyTransit", "numba",
        "llvmlite", "ldtk", "kelp", "jax", "jaxlib", "arviz", "matplotlib", "h5py",
    )
    versions = {}
    for package in packages:
        try:
            versions[package] = version(package)
        except PackageNotFoundError:
            versions[package] = None
    libraries = {}
    for package, config in (("numpy", np.show_config), ("scipy", scipy.show_config)):
        libraries[package] = {
            kind: {key: info[key] for key in ("name", "version", "openblas configuration") if key in info}
            for kind, info in config(mode="dicts")["Build Dependencies"].items()
        }
    threads = (
        "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
        "MKL_NUM_THREADS", "NUMBA_NUM_THREADS", "PYTHONHASHSEED",
    )
    return {
        "platform": platform.platform(),
        "python": platform.python_version(),
        "versions": versions,
        "numerical_libraries": libraries,
        "launch_settings": {key: os.environ.get(key) for key in threads},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=("helios", "wasp-151"), help="Evaluate one case (default: both)")
    args = parser.parse_args()
    logger.remove()
    logger.add(sys.stderr, level="WARNING")
    if pd.__version__ != "2.3.3":
        parser.error(f"the qualified reference uses pandas 2.3.3 (found {pd.__version__})")
    inputs = json.loads((HERE / "reference_inputs.json").read_text())
    cases = {args.case: inputs["cases"][args.case]} if args.case else inputs["cases"]
    output = {
        "reference_commit": inputs["reference_commit"],
        "environment": environment(),
        "cases": {case: evaluate(case, fixture) for case, fixture in cases.items()},
    }
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
