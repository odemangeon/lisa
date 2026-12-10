"""Derive minimal, runnable EulerCam transit fixtures for R03 and later tests.

The fixture builder filters the qualified WASP-151 inputs and configuration in
scratch. It preserves the native time/flux columns, parameter definitions, and
two-visit aliases. Named points are in legacy sampled coordinates, independent
of a callable's slot order.
"""

from collections.abc import Iterator
from contextlib import contextmanager
import json
from pathlib import Path
from pprint import pformat
from typing import Literal

from lisa import Posterior

from .legacy_reference import HERE, open_reference, prepare_config


VisitCount = Literal[1, 2]
FILES = ("LC_WASP-151_EulerCam.txt", "LC_WASP-151_EulerCam_1.txt")
INSTRUMENTS = ("LC_EulerCam_inst0", "LC_EulerCam_inst1")
FREE_NAMES = (
    "b_P", "b_tic", "b_ecosw", "b_esinw", "b_cosinc", "b_Rrat", "A_rho",
    "A_LDNG_ldc1", "A_LDNG_ldc2", "LC_EulerCam_inst0_DeltaF", "LC_EulerCam_inst0_jitter",
)


def _prepare_euler_cam(case: str, fixture: dict, scratch: Path) -> tuple[Path, dict]:
    """Write a current-syntax configuration for the selected EulerCam visits.

    Parameters
    ----------
    case : str
        Derived case label supplied by the common reference context.
    fixture : dict
        WASP-151 manifest restricted to the desired input-file hashes.
    scratch : Path
        Active working directory used for verified observation copies.

    Returns
    -------
    path : Path
        Staged Python configuration for the public Posterior builder.
    options : dict
        Scientific settings plus absolute scratch paths.

    Raises
    ------
    ValueError
        If an input file fails the R01 hash check.
    KeyError
        If the pinned source lacks a required setting.
    """
    path, source = prepare_config("wasp-151", fixture, scratch)
    instruments = INSTRUMENTS[:len(fixture["data_sha256"])]
    short_names = [name.removeprefix("LC_EulerCam_") for name in instruments]
    original_visits = source["d_inst_model_def"]["LC"]["EulerCam"]
    visits = {visit: name for visit, name in original_visits.items() if name in short_names}

    keys = ("object_name", "run_folder", "data_folder", "model_category", "stars", "planets", "joint_priors",
            "decorrelation_likelihood_LC")
    options = {key: source[key] for key in keys}
    options["l_dataset"] = list(fixture["data_sha256"])
    options["d_inst_model_def"] = {"LC": {"EulerCam": visits}}
    noise = source["d_noise_model_def"]["LC"]["EulerCam"]
    options["d_noise_model_def"] = {"LC": {"EulerCam": {name: noise[name] for name in short_names}}}

    for key in ("orbital_model", "transit_model"):
        model = source[key]["b"]
        options[key] = {"b": {
            **model,
            "model4instrument": {name: model["model4instrument"][name] for name in instruments},
        }}
    # The LC loader requires these sections even for a transit-only run.
    for key in ("phasecurve_model", "occultation_model"):
        options[key] = {"b": {"do": False, "model_definitions": {}, "model4instrument": {}}}

    ld = source["LDs"]["A"]
    options["LDs"] = {"A": {
        **{name: ld[name] for name in instruments},
        "LD_models": {"LDNG": ld["LD_models"]["LDNG"]},
    }}
    for key in ("SuperSamps_LC", "gaussian_models", "decorrelation_model_LC"):
        options[key] = {name: source[key][name] for name in instruments}
    options["polynomial_model_LC"] = {name: source["polynomial_model_LC"][name] for name in ("A", *instruments)}

    frozen = [f"{name}_contam" for name in instruments]
    options["frozens"] = [name for name in source["frozens"] if name in frozen]
    options["frozen_values"] = {name: source["frozen_values"][name] for name in frozen}
    options["duplicates"] = {
        anchor: aliases for anchor, aliases in source["duplicates"].items()
        if len(instruments) == 2 and anchor in ("LC_EulerCam_inst0_DeltaF", "LC_EulerCam_inst0_jitter")
    }
    priors = source["individual_priors"]
    options["individual_priors"] = {
        # The model registers the GP1D parameter container even for Gaussian-only runs.
        "GP1D": {},
        "stars": {"A": {"rho": priors["stars"]["A"]["rho"]}},
        "planets": {"b": {name: prior for name, prior in priors["planets"]["b"].items() if name != "K"}},
        "LDs": {"A_LDNG": priors["LDs"]["A_LDNG"]},
        "instruments": {"LC": {"EulerCam": {
            name: priors["instruments"]["LC"]["EulerCam"][name] for name in short_names
        }}},
        "sys_WASP-151": priors["sys_WASP-151"],
    }
    path.write_text("".join(f"{key} = {pformat(value, sort_dicts=False)}\n" for key, value in options.items()))
    return path, options


@contextmanager
def open_euler_cam(visits: VisitCount) -> Iterator[tuple[Posterior, dict, dict]]:
    """Build the one- or two-visit transit fixture with blob output.

    Parameters
    ----------
    visits : {1, 2}
        Use visit 0 alone, or visits 0 and 1 together.

    Yields
    ------
    posterior : Posterior
        Legacy evaluators with scratch data available for the context lifetime.
    options : dict
        Resolved current-syntax fixture options.
    ingestion : dict
        Public-reader metadata keyed by original filename.

    Raises
    ------
    ValueError
        If the requested visit count is unsupported or fixture integrity fails.
    RuntimeError
        If the configuration attempts to prompt.

    Notes
    -----
    Owns a temporary directory and changes the working directory during the
    context. Build in serial or in separate processes.
    """
    if visits not in (1, 2):
        raise ValueError(f"Expected one or two EulerCam visits, got {visits}")
    source = json.loads((HERE / "reference_inputs.json").read_text())["cases"]["wasp-151"]
    selected = {name: source["data_sha256"][name] for name in FILES[:visits]}
    with open_reference(f"euler-cam-{visits}", dict(source, data_sha256=selected), prepare=_prepare_euler_cam) as run:
        yield run


def nominal_points() -> dict[str, dict[str, float]]:
    """Return eccentric and circular named points in the same eleven coordinates.

    Start with the R01 WASP-151 values. Use the original prior centers for
    period (days) and inferior conjunction epoch (native time column), and
    cos(i)=0.045 so primary transit is sampled in both visits. The circular
    point sets only e cos(omega) and e sin(omega) to zero. Flux offset and
    jitter are in the normalized-flux units of the original observations.
    """
    recorded = json.loads((HERE / "reference_inputs.json").read_text())["cases"]["wasp-151"]["named_vector"]
    point = {name: recorded[name] for name in FREE_NAMES}
    point.update(b_P=4.5334, b_tic=57741.00885442065, b_cosinc=0.045)
    return {"eccentric": point, "circular": dict(point, b_ecosw=0.0, b_esinw=0.0)}
