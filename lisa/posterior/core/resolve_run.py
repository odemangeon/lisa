"""Resolve a complete legacy Python configuration for the single-transit proof.

The legacy loaders provide dataset ingestion, assignments and parameter
validation. Their temporary configuration objects are discarded once the
scientific inputs have been copied to a RunSpec.
"""

from copy import deepcopy
from math import isfinite
from pathlib import Path

import numpy as np

from .config_file import ConfigFile, ConfigFileAttr
from .dataset_and_instrument.dataset import Core_DatasetTimeSeries
from .dataset_and_instrument.manager_dataset_instrument import Manager_Inst_Dataset
from .model.core_model import Core_Model
from .parameter import Parameter
from .posterior import Posterior
from .run_spec import DatasetSpec, GaussianSpec, ObservationColumn, ParameterSpec, PriorSpec, PriorValue, RunSpec, TransitSpec
from ...setup import input_data_folder


_SECTIONS = (
    "object_name", "run_folder", "data_folder", "l_dataset", "d_inst_model_def",
    "model_category", "stars", "planets", "orbital_model", "transit_model",
    "phasecurve_model", "occultation_model", "LDs", "SuperSamps_LC",
    "polynomial_model_LC", "decorrelation_model_LC", "decorrelation_likelihood_LC",
    "d_noise_model_def", "gaussian_models", "frozens", "frozen_values",
    "duplicates", "joint_priors", "individual_priors",
)

# Several legacy Parameter.unit attributes are None. The orbit conversion and
# light-curve model define the units independently of those display labels.
_METADATA = {
    "P": ("Orbital period", "day"),
    "tic": ("Epoch of inferior conjunction on the observation time system", "day"),
    "ecosw": ("Eccentricity times cosine of argument of periastron", "dimensionless"),
    "esinw": ("Eccentricity times sine of argument of periastron", "dimensionless"),
    "cosinc": ("Cosine of orbital inclination", "dimensionless"),
    "rho": ("Stellar density", "solar density"),
    "Rrat": ("Planet-to-star radius ratio", "dimensionless"),
    "ldc1": ("Linear coefficient of the quadratic limb-darkening law", "dimensionless"),
    "ldc2": ("Quadratic coefficient of the quadratic limb-darkening law", "dimensionless"),
    "contam": ("Fraction of contaminating light", "dimensionless"),
    "DeltaF": ("Additive instrument flux offset", "normalized flux"),
    "jitter": ("Additive Gaussian standard deviation", "normalized flux"),
}

_manager = Manager_Inst_Dataset()


class _ResolutionConfig(ConfigFile):
    """Single execution of complete Python configuration in the caller's cwd.

    The legacy hooks receive fresh copies of the recognized sections because
    some loaders mutate their input. Imported helpers and other script locals
    are outside the loader snapshot. Missing sections are reported without
    invoking authoring hooks.
    """

    _allow_authoring = False

    def __init__(self, path: Path) -> None:
        """Execute the legacy Python source and own the recognized sections.

        Parameters
        ----------
        path : Path
            Existing source file, resolved by the caller.
        """
        super().__init__()
        self.path = str(path)
        namespace = super()._read_configfile()
        self.sections = deepcopy({name: namespace[name] for name in _SECTIONS if name in namespace})

    def _read_configfile(self, config_logger=None, log_full_config: bool = False) -> dict:
        """Return independent input for one legacy loading step.

        Parameters
        ----------
        config_logger : object, optional
            Legacy hook argument. Execution already took place.
        log_full_config : bool, optional
            Legacy hook argument. The snapshot is returned without logging.

        Returns
        -------
        dict
            Fresh copies of recognized configuration sections.
        """
        return deepcopy(self.sections)


def _check_registry() -> None:
    """Require the standard LC reader and instrument registrations.

    Raises
    ------
    ValueError
        If the category is absent or has no instrument registry bucket.
    """
    if "LC" not in _manager.get_available_inst_cat():
        raise ValueError("LC dataset registry is uninitialized. Restore normal LISA package setup.")
    try:
        _manager.get_available_inst_name(inst_cat="LC")
    except KeyError as exc:
        raise ValueError("LC dataset registry has no instrument entries. Restore normal LISA package setup.") from exc


def _check_scope(sections: dict) -> None:
    """Check folder inputs and reject active unsupported components.

    Parameters
    ----------
    sections : dict
        Private configuration sections. An existing data folder is normalized
        here before the authoring loader can offer to create a missing one.

    Raises
    ------
    ValueError
        If the configuration is outside the proof scope or a required
        folder is unavailable.
    """
    if "l_dataset" in sections:
        datasets = sections["l_dataset"]
        if (not isinstance(datasets, list) or not 1 <= len(datasets) <= 2
                or not all(isinstance(dataset, str) for dataset in datasets)):
            raise ValueError("l_dataset must contain one or two light-curve filenames.")
        names = set()
        for dataset in datasets:
            filename = Path(dataset).name
            valid, dataset_class = _manager.validate_dataset_filename(filename)
            if not valid or dataset_class is not _manager.get_dataset_subclass("LC"):
                raise ValueError(f"Expected a standard LC dataset, got {dataset!r}.")
            names.add(_manager.dataset_name_from_file_name(filename))
        if len(names) != len(datasets):
            raise ValueError("l_dataset contains duplicate light-curve identities.")

    if sections.get("data_folder") is not None:
        folder = sections["data_folder"]
        if folder == "default":
            folder = Path(input_data_folder).expanduser() / sections["object_name"]
        else:
            folder = Path(folder).expanduser()
        if not folder.is_dir():
            raise ValueError(f"data_folder does not exist: {folder}")
        sections["data_folder"] = str(folder.resolve())

    if sections.get("model_category", "GravitionalGroups") != "GravitionalGroups":
        raise ValueError("R05 supports the GravitionalGroups model category.")
    for name in ("stars", "planets"):
        if name in sections and sections[name] != 1:
            if not isinstance(sections[name], list) or len(sections[name]) != 1:
                raise ValueError(f"R05 requires one entry in {name}.")

    for section in ("phasecurve_model", "occultation_model", "decorrelation_model_LC"):
        if any(config.get("do") for config in sections.get(section, {}).values()):
            raise ValueError(f"R05 does not support active {section}.")
    if sections.get("decorrelation_likelihood_LC", {}).get("do"):
        raise ValueError("R05 does not support active decorrelation_likelihood_LC.")
    for config in sections.get("polynomial_model_LC", {}).values():
        if config and config.get("do"):
            if config.get("order", 0) != 0 or set(config) - {"do", "order", "tref"}:
                raise ValueError("R05 supports only a constant instrument flux offset in polynomial_model_LC.")
    if sections.get("joint_priors"):
        raise ValueError("R05 does not support joint_priors.")
    if sections.get("individual_priors", {}).get("GP1D"):
        raise ValueError("R05 supports only an empty individual_priors['GP1D'] container.")

    duplicates = sections.get("duplicates", {})
    aliases = [alias for targets in duplicates.values() for alias in targets]
    if len(aliases) != len(set(aliases)) or set(aliases).intersection(duplicates):
        raise ValueError("Each duplicate must have one canonical source that is itself independent.")

    for instruments in sections.get("d_noise_model_def", {}).values():
        for models in instruments.values():
            for noise in models.values():
                if noise != "gaussian":
                    raise ValueError(f"R05 requires Gaussian noise, got {noise!r}.")


def _observation(
    dataset: Core_DatasetTimeSeries, instrument_model: str, exposure_days: float | None,
) -> DatasetSpec:
    """Read one public light-curve table and copy its columns in reader order.

    Parameters
    ----------
    dataset : Core_DatasetTimeSeries
        Configured LC dataset. The public reader checks its column schema.
    instrument_model : str
        Full name of the assigned instrument model.
    exposure_days : float or None
        Configured integration duration in days.

    Returns
    -------
    DatasetSpec
        Observation values, uncertainties, flags and identity metadata.

    Raises
    ------
    ValueError
        If scored data are empty, invalid or nonfinite, or an auxiliary
        column cannot be stored as scalar numeric or text data.
    """
    table = dataset.load_dataset_content()
    time, flux, error = dataset.time_column_name, dataset.data_column_name, dataset.data_err_column_name
    scored = table[[time, flux, error]]
    if (table.empty or any(dtype.kind not in "iuf" for dtype in scored.dtypes)
            or not np.isfinite(scored.to_numpy(dtype=float)).all()):
        raise ValueError(f"{dataset.filename}: expected finite time, flux and uncertainty values.")
    if (table[error] < 0).any():
        raise ValueError(f"{dataset.filename}: flux uncertainties must be nonnegative.")

    columns = []
    for name in table.columns:
        values = table[name].to_numpy()
        if values.dtype.kind == "O" and all(isinstance(value, str) for value in values):
            values = values.astype(str)
        columns.append(ObservationColumn(name, values))
    return DatasetSpec(
        name=dataset.dataset_name, filename=dataset.filename, object_name=dataset.object_name,
        instrument_category=dataset.instrument.full_category,
        instrument_name=dataset.instrument.get_name(), instrument_model=instrument_model,
        visit=dataset.number, columns=tuple(columns), time_column=time, flux_column=flux,
        uncertainty_column=error, time_reference_days=float(table[time].min()),
        exposure_days=exposure_days,
    )


def _name(parameter: Parameter) -> str:
    """Name the local scientific input independently of alias bindings.

    Parameters
    ----------
    parameter : Parameter
        Source input in the legacy model's parameter containers.

    Returns
    -------
    str
        Fully qualified local identity.
    """
    return parameter.get_name(include_prefix=True, recursive=True, force_no_duplicate=True)


def _prior_argument(value: object) -> PriorValue:
    """Own one numeric prior argument while preserving ordered bounds.

    Parameters
    ----------
    value : object
        Argument evaluated by the legacy Python configuration.

    Returns
    -------
    int, float, None or tuple
        Immutable scalar or one-dimensional argument in the original order.

    Raises
    ------
    ValueError
        If a value is outside the supported numeric scalar or vector forms.
    """
    if isinstance(value, np.generic):
        value = value.item()
    if value is None or type(value) in (int, float):
        return value
    if isinstance(value, (tuple, list, np.ndarray)):
        entries = tuple(_prior_argument(item) for item in value)
        if all(not isinstance(entry, tuple) for entry in entries):
            return entries
    raise ValueError(f"R05 prior arguments require numeric values, got {value!r}.")


def _parameter_specs(
    model: Core_Model, inputs_by_visit: list[dict[str, Parameter]],
) -> tuple[ParameterSpec, ...]:
    """Resolve local Parameter identities to canonical names and metadata.

    Parameters
    ----------
    model : Core_Model
        Loaded legacy model, used to check coverage of active main parameters.
    inputs_by_visit : list of dict of str to Parameter
        Science roles and source parameters for each visit. Reuse of the
        same legacy Parameter for the same role denotes shared astrophysics.

    Returns
    -------
    tuple of ParameterSpec
        Definitions sorted by name, including aliases and fixed parameters.

    Raises
    ------
    ValueError
        If identities are ambiguous, a relationship is unsupported, an active
        parameter is unrepresented or a fixed parameter lacks a numeric value.
    """
    by_name = {}
    for inputs in inputs_by_visit:
        for role, parameter in inputs.items():
            name = _name(parameter)
            existing = by_name.get(name)
            if existing is not None and (existing[0] != role or existing[1] is not parameter):
                raise ValueError(f"Ambiguous parameter registration for {name!r}.")
            by_name[name] = (role, parameter)
    active = set()
    for parameter in model.get_list_params(main=True, recursive=True, no_duplicate=False):
        name = _name(parameter)
        if name in by_name and by_name[name][1] is not parameter:
            raise ValueError(f"Ambiguous main parameter identity {name!r}.")
        active.add(name)
    if set(by_name) != active:
        raise ValueError(f"Unrepresented main parameter identities: {sorted(active ^ by_name.keys())}.")

    records = []
    for name, (role, parameter) in sorted(by_name.items()):
        meaning, unit = _METADATA[role]
        canonical = name
        fixed_value = None
        prior = None
        if parameter.duplicate is not None:
            canonical = _name(parameter.duplicate)
            if canonical not in by_name or _METADATA[by_name[canonical][0]][1] != unit:
                raise ValueError(f"R05 cannot tie {name} to {canonical} with a different or unavailable unit.")
        elif not parameter.free:
            fixed_value = _prior_argument(parameter.value)
            if not isinstance(fixed_value, (int, float)) or not isfinite(fixed_value):
                raise ValueError(f"Fixed parameter {name} requires a finite numeric value.")
        else:
            if parameter.joint or parameter.prior_category not in ("normal", "uniform"):
                raise ValueError(f"R05 does not support the prior for {name}: {parameter.prior_category!r}.")
            prior = PriorSpec(parameter.prior_category, tuple(
                (key, _prior_argument(value)) for key, value in sorted(parameter.prior_args.items())
            ))
        records.append(ParameterSpec(name, canonical, meaning, unit, fixed_value, prior))
    return tuple(records)


def _snapshot_visit(
    model: Core_Model, dataset: Core_DatasetTimeSeries, sections: dict,
) -> tuple[DatasetSpec, TransitSpec, GaussianSpec, dict[str, Parameter]]:
    """Extract the observation, selected components and parameters for one visit.

    Parameters
    ----------
    model : Core_Model
        Validated, parameterized legacy model.
    dataset : Core_DatasetTimeSeries
        Public-reader dataset with an assigned instrument model.
    sections : dict
        Original section values, used where legacy loaders omit option checks.

    Returns
    -------
    tuple
        Observation, transit and Gaussian records, followed by legacy
        Parameter objects by scientific role for build-time identity checks.

    Raises
    ------
    ValueError
        If the configured models or numerical options exceed R05 support.
    """
    inst = model.get_instmod(dataset.dataset_name)
    star_name, = model.stars
    planet_name, = model.planets
    lc = model.get_instcat_model("LC")

    if not model.orbital_model.get_do(planet_name) or not lc.transit_model.get_do(planet_name):
        raise ValueError("R05 requires both the orbit and transit to be active.")
    orbit = model.orbital_model.get_model(planet_name, inst.full_name)
    transit = lc.transit_model.get_model(planet_name, inst.full_name)
    if orbit.category != "batman" or transit.category != "batman":
        raise ValueError("R05 requires batman orbital and transit models.")
    for section, selected in (("orbital_model", orbit), ("transit_model", transit)):
        definition = sections[section][planet_name]["model_definitions"][selected.model_name]
        unknown = set(definition) - {"category", "parametrisation", "param_extensions", "args"}
        if unknown:
            raise ValueError(f"R05 does not support options {sorted(unknown)} in {section}.")
    if orbit.use_aR or not orbit.parametrisation["use_tic"] or orbit.args:
        raise ValueError("R05 uses stellar density and the inferior-conjunction epoch for the orbit.")

    ld_name = lc.ldmodel4instmodfname[inst.full_name][star_name]
    ld = lc.LDs[f"{star_name}_{ld_name}"]
    if ld.ld_type != "quadratic":
        raise ValueError(f"R05 requires quadratic limb darkening, got {ld.ld_type!r}.")

    star_polynomial = model.stars[star_name].get_dico_config_polymodel(inst_cat="LC", notexist_ok=True)
    offset = inst.get_dico_config_polymodel(notexist_ok=True)
    if star_polynomial and star_polynomial["do"]:
        raise ValueError("R05 does not support an active stellar flux polynomial.")
    exposure = sections["SuperSamps_LC"]
    if inst.full_name not in exposure or set(exposure[inst.full_name]) != {"supersamp", "exptime"}:
        raise ValueError("R05 requires supersamp and exptime for the selected instrument model.")
    supersampling = lc.SSE4instmodfname.get_supersamp(inst.full_name)
    exptime = lc.SSE4instmodfname.get_exptime(inst.full_name)
    if isinstance(supersampling, bool) or not isinstance(supersampling, (int, np.integer)) or supersampling < 1:
        raise ValueError("SuperSamps_LC supersamp must be a positive integer.")
    if exptime is not None:
        if (isinstance(exptime, bool) or not isinstance(exptime, (int, float, np.integer, np.floating))
                or not isfinite(exptime) or exptime <= 0):
            raise ValueError("SuperSamps_LC exptime must be a positive finite duration in days.")
        exptime = float(exptime)
    elif supersampling > 1:
        raise ValueError("Supersampling requires a configured exposure duration.")

    gaussian_config = sections["gaussian_models"][inst.full_name] or {}
    gaussian = model.get_noise_model("gaussian").get_model(inst.full_name)
    noise_args = gaussian_config.get("args") or {}
    if (set(gaussian_config) - {"args", "parametrisation", "param_extensions"}
            or set(noise_args) - {"jitter_type"} or noise_args.get("jitter_type", "additive") != "additive"
            or gaussian.log10jitter or gaussian.use_Baluevfactor):
        raise ValueError("R05 requires additive, linear Gaussian jitter with the Baluev factor disabled.")

    orbit_params = {role: parameter for group in orbit.get_parameters().values() for role, parameter in group.items()}
    radius = transit.get_parameters(object_category="planet")["planet"]["Rrat"]
    coefficients = tuple(ld.parameters[key] for key in ("ldc1", "ldc2"))
    jitter = gaussian.get_parameters()["instrument"]["jitter"]
    inputs = dict(orbit_params, Rrat=radius, ldc1=coefficients[0], ldc2=coefficients[1],
                  contam=inst.contam, jitter=jitter)
    if offset and offset["do"]:
        inputs["DeltaF"] = inst.parameters["DeltaF"]

    return (
        _observation(dataset, inst.full_name, exptime),
        TransitSpec(
            dataset=dataset.dataset_name, star=star_name, planet=planet_name,
            orbital_model=orbit.model_name, transit_model=transit.model_name, category=transit.category,
            eccentricity_format=orbit.parametrisation["ew_format"], inclination_format=orbit.parametrisation["inc_format"],
            use_a_over_r=orbit.use_aR, use_inferior_conjunction=orbit.parametrisation["use_tic"],
            orbital_parameters=tuple((role, _name(parameter)) for role, parameter in sorted(orbit_params.items())),
            radius_ratio=_name(radius), contamination=_name(inst.contam),
            flux_offset=_name(inputs["DeltaF"]) if "DeltaF" in inputs else None,
            limb_darkening_model=ld_name, limb_darkening_law=ld.ld_type,
            limb_darkening_parameters=tuple(map(_name, coefficients)), supersampling=int(supersampling),
            batman_options=tuple(
                (key, int(value) if key == "nthreads" else float(value))
                for key, value in sorted(transit.TransitModel_kwargs.items())
            ),
        ),
        GaussianSpec(
            dataset.dataset_name, inst.full_name, gaussian.category, _name(jitter),
            gaussian.jitter_type, gaussian.log10jitter, gaussian.use_Baluevfactor,
        ),
        inputs,
    )


def _snapshot(configured: Posterior, sections: dict) -> RunSpec:
    """Build ordered visit records and consolidate their scientific identities.

    Parameters
    ----------
    configured : Posterior
        Transient legacy state before scientific function creation.
    sections : dict
        Independently owned source sections used for proof-scope checks.

    Returns
    -------
    RunSpec
        Observation, model and parameter records for the supported visit set.

    Raises
    ------
    ValueError
        If the paired visits require separate astrophysics or unsupported
        instrument-model membership.
    """
    model = configured.model
    # Follow the configuration list even if a database groups datasets by instrument.
    by_name = {dataset.dataset_name: dataset for dataset in configured.dataset_db.get_datasets()}
    ordered = tuple(by_name[_manager.dataset_name_from_file_name(Path(path).name)]
                    for path in sections["l_dataset"])
    instruments = {model.get_instmod(dataset.dataset_name).full_name for dataset in ordered}
    if len(ordered) == 2:
        first, second = ordered
        if first.instrument is not second.instrument or first.object_name != second.object_name or len(instruments) != 2:
            raise ValueError("Two visits require one target and instrument with distinct instrument models.")
    if set(sections["SuperSamps_LC"]) != instruments:
        raise ValueError("SuperSamps_LC must cover the selected instrument models.")

    visits = [_snapshot_visit(model, dataset, sections) for dataset in ordered]
    if len(visits) == 2:
        first_inputs, second_inputs = visits[0][3], visits[1][3]
        # Both views must read the same physical orbital, radius and LD inputs.
        for role in first_inputs.keys() - {"contam", "jitter", "DeltaF"}:
            if first_inputs[role] is not second_inputs.get(role):
                raise ValueError(f"Two visits require shared astrophysical input {role!r}.")
    return RunSpec(
        object_name=configured.object_name,
        model_category=model.category,
        datasets=tuple(visit[0] for visit in visits),
        transits=tuple(visit[1] for visit in visits),
        gaussians=tuple(visit[2] for visit in visits),
        parameters=_parameter_specs(model, [visit[3] for visit in visits]),
    )


def resolve_run(config_path: str | Path) -> RunSpec:
    """Resolve a complete existing Python configuration without LISA authoring.

    Parameters
    ----------
    config_path : str or pathlib.Path
        Existing Python configuration. It executes once in the caller's
        working directory, with the same relative path rules as the legacy
        configuration workflow.

    Returns
    -------
    RunSpec
        Self-contained scientific inputs for one or two Gaussian light curves
        of the same batman transit. Standard pickle can reconstruct this result
        independently of the configuration and observation files.

    Raises
    ------
    FileNotFoundError
        If the configuration file does not exist.
    ValueError
        If a required configuration section, loader prerequisite, data input
        or setting is invalid or outside the supported transit slice.
    """
    path = Path(config_path).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Configuration file not found: {path}")
    try:
        _check_registry()
        with _manager._isolate_resolution():
            source = _ResolutionConfig(path)
            _check_scope(source.sections)
            configured = Posterior()
            ConfigFileAttr.__init__(configured, config_file=source)
            configured._configure()
            return _snapshot(configured, source.sections)
    except (ValueError, AssertionError, AttributeError, KeyError, TypeError) as exc:
        detail = str(exc) or "a legacy configuration consistency check failed"
        raise ValueError(f"{path}: {detail}") from exc
