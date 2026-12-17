"""Resolve configured photometry from executable Python.

The legacy loaders provide dataset ingestion, assignments and parameter
validation. Their temporary configuration objects are discarded once the
scientific inputs have been copied to a RunSpec.
"""

from copy import deepcopy
from math import isfinite
from pathlib import Path

from loguru import logger
import numpy as np
from pandas import DataFrame

from .config_file import ConfigFile, ConfigFileAttr
from .dataset_and_instrument.dataset import Core_DatasetTimeSeries
from .dataset_and_instrument.indicator import IND_Dataset
from .dataset_and_instrument.manager_dataset_instrument import Manager_Inst_Dataset
from .likelihood.decorrelation.configured_spline import spline_axes
from .model.core_model import Core_Model
from ..exoplanet.model.gravgroup.LC_instcat_model import LC_InstCat_Model
from ..exoplanet.model.gravgroup.planetstarmodel import OrbitalModelBatman, PhaseCurveModelGauss, PhaseCurveModelSinCos
from .parameter import Parameter
from .posterior import Posterior
from .run_spec import (
    AuxiliarySpec, CalibrationSpec, DatasetSpec, GaussianSpec, ObservationColumn, OccultationSpec,
    ParameterSpec, PhaseIntegration, PhaseSpec, PriorSpec, PriorValue, RunSpec, SplineMatch, SplineSpec,
    TransitSpec, VisibilitySpec,
)
from ...setup import input_data_folder
from ...sampling.provenance import ScientificSources, digest_file


_SECTIONS = (
    "object_name", "run_folder", "data_folder", "l_dataset", "d_inst_model_def",
    "model_category", "stars", "planets", "orbital_model", "transit_model",
    "phasecurve_model", "occultation_model", "LDs", "SuperSamps_LC",
    "polynomial_model_LC", "decorrelation_model_LC", "decorrelation_likelihood_LC",
    "d_noise_model_def", "gaussian_models", "frozens", "frozen_values",
    "duplicates", "joint_priors", "individual_priors", "bandpasses_LC", "auxiliary_units", "phase_exposure_LC",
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
    "aR": ("Scaled orbital semimajor axis", "dimensionless"),
    "Rrat": ("Planet-to-star radius ratio", "dimensionless"),
    "Frat": ("Signed standalone planet-to-star eclipse depth", "normalized flux"),
    "A": ("Signed analytic phase amplitude in its configured parametrization", "normalized flux"),
    "C": ("Constant intrinsic planetary flux", "normalized flux"),
    "Foffset": ("Intrinsic planetary flux floor", "normalized flux"),
    "Phi": ("Analytic phase offset in the configured phase convention", "rad"),
    "sigmaPhi": ("Gaussian phase width", "rad"),
    "ldc1": ("Linear coefficient of the quadratic limb-darkening law", "dimensionless"),
    "ldc2": ("Quadratic coefficient of the quadratic limb-darkening law", "dimensionless"),
    **{f"nonlinear_ldc{i}": (f"Coefficient {i} of the four-term nonlinear limb-darkening law", "dimensionless")
       for i in range(1, 5)},
    "drift1": ("Additive linear instrument flux drift", "normalized flux per day"),
    "contam": ("Fraction of contaminating light", "dimensionless"),
    "DeltaF": ("Additive instrument flux offset", "normalized flux"),
    "jitter": ("Additive Gaussian standard deviation", "normalized flux"),
}

_manager = Manager_Inst_Dataset()
_PHASE_FAMILIES = {"gaussian", "sincos", "ellipsoidal", "beaming"}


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
        # Some analysis configs initialize a file log only when the caller
        # has not supplied a sink. Mark the existing console/logging context
        # with a temporary sink so configured resolution need not write logs
        # into the run or import the legacy plotting tools to set them up.
        sink = logger.add(lambda message: None, filter=lambda record: False)
        try:
            namespace = super()._read_configfile(init_globals={"sinkid_file_config": sink})
        finally:
            logger.remove(sink)
        # The legacy folder hook requires this key even when no lookup is needed.
        namespace.setdefault("run_folder", None)
        indicator_sections = tuple(
            name.removeprefix("IND-") for name in namespace.get("d_inst_model_def", {})
            if name.startswith("IND-")
        )
        self.sections = deepcopy({name: namespace[name] for name in (*_SECTIONS, *indicator_sections)
                                  if name in namespace})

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
        if (not isinstance(datasets, list) or not datasets
                or not all(isinstance(dataset, str) for dataset in datasets)):
            raise ValueError("l_dataset must contain light-curve or auxiliary indicator filenames.")
        names = set()
        has_lc = False
        for dataset in datasets:
            filename = Path(dataset).name
            valid, dataset_class = _manager.validate_dataset_filename(filename)
            if not valid or dataset_class not in (_manager.get_dataset_subclass("LC"), IND_Dataset):
                raise ValueError(f"Expected a standard LC dataset or auxiliary indicator, got {dataset!r}.")
            has_lc |= dataset_class is not IND_Dataset
            names.add(_manager.dataset_name_from_file_name(filename))
        if not has_lc or len(names) != len(datasets):
            raise ValueError("l_dataset requires a light curve and unique observation identities.")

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
        raise ValueError("Configured photometry supports the GravitionalGroups model category.")
    stars = sections.get("stars", 1)
    if stars != 1 and (not isinstance(stars, list) or len(stars) != 1):
        raise ValueError("Configured primary transits require one host star.")
    for key in ("bandpasses_LC", "auxiliary_units"):
        mapping = sections.get(key, {})
        if not isinstance(mapping, dict) or not all(
            isinstance(name, str) and isinstance(unit_or_band, str) and unit_or_band.strip()
            for name, unit_or_band in mapping.items()
        ):
            raise ValueError(f"{key} requires a mapping of identities to nonempty strings.")
    phase_exposure = sections.get("phase_exposure_LC", {})
    if not isinstance(phase_exposure, dict) or not all(
        isinstance(name, str) and convention in ("legacy", "product")
        for name, convention in phase_exposure.items()
    ):
        raise ValueError("phase_exposure_LC maps instrument models to 'legacy' or 'product'.")

    for selection in sections.get("phasecurve_model", {}).values():
        if selection.get("do"):
            definitions = selection.get("model_definitions", {})
            if not definitions or not any(selection.get("model4instrument", {}).values()):
                raise ValueError("An active phasecurve_model requires assigned analytic instances.")
            for name, definition in definitions.items():
                family = definition.get("category")
                if family not in _PHASE_FAMILIES:
                    raise ValueError(f"Configured photometry does not support active phasecurve_model family for {name!r}.")
                if family in ("ellipsoidal", "beaming") and (definition.get("args") or {}).get("occultation"):
                    raise ValueError(f"Stellar phase component {name!r} ({family}) cannot use planetary visibility."
                                     " Remove the occultation option from this component.")
    for selection in sections.get("occultation_model", {}).values():
        if selection.get("do") and (not selection.get("model_definitions") or not selection.get("model4instrument")):
            raise ValueError("An active occultation_model requires assigned batman instances.")
    if any(config.get("do") for config in sections.get("decorrelation_model_LC", {}).values()):
        raise ValueError("Configured photometry does not support active decorrelation_model_LC.")
    _spline_specs(sections.get("decorrelation_likelihood_LC", {}))
    for config in sections.get("polynomial_model_LC", {}).values():
        if config and config.get("do"):
            order = config.get("order", 0)
            if type(order) is not int or order not in (0, 1) or set(config) - {"do", "order", "tref"}:
                raise ValueError("Configured instrument polynomials support constant and linear terms.")
            if order == 1 and (config.get("tref") is None or not isfinite(config["tref"])):
                raise ValueError("A linear instrument polynomial requires a finite tref in days.")
    # Legacy scores joint priors only when they bind free parameters. A
    # completely frozen declaration supplies no prior term, including WASP's
    # circular eccentricity pair. The resolved parameter check still rejects
    # any joint reference registered on a free parameter.
    frozen = set(sections.get("frozens", ())) & sections.get("frozen_values", {}).keys()
    for definition in sections.get("joint_priors", {}).values():
        params = definition.get("params", {})
        names = [name for value in params.values() for name in (value if isinstance(value, list) else [value])]
        if not names or any(not isinstance(name, str) or name not in frozen for name in names):
            raise ValueError("Configured photometry does not support joint_priors with active free coordinates.")
    if sections.get("individual_priors", {}).get("GP1D"):
        raise ValueError("Configured photometry requires an empty individual_priors['GP1D'] container.")

    duplicates = sections.get("duplicates", {})
    aliases = [alias for targets in duplicates.values() for alias in targets]
    if len(aliases) != len(set(aliases)) or set(aliases).intersection(duplicates):
        raise ValueError("Each duplicate must have one canonical source that is itself independent.")

    for category, instruments in sections.get("d_noise_model_def", {}).items():
        for models in instruments.values():
            for noise in models.values():
                if category == "LC" and noise != "gaussian":
                    raise ValueError(f"Configured photometry requires Gaussian noise, got {noise!r}.")
                if category.startswith("IND-") and noise is not None:
                    raise ValueError(f"Indicator {category} must be auxiliary with noise set to None.")


def _observation(
    dataset: Core_DatasetTimeSeries, instrument_model: str, exposure_days: float | None,
    bandpass: str | None,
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
    bandpass : str or None
        Explicit passband assignment, or the default instrument identity.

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

    return DatasetSpec(
        name=dataset.dataset_name, filename=dataset.filename, object_name=dataset.object_name,
        instrument_category=dataset.instrument.full_category,
        instrument_name=dataset.instrument.get_name(), instrument_model=instrument_model,
        visit=dataset.number, columns=_columns(table), time_column=time, flux_column=flux,
        uncertainty_column=error, time_reference_days=float(table[time].min()),
        exposure_days=exposure_days, bandpass=bandpass,
    )


def _columns(table: DataFrame) -> tuple[ObservationColumn, ...]:
    """Own public-reader columns in table order, converting text objects to Unicode."""
    columns = []
    for name in table.columns:
        values = table[name].to_numpy()
        if values.dtype.kind == "O" and all(isinstance(value, str) for value in values):
            values = values.astype(str)
        columns.append(ObservationColumn(name, values))
    return tuple(columns)


def _auxiliary(dataset: IND_Dataset, model: Core_Model, companions: dict, units: dict) -> AuxiliarySpec:
    """Snapshot an unscored indicator and its optional identity-matched light curve.

    Times and values retain file ordering and units. B1a records association
    by target, instrument and visit without asserting timestamp alignment.
    """
    category = dataset.instrument.full_category
    instrument_name = dataset.instrument.get_name()
    assignment = model.get_instmod(dataset.dataset_name)
    indicator_models = model.get_instcat_model("IND")
    if assignment.noise_model_category is not None or indicator_models.indinst_model_is_modeled[assignment.full_name]:
        raise ValueError(f"{dataset.dataset_name}: configured indicators must be unscored auxiliary inputs.")
    table = dataset.load_dataset_content()
    time, value, error = dataset.time_column_name, dataset.data_column_name, dataset.data_err_column_name
    error = error if error in table else None
    numeric = table[[time, value] + ([error] if error is not None else [])]
    if (table.empty or any(dtype.kind not in "iuf" for dtype in numeric.dtypes)
            or not np.isfinite(numeric.to_numpy(dtype=float)).all()
            or (error is not None and (table[error] < 0).any())):
        raise ValueError(f"{dataset.filename}: expected finite indicator data and nonnegative errors.")
    native_units = {"IND-ROLL": "degree", "IND-CONTA": "dimensionless"} if instrument_name == "CHEOPS" else {}
    return AuxiliarySpec(
        dataset.dataset_name, dataset.filename, dataset.object_name, category, instrument_name,
        assignment.full_name, dataset.number,
        companions.get((dataset.object_name, instrument_name, dataset.number)),
        time, value, error, units.get(category, native_units.get(category, "native")), _columns(table),
    )


def _spline_specs(config: dict) -> tuple[SplineSpec, ...]:
    """Normalize active residual splines in the author's global order.

    Parameters
    ----------
    config : dict
        The `decorrelation_likelihood_LC` section. The separate match mapping
        within each operation determines its group concatenation order.

    Returns
    -------
    tuple of SplineSpec
        Ordered definitions for the supported adaptive, unweighted families.

    Raises
    ------
    ValueError
        If an active entry has incompatible settings or missing matches.
    """
    if not config.get("do"):
        return ()
    names = config.get("order_models", ())
    definitions = config.get("model_definitions", {})
    if (not isinstance(names, (list, tuple)) or not names or not isinstance(definitions, dict)
            or any(not isinstance(name, str) or not name or name not in definitions for name in names)
            or len(set(names)) != len(names)):
        raise ValueError("An active decorrelation_likelihood_LC requires unique, defined order_models entries.")
    result = []
    for name in names:
        definition = definitions[name]
        family = definition.get("category")
        if family not in ("spline", "bispline"):
            raise ValueError(f"{name}: expected an adaptive spline or bispline residual operation.")
        univariate = family == "spline"
        kind = "UnivariateSpline" if univariate else "SmoothBivariateSpline"
        if definition.get("spline_type", kind) != kind:
            raise ValueError(f"{name}: configured {family} supports {kind}.")
        keys = ("k",) if univariate else ("kx", "ky")
        settings = definition.get("spline_kwargs", {})
        if not isinstance(settings, dict) or settings.keys() - {*keys, "s"}:
            raise ValueError(f"{name}: adaptive unweighted spline accepts degree and smoothing settings.")
        degrees = tuple(settings.get(key, 3) for key in keys)
        smoothing = settings.get("s")
        if (any(type(degree) is not int or not 1 <= degree <= 5 for degree in degrees)
                or smoothing is not None and (not isfinite(smoothing) or smoothing < 0)):
            raise ValueError(f"{name}: spline degrees must be 1–5 and smoothing must be finite and nonnegative.")
        matches = definition.get("match datasets")
        if not isinstance(matches, dict) or not matches:
            raise ValueError(f"{name}: supply a nonempty 'match datasets' mapping.")
        bound = []
        for dataset, selection in matches.items():
            if univariate:
                axes = (selection,)
            elif isinstance(selection, dict) and selection.keys() == {"X", "Y"}:
                axes = selection["X"], selection["Y"]
            else:
                raise ValueError(f"{name}, {dataset}: bivariate matches require one X and one Y indicator.")
            if any(not isinstance(axis, str) for axis in axes) or len(axes) != len(set(axes)):
                raise ValueError(f"{name}, {dataset}: supply distinct named indicator axes.")
            bound.append(SplineMatch(dataset, axes))
        result.append(SplineSpec(name, tuple(bound), degrees, None if smoothing is None else float(smoothing)))
    return tuple(result)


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
    raise ValueError(f"Configured prior arguments require numeric values, got {value!r}.")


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
                raise ValueError(f"Configured bindings cannot tie {name} to {canonical} with a different or unavailable unit.")
        elif not parameter.free:
            fixed_value = _prior_argument(parameter.value)
            if not isinstance(fixed_value, (int, float)) or not isfinite(fixed_value):
                raise ValueError(f"Fixed parameter {name} requires a finite numeric value.")
        else:
            if parameter.joint or parameter.prior_category not in ("normal", "uniform"):
                raise ValueError(f"Configured photometry does not support the prior for {name}: {parameter.prior_category!r}.")
            prior = PriorSpec(parameter.prior_category, tuple(
                (key, _prior_argument(value)) for key, value in sorted(parameter.prior_args.items())
            ))
        records.append(ParameterSpec(name, canonical, meaning, unit, fixed_value, prior))
    return tuple(records)


def _configured_orbit(
    model: Core_Model, inst_name: str, planet_name: str, sections: dict, *, require_density: bool = False,
) -> OrbitalModelBatman:
    """Return the supported orbit assigned to one planet and instrument.

    Raises
    ------
    ValueError
        If the configuration has no active orbit or uses unsupported settings.
    """
    if not model.orbital_model.get_do(planet_name):
        raise ValueError(f"{planet_name}: a configured planetary model requires an active orbit.")
    orbit = model.orbital_model.get_model(planet_name, inst_name)
    definition = sections["orbital_model"][planet_name]["model_definitions"][orbit.model_name]
    unknown = set(definition) - {"category", "parametrisation", "param_extensions", "args"}
    if unknown:
        raise ValueError(f"Unsupported options {sorted(unknown)} in orbital_model.")
    if (orbit.category != "batman" or not orbit.parametrisation["use_tic"] or orbit.args
            or orbit.parametrisation["ew_format"] != "ecosw-esinw" or orbit.parametrisation["inc_format"] != "cosinc"):
        raise ValueError("Configured batman orbits require inferior conjunction and ecosw-esinw/cosinc.")
    if require_density and orbit.use_aR:
        raise ValueError("Configured primary transits require the existing density-based orbit.")
    return orbit


def _snapshot_transit(
    model: Core_Model, lc: LC_InstCat_Model, inst_name: str, dataset_name: str, star_name: str, planet_name: str,
    supersampling: int, sections: dict,
) -> tuple[TransitSpec, dict[str, Parameter]]:
    """Extract one primary-transit definition and its legacy parameter bindings."""
    orbit = _configured_orbit(model, inst_name, planet_name, sections, require_density=True)
    transit = lc.transit_model.get_model(planet_name, inst_name)
    definition = sections["transit_model"][planet_name]["model_definitions"][transit.model_name]
    if transit.category != "batman":
        raise ValueError("Configured primary transits require batman transit models.")
    unknown = set(definition) - {"category", "parametrisation", "param_extensions", "args"}
    if unknown:
        raise ValueError(f"Unsupported options {sorted(unknown)} in transit_model.")

    ld_name = lc.ldmodel4instmodfname[inst_name][star_name]
    ld = lc.LDs[f"{star_name}_{ld_name}"]
    if ld.ld_type not in ("quadratic", "nonlinear"):
        raise ValueError(f"Unsupported limb-darkening law {ld.ld_type!r}.")
    orbit_params = {role: parameter for group in orbit.get_parameters().values() for role, parameter in group.items()}
    radius = transit.get_parameters(object_category="planet")["planet"]["Rrat"]
    roles = tuple(f"ldc{i}" for i in range(1, (4 if ld.ld_type == "nonlinear" else 2) + 1))
    coefficients = tuple(ld.parameters[key] for key in roles)
    prefix = "nonlinear_" if ld.ld_type == "nonlinear" else ""
    inputs = {**orbit_params, "Rrat": radius,
              **{prefix + role: parameter for role, parameter in zip(roles, coefficients, strict=True)}}
    return TransitSpec(
        dataset=dataset_name, star=star_name, planet=planet_name,
        orbital_model=orbit.model_name, transit_model=transit.model_name, category=transit.category,
        eccentricity_format=orbit.parametrisation["ew_format"], inclination_format=orbit.parametrisation["inc_format"],
        use_a_over_r=orbit.use_aR, use_inferior_conjunction=orbit.parametrisation["use_tic"],
        orbital_parameters=tuple((role, _name(parameter)) for role, parameter in sorted(orbit_params.items())),
        radius_ratio=_name(radius), limb_darkening_model=ld_name, limb_darkening_law=ld.ld_type,
        limb_darkening_parameters=tuple(map(_name, coefficients)), supersampling=supersampling,
        batman_options=tuple(
            (key, int(value) if key == "nthreads" else float(value))
            for key, value in sorted(transit.TransitModel_kwargs.items())
        ),
    ), inputs


def _snapshot_occultation(
    model: Core_Model, lc: LC_InstCat_Model, dataset: DatasetSpec, planet_name: str,
    supersampling: int, sections: dict,
) -> tuple[OccultationSpec, dict[str, Parameter]]:
    """Resolve one active batman secondary eclipse and its parameter bindings."""
    orbit = _configured_orbit(model, dataset.instrument_model, planet_name, sections)
    eclipse = lc.occultation_model.get_model(planet_name, dataset.instrument_model)
    definition = sections["occultation_model"][planet_name]["model_definitions"][eclipse.model_name]
    if (eclipse.category != "batman" or eclipse.args
            or set(definition) - {"category", "parametrisation", "param_extensions", "args"}):
        raise ValueError("Configured standalone occultation requires supported batman secondary settings.")
    parameters = eclipse.get_parameters(object_category="planet")["planet"]
    geometry, inputs = _snapshot_visibility(orbit, parameters["Rrat"],
                                            dataset, next(iter(model.stars)), planet_name, supersampling)
    depth = parameters["Frat"]
    return OccultationSpec(eclipse.model_name, geometry, _name(depth)), {**inputs, "Frat": depth}


def _snapshot_visibility(
    orbit: OrbitalModelBatman, radius: Parameter, dataset: DatasetSpec,
    star: str, planet: str, supersampling: int,
) -> tuple[VisibilitySpec, dict[str, Parameter]]:
    """Resolve one secondary geometry without binding any planetary flux."""
    parameters = {role: parameter for group in orbit.get_parameters().values() for role, parameter in group.items()}
    geometry = VisibilitySpec(dataset.name, star, planet, orbit.model_name,
                              tuple((role, _name(parameter)) for role, parameter in sorted(parameters.items())),
                              _name(radius), supersampling)
    return geometry, {**parameters, "Rrat": radius}


def _snapshot_phase(
    orbit: OrbitalModelBatman, phase: PhaseCurveModelGauss | PhaseCurveModelSinCos,
    dataset: DatasetSpec, star: str, planet: str,
    supersampling: int, definition: dict, integration: PhaseIntegration,
) -> tuple[PhaseSpec, dict[str, Parameter]]:
    """Resolve one legacy analytic phase instance without generating code.

    Numeric offsets and explicitly named parameters retain their distinct
    legacy interpretations. Geometry is included only for a masked phase.
    """
    if set(definition) - {"category", "parametrisation", "param_extensions", "args"}:
        raise ValueError(f"Unsupported options in phasecurve_model instance {phase.model_name!r}.")
    orbital = orbit.get_parameters()["planet"]
    inputs = {role: orbital[role] for role in ("P", "tic")}
    parameters = phase.get_parameters(object_category="planet")["planet"]
    gaussian = phase.category == "gaussian"
    wave = None if gaussian else phase.sincos
    constant = not gaussian and wave is None
    amplitude_role = "C" if constant else "A"
    inputs[amplitude_role] = parameters[amplitude_role]
    baseline, offset, width = None, 0., None
    if not constant:
        for role in ("Foffset", "Phi", "sigmaPhi"):
            if role in parameters:
                inputs[role] = parameters[role]
        mode = phase.flux_offset
        if mode == "param":
            baseline = _name(inputs["Foffset"])
        elif mode == "semi-amplitude" or (gaussian and mode == "zero"):
            baseline = 0.
        elif mode != "zero":
            baseline = float(mode)
        offset = _name(inputs["Phi"]) if phase.phase_offset == "param" else float(phase.phase_offset)
        width = _name(inputs["sigmaPhi"]) if gaussian else None
    geometry = None
    if phase.occultation:
        if "Rrat" not in parameters:
            raise ValueError("A masked constant phase has no legacy Rrat binding. Configure a standalone eclipse or an analytic phase with a radius ratio.")
        geometry, geometry_inputs = _snapshot_visibility(orbit, parameters["Rrat"], dataset, star, planet, supersampling)
        inputs.update(geometry_inputs)
    return PhaseSpec(dataset.name, star, planet, phase.model_name, phase.category,
                     _name(inputs["P"]), _name(inputs["tic"]), _name(inputs[amplitude_role]), offset, baseline,
                     width, wave, 1. if gaussian else float(phase.factor_period), supersampling, geometry,
                     integration), inputs


def _snapshot_visit(
    model: Core_Model, dataset: Core_DatasetTimeSeries, sections: dict,
) -> tuple[DatasetSpec, tuple[TransitSpec, ...], CalibrationSpec, GaussianSpec, list[dict[str, Parameter]],
           tuple[OccultationSpec, ...], tuple[PhaseSpec, ...]]:
    """Resolve one scored visit and its separately bound models.

    Parameters
    ----------
    model : Core_Model
        Parameterized legacy model before any source generation.
    dataset : Core_DatasetTimeSeries
        Public-reader light curve with an instrument-model association.
    sections : dict
        Original configuration values for options the legacy loaders ignore.

    Returns
    -------
    tuple
        Immutable light curve, transit tuple, calibration, Gaussian, the
        per-component parameter maps, standalone eclipses and phase functions.
    """
    inst = model.get_instmod(dataset.dataset_name)
    star_name, = model.stars
    lc = model.get_instcat_model("LC")
    star_polynomial = model.stars[star_name].get_dico_config_polymodel(inst_cat="LC", notexist_ok=True)
    if star_polynomial and star_polynomial["do"]:
        raise ValueError("Configured photometry does not support an active stellar flux polynomial.")

    exposure = sections["SuperSamps_LC"]
    if inst.full_name not in exposure or set(exposure[inst.full_name]) != {"supersamp", "exptime"}:
        raise ValueError("Configure supersamp and exptime for each scored instrument model.")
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
        raise ValueError("Configured photometry requires additive, linear Gaussian jitter and disables Baluev.")
    jitter = gaussian.get_parameters()["instrument"]["jitter"]
    inputs = {"contam": inst.contam, "jitter": jitter}
    offset, drift, tref = None, None, None
    polynomial = inst.get_dico_config_polymodel(notexist_ok=True)
    if polynomial and polynomial["do"]:
        inputs["DeltaF"] = inst.parameters["DeltaF"]
        offset = _name(inputs["DeltaF"])
        if polynomial["order"] == 1:
            inputs["drift1"] = inst.parameters["drift1"]
            drift = _name(inputs["drift1"])
            tref = float(polynomial["tref"])

    observation = _observation(dataset, inst.full_name, exptime, sections.get("bandpasses_LC", {}).get(inst.full_name))
    transits, occultations, phases = [], [], []
    parameter_sources = [inputs]
    for planet_name in model.planets:
        if lc.transit_model.get_do(planet_name):
            transit, source = _snapshot_transit(
                model, lc, inst.full_name, dataset.dataset_name, star_name, planet_name, int(supersampling), sections,
            )
            transits.append(transit)
            parameter_sources.append(source)
        if lc.occultation_model.get_do(planet_name):
            occultation, source = _snapshot_occultation(model, lc, observation, planet_name, int(supersampling), sections)
            occultations.append(occultation)
            parameter_sources.append(source)
        if lc.phasecurve_model.get_do(planet_name):
            orbit = _configured_orbit(model, inst.full_name, planet_name, sections)
            for phase in lc.phasecurve_model.get_l_model(planet_name, inst.full_name):
                definition = sections["phasecurve_model"][planet_name]["model_definitions"][phase.model_name]
                record, source = _snapshot_phase(orbit, phase, observation, star_name, planet_name,
                                                 int(supersampling), definition,
                                                 sections.get("phase_exposure_LC", {}).get(inst.full_name, "legacy"))
                phases.append(record)
                parameter_sources.append(source)
    if not (transits or occultations or phases):
        raise ValueError(f"{dataset.dataset_name}: configure at least one active photometric component.")
    return (
        observation,
        tuple(transits), CalibrationSpec(dataset.dataset_name, _name(inst.contam), offset, drift, tref),
        GaussianSpec(dataset.dataset_name, inst.full_name, gaussian.category, _name(jitter),
                     gaussian.jitter_type, gaussian.log10jitter, gaussian.use_Baluevfactor),
        parameter_sources, tuple(occultations), tuple(phases),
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
        If the selected configurations cannot be represented without
        dropping a scored component or active parameter.
    """
    model = configured.model
    # Follow the configuration list even if a database groups datasets by instrument.
    by_name = {dataset.dataset_name: dataset for dataset in configured.dataset_db.get_datasets()}
    ordered = tuple(by_name[_manager.dataset_name_from_file_name(Path(path).name)]
                    for path in sections["l_dataset"])
    if any(dataset.object_name != configured.object_name for dataset in ordered):
        raise ValueError("Configured photometry requires all observations to have the run target identity.")
    scored = tuple(dataset for dataset in ordered if dataset.instrument.category == "LC")
    indicators = tuple(dataset for dataset in ordered if isinstance(dataset, IND_Dataset))
    instruments = {model.get_instmod(dataset.dataset_name).full_name for dataset in scored}
    if set(sections["SuperSamps_LC"]) != instruments:
        raise ValueError("SuperSamps_LC must cover the selected photometric instrument models.")
    if sections.get("bandpasses_LC", {}).keys() - instruments:
        raise ValueError("Unknown instrument model in bandpasses_LC.")
    if sections.get("phase_exposure_LC", {}).keys() - instruments:
        raise ValueError("Unknown instrument model in phase_exposure_LC.")
    if sections.get("auxiliary_units", {}).keys() - {dataset.instrument.full_category for dataset in indicators}:
        raise ValueError("Unknown indicator category in auxiliary_units.")

    visits = [_snapshot_visit(model, dataset, sections) for dataset in scored]
    datasets = tuple(visit[0] for visit in visits)
    companions = {(dataset.object_name, dataset.instrument_name, dataset.visit): dataset.name
                  for dataset in datasets}
    auxiliary = tuple(_auxiliary(dataset, model, companions, sections.get("auxiliary_units", {}))
                      for dataset in indicators)
    splines = _spline_specs(sections.get("decorrelation_likelihood_LC", {}))
    if splines:
        by_dataset = {dataset.name: dataset for dataset in datasets}
        by_indicator = {record.name: record for record in auxiliary}
        for spline in splines:
            for match in spline.matches:
                spline_axes(spline.name, match, by_dataset, by_indicator)
    return RunSpec(
        object_name=configured.object_name,
        model_category=model.category,
        datasets=datasets,
        transits=tuple(transit for visit in visits for transit in visit[1]),
        calibrations=tuple(visit[2] for visit in visits),
        gaussians=tuple(visit[3] for visit in visits),
        parameters=_parameter_specs(model, [source for visit in visits for source in visit[4]]),
        auxiliary=auxiliary,
        occultations=tuple(occultation for visit in visits for occultation in visit[5]),
        phases=tuple(phase for visit in visits for phase in visit[6]),
        splines=splines,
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
        Self-contained scientific inputs for Gaussian light curves with
        primary batman transits, analytic phase functions, eclipses and ordered
        residual splines with aligned auxiliary indicators. Standard pickle
        reconstructs these records independently of the configuration and
        observation files.

    Raises
    ------
    FileNotFoundError
        If the configuration file does not exist.
    ValueError
        If a required configuration section, loader prerequisite, data input
        or setting is invalid or outside supported configured photometry.
    """
    spec, _ = _resolve(config_path, capture_sources=False)
    return spec


def _resolve(config_path: str | Path, *, capture_sources: bool) -> tuple[RunSpec, ScientificSources | None]:
    """Resolve the science and optionally capture available original source provenance."""
    path = Path(config_path).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Configuration file not found: {path}")
    try:
        _check_registry()
        with _manager._isolate_resolution():
            configuration = path.read_bytes() if capture_sources else None
            source = _ResolutionConfig(path)
            _check_scope(source.sections)
            configured = Posterior()
            ConfigFileAttr.__init__(configured, config_file=source)
            configured._configure()
            spec = _snapshot(configured, source.sections)
            if configuration is None:
                return spec, None
            if configuration != path.read_bytes():
                raise ValueError("Configuration source changed during resolution.")
            fingerprints = []
            for dataset in configured.dataset_db.get_datasets():
                original = Path(dataset.filepath).resolve()
                try:
                    checksum = digest_file(original)
                except OSError:
                    checksum = None
                fingerprints.append((dataset.dataset_name, str(original), checksum))
            return spec, ScientificSources(path, configuration, tuple(fingerprints))
    except (ValueError, AssertionError, AttributeError, KeyError, TypeError) as exc:
        detail = str(exc) or "a legacy configuration consistency check failed"
        raise ValueError(f"{path}: {detail}") from exc
