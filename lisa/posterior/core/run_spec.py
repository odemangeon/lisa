"""Immutable, process-portable scientific configuration for photometry.

The records own observation columns and carry scalar settings and parameter
identities. They are standard-picklable and independent of configuration files,
legacy model instances and generated scientific functions.
"""

from dataclasses import dataclass, field
from typing import Literal

import numpy as np
from numpy.typing import NDArray


PriorValue = int | float | None | tuple[int | float | None, ...]
PhaseIntegration = Literal["legacy", "product"]


@dataclass(frozen=True, init=False)
class ObservationColumn:
    """One native observation column in row order.

    Attributes
    ----------
    name : str
        Column name from the public reader.
    values : ndarray, shape (n_observations,)
        Read-only view of the owned data. The native numeric dtype is
        preserved. Units for scored columns are specified by the dataset.
    """

    name: str
    _data: bytes = field(repr=False)
    _dtype: str

    def __init__(self, name: str, values: NDArray) -> None:
        """Copy values into an immutable buffer independent of the source.

        Parameters
        ----------
        name : str
            Public-reader column name.
        values : ndarray, shape (n_observations,)
            Numeric or text values in observation order.

        Raises
        ------
        ValueError
            If the shape or dtype cannot represent a scalar column.
        """
        if values.ndim != 1 or values.dtype.kind not in "biufU":
            raise ValueError(f"{name}: expected a one-dimensional numeric or text column")
        object.__setattr__(self, "name", name)
        object.__setattr__(self, "_data", values.tobytes())
        object.__setattr__(self, "_dtype", values.dtype.str)

    @property
    def values(self) -> NDArray:
        """Expose a NumPy view without copying the immutable data.

        Returns
        -------
        ndarray, shape (n_observations,)
            Read-only values in their stored dtype and row order.
        """
        return np.frombuffer(self._data, dtype=self._dtype)


@dataclass(frozen=True)
class DatasetSpec:
    """A light curve and its assignment to an instrument model.

    Attributes
    ----------
    name, filename, object_name : str
        Canonical dataset identity, input basename and observed target.
    instrument_category, instrument_name, instrument_model : str
        Legacy category, instrument identity and assigned full model name.
    visit : int
        Visit number from the dataset identity.
    columns : tuple of ObservationColumn
        All columns in reader order, including auxiliary columns and the
        instrument flag supplied by the reader.
    time_column, flux_column, uncertainty_column : str
        Scored column names. Times are native days without a zero point
        conversion. Flux and its quoted standard deviation are in
        normalized-flux units.
    time_reference_days : float
        Earliest observation, the legacy dataset time reference.
    exposure_days : float or None
        Configured integration duration, distinct from the sampling cadence.
    bandpass : str or None
        Photometric bandpass identity when explicitly assigned. The default
        bandpass identity is the instrument name.
    """

    name: str
    filename: str
    object_name: str
    instrument_category: str
    instrument_name: str
    instrument_model: str
    visit: int
    columns: tuple[ObservationColumn, ...]
    time_column: str
    flux_column: str
    uncertainty_column: str
    time_reference_days: float
    exposure_days: float | None
    bandpass: str | None = None

    @property
    def bandpass_name(self) -> str:
        """Return the effective instrument or explicit bandpass identity."""
        return self.bandpass if self.bandpass is not None else self.instrument_name


@dataclass(frozen=True)
class AuxiliarySpec:
    """An unscored time series on its native observation grid.

    Attributes
    ----------
    name, filename, object_name : str
        Canonical identity, input basename and target.
    indicator, instrument_name, instrument_model : str
        Indicator kind and its instrument and model assignment.
    visit : int
        Visit identifier parsed from the basename.
    companion_dataset : str or None
        Scored LC with matching target, instrument and visit, if present.
        The association does not imply matching timestamps or rows.
    time_column, value_column, uncertainty_column : str or None
        Column names in native row order. Time is in days. An uncertainty
        column can be absent.
    value_unit : str
        Physical unit when identified, or 'native' for a file-defined scale.
    columns : tuple of ObservationColumn
        Immutable data and metadata columns.
    """

    name: str
    filename: str
    object_name: str
    indicator: str
    instrument_name: str
    instrument_model: str
    visit: int
    companion_dataset: str | None
    time_column: str
    value_column: str
    uncertainty_column: str | None
    value_unit: str
    columns: tuple[ObservationColumn, ...]


@dataclass(frozen=True)
class PriorSpec:
    """A marginal prior family and the resolved arguments for its operations.

    Attributes
    ----------
    category : str
        Identifier of the distribution, including its legacy density and
        normalization conventions.
    arguments : tuple of (str, scalar or tuple)
        Named arguments in the parameter's units. Bounded normal limits
        retain their lower, upper order.
    """

    category: str
    arguments: tuple[tuple[str, PriorValue], ...]


@dataclass(frozen=True)
class ParameterSpec:
    """One named scientific input and its canonical value identity.

    Attributes
    ----------
    name, canonical_name : str
        Local fully qualified identity and the identity supplying its value.
        These coincide for an independent parameter. An alias shares the
        canonical parameter's value and prior.
    meaning, unit : str
        Scientific role and physical unit of the local input.
    fixed_value : int, float or None
        Configured constant on a canonical fixed parameter.
    prior : PriorSpec or None
        Density on a canonical free parameter. Aliases and fixed parameters
        carry no independent density.
    """

    name: str
    canonical_name: str
    meaning: str
    unit: str
    fixed_value: int | float | None = None
    prior: PriorSpec | None = None


@dataclass(frozen=True)
class TransitSpec:
    """Selected mean model for one light curve.

    Attributes
    ----------
    dataset, star, planet : str
        Light curve, host star and transiting planet identities.
    orbital_model, transit_model, category : str
        Configured orbital and transit model names and their implementation.
    eccentricity_format, inclination_format : str
        Sampled orbit conventions. The qualified case uses e*cos(omega),
        e*sin(omega) and cos(i).
    use_a_over_r, use_inferior_conjunction : bool
        Whether a/Rstar is supplied directly and which epoch convention is
        selected. In the qualified case a/Rstar is derived from the orbit
        and stellar density, and the epoch denotes inferior conjunction.
    orbital_parameters : tuple of (str, str)
        Orbit input role and parameter identity pairs. These are names
        without evaluation indices or a required vector order.
    radius_ratio : str
        Identity of the dimensionless planet-to-star radius ratio.
    limb_darkening_model, limb_darkening_law : str
        Selected configuration identity and law.
    limb_darkening_parameters : tuple of str
        Coefficient identities in the order required by the law.
    supersampling : int
        Number of integration subsamples per observation.
    batman_options : tuple of (str, int or float)
        Explicit backend keyword overrides. max_err is in ppm, nthreads is
        a count and fac is the dimensionless integration step scale.
    """

    dataset: str
    star: str
    planet: str
    orbital_model: str
    transit_model: str
    category: str
    eccentricity_format: str
    inclination_format: str
    use_a_over_r: bool
    use_inferior_conjunction: bool
    orbital_parameters: tuple[tuple[str, str], ...]
    radius_ratio: str
    limb_darkening_model: str
    limb_darkening_law: str
    limb_darkening_parameters: tuple[str, ...]
    supersampling: int
    batman_options: tuple[tuple[str, int | float], ...]


@dataclass(frozen=True)
class CalibrationSpec:
    """Dataset-level contamination and additive instrumental polynomial.

    Attributes
    ----------
    dataset : str
        Scored light curve to which this calibration is applied once.
    contamination : str
        Parameter identity for the dimensionless contaminating flux fraction.
    flux_offset : str or None
        Constant polynomial coefficient in normalized flux.
    drift : str or None
        Linear coefficient in normalized flux per day.
    drift_reference_days : float or None
        Polynomial origin on the dataset time system, required for a drift.
    """

    dataset: str
    contamination: str
    flux_offset: str | None
    drift: str | None = None
    drift_reference_days: float | None = None


@dataclass(frozen=True)
class GaussianSpec:
    """Gaussian uncertainty model for one instrument-model assignment.

    Attributes
    ----------
    dataset, instrument_model, category : str
        Scored dataset, full instrument-model identity and noise family.
    jitter_parameter : str
        Parameter identity for the extra uncertainty.
    jitter_type : str
        The qualified additive convention uses variance sigma**2 + jitter**2
        in squared normalized-flux units.
    log10, use_baluev_factor : bool
        Whether jitter is stored in log10 coordinates and whether to apply
        the legacy Baluev adjustment. Both are disabled in this slice.
    """

    dataset: str
    instrument_model: str
    category: str
    jitter_parameter: str
    jitter_type: str
    log10: bool
    use_baluev_factor: bool


@dataclass(frozen=True)
class VisibilitySpec:
    """Uniform-brightness secondary geometry for one planet and light curve.

    Attributes
    ----------
    dataset, star, planet, orbital_model : str
        Observed grid and configured orbital identities.
    orbital_parameters : tuple of tuple of str
        Orbit role and parameter identity pairs. Inferior conjunction and
        eccentricity match TransitSpec. Use the existing solar-density
        conversion or a directly bound dimensionless semimajor axis.
    radius_ratio : str
        Identity of the dimensionless radius ratio in this bandpass.
    supersampling : int
        Samples per observation, using the exposure duration in DatasetSpec.
    """

    dataset: str
    star: str
    planet: str
    orbital_model: str
    orbital_parameters: tuple[tuple[str, str], ...]
    radius_ratio: str
    supersampling: int


@dataclass(frozen=True)
class OccultationSpec:
    """One standalone batman eclipse with an out-of-eclipse level of zero.

    Attributes
    ----------
    model : str
        Configured instance name within its dataset and planet.
    geometry : VisibilitySpec
        Orbital bindings and the observation's integration settings.
    depth : str
        Identity of the signed planet-to-star flux ratio in normalized flux.
    """

    model: str
    geometry: VisibilitySpec
    depth: str


@dataclass(frozen=True)
class PhaseSpec:
    """One analytic phase function bound to one observed light curve.

    Attributes
    ----------
    dataset, star, planet, model, family : str
        Grid and configured model identity, distinct from its implementation.
    period, epoch : str
        Bindings for the period and inferior conjunction epoch in days.
    amplitude : str
        Binding for signed Gaussian amplitude, harmonic peak-to-peak flux,
        or a constant flux. The flux unit is normalized stellar flux.
    phase_offset, baseline : str or float or None
        Bindings or constants in radians and normalized flux respectively.
        A harmonic baseline of None selects the zero-centered variant.
    width : str or None
        Gaussian width binding in radians. Other families omit it.
    wave : str or None
        Harmonic sine or cosine. None selects a constant for non-Gaussians.
    period_factor : float
        Wave period in units of orbital period.
    supersampling : int
        Configured factor on this visit's exposure grid. The legacy analytic
        flux uses the midpoint and any secondary visibility is averaged.
    integration : {'legacy', 'product'}
        Analytic phase convention. Product mode evaluates the intrinsic flux
        and instantaneous visibility at the same samples before averaging.
    geometry : VisibilitySpec or None
        Uniform secondary visibility applied to this function, if configured.
    """

    dataset: str
    star: str
    planet: str
    model: str
    family: str
    period: str
    epoch: str
    amplitude: str
    phase_offset: str | float
    baseline: str | float | None
    width: str | None
    wave: str | None
    period_factor: float
    supersampling: int
    geometry: VisibilitySpec | None
    integration: PhaseIntegration = "legacy"

    @property
    def is_stellar(self) -> bool:
        """Identify the explicitly stellar ellipsoidal and beaming families.

        Generic analytic families leave the physical source to the user.
        """
        return self.family in ("ellipsoidal", "beaming")


@dataclass(frozen=True)
class SplineMatch:
    """One light curve and its explicitly row-aligned indicator axes.

    Row i in each named indicator is associated with row i of the light
    curve. Resolution checks the native timestamps before recording this
    identity mapping. A bivariate match lists its X axis before its Y axis.
    The auxiliary records carry each axis's values and units.
    """

    dataset: str
    indicators: tuple[str, ...]


@dataclass(frozen=True)
class SplineSpec:
    """One adaptive unweighted residual spline in the configured sequence.

    Attributes
    ----------
    name : str
        Unique operation identity within the run.
    matches : tuple of SplineMatch
        Members in the declared match mapping's concatenation order.
    degrees : tuple of int
        One or two FITPACK degrees in axis order. The length identifies
        the univariate or bivariate family.
    smoothing : float or None
        FITPACK sum-of-squares target in normalized flux squared. None
        preserves SciPy's unweighted default.
    """

    name: str
    matches: tuple[SplineMatch, ...]
    degrees: tuple[int, ...]
    smoothing: float | None = None


@dataclass(frozen=True)
class RunSpec:
    """Resolved photometric model and Gaussian scoring inputs.

    Attributes
    ----------
    object_name, model_category : str
        Configured system and model category.
    datasets : tuple of DatasetSpec
        Observation records in the configured order.
    transits : tuple of TransitSpec
        Active transit instances grouped in dataset and component order.
    gaussians : tuple of GaussianSpec
        Independent uncertainty terms in dataset order.
    calibrations : tuple of CalibrationSpec
        One photometric calibration per scored dataset, in dataset order.
    auxiliary : tuple of AuxiliarySpec
        Auxiliary indicator observations in their configuration order.
    occultations : tuple of OccultationSpec
        Active standalone eclipses grouped by dataset.
    phases : tuple of PhaseSpec
        Active analytic phase instances in dataset and component order.
    splines : tuple of SplineSpec
        Shared or single-visit residual splines in global execution order.
    parameters : tuple of ParameterSpec
        Definitions sorted by identity. This order has no sampling or
        evaluation semantics.

    Notes
    -----
    Standard pickle reconstructs the records directly. Each run owns its
    observation buffers and has no path or registry lookup during consumption.
    """

    object_name: str
    model_category: str
    datasets: tuple[DatasetSpec, ...]
    transits: tuple[TransitSpec, ...]
    gaussians: tuple[GaussianSpec, ...]
    parameters: tuple[ParameterSpec, ...]
    calibrations: tuple[CalibrationSpec, ...]
    auxiliary: tuple[AuxiliarySpec, ...] = ()
    occultations: tuple[OccultationSpec, ...] = ()
    phases: tuple[PhaseSpec, ...] = ()
    splines: tuple[SplineSpec, ...] = ()

    @property
    def transit(self) -> TransitSpec:
        """Return the single-transit record.

        Returns
        -------
        TransitSpec
            Mean model for a run with one transit instance.

        Raises
        ------
        ValueError
            If the run contains multiple visit records.
        """
        transit, = self.transits
        return transit

    @property
    def gaussian(self) -> GaussianSpec:
        """Return the single-visit uncertainty record.

        Returns
        -------
        GaussianSpec
            Uncertainty model for a single-visit run.

        Raises
        ------
        ValueError
            If the run contains multiple visit records.
        """
        gaussian, = self.gaussians
        return gaussian
