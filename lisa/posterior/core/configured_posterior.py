"""Sampler-independent configured photometry with dataset-level scoring."""

from collections import defaultdict
from dataclasses import dataclass
from math import inf, isfinite

import numpy as np

from ..exoplanet.model.gravgroup.configured_phase import (
    OccultationPrediction, PhasePrediction, PlanetaryLight, VisibilityPrediction,
)
from ..exoplanet.model.gravgroup.configured_transit import BatmanTransit, PhotometricDomainError, build_transit
from .likelihood.configured_gaussian import AdditiveGaussian
from .parameter_layout import FloatVector, ParameterLayout, ParameterProjection, _require_vector
from .prior.configured_prior import ConfiguredPrior
from .run_spec import DatasetSpec, RunSpec


@dataclass(frozen=True)
class TransitIdentity:
    """Identity of a primary contribution on one observed light curve.

    The host and planet names are scoped to the run. The model denotes the
    configured instance name within the planet and dataset, while family
    identifies its numerical implementation.
    """

    dataset: str
    star: str
    planet: str
    model: str
    family: str = "batman"


@dataclass(frozen=True)
class TransitPrediction:
    """One named zero-centered transit array in normalized flux and row order."""

    identity: TransitIdentity
    flux: FloatVector


@dataclass(frozen=True)
class VisitPrediction:
    """Opt-in observed-grid diagnostics, owned by this evaluation.

    Attributes
    ----------
    dataset, instrument, bandpass : str
        Scored light curve, instrument and passband identities.
    components : tuple of TransitPrediction
        Individual zero-centered primary-transit contributions.
    phases, visibility, occultations : tuple
        Individual intrinsic and visible phase functions, unique visibility
        fractions and standalone eclipse contributions on the observed grid.
    astrophysical : ndarray, shape (n_observations,)
        Signed sum of transit, visible phase and standalone eclipse flux.
    transit, diluted_model, drift, mean, effective_error, residual : ndarray
        Relative-flux views in original row order, shape (n_observations,).
        The combined transit and drift are zero-centered. The diluted
        astrophysical reference is dilution, and the complete mean adds
        the instrument polynomial. Error is a standard deviation.
    dilution, offset : float
        Multiplicative factor 1-c and additive flux at the polynomial origin.
    log_likelihood : float
        Normalized natural-log Gaussian density for this visit.
    """

    dataset: str
    instrument: str
    bandpass: str
    components: tuple[TransitPrediction, ...]
    transit: FloatVector
    dilution: float
    diluted_model: FloatVector
    offset: float
    drift: FloatVector
    mean: FloatVector
    effective_error: FloatVector
    residual: FloatVector
    log_likelihood: float
    astrophysical: FloatVector
    phases: tuple[PhasePrediction, ...]
    visibility: tuple[VisibilityPrediction, ...]
    occultations: tuple[OccultationPrediction, ...]

    @property
    def intrinsic_planet_flux(self) -> dict[tuple[str, str], FloatVector]:
        """Sum intrinsic analytic phase flux by (star, planet) on request.

        The explicitly stellar ellipsoidal and beaming components and
        independent standalone eclipse depths are excluded. Generic analytic
        functions retain their configured orbit grouping. Inspect individual
        components in `phases` when assigning a physical origin to them.
        """
        result = {}
        for phase in self.phases:
            if phase.definition.is_stellar:
                continue
            key = phase.definition.star, phase.definition.planet
            if key in result:
                result[key] += phase.intrinsic
            else:
                result[key] = phase.intrinsic.copy()
        return result

    @property
    def component(self) -> TransitIdentity:
        """Return the single-transit identity for a one-component visit."""
        component, = self.components
        return component.identity

    def undilute(self, flux: FloatVector) -> FloatVector:
        """Remove instrument calibration from any aligned observed-frame flux.

        Parameters
        ----------
        flux : ndarray, shape (n_observations,)
            Relative flux on the same row grid, with its additive instrument
            polynomial and dilution still applied.

        Returns
        -------
        ndarray, shape (n_observations,)
            Undiluted, zero-centered astrophysical flux.

        Raises
        ------
        ValueError
            For an incompatible grid shape or noninvertible dilution.
        """
        if flux.shape != self.mean.shape:
            raise ValueError(f"{self.dataset}: flux does not match the observed grid.")
        if not isfinite(self.dilution) or self.dilution == 0:
            raise ValueError(f"{self.dataset}: calibration dilution is not invertible.")
        return (flux - (self.offset + self.drift)) / self.dilution - 1.0


@dataclass(frozen=True)
class _Visit:
    """Independent dataset term and its bound photometric evaluators.

    The drift time offset is prepared once. Each native model owns reusable
    serial state. The Gaussian term owns the observed relative flux and errors.
    """

    dataset: DatasetSpec
    components: tuple[tuple[TransitIdentity, BatmanTransit], ...]
    baseline: ParameterProjection
    drift_time: FloatVector | None
    jitter: ParameterProjection
    gaussian: AdditiveGaussian
    planetary: PlanetaryLight | None

    @property
    def transit(self) -> BatmanTransit:
        """Expose the single native evaluator for single-component controls."""
        (_, transit), = self.components
        return transit

    def _calibrate(
        self, theta: FloatVector, perturbation: FloatVector, *, details: bool,
    ) -> FloatVector | tuple[float, FloatVector, float, float | FloatVector, FloatVector]:
        """Apply the forward photometric calibration on the observed grid.

        Parameters
        ----------
        theta : ndarray, shape (n_free,)
            Global vector in layout order and physical units.
        perturbation : ndarray, shape (n_observations,)
            Combined zero-centered transit perturbation in normalized flux.
        details : bool
            Whether to retain intermediate values for diagnostics.

        Returns
        -------
        ndarray or tuple
            The observed-frame mean, or dilution, diluted mean, offset,
            drift and complete mean. Flux arrays retain dataset row order.
        """
        values = self.baseline.physical_values(self.baseline.project(theta))
        offset = float(values[1]) if values.size >= 2 else 0.0
        dilution = 1.0 - float(values[0])
        drift = values[2] * self.drift_time if self.drift_time is not None else 0.0
        # Preserve the transit rejection sentinel even for a zero dilution.
        rejected = perturbation[0] == -inf and (perturbation == -inf).all()
        diluted = perturbation if rejected else (1.0 + perturbation) * dilution
        mean = diluted.copy() if rejected else diluted + (offset + drift)
        if details:
            return dilution, diluted, offset, drift, mean
        return mean

    def compose(self, theta: FloatVector, perturbation: FloatVector) -> FloatVector:
        """Return the dataset mean after dilution and the instrument polynomial."""
        return self._calibrate(theta, perturbation, details=False)

    def evaluate_transit(self, theta: FloatVector, *, strict_native_errors: bool = False) -> FloatVector:
        """Return the additive primary perturbations on the observed time grid."""
        if not self.components:
            return np.zeros_like(self.gaussian.flux)
        first = self.components[0][1]
        perturbation = first(first.projection.project(theta), strict_native_errors=strict_native_errors)
        for _, transit in self.components[1:]:
            perturbation += transit(transit.projection.project(theta), strict_native_errors=strict_native_errors)
        return perturbation

    def evaluate(self, theta: FloatVector, *, strict_native_errors: bool = False) -> FloatVector:
        """Return the composed signed astrophysical flux on the observed time grid."""
        perturbation = self.evaluate_transit(theta, strict_native_errors=strict_native_errors)
        if self.planetary is not None:
            self.planetary.add(theta, perturbation, strict_native_errors=strict_native_errors)
        return perturbation

    def score(self, theta: FloatVector, *, strict_native_errors: bool = False) -> float:
        """Score one visit without priors, rejecting explicit photometric domain failures."""
        try:
            perturbation = self.evaluate(theta, strict_native_errors=strict_native_errors)
        except PhotometricDomainError:
            return -inf
        jitter, = self.jitter.physical_values(self.jitter.project(theta))
        return self.gaussian(self.compose(theta, perturbation), jitter)

    def predict(self, theta: FloatVector) -> VisitPrediction:
        """Evaluate aligned components, calibration, errors and scoring on request."""
        components = tuple(TransitPrediction(identity, transit(transit.projection.project(theta)))
                           for identity, transit in self.components)
        transit_flux = components[0].flux if components else np.zeros_like(self.gaussian.flux)
        if len(components) > 1:
            transit_flux = transit_flux.copy()
            for component in components[1:]:
                transit_flux += component.flux
        perturbation = transit_flux
        phases, visibility, occultations = (), (), ()
        if self.planetary is not None:
            perturbation = transit_flux.copy()
            phases, visibility, occultations = self.planetary.predict(theta, perturbation)
        dilution, diluted, offset, drift, mean = self._calibrate(theta, perturbation, details=True)
        if self.drift_time is None:
            drift = np.zeros_like(perturbation)
        jitter, = self.jitter.physical_values(self.jitter.project(theta))
        return VisitPrediction(
            self.dataset.name, self.dataset.instrument_name, self.dataset.bandpass_name,
            components, transit_flux, dilution, diluted, offset, drift, mean,
            self.gaussian.effective_errors(jitter), self.gaussian.flux - mean, self.gaussian(mean, jitter),
            perturbation, phases, visibility, occultations,
        )


class ConfiguredPosterior:
    """Compose configured photometric components and score each visit once.

    Attributes
    ----------
    layout : ParameterLayout
        Deterministic canonical free-parameter order and physical metadata.
    free_parameters : tuple of ParameterSpec
        Metadata in the actual order consumed by all numerical entry points.
    prior : ConfiguredPrior
        Bound density and sampler-independent draws for the resolved layout.

    Notes
    -----
    Each component owns native state, and each visit binds one calibration
    and Gaussian term. Canonical parameters can span visits and bandpasses.
    Auxiliary observations belong to the immutable RunSpec and never enter
    scoring in this slice. An instance is intended for serial evaluation.
    """

    def __init__(self, spec: RunSpec) -> None:
        """Construct from resolved records and compile all numerical bindings.

        Parameters
        ----------
        spec : RunSpec
            Resolved LC visits with their astrophysical components, calibration
            and independent additive Gaussian terms.

        Raises
        ------
        ValueError
            If the inputs, associations, prior or model options are outside
            the qualified slice.
        ImportError
            If the selected transit dependency is unavailable.
        """
        self.layout = layout = ParameterLayout(spec.parameters)
        self.free_parameters = layout.free_parameters
        self.prior = ConfiguredPrior(layout)
        dataset_names = {dataset.name for dataset in spec.datasets}
        modeled = ({transit.dataset for transit in spec.transits} | {phase.dataset for phase in spec.phases}
                   | {eclipse.geometry.dataset for eclipse in spec.occultations})
        if (not dataset_names or len(dataset_names) != len(spec.datasets)
                or dataset_names != modeled
                or dataset_names != {noise.dataset for noise in spec.gaussians}
                or dataset_names != {calibration.dataset for calibration in spec.calibrations}
                or len(spec.gaussians) != len(dataset_names) or len(spec.calibrations) != len(dataset_names)):
            raise ValueError("Each distinct light curve requires one Gaussian term, one calibration and an astrophysical component.")
        transits, phases, eclipses = defaultdict(list), defaultdict(list), defaultdict(list)
        for record in spec.transits:
            transits[record.dataset].append(record)
        for phase in spec.phases:
            phases[phase.dataset].append(phase)
        for eclipse in spec.occultations:
            eclipses[eclipse.geometry.dataset].append(eclipse)
        calibrations = {record.dataset: record for record in spec.calibrations}
        noises = {record.dataset: record for record in spec.gaussians}
        visits = []
        for dataset in spec.datasets:
            definitions = transits[dataset.name]
            noise = noises[dataset.name]
            calibration = calibrations[dataset.name]
            if (noise.instrument_model != dataset.instrument_model or noise.category != "gaussian"
                    or noise.jitter_type != "additive" or noise.log10 or noise.use_baluev_factor):
                raise ValueError(f"{dataset.name}: expected linear additive Gaussian noise for its instrument model.")
            components = tuple(
                (TransitIdentity(dataset.name, definition.star, definition.planet, definition.transit_model,
                                 definition.category), build_transit(dataset, definition, layout))
                for definition in definitions
            )
            if len({(identity.star, identity.planet) for identity, _ in components}) != len(components):
                raise ValueError(f"{dataset.name}: multiple primary transits for the same planet.")
            if components:
                times = components[0][1].times
            else:
                columns = [column for column in dataset.columns if column.name == dataset.time_column]
                if len(columns) != 1:
                    raise ValueError(f"{dataset.name}: expected one observation-time column.")
                times = np.asarray(columns[0].values, dtype=np.float64)
                if not times.size or not np.isfinite(times).all():
                    raise ValueError(f"{dataset.name}: observation times must be nonempty and finite.")
                times.setflags(write=False)
            baseline = (calibration.contamination,)
            if calibration.flux_offset is not None:
                baseline += (calibration.flux_offset,)
            drift_time = None
            if calibration.drift is not None:
                tref = calibration.drift_reference_days
                if calibration.flux_offset is None or tref is None or not isfinite(tref):
                    raise ValueError(f"{dataset.name}: linear drift requires an offset and finite reference in days.")
                baseline += (calibration.drift,)
                drift_time = times - tref
                drift_time.setflags(write=False)
            gaussian = AdditiveGaussian(dataset)
            if gaussian.flux.shape != times.shape:
                raise ValueError(f"{dataset.name}: observation flux and time shapes disagree.")
            light = None
            if phases[dataset.name] or eclipses[dataset.name]:
                light = PlanetaryLight(dataset, times, tuple(phases[dataset.name]), tuple(eclipses[dataset.name]), layout)
            visits.append(_Visit(dataset, components, layout.bind(baseline), drift_time,
                                 layout.bind((noise.jitter_parameter,)), gaussian, light))
        self._visits = tuple(visits)

    def _log_likelihood(self, theta: FloatVector, *, strict_native_errors: bool = False) -> float:
        """Sum the independent visit densities for a validated global vector."""
        return sum(visit.score(theta, strict_native_errors=strict_native_errors) for visit in self._visits)

    def log_prior(self, theta: FloatVector) -> float:
        """Evaluate the natural-log marginal prior independently of the model.

        Parameters
        ----------
        theta : ndarray, shape (n_global_free,), dtype float64
            Values in canonical layout order and physical metadata units.

        Returns
        -------
        float
            Sum of one density per independent free coordinate, or negative
            infinity when the point falls outside prior support.

        Raises
        ------
        ValueError
            If the global vector has an incompatible shape or dtype.
        """
        return self.prior(theta)

    def log_likelihood(self, theta: FloatVector) -> float:
        """Evaluate the natural-log likelihood independently of prior support.

        Parameters
        ----------
        theta : ndarray, shape (n_global_free,), dtype float64
            Values in canonical layout order and physical metadata units.

        Returns
        -------
        float
            Sum of normalized visit densities. Invalid predictions or
            densities return negative infinity.

        Raises
        ------
        ValueError
            If the global vector has an incompatible shape or dtype.
        """
        _require_vector(theta, len(self.free_parameters), "Global theta")
        return self._log_likelihood(theta)

    def __call__(self, theta: FloatVector) -> float:
        """Evaluate the scalar log posterior.

        Parameters
        ----------
        theta : ndarray, shape (n_global_free,), dtype float64
            Values in canonical layout order and physical metadata units.

        Returns
        -------
        float
            Natural-log posterior. Prior rejection returns negative infinity
            before model evaluation.

        Raises
        ------
        ValueError
            If the global vector has an incompatible shape or dtype.
        """
        prior = self.log_prior(theta)
        return self._log_likelihood(theta) + prior if isfinite(prior) else -inf

    def with_blobs(self, theta: FloatVector, *,
                   strict_native_errors: bool = False) -> tuple[float, float | None, float | None]:
        """Adapt the posterior to the legacy (posterior, likelihood, prior) tuple.

        Parameters
        ----------
        theta : ndarray, shape (n_global_free,), dtype float64
            Global free vector in layout order.
        strict_native_errors : bool, optional
            Propagate native runtime failures during candidate validation.

        Returns
        -------
        tuple
            Natural-log posterior, likelihood and prior. Prior rejection
            returns `(-inf, None, None)` without evaluating the likelihood.

        Raises
        ------
        RuntimeError
            If strict_native_errors is enabled and native evaluation fails.
        """
        prior = self.log_prior(theta)
        if not isfinite(prior):
            return -inf, None, None
        likelihood = self._log_likelihood(theta, strict_native_errors=strict_native_errors)
        return likelihood + prior, likelihood, prior

    def predict(self, theta: FloatVector) -> tuple[VisitPrediction, ...]:
        """Return owned observed-grid diagnostics in the resolved dataset order.

        Parameters
        ----------
        theta : ndarray, shape (n_global_free,), dtype float64
            Global vector in layout order.

        Returns
        -------
        tuple of VisitPrediction
            Fresh transit, mean and residual arrays in normalized flux. Each
            record carries the identity of its planetary component.

        Raises
        ------
        ValueError
            If the vector is incompatible or transit coordinates are outside
            the supported domain. The close-orbit model sentinel is retained.
        """
        _require_vector(theta, len(self.free_parameters), "Global theta")
        return tuple(visit.predict(theta) for visit in self._visits)

    def mean(self, theta: FloatVector) -> tuple[FloatVector, ...]:
        """Return only the deterministic observed-grid means in dataset order.

        Parameters
        ----------
        theta : ndarray, shape (n_global_free,), dtype float64
            Physical coordinates in canonical layout order.

        Returns
        -------
        tuple of ndarray
            Owned normalized-flux arrays without diagnostic products.
        """
        _require_vector(theta, len(self.free_parameters), "Global theta")
        return tuple(visit.compose(theta, visit.evaluate(theta)) for visit in self._visits)

    def prior_terms(self, theta: FloatVector) -> dict[str, float]:
        """Return independent marginal log densities by canonical name."""
        return self.prior.terms(theta)

    def likelihood_terms(self, theta: FloatVector) -> dict[str, float]:
        """Return visit log densities by dataset identity without applying priors."""
        _require_vector(theta, len(self.free_parameters), "Global theta")
        return {visit.dataset.name: visit.score(theta) for visit in self._visits}
