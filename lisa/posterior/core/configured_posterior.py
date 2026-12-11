"""Sampler-independent configured posterior for the qualified EulerCam slice."""

from collections.abc import Callable
from dataclasses import dataclass
from math import inf, isfinite

from ..exoplanet.model.gravgroup.configured_transit import BatmanTransit, build_transit
from .likelihood.configured_gaussian import AdditiveGaussian
from .parameter_layout import FloatVector, ParameterLayout, ParameterProjection, _require_vector
from .prior.prior_function import NormalPrior, UniformPrior
from .run_spec import ParameterSpec, RunSpec


_PRIORS = {"normal": NormalPrior, "uniform": UniformPrior}


@dataclass(frozen=True)
class TransitIdentity:
    """Identity of one planetary contribution within a resolved dataset.

    The stellar and planetary names are scoped to the RunSpec object.
    Instrument identity and instrument-model assignment belong to the
    dataset, while the named transit definition belongs to this component.
    """

    dataset: str
    star: str
    planet: str
    model: str


@dataclass(frozen=True)
class VisitPrediction:
    """Owned observed-grid predictions in normalized-flux units.

    The transit perturbation, composed mean and data-minus-mean residual
    have shape (n_observations,) and retain original dataset row order.
    Arrays from different calls are independent.
    """

    component: TransitIdentity
    transit: FloatVector
    mean: FloatVector
    residual: FloatVector


@dataclass(frozen=True)
class _Visit:
    """Bind one qualified planetary evaluator and the dataset's own terms."""

    component: TransitIdentity
    transit: BatmanTransit
    baseline: ParameterProjection
    jitter: ParameterProjection
    gaussian: AdditiveGaussian

    def compose(self, theta: FloatVector, perturbation: FloatVector) -> FloatVector:
        """Apply the reference level, contamination and offset in legacy order.

        Parameters
        ----------
        theta : ndarray, shape (n_global_free,)
            Global vector in layout order. Only baseline bindings are read.
        perturbation : ndarray, shape (n_observations,)
            Zero-baseline planetary contribution in normalized flux.

        Returns
        -------
        ndarray, shape (n_observations,)
            Fresh composed mean `(1 + perturbation)*(1 - contamination) + offset`.
            The close-orbit sentinel propagates before composition.
        """
        if perturbation[0] == -inf and (perturbation == -inf).all():
            return perturbation.copy()
        values = self.baseline.physical_values(self.baseline.project(theta))
        offset = values[1] if values.size == 2 else 0.0
        return (1.0 + perturbation) * (1.0 - float(values[0])) + float(offset)

    def evaluate_transit(self, theta: FloatVector) -> FloatVector:
        """Read a global vector and return a fresh visit transit perturbation."""
        return self.transit(self.transit.projection.project(theta))

    def score(self, theta: FloatVector) -> float:
        """Score one visit at a global point without applying any prior."""
        try:
            perturbation = self.evaluate_transit(theta)
        except ValueError:
            # The projection already validated the global vector. The transit
            # rejects nonfinite and out-of-domain coordinates before batman.
            return -inf
        jitter, = self.jitter.physical_values(self.jitter.project(theta))
        return self.gaussian(self.compose(theta, perturbation), jitter)


def _marginal(parameter: ParameterSpec) -> Callable[[float], float]:
    """Compile the existing scalar log density for one canonical free slot.

    Parameters
    ----------
    parameter : ParameterSpec
        Canonical identity with a resolved marginal prior and physical unit.

    Returns
    -------
    callable
        Scalar natural-log density in the parameter's units. These legacy
        factories use inclusive endpoints. Bounded normal priors use the
        ordinary normal normalization inside their support.

    Raises
    ------
    ValueError
        If the prior family or supplied arguments are unsupported.
    """
    prior = parameter.prior
    implementation = _PRIORS.get(prior.category) if prior is not None else None
    if implementation is None:
        category = prior.category if prior is not None else None
        raise ValueError(f"{parameter.name}: unsupported marginal prior {category!r}.")
    arguments = dict(prior.arguments)
    try:
        if len(arguments) != len(prior.arguments):
            raise ValueError("duplicate arguments")
        implementation.check_args(arguments)
        if prior.category == "normal" and (
            not isfinite(arguments["mu"]) or not isfinite(arguments["sigma"]) or arguments["sigma"] <= 0
        ):
            raise ValueError("normal mean and positive standard deviation must be finite")
        density = implementation(**arguments)
        if not density.vmin < density.vmax or (
            prior.category == "uniform" and not isfinite(density.vmax - density.vmin)
        ):
            raise ValueError("invalid prior support")
        return density.create_logpdf()
    except (AttributeError, TypeError, ValueError, ArithmeticError) as exc:
        raise ValueError(f"{parameter.name}: invalid {prior.category} prior: {exc}") from exc


class ConfiguredPosterior:
    """Evaluate the resolved EulerCam transit, observations and marginal priors.

    Attributes
    ----------
    layout : ParameterLayout
        Deterministic canonical free-parameter order and physical metadata.
    free_parameters : tuple of ParameterSpec
        Metadata in the actual order consumed by all numerical entry points.

    Notes
    -----
    Each visit has its own native transit and dataset-level Gaussian term.
    Canonical stellar and planetary inputs can be shared across evaluators.
    This proof binds one planetary contribution per dataset. All model state
    belongs to this instance, which is intended for serial evaluation.
    """

    def __init__(self, spec: RunSpec) -> None:
        """Construct from resolved records and compile all numerical bindings.

        Parameters
        ----------
        spec : RunSpec
            One or two resolved LC visits with one primary transit and one
            linear additive Gaussian likelihood per dataset.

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
        self._priors = tuple(_marginal(parameter) for parameter in self.free_parameters)
        dataset_names = tuple(dataset.name for dataset in spec.datasets)
        if (not dataset_names or len(set(dataset_names)) != len(dataset_names)
                or set(dataset_names) != {transit.dataset for transit in spec.transits}
                or len(spec.transits) != len(dataset_names)
                or set(dataset_names) != {noise.dataset for noise in spec.gaussians}
                or len(spec.gaussians) != len(dataset_names)):
            raise ValueError("R08 requires one transit and one Gaussian term per distinct dataset.")
        transits = {record.dataset: record for record in spec.transits}
        noises = {record.dataset: record for record in spec.gaussians}
        visits = []
        for dataset in spec.datasets:
            definition = transits[dataset.name]
            noise = noises[dataset.name]
            if (noise.instrument_model != dataset.instrument_model or noise.category != "gaussian"
                    or noise.jitter_type != "additive" or noise.log10 or noise.use_baluev_factor):
                raise ValueError(f"{dataset.name}: expected linear additive Gaussian noise for its instrument model.")
            transit = build_transit(dataset, definition, layout)
            baseline = (definition.contamination,)
            if definition.flux_offset is not None:
                baseline += (definition.flux_offset,)
            gaussian = AdditiveGaussian(dataset)
            if gaussian.flux.shape != transit.times.shape:
                raise ValueError(f"{dataset.name}: observation flux and time shapes disagree.")
            visits.append(_Visit(TransitIdentity(dataset.name, definition.star, definition.planet,
                                                 definition.transit_model),
                                 transit, layout.bind(baseline), layout.bind((noise.jitter_parameter,)), gaussian))
        self._visits = tuple(visits)

    def _log_prior(self, theta: FloatVector) -> float:
        """Sum the scalar marginal log densities once per global slot."""
        return float(sum(density(value) for density, value in zip(self._priors, theta)))

    def _log_likelihood(self, theta: FloatVector) -> float:
        """Sum the independent visit densities for a validated global vector."""
        return sum(visit.score(theta) for visit in self._visits)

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
        _require_vector(theta, len(self.free_parameters), "Global theta")
        return self._log_prior(theta)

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

    def with_blobs(self, theta: FloatVector) -> tuple[float, float | None, float | None]:
        """Adapt the posterior to the legacy (posterior, likelihood, prior) tuple.

        Parameters
        ----------
        theta : ndarray, shape (n_global_free,), dtype float64
            Global free vector in layout order.

        Returns
        -------
        tuple
            Natural-log posterior, likelihood and prior. Prior rejection
            returns `(-inf, None, None)` without evaluating the likelihood.
        """
        prior = self.log_prior(theta)
        if not isfinite(prior):
            return -inf, None, None
        likelihood = self._log_likelihood(theta)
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
        predictions = []
        for visit in self._visits:
            transit = visit.evaluate_transit(theta)
            mean = visit.compose(theta, transit)
            predictions.append(VisitPrediction(visit.component, transit, mean, visit.gaussian.flux - mean))
        return tuple(predictions)

    def prior_terms(self, theta: FloatVector) -> dict[str, float]:
        """Return independent marginal log densities by canonical name."""
        _require_vector(theta, len(self.free_parameters), "Global theta")
        return {name: float(density(value))
                for name, density, value in zip(self.layout.names, self._priors, theta)}

    def likelihood_terms(self, theta: FloatVector) -> dict[str, float]:
        """Return visit log densities by dataset identity without applying priors."""
        _require_vector(theta, len(self.free_parameters), "Global theta")
        return {visit.component.dataset: visit.score(theta) for visit in self._visits}
