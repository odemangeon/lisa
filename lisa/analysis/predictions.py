"""Scientific photometric results, component selection and serial batch summaries."""

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from .samples import JointSamples
from .statistics import probability

if TYPE_CHECKING:
    from ..posterior.core.configured_posterior import VisitPrediction
    from ..posterior.core.likelihood.decorrelation.configured_spline import SplinePrediction
    from ..posterior.core.photometric_grid import AstrophysicalPrediction


Component = tuple[str, ...]
ComponentSelection = Sequence[str | Component]
DEFAULT_MEMORY_BYTES = 512 * 1024**2


def _components(request: ComponentSelection) -> tuple[Component, ...]:
    """Normalize scalar component names and explicit identity tuples."""
    if isinstance(request, str):
        raise ValueError("Provide a sequence of component names or identity tuples.")
    keys = tuple((item,) if isinstance(item, str) else tuple(item) for item in request)
    if (not keys or any(not key or not all(isinstance(part, str) and part for part in key) for key in keys)
            or len(keys) != len(set(keys))):
        raise ValueError("Select distinct named prediction components.")
    return keys


@dataclass(frozen=True)
class ObservedVisit:
    """One scored visit with observed rows and an aligned model view.

    Time is in native days. Flux, quoted error and all forward additive terms
    are in normalized-flux units. Transformed errors describe noise scales
    conditional on the fitted dilution and decorrelation.
    """

    time: np.ndarray
    observation: np.ndarray
    observed_error: np.ndarray
    model: "VisitPrediction"

    @property
    def instrument_corrected_observation(self) -> np.ndarray:
        """Return the diluted observations with additive baselines removed."""
        return self.model.instrument_corrected(self.observation)

    @property
    def astrophysical_observation(self) -> np.ndarray:
        """Return corrected observations divided by dilution and minus one."""
        return self.model.undilute(self.observation)

    @property
    def astrophysical_observed_error(self) -> np.ndarray:
        """Scale quoted observational error by the absolute inverse dilution."""
        return self.observed_error / abs(self.model._invertible_dilution())

    @property
    def astrophysical_effective_error(self) -> np.ndarray:
        """Scale effective white-noise error, including the fitted jitter."""
        return self.model.undiluted_error


@dataclass(frozen=True)
class ObservedPrediction:
    """Owned predictions for selected visits and optional joint fit diagnostics.

    Attributes
    ----------
    visits : tuple of ObservedVisit
        Native rows for each requested light curve. The model exposes
        named spline_corrections and their sum as cumulative_spline.
    splines : tuple of SplinePrediction
        All fitted operations in execution order when requested, otherwise
        empty. Use definition.matches to identify members, including visits
        outside the display subset. See docs/architecture_refactoring/B3A_SPLINES.md.
    """

    visits: tuple[ObservedVisit, ...]
    splines: tuple["SplinePrediction", ...] = ()

    def visit(self, dataset: str) -> ObservedVisit:
        """Return the selected visit by canonical dataset name."""
        for visit in self.visits:
            if visit.model.dataset == dataset:
                return visit
        raise KeyError(dataset)


@dataclass(frozen=True)
class PredictionKey:
    """Identify a batch component on one specific dataset or prediction grid."""

    dataset: str
    component: Component


@dataclass(frozen=True)
class PredictionSummary:
    """Pointwise deterministic model mean, median, quantiles and equal-tailed bands."""

    mean: np.ndarray
    median: np.ndarray
    quantiles: Mapping[float, np.ndarray]
    credible_bands: Mapping[float, tuple[np.ndarray, np.ndarray]]


@dataclass(frozen=True)
class PredictionBatch:
    """Retained (joint sample, time) model arrays and their original sample IDs.

    Values maps PredictionKey to float64 arrays with one row per sample.
    Time gives time coordinates per dataset. Retained arrays use about 8
    bytes per sample, grid point and component, excluding model workspace.
    """

    samples: JointSamples
    time: Mapping[str, np.ndarray]
    values: Mapping[PredictionKey, np.ndarray]

    def _values(self, component: str | Component, dataset: str | None) -> np.ndarray:
        """Resolve exactly one requested numerical component."""
        key, = _components((component,))
        matches = [value for label, value in self.values.items()
                   if label.component == key and (dataset is None or label.dataset == dataset)]
        if len(matches) != 1:
            raise ValueError("Select one retained prediction component and dataset.")
        return matches[0]

    def summary(self, component: str | Component, *, dataset: str | None = None,
                quantiles: Sequence[float] = (.16, .84), credible_levels: Sequence[float] = (.68, .95)
                ) -> PredictionSummary:
        """Summarize deterministic model uncertainty on each grid point.

        Equal-tailed bands marginalize retained parameter vectors without
        observational noise. Averages are calculated in prediction space.
        """
        values = self._values(component, dataset)
        levels = tuple(probability(level) for level in credible_levels)
        tails = {level: ((1-level)/2, (1+level)/2) for level in levels}
        requested = tuple(dict.fromkeys((.5, *quantiles, *(q for pair in tails.values() for q in pair))))
        by_quantile = dict(zip(requested, np.quantile(values, requested, axis=0), strict=True))
        bands = {level: (by_quantile[lo], by_quantile[hi]) for level, (lo, hi) in tails.items()}
        return PredictionSummary(values.mean(axis=0), by_quantile[.5],
                                 {q: by_quantile[q] for q in quantiles}, bands)

    def representative_sample(
        self, component: str | Component, *, dataset: str | None = None,
        method: str = "closest_to_mean", weights: np.ndarray | None = None, target: np.ndarray | None = None,
    ) -> JointSamples:
        """Return the actual joint draw closest to a specified grid prediction.

        Weights and an optional explicit target each have shape (n_time,).
        Zero weight excludes a point. Without a target, use the pointwise mean
        or median according to method. Ties follow input row order. No
        additional scientific evaluations are needed.
        """
        values = self._values(component, dataset)
        grid_shape = values.shape[1:]
        if method not in {"closest_to_mean", "closest_to_median"}:
            raise ValueError(f"Unknown representative prediction method {method!r}.")
        if target is None:
            target = values.mean(axis=0) if method == "closest_to_mean" else np.median(values, axis=0)
        else:
            target = np.asarray(target, dtype=np.float64)
        if target.shape != grid_shape or not np.isfinite(target).all():
            raise ValueError("Target must be a finite vector aligned to the prediction grid.")
        if weights is None:
            weights = np.ones(grid_shape)
        else:
            weights = np.asarray(weights, dtype=np.float64)
        if (weights.shape != grid_shape or not np.isfinite(weights).all()
                or np.any(weights < 0) or not np.any(weights > 0)):
            raise ValueError("Weights must be finite, nonnegative, grid-aligned and have positive support.")
        # One row at a time avoids allocating a second prediction-sized array.
        distance = np.array([np.dot(weights, (row-target)**2) for row in values])
        return self.samples.subset(np.array([np.argmin(distance)]))


def _named_light(view: "VisitPrediction | AstrophysicalPrediction", *, grid: bool) -> dict:
    """Expose native component arrays using their configured scientific identities."""
    transits = view.transits if grid else view.components
    arrays = {("transit", p.identity.star, p.identity.planet, p.identity.model): p.flux for p in transits}
    intrinsic_only = view.intrinsic_only if grid else ()
    intrinsic = (*intrinsic_only, *((p.definition, p.intrinsic) for p in view.phases))
    for definition, flux in intrinsic:
        arrays["phase_intrinsic", definition.star, definition.planet, definition.model] = flux
    for p in view.phases:
        definition = p.definition
        arrays["phase_visible", definition.star, definition.planet, definition.model] = p.visible
        if definition.is_stellar:
            arrays[definition.family, definition.star, definition.planet, definition.model] = p.visible
    for p in view.occultations:
        arrays["occultation", p.geometry.star, p.geometry.planet, p.definition.model] = p.flux
    for p in view.visibility:
        geometry = p.geometry
        arrays["visibility", geometry.star, geometry.planet, geometry.orbital_model, geometry.radius_ratio] = p.fraction
    return arrays


def _planet(view: "VisitPrediction | AstrophysicalPrediction", key: Component, *, visible: bool,
            grid: bool) -> np.ndarray | None:
    """Sum only nonstellar analytic flux from the requested planet or planets."""
    intrinsic_only = view.intrinsic_only if grid else ()
    phases = (*(intrinsic_only if not visible else ()),
              *((p.definition, p.visible if visible else p.intrinsic) for p in view.phases))
    selected = [flux for definition, flux in phases if not definition.is_stellar
                and (len(key) == 1 or key[1:] == (definition.star, definition.planet))]
    if not selected:
        return None
    total = selected[0].copy()
    for flux in selected[1:]:
        total += flux
    return total


def observed_components(result: ObservedPrediction, request: tuple[Component, ...]) -> dict[PredictionKey, np.ndarray]:
    """Project only retained observed-grid arrays in their correct flux frames."""
    arrays = {}
    for visit in result.visits:
        model = visit.model
        named = _named_light(model, grid=False)
        named.update({("spline", p.operation): p.flux for p in model.spline_corrections})
        simple = {"mean": model.mean, "initial_mean": model.initial_mean, "residual": model.residual,
                  "diluted_model": model.diluted_model, "transit": model.transit, "drift": model.drift,
                  "astrophysical": model.astrophysical, "effective_error": model.effective_error}
        for key in request:
            name = key[0]
            if key in named:
                value = named[key]
            elif name in {"intrinsic_planet_flux", "visible_planet_flux"}:
                value = _planet(model, key, visible=name == "visible_planet_flux", grid=False)
            elif len(key) == 1:
                if name == "cumulative_spline":
                    value = model.cumulative_spline
                elif name in {"instrument_corrected_observation", "astrophysical_observation",
                              "astrophysical_observed_error", "astrophysical_effective_error"}:
                    value = getattr(visit, name)
                elif name in {"dilution", "offset"}:
                    value = np.full_like(visit.time, getattr(model, name))
                elif name == "instrument_baseline":
                    value = model.offset + model.drift
                else:
                    value = simple.get(name)
            else:
                value = None
            if value is not None:
                arrays[PredictionKey(model.dataset, key)] = value
    return arrays


def grid_components(result: "AstrophysicalPrediction", request: tuple[Component, ...]) -> dict[PredictionKey, np.ndarray]:
    """Project selected arbitrary-grid astrophysical arrays with stable identities."""
    named = _named_light(result, grid=True)
    named[("astrophysical",)], named[("transit",)] = result.total, result.transit
    arrays = {}
    for key in request:
        name = key[0]
        if name in {"intrinsic_planet_flux", "visible_planet_flux"}:
            value = _planet(result, key, visible=name == "visible_planet_flux", grid=True)
        else:
            value = named.get(key)
        if value is not None:
            arrays[PredictionKey(result.dataset, key)] = value
    return arrays


def collect_predictions(samples: JointSamples, request: tuple[Component, ...],
                        evaluate: Callable[[np.ndarray], dict[PredictionKey, np.ndarray]],
                        times: Mapping[str, np.ndarray], max_bytes: int) -> PredictionBatch:
    """Evaluate one row at a time, retaining only selected aligned arrays.

    Check the allocation budget from the first scientific evaluation before
    allocating the (sample, time) outputs. Model workspace is separate.
    """
    if type(max_bytes) is not int or max_bytes < 1:
        raise ValueError("max_bytes must be a positive integer.")
    if not len(samples.values):
        raise ValueError("Batch prediction requires at least one joint sample.")
    result = {}
    for i, vector in enumerate(samples.values):
        views = evaluate(vector)
        if i == 0:
            missing = set(request) - {key.component for key in views}
            if missing:
                raise ValueError(f"Requested components are unavailable: {sorted(missing)}.")
            needed = len(samples.values) * sum(v.size * 8 for v in views.values())
            if needed > max_bytes:
                raise MemoryError(f"Retaining these predictions needs {needed:,} bytes (limit {max_bytes:,}).")
            result = {key: np.empty((len(samples.values), v.size), dtype=np.float64) for key, v in views.items()}
        if views.keys() != result.keys():
            raise ValueError(f"Scientific prediction component identities changed at sample {i}.")
        for key, value in views.items():
            if not np.isfinite(value).all():
                raise ValueError(f"Nonfinite prediction for {key} at sample {i}.")
            result[key][i] = value
    for array in result.values():
        array.setflags(write=False)
    return PredictionBatch(samples, {name: times[name] for name in times if any(key.dataset == name for key in result)},
                           result)
