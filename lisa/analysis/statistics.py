"""Empirical marginal intervals and constructed estimators for retained samples."""

from dataclasses import dataclass
from math import ceil, isfinite
from typing import Literal

import numpy as np


@dataclass(frozen=True)
class Circular:
    """Explicit periodic domain [origin, origin + period) in a parameter's units.

    Credible arcs with start greater than end cross the wrapping boundary.
    Equal-tailed intervals and quantiles unwrap around the circular mean,
    using origin as an anchor if the mean direction is undefined.
    """

    period: float
    origin: float = 0.

    def __post_init__(self) -> None:
        if not (isfinite(self.period) and self.period > 0 and isfinite(self.origin)
                and isfinite(self.origin + self.period) and self.origin + self.period > self.origin):
            raise ValueError("A circular domain requires a finite origin and positive finite period.")

    def wrap(self, value: np.ndarray | float) -> np.ndarray | float:
        """Map physical values into the declared periodic domain."""
        return (value - self.origin) % self.period + self.origin

    def difference(self, left: np.ndarray | float, right: np.ndarray | float) -> np.ndarray | float:
        """Return the shortest signed displacement left minus right in physical units."""
        return (left - right + self.period / 2) % self.period - self.period / 2


@dataclass(frozen=True)
class Interval:
    """Absolute credible bounds, possibly a union of several regions.

    Regions are (start, end) tuples in the parameter's units. A circular
    region with start > end crosses the declared wrapping boundary. If a
    histogram HDR covers the whole circular domain, its end is origin+period.
    """

    mass: float
    method: str
    regions: tuple[tuple[float, float], ...]


def probability(value: float) -> float:
    """Validate a probability mass in (0, 1]."""
    if not isfinite(value) or not 0 < value <= 1:
        raise ValueError("Probability mass must be in (0, 1].")
    return float(value)


def _values(values: np.ndarray) -> np.ndarray:
    """Validate one finite retained marginal distribution."""
    data = np.asarray(values, dtype=np.float64)
    if data.ndim != 1 or not data.size or not np.isfinite(data).all():
        raise ValueError("Marginal statistics require a nonempty one-dimensional finite sample.")
    return data


def _ordered(values: np.ndarray, circular: Circular | None) -> np.ndarray:
    """Sort a marginal in physical units, wrapping first for a periodic domain."""
    return np.sort(circular.wrap(values) if circular is not None else values)


def _hdi_members(ordered: np.ndarray, mass: float, circular: Circular | None) -> np.ndarray:
    """Return the smallest arc containing ceil(n*mass) retained samples."""
    size = max(1, ceil(len(ordered) * probability(mass)))
    if circular is None:
        candidates = len(ordered) - size + 1
        array = ordered
    else:
        candidates = len(ordered)
        array = np.concatenate((ordered, ordered + circular.period))
    widths = array[size - 1:size - 1 + candidates] - array[:candidates]
    start = int(np.argmin(widths))
    return array[start:start + size]


def _mean(values: np.ndarray, circular: Circular | None) -> float:
    """Calculate the linear mean or the circular mean direction."""
    if circular is None:
        return float(np.mean(values))
    theta = (circular.wrap(values) - circular.origin) * (2 * np.pi / circular.period)
    z = np.mean(np.exp(1j * theta))
    if abs(z) <= 8 * np.finfo(float).eps:
        return float("nan")
    return float(circular.wrap(circular.origin + np.angle(z) * (circular.period / (2 * np.pi))))


def _unwrapped(values: np.ndarray, circular: Circular | None) -> np.ndarray:
    """Put samples on a branch centered at their circular mean if applicable."""
    if circular is None:
        return values
    reference = _mean(values, circular)
    if not isfinite(reference):
        reference = circular.origin
    return reference + circular.difference(values, reference)


def _multimodal(values: np.ndarray, mass: float, circular: Circular | None,
                bins: int) -> tuple[tuple[float, float], ...]:
    """Estimate disjoint highest-density regions with an equal-width histogram.

    Include all bins tied at the threshold. This finite-sample, bin-dependent
    estimate retains at least the requested histogram mass and can include
    more where the threshold is tied.
    """
    if type(bins) is not int or bins < 2:
        raise ValueError("Multimodal intervals require at least two histogram bins.")
    if circular is not None:
        values = circular.wrap(values)
        span = (circular.origin, circular.origin + circular.period)
    else:
        span = None
    if np.ptp(values) == 0:
        point = float(values[0])
        return ((point, point),)
    counts, edges = np.histogram(values, bins=bins, range=span)
    ordered = np.sort(counts)[::-1]
    threshold = ordered[np.searchsorted(np.cumsum(ordered), ceil(mass * len(values)))]
    retained = counts >= threshold
    change = np.diff(np.r_[False, retained, False].astype(int))
    regions = [(float(edges[start]), float(edges[end]))
               for start, end in zip(np.flatnonzero(change == 1), np.flatnonzero(change == -1), strict=True)]
    if circular is not None and retained[0] and retained[-1] and len(regions) > 1:
        regions = [*regions[1:-1], (regions[-1][0], regions[0][1])]
    elif circular is not None and retained[-1] and not retained.all():
        regions[-1] = (regions[-1][0], circular.origin)
    return tuple(regions)


def interval(values: np.ndarray, mass: float, *, method: Literal["hdi", "eti", "multimodal"] = "hdi",
             circular: Circular | None = None, bins: int = 64) -> Interval:
    """Calculate a marginal credible interval or disjoint credible regions.

    Parameters
    ----------
    values : ndarray, shape (n_samples,)
        Full retained marginal samples in the parameter's physical units.
    mass : float
        Probability in (0, 1].
    method : {'hdi', 'eti', 'multimodal'}, optional
        Shortest empirical interval containing ceil(n*mass) samples, interpolated
        equal-tailed quantiles, or histogram highest-density regions.
    circular : Circular or None, optional
        Explicit periodic domain. Units alone do not imply periodicity.
    bins : int, optional
        Equal-width histogram bins for the multimodal estimate.

    Returns
    -------
    Interval
        Absolute bounds with wrap-aware orientation.
    """
    values = _values(values)
    mass = probability(mass)
    if method == "multimodal":
        return Interval(mass, method, _multimodal(values, mass, circular, bins))
    if method == "hdi":
        sample = _hdi_members(_ordered(values, circular), mass, circular)
        bounds = sample[[0, -1]]
    elif method == "eti":
        bounds = np.quantile(_unwrapped(values, circular), [(1 - mass) / 2, (1 + mass) / 2])
    else:
        raise ValueError(f"Unknown credible interval method {method!r}.")
    if circular is not None:
        bounds = circular.wrap(bounds)
    return Interval(mass, method, ((float(bounds[0]), float(bounds[1])),))


def marginal_median(values: np.ndarray, *, circular: Circular | None = None) -> float:
    """Return the median in the same convention as marginal, without other summaries.

    Parameters
    ----------
    values : ndarray, shape (n_samples,)
        Nonempty finite marginal samples in the parameter's physical units.
    circular : Circular or None, optional
        Unwrap on the circular mean branch before computing the median.

    Returns
    -------
    float
        Median in physical units, wrapped to the declared periodic domain
        when applicable.
    """
    median = float(np.median(_unwrapped(_values(values), circular)))
    return float(circular.wrap(median)) if circular is not None else median


def marginal(values: np.ndarray, *, mass: float = .03, circular: Circular | None = None,
             quantiles: tuple[float, ...] = (.16, .5, .84)) -> dict:
    """Return mean, standard deviation, median, quantiles and narrow-HDI mean.

    The population standard deviation uses retained draws. Circular scale is
    the RMS shortest displacement around the mean direction in physical
    units. If that direction is undefined, its mean and scale are NaN.
    Circular narrow-HDI means average on the selected unwrapped arc.
    """
    values = _values(values)
    unwrapped = _unwrapped(values, circular)
    quantile_values = np.quantile(unwrapped, quantiles)
    median = float(np.median(unwrapped))
    hdi_mean = float(np.mean(_hdi_members(_ordered(values, circular), mass, circular)))
    mean = _mean(values, circular)
    if circular is not None:
        median, hdi_mean = circular.wrap(median), circular.wrap(hdi_mean)
        quantile_values = circular.wrap(quantile_values)
        std = np.sqrt(np.mean(circular.difference(values, mean)**2))
    else:
        std = np.std(values)
    return {"mean": mean, "std": float(std), "median": median,
            "marginal_hdi_mean": hdi_mean, "quantiles": dict(zip(quantiles, quantile_values, strict=True))}
