"""Normalized additive Gaussian likelihood for one resolved light curve."""

from math import isfinite, pi

import numpy as np

from ..parameter_layout import FloatVector
from ..run_spec import DatasetSpec


class AdditiveGaussian:
    """Bind normalized-flux observations and their quoted variances.

    Attributes
    ----------
    flux : ndarray, shape (n_observations,)
        Immutable observed normalized flux in dataset row order.

    Notes
    -----
    The quoted variance is squared once at construction. Each score uses
    fresh arrays. The evaluator stores no prediction or jitter state.
    """

    def __init__(self, dataset: DatasetSpec) -> None:
        """Bind flux and standard errors from the resolved visit.

        Parameters
        ----------
        dataset : DatasetSpec
            Resolved observations in normalized-flux units.

        Raises
        ------
        ValueError
            If the observation columns are missing or inconsistent, or the
            uncertainties cannot be represented as nonnegative variances.
        """
        columns = {column.name: column.values for column in dataset.columns}
        try:
            flux = columns[dataset.flux_column]
            error = columns[dataset.uncertainty_column]
        except KeyError as exc:
            raise ValueError(f"{dataset.name}: missing Gaussian observation column {exc}.") from exc
        with np.errstate(over="ignore"):
            variance = np.square(error, dtype=np.float64)
        if (len(columns) != len(dataset.columns) or flux.shape != error.shape or not flux.size
                or not np.isfinite(flux).all() or not np.isfinite(variance).all() or np.any(error < 0)):
            raise ValueError(f"{dataset.name}: invalid Gaussian observations or uncertainties.")
        self.flux = np.asarray(flux, dtype=np.float64)
        self.flux.setflags(write=False)
        self._variance = variance
        self._variance.setflags(write=False)

    def effective_errors(self, jitter: float) -> FloatVector:
        """Return per-row relative-flux standard deviations with additive jitter.

        Parameters
        ----------
        jitter : float
            Extra standard deviation in normalized flux.

        Returns
        -------
        ndarray, shape (n_observations,)
            Square root of quoted variance plus jitter squared.
        """
        return np.sqrt(self._variance + jitter * jitter)

    def __call__(self, mean: FloatVector, jitter: float) -> float:
        """Score the residuals with additive jitter and full normalization.

        Parameters
        ----------
        mean : ndarray, shape (n_observations,)
            Model predictions in normalized-flux units and dataset row order.
        jitter : float
            Additive standard deviation in normalized-flux units. Its sign
            has no effect on the likelihood. Prior support is applied by
            the caller of the posterior.

        Returns
        -------
        float
            Natural-log density `-0.5 * sum(residual**2/v + log(2*pi*v))`
            with `v = quoted_error**2 + jitter**2`. Invalid or nonfinite
            density evaluations return negative infinity.

        Raises
        ------
        ValueError
            If the model does not have the same shape as the observations.
        """
        if mean.shape != self.flux.shape:
            raise ValueError("Gaussian model flux does not match the observation shape.")
        if not isfinite(jitter):
            return -np.inf
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            variance = self._variance + jitter * jitter
            residual = self.flux - mean
            result = -0.5 * np.sum(residual**2 / variance + np.log((2.0 * pi) * variance))
        return float(result) if isfinite(result) else -np.inf
