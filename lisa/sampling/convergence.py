"""Autocorrelation-time diagnostics for a single interacting emcee ensemble."""

from dataclasses import dataclass
from math import isfinite

import numpy as np


@dataclass(frozen=True)
class Autocorrelation:
    """Per-parameter integrated time in original steps and approximate ESS.

    When the series is too short or degenerate, reliable is False and
    no tau or effective sample size is reported.
    """

    reliable: bool
    tau: np.ndarray | None = None
    effective_samples: np.ndarray | None = None


def autocorrelation(chain: np.ndarray, *, thin: int = 1, tol: float = 50.) -> Autocorrelation:
    """Estimate autocorrelation from shape (step, walker, parameter) samples.

    Parameters
    ----------
    chain : ndarray
        Ensemble after explicit burn-in and optional analysis thinning.
    thin : int, optional
        Spacing in original committed steps.
    tol : float, optional
        Minimum ratio of retained chain length per walker to estimated
        autocorrelation time, in retained-step units.

    Returns
    -------
    Autocorrelation
        The ensemble estimate using emcee's walker-averaged autocorrelation.
        Approximate ESS is retained draws times walkers divided by tau in
        retained-step units. Ensemble interactions limit this approximation.
    """
    if not isfinite(tol) or tol <= 0 or thin < 1:
        raise ValueError("Autocorrelation requires positive finite tol and positive thin.")
    if len(chain) < 4 or np.any(np.ptp(chain, axis=0) == 0):
        return Autocorrelation(False)
    from emcee.autocorr import AutocorrError, integrated_time

    try:
        # Degenerate numerical series can produce NaNs in the autocorrelation.
        with np.errstate(divide="ignore", invalid="ignore"):
            tau = integrated_time(chain, tol=tol)
    except AutocorrError:
        return Autocorrelation(False)
    if not np.all(np.isfinite(tau) & (tau > 0) & (len(chain) >= tau * tol)):
        return Autocorrelation(False)
    return Autocorrelation(True, tau * thin, len(chain) * chain.shape[1] / tau)
