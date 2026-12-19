"""Opt-in diagnostics of retained statistical selections and their prefixes.

These reports use the same emcee autocorrelation definition and length test
as the conservative aggregate diagnostic. They are analysis records, separate
from the automatic stopping rule.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from math import ceil, isfinite
from numbers import Integral
from typing import Literal, TYPE_CHECKING

import numpy as np

from .statistics import Circular, Interval, interval, marginal_median, probability

if TYPE_CHECKING:
    from .samples import PosteriorSelection, SampleParameter, Selection


DiagnosticStatus = Literal["qualified", "provisional", "insufficient_steps",
                           "constant_series", "nonfinite_samples", "invalid_tau"]


@dataclass(frozen=True)
class ParameterDiagnostic:
    """Autocorrelation diagnostic of one canonical free parameter.

    Attributes
    ----------
    slot : int
        Zero-based position in the stored canonical layout.
    parameter : SampleParameter
        Canonical identity (name), meaning and physical unit.
    retained_steps, n_walkers, thin : int
        Retained steps per walker, walker count and original step spacing.
    status : DiagnosticStatus
        Length qualification or the reason estimates cannot be used.
    reason : str
        Explanation of the status.
    constant_walkers, nonfinite_walkers : tuple of int
        Original zero-based walker IDs affected by constant series or
        nonfinite samples. All selected walkers remain part of the calculation.
    tau_retained, tau_original : float or None
        Integrated autocorrelation time in retained and original steps.
    n_over_tau, effective_samples : float or None
        Length per walker divided by tau and approximate ensemble ESS,
        equal to retained_steps * n_walkers / tau.
    projected_additional_steps : int or None
        Additional original steps for the current estimate to meet the
        requested length ratio, conditional on stable tau and spacing.
        None denotes an unavailable estimate or unrepresentable projection.
    """

    slot: int
    parameter: SampleParameter
    retained_steps: int
    n_walkers: int
    thin: int
    status: DiagnosticStatus
    reason: str
    constant_walkers: tuple[int, ...] = ()
    nonfinite_walkers: tuple[int, ...] = ()
    tau_retained: float | None = None
    tau_original: float | None = None
    n_over_tau: float | None = None
    effective_samples: float | None = None
    projected_additional_steps: int | None = None

    @property
    def name(self) -> str:
        """Return the canonical parameter name."""
        return self.parameter.name

    @property
    def qualified(self) -> bool:
        """Indicate satisfaction of the length criterion for this parameter."""
        return self.status == "qualified"


@dataclass(frozen=True)
class ConvergenceReport:
    """Parameter-wise diagnostics in stored layout order for a pinned selection.

    The selection identifies the trajectory, science, committed length and
    original step range. The tolerance is the required length-to-tau ratio.
    A qualified row meets a length criterion, which alone cannot establish
    stationarity. Ensemble walker interactions limit the ESS approximation.
    """

    selection: Selection
    tol: float
    parameters: tuple[ParameterDiagnostic, ...]


@dataclass(frozen=True)
class DiagnosticPrefix:
    """Numerical diagnostics and marginal summaries of one cumulative prefix.

    Attributes
    ----------
    report : ConvergenceReport
        Diagnostics and original half-open selection of this prefix.
    last_step : int
        Original zero-based committed coordinate of its last retained step.
    retained_steps, retained_samples : int
        Prefix length per walker and number of joint rows over all walkers.
    medians : tuple of float or None
        Marginal medians in canonical layout order and physical units.
    credible_intervals : tuple
        Per-parameter tuples of Interval records in requested mass order.
        None for parameters with nonfinite samples, as with medians.
    """

    report: ConvergenceReport
    last_step: int
    retained_steps: int
    retained_samples: int
    medians: tuple[float | None, ...]
    credible_intervals: tuple[tuple[Interval, ...] | None, ...]


@dataclass(frozen=True)
class ConvergenceHistory:
    """Cumulative prefix diagnostics with the parent selection and settings.

    The prefixes use the parent discard, thinning and walker selection.
    The interval settings include any explicit periodic domains.
    Only numerical summaries are retained, independent of the source arrays.
    """

    selection: Selection
    tol: float
    credible_levels: tuple[float, ...]
    interval_method: str
    bins: int
    circular: tuple[tuple[str, Circular], ...]
    prefixes: tuple[DiagnosticPrefix, ...]


def _validate_selection(posterior: PosteriorSelection, tol: float) -> None:
    """Check length threshold and correspondence of the nonempty chain to its metadata."""
    selection = posterior.selection
    if not isfinite(tol) or tol <= 0:
        raise ValueError("Autocorrelation requires a positive finite tol.")
    if (selection.thin < 1 or not 0 <= selection.start < selection.stop <= selection.committed_steps
            or posterior.chain.ndim != 3 or min(posterior.chain.shape) < 1
            or posterior.chain.shape[0] != len(range(selection.start, selection.stop, selection.thin))
            or posterior.chain.shape[2] != len(posterior.parameters)):
        raise ValueError("Diagnostics require a nonempty aligned posterior selection.")


def _diagnose(values: np.ndarray, parameter: SampleParameter, slot: int,
              thin: int, tol: float, walkers: np.ndarray) -> ParameterDiagnostic:
    """Estimate one (retained step, walker) series with the emcee window rule.

    Compute on every selected walker, mapping affected columns to the
    supplied original walker IDs. Recover emcee's estimate from AutocorrError
    when its length criterion fails.
    """
    from emcee.autocorr import AutocorrError, integrated_time

    n_steps, n_walkers = values.shape
    finite = np.isfinite(values).all(axis=0)
    nonfinite = tuple(int(i) for i in walkers[~finite])
    constant = (tuple(int(i) for i in walkers[finite & np.all(values == values[0], axis=0)])
                if n_steps > 1 else ())

    def record(status: DiagnosticStatus, reason: str, **estimates: object) -> ParameterDiagnostic:
        """Bind the same parameter and selection counts to each outcome."""
        return ParameterDiagnostic(slot, parameter, n_steps, n_walkers, thin, status, reason,
                                   constant, nonfinite, **estimates)

    if nonfinite:
        return record("nonfinite_samples", "At least one walker contains nonfinite samples.")
    if n_steps < 4:
        return record("insufficient_steps", "At least four retained steps per walker are required.")
    if constant:
        return record("constant_series", "At least one walker has a constant parameter series.")

    with np.errstate(divide="ignore", invalid="ignore", over="ignore", under="ignore"):
        try:
            estimate = integrated_time(values, tol=tol)
        except AutocorrError as exc:
            estimate = exc.tau
    tau = float(estimate[0])
    if not isfinite(tau) or tau <= 0:
        return record("invalid_tau", "The autocorrelation estimate is nonfinite or nonpositive.")

    target = tol * tau
    qualified = n_steps >= target
    reason = ("Meets the requested autocorrelation length criterion." if qualified else
              "The retained series is shorter than the requested multiple of estimated tau.")
    additional = thin * max(0, ceil(target) - n_steps) if isfinite(target) else None
    if additional is None:
        reason += " The additional-step projection exceeds floating-point range."
    tau_original = tau * thin
    ratio = n_steps / tau
    ess = n_steps * n_walkers / tau
    return record("qualified" if qualified else "provisional", reason,
                  tau_retained=tau, tau_original=tau_original, n_over_tau=ratio, effective_samples=ess,
                  projected_additional_steps=additional)


def parameter_report(posterior: PosteriorSelection, *, tol: float = 50.) -> ConvergenceReport:
    """Return all independent parameter diagnostics for one posterior selection.

    Parameters
    ----------
    posterior : PosteriorSelection
        Nonempty chain with (step, walker, canonical parameter) axes.
    tol : float, optional
        Positive finite minimum length/tau ratio, as in the aggregate check.

    Returns
    -------
    ConvergenceReport
        Qualified or provisional estimates and explicit unavailable states.
    """
    _validate_selection(posterior, tol)
    return _report(posterior.chain, posterior.parameters, posterior.selection, float(tol), posterior.walkers)


def _report(chain: np.ndarray, parameters: tuple[SampleParameter, ...], selection: Selection,
            tol: float, walkers: np.ndarray) -> ConvergenceReport:
    """Calculate a report from a validated chain or prefix view."""
    records = tuple(_diagnose(chain[..., slot], parameter, slot, selection.thin, tol, walkers)
                    for slot, parameter in enumerate(parameters))
    return ConvergenceReport(selection, tol, records)


def _prefix_stops(selection: Selection, n_steps: int, stops: Sequence[int] | None,
                  every: int | None) -> tuple[tuple[int, int], ...]:
    """Resolve exclusive original stop coordinates to increasing retained counts.

    Exactly one request is required. Frequency counts retained steps and
    includes the full selection. Explicit stops use the run reader's convention.
    """
    if (stops is None) == (every is None):
        raise ValueError("Specify exactly one of stops or every for diagnostic history.")
    if every is not None:
        if isinstance(every, bool) or not isinstance(every, Integral) or every < 1:
            raise ValueError("every must be a positive integer number of retained steps.")
        return tuple((selection.start + n * selection.thin, n)
                     for n in range(int(every), n_steps, int(every))) + ((selection.stop, n_steps),)
    endpoints = []
    previous_stop, previous_count = selection.start, 0
    assert stops is not None
    for stop in stops:
        if isinstance(stop, bool) or not isinstance(stop, Integral) or not previous_stop < stop <= selection.stop:
            raise ValueError("stops must be increasing integer exclusive endpoints within the selection.")
        end = int(stop)
        count = len(range(selection.start, end, selection.thin))
        if count <= previous_count:
            raise ValueError("Each prefix stop must add at least one retained step.")
        endpoints.append((end, count))
        previous_stop, previous_count = end, count
    if not endpoints:
        raise ValueError("stops must contain at least one prefix endpoint.")
    return tuple(endpoints)


def prefix_history(posterior: PosteriorSelection, *, stops: Sequence[int] | None,
                   every: int | None, tol: float, credible_levels: Sequence[float],
                   interval_method: Literal["hdi", "eti", "multimodal"],
                   circular: Mapping[str, Circular], bins: int) -> ConvergenceHistory:
    """Calculate cumulative diagnostics and marginal intervals from prefix views.

    A single selection owns the source chain. Each prefix uses its original
    discard, spacing and walker identities. Marginal arrays are gathered
    one parameter at a time for summary calculations. The output retains
    summary records only, without additional chain copies or disk reads.
    """
    _validate_selection(posterior, tol)
    endpoints = _prefix_stops(posterior.selection, len(posterior.chain), stops, every)
    levels = tuple(probability(level) for level in credible_levels)
    if interval_method not in ("hdi", "eti", "multimodal"):
        raise ValueError(f"Unknown credible interval method {interval_method!r}.")
    if interval_method == "multimodal" and (type(bins) is not int or bins < 2):
        raise ValueError("Multimodal intervals require at least two histogram bins.")

    prefixes = []
    walkers = posterior.walkers
    for stop, count in endpoints:
        selection = replace(posterior.selection, stop=stop)
        chain = posterior.chain[:count]
        report = _report(chain, posterior.parameters, selection, float(tol), walkers)
        medians, intervals = [], []
        for diagnostic in report.parameters:
            if diagnostic.nonfinite_walkers:
                medians.append(None)
                intervals.append(None)
                continue
            values = chain[..., diagnostic.slot].reshape(-1)
            domain = circular.get(diagnostic.name)
            medians.append(marginal_median(values, circular=domain))
            intervals.append(tuple(interval(values, level, method=interval_method, circular=domain, bins=bins)
                                   for level in levels))
        last_step = selection.start + (count - 1) * selection.thin
        prefixes.append(DiagnosticPrefix(report, last_step, count, count * chain.shape[1],
                                         tuple(medians), tuple(intervals)))
    return ConvergenceHistory(posterior.selection, float(tol), levels, interval_method, bins,
                              tuple(sorted(circular.items())), tuple(prefixes))
