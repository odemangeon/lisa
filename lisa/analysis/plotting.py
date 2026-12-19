"""Optional Matplotlib views of numerical configured analysis results."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING
import warnings

import numpy as np

from .convergence import ConvergenceHistory
from .predictions import Component, ObservedVisit, PredictionBatch, _components, grid_components
from .samples import JointSamples, PosteriorSelection, _normalize_walkers

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure
    from ..posterior.core.likelihood.decorrelation.configured_spline import SplinePrediction
    from ..posterior.core.photometric_grid import AstrophysicalPrediction
    from ..posterior.core.run_spec import AuxiliarySpec


def _panels(rows: int, columns: int, axes=None, *, sharex=False, figsize=None) -> tuple[Figure, np.ndarray]:
    """Create or validate a flat array of axes belonging to one figure."""
    import matplotlib.pyplot as plt

    if axes is None:
        figure, axes = plt.subplots(rows, columns, squeeze=False, sharex=sharex, figsize=figsize,
                                    layout="constrained")
    else:
        axes = np.asarray(axes, dtype=object).ravel()
        if len(axes) != rows * columns:
            raise ValueError(f"Provide exactly {rows * columns} axes.")
        figure = axes[0].figure
        if any(axis.figure is not figure for axis in axes):
            raise ValueError("Axes must belong to one figure.")
    return figure, np.asarray(axes).ravel()


def _positions(metadata, names: Sequence[str] | None) -> list[int]:
    """Resolve distinct canonical parameter names in the caller's order."""
    available = [p.name for p in metadata]
    chosen = available if names is None else list(names)
    if isinstance(names, str) or not chosen or len(set(chosen)) != len(chosen) or set(chosen) - set(available):
        raise ValueError("Select distinct canonical parameter names in the desired order.")
    return [available.index(name) for name in chosen]


def _label(parameter) -> str:
    """Combine canonical name and stored physical unit."""
    return f"{parameter.name} [{parameter.unit}]"


def plot_traces(posterior: PosteriorSelection, parameters: Sequence[str] | None = (), *,
                walkers: Sequence[int] | np.ndarray | None = None, axes=None, **style):
    """Plot selected walker traces against original committed steps.

    Parameters
    ----------
    posterior : PosteriorSelection
        Existing retained ensemble, with original walker identities.
    parameters : sequence of str or None, optional
        Canonical names in requested order. Empty selects log posterior.
        None selects every parameter.
    walkers : sequence of int or None, optional
        Original IDs within posterior.walkers, in display order. None uses
        every walker in the supplied selection.
    axes : sequence of Axes or None, optional
        Existing axes in plot order.
    **style
        Keyword arguments forwarded to Axes.plot.

    Returns
    -------
    figure, axes
        Matplotlib figure and flat axis array. No figure is shown or saved.
    """
    ids = _normalize_walkers(walkers)
    ids = posterior.walkers if ids is None else ids
    available = posterior.walkers.tolist()
    if set(ids) - set(available):
        raise ValueError("Select walker IDs from the supplied posterior selection.")
    columns = [available.index(i) for i in ids]
    if parameters is not None and not len(parameters):
        traces = [("Log posterior", posterior.log_posterior)]
    else:
        slots = _positions(posterior.parameters, parameters)
        traces = [(_label(posterior.parameters[i]), posterior.chain[..., i]) for i in slots]
    figure, axes = _panels(len(traces), 1, axes, sharex=True, figsize=(7, max(3, 2.2 * len(traces))))
    for axis, (label, series) in zip(axes, traces, strict=True):
        for walker, column in zip(ids, columns, strict=True):
            axis.plot(posterior.steps, series[:, column], **({"label": f"Walker {walker}"} | style))
        axis.set_ylabel(label)
    axes[-1].set_xlabel("Committed step (zero-based)")
    return figure, axes


def plot_corner(samples: PosteriorSelection | JointSamples, parameters: Sequence[str] | None = None,
                *, figure: Figure | None = None, **style):
    """Plot a corner diagram of all supplied rows and ordered canonical columns.

    Parameters
    ----------
    samples : PosteriorSelection or JointSamples
        Explicit posterior selection or complete joint draws.
    parameters : sequence of str or None, optional
        Ordered names, or all canonical parameters.
    figure : Figure or None, optional
        Optional existing corner figure with the appropriate number of axes.
    **style
        Additional corner.corner options.

    Returns
    -------
    figure, axes
        Figure and square axes array. For insufficient, constant or nonfinite
        data a warning and explanatory panel are returned instead. No samples
        are filtered or thinned.
    """
    import matplotlib.pyplot as plt

    slots = _positions(samples.parameters, parameters)
    data = samples.get_chain(flat=True) if isinstance(samples, PosteriorSelection) else samples.values
    values = data[:, slots]
    reason = None
    if len(values) < max(2, len(slots)):
        reason = "Insufficient samples for a corner diagram."
    elif not np.isfinite(values).all():
        reason = "Nonfinite samples prevent a corner diagram."
    elif np.any(np.ptp(values, axis=0) == 0):
        names = [samples.parameters[i].name for i, span in zip(slots, np.ptp(values, axis=0)) if span == 0]
        reason = f"Degenerate constant corner parameters: {', '.join(names)}."
    if reason is not None:
        warnings.warn(reason, UserWarning, stacklevel=2)
        figure = plt.figure() if figure is None else figure
        axis = figure.axes[0] if figure.axes else figure.add_subplot(111)
        axis.text(.5, .5, reason, ha="center", va="center", wrap=True, transform=axis.transAxes)
        return figure, np.asarray(figure.axes)

    import corner

    options = {"labels": [_label(samples.parameters[i]) for i in slots]} | style
    figure = corner.corner(values, fig=figure, **options)
    return figure, np.asarray(figure.axes).reshape(len(slots), len(slots))


def plot_marginals(samples: PosteriorSelection | JointSamples, parameters: Sequence[str] | None = None,
                   *, prior_draws: np.ndarray | None = None, axes=None, bins: int = 40):
    """Plot marginal densities with an optional resolved-prior draw overlay.

    Parameters
    ----------
    samples : PosteriorSelection or JointSamples
        Posterior rows, all of which contribute to the histograms.
    parameters : sequence of str or None, optional
        Ordered names, or every free parameter.
    prior_draws : ndarray or None, optional
        Complete resolved prior draws in the same canonical layout, generated
        outside plotting via ConfiguredPrior.sample with an explicit generator.
    axes : sequence of Axes or None, optional
        Existing panels.
    bins : int, optional
        Shared histogram bin count for the prior and posterior.

    Returns
    -------
    figure, axes
        Editable figure and flat panels in requested parameter order.
    """
    slots = _positions(samples.parameters, parameters)
    values = samples.get_chain(flat=True) if isinstance(samples, PosteriorSelection) else samples.values
    prior = None if prior_draws is None else np.asarray(prior_draws)
    if prior is not None and (prior.ndim != 2 or not len(prior) or prior.shape[1] != len(samples.parameters)):
        raise ValueError("Supply nonempty prior draws in the complete canonical parameter layout.")
    if type(bins) is not int or bins < 1:
        raise ValueError("bins must be a positive integer.")
    figure, panels = _panels(len(slots), 1, axes, figsize=(7, 2.7 * len(slots)))
    for axis, slot in zip(panels, slots, strict=True):
        posterior = values[:, slot]
        previous = None if prior is None else prior[:, slot]
        combined = posterior if previous is None else np.concatenate((posterior, previous))
        if not len(posterior) or not np.isfinite(combined).all():
            message = f"Unavailable marginal for {samples.parameters[slot].name}: empty or nonfinite samples."
            warnings.warn(message, UserWarning, stacklevel=2)
            axis.text(.5, .5, message, transform=axis.transAxes, ha="center", wrap=True)
        else:
            if len(posterior) < 2 or np.ptp(posterior) == 0:
                warnings.warn(f"Degenerate or insufficient posterior samples for {samples.parameters[slot].name}.",
                              UserWarning, stacklevel=2)
            edges = np.histogram_bin_edges(combined, bins=bins)
            if previous is not None:
                axis.hist(previous, bins=edges, density=True, histtype="step", label="Prior draws")
            axis.hist(posterior, bins=edges, density=True, histtype="step", label="Posterior draws")
            axis.legend()
        axis.set(xlabel=_label(samples.parameters[slot]), ylabel="Density")
    return figure, panels


def plot_convergence(history: ConvergenceHistory, parameters: Sequence[str] | None = None, *, axes=None):
    """Plot original-step autocorrelation, N/tau and marginal prefix evolution.

    Parameters
    ----------
    history : ConvergenceHistory
        Existing cumulative history, with status and actual last retained
        original step at each endpoint.
    parameters : sequence of str or None, optional
        Canonical names in requested order, or all free parameters.
    axes : array-like of Axes or None, optional
        Three panels per parameter in row-major order.

    Returns
    -------
    figure, axes
        Figure and (parameter, 3) axes. Hollow markers indicate provisional
        values; crosses at the bottom mark unavailable values with no
        fabricated numerical estimate. Intervals use the recorded regions.
    """
    metadata = [row.parameter for row in history.prefixes[0].report.parameters]
    from matplotlib.ticker import MaxNLocator

    slots = _positions(metadata, parameters)
    figure, panels = _panels(len(slots), 3, axes, figsize=(12, 3 * len(slots)))
    panels = panels.reshape(len(slots), 3)
    steps = np.asarray([prefix.last_step for prefix in history.prefixes])
    # A scatter using the x-axis transform does not autoscale x when every
    # numerical estimate is unavailable. Keep all original endpoints visible.
    padding = max(.5, .05 * (steps[-1] - steps[0]))
    domains = dict(history.circular)
    for (tau_ax, ratio_ax, marginal_ax), slot in zip(panels, slots, strict=True):
        rows = [prefix.report.parameters[slot] for prefix in history.prefixes]
        qualified = np.array([row.qualified for row in rows])
        for axis, field, ylabel in ((tau_ax, "tau_original", "Tau [original steps]"),
                                   (ratio_ax, "n_over_tau", "N/tau")):
            vals = np.array([getattr(row, field) for row in rows], dtype=float)
            available = np.isfinite(vals)
            axis.plot(steps, vals, color="C0", alpha=.55)
            axis.scatter(steps[available & qualified], vals[available & qualified], label="Length qualified")
            axis.scatter(steps[available & ~qualified], vals[available & ~qualified], facecolors="none",
                         edgecolors="C0", label="Provisional")
            axis.scatter(steps[~available], np.full(np.count_nonzero(~available), .04), color="0.5",
                         marker="x", transform=axis.get_xaxis_transform(), label="Unavailable")
            axis.set(ylabel=ylabel, xlabel="Last retained original step", title=metadata[slot].name)
        ratio_ax.axhline(history.tol, color="0.4", ls="--", label="Length threshold")
        tau_ax.legend(fontsize="small")
        ratio_ax.legend(fontsize="small")
        domain = domains.get(metadata[slot].name)
        medians = np.array([p.medians[slot] for p in history.prefixes], dtype=float)
        marginal_ax.plot(steps, medians, "o" if domain else "o-", label="Median")
        for mass_index, mass in enumerate(history.credible_levels):
            xs, lows, highs = [], [], []
            for step, prefix in zip(steps, history.prefixes, strict=True):
                intervals = prefix.credible_intervals[slot]
                if intervals is None:
                    continue
                for low, high in intervals[mass_index].regions:
                    regions = ((low, domain.origin + domain.period), (domain.origin, high)) if (
                        domain is not None and low > high) else ((low, high),)
                    for left, right in regions:
                        xs.append(step)
                        lows.append(left)
                        highs.append(right)
            if xs:
                marginal_ax.vlines(xs, lows, highs, color=f"C{(mass_index + 1) % 10}", alpha=.5,
                                   label=f"{mass:.1%} {history.interval_method.upper()}")
        marginal_ax.set(xlabel="Last retained original step", ylabel=_label(metadata[slot]), title="Marginal history")
        marginal_ax.legend(fontsize="small")
        for axis in (tau_ax, ratio_ax, marginal_ax):
            axis.set_xlim(steps[0] - padding, steps[-1] + padding)
            axis.xaxis.set_major_locator(MaxNLocator(integer=True))
    return figure, panels


def plot_observed(visit: ObservedVisit, *, frame: str = "observed", ax=None,
                  uncertainty: str = "quoted", data_style: dict | None = None, model_style: dict | None = None):
    """Plot one visit with its aligned complete mean in an explicit flux frame.

    Parameters
    ----------
    visit : ObservedVisit
        Existing observed-grid prediction.
    frame : {'observed', 'instrument_corrected', 'astrophysical', 'residual'}
        Normalized observed, diluted corrected, zero-centered undiluted, or
        observed residual frame.
    uncertainty : {'quoted', 'effective'}, optional
        Measurement error or measurement plus fitted jitter in quadrature.
    ax : Axes or None, optional
        Existing panel.
    data_style, model_style : dict or None
        Matplotlib styles for errorbars and mean.

    Returns
    -------
    figure, ax
        Editable figure and axis. Errors are conditional on fitted calibration.
    """
    if uncertainty not in ("quoted", "effective"):
        raise ValueError("Select uncertainty='quoted' or 'effective'.")
    error = visit.observed_error if uncertainty == "quoted" else visit.model.effective_error
    if frame == "observed":
        observation, fit = visit.observation, visit.model.mean
        label = "Normalized observed flux"
    elif frame == "instrument_corrected":
        observation, fit = visit.instrument_corrected_observation, visit.model.diluted_model
        label = "Diluted corrected flux"
    elif frame == "astrophysical":
        observation, fit = visit.astrophysical_observation, visit.model.astrophysical
        error = visit.astrophysical_observed_error if uncertainty == "quoted" else visit.astrophysical_effective_error
        label = "Undiluted flux minus one"
    elif frame == "residual":
        observation, fit = visit.model.residual, np.zeros_like(visit.time)
        label = "Normalized flux residual"
    else:
        raise ValueError("Select an observed, instrument_corrected, astrophysical or residual frame.")
    figure, (ax,) = _panels(1, 1, ax)
    order = np.argsort(visit.time, kind="stable")
    ax.errorbar(visit.time, observation, yerr=error, **({"fmt": ".", "alpha": .55} | (data_style or {})))
    ax.plot(visit.time[order], fit[order], **(model_style or {}))
    ax.set(xlabel="Time [days, dataset time system]", ylabel=label)
    return figure, ax


def _time_axis(time: np.ndarray, period: float | None, epoch: float | None) -> tuple[np.ndarray, str]:
    """Return original days or a display-only folded phase coordinate."""
    if period is None and epoch is None:
        return time, "Time [days, dataset time system]"
    if period is None or epoch is None or not np.isfinite(period) or period <= 0 or not np.isfinite(epoch):
        raise ValueError("Phase folding requires a positive finite period and finite epoch in dataset days.")
    return ((time - epoch) / period + .5) % 1 - .5, "Orbital phase"


def plot_astrophysical(prediction: AstrophysicalPrediction, components: Sequence[str | Component] = ("astrophysical",),
                      *, period: float | None = None, epoch: float | None = None, ax=None):
    """Plot selected zero-centered flux components of an arbitrary time prediction.

    Parameters
    ----------
    prediction : AstrophysicalPrediction
        Existing grid evaluation, in the dataset's time system.
    components : sequence of str or tuple of str, optional
        Ordered component identities, including named transit, standalone
        occultation and intrinsic/visible phase tuples. An empty transit
        model extension identifies the configured default transit.
    period, epoch : float or None, optional
        Both in dataset days. Supply both for a folded display coordinate
        (prefer a single orbit grid). Otherwise display time in days.
    ax : Axes or None, optional
        Existing panel. Visibility fractions have different units and can
        be plotted directly on a separate axis.

    Returns
    -------
    figure, ax
        Editable Matplotlib figure and panel.
    """
    # A configured transit can have the empty default model extension.
    # Preserve that actual identity when looking up its retained grid array.
    request = tuple((item,) if isinstance(item, str) else tuple(item) for item in components)
    if (not request or any(not key or not all(isinstance(part, str) for part in key) for key in request)
            or len(request) != len(set(request))):
        raise ValueError("Select distinct named prediction components.")
    if any(key[0] == "visibility" for key in request):
        raise ValueError("Plot visibility fractions separately from normalized flux.")
    values = grid_components(prediction, request)
    missing = set(request) - {key.component for key in values}
    if missing:
        raise ValueError(f"Requested components are unavailable: {sorted(missing)}.")
    x, xlabel = _time_axis(prediction.time, period, epoch)
    order = np.argsort(x, kind="stable")
    figure, (ax,) = _panels(1, 1, ax)
    for key, flux in values.items():
        ax.plot(x[order], flux[order], label=" / ".join(part or "(default)" for part in key.component))
    ax.set(xlabel=xlabel, ylabel="Normalized astrophysical flux minus one")
    ax.legend()
    return figure, ax


def plot_prediction_band(batch: PredictionBatch, component: str | Component = "astrophysical", *,
                         dataset: str | None = None, credible_levels: Sequence[float] = (.68, .95),
                         period: float | None = None, epoch: float | None = None, ax=None,
                         ylabel: str | None = None):
    """Plot pointwise equal-tailed deterministic model bands from retained draws.

    Parameters
    ----------
    batch : PredictionBatch
        Retained aligned joint deterministic predictions. The batch summary
        supplies the mean and bands, with no new scientific evaluations.
    component : str or tuple of str, optional
        Component identity retained in the batch.
    dataset : str or None, optional
        Dataset identity, required if the component occurs on multiple grids.
    credible_levels : sequence of float, optional
        Pointwise equal-tailed interval masses between zero and one.
    period, epoch : float or None, optional
        Both in dataset days for phase folding; otherwise display time.
    ax : Axes or None, optional
        Existing panel.
    ylabel : str or None, optional
        Flux frame and unit label appropriate to the selected component.

    Returns
    -------
    figure, ax
        Editable Matplotlib figure and panel.
    """
    key, = _components((component,))
    matches = [label for label in batch.values if label.component == key and
               (dataset is None or dataset == label.dataset)]
    if len(matches) != 1:
        raise ValueError("Select one retained prediction component and dataset.")
    dataset = matches[0].dataset
    summary = batch.summary(component, dataset=dataset, credible_levels=credible_levels)
    x, xlabel = _time_axis(batch.time[dataset], period, epoch)
    order = np.argsort(x, kind="stable")
    figure, (ax,) = _panels(1, 1, ax)
    for level, (lower, upper) in sorted(summary.credible_bands.items(), reverse=True):
        ax.fill_between(x[order], lower[order], upper[order], alpha=.22, label=f"{level:.1%} model band")
    ax.plot(x[order], summary.mean[order], label="Mean of joint predictions")
    ax.set(xlabel=xlabel, ylabel=ylabel or " / ".join(key))
    ax.legend()
    return figure, ax


def plot_spline(stage: SplinePrediction, visit: ObservedVisit, observations: Mapping[str, AuxiliarySpec], *, axes=None):
    """Inspect one member of a retained joint spline operation without refitting.

    Parameters
    ----------
    stage : SplinePrediction
        Existing full operation trace, including all shared members.
    visit : ObservedVisit
        One of the operation's member visits from the same joint prediction.
    observations : mapping of str to AuxiliarySpec
        Original resolved observations, for example run.observations. Native
        indicator columns must align with the member's time rows.
    axes : sequence of Axes or None, optional
        Six existing axes for a 2 by 3 arrangement.

    Returns
    -------
    figure, axes
        Editable figure and flat array of six panels (colorbars are separate).
        Fitted knot markers use the actual retained fit coordinates.
    """
    matches = stage.definition.matches
    selected = [i for i, match in enumerate(matches) if match.dataset == visit.model.dataset]
    if len(selected) != 1:
        raise ValueError("Select a visit belonging to this spline operation.")
    j, = selected
    records = [observations[key] for key in matches[j].indicators]
    native = []
    for record in records:
        columns = {column.name: column.values for column in record.columns}
        values = columns[record.value_column]
        if (record.companion_dataset != visit.model.dataset or not np.array_equal(columns[record.time_column], visit.time)
                or values.shape != visit.time.shape):
            raise ValueError("Spline indicator rows must align with the member visit.")
        native.append(values)
    correction = stage.corrections[j]
    start = sum(len(c) for c in stage.corrections[:j])
    before = stage.residuals[start:start + len(correction)]
    after = before - correction
    labels = [f"{record.name} [{record.value_unit}]" for record in records]
    figure, panels = _panels(2, 3, axes, figsize=(14, 7))
    observed_ax, entering_ax, training_ax, corr_ax, residual_ax, time_ax = panels
    knots = stage.fitted.knots

    if len(native) == 1:
        x, = native
        train, = stage.fitted.coordinates
        grid = np.linspace(train.min(), train.max(), 256)
        fit = stage.fitted.predict(grid)
        observed_ax.scatter(x, visit.observation, s=5)
        entering_ax.scatter(x, before * 1e6, s=5, label="Entering")
        entering_ax.scatter(x, after * 1e6, s=5, label="Leaving")
        entering_ax.legend()
        training_ax.scatter(train, stage.centered_residuals * 1e6, s=4)
        training_ax.plot(grid, fit * 1e6, color="black", label="Joint fit")
        for i, knot in enumerate(np.unique(knots[0])):
            training_ax.axvline(knot, color="0.5", ls=":", label="Knots" if i == 0 else None)
        training_ax.legend()
        corr_ax.scatter(x, correction * 1e6, s=5)
        for axis in panels[:4]:
            axis.set_xlabel(labels[0])
        observed_ax.set_ylabel("Normalized observed flux")
        entering_ax.set_ylabel("Residual [ppm]")
        training_ax.set_ylabel("Centered residual [ppm]")
        corr_ax.set_ylabel("Correction [ppm]")
    else:
        x, y = native
        train_x, train_y = stage.fitted.coordinates
        for axis, xs, ys, values, units in (
            (observed_ax, x, y, visit.observation, "Normalized flux"),
            (entering_ax, x, y, before * 1e6, "Entering residual [ppm]"),
            (training_ax, train_x, train_y, stage.centered_residuals * 1e6, "Centered residual [ppm]"),
            (corr_ax, x, y, correction * 1e6, "Correction [ppm]"),
        ):
            points = axis.scatter(xs, ys, c=values, s=6)
            figure.colorbar(points, ax=axis, label=units)
            axis.set(xlabel=labels[0], ylabel=labels[1])
        for i, knot in enumerate(np.unique(knots[0])):
            training_ax.axvline(knot, color="0.5", ls=":", label="X knots" if i == 0 else None)
        for i, knot in enumerate(np.unique(knots[1])):
            training_ax.axhline(knot, color="0.5", ls=":", label="Y knots" if i == 0 else None)
        training_ax.legend()
    observed_ax.set_title("Observed flux vs indicator")
    entering_ax.set_title("Member residuals")
    training_ax.set_title(f"Joint fit: {len(matches)} member(s)")
    corr_ax.set_title("Member correction")
    residual_ax.scatter(visit.time, before * 1e6, s=5, label="Entering")
    residual_ax.scatter(visit.time, after * 1e6, s=5, label="Leaving")
    residual_ax.set(xlabel="Native time [days]", ylabel="Residual [ppm]", title="Sequential residuals")
    residual_ax.legend()
    time_ax.scatter(visit.time, correction * 1e6, s=5, label=stage.definition.name)
    time_ax.scatter(visit.time, visit.model.cumulative_spline * 1e6, s=5, label="Cumulative (all operations)")
    time_ax.set(xlabel="Native time [days]", ylabel="Correction [ppm]", title="Corrections vs time")
    time_ax.legend()
    figure.suptitle(f"{stage.definition.name} — {visit.model.dataset} | degrees {stage.definition.degrees}; "
                    f"smoothing {stage.definition.smoothing}; fit status {stage.fitted.status or 'normal'}",
                    fontsize=10)
    return figure, panels
