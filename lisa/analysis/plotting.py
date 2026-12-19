"""Small Matplotlib helpers for named posterior traces and observed visits."""

from collections.abc import Sequence

from .predictions import ObservedVisit
from .samples import PosteriorSelection


def plot_traces(posterior: PosteriorSelection, parameters: Sequence[str] = (), *, axes=None, **style):
    """Plot stored log posterior or named parameter traces against original steps.

    Parameters
    ----------
    posterior : PosteriorSelection
        Selected step/walker grid. Trace columns follow the requested original
        walker ID order exposed by posterior.walkers.
    parameters : sequence of str, optional
        Canonical names. An empty sequence selects log posterior.
    axes : sequence of matplotlib Axes or None, optional
        Existing axes in plot order.
    **style
        Keyword arguments forwarded to Axes.plot.

    Returns
    -------
    figure, axes
        Matplotlib handles. No figure is shown or saved.
    """
    import matplotlib.pyplot as plt
    import numpy as np

    if parameters:
        by_name = {p.name: p for p in posterior.parameters}
        named = posterior.named()
        traces = [(f"{name} [{by_name[name].unit}]", named[name]) for name in parameters]
    else:
        traces = [("Log posterior", posterior.log_posterior)]
    if axes is None:
        figure, axes = plt.subplots(len(traces), 1, squeeze=False, sharex=True)
    else:
        axes = np.array(axes, dtype=object, ndmin=1).ravel()
        figure = axes[0].figure
    axes = np.asarray(axes).ravel()
    if len(axes) != len(traces):
        raise ValueError("Provide one axis per trace.")
    for axis, (label, series) in zip(axes, traces, strict=True):
        axis.plot(posterior.steps, series, **style)
        axis.set_ylabel(label)
    axes[-1].set_xlabel("Committed step (zero-based)")
    return figure, axes


def plot_observed(visit: ObservedVisit, *, frame: str = "observed", ax=None,
                  data_style: dict | None = None, model_style: dict | None = None):
    """Plot one visit in the observed, undiluted astrophysical or residual frame.

    Returns an editable figure and axis. Quoted uncertainties are conditional
    on the calibration in the astrophysical frame.
    """
    import matplotlib.pyplot as plt
    import numpy as np

    if ax is None:
        _, ax = plt.subplots()
    if frame == "observed":
        observation, error, fit = visit.observation, visit.observed_error, visit.model.mean
        label = "Normalized observed flux"
    elif frame == "astrophysical":
        observation, error, fit = (visit.astrophysical_observation, visit.astrophysical_observed_error,
                                   visit.model.astrophysical)
        label = "Undiluted flux minus one"
    elif frame == "residual":
        observation, error, fit = visit.model.residual, visit.observed_error, np.zeros_like(visit.time)
        label = "Normalized flux residual"
    else:
        raise ValueError("Select frame='observed', 'astrophysical' or 'residual'.")
    order = np.argsort(visit.time, kind="stable")
    ax.errorbar(visit.time, observation, yerr=error, **({"fmt": ".", "alpha": .55} | (data_style or {})))
    ax.plot(visit.time[order], fit[order], **(model_style or {}))
    ax.set(xlabel="Time [days, dataset time system]", ylabel=label)
    return ax.figure, ax
