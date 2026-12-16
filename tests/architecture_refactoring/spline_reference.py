"""Independent spline replay on explicitly identified observed rows."""

from collections.abc import Sequence

import numpy as np
from scipy.interpolate import SmoothBivariateSpline, UnivariateSpline


def replay(
    baseline: dict[str, np.ndarray], flux: dict[str, np.ndarray], indicators: dict[str, np.ndarray],
    decorrelation: dict, order: Sequence[str] | None = None, *, trace: bool = True,
) -> tuple[dict[str, np.ndarray], dict]:
    """Evaluate the author's spline declarations using direct legacy SciPy calls.

    Parameters
    ----------
    baseline, flux, indicators : dict
        Visit means, observed flux and indicator arrays in original row order.
    decorrelation : dict
        Original configuration settings, with individual match mappings.
    order : sequence of str or None
        Optional explicit comparison order. None follows the global declaration.
    trace : bool, optional
        Retain fit objects and input and output arrays for each stage.

    Returns
    -------
    means, stages : dict
        Final means keyed by visit and complete raw oracle stages keyed by
        operation. Flux and corrections are normalized observed flux.
    """
    means = {name: arr.copy() for name, arr in baseline.items()}
    stages = {}
    operation_names = decorrelation["order_models"] if order is None else order
    for name in operation_names:
        config = decorrelation["model_definitions"][name]
        matches = config["match datasets"]
        residual = np.concatenate([flux[visit] - means[visit] for visit in matches])
        kwargs = config["spline_kwargs"]
        if config["category"] == "spline":
            x = np.concatenate([indicators[axis] for axis in matches.values()])
            indices = np.argsort(x)
            sorted_residuals = residual[indices]
            centered = sorted_residuals - sorted_residuals.mean()
            fit = UnivariateSpline(x[indices], centered, **kwargs)
            updates = {visit: fit(indicators[axis]) for visit, axis in matches.items()}
        else:
            x, y = [np.concatenate([indicators[axes[axis]] for axes in matches.values()]) for axis in ("X", "Y")]
            centered = residual - residual.mean()
            fit = SmoothBivariateSpline(x, y, centered, **kwargs)
            updates = {visit: fit(indicators[axes["X"]], indicators[axes["Y"]], grid=False)
                       for visit, axes in matches.items()}
        if trace:
            stages[name] = (residual, centered, fit, updates)
        for visit, correction in updates.items():
            means[visit] += correction
    return means, stages
