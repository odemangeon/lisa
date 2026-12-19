"""Fit ordered, unweighted FITPACK corrections in the observed flux frame."""

from collections.abc import Callable, Mapping
from dataclasses import dataclass
from math import isfinite, prod
import re
import warnings

import numpy as np
from scipy.interpolate import SmoothBivariateSpline, UnivariateSpline
from scipy.spatial import ConvexHull, QhullError

from ...parameter_layout import FloatVector
from ...run_spec import AuxiliarySpec, DatasetSpec, ObservationColumn, SplineMatch, SplineSpec


class SplineDomainError(ValueError):
    """Report a recognized proposal-dependent numerical spline rejection."""


def _column(columns: tuple[ObservationColumn, ...], name: str) -> FloatVector:
    """Return one finite numeric column as float64 in its original row order."""
    matches = [column.values for column in columns if column.name == name]
    if len(matches) != 1 or matches[0].dtype.kind not in "iuf":
        raise ValueError(f"Expected one numeric column named {name!r}.")
    row = np.asarray(matches[0], dtype=np.float64)
    if not row.size or not np.isfinite(row).all():
        raise ValueError(f"Expected finite observations in column {name!r}.")
    return row


def spline_axes(
    name: str, match: SplineMatch, datasets: Mapping[str, DatasetSpec], auxiliary: Mapping[str, AuxiliarySpec],
) -> tuple[FloatVector, ...]:
    """Get native indicator coordinates after checking explicit positional alignment.

    Parameters
    ----------
    name : str
        Operation identity for diagnostics.
    match : SplineMatch
        Light curve and ordered indicator axes. Row i of each axis is matched
        to row i of the light curve.
    datasets, auxiliary : mapping
        Resolved records keyed by scientific identity.

    Returns
    -------
    tuple of ndarray
        Float64 coordinates in native indicator units and observed row order.

    Raises
    ------
    ValueError
        If an identity is unknown, the indicator belongs to another visit,
        or its timestamps fail the exact, unambiguous row match.
    """
    dataset = datasets.get(match.dataset)
    if dataset is None:
        raise ValueError(f"{name}: unknown spline light curve {match.dataset!r}.")
    times = _column(dataset.columns, dataset.time_column)
    if len(np.unique(times)) != len(times):
        raise ValueError(f"{name}, {dataset.name}: duplicate timestamps make indicator rows ambiguous.")
    axes = []
    for identity in match.indicators:
        indicator = auxiliary.get(identity)
        if indicator is None or indicator.companion_dataset != dataset.name:
            raise ValueError(f"{name}, {dataset.name}: {identity!r} is not an auxiliary series for this visit.")
        ind_times = _column(indicator.columns, indicator.time_column)
        values = _column(indicator.columns, indicator.value_column)
        if values.shape != times.shape or not np.array_equal(ind_times, times):
            raise ValueError(f"{name}, {dataset.name}: {identity!r} must match every timestamp in row order.")
        axes.append(values)
    return tuple(axes)


@dataclass(frozen=True)
class FittedSpline:
    """Diagnostic access to a fit and the domain of its input axes.

    The retained SciPy object belongs to a single diagnostic evaluation.
    Pair the training axes with SplinePrediction.centered_residuals.
    Use predict on native axes to recover a member's stored corrections.

    Attributes
    ----------
    coordinates : tuple of ndarray
        One sorted axis or two paired axes in concatenated member order.
        Each has shape (n_training_rows,) in the auxiliary record's units.
    status : str or None
        Retained fit diagnostic, if any.
    """

    _spline: UnivariateSpline | SmoothBivariateSpline
    coordinates: tuple[FloatVector, ...]
    status: str | None = None

    @property
    def knots(self) -> tuple[FloatVector, ...]:
        """Return independent read-only FITPACK knot coordinates in native units.

        For a univariate fit, SciPy returns boundary and interior knot
        locations. For a bivariate fit, the two full knot vectors include
        repeated boundary knots. Their degree and smoothing settings are
        recorded on the enclosing SplineSpec.
        """
        stored = self._spline.get_knots()
        axes = (stored,) if len(self.coordinates) == 1 else stored
        result = tuple(np.array(axis, copy=True) for axis in axes)
        for axis in result:
            axis.setflags(write=False)
        return result

    def predict(self, *coordinates: FloatVector) -> FloatVector:
        """Evaluate this fit on matched new indicator coordinates without refitting.

        Parameters
        ----------
        *coordinates : ndarray, shape (n_rows,)
            One axis, or paired X and Y in native indicator units. Bivariate
            requests must lie in the convex hull of the training coordinates.

        Returns
        -------
        ndarray, shape (n_rows,)
            Additive correction in normalized observed flux.

        Raises
        ------
        ValueError
            For invalid axes, out-of-domain coordinates or a degenerate
            two-dimensional interpolation domain.
        SplineDomainError
            If prediction produces a nonfinite result.
        """
        axes = tuple(np.asarray(axis, dtype=np.float64) for axis in coordinates)
        if (len(axes) != len(self.coordinates)
                or any(axis.ndim != 1 or axis.shape != axes[0].shape or not np.isfinite(axis).all() for axis in axes)):
            raise ValueError("Supply finite aligned one-dimensional indicator axes for this fitted spline.")
        if len(axes) == 1:
            train, = self.coordinates
            if np.any(axes[0] < train[0]) or np.any(axes[0] > train[-1]):
                raise ValueError("New indicator values fall outside the fitted spline domain.")
            prediction = self._spline(axes[0])
        else:
            training = np.column_stack(self.coordinates)
            lower = training.min(axis=0)
            scale = np.ptp(training, axis=0)
            if np.any(scale == 0):
                raise ValueError("The training coordinates have no two-dimensional interpolation domain.")
            try:
                hull = ConvexHull((training - lower) / scale)
            except QhullError as exc:
                raise ValueError("The training coordinates have no two-dimensional interpolation domain.") from exc
            points = (np.column_stack(axes) - lower) / scale
            if np.any(points @ hull.equations[:, :2].T + hull.equations[:, 2] > 1e-12):
                raise ValueError("New indicator values fall outside the fitted spline domain.")
            prediction = self._spline(*axes, grid=False)
        if not np.isfinite(prediction).all():
            raise SplineDomainError("The fitted spline returned a nonfinite prediction.")
        return prediction


@dataclass(frozen=True)
class SplinePrediction:
    """One diagnostic stage from a joint ordered evaluation.

    Attributes
    ----------
    definition : SplineSpec
        The ordered matches identify each light curve and its indicator
        axes. Member lengths can differ, even in a shared fit.
    residuals : ndarray, shape (n_training_rows,)
        Observed flux minus the entering mean, including earlier stages,
        concatenated in match order with native rows within each visit.
    centered_residuals : ndarray, shape (n_training_rows,)
        Residuals in numerical fit order minus one global mean. Univariate
        fits sort all rows together by indicator, retaining ties. Bivariate
        fits keep paired coordinates in concatenated native order.
    fitted : FittedSpline
        Fit and training coordinates aligned with centered_residuals.
    corrections : tuple of ndarray
        Additive normalized flux per match in native observation order.
        Subtract each array from its corresponding segment of residuals
        to obtain the residual leaving this operation. Plot against the
        original indicator columns, even for a single univariate visit.
    """

    definition: SplineSpec
    residuals: FloatVector
    centered_residuals: FloatVector
    fitted: FittedSpline
    corrections: tuple[FloatVector, ...]


_RANK_STATUS = re.compile(r"ier=-[0-9]+\Z")
_REJECTION_MESSAGES = (
    "The required storage space exceeds", "A theoretically impossible result",
    # FITPACK's curfit and surfit messages capitalize the iteration limit differently.
    "The maximal number of iterations",
    "the maximal number of iterations", "No more knots can be added",
)


def _fit_status(name: str, captured: list[warnings.WarningMessage], *, bivariate: bool) -> str | None:
    """Recognize bounded FITPACK statuses and propagate unfamiliar warnings."""
    status = None
    for warning in captured:
        message = str(warning.message).strip()
        match = _RANK_STATUS.fullmatch(message)
        if warning.category is UserWarning:
            if bivariate and (message.startswith("The coefficients of the spline returned have been computed as the")
                              or (match and int(message[4:]) < -2)):
                status = message
                continue
            if message.startswith(_REJECTION_MESSAGES):
                raise SplineDomainError(f"{name}: FITPACK could not satisfy the requested smoothing.")
        raise RuntimeError(f"{name}: unexpected spline warning ({warning.category.__name__}): {message}")
    return status


class OrderedSpline:
    """One compiled operation with a static group, coordinates and row mappings.

    Members are positional indexes into the evaluator's light curves,
    in the order declared in the operation's match mapping. The segments
    map concatenated rows back to these visits. Univariate fitting copies
    the legacy default argsort, including its tie convention. Bivariate
    fitting uses concatenated rows directly. Fitted state belongs to each
    individual evaluation.
    """

    def __init__(
        self, definition: SplineSpec, datasets: Mapping[str, DatasetSpec], auxiliary: Mapping[str, AuxiliarySpec],
        indices: Mapping[str, int],
    ) -> None:
        """Bind compatible finite axes and prepare all invariant permutations.

        Parameters
        ----------
        definition : SplineSpec
            Degrees, smoothing and ordered group membership.
        datasets, auxiliary : mapping
            Resolved observations and aligned indicator axes, by identity.
        indices : mapping of str to int
            Dataset identities to evaluation order positions.

        Raises
        ------
        ValueError
            If the settings, domain or row associations are invalid.
        """
        self.definition = definition
        degrees = definition.degrees
        names = tuple(match.dataset for match in definition.matches)
        if (len(degrees) not in (1, 2) or not names or len(set(names)) != len(names)
                or any(type(degree) is not int or not 1 <= degree <= 5 for degree in degrees)
                or any(len(match.indicators) != len(degrees) for match in definition.matches)):
            raise ValueError(f"{definition.name}: invalid spline degrees or duplicate/missing members.")
        smoothing = definition.smoothing
        if smoothing is not None and (not isfinite(smoothing) or smoothing < 0):
            raise ValueError(f"{definition.name}: invalid spline smoothing target.")
        rows = [spline_axes(definition.name, match, datasets, auxiliary) for match in definition.matches]
        self.members = tuple(indices[name] for name in names)
        edges = np.cumsum([0, *(len(row[0]) for row in rows)])
        self._segments = tuple(slice(start, stop) for start, stop in zip(edges[:-1], edges[1:], strict=True))
        self._coordinates = tuple(np.concatenate(parts) for parts in zip(*rows, strict=True))
        samples = int(edges[-1])
        self._sort = None
        self._unsort = None
        self._fit_coordinates = self._coordinates
        if len(degrees) == 1:
            x, = self._coordinates
            self._sort = np.argsort(x)
            sorted_x = x[self._sort]
            self._unsort = np.argsort(self._sort)
            self._fit_coordinates = (sorted_x,)
            distinct = np.count_nonzero(np.diff(sorted_x)) + 1
            if distinct <= degrees[0] or (smoothing == 0 and distinct != samples):
                raise ValueError(f"{definition.name}: insufficient distinct indicators or tied interpolation abscissae.")
        elif (samples < prod(degree + 1 for degree in degrees)
              or any(np.ptp(axis) == 0 for axis in self._coordinates)):
            raise ValueError(f"{definition.name}: insufficient bivariate samples or a constant indicator axis.")
        for axis in (*self._coordinates, *self._fit_coordinates):
            axis.setflags(write=False)
        self._target = float(samples) if smoothing is None else smoothing

    def residuals(self, fluxes: tuple[FloatVector, ...], means: tuple[FloatVector, ...]) -> FloatVector:
        """Gather observed-minus-model flux in match order before centering."""
        return np.concatenate([fluxes[index] - means[index] for index in self.members])

    def fit(self, residuals: FloatVector, *, retain_residuals: bool) -> tuple[
        UnivariateSpline | SmoothBivariateSpline, FloatVector, str | None
    ]:
        """Center unweighted residuals in fit order and fit once with FITPACK.

        The non-diagnostic path may consume its owned residual buffer during
        centering. The returned array stores the centered, fit-order inputs.
        Unexpected SciPy exceptions propagate to the caller.
        """
        if not np.isfinite(residuals).all():
            raise SplineDomainError(f"{self.definition.name}: nonfinite residuals entering spline fit.")
        if self._sort is not None:
            centered = residuals[self._sort]
        else:
            centered = residuals.copy() if retain_residuals else residuals
        centered -= centered.mean()
        if not np.isfinite(centered).all():
            raise SplineDomainError(f"{self.definition.name}: nonfinite centered residuals.")
        degrees = self.definition.degrees
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always")
            if len(degrees) == 1:
                spline = UnivariateSpline(*self._fit_coordinates, centered, k=degrees[0],
                                          s=self.definition.smoothing)
            else:
                spline = SmoothBivariateSpline(*self._fit_coordinates, centered, kx=degrees[0], ky=degrees[1],
                                               s=self.definition.smoothing)
        status = _fit_status(self.definition.name, captured, bivariate=len(degrees) == 2)
        return spline, centered, status

    def corrections(
        self, spline: UnivariateSpline | SmoothBivariateSpline, centered: FloatVector, status: str | None,
    ) -> tuple[FloatVector, ...]:
        """Evaluate paired predictions once, validate all rows, and split by visit."""
        if self._unsort is not None:
            values = spline(*self._fit_coordinates)[self._unsort]
        else:
            values = spline(*self._coordinates, grid=False)
        if not np.isfinite(values).all():
            raise SplineDomainError(f"{self.definition.name}: nonfinite spline correction.")
        if status is not None:
            # A rank-deficient least-squares approximation must retain its
            # objective and yield finite coefficients and observed predictions.
            actual = float(np.sum((centered - values)**2))
            reported = float(spline.get_residual())
            if (not all(np.isfinite(part).all() for part in spline.tck)
                    or not isfinite(actual) or not isfinite(reported)
                    or actual > self._target * 1.001
                    or not np.isclose(actual, reported, rtol=1e-6, atol=1e-20)):
                raise SplineDomainError(f"{self.definition.name}: unusable rank-deficient spline approximation.")
        return tuple(values[segment] for segment in self._segments)

    def apply(
        self, fluxes: tuple[FloatVector, ...], means: tuple[FloatVector, ...], *,
        record: Callable[[SplinePrediction], None] | None = None,
        record_corrections: Callable[[SplineSpec, tuple[FloatVector, ...]], None] | None = None,
    ) -> None:
        """Fit one stage and add all its validated corrections to owned means."""
        residuals = self.residuals(fluxes, means)
        fit, centered, status = self.fit(residuals, retain_residuals=record is not None)
        corrections = self.corrections(fit, centered, status)
        for index, correction in zip(self.members, corrections, strict=True):
            means[index][:] += correction
        if record_corrections is not None:
            record_corrections(self.definition, corrections)
        if record is not None:
            axes = tuple(axis.copy() for axis in self._fit_coordinates)
            record(SplinePrediction(self.definition, residuals, centered, FittedSpline(fit, axes, status), corrections))
