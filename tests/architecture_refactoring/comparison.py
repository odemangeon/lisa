"""Backend-independent fixed-vector comparisons for configured scientific callables.

Adapters supply ordered input metadata and stable output identities. The harness
projects canonical named values into each callable's local float64 vector and
copies outputs so later evaluations cannot change an earlier observation.
"""

from collections.abc import Callable, Mapping
from copy import deepcopy
from dataclasses import dataclass
from enum import Enum

import numpy as np
from numpy.typing import NDArray


class Tolerance(Enum):
    """Approved comparison policies as (relative, absolute) float64 thresholds.

    Tolerances apply in the reported units. Compare finite values against
    `absolute + relative * abs(reference)` and compare nonfinite states exactly.
    Use EXACT for copied numeric quantities and structural outputs.
    """

    EXACT = (0.0, 0.0)
    MODEL = (1e-11, 1e-12)
    PRIOR_OR_GAUSSIAN = (1e-12, 1e-10)
    GP_OR_SPLINE = (1e-11, 1e-8)


@dataclass(frozen=True)
class Probe:
    """One callable with its ordered local free-parameter metadata.

    Parameters
    ----------
    parameters : tuple of (str, str or None)
        Canonical scientific identity and unit for each zero-based input slot.
        Use None for an unspecified unit. The test point must use those units.
    evaluate : callable
        Accepts a one-dimensional float64 array of shape (len(parameters),).
        Returns scalars, arrays, None or nested tuples and keyed mappings of
        those values. Use dataset/component identities for unordered outputs.
        The callable may own mutable state and need only support serial calls.
    tolerance : Tolerance
        Numerical threshold for outputs of this probe.
    """

    parameters: tuple[tuple[str, str | None], ...]
    evaluate: Callable[[NDArray[np.float64]], object]
    tolerance: Tolerance


@dataclass(frozen=True)
class Observation:
    """A captured result, owned by the snapshot rather than the evaluator.

    The ordered input metadata and policy describe how the result was obtained.
    Array values are copies of any buffers returned by the callable.
    """

    parameters: tuple[tuple[str, str | None], ...]
    tolerance: Tolerance
    value: object


def capture(probes: Mapping[str, Probe], point: Mapping[str, float]) -> dict[str, Observation]:
    """Evaluate named probes at a canonical parameter point.

    Parameters
    ----------
    probes : mapping
        Stable output label to configured callable and local input metadata.
    point : mapping
        Canonical name to free value in the declared unit. Extra coordinates
        are allowed because some probes use only a subset.

    Returns
    -------
    dict
        Independent observations keyed by probe label.

    Raises
    ------
    ValueError
        If names repeat in a probe, coordinates are missing, or a coordinate
        is nonscalar.
    AssertionError
        If a probe changes its input vector.
    Exception
        Exceptions raised by an evaluator propagate to the caller.
    """
    snapshot = {}
    for label, probe in probes.items():
        names = [name for name, _ in probe.parameters]
        missing = set(names) - point.keys()
        if len(set(names)) != len(names) or missing:
            raise ValueError(f"{label}: duplicate input names or missing coordinates {sorted(missing)}")
        theta = np.array([point[name] for name in names], dtype=np.float64)
        if theta.shape != (len(names),):
            raise ValueError(f"{label}: each free coordinate must be scalar")
        original = theta.copy()
        value = probe.evaluate(theta)
        np.testing.assert_array_equal(theta, original, err_msg=f"{label}: evaluator mutated theta")
        snapshot[label] = Observation(probe.parameters, probe.tolerance, deepcopy(value))
    return snapshot


def assert_matches(reference: Mapping[str, Observation], actual: Mapping[str, Observation]) -> None:
    """Compare two snapshots at equivalent physical coordinates.

    Parameters
    ----------
    reference, actual : mapping
        Snapshots from `capture`. Probe labels and parameter identities/units
        must agree. Each snapshot may use a different local input order.

    Raises
    ------
    AssertionError
        If a policy, label, unit, structure, shape, nonfinite state or value
        differs beyond the reference tolerance. The message names the output.
    """
    np.testing.assert_equal(set(actual), set(reference), err_msg="probe labels")
    for label, expected in reference.items():
        candidate = actual[label]
        np.testing.assert_equal(dict(candidate.parameters), dict(expected.parameters), err_msg=f"{label}: parameter metadata")
        np.testing.assert_equal(candidate.tolerance, expected.tolerance, err_msg=f"{label}: tolerance policy")
        _assert_value(expected.value, candidate.value, expected.tolerance, label)


def _assert_value(reference: object, actual: object, tolerance: Tolerance, path: str) -> None:
    """Compare a result tree, preserving leaves' shapes and nonfinite masks.

    The path identifies the leaf in an AssertionError. Strings, bools and
    absent values are exact. Arrays are numeric and retain their native units.
    """
    if isinstance(reference, Mapping):
        assert isinstance(actual, Mapping), f"{path}: expected a mapping"
        np.testing.assert_equal(set(actual), set(reference), err_msg=f"{path}: output identities")
        for key, value in reference.items():
            _assert_value(value, actual[key], tolerance, f"{path}.{key}")
    elif isinstance(reference, (tuple, list)):
        assert type(actual) is type(reference) and len(actual) == len(reference), f"{path}: output sequence"
        for index, value in enumerate(reference):
            _assert_value(value, actual[index], tolerance, f"{path}[{index}]")
    elif reference is None or isinstance(reference, (str, bool)):
        assert type(actual) is type(reference) and actual == reference, f"{path}: expected {reference!r}"
    else:
        expected = np.asarray(reference)
        candidate = np.asarray(actual)
        assert candidate.shape == expected.shape, f"{path}: expected shape {expected.shape}, got {candidate.shape}"
        assert expected.dtype.kind in "biuf" and candidate.dtype.kind in "biuf", f"{path}: expected real numeric output"
        for mask in (np.isnan, np.isposinf, np.isneginf):
            np.testing.assert_array_equal(mask(candidate), mask(expected), err_msg=f"{path}: {mask.__name__} mask")
        finite = np.isfinite(expected)
        rtol, atol = tolerance.value
        np.testing.assert_allclose(candidate[finite], expected[finite], rtol=rtol, atol=atol, err_msg=path)
