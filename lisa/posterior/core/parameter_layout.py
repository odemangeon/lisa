"""Bind resolved scientific identities to global and local float64 coordinates.

Construction checks canonical definitions and compiles numeric gathers and
constant assignments. Evaluator-side methods use integer indices and never
traverse a RunSpec, configuration file or legacy parameter database.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field
from math import isfinite
from numbers import Real
from types import MappingProxyType

import numpy as np
from numpy.typing import NDArray

from .run_spec import ParameterSpec, RunSpec


FloatVector = NDArray[np.float64]
_FLOAT64 = np.dtype(np.float64)


def _require_vector(vector: FloatVector, size: int, label: str) -> None:
    """Check a numerical input without converting it or changing its ordering.

    Parameters
    ----------
    vector : ndarray
        Proposed input in the caller's coordinate order.
    size : int
        Required number of coordinates.
    label : str
        Global or local input name used in diagnostics.

    Raises
    ------
    ValueError
        If the input is not a float64 ndarray of shape (size,).
    """
    if not isinstance(vector, np.ndarray) or vector.shape != (size,) or vector.dtype != _FLOAT64:
        raise ValueError(f"{label} must be a float64 ndarray of shape ({size},).")


def _readonly(array: NDArray) -> NDArray:
    """Own a read-only vector of indices or constants in an immutable buffer.

    Parameters
    ----------
    array : ndarray
        One-dimensional source index or value array.

    Returns
    -------
    ndarray
        Read-only, independently owned vector in the source dtype.
    """
    return np.frombuffer(array.tobytes(), dtype=array.dtype)


@dataclass(frozen=True, eq=False)
class ParameterProjection:
    """Precomputed parameter mapping for one set of scientific inputs.

    Attributes
    ----------
    requirements : tuple of ParameterSpec
        Physical input metadata in the order requested by the caller,
        including aliases and fixed inputs.
    free_parameters : tuple of ParameterSpec
        Ordered canonical metadata for the local float64 input. The first
        occurrence of each free canonical identity sets its local slot.
    global_size : int
        Length of the source global free vector.
    """

    requirements: tuple[ParameterSpec, ...]
    free_parameters: tuple[ParameterSpec, ...]
    global_size: int
    _global_slots: NDArray[np.intp] = field(repr=False)
    _physical_slots: NDArray[np.intp] = field(repr=False)
    _local_slots: NDArray[np.intp] = field(repr=False)
    _constants: FloatVector = field(repr=False)

    def project(self, theta: FloatVector) -> FloatVector:
        """Gather independent free coordinates for the local callable.

        Parameters
        ----------
        theta : ndarray, shape (global_size,), dtype float64
            Global free vector in its layout order.

        Returns
        -------
        ndarray, shape (len(free_parameters),), dtype float64
            Independent result whose order and units match free_parameters.

        Raises
        ------
        ValueError
            If the global vector has the wrong type, shape or dtype.
        """
        _require_vector(theta, self.global_size, "Global theta")
        return theta[self._global_slots]

    def physical_values(self, local_theta: FloatVector) -> FloatVector:
        """Expand local free inputs to all required physical coordinates.

        Parameters
        ----------
        local_theta : ndarray, shape (len(free_parameters),), dtype float64
            Ordered local free vector, for example from project.

        Returns
        -------
        ndarray, shape (len(requirements),), dtype float64
            Fresh values in requirements order and units. Fixed inputs read
            the constant template and tied inputs read the same free slot.

        Raises
        ------
        ValueError
            If the local vector has the wrong type, shape or dtype.
        """
        _require_vector(local_theta, len(self.free_parameters), "Local theta")
        result = self._constants.copy()
        if self.free_parameters:
            result[self._physical_slots] = local_theta[self._local_slots]
        return result

    def bind_transform(self, transform: Callable[[FloatVector], float]) -> BoundTransform:
        """Bind a scalar transform to the projection's explicit dependencies.

        Parameters
        ----------
        transform : callable
            Function accepting physical_values in requirements order.
            The scientific caller owns the transformation and output unit.

        Returns
        -------
        BoundTransform
            Local callable with ordered dependency metadata. When all
            dependencies are fixed, the transform runs once at construction.
        """
        return BoundTransform(self, transform)


@dataclass(frozen=True, init=False)
class BoundTransform:
    """A scalar derived input with explicit ordered parameter dependencies.

    Attributes
    ----------
    projection : ParameterProjection
        Dependency mapping. Its free_parameters define the callable input;
        its requirements define the transform's physical inputs and units.

    Notes
    -----
    A fixed transform is evaluated at construction and only its scalar value
    is retained. A varying transform runs on each call with a fresh vector.
    This binding supplies no scientific formula or mutable evaluation cache.
    """

    projection: ParameterProjection
    _transform: Callable[[FloatVector], float] | None = field(repr=False)
    _constant: float | None = field(repr=False)

    def __init__(self, projection: ParameterProjection, transform: Callable[[FloatVector], float]) -> None:
        """Prepare the transform and evaluate it once if its inputs are fixed.

        Parameters
        ----------
        projection : ParameterProjection
            Ordered physical dependencies and their precomputed bindings.
        transform : callable
            Scalar scientific transformation of those physical inputs.
        """
        constant = None
        evaluate: Callable[[FloatVector], float] | None = transform
        if not projection.free_parameters:
            constant = float(transform(projection.physical_values(np.empty(0, dtype=np.float64))))
            evaluate = None
        object.__setattr__(self, "projection", projection)
        object.__setattr__(self, "_transform", evaluate)
        object.__setattr__(self, "_constant", constant)

    def __call__(self, local_theta: FloatVector) -> float:
        """Evaluate the bound derived input at local free coordinates.

        Parameters
        ----------
        local_theta : ndarray, shape (len(projection.free_parameters),)
            Local float64 coordinates in projection metadata order.

        Returns
        -------
        float
            Derived scalar in the units defined by the transform.

        Raises
        ------
        ValueError
            If the input has an incompatible shape or dtype. Any scientific
            exception raised by the transform also propagates.
        """
        if self._constant is not None:
            _require_vector(local_theta, 0, "Local theta")
            return self._constant
        assert self._transform is not None
        return float(self._transform(self.projection.physical_values(local_theta)))


@dataclass(frozen=True, init=False)
class ParameterLayout:
    """Authoritative ordered free metadata and build-time identity lookup.

    Attributes
    ----------
    free_parameters : tuple of ParameterSpec
        Canonical independent free definitions, sorted by identity. The
        tuple provides meaning and units for layout compatibility checks.
    names : tuple of str
        Identities in global slot order, for example for future chain metadata.

    Notes
    -----
    Definitions are immutable RunSpec records. Internal maps are private and
    read-only. Independent layouts share no mutable indexing or evaluation
    state. Aliases always refer directly to a canonical parameter.
    """

    free_parameters: tuple[ParameterSpec, ...]
    names: tuple[str, ...]
    _definitions: Mapping[str, ParameterSpec] = field(repr=False)
    _slots: Mapping[str, int] = field(repr=False)

    def __init__(self, definitions: Iterable[ParameterSpec]) -> None:
        """Validate resolved definitions and order the independent coordinates.

        Parameters
        ----------
        definitions : iterable of ParameterSpec
            Local identities, canonical targets, scientific metadata and
            exactly one prior or fixed value for each canonical definition.

        Raises
        ------
        ValueError
            If definitions repeat an identity, omit a canonical target,
            contain alias chains, or declare conflicting units or values.
        """
        by_name = {}
        for definition in definitions:
            if not definition.name or definition.name in by_name:
                raise ValueError(f"Missing or duplicate parameter identity {definition.name!r}.")
            by_name[definition.name] = definition

        free = []
        for name, definition in sorted(by_name.items()):
            target = by_name.get(definition.canonical_name)
            if target is None:
                raise ValueError(f"{name!r} refers to unknown canonical parameter {definition.canonical_name!r}.")
            if target.canonical_name != target.name:
                raise ValueError(f"{name!r} refers to alias {target.name!r} instead of a canonical parameter.")
            fixed = definition.fixed_value
            prior = definition.prior
            if name != target.name:
                if definition.unit != target.unit or fixed is not None or prior is not None:
                    raise ValueError(f"Alias {name!r} conflicts with its canonical parameter {target.name!r}.")
            elif fixed is None and prior is not None:
                free.append(definition)
            elif prior is not None or isinstance(fixed, bool) or not isinstance(fixed, Real) or not isfinite(fixed):
                raise ValueError(f"{name!r} requires a prior or a finite fixed value, exclusively.")

        names = tuple(parameter.name for parameter in free)
        object.__setattr__(self, "free_parameters", tuple(free))
        object.__setattr__(self, "names", names)
        object.__setattr__(self, "_definitions", MappingProxyType(by_name))
        object.__setattr__(self, "_slots", MappingProxyType({name: index for index, name in enumerate(names)}))

    def bind(self, requirements: Iterable[str]) -> ParameterProjection:
        """Compile a mapping for physical inputs in the caller's desired order.

        Parameters
        ----------
        requirements : iterable of str
            Ordered local identities. Distinct aliases may share a canonical
            slot. An exact repeated identity is rejected as redundant.

        Returns
        -------
        ParameterProjection
            Mapping from the global vector to ordered local free coordinates
            and from local free coordinates to complete physical values.

        Raises
        ------
        ValueError
            If a requirement is unknown or its identity is repeated.
        """
        identities = tuple(requirements)
        if len(set(identities)) != len(identities):
            raise ValueError("Local parameter requirements contain repeated identities.")
        missing = [name for name in identities if name not in self._definitions]
        if missing:
            raise ValueError(f"Unknown local parameter requirements: {missing}.")

        records = tuple(self._definitions[name] for name in identities)
        roots = tuple(self._definitions[record.canonical_name] for record in records)
        free = tuple(dict.fromkeys(root.name for root in roots if root.fixed_value is None))
        slots = {name: index for index, name in enumerate(free)}
        local_slots = []
        physical_slots = []
        constants = np.zeros(len(records), dtype=np.float64)
        for index, root in enumerate(roots):
            if root.fixed_value is None:
                physical_slots.append(index)
                local_slots.append(slots[root.name])
            else:
                constants[index] = root.fixed_value
        return ParameterProjection(
            requirements=records,
            free_parameters=tuple(self._definitions[name] for name in free),
            global_size=len(self.names),
            _global_slots=_readonly(np.array([self._slots[name] for name in free], dtype=np.intp)),
            _physical_slots=_readonly(np.array(physical_slots, dtype=np.intp)),
            _local_slots=_readonly(np.array(local_slots, dtype=np.intp)),
            _constants=_readonly(constants),
        )


def bind_visits(spec: RunSpec, layout: ParameterLayout) -> tuple[ParameterProjection, ...]:
    """Compile the supported astrophysical and Gaussian inputs for each light curve.

    Parameters
    ----------
    spec : RunSpec
        Resolved observation and component records in visit order.
    layout : ParameterLayout
        Global layout constructed from spec.parameters.

    Returns
    -------
    tuple of ParameterProjection
        One projection per dataset. Physical inputs follow each component's
        orbital roles, radius ratio and ordered LD, then dataset contamination,
        optional offset and drift, and jitter. Primary, phase and standalone
        geometry and flux parameters appear before calibration. Factories can
        also request their own narrower projections from the same layout.

    Raises
    ------
    ValueError
        If dataset membership is inconsistent or local requirements cannot
        be bound to the layout.
    """
    if (len(layout._definitions) != len(spec.parameters)
            or layout._definitions != {definition.name: definition for definition in spec.parameters}):
        raise ValueError("The parameter layout does not match the RunSpec definitions.")
    names = tuple(dataset.name for dataset in spec.datasets)
    if not names or len(set(names)) != len(names):
        raise ValueError("Visit bindings require unique dataset identities.")
    modeled = ({transit.dataset for transit in spec.transits} | {phase.dataset for phase in spec.phases}
               | {eclipse.geometry.dataset for eclipse in spec.occultations})
    if (names != tuple(gaussian.dataset for gaussian in spec.gaussians)
            or names != tuple(calibration.dataset for calibration in spec.calibrations)
            or set(names) != modeled):
        raise ValueError("Inconsistent photometric or Gaussian membership or calibration order in RunSpec.")
    projections = []
    for dataset, calibration, gaussian in zip(spec.datasets, spec.calibrations, spec.gaussians, strict=True):
        if dataset.instrument_model != gaussian.instrument_model:
            raise ValueError(f"Inconsistent Gaussian instrument model for dataset {dataset.name!r}.")
        requirements = []
        for transit in spec.transits:
            if transit.dataset == dataset.name:
                requirements.extend(name for _, name in transit.orbital_parameters)
                requirements.extend((transit.radius_ratio, *transit.limb_darkening_parameters))
        for phase in spec.phases:
            if phase.dataset == dataset.name:
                requirements.extend((phase.period, phase.epoch, phase.amplitude))
                requirements.extend(value for value in (phase.phase_offset, phase.baseline, phase.width)
                                    if isinstance(value, str))
                if phase.geometry is not None:
                    requirements.extend(name for _, name in phase.geometry.orbital_parameters)
                    requirements.append(phase.geometry.radius_ratio)
        for eclipse in spec.occultations:
            if eclipse.geometry.dataset == dataset.name:
                requirements.extend(name for _, name in eclipse.geometry.orbital_parameters)
                requirements.extend((eclipse.geometry.radius_ratio, eclipse.depth))
        requirements.append(calibration.contamination)
        for parameter in (calibration.flux_offset, calibration.drift):
            if parameter is not None:
                requirements.append(parameter)
        requirements.append(gaussian.jitter_parameter)
        projections.append(layout.bind(tuple(dict.fromkeys(requirements))))
    return tuple(projections)
