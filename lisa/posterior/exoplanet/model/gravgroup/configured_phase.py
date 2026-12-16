"""Bound analytic planetary light and secondary visibility for one visit."""

from collections.abc import Callable
from dataclasses import dataclass
from math import isfinite, pi

import numpy as np

from ....core.parameter_layout import FloatVector, ParameterLayout, ParameterProjection
from ....core.run_spec import DatasetSpec, OccultationSpec, PhaseSpec, VisibilitySpec
from .configured_occultation import BatmanVisibility, occultation_flux
from .configured_transit import PhotometricDomainError


@dataclass(frozen=True)
class PhasePrediction:
    """One analytic component's intrinsic and visible flux on the observed grid.

    Attributes
    ----------
    definition : PhaseSpec
        Component identity, integration convention and physical bindings.
    geometry : VisibilitySpec or None
        Reference to the actual evaluated geometry, shared when equivalent.
    intrinsic, visible : ndarray, shape (n_observations,)
        Normalized stellar flux, with zero denoting no planetary flux. In
        legacy mode intrinsic flux is instantaneous, while visibility can
        be exposure averaged. In product mode both are exposure averages
        when supersampling is enabled. Multiplying averaged intrinsic flux
        by averaged visibility does not in general recover visible flux.
    """

    definition: PhaseSpec
    geometry: VisibilitySpec | None
    intrinsic: FloatVector
    visible: FloatVector


@dataclass(frozen=True)
class VisibilityPrediction:
    """One unique geometry and its instantaneous or averaged visible fraction."""

    geometry: VisibilitySpec
    fraction: FloatVector


@dataclass(frozen=True)
class OccultationPrediction:
    """A signed standalone eclipse, zero outside eclipse, in normalized flux."""

    definition: OccultationSpec
    geometry: VisibilitySpec
    flux: FloatVector


@dataclass(frozen=True)
class _Phase:
    """Per-instance intrinsic function with invariant parameter bindings."""

    definition: PhaseSpec
    timing: int
    geometry: int | None
    projection: ParameterProjection

    def intrinsic(self, theta: FloatVector, cycles: FloatVector) -> FloatVector:
        """Evaluate signed intrinsic flux on aligned instantaneous orbital cycles.

        Parameters
        ----------
        theta : ndarray, shape (n_global_free,)
            Physical coordinates in configured free order.
        cycles : ndarray, shape (n_grid,)
            Unwrapped cycles from inferior conjunction.

        Returns
        -------
        ndarray, shape (n_grid,)
            Intrinsic planetary flux in normalized flux units.

        Raises
        ------
        PhotometricDomainError
            For nonfinite coordinates or an undefined Gaussian width.
        """
        values = self.projection.physical_values(self.projection.project(theta))
        if not np.isfinite(values).all():
            raise PhotometricDomainError("Analytic phase coordinates must be finite.")
        definition = self.definition
        amplitude, *bound = values
        if definition.width is None and definition.wave is None:
            return np.full_like(cycles, amplitude)
        bindings = iter(bound)
        offset = next(bindings) if isinstance(definition.phase_offset, str) else definition.phase_offset
        baseline = next(bindings) if isinstance(definition.baseline, str) else definition.baseline
        if definition.width is not None:
            width = next(bindings)
            if width == 0:
                raise PhotometricDomainError("Gaussian phase width must be nonzero.")
            # The legacy expression folds the orbit before subtracting Phi.
            # A shortest angular difference would move flux across the wrap.
            angle = (cycles - np.floor(cycles) - 0.5) * (2 * pi)
            with np.errstate(over="ignore"):
                return baseline + amplitude * np.exp(-0.5 * ((angle - offset) / width)**2)
        wave = np.sin if definition.wave == "sin" else np.cos
        oscillation = wave((2 * pi / definition.period_factor) * cycles + offset)
        if baseline is None:
            return (amplitude / 2.0) * oscillation
        return (amplitude / 2.0) * (1.0 + oscillation) + baseline


class PlanetaryLight:
    """Combine analytic phase functions and standalone eclipses on one visit.

    Native visibility is owned here, with exactly one evaluation per unique
    planet, canonical geometry, grid and integration mechanism per call.
    Phase functions share cycle arrays when their period and epoch are tied.
    Diagnostic metadata and averaged intrinsic arrays are built only by
    ``predict``. The sampler uses the same component evaluation via ``add``.
    """

    def __init__(
        self, dataset: DatasetSpec, times: FloatVector, phases: tuple[PhaseSpec, ...],
        eclipses: tuple[OccultationSpec, ...], layout: ParameterLayout, *, intrinsic_only: bool = False,
    ) -> None:
        """Compile local components, check their composition and own native state.

        Parameters
        ----------
        dataset : DatasetSpec
            Dataset identity and exposure conventions.
        times : ndarray, shape (n_time,)
            Time coordinates in days on the dataset time system.
        phases, eclipses : tuple
            Resolved analytic functions and standalone eclipses in declared order.
        layout : ParameterLayout
            Canonical parameter bindings in physical units.
        intrinsic_only : bool, optional
            Prepare phase functions alone, without building any geometry.
            Use predict_intrinsic for this instance.

        Raises
        ------
        ValueError
            If component identities, bindings, integration or occultation
            combinations are incompatible on the observation grid.
        """
        self._times = times
        self._intrinsic_only = intrinsic_only
        settings = {(phase.supersampling, phase.integration) for phase in phases}
        if len(settings) > 1:
            raise ValueError(f"{dataset.name}: phase components must use the same visit exposure convention.")
        samples, mode = next(iter(settings), (1, "legacy"))
        duration = dataset.exposure_days
        if (type(samples) is not int or samples < 1 or mode not in ("legacy", "product")
                or samples > 1 and (duration is None or not isfinite(duration) or duration <= 0)):
            raise ValueError(f"{dataset.name}: invalid analytic phase exposure settings.")
        self._product_samples = samples if mode == "product" else 1
        if self._product_samples > 1:
            # Match batman's endpoint sampling, with only LISA averaging the
            # product. Batman operates instantaneously on the flattened grid.
            offsets = np.linspace(-duration / 2, duration / 2, samples)
            self._times = (times[:, None] + offsets).ravel()
            self._times.setflags(write=False)

        eclipse_planets = {(item.geometry.star, item.geometry.planet) for item in eclipses}
        if (len(eclipse_planets) != len(eclipses)
                or len({(phase.star, phase.planet, phase.model) for phase in phases}) != len(phases)):
            raise ValueError(f"{dataset.name}: duplicate planetary phase or standalone eclipse instance.")
        masked = {(phase.star, phase.planet) for phase in phases if phase.geometry is not None}
        overlap = masked & eclipse_planets
        if overlap:
            raise ValueError(
                f"{dataset.name}: standalone eclipse and masked phase for {sorted(overlap)} can count the same "
                "occultation twice. Configure an unmasked phase for an independent depth, or use the masked phase alone."
            )

        geometries = {}
        self._geometry: list[tuple[VisibilitySpec, BatmanVisibility, bool]] = []

        def bind_geometry(spec: VisibilitySpec, product: bool) -> int:
            """Reuse a native evaluator for identical canonical bindings and grid."""
            if spec.dataset != dataset.name or type(spec.supersampling) is not int or spec.supersampling < 1:
                raise ValueError(f"{dataset.name}: incompatible secondary geometry assignment.")
            orbit = sorted(spec.orbital_parameters)
            projection = layout.bind(tuple(name for _, name in orbit) + (spec.radius_ratio,))
            key = (spec.star, spec.planet, tuple(role for role, _ in orbit),
                   tuple(record.canonical_name for record in projection.requirements), spec.supersampling, product)
            if key not in geometries:
                model = BatmanVisibility(spec, layout, self._times if product else times,
                                         native_samples=1 if product else spec.supersampling, exposure_days=duration)
                geometries[key] = len(self._geometry)
                self._geometry.append((spec, model, product))
            return geometries[key]

        timing_keys = {}
        self._timings: list[ParameterProjection] = []
        self._phases: list[_Phase] = []
        for phase in phases:
            if phase.is_stellar and phase.geometry is not None:
                raise ValueError(f"{dataset.name}: stellar phase component {phase.model!r} cannot use planetary visibility.")
            if (phase.dataset != dataset.name or not isfinite(phase.period_factor) or phase.period_factor <= 0
                    or phase.wave not in ("sin", "cos", None)
                    or (phase.family == "gaussian") != (phase.width is not None)
                    or phase.family not in {"gaussian", "sincos", "ellipsoidal", "beaming"}
                    or (phase.width is not None and phase.baseline is None)
                    or not all(isinstance(value, str) or isfinite(value)
                               for value in (phase.phase_offset, phase.baseline) if value is not None)):
                raise ValueError(f"{dataset.name}: invalid analytic phase definition {phase.model!r}.")
            time_binding = layout.bind((phase.period, phase.epoch))
            timing_key = tuple(record.canonical_name for record in time_binding.requirements)
            if timing_key not in timing_keys:
                timing_keys[timing_key] = len(self._timings)
                self._timings.append(time_binding)
            geometry = None
            if phase.geometry is not None:
                spec = phase.geometry
                if ((spec.star, spec.planet, spec.supersampling) != (phase.star, phase.planet, samples)
                        or dict(spec.orbital_parameters).get("P") != phase.period
                        or dict(spec.orbital_parameters).get("tic") != phase.epoch):
                    raise ValueError(f"{dataset.name}: phase and visibility select different orbits or exposures.")
                if not intrinsic_only:
                    geometry = bind_geometry(spec, self._product_samples > 1)
            names = tuple(value for value in (phase.amplitude, phase.phase_offset, phase.baseline, phase.width)
                          if isinstance(value, str))
            self._phases.append(_Phase(phase, timing_keys[timing_key], geometry, layout.bind(names)))
        self._eclipses = (() if intrinsic_only else
                          tuple((item, bind_geometry(item.geometry, False), layout.bind((item.depth,)))
                                for item in eclipses))

    def _average(self, flux: FloatVector) -> FloatVector:
        """Average explicit product-mode samples per row, retaining midpoint arrays."""
        if self._product_samples > 1:
            return flux.reshape(-1, self._product_samples).mean(axis=1)
        return flux

    def _cycle_vectors(self, theta: FloatVector) -> list[FloatVector]:
        """Resolve the shared orbital phase coordinates in cycles."""
        cycles = []
        for timing in self._timings:
            period, epoch = timing.physical_values(timing.project(theta))
            if not (isfinite(period) and isfinite(epoch) and period > 0):
                raise PhotometricDomainError("Analytic phase requires a positive period and finite epoch.")
            cycles.append((self._times - epoch) / period)
        return cycles

    def predict_intrinsic(self, theta: FloatVector) -> tuple[tuple[PhaseSpec, FloatVector], ...]:
        """Evaluate intrinsic phase functions on this grid without computing visibility.

        The ordered output pairs each phase definition with its normalized-flux
        array. Product-mode values are averaged over the configured exposure.
        """
        cycles = self._cycle_vectors(theta)
        return tuple((phase.definition, self._average(phase.intrinsic(theta, cycles[phase.timing])))
                     for phase in self._phases)

    def _evaluate(
        self, theta: FloatVector, total: FloatVector, *, strict_native_errors: bool,
        record_phase: Callable[[_Phase, FloatVector, FloatVector], None] | None = None,
        record_occultation: Callable[[OccultationSpec, int, FloatVector], None] | None = None,
    ) -> tuple[FloatVector, ...]:
        """Add planetary terms in-place and optionally capture aligned components.

        The input total is an owned observed-grid perturbation in normalized
        flux. Returned visibility arrays are on each native evaluation grid.
        """
        if self._intrinsic_only:
            raise ValueError("This phase evaluator was prepared for intrinsic predictions only.")
        visibility = tuple(model(theta, strict_native_errors=strict_native_errors) for _, model, _ in self._geometry)
        cycles = self._cycle_vectors(theta)
        for phase in self._phases:
            intrinsic = phase.intrinsic(theta, cycles[phase.timing])
            visible = self._average(intrinsic if phase.geometry is None else intrinsic * visibility[phase.geometry])
            total += visible
            if record_phase is not None:
                record_phase(phase, self._average(intrinsic), visible)
        for item, geometry, projection in self._eclipses:
            depth, = projection.physical_values(projection.project(theta))
            flux = occultation_flux(visibility[geometry], depth)
            total += flux
            if record_occultation is not None:
                record_occultation(item, geometry, flux)
        return visibility

    def add(self, theta: FloatVector, total: FloatVector, *, strict_native_errors: bool) -> None:
        """Add the signed phase and standalone eclipse fluxes to an owned visit total."""
        self._evaluate(theta, total, strict_native_errors=strict_native_errors)

    def predict(
        self, theta: FloatVector, total: FloatVector,
    ) -> tuple[tuple[PhasePrediction, ...], tuple[VisibilityPrediction, ...], tuple[OccultationPrediction, ...]]:
        """Add light to the owned visit total and return diagnostics in configured order."""
        phases, eclipses = [], []

        def phase_view(phase: _Phase, intrinsic: FloatVector, visible: FloatVector) -> None:
            geometry = None if phase.geometry is None else self._geometry[phase.geometry][0]
            phases.append(PhasePrediction(phase.definition, geometry, intrinsic, visible))

        def eclipse_view(item: OccultationSpec, geometry: int, flux: FloatVector) -> None:
            eclipses.append(OccultationPrediction(item, self._geometry[geometry][0], flux))

        visibility = self._evaluate(theta, total, strict_native_errors=False,
                                    record_phase=phase_view, record_occultation=eclipse_view)
        views = tuple(VisibilityPrediction(spec, self._average(values) if product else values)
                      for (spec, _, product), values in zip(self._geometry, visibility, strict=True))
        return tuple(phases), views, tuple(eclipses)
