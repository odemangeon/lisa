"""Configured deterministic photometry on caller-supplied exposure midpoints."""

from dataclasses import dataclass, replace

import numpy as np

from ..exoplanet.model.gravgroup.configured_phase import (
    OccultationPrediction, PhasePrediction, PlanetaryLight, VisibilityPrediction,
)
from ..exoplanet.model.gravgroup.configured_transit import build_transit
from .configured_posterior import TransitIdentity, TransitPrediction
from .parameter_layout import FloatVector, ParameterLayout, _require_vector
from .run_spec import ObservationColumn, PhaseSpec, RunSpec


@dataclass(frozen=True)
class AstrophysicalPrediction:
    """Zero-centered astronomical flux on one explicit time grid.

    Times are in days on the dataset's time system and fluxes are normalized.
    Component definitions carry their configured identities. The total is
    absent when only selected intrinsic functions were requested.
    """

    dataset: str
    time: FloatVector
    total: FloatVector | None
    transit: FloatVector | None
    transits: tuple[TransitPrediction, ...] = ()
    phases: tuple[PhasePrediction, ...] = ()
    visibility: tuple[VisibilityPrediction, ...] = ()
    occultations: tuple[OccultationPrediction, ...] = ()
    intrinsic_only: tuple[tuple[PhaseSpec, FloatVector], ...] = ()


class AstrophysicalGrid:
    """Own process-local native model instances prepared for one fixed grid."""

    def __init__(
        self, spec: RunSpec, dataset: str, time: FloatVector, *,
        intrinsic_only: bool = False, phase_models: set[tuple[str, str, str]] | None = None,
    ) -> None:
        """Bind configured transit and light models without any observation fit.

        Parameters
        ----------
        spec : RunSpec
            Resolved science containing the dataset and its bandpass and
            exposure conventions.
        dataset : str
            Scored reference light curve identifying the scientific model.
        time : ndarray, shape (n_time,)
            New exposure midpoint times in days on the dataset time system.
            Their input order is preserved.
        intrinsic_only : bool, optional
            Prepare only analytic intrinsic phase functions, without transit,
            eclipse visibility or instrument calculation.
        phase_models : set of tuple or None, optional
            In intrinsic-only mode, restrict preparation to (star, planet, model)
            identities. None prepares all intrinsic analytic functions.

        Raises
        ------
        ValueError
            For unknown datasets, phase components or invalid time grids.
        """
        definitions = {item.name: item for item in spec.datasets}
        if dataset not in definitions:
            raise ValueError(f"Unknown scored dataset {dataset!r}.")
        grid = np.asarray(time, dtype=np.float64)
        if grid.ndim != 1 or not grid.size or not np.isfinite(grid).all():
            raise ValueError("Supply a finite nonempty one-dimensional grid of times in days.")
        original = definitions[dataset]
        column = ObservationColumn(original.time_column, grid)
        view = replace(original, columns=(column,))
        self.time = column.values
        self.dataset = dataset
        self._layout = ParameterLayout(spec.parameters)
        self._intrinsic_only = intrinsic_only
        self._transits = (() if intrinsic_only else
                          tuple((TransitIdentity(dataset, t.star, t.planet, t.transit_model, t.category),
                                 build_transit(view, t, self._layout))
                                for t in spec.transits if t.dataset == dataset))
        phases = tuple(p for p in spec.phases if p.dataset == dataset)
        if phase_models is not None:
            if not intrinsic_only or phase_models - {(p.star, p.planet, p.model) for p in phases}:
                raise ValueError("Select known phase identities only for intrinsic grid predictions.")
            phases = tuple(p for p in phases if (p.star, p.planet, p.model) in phase_models)
        eclipses = (() if intrinsic_only else
                    tuple(e for e in spec.occultations if e.geometry.dataset == dataset))
        self._light = (PlanetaryLight(view, self.time, phases, eclipses, self._layout,
                                     intrinsic_only=intrinsic_only) if phases or eclipses else None)

    def predict(self, theta: FloatVector) -> AstrophysicalPrediction:
        """Evaluate a canonical parameter vector and return owned grid predictions."""
        _require_vector(theta, len(self._layout.names), "Global theta")
        if self._intrinsic_only:
            phases = self._light.predict_intrinsic(theta) if self._light is not None else ()
            return AstrophysicalPrediction(self.dataset, self.time, None, None, intrinsic_only=phases)
        transits = tuple(TransitPrediction(identity, model(model.projection.project(theta), strict_native_errors=True))
                         for identity, model in self._transits)
        primary = transits[0].flux.copy() if transits else np.zeros_like(self.time)
        for transit in transits[1:]:
            primary += transit.flux
        total = primary.copy()
        phases, visibility, eclipses = self._light.predict(theta, total) if self._light is not None else ((), (), ())
        if not np.isfinite(total).all():
            raise ValueError("Astrophysical parameters fail the configured grid model domain.")
        return AstrophysicalPrediction(self.dataset, self.time, total, primary, transits, phases, visibility, eclipses)
