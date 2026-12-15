"""Uniform-brightness planetary visibility on a configured light-curve grid."""

from math import acos, degrees, isfinite

from ....core.parameter_layout import FloatVector, ParameterLayout
from ....core.run_spec import VisibilitySpec
from .configured_transit import PhotometricDomainError, _ORBIT_ROLES, _eccentricity, _scaled_axis


class BatmanVisibility:
    """One secondary-eclipse geometry with worker-local mutable batman state.

    Attributes
    ----------
    projection : ParameterProjection
        Physical bindings in the order period and inferior conjunction epoch
        (days), stellar density (solar units) or direct scaled semimajor
        axis (dimensionless), cosine of inclination, eccentricity
        components, and radius ratio (dimensionless).
    times : ndarray, shape (n_grid,)
        Immutable times in days. These can be exposure midpoints, for which
        batman optionally averages visibility, or explicit instantaneous times.

    Notes
    -----
    Batman's secondary curve with unit planet-to-star flux is ``1 + V``.
    Its stellar reference is subtracted here. This model measures the visible
    fraction of a uniformly bright planetary disc. A spatial brightness map
    can own a different occultation implementation.
    """

    def __init__(
        self, geometry: VisibilitySpec, layout: ParameterLayout, times: FloatVector,
        *, native_samples: int, exposure_days: float | None,
    ) -> None:
        """Bind physical inputs and create a secondary model on a fixed grid.

        Parameters
        ----------
        geometry : VisibilitySpec
            Orbital bindings and bandpass radius ratio.
        layout : ParameterLayout
            Global parameter layout used to resolve aliases and constants.
        times : ndarray, shape (n_grid,)
            Validated observation grid, in days and in original row order.
        native_samples : int
            Batman sample count per grid point. A value of one is instantaneous.
        exposure_days : float or None
            Positive finite duration if native averaging is used.

        Raises
        ------
        ValueError
            If geometry bindings or integration settings are incompatible.
        """
        from batman import TransitModel, TransitParams

        orbit = dict(geometry.orbital_parameters)
        self._use_density = "aR" not in orbit
        roles = _ORBIT_ROLES if self._use_density else tuple("aR" if role == "rho" else role for role in _ORBIT_ROLES)
        if len(geometry.orbital_parameters) != len(roles) or orbit.keys() != set(roles):
            raise ValueError(f"{geometry.dataset}: invalid secondary orbital bindings.")
        self.projection = layout.bind((*(orbit[role] for role in roles), geometry.radius_ratio))
        self.times = times
        options = {}
        if native_samples > 1:
            if exposure_days is None or not isfinite(exposure_days) or exposure_days <= 0:
                raise ValueError("Secondary supersampling requires a positive finite exposure in days.")
            options.update(supersample_factor=native_samples, exp_time=exposure_days)
        elif native_samples != 1:
            raise ValueError("Secondary supersampling must be positive.")

        params = TransitParams()
        params.t0, params.per, params.rp = float(times.mean()), 1.0, 0.1
        params.a, params.inc, params.ecc, params.w = 15.0, 90.0, 0.0, 90.0
        params.limb_dark, params.u, params.fp = "uniform", [], 1.0
        params.t_secondary = params.t0 + 0.5
        self._params = params
        self._model = TransitModel(params, times, transittype="secondary", **options)

    def __call__(self, theta: FloatVector, *, strict_native_errors: bool = False) -> FloatVector:
        """Evaluate visibility from the global free vector in layout order.

        Parameters
        ----------
        theta : ndarray, shape (n_global_free,)
            Physical coordinates in configured layout order.
        strict_native_errors : bool, optional
            Propagate native RuntimeError during walker initialization.

        Returns
        -------
        ndarray, shape (n_grid,)
            Visible fractions in original grid order, between zero and one
            to numerical precision. The returned array belongs to the caller.

        Raises
        ------
        PhotometricDomainError
            If the coordinates or native evaluation reject the proposal.
        RuntimeError
            If strict mode is enabled and batman raises RuntimeError.
        """
        values = self.projection.physical_values(self.projection.project(theta))
        if not all(map(isfinite, values)):
            raise PhotometricDomainError("Secondary orbit coordinates must be finite.")
        period, epoch, scale, cosinc, ecosw, esinw, radius = values
        if period <= 0 or not -1 <= cosinc <= 1:
            raise PhotometricDomainError("Secondary geometry requires a positive period and |cosinc| <= 1.")
        eccentricity, omega = _eccentricity(ecosw, esinw)
        axis = _scaled_axis(period, scale, eccentricity, omega) if self._use_density else scale
        if axis < 1.5 / (1.0 - eccentricity) + radius:
            raise PhotometricDomainError("The secondary geometry fails the close-orbit guard.")

        params = self._params
        params.per, params.t0, params.rp = period, epoch, radius
        params.a, params.inc, params.ecc, params.w = axis, degrees(acos(cosinc)), eccentricity, omega
        # Set the primary epoch on every call because batman can overwrite it
        # when converting the secondary epoch back to the primary conjunction.
        params.t_secondary = self._model.get_t_secondary(params)
        try:
            return self._model.light_curve(params) - 1.0
        except RuntimeError as exc:
            if strict_native_errors:
                raise
            raise PhotometricDomainError("Native secondary eclipse evaluation failed.") from exc


def occultation_flux(visibility: FloatVector, depth: float) -> FloatVector:
    """Return the signed standalone eclipse, ``depth * (visibility - 1)``.

    Parameters
    ----------
    visibility : ndarray, shape (n_observations,)
        Instantaneous or exposure-averaged visible fractions.
    depth : float
        Signed planet-to-star flux ratio in normalized flux.

    Returns
    -------
    ndarray, shape (n_observations,)
        Flux with zero out of eclipse and minus depth in total eclipse.
    """
    if not isfinite(depth):
        raise PhotometricDomainError("Standalone eclipse depth must be finite.")
    return depth * (visibility - 1.0)
