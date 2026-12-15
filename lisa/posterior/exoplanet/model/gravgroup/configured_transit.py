"""Configured primary transit on a resolved observation grid.

Each isolated component returns the flux perturbation used by the legacy
generated ``b_tr`` component.
"""

from math import acos, degrees, isfinite
from typing import Final

import numpy as np

from ....core.parameter_layout import FloatVector, ParameterLayout
from ....core.run_spec import DatasetSpec, TransitSpec
from ..convert import getaoverr, getecc_fast, getomega_deg_fast


_ORBIT_ROLES: Final = ("P", "tic", "rho", "cosinc", "ecosw", "esinw")
# The nonlinear integrator calculates its step scale from the constructor
# seed. Use LISA's original seeds so the persistent model matches the emitter.
_LD_SEEDS: Final = {"quadratic": (0.4, 0.2), "nonlinear": (0.5, 0.1, 0.1, -0.1)}


class PhotometricDomainError(ValueError):
    """Signal explicit rejection by a configured photometric component."""


class TransitDomainError(PhotometricDomainError):
    """Signal explicit rejection of physical transit coordinates."""


class BatmanTransit:
    """One primary batman transit with an evaluator-owned native model.

    Attributes
    ----------
    dataset_name : str
        Identity of the resolved light curve.
    times : ndarray, shape (n_observations,)
        Read-only native observation times in days and in original row order.
    projection : ParameterProjection
        Precomputed mapping for the period, inferior conjunction epoch,
        stellar density, cosine of inclination, e*cos(omega), e*sin(omega),
        radius ratio and two quadratic or four nonlinear LD coefficients, in
        batman coefficient order. Its free_parameters metadata defines the callable's input
        order and units (days, solar density or dimensionless).

    Notes
    -----
    A primary TransitParams and TransitModel belong to this evaluator and
    are reused serially. Batman updates projected separation when its orbit
    changes and computes flux from the current radius and LD
    coefficients. The evaluator's integration grid and LD law are fixed at
    construction. Each call returns its own output array. Instances must
    not be called concurrently. The resolved inputs remain immutable.
    """

    def __init__(self, dataset: DatasetSpec, transit: TransitSpec, layout: ParameterLayout) -> None:
        """Compile bindings and initialize one batman model.

        Parameters
        ----------
        dataset : DatasetSpec
            Resolved observations and configured exposure in days.
        transit : TransitSpec
            Matching batman orbit, LD and integration options.
        layout : ParameterLayout
            Global layout containing the transit parameter definitions.

        Raises
        ------
        ImportError
            If the selected batman dependency is unavailable.
        ValueError
            If the records disagree, the observation grid or integration
            settings are invalid, or the parameterization is unsupported.
        """
        try:
            from batman import TransitModel, TransitParams
        except ImportError as exc:
            raise ImportError("The batman transit requires batman-package.") from exc

        if dataset.name != transit.dataset or dataset.instrument_category != "LC":
            raise ValueError(f"Transit is inconsistent with light curve {dataset.name!r}.")
        orbit = dict(transit.orbital_parameters)
        if (len(transit.orbital_parameters) != len(_ORBIT_ROLES) or orbit.keys() != set(_ORBIT_ROLES)
                or transit.use_a_over_r or not transit.use_inferior_conjunction
                or transit.eccentricity_format != "ecosw-esinw" or transit.inclination_format != "cosinc"):
            raise ValueError("The batman transit requires the density, inferior conjunction and ecosw-esinw orbit.")
        ld_seed = _LD_SEEDS.get(transit.limb_darkening_law)
        if ld_seed is None or len(transit.limb_darkening_parameters) != len(ld_seed):
            raise ValueError(f"{dataset.name}: unsupported limb-darkening law or coefficient count.")

        requirements = (*(orbit[role] for role in _ORBIT_ROLES), transit.radius_ratio,
                        *transit.limb_darkening_parameters)
        self.projection = layout.bind(requirements)

        columns = [column for column in dataset.columns if column.name == dataset.time_column]
        if len(columns) != 1:
            raise ValueError(f"{dataset.name}: expected one observation-time column.")
        self.dataset_name = dataset.name
        self.times = np.asarray(columns[0].values, dtype=np.float64)
        if not self.times.size or not np.isfinite(self.times).all():
            raise ValueError(f"{dataset.name}: observation times must be nonempty and finite.")
        self.times.setflags(write=False)

        options = dict(transit.batman_options)
        if len(options) != len(transit.batman_options) or options.keys() - {"fac", "max_err", "nthreads"}:
            raise ValueError("Unsupported or duplicate batman constructor options.")
        if transit.supersampling < 1:
            raise ValueError("Batman supersampling must be positive.")
        if transit.supersampling > 1:
            exposure = dataset.exposure_days
            if exposure is None or not isfinite(exposure) or exposure <= 0:
                raise ValueError("Batman supersampling requires a positive finite exposure in days.")
            options.update(supersample_factor=transit.supersampling, exp_time=exposure)

        # Precompute each conversion whose canonical inputs are all fixed.
        free = {record.name for record in self.projection.free_parameters}
        fixed = [record.canonical_name not in free for record in self.projection.requirements]
        seed = self.projection.physical_values(np.zeros(len(free), dtype=np.float64))
        period, _, density, cosinc, ecosw, esinw, *_ = seed
        self._fixed_eccentricity = _eccentricity(ecosw, esinw) if fixed[4] and fixed[5] else None
        self._fixed_inclination = degrees(acos(cosinc)) if fixed[3] else None
        self._fixed_axis = None
        if fixed[0] and fixed[2] and self._fixed_eccentricity is not None:
            self._fixed_axis = _scaled_axis(period, density, *self._fixed_eccentricity)

        params = TransitParams()
        params.t0, params.per, params.rp = float(self.times.mean()), 1.0, 0.1
        params.a, params.inc, params.ecc, params.w = 15.0, 90.0, 0.0, 90.0
        params.limb_dark, params.u = transit.limb_darkening_law, list(ld_seed)
        self._params = params
        # A fully fixed valid input can initialize the true geometry directly.
        if not free and transit.limb_darkening_law == "quadratic":
            self._update_params(seed)
        self._model = TransitModel(params, self.times, **options)

    def __call__(self, local_theta: FloatVector, *, strict_native_errors: bool = False) -> FloatVector:
        """Evaluate the primary transit at this instance's observation times.

        Parameters
        ----------
        local_theta : ndarray, shape (len(projection.free_parameters),)
            Float64 values in the declared local order and physical units.
            A fully fixed component expects an empty array.
        strict_native_errors : bool, optional
            Propagate native RuntimeError during candidate initialization.

        Returns
        -------
        ndarray, shape (n_observations,), dtype float64
            Batman relative flux minus one, in normalized-flux units. Zero
            is the unobscured level. The legacy close-orbit guard yields
            negative infinities. Ordinary evaluation also retains the
            legacy negative-infinity result on a native RuntimeError.

        Raises
        ------
        ValueError
            If the vector's dtype or shape is incompatible.
        TransitDomainError
            If coordinates are nonfinite or the orbit is outside the domain.
        RuntimeError
            If strict_native_errors is enabled and batman raises RuntimeError.
        """
        return self._evaluate_physical(self.projection.physical_values(local_theta),
                                       strict_native_errors=strict_native_errors)

    def _evaluate_physical(self, values: FloatVector, *, strict_native_errors: bool = False) -> FloatVector:
        """Evaluate pre-expanded transit inputs in projection requirements order.

        Parameters
        ----------
        values : ndarray, shape (7 + n_ld,)
            Physical values in the declared units, including fixed inputs.
        strict_native_errors : bool, optional
            Whether native RuntimeError should propagate.

        Returns
        -------
        ndarray, shape (n_observations,)
            Fresh flux perturbations or the legacy rejection sentinel.
        """
        if self._update_params(values):
            try:
                return self._model.light_curve(self._params) - 1.0
            except RuntimeError:
                if strict_native_errors:
                    raise
                # Ordinary evaluation retains the generated component's contract.
        return np.full(self.times.shape, -np.inf)

    def _update_params(self, values: FloatVector) -> bool:
        """Convert physical inputs and update native parameters after the guard.

        Parameters
        ----------
        values : ndarray, shape (7 + n_ld,)
            Values in the physical order and units documented on projection.

        Returns
        -------
        bool
            Whether the legacy close-orbit guard permits evaluation.

        Raises
        ------
        TransitDomainError
            If physical inputs are outside the finite elliptic domain.
        """
        period, epoch, density, cosinc, ecosw, esinw, radius = values[:7]
        if not all(map(isfinite, values)):
            raise TransitDomainError("Batman transit coordinates must be finite.")
        eccentricity, omega = self._fixed_eccentricity or _eccentricity(ecosw, esinw)
        inclination = self._fixed_inclination
        if inclination is None:
            if not -1 <= cosinc <= 1:
                raise TransitDomainError("Batman transit cosine of inclination must be in [-1, 1].")
            inclination = degrees(acos(cosinc))
        axis = self._fixed_axis
        if axis is None:
            axis = _scaled_axis(period, density, eccentricity, omega)

        # This is the generated LISA guard, distinct from batman's criterion
        # for whether the projected planet crosses the stellar disc.
        if axis < 1.5 / (1.0 - eccentricity) + radius:
            return False
        if period == 0:
            raise TransitDomainError("Batman transit period must be positive.")

        params = self._params
        params.per, params.t0, params.rp = period, epoch, radius
        params.a, params.inc, params.ecc, params.w = axis, inclination, eccentricity, omega
        if len(params.u) == 2:
            params.u[0], params.u[1] = values[7], values[8]
        else:
            params.u[:] = values[7:]
        return True


def _eccentricity(ecosw: float, esinw: float) -> tuple[float, float]:
    """Recover e and the named argument of periastron for batman.

    Parameters
    ----------
    ecosw, esinw : float
        Dimensionless e*cos(omega) and e*sin(omega).

    Returns
    -------
    e, omega : float
        Elliptic eccentricity and atan2(esinw, ecosw) in degrees.

    Raises
    ------
    TransitDomainError
        If e is outside [0, 1).
    """
    eccentricity = getecc_fast(ecosw, esinw)
    if not 0 <= eccentricity < 1:
        raise TransitDomainError("Batman transit eccentricity must be below one.")
    return eccentricity, getomega_deg_fast(ecosw, esinw)


def _scaled_axis(period: float, density: float, eccentricity: float, omega: float) -> float:
    """Use LISA's density-based conversion with its eccentric correction.

    Parameters
    ----------
    period, density : float
        Orbital period in days and transit density in solar density units.
    eccentricity, omega : float
        Elliptic eccentricity and argument of periastron in degrees.

    Returns
    -------
    float
        Dimensionless a/Rstar, retaining the conversion's factor
        (1 + e*sin(omega)) / sqrt(1 - e**2).

    Raises
    ------
    TransitDomainError
        If the period, density or resulting scaled axis is invalid.
    """
    if period < 0 or density < 0:
        raise TransitDomainError("Batman transit period and stellar density must be nonnegative.")
    axis = getaoverr(period, density, eccentricity, omega)
    if not isfinite(axis):
        raise TransitDomainError("Batman transit scaled semimajor axis must be finite.")
    return axis


_TRANSIT_FACTORIES = {("transit", "batman"): BatmanTransit}


def build_transit(dataset: DatasetSpec, transit: TransitSpec, layout: ParameterLayout) -> BatmanTransit:
    """Build the selected transit component from resolved scientific records.

    Parameters
    ----------
    dataset, transit : DatasetSpec, TransitSpec
        Matching records from a RunSpec.
    layout : ParameterLayout
        Global layout built from the same RunSpec parameters.

    Returns
    -------
    BatmanTransit
        Independent evaluator with a visit-specific observation grid.

    Raises
    ------
    ValueError
        If the configured transit category has no qualified factory or its
        input records are invalid.
    ImportError
        If the selected transit library is unavailable.
    """
    factory = _TRANSIT_FACTORIES.get(("transit", transit.category))
    if factory is None:
        raise ValueError(f"Unsupported transit implementation {transit.category!r}.")
    return factory(dataset, transit, layout)
