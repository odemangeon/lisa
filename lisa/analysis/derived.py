"""Sample-aligned orbital transformations and explicit external physical inputs."""

from collections.abc import Callable, Mapping
from dataclasses import asdict, dataclass
from typing import TYPE_CHECKING

import numpy as np

from .samples import JointSamples

if TYPE_CHECKING:
    from ..posterior.core.run_spec import RunSpec


@dataclass(frozen=True)
class ExternalInput:
    """Externally supplied physical scalar or aligned sample values.

    Values are expressed in unit. For a vector, supply the matching step and
    walker arrays in identical row order to the fitted joint samples. The
    provenance mapping documents source, any sampling assumptions and seed.
    LISA performs no random draws or independence assumptions here.
    """

    values: float | np.ndarray
    unit: str
    provenance: Mapping
    step: np.ndarray | None = None
    walker: np.ndarray | None = None

    def aligned(self, samples: JointSamples) -> np.ndarray:
        """Validate explicit draw alignment and return one scalar per joint sample."""
        values = np.asarray(self.values, dtype=np.float64)
        if not self.unit or not self.provenance or not np.isfinite(values).all():
            raise ValueError("External inputs need finite values, physical units and source provenance.")
        if values.ndim == 0 and self.step is None and self.walker is None:
            return np.full(len(samples.values), values)
        if (values.shape != samples.step.shape or not np.array_equal(self.step, samples.step)
                or not np.array_equal(self.walker, samples.walker)):
            raise ValueError("External sample step/walker coordinates must match the joint draw order.")
        return values


def derive_orbit(spec: "RunSpec", samples: JointSamples, *, dataset: str, planet: str | None = None,
                 star: str | None = None, external: Mapping[str, ExternalInput] | None = None,
                 functions: Mapping[str, tuple[Callable, str]] | None = None):
    """Apply configured orbital conversions to each physical joint sample.

    Parameters
    ----------
    spec : RunSpec
        Configured scientific bindings including fixed and aliased values.
    samples : JointSamples
        Canonical sampled rows in original physical units.
    dataset, planet, star : str
        Identify the configured visit and orbit. If several planets or hosts
        are present, choose one explicitly.
    external : mapping of str to ExternalInput, optional
        Explicit scalar and joint sample arrays. 'stellar_radius' in
        solar_radius also yields a planetary radius in Jupiter radii.
    functions : mapping of str to (callable, str), optional
        Derived name to function and output unit. Each function accepts
        named fitted/derived arrays and named external arrays and returns
        one finite value per joint sample.

    Returns
    -------
    xarray.Dataset
        Derived values with step/walker coordinates, units and provenance.
    """
    import inspect

    import xarray as xr

    from ..posterior.core.parameter_layout import ParameterLayout
    from ..posterior.exoplanet.model.convert import getinc, getRp
    from ..posterior.exoplanet.model.gravgroup.configured_transit import _eccentricity, _scaled_axis

    candidates = [t for t in spec.transits if t.dataset == dataset]
    if not candidates:
        candidates = [e.geometry for e in spec.occultations if e.geometry.dataset == dataset]
        for phase in spec.phases:
            if phase.dataset == dataset and phase.geometry is not None and phase.geometry not in candidates:
                candidates.append(phase.geometry)
    selected = [item for item in candidates if (planet is None or item.planet == planet)
                and (star is None or item.star == star)]
    if len(selected) != 1:
        raise ValueError("Select one configured orbit with primary or secondary geometry.")
    orbit, = selected
    bindings = dict(orbit.orbital_parameters)
    layout = ParameterLayout(spec.parameters)
    definitions = {p.name: p for p in spec.parameters}
    vectors = samples.named()
    for definition in spec.parameters:
        canonical = definitions[definition.canonical_name]
        if canonical.name not in vectors:
            vectors[canonical.name] = np.full(len(samples.values), canonical.fixed_value)
        vectors[definition.name] = vectors[canonical.name]
    if tuple(p.name for p in samples.parameters) != layout.names:
        raise ValueError("Derived quantities require the configured canonical sample layout.")
    eccentricity, omega = np.array([_eccentricity(ec, es)
                                    for ec, es in zip(vectors[bindings["ecosw"]], vectors[bindings["esinw"]],
                                                      strict=True)]).T
    if "aR" in bindings:
        axis = vectors[bindings["aR"]]
    else:
        axis = np.array([_scaled_axis(p, rho, e, w) for p, rho, e, w in zip(
            vectors[bindings["P"]], vectors[bindings["rho"]], eccentricity, omega, strict=True)])
    cosinc = vectors[bindings["cosinc"]]
    radius = vectors[orbit.radius_ratio]
    # At the configured inferior-conjunction anomaly, the dimensionless
    # distance is (a/Rstar)*(1-e**2)/(1+e*sin(omega)). Project it onto cos(i).
    impact = np.abs(cosinc) * axis * (1 - eccentricity**2) / (1 + vectors[bindings["esinw"]])
    outputs = {"eccentricity": (eccentricity, "dimensionless"), "omega": (omega, "deg"),
               "scaled_semimajor_axis": (axis, "dimensionless"), "inclination": (getinc(cosinc), "deg"),
               "impact_parameter": (impact, "dimensionless"), "radius_ratio": (radius, "dimensionless")}
    external = {} if external is None else external
    supplied = {name: value.aligned(samples) for name, value in external.items()}
    if "stellar_radius" in supplied:
        if external["stellar_radius"].unit != "solar_radius" or np.any(supplied["stellar_radius"] <= 0):
            raise ValueError("stellar_radius must be positive and expressed in solar_radius.")
        outputs["planet_radius"] = (getRp(radius, supplied["stellar_radius"]), "jupiter_radius")
    callable_records = {}
    parameters = vectors | {name: value for name, (value, _) in outputs.items()}
    for name, (func, unit) in (functions or {}).items():
        if name in outputs or not callable(func) or not unit:
            raise ValueError("Select a distinct derived output name, callable and physical unit.")
        values = np.asarray(func(parameters, supplied), dtype=np.float64)
        if values.shape != samples.step.shape or not np.isfinite(values).all():
            raise ValueError(f"Derived function {name!r} must return one finite number per joint sample.")
        outputs[name] = (values, unit)
        try:
            source = inspect.getsource(func)
        except (OSError, TypeError):
            source = None
        callable_records[name] = {"module": getattr(func, "__module__", None), "name": getattr(func, "__qualname__", None),
                                  "source": source, "unit": unit}
    attrs = {"dataset": dataset, "planet": orbit.planet, "star": orbit.star,
             "parent_selection": asdict(samples.selection), "selection_seed": samples.seed,
             "external_inputs": {name: {"unit": item.unit, "provenance": dict(item.provenance),
                                        "values": np.asarray(item.values).tolist(),
                                        "alignment": "scalar" if item.step is None else "step_and_walker"}
                                 for name, item in external.items()}, "functions": callable_records}
    return xr.Dataset({name: ("sample", values, {"unit": unit}) for name, (values, unit) in outputs.items()},
                      coords={"step": ("sample", samples.step), "walker": ("sample", samples.walker)}, attrs=attrs)
