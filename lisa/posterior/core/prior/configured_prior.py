"""Compile resolved prior terms for configured density evaluation and direct draws."""

from collections.abc import Callable
from dataclasses import dataclass
from math import inf, isfinite
from numbers import Integral

import numpy as np
from numpy.random import Generator
from numpy.typing import NDArray
from scipy.stats import truncnorm

from ..parameter_layout import FloatVector, ParameterLayout, _require_vector
from ..run_spec import ParameterSpec
from .prior_function import NormalPrior, UniformPrior


_PRIORS = {"normal": NormalPrior, "uniform": UniformPrior}


@dataclass(frozen=True)
class _MarginalPrior:
    """Bind one resolved distribution and its log density to ordered slots.

    Each marginal binds one free slot. The term's draw produces a block in
    binding order so that future joint terms can fill several slots together.
    The compiled distribution is private and is used without mutation.
    """

    slots: tuple[int, ...]
    distribution: NormalPrior | UniformPrior
    log_density: Callable[[float], float]

    def draw(self, rng: Generator, n_samples: int) -> NDArray[np.float64]:
        """Draw a sample-major block in the physical units of the binding.

        Parameters
        ----------
        rng : numpy.random.Generator
            Caller-owned generator advanced by this operation.
        n_samples : int
            Positive number of rows to generate.

        Returns
        -------
        ndarray, shape (n_samples, 1)
            Float64 values in this marginal's binding order. For a bounded
            normal, SciPy samples the normal conditional on its support.
        """
        prior = self.distribution
        if isinstance(prior, UniformPrior):
            values = rng.uniform(prior.vmin, prior.vmax, size=n_samples)
        elif prior.vmin == -inf and prior.vmax == inf:
            values = rng.normal(prior.mu, prior.sigma, size=n_samples)
        else:
            lower = (prior.vmin - prior.mu) / prior.sigma
            upper = (prior.vmax - prior.mu) / prior.sigma
            values = truncnorm.rvs(lower, upper, loc=prior.mu, scale=prior.sigma,
                                   size=n_samples, random_state=rng)
        return values.reshape(n_samples, 1)


def _marginal(slot: int, parameter: ParameterSpec) -> _MarginalPrior:
    """Compile the density and draw distribution from a canonical definition.

    Parameters
    ----------
    slot : int
        Global free-coordinate index.
    parameter : ParameterSpec
        Canonical identity with a resolved marginal prior and physical unit.

    Returns
    -------
    _MarginalPrior
        Bound scalar distribution with the existing inclusive log density.
        Bounded normal densities retain the ordinary Gaussian normalizer.

    Raises
    ------
    ValueError
        If the prior family or supplied arguments are unsupported.
    """
    prior = parameter.prior
    implementation = _PRIORS.get(prior.category) if prior is not None else None
    if implementation is None:
        category = prior.category if prior is not None else None
        raise ValueError(f"{parameter.name}: unsupported marginal prior {category!r}.")
    arguments = dict(prior.arguments)
    try:
        if len(arguments) != len(prior.arguments):
            raise ValueError("duplicate arguments")
        implementation.check_args(arguments)
        if prior.category == "normal" and (
            not isfinite(arguments["mu"]) or not isfinite(arguments["sigma"]) or arguments["sigma"] <= 0
        ):
            raise ValueError("normal mean and positive standard deviation must be finite")
        distribution = implementation(**arguments)
        if not distribution.vmin < distribution.vmax or (
            prior.category == "uniform" and not isfinite(distribution.vmax - distribution.vmin)
        ):
            raise ValueError("invalid prior support")
        return _MarginalPrior((slot,), distribution, distribution.create_logpdf())
    except (AttributeError, TypeError, ValueError, ArithmeticError) as exc:
        raise ValueError(f"{parameter.name}: invalid {prior.category} prior: {exc}") from exc


class ConfiguredPrior:
    """Evaluate and sample the supported configured scalar marginal priors.

    Attributes
    ----------
    layout : ParameterLayout
        Authoritative canonical order and physical metadata. Fixed values
        and aliases contribute no independent columns or density terms.

    Notes
    -----
    Each term compiles one authoritative resolved prior definition. Direct
    draws depend only on these definitions and a supplied random generator.
    The density convention for a bounded normal retains the ordinary
    Gaussian normalizer, so the integral over support is its retained mass
    (KI-23). Draws follow the normalized conditional distribution.
    """

    def __init__(self, layout: ParameterLayout) -> None:
        """Compile prior terms for the supplied layout.

        Parameters
        ----------
        layout : ParameterLayout
            Canonical free definitions with resolved uniform or normal priors.

        Raises
        ------
        ValueError
            If a free parameter has an invalid or unsupported marginal prior.
        """
        self.layout = layout
        self._terms = tuple(_marginal(slot, parameter) for slot, parameter in enumerate(layout.free_parameters))

    def __call__(self, theta: FloatVector) -> float:
        """Return the summed natural-log prior at one canonical free vector.

        Parameters
        ----------
        theta : ndarray, shape (n_free_parameters,), dtype float64
            Coordinates in layout order and physical units.

        Returns
        -------
        float
            Summed log density, or negative infinity outside support.

        Raises
        ------
        ValueError
            If theta has the wrong type, shape or dtype.
        """
        _require_vector(theta, len(self.layout.names), "Global theta")
        return self._evaluate(theta)

    def _evaluate(self, theta: FloatVector) -> float:
        """Sum densities for an already validated global vector."""
        return float(sum(term.log_density(value) for term, value in zip(self._terms, theta)))

    def terms(self, theta: FloatVector) -> dict[str, float]:
        """Return log densities by canonical name for a layout-ordered float64 vector."""
        _require_vector(theta, len(self.layout.names), "Global theta")
        return {name: float(term.log_density(value))
                for name, term, value in zip(self.layout.names, self._terms, theta)}

    def sample(self, rng: Generator, n_samples: int) -> NDArray[np.float64]:
        """Draw independent complete vectors from the configured prior measure.

        Parameters
        ----------
        rng : numpy.random.Generator
            Caller-owned generator. This operation advances its state.
        n_samples : int
            Positive integer row count, including one.

        Returns
        -------
        ndarray, shape (n_samples, n_free_parameters), dtype float64
            Fresh samples in canonical layout order and physical units. A
            fully fixed layout returns the same row count with zero columns.

        Raises
        ------
        TypeError
            If rng is not a NumPy Generator.
        ValueError
            If n_samples is not a positive integer or the specified
            distribution cannot be sampled numerically.

        Notes
        -----
        This operation applies no scientific acceptance test. Independent
        terms fill their ordered bindings, using the same definitions as
        density evaluation.
        """
        if not isinstance(rng, Generator):
            raise TypeError("rng must be a numpy.random.Generator.")
        if isinstance(n_samples, bool) or not isinstance(n_samples, Integral) or n_samples < 1:
            raise ValueError("n_samples must be a positive integer.")
        samples = np.empty((n_samples, len(self.layout.names)), dtype=np.float64)
        for term in self._terms:
            samples[:, term.slots] = term.draw(rng, n_samples)
        return samples
