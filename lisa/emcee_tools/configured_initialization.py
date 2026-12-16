"""Place a finite, independent emcee ensemble using configured scientific scores."""

from collections.abc import Callable, Mapping, Sequence
from math import isfinite
from numbers import Integral, Real

from emcee import State
from emcee.ensemble import walkers_independent
from emcee.moves import Move, RedBlueMove, StretchMove
import numpy as np
from numpy.random import Generator
from numpy.typing import NDArray

from .emcee_tools import default_blobs_dtype
from ..posterior.core.configured_posterior import ConfiguredPosterior
from ..posterior.core.parameter_layout import ParameterLayout
from ..sampling.execution import EvaluationMode


MoveSchedule = Move | Sequence[Move] | Sequence[tuple[Move, float]]
GaussianOverrides = Mapping[str, Mapping[str, float]]


def _check_move_count(nwalkers: int, ndim: int, moves: MoveSchedule | None) -> None:
    """Check emcee's red-blue move size requirements before drawing walkers.

    Parameters
    ----------
    nwalkers, ndim : int
        Ensemble size and number of independent free coordinates.
    moves : emcee move, sequence or None
        Selected move or weighted schedule. None selects StretchMove.

    Raises
    ------
    ValueError
        If the move requires more walkers or an admissible split count.
    """
    if moves is None:
        schedule = [StretchMove()]
    elif isinstance(moves, Move):
        schedule = [moves]
    else:
        schedule = [move if isinstance(move, Move) else move[0] for move in moves]
    for move in schedule:
        if isinstance(move, RedBlueMove):
            if not move.live_dangerously and nwalkers < 2 * ndim:
                raise ValueError("The selected red-blue move requires at least twice as many walkers as free parameters.")
            if not 2 <= move.nsplits <= nwalkers:
                raise ValueError("The selected red-blue move needs between two and n_walkers splits.")


def _check_positions(positions: NDArray[np.float64], layout: ParameterLayout,
                     moves: MoveSchedule | None) -> None:
    """Validate the common ensemble contract for new and resumed runs.

    Parameters
    ----------
    positions : ndarray, shape (nwalkers, n_free_parameters)
        Finite float64 coordinates in layout order and physical units.
    layout : ParameterLayout
        Authoritative scientific layout.
    moves : emcee move, sequence or None
        Move configuration used to check the walker and split counts.

    Raises
    ------
    ValueError
        If the matrix is incompatible with the layout or the ensemble fails
        emcee's move-size or independence requirements.
    """
    if (not isinstance(positions, np.ndarray) or positions.dtype != np.dtype("float64")
            or positions.ndim != 2 or positions.shape[1] != len(layout.names) or not positions.size):
        raise ValueError(f"Walker positions must be a nonempty float64 matrix with {len(layout.names)} columns.")
    if not np.isfinite(positions).all():
        raise ValueError("Walker positions must all be finite.")
    _check_move_count(len(positions), len(layout.names), moves)
    # Mean-centering can give an exactly constant nonzero column a tiny
    # nonzero residual. Reject it before emcee's scaled condition check.
    if np.any(positions.min(axis=0) == positions.max(axis=0)) or not walkers_independent(positions):
        raise ValueError("Walker positions fail emcee's ensemble independence check.")


def _resolve_overrides(layout: ParameterLayout, overrides: GaussianOverrides | None
                       ) -> list[tuple[int, float, float]]:
    """Validate exact canonical identities and return slot, mean and scale.

    Parameters
    ----------
    layout : ParameterLayout
        Canonical free coordinates and identity bindings.
    overrides : mapping or None
        Canonical free names mapped to finite mu and positive finite sigma
        in the units of the corresponding parameter.

    Returns
    -------
    list of tuple
        Resolved override triples in layout slot order.

    Raises
    ------
    ValueError
        If identities or Gaussian arguments are invalid.
    """
    if overrides is None:
        return []
    if not isinstance(overrides, Mapping):
        raise ValueError("Gaussian overrides must map canonical free names to mu and sigma.")
    resolved = []
    for name, arguments in overrides.items():
        if not isinstance(name, str) or not name:
            raise ValueError(f"Invalid initialization identity {name!r}. Use an exact canonical free name.")
        if name not in layout.names:
            try:
                definition, = layout.bind((name,)).requirements
            except ValueError as exc:
                raise ValueError(f"Unknown initialization parameter {name!r}. Use one of {layout.names}.") from exc
            if definition.canonical_name != name:
                raise ValueError(f"Initialization parameter {name!r} is an alias. "
                                 f"Use {definition.canonical_name!r} if it is free.")
            raise ValueError(f"Initialization parameter {name!r} is fixed. Use a canonical free parameter.")
        if not isinstance(arguments, Mapping) or arguments.keys() != {"mu", "sigma"}:
            raise ValueError(f"Initialization override {name!r} requires exactly mu and sigma.")
        mu, sigma = arguments["mu"], arguments["sigma"]
        diagnostic = f"Initialization override {name!r} requires finite mu and positive finite sigma."
        if (isinstance(mu, bool) or isinstance(sigma, bool)
                or not isinstance(mu, Real) or not isinstance(sigma, Real)):
            raise ValueError(diagnostic)
        try:
            mu, sigma = float(mu), float(sigma)
        except OverflowError as exc:
            raise ValueError(diagnostic) from exc
        if not isfinite(mu) or not isfinite(sigma) or sigma <= 0:
            raise ValueError(diagnostic)
        resolved.append((layout.names.index(name), mu, sigma))
    return sorted(resolved)


def initialize_walkers(
    engine: ConfiguredPosterior,
    *,
    nwalkers: int,
    rng: Generator,
    overrides: GaussianOverrides | None = None,
    max_attempts: int | None = None,
    mode: EvaluationMode = "scalar",
    moves: MoveSchedule | None = None,
    seed_candidates: Callable[[NDArray[np.float64]], None] | None = None,
    require_distinct: bool = False,
) -> State:
    """Draw and score complete walker candidates with a finite attempt budget.

    Parameters
    ----------
    engine : ConfiguredPosterior
        Parent-owned evaluator and authoritative layout. Evaluating candidates
        updates the evaluator's serial scientific caches.
    nwalkers : int
        Positive walker count compatible with the selected emcee moves.
    rng : numpy.random.Generator
        Caller-owned generator advanced by candidate draws. emcee uses its
        own sampler random state after initialization.
    overrides : mapping of str to mapping, optional
        Map exact canonical free names to Gaussian mu and sigma in their
        physical units. Override draws replace their coordinates before
        evaluating the complete vector. The scientific prior stays active.
    max_attempts : int, optional
        Total candidate draw budget, at least nwalkers. Defaults to 100
        times nwalkers. Every proposed vector counts toward the limit.
    mode : {'scalar', 'blobs'}, optional
        Include structured log_likelihood and log_prior blobs in blob mode.
    moves : emcee move or sequence, optional
        Move or schedule used for ensemble validation. Defaults to StretchMove.
    seed_candidates : callable or None, optional
        Replace coordinates of each candidate matrix in place before explicit
        overrides. The callback owns its source selection and preserves row
        associations when transferring values from a previous chain.
    require_distinct : bool, optional
        Count exact repeats of accepted candidates as bounded rejections.

    Returns
    -------
    emcee.State
        Float64 coordinates of shape (nwalkers, n_free_parameters) in layout
        order and physical units, log posterior scores and optional blobs.
        The initial state has no emcee sampler random state.

    Raises
    ------
    TypeError
        If rng is not a NumPy Generator.
    ValueError
        If requests are invalid, the draw budget is exhausted or the final
        ensemble fails emcee's independence test. A placement failure includes
        accepted and attempted counts and the candidate rejection categories.

    Notes
    -----
    Redraw a complete vector after nonfinite coordinates, prior rejection or
    nonfinite posterior. Drawing directly from configured priors is a separate
    operation. Unexpected errors, including native runtime errors, propagate.
    """
    if not isinstance(rng, Generator):
        raise TypeError("rng must be a numpy.random.Generator.")
    if isinstance(nwalkers, bool) or not isinstance(nwalkers, Integral) or nwalkers < 1:
        raise ValueError("nwalkers must be a positive integer.")
    nwalkers = int(nwalkers)
    if max_attempts is None:
        max_attempts = 100 * nwalkers
    if isinstance(max_attempts, bool) or not isinstance(max_attempts, Integral) or max_attempts < nwalkers:
        raise ValueError("max_attempts must be an integer at least as large as nwalkers.")
    max_attempts = int(max_attempts)
    if mode not in ("scalar", "blobs"):
        raise ValueError("mode must be 'scalar' or 'blobs'.")
    ndim = len(engine.layout.names)
    if not ndim:
        raise ValueError("Walker initialization requires at least one free parameter.")
    _check_move_count(nwalkers, ndim, moves)
    replacements = _resolve_overrides(engine.layout, overrides)

    positions = np.empty((nwalkers, ndim), dtype=np.float64)
    log_prob = np.empty(nwalkers, dtype=np.float64)
    blobs = np.empty(nwalkers, dtype=default_blobs_dtype) if mode == "blobs" else None
    accepted = attempted = nonfinite_coords = nonfinite_prior = nonfinite_posterior = duplicates = 0
    distinct = set()
    while accepted < nwalkers and attempted < max_attempts:
        # Draw at most the missing walker count so every generated row is scored or rejected.
        size = min(nwalkers - accepted, max_attempts - attempted)
        candidates = engine.prior.sample(rng, size)
        if seed_candidates is not None:
            seed_candidates(candidates)
        for slot, mu, sigma in replacements:
            candidates[:, slot] = rng.normal(mu, sigma, size=size)
        attempted += size
        for theta in candidates:
            if not np.isfinite(theta).all():
                nonfinite_coords += 1
                continue
            key = tuple(theta) if require_distinct else None
            if key in distinct:
                duplicates += 1
                continue
            score, likelihood, prior = engine.with_blobs(theta, strict_native_errors=True)
            if prior is None:
                nonfinite_prior += 1
                continue
            if not isfinite(score):
                nonfinite_posterior += 1
                continue
            if require_distinct:
                distinct.add(key)
            positions[accepted] = theta
            log_prob[accepted] = score
            if blobs is not None:
                blobs[accepted] = likelihood, prior
            accepted += 1

    report = (f"accepted {accepted}/{nwalkers} walkers after {attempted} attempted draws "
              f"(nonfinite coordinates: {nonfinite_coords}, nonfinite prior: {nonfinite_prior}, "
              f"nonfinite posterior: {nonfinite_posterior}, duplicate coordinates: {duplicates})")
    if accepted != nwalkers:
        raise ValueError(f"Walker initialization exhausted max_attempts={max_attempts}: {report}.")
    try:
        _check_positions(positions, engine.layout, moves)
    except ValueError as exc:
        raise ValueError(f"Walker initialization {report}. {exc}") from exc
    return State(positions, log_prob=log_prob, blobs=blobs)
