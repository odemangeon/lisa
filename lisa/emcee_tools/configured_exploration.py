"""Run and resume opt-in configured emcee chains with parent-owned persistence."""

from collections.abc import Callable, Iterable, Sequence
from contextlib import nullcontext
from dataclasses import asdict, dataclass
from hashlib import sha256
import json
from math import isfinite
from multiprocessing.pool import Pool
from numbers import Integral
from pathlib import Path

from emcee import EnsembleSampler, State
from emcee.backends import HDFBackend
import numpy as np
from numpy.random import Generator
from numpy.typing import NDArray

from .configured_initialization import GaussianOverrides, MoveSchedule, _check_positions, initialize_walkers
from .emcee_tools import default_blobs_dtype, explore
from ..posterior.core.configured_posterior import ConfiguredPosterior
from ..posterior.core.parameter_layout import FloatVector, ParameterLayout
from ..posterior.core.run_spec import RunSpec
from ..sampling.execution import Evaluation, EvaluationMode, evaluate_theta, spawn_posterior_pool


_LAYOUT_ATTRIBUTE = "lisa_configured_metadata"


@dataclass(frozen=True)
class _TimedPoolMap:
    """Expose a batch deadline through emcee's pool map protocol.

    Attributes
    ----------
    pool : multiprocessing.pool.Pool
        Borrowed R25 pool. The surrounding R25 context owns shutdown.
    seconds : float
        Deadline for each submitted map batch.
    """

    pool: Pool
    seconds: float

    def map(self, function: Callable[[FloatVector], Evaluation],
            vectors: Iterable[FloatVector]) -> list[Evaluation]:
        """Map one emcee batch, preserving order and propagating worker errors.

        Parameters
        ----------
        function : callable
            emcee's module-level worker callback wrapper.
        vectors : iterable of ndarray
            Float64 free-parameter vectors in configured layout order.

        Returns
        -------
        list
            Ordered scalar or blob evaluations.

        Raises
        ------
        TimeoutError
            If the result is unavailable by the configured batch deadline.
        """
        result = self.pool.map_async(function, vectors)
        result.wait(self.seconds)
        if not result.ready():
            raise TimeoutError(f"emcee evaluation batch exceeded its {self.seconds:g} s deadline.")
        return result.get()


def _spec_digest(spec: RunSpec) -> str:
    """Hash resolved values and observation contents independently of object sharing."""
    def hash_column(value: object) -> dict[str, str]:
        """Represent an immutable observation-column buffer by its digest."""
        if not isinstance(value, bytes):
            raise TypeError(f"Unsupported resolved record value {type(value).__name__}.")
        return {"sha256": sha256(value).hexdigest()}

    record = asdict(spec)
    # An empty secondary component list has the same science as a B1a spec.
    if not spec.occultations:
        record.pop("occultations")
    if not spec.phases:
        record.pop("phases")
    if not spec.splines:
        record.pop("splines")
    # Preserve the existing R26 digest for equivalent EulerCam science after
    # moving calibration out of each transit record in B1a.
    if (not spec.auxiliary and len(spec.transits) == len(spec.datasets) <= 2
            and all(dataset.bandpass is None for dataset in spec.datasets)
            and all(calibration.drift is None and calibration.drift_reference_days is None
                    for calibration in spec.calibrations)
            and tuple(transit.dataset for transit in spec.transits) == tuple(dataset.name for dataset in spec.datasets)):
        record.pop("auxiliary")
        calibrations = {item["dataset"]: item for item in record.pop("calibrations")}
        for dataset, transit in zip(record["datasets"], record["transits"], strict=True):
            dataset.pop("bandpass")
            calibration = calibrations[dataset["name"]]
            transit.update(contamination=calibration["contamination"], flux_offset=calibration["flux_offset"])
    content = json.dumps(record, sort_keys=True, separators=(",", ":"), default=hash_column)
    return sha256(content.encode("utf-8")).hexdigest()


def _metadata(spec: RunSpec, layout: ParameterLayout, mode: EvaluationMode,
              nwalkers: int, run_name: str) -> dict:
    """Describe the authoritative sample coordinates and emcee backend contract."""
    return {
        "schema_version": 1, "engine": "configured", "backend": "emcee.HDFBackend",
        "run_name": run_name, "mode": mode, "n_walkers": nwalkers,
        "parameter_names": list(layout.names),
        "parameters": [{"name": p.name, "meaning": p.meaning, "unit": p.unit} for p in layout.free_parameters],
        "resolved_spec_sha256": _spec_digest(spec),
    }


def _write_backend(path: Path, sidecar: Path, backend: HDFBackend, metadata: dict) -> None:
    """Create and record a new run without replacing existing chain files."""
    with path.open("xb"):
        pass
    created_sidecar = False
    try:
        # The exclusive reservation above protects data from emcee's reset.
        backend.reset(metadata["n_walkers"], len(metadata["parameter_names"]))
        encoded = json.dumps(metadata, indent=2, allow_nan=False)
        with backend.open("a") as handle:
            handle[backend.name].attrs[_LAYOUT_ATTRIBUTE] = encoded
        with sidecar.open("x", encoding="utf-8") as handle:
            created_sidecar = True
            handle.write(encoded + "\n")
    except BaseException:
        if created_sidecar:
            sidecar.unlink()
        path.unlink()
        raise


def _read_restart(backend: HDFBackend, sidecar: Path, spec: RunSpec,
                  layout: ParameterLayout, mode: EvaluationMode) -> State:
    """Check both copies of the metadata and return the last committed sample."""
    try:
        metadata = json.loads(sidecar.read_text(encoding="utf-8"))
    except (FileNotFoundError, UnicodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"Configured restart requires readable layout metadata in {sidecar}.") from exc
    nwalkers = metadata.get("n_walkers") if isinstance(metadata, dict) else None
    if type(nwalkers) is not int or nwalkers < 1:
        raise ValueError("Invalid walker count in configured restart metadata.")
    expected = _metadata(spec, layout, mode, nwalkers, backend.name)
    if metadata != expected:
        differing = sorted(key for key in metadata.keys() | expected.keys()
                           if metadata.get(key) != expected.get(key))
        raise ValueError(f"Incompatible configured restart metadata: {', '.join(differing)}.")
    if not backend.initialized:
        raise ValueError(f"Configured restart requires HDF5 group {backend.name!r} in {backend.filename}.")
    with backend.open() as handle:
        encoded = handle[backend.name].attrs.get(_LAYOUT_ATTRIBUTE)
    if not isinstance(encoded, str) or json.loads(encoded) != expected:
        raise ValueError("The HDF5 run and JSON sidecar have different configured metadata.")
    if backend.shape != (nwalkers, len(layout.names)) or backend.dtype != np.dtype("float64"):
        raise ValueError("Saved HDF5 dimensions or coordinate dtype do not match the layout.")
    if backend.iteration == 0:
        raise ValueError("Configured restart requires at least one committed step.")
    if backend.has_blobs() != (mode == "blobs"):
        raise ValueError("Saved HDF5 blob mode does not match the configured restart mode.")
    state = backend.get_last_sample()
    if not np.isfinite(state.log_prob).all():
        raise ValueError("The last committed state contains nonfinite log probabilities.")
    if state.blobs is not None and (state.blobs.dtype != np.dtype(default_blobs_dtype)
                                    or state.blobs.shape != (nwalkers,)):
        raise ValueError("Saved HDF5 blobs do not match the likelihood/prior schema.")
    if state.random_state is None:
        raise ValueError("The last committed state has no saved sampler random state.")
    try:
        np.random.RandomState().set_state(state.random_state)
    except (TypeError, ValueError, IndexError) as exc:
        raise ValueError("Invalid sampler random state in the last committed HDF5 step.") from exc
    return state


def open_configured_chain(spec: RunSpec, chain_path: str | Path, *,
                          mode: EvaluationMode = "scalar", run_name: str = "mcmc") -> HDFBackend:
    """Open committed samples only after checking their configured metadata.

    Parameters
    ----------
    spec : RunSpec
        Scientific inputs reconstructed from the intended configuration.
    chain_path : str or pathlib.Path
        Existing HDF5 chain with its ordered JSON sidecar.
    mode : {'scalar', 'blobs'}, optional
        Saved evaluation mode.
    run_name : str, optional
        Saved HDF5 group.

    Returns
    -------
    emcee.backends.HDFBackend
        Validated read-only backend for inspecting committed samples.

    Raises
    ------
    ValueError
        If scientific inputs, layout, mode or the persisted state disagree.
    """
    path = Path(chain_path)
    backend = HDFBackend(str(path), name=run_name, read_only=True)
    _read_restart(backend, path.with_name(path.name + ".parameters.json"), spec,
                  ParameterLayout(spec.parameters), mode)
    return backend


def explore_configured(
    spec: RunSpec,
    chain_path: str | Path,
    *,
    nsteps: int,
    positions: NDArray[np.float64] | None = None,
    parameter_names: Sequence[str] | None = None,
    nwalkers: int | None = None,
    init_rng: Generator | None = None,
    init_overrides: GaussianOverrides | None = None,
    init_max_attempts: int | None = None,
    seed: int | None = None,
    mode: EvaluationMode = "scalar",
    moves: MoveSchedule | None = None,
    workers: int = 0,
    startup_timeout: float = 60.0,
    batch_timeout: float | None = None,
    run_name: str = "mcmc",
    restart: bool = False,
    progress: bool = False,
) -> State:
    """Run a new configured emcee exploration or resume a committed HDF5 state.

    Parameters
    ----------
    spec : RunSpec
        Parent-resolved scientific inputs.
    chain_path : str or pathlib.Path
        HDF5 path. Ordered metadata is also stored at
        `<chain_path>.parameters.json`. New runs require both paths to be unused.
    nsteps : int
        Positive number of additional iterations to save.
    positions : ndarray, optional
        Explicit float64 walker-major matrix of shape (n_walkers, n_free).
        Use for a new run with explicit positions in the layout's physical units.
    parameter_names : sequence of str, optional
        Ordered identities of the matrix columns. Must match the canonical
        configured order exactly when supplying explicit positions.
    nwalkers : int, optional
        Automatic placement walker count for a new run. Supply either this
        count or explicit positions with names.
    init_rng : numpy.random.Generator, optional
        Caller-owned generator required for automatic placement. Independent
        of the emcee sampler seed.
    init_overrides : mapping of str to mapping, optional
        Initialization-only Gaussian mu and sigma for exact canonical free
        names in the layout's physical units. Other coordinates follow their priors.
    init_max_attempts : int, optional
        Total candidate draw budget for automatic placement. Defaults to 100
        times nwalkers and must be at least nwalkers.
    seed : int, optional
        New-run sampler seed in NumPy RandomState's range. A restart always
        uses the last committed HDF5 random state.
    mode : {'scalar', 'blobs'}, optional
        Posterior mode. Blob fields are log_likelihood and log_prior.
    moves : emcee move or sequence, optional
        emcee move or move schedule. Default is StretchMove. Supply the same
        settings for a continued run. Move adaptation is outside this interface.
    workers : int, optional
        Zero selects serial evaluation. A positive value selects R25 spawn.
    startup_timeout, batch_timeout : float or None, optional
        Spawn worker readiness deadline and optional deadline per mapped
        batch, respectively, in seconds.
    run_name : str, optional
        HDF5 group name.
    restart : bool, optional
        Read the last committed step and validate metadata before resuming.
    progress : bool, optional
        Show the emcee progress bar in the parent.

    Returns
    -------
    emcee.State
        Last committed coordinates, log posterior, optional blobs and RNG state.

    Raises
    ------
    ValueError
        If options, positions, priors, posterior or persisted state are
        incompatible with this exploration.
    FileExistsError
        If a new run would replace either output file.
    TimeoutError
        If a spawn batch exceeds the supplied deadline. Evaluation exceptions
        also propagate and the R25 context cleans up its workers.

    Notes
    -----
    Call from a guarded entry point when using spawn. The parent generates
    and scores any automatic initial ensemble before spawning workers or
    creating output. HDF5 I/O and sampler state stay in the parent. Use one
    exclusive writer per file and the same qualified environment on restart.
    """
    if isinstance(nsteps, bool) or not isinstance(nsteps, Integral) or nsteps < 1:
        raise ValueError("nsteps must be a positive integer.")
    if isinstance(workers, bool) or not isinstance(workers, Integral) or workers < 0:
        raise ValueError("workers must be a nonnegative integer (zero for serial).")
    if mode not in ("scalar", "blobs"):
        raise ValueError("mode must be 'scalar' or 'blobs'.")
    if batch_timeout is not None and (not workers or not isfinite(batch_timeout) or batch_timeout <= 0):
        raise ValueError("batch_timeout requires spawn workers and a positive finite duration.")
    if run_name in ("", ".", "..") or "/" in run_name:
        raise ValueError("run_name must be a single HDF5 group name.")
    auto_options = (nwalkers, init_rng, init_overrides, init_max_attempts)
    if restart:
        if any(value is not None for value in (positions, parameter_names, seed, *auto_options)):
            raise ValueError("A restart takes its positions, parameter order and seed state from the saved run.")
    elif nwalkers is not None:
        if positions is not None or parameter_names is not None:
            raise ValueError("Choose explicit positions and parameter_names or automatic nwalkers and init_rng.")
        if init_rng is None:
            raise ValueError("Automatic walker initialization requires a caller-owned init_rng.")
    elif any(value is not None for value in auto_options):
        raise ValueError("Initialization options require automatic nwalkers and init_rng.")

    path = Path(chain_path)
    sidecar = path.with_name(path.name + ".parameters.json")
    if not restart and (path.exists() or sidecar.exists()):
        raise FileExistsError(f"Configured chain or metadata already exists at {path}.")
    engine = ConfiguredPosterior(spec)
    layout = engine.layout
    backend = HDFBackend(str(path), name=run_name)
    if restart:
        state = _read_restart(backend, sidecar, spec, layout, mode)
        coords = state.coords
        _check_positions(coords, layout, moves)
    else:
        random_state = np.random.RandomState(seed).get_state()
        if nwalkers is not None:
            assert init_rng is not None
            state = initialize_walkers(engine, nwalkers=nwalkers, rng=init_rng, overrides=init_overrides,
                                       max_attempts=init_max_attempts, mode=mode, moves=moves)
            state.random_state = random_state
            coords = state.coords
        else:
            if positions is None or parameter_names is None or tuple(parameter_names) != layout.names:
                raise ValueError(f"Supply positions with parameter_names in canonical order: {layout.names}.")
            coords = positions
            _check_positions(coords, layout, moves)
            invalid_prior = [index for index, theta in enumerate(coords) if not isfinite(engine.log_prior(theta))]
            if invalid_prior:
                raise ValueError(f"Initial prior is nonfinite for walker rows {invalid_prior}.")

    workers_context = (spawn_posterior_pool(spec, workers=workers, mode=mode, startup_timeout=startup_timeout)
                       if workers else nullcontext())
    with workers_context as pool:
        evaluator = evaluate_theta if pool is not None else (engine if mode == "scalar" else engine.with_blobs)
        mapping = _TimedPoolMap(pool, batch_timeout) if batch_timeout is not None else pool
        options = {"moves": moves, "pool": mapping,
                   "blobs_dtype": default_blobs_dtype if mode == "blobs" else None}
        shape = coords.shape
        if not restart and nwalkers is None:
            # Explicit positions still use emcee's actual map and blob parsing.
            preflight = EnsembleSampler(*shape, evaluator, **options)
            log_prob, blobs = preflight.compute_log_prob(coords)
            invalid = np.flatnonzero(~np.isfinite(log_prob))
            if invalid.size:
                raise ValueError(f"Initial posterior is nonfinite for walker rows {invalid.tolist()}.")
            state = State(coords, log_prob=log_prob, blobs=blobs, random_state=random_state, copy=True)
        if not restart:
            _write_backend(path, sidecar, backend, _metadata(spec, layout, mode, shape[0], run_name))
        sampler = EnsembleSampler(*shape, evaluator, backend=backend, **options)
        return explore(sampler, state, int(nsteps), progress=progress)
