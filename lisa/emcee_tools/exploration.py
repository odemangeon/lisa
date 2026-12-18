"""Parent-owned configured emcee explorations and exact local continuation."""

from collections.abc import Iterator, Mapping
from contextlib import contextmanager, nullcontext
from dataclasses import asdict, dataclass
from hashlib import sha256
from math import isfinite
import os
from pathlib import Path
import socket
import sys
from tempfile import TemporaryDirectory
from time import monotonic
from typing import Literal
from uuid import uuid4

from emcee import EnsembleSampler, State, __version__ as emcee_version
from emcee.backends import HDFBackend
from emcee.moves import Move
import numpy as np

from .configured_exploration import _TimedPoolMap
from .configured_initialization import GaussianOverrides, MoveSchedule, initialize_walkers
from .move_settings import decode_moves, encode_moves
from .transfer import last_ensemble, source_ensemble
from ..posterior.core.configured_posterior import ConfiguredPosterior
from ..sampling.convergence import autocorrelation
from ..sampling.execution import check_spawn_launcher, evaluate_theta, spawn_posterior_pool
from ..sampling.provenance import digest_file, software_environment
from ..sampling.run_directory import (
    BLOBS_DTYPE, EXPLORATION_SCHEMA, bind_hdf, defer_interrupt, publish_directory, read_run_records, run_lock,
    safe_name, timestamp, validate_hdf,
)
from ..sampling.snapshot import canonical_json, read_snapshot, write_json, write_snapshot


@dataclass(frozen=True)
class ExplorationResult:
    """Published directory and cumulative committed iteration count."""

    run: Path
    committed_steps: int
    stopping_reason: str


@dataclass(frozen=True)
class Convergence:
    """Optional autocorrelation-based stopping rule in original iterations.

    Checks run at absolute multiples of check_every using samples after discard.
    The chain must span at least min_tau times each estimated integrated time,
    and successive estimates within the session must change by less than
    relative_change. One check alone never triggers convergence.
    """

    check_every: int = 100
    discard: int = 0
    min_tau: float = 50.
    relative_change: float = .01

    def __post_init__(self) -> None:
        _integer(self.check_every, "check_every")
        _integer(self.discard, "discard", minimum=0)
        if not (isfinite(self.min_tau) and self.min_tau > 0
                and isfinite(self.relative_change) and 0 < self.relative_change < 1):
            raise ValueError("Invalid convergence thresholds.")


class _CommittedBackend(HDFBackend):
    """Standard emcee storage with default Ctrl-C deferred during each commit."""

    def save_step(self, state: State, accepted: np.ndarray) -> None:
        """Write one complete saved step before delivering a pending Ctrl-C."""
        with defer_interrupt():
            super().save_step(state, accepted)


def _integer(value: int, name: str, *, minimum: int = 1) -> int:
    """Validate a strict Python integer with an inclusive lower bound."""
    if type(value) is not int or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}.")
    return value


def _workers(request: int | Literal["auto"]) -> int:
    """Resolve local worker processes, reserving one allocated CPU for the parent."""
    if request != "auto":
        return _integer(request, "n_workers", minimum=0)
    affinity = getattr(os, "sched_getaffinity", None)
    if affinity is not None:
        try:
            available = len(affinity(0))
        except OSError:
            available = os.cpu_count() or 1
    else:
        available = os.cpu_count() or 1
    allocation = os.environ.get("SLURM_CPUS_PER_TASK")
    if os.environ.get("SLURM_JOB_ID") or allocation is not None:
        # Without a per-task allocation, a SLURM job cannot assume the node's CPUs.
        try:
            available = min(available, max(1, int(allocation))) if allocation is not None else 1
        except ValueError as exc:
            raise ValueError("Invalid SLURM_CPUS_PER_TASK allocation.") from exc
    return max(0, available - 1)


def _sample_settings(sampler: Mapping | None, sample: Mapping | None) -> tuple[dict, dict]:
    """Accept qualified emcee options and reject controlled or obsolete options."""
    if sampler is not None and (not isinstance(sampler, Mapping) or sampler):
        raise ValueError("B3a controls all active emcee constructor arguments; select moves via moves=.")
    sample = {} if sample is None else sample
    if not isinstance(sample, Mapping) or sample.keys() - {"tune", "progress_kwargs"}:
        raise ValueError("emcee_sample_kwargs accepts tune and progress_kwargs only.")
    tune = sample.get("tune", False)
    progress_options = sample.get("progress_kwargs", {})
    if type(tune) is not bool or not isinstance(progress_options, Mapping):
        raise ValueError("Provide a Boolean tune and a mapping of progress_kwargs.")
    # These settings are passed to tqdm, never to the scientific sampler state.
    if progress_options.keys() - {"desc", "leave", "mininterval", "maxinterval", "ncols", "unit"}:
        raise ValueError("Unsupported emcee progress option.")
    canonical_json(dict(progress_options))
    return {"tune": tune}, dict(progress_options)


def _validate_execution(startup_timeout: float, batch_timeout: float,
                        progress: bool, convergence: Convergence | None) -> None:
    """Reject invalid local execution options before opening a run for writing."""
    if any(not isfinite(value) or value <= 0 for value in (startup_timeout, batch_timeout)):
        raise ValueError("Worker startup and batch timeouts must be positive finite seconds.")
    if type(progress) is not bool or (convergence is not None and not isinstance(convergence, Convergence)):
        raise ValueError("Provide Boolean progress and an optional Convergence rule.")


_MISSING = object()


def _environment_value(value: object, *, bounded: bool = False) -> str:
    """Render a recorded value, distinguishing an absent key from JSON null."""
    if value is _MISSING:
        return "<missing>"
    rendered = canonical_json(value).decode("utf-8")
    if bounded and len(rendered) > 240:
        return f"{rendered[:160]}... ({len(rendered)} characters; truncated) ...{rendered[-40:]}"
    return rendered


def _environment_differences(field: str, saved: object, current: object, *,
                             bounded: bool = False) -> Iterator[str]:
    """Describe unequal JSON fields at their most specific shared mapping level."""
    if saved == current:
        return
    if isinstance(saved, dict) and isinstance(current, dict):
        for key in sorted(saved.keys() | current.keys()):
            yield from _environment_differences(
                f"{field}.{key}", saved.get(key, _MISSING), current.get(key, _MISSING), bounded=bounded,
            )
    else:
        yield (f"  {field} saved={_environment_value(saved, bounded=bounded)} "
               f"current={_environment_value(current, bounded=bounded)}")


def _compatible_environment(saved: dict, current: dict, *, run: Path) -> None:
    """Require the qualified source and numerical environment for exact continuation.

    Parameters
    ----------
    saved, current : dict
        Originating and current JSON-compatible software environment records.
    run : Path
        Directory of the reserved exploration being checked, for diagnostics.

    Raises
    ------
    ValueError
        If any checked field differs, with saved and current values and
        recovery guidance. Native runtime values and detail count are bounded.

    Notes
    -----
    Preserve the existing equality tests, including their treatment of absent
    saved scalar fields via dict.get. The missing-value marker is used only
    for presentation. Git revision and dirty state are informational.
    """
    keys = ("source_sha256", "python", "python_abi", "platform", "architecture", "byteorder",
            "numerical_settings", "native_runtime")
    changed = []
    for key in keys:
        if saved.get(key) != current[key]:
            details = list(_environment_differences(key, saved.get(key, _MISSING), current[key],
                                                    bounded=key == "native_runtime"))
            if key == "native_runtime" and len(details) > 24:
                details = details[:24] + [f"  native_runtime: {len(details) - 24} further differences omitted."]
            changed.extend(details)
    for name in ("numpy", "scipy", "batman-package", "emcee", "h5py", "astropy"):
        if saved.get("dependencies", {}).get(name) != current["dependencies"][name]:
            changed.extend(_environment_differences(f"dependencies.{name}",
                                                    saved.get("dependencies", {}).get(name, _MISSING),
                                                    current["dependencies"][name]))
    if changed:
        context = [
            f"  {key} saved={_environment_value(saved.get(key, _MISSING))} "
            f"current={_environment_value(current.get(key, _MISSING))}"
            for key in ("git_revision", "git_dirty")
        ]
        raise ValueError("\n".join([
            f"Unknown numerical compatibility for exact continuation of {run}.",
            "Mismatched checked fields:", *changed,
            "Git provenance (context only):", *context,
            "No sampling steps were appended.",
            "Inspect environment.json in the run directory and reproduce the saved Python, "
            "platform, dependency versions and native runtime. Set or unset recorded numerical "
            "environment variables before Python imports. For a source digest mismatch, use a "
            "separate checkout with the exact original LISA Python files, including local edits. "
            "Verify the source digest and preserve the original run records.",
        ]))


def _rng_state(values: tuple) -> tuple:
    """Validate the complete serialized MT19937 state before giving it to emcee."""
    if len(values) != 5:
        raise ValueError("Missing or incomplete sampler random state.")
    algorithm, keys, position, has_gauss, cached_gauss = values
    if isinstance(algorithm, (bytes, np.bytes_)):
        algorithm = algorithm.decode("ascii")
    keys = np.asarray(keys)
    if (algorithm != "MT19937" or keys.shape != (624,) or keys.dtype.kind != "u"
            or keys.dtype.itemsize != 4 or not isinstance(position, (int, np.integer))
            or not 0 <= position <= 624 or has_gauss not in (0, 1)
            or not isfinite(cached_gauss)):
        raise ValueError("Invalid stored sampler random state.")
    state = (algorithm, keys, int(position), int(has_gauss), float(cached_gauss))
    np.random.RandomState().set_state(state)
    return state


def _write_initial(path: Path, state: State) -> str:
    """Store the fully evaluated unadvanced ensemble so zero-step runs can resume."""
    algorithm, keys, position, has_gauss, cached_gauss = state.random_state
    arrays = {"coords": state.coords, "log_prob": state.log_prob, "keys": keys,
              "algorithm": algorithm, "position": position, "has_gauss": has_gauss, "cached_gauss": cached_gauss}
    if state.blobs is not None:
        arrays["blobs"] = state.blobs
    with path.open("xb") as stream:
        np.savez(stream, **arrays)
    return digest_file(path)


def _restart_state(run: Path, backend: HDFBackend, record: dict, committed: int) -> State:
    """Load and validate the last committed sample or the original zero-step ensemble."""
    if committed:
        state = backend.get_last_sample()
        state.random_state = _rng_state(tuple(state.random_state or ()))
    else:
        path = run / "initial.npz"
        if digest_file(path) != record.get("initial_sha256"):
            raise ValueError("Initial ensemble integrity check failed.")
        with np.load(path, allow_pickle=False) as data:
            random = _rng_state((data["algorithm"].item(), data["keys"], data["position"].item(),
                                 data["has_gauss"].item(), data["cached_gauss"].item()))
            state = State(data["coords"], log_prob=data["log_prob"], blobs=data.get("blobs"), random_state=random)
    nwalkers, ndim = record["n_walkers"], record["n_dim"]
    if (state.coords.shape != (nwalkers, ndim) or state.coords.dtype != np.dtype("float64")
            or state.log_prob.shape != (nwalkers,) or state.log_prob.dtype != np.dtype("float64")
            or not np.isfinite(state.coords).all() or not np.isfinite(state.log_prob).all()):
        raise ValueError("Invalid saved walker ensemble or log posterior.")
    if ((state.blobs is None) != (not record["store_blobs"])
            or (state.blobs is not None and (state.blobs.shape != (nwalkers,) or state.blobs.dtype != BLOBS_DTYPE))):
        raise ValueError("Invalid saved sampler blob fields.")
    return state


def _check_scores(engine: ConfiguredPosterior, state: State) -> None:
    """Require exact last-ensemble scores and retain the original stored state."""
    scores = [engine.with_blobs(theta, strict_native_errors=True) for theta in state.coords]
    if not np.array_equal(state.log_prob, [score[0] for score in scores]):
        raise ValueError("Stored and reconstructed log posterior differ at the last ensemble.")
    if state.blobs is not None:
        blobs = np.array([score[1:] for score in scores], dtype=BLOBS_DTYPE)
        if not np.array_equal(state.blobs, blobs):
            raise ValueError("Stored and reconstructed likelihood/prior blobs differ at the last ensemble.")


def _history(run: Path, item: dict) -> None:
    """Append one execution event to JSON Lines history and a parent-readable log."""
    with (run / "history.jsonl").open("a", encoding="utf-8") as stream:
        stream.write(canonical_json(item).decode() + "\n")
    with (run / "exploration.log").open("a", encoding="utf-8") as stream:
        stream.write(f"{item['time']} {item['event']} {item.get('stopping_reason', '')} "
                     f"step={item.get('committed_steps')} session={item['session_id']}\n")


@contextmanager
def _session(run: Path, backend: HDFBackend, *, workers: int, environment: dict,
             n_steps: int | None, target_steps: int | None, convergence: Convergence | None,
             overwrite: bool = False, progress: bool = False,
             startup_timeout: float = 60., batch_timeout: float = 300.) -> Iterator[dict]:
    """Record start and stop even on locally catchable interruption or failure."""
    started = monotonic()
    token = uuid4().hex
    _history(run, {"event": "start", "time": timestamp(), "session_id": token,
                   "committed_steps": int(backend.iteration), "n_steps": n_steps, "target_steps": target_steps,
                   "workers": workers, "host": socket.gethostname(), "pid": os.getpid(),
                   "slurm_job_id": os.getenv("SLURM_JOB_ID"), "environment": environment, "overwrite": overwrite,
                   "progress": progress, "startup_timeout": startup_timeout, "batch_timeout": batch_timeout,
                   "convergence": None if convergence is None else asdict(convergence)})
    status = {"stopping_reason": "requested_steps"}
    try:
        yield status
    except KeyboardInterrupt:
        status["stopping_reason"] = "interrupted"
        raise
    except BaseException as exc:
        status.update(stopping_reason="failed", error_type=type(exc).__name__, error=str(exc))
        raise
    finally:
        try:
            iteration = int(backend.iteration)
        except (OSError, KeyError, ValueError):
            iteration = None
        _history(run, {"event": "end", "time": timestamp(), "session_id": token,
                       "committed_steps": iteration, "elapsed_seconds": monotonic() - started, **status})


def _sample(engine: ConfiguredPosterior, backend: HDFBackend, state: State, *,
            steps: int, moves: list[tuple[Move, float]], pool: object | None,
            batch_timeout: float, tune: bool, progress: bool, progress_kwargs: dict,
            convergence: Convergence | None) -> str:
    """Advance the parent sampler with ordered evaluation and one write per step."""
    mode_blobs = state.blobs is not None
    evaluator = evaluate_theta if pool is not None else engine.with_blobs if mode_blobs else engine
    mapping = _TimedPoolMap(pool, batch_timeout) if pool is not None else None
    sampler = EnsembleSampler(*state.coords.shape, evaluator, moves=moves, pool=mapping,
                              backend=backend, blobs_dtype=BLOBS_DTYPE if mode_blobs else None)
    previous = None
    start = int(backend.iteration)
    for step, _ in enumerate(sampler.sample(state, iterations=steps, tune=tune, progress=progress,
                             progress_kwargs=progress_kwargs, skip_initial_state_check=True), start + 1):
        if convergence is not None and step > convergence.discard and step % convergence.check_every == 0:
            estimate = autocorrelation(backend.get_chain(discard=convergence.discard), tol=convergence.min_tau)
            if estimate.reliable:
                tau = estimate.tau
                if previous is not None and np.all(abs(previous - tau) < convergence.relative_change * tau):
                    return "converged"
                previous = tau
    return "requested_steps"


def _pool(engine: ConfiguredPosterior, workers: int, store_blobs: bool, startup_timeout: float):
    """Select the qualified spawn context or perform evaluations in the parent."""
    if workers:
        return spawn_posterior_pool(engine.spec, workers=workers, mode="blobs" if store_blobs else "scalar",
                                    startup_timeout=startup_timeout)
    return nullcontext()


def explore(
    *, posterior: ConfiguredPosterior, output_folder: str | Path, run_name: str,
    n_steps: int, n_walkers: int | None = None, walkers_per_parameter: int | None = None,
    moves: MoveSchedule | None = None, initialize_from: Mapping | None = None,
    initialization_overrides: GaussianOverrides | None = None, init_max_attempts: int | None = None,
    n_workers: int | Literal["auto"] = 0, store_blobs: bool = True, seed: int | None = None,
    emcee_sampler_kwargs: Mapping | None = None, emcee_sample_kwargs: Mapping | None = None,
    progress: bool = False, convergence: Convergence | None = None, overwrite: bool = False,
    startup_timeout: float = 60., batch_timeout: float = 300., source_script: str | Path | None = None,
) -> ExplorationResult:
    """Start an independent self-contained configured exploration.

    Parameters
    ----------
    posterior : ConfiguredPosterior
        Resolved configured model. The parent owns this evaluator.
    output_folder, run_name : str or pathlib.Path, str
        Output parent and explicit directory name.
    n_steps : int
        Number of iterations to commit unless convergence stops the session.
    n_walkers, walkers_per_parameter : int or None, optional
        Specify only one. Defaults to four walkers per free coordinate.
    moves : emcee move or sequence, optional
        Qualified StretchMove, DEMove or DESnookerMove, optionally weighted.
    initialize_from : mapping or None, optional
        Previous run and selection options. Default draws the configured prior.
    initialization_overrides : mapping or None, optional
        Canonical free identities with Gaussian mu/sigma in their physical units.
    init_max_attempts : int or None, optional
        Bounded candidate budget for prior or joint posterior sample transfer.
    n_workers : int or 'auto', optional
        Zero uses the parent. Auto reserves one allocated CPU for the parent.
    store_blobs : bool, optional
        Save natural log likelihood and prior alongside log posterior.
    seed : int or None, optional
        Reproducible root entropy for separate initialization and sampler streams.
        Generated entropy is recorded when seed is omitted.
    emcee_sampler_kwargs, emcee_sample_kwargs : mapping or None, optional
        Controlled emcee escape hatches. B3a exposes tune and progress_kwargs.
    progress, convergence : bool, Convergence or None, optional
        Execution progress bar and optional autocorrelation stopping rule.
    overwrite : bool, optional
        Replace the explicitly named unlocked managed run after preflight.
    startup_timeout, batch_timeout : float, optional
        Spawn readiness and per-map deadlines in seconds.
    source_script : str or pathlib.Path or None, optional
        Explicit script to retain as provenance. A real main script is detected
        where available.

    Returns
    -------
    ExplorationResult
        Published run directory, committed length and stopping reason.

    Raises
    ------
    ValueError
        If scientific placement or settings are incompatible.
    RuntimeError
        If multiprocessing is requested and the launcher lacks __main__.__spec__.
    FileExistsError
        If the destination is reserved or exists without overwrite permission.
    """
    if not isinstance(posterior, ConfiguredPosterior):
        raise TypeError("explore requires a configured Posterior.")
    steps = _integer(n_steps, "n_steps")
    ndim = len(posterior.layout.names)
    if n_walkers is not None and walkers_per_parameter is not None:
        raise ValueError("Specify n_walkers or walkers_per_parameter, not both.")
    walkers = (_integer(n_walkers, "n_walkers") if n_walkers is not None
               else ndim * (4 if walkers_per_parameter is None else _integer(walkers_per_parameter,
                                                                            "walkers_per_parameter")))
    if not ndim or type(store_blobs) is not bool or type(overwrite) is not bool:
        raise ValueError("Exploration requires free parameters and Boolean store_blobs and overwrite.")
    workers = _workers(n_workers)
    _validate_execution(startup_timeout, batch_timeout, progress, convergence)
    sample_settings, progress_options = _sample_settings(emcee_sampler_kwargs, emcee_sample_kwargs)
    move_records = encode_moves(moves, walkers, ndim)
    schedule = decode_moves(move_records, walkers, ndim)
    if emcee_version != "3.1.6":
        raise ValueError(f"emcee {emcee_version} is outside the qualified move and continuation contract (3.1.6).")
    if workers:
        check_spawn_launcher()
    parent = Path(output_folder).expanduser().resolve()
    parent.mkdir(parents=True, exist_ok=True)
    run = parent / safe_name(run_name)
    mode = "blobs" if store_blobs else "scalar"
    root = np.random.SeedSequence(None if seed is None else _integer(seed, "seed", minimum=0))
    init_seed, sample_seed = root.spawn(2)
    rng = np.random.default_rng(init_seed)
    initialization = {"method": "prior"}
    with run_lock(run, purpose="new exploration"):
        if run.exists():
            if not overwrite:
                raise FileExistsError(run)
            read_run_records(run)
        init_started = monotonic()
        seed_candidates = None
        if initialize_from is not None:
            rows, keep, source, initialization = source_ensemble(posterior, initialize_from, run, walkers, rng)

            def seed_candidates(candidates: np.ndarray) -> None:
                """Transfer complete source rows using a single selection per candidate."""
                candidates[:, keep] = rows(len(candidates))[:, source]

        if initialization["method"] == "last_ensemble":
            if init_max_attempts is not None:
                raise ValueError("Last-ensemble transfer performs a single checked placement per walker.")
            state = last_ensemble(posterior, posterior.prior.sample(rng, walkers), rng, slots=keep,
                                  source=rows[:, source], overrides=initialization_overrides,
                                  moves=schedule, store_blobs=store_blobs)
        else:
            state = initialize_walkers(posterior, nwalkers=walkers, rng=rng, overrides=initialization_overrides,
                                       max_attempts=init_max_attempts, mode=mode, moves=schedule,
                                       seed_candidates=seed_candidates, require_distinct=True)
        if len(np.unique(state.coords, axis=0)) != walkers:
            raise ValueError("The initialized ensemble contains duplicate walker rows.")
        state.random_state = np.random.RandomState(sample_seed.generate_state(4)).get_state()
        initialization.update(seed=int(root.entropy), overrides=initialization_overrides, max_attempts=init_max_attempts)
        init_seconds = monotonic() - init_started

        if source_script is None:
            main_file = getattr(sys.modules["__main__"], "__file__", None)
            script = Path(main_file) if main_file else None
            if script is not None and not script.is_file():
                script = None
        else:
            script = Path(source_script).expanduser()

        with TemporaryDirectory(prefix=f".{run.name}.stage-", dir=parent) as tmp:
            stage = Path(tmp) / "new"
            stage.mkdir()
            stage_started = monotonic()
            manifest = write_snapshot(stage, posterior.spec, sources=posterior.sources, script=script)
            environment = software_environment()
            write_json(stage / "environment.json", environment)
            record = {"schema": EXPLORATION_SCHEMA, "run_id": uuid4().hex,
                      "scientific_identity": manifest["scientific_identity"], "n_walkers": walkers, "n_dim": ndim,
                      "store_blobs": store_blobs, "moves": move_records, "sample_settings": sample_settings,
                      "environment_sha256": sha256(canonical_json(environment)).hexdigest(),
                      "initial_sha256": _write_initial(stage / "initial.npz", state),
                      "initialization": initialization}
            write_json(stage / "exploration.json", record)
            staged_backend = _CommittedBackend(str(stage / "chain.h5"))
            staged_backend.reset(walkers, ndim)
            bind_hdf(stage / "chain.h5", record)
            staged_seconds = monotonic() - stage_started
            pool_started = monotonic()
            with _pool(posterior, workers, store_blobs, startup_timeout) as pool:
                startup_seconds = monotonic() - pool_started
                publish_directory(stage, run, overwrite=overwrite)
                backend = _CommittedBackend(str(run / "chain.h5"))
                with _session(run, backend, workers=workers, environment=environment, n_steps=steps,
                              target_steps=None, convergence=convergence, overwrite=overwrite, progress=progress,
                              startup_timeout=startup_timeout, batch_timeout=batch_timeout) as status:
                    status.update(initialization_seconds=init_seconds, staging_seconds=staged_seconds,
                                  worker_startup_seconds=startup_seconds)
                    status["stopping_reason"] = _sample(posterior, backend, state, steps=steps, moves=schedule,
                                                         pool=pool, batch_timeout=batch_timeout,
                                                         **sample_settings, progress=progress,
                                                         progress_kwargs=progress_options, convergence=convergence)
        return ExplorationResult(run, int(backend.iteration), status["stopping_reason"])


def resume(
    run: str | Path, *, n_steps: int | None = None, target_steps: int | None = None,
    n_workers: int | Literal["auto"] = 0, progress: bool = False, convergence: Convergence | None = None,
    startup_timeout: float = 60., batch_timeout: float = 300., progress_kwargs: Mapping | None = None,
) -> ExplorationResult:
    """Continue the exact committed chain under the qualified numerical environment.

    Parameters
    ----------
    run : str or pathlib.Path
        Existing self-contained exploration directory.
    n_steps, target_steps : int or None, optional
        Supply exactly one. Additional iterations must be positive. An achieved
        target returns without advancing or constructing a scientific model.
    n_workers : int or 'auto', optional
        Local execution workers, with zero selecting serial evaluation.
    progress, convergence : bool, Convergence or None, optional
        Execution progress display and accumulated-chain stopping monitor.
    startup_timeout, batch_timeout : float, optional
        Spawn readiness and per-map deadlines in seconds.
    progress_kwargs : mapping or None, optional
        Qualified emcee progress display settings.

    Returns
    -------
    ExplorationResult
        Run directory, total committed iterations and session outcome.

    Raises
    ------
    ValueError
        If persisted science, sampler state, settings or compatibility fail.
    RuntimeError
        If extension requires multiprocessing and the launcher lacks __main__.__spec__.
    FileExistsError
        If another process has the run reservation.
    """
    if (n_steps is None) == (target_steps is None):
        raise ValueError("Specify exactly one of n_steps and target_steps.")
    if n_steps is not None:
        _integer(n_steps, "n_steps")
    else:
        _integer(target_steps, "target_steps", minimum=0)
    workers = _workers(n_workers)
    _validate_execution(startup_timeout, batch_timeout, progress, convergence)
    _, progress_options = _sample_settings(None, {"progress_kwargs": progress_kwargs or {}})
    path = Path(run).expanduser().absolute()
    with run_lock(path, purpose="continuation"):
        validation_started = monotonic()
        manifest, record, saved_environment = read_run_records(path)
        backend = _CommittedBackend(str(path / "chain.h5"))
        with backend.open() as handle:
            if backend.name not in handle:
                raise ValueError("Missing standard emcee group in chain.h5.")
            committed = validate_hdf(handle[backend.name], record)
        if target_steps is not None and committed >= target_steps:
            return ExplorationResult(path, committed, "target_already_met")
        steps = n_steps if n_steps is not None else target_steps - committed
        environment = software_environment()
        _compatible_environment(saved_environment, environment, run=path)
        if workers:
            check_spawn_launcher()
        moves = decode_moves(record["moves"], record["n_walkers"], record["n_dim"])
        settings, _ = _sample_settings(None, record["sample_settings"])
        if settings != record["sample_settings"]:
            raise ValueError("Invalid saved emcee sampling settings.")
        spec = read_snapshot(path, manifest=manifest)
        state = _restart_state(path, backend, record, committed)
        engine = ConfiguredPosterior(spec)
        _check_scores(engine, state)
        validation_seconds = monotonic() - validation_started
        with _session(path, backend, workers=workers, environment=environment, n_steps=n_steps,
                      target_steps=target_steps, convergence=convergence, progress=progress,
                      startup_timeout=startup_timeout, batch_timeout=batch_timeout) as status:
            status["validation_seconds"] = validation_seconds
            pool_started = monotonic()
            with _pool(engine, workers, record["store_blobs"], startup_timeout) as pool:
                status["worker_startup_seconds"] = monotonic() - pool_started
                status["stopping_reason"] = _sample(engine, backend, state, steps=steps, moves=moves, pool=pool,
                                                     batch_timeout=batch_timeout, **settings, progress=progress,
                                                     progress_kwargs=progress_options, convergence=convergence)
        return ExplorationResult(path, int(backend.iteration), status["stopping_reason"])
