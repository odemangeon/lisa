"""Execute a resolved posterior in one process or in a locally owned spawn pool."""

from collections.abc import Callable, Iterator
from contextlib import contextmanager
from math import isfinite
import multiprocessing as mp
from multiprocessing.pool import Pool
from multiprocessing.queues import Queue
from numbers import Integral
import os
from queue import Empty
import signal
import sys
from threading import current_thread, main_thread
from time import monotonic
from traceback import format_exc
from typing import Literal

from ..posterior.core.configured_posterior import ConfiguredPosterior
from ..posterior.core.parameter_layout import FloatVector, ParameterLayout
from ..posterior.core.run_spec import RunSpec


EvaluationMode = Literal["scalar", "blobs"]
Evaluation = float | tuple[float, float | None, float | None]
Evaluator = Callable[[FloatVector], Evaluation]
_worker_evaluator: Evaluator | None = None


class WorkerInitializationError(RuntimeError):
    """Report a failed or incomplete spawn-pool startup to its owner."""


def check_spawn_launcher() -> None:
    """Preflight the main module when a spawn pool is required.

    Raises
    ------
    RuntimeError
        If the main module lacks __spec__, as can occur on repeated IPython
        %run. An ordinary script has __spec__ set to None and is valid.
    """
    if not hasattr(sys.modules.get("__main__"), "__spec__"):
        raise RuntimeError(
            "Cannot start spawn multiprocessing because __main__.__spec__ is missing. "
            "Put the exploration or resume call inside an if __name__ == '__main__' guard "
            "and launch the script in a fresh interpreter with python script.py. "
            "From IPython, import sys and use !{sys.executable} script.py instead of %run."
        )


def build_serial_evaluator(spec: RunSpec, *, mode: EvaluationMode = "scalar") -> Evaluator:
    """Construct and bind a serial scientific evaluator from resolved inputs.

    Parameters
    ----------
    spec : RunSpec
        Validated scientific settings and owned observations resolved in the
        parent. This call also supports parent-side construction validation.
    mode : {'scalar', 'blobs'}, optional
        Select the return signature once when building the evaluator.

    Returns
    -------
    callable
        Accepts a float64 vector of shape (n_free,) in the canonical
        ParameterLayout order and physical units specified by the records.
        Returns the natural-log posterior, or (posterior, likelihood, prior).
        Results and scientific rejection follow ConfiguredPosterior.

    Raises
    ------
    ValueError
        If the mode or resolved inputs are unsupported.
    ImportError
        If a selected scientific implementation is unavailable.

    Notes
    -----
    Each evaluator owns its native state. Call it sequentially. This path
    involves no process communication or serialization.
    """
    if mode not in ("scalar", "blobs"):
        raise ValueError(f"Unknown posterior mode {mode!r}. Expected 'scalar' or 'blobs'.")
    engine = ConfiguredPosterior(spec)
    return engine if mode == "scalar" else engine.with_blobs


def _initialize_worker(spec: RunSpec, mode: EvaluationMode, status: Queue) -> None:
    """Build a process-local evaluator and send one readiness or error message.

    Parameters
    ----------
    spec : RunSpec
        Resolved inputs received once during local process startup.
    mode : {'scalar', 'blobs'}
        Fixed evaluation signature.
    status : multiprocessing.queues.Queue
        Startup channel to the parent. Success carries ordered parameter
        records. Failure carries a traceback and the worker PID.
    """
    global _worker_evaluator
    _worker_evaluator = None
    try:
        # The parent handles Ctrl-C and owns termination of its children.
        signal.signal(signal.SIGINT, signal.SIG_IGN)
        engine = ConfiguredPosterior(spec)
        evaluator = engine if mode == "scalar" else engine.with_blobs
    except BaseException:
        # Let the parent tear down the pool. Raising from a Pool initializer
        # makes the pool replace the failed worker, potentially indefinitely.
        status.put((os.getpid(), None, format_exc()))
    else:
        _worker_evaluator = evaluator
        status.put((os.getpid(), engine.free_parameters, None))


def evaluate_theta(theta: FloatVector) -> Evaluation:
    """Evaluate one canonical float64 vector using the current worker's engine.

    Parameters
    ----------
    theta : ndarray, shape (n_free,)
        Float64 coordinates in the initialized layout order and physical units.

    Returns
    -------
    float or tuple
        Natural-log scalar or blob result in the preconfigured mode.

    Raises
    ------
    RuntimeError
        If called outside an initialized LISA worker.
    ValueError
        If the scientific evaluator rejects the input shape or dtype.
    Exception
        Unexpected evaluation errors propagate through the pool to the owner.
    """
    if _worker_evaluator is None:
        raise RuntimeError("The LISA posterior worker has no initialized evaluator.")
    return _worker_evaluator(theta)


@contextmanager
def spawn_posterior_pool(
    spec: RunSpec,
    *,
    workers: int,
    mode: EvaluationMode = "scalar",
    startup_timeout: float = 60.0,
) -> Iterator[Pool]:
    """Own a ready local spawn pool and clean up its workers on context exit.

    Parameters
    ----------
    spec : RunSpec
        Parent-resolved, standard-picklable scientific inputs. Validate
        scientific construction in the parent with build_serial_evaluator
        when an early preflight is needed.
    workers : int
        Positive process count.
    mode : {'scalar', 'blobs'}, optional
        Return signature bound during initialization.
    startup_timeout : float, optional
        Seconds allowed for the pool to report all worker initializations.

    Yields
    ------
    multiprocessing.pool.Pool
        Pool with worker-local evaluators. Use map(evaluate_theta, vectors)
        for ordered results. Let errors leave the context to trigger
        termination.

    Raises
    ------
    ValueError
        If the process count, mode, timeout or parent layout is invalid.
    RuntimeError
        If the launcher lacks the main module attribute required by spawn.
    WorkerInitializationError
        If a worker reports failure, publishes different free-parameter
        metadata or readiness exceeds the configured deadline.

    Notes
    -----
    Use a guarded entry point and set numerical-library thread limits
    before imports. The parent closes and joins on success and terminates
    and joins on exceptions, including KeyboardInterrupt. With Python's
    default SIGINT handler in the main thread, Ctrl-C during Pool construction
    is deferred until the parent can terminate and join the new pool. A caller
    using custom signal handling owns its interrupt policy. The startup timeout
    is distinct from any map deadline. For a watchdog on a batch, use
    map_async(...).get(timeout=...) and let a timeout exit this context.
    RunSpec transfers at process startup. A task carries a vector or chunk
    of vectors and the standard Pool dispatch fields.
    """
    if isinstance(workers, bool) or not isinstance(workers, Integral) or workers < 1:
        raise ValueError("workers must be a positive integer.")
    if mode not in ("scalar", "blobs"):
        raise ValueError(f"Unknown posterior mode {mode!r}. Expected 'scalar' or 'blobs'.")
    if not isfinite(startup_timeout) or startup_timeout <= 0:
        raise ValueError("startup_timeout must be positive and finite.")
    check_spawn_launcher()
    expected = ParameterLayout(spec.parameters).free_parameters
    context = mp.get_context("spawn")
    deadline = monotonic() + startup_timeout
    status = context.Queue()
    pool = None
    interrupted = False

    def defer_interrupt(signum: int, frame: object) -> None:
        """Record default Ctrl-C until Pool returns ownership of its workers."""
        nonlocal interrupted
        interrupted = True

    defer_sigint = (current_thread() is main_thread()
                   and signal.getsignal(signal.SIGINT) is signal.default_int_handler)
    try:
        # Pool cleans up ordinary constructor errors, but an interrupt can
        # escape before the caller obtains the pool and can terminate it.
        if defer_sigint:
            signal.signal(signal.SIGINT, defer_interrupt)
        try:
            pool = context.Pool(int(workers), initializer=_initialize_worker, initargs=(spec, mode, status))
        finally:
            if defer_sigint:
                signal.signal(signal.SIGINT, signal.default_int_handler)
        if interrupted:
            raise KeyboardInterrupt
        ready = set()
        while len(ready) < workers:
            try:
                pid, metadata, traceback = status.get(timeout=max(0.0, deadline - monotonic()))
            except Empty as exc:
                raise WorkerInitializationError(
                    f"Only {len(ready)}/{workers} LISA workers initialized within {startup_timeout:g} s."
                ) from exc
            if traceback is not None:
                raise WorkerInitializationError(f"LISA worker {pid} failed to initialize:\n{traceback}")
            if metadata != expected:
                raise WorkerInitializationError(f"LISA worker {pid} reported a different parameter layout.")
            ready.add(pid)
        yield pool
        pool.close()
        pool.join()
    except BaseException:
        if pool is not None:
            pool.terminate()
            pool.join()
        raise
    finally:
        status.close()
        status.join_thread()
