"""Run-directory ownership and validation for the standard emcee HDF group."""

from collections.abc import Iterator
from contextlib import contextmanager
from datetime import datetime, timezone
from hashlib import sha256
import os
from pathlib import Path
import shutil
import signal
import socket
from threading import current_thread, main_thread
from uuid import uuid4
from warnings import warn

import h5py
import numpy as np

from .snapshot import canonical_json, read_json, read_manifest, write_json


EXPLORATION_SCHEMA = "lisa.emcee-exploration/1"
BLOBS_DTYPE = np.dtype([("log_likelihood", np.float64), ("log_prior", np.float64)])


def timestamp() -> str:
    """Return a UTC ISO-8601 timestamp for execution records."""
    return datetime.now(timezone.utc).isoformat()


def safe_name(name: str) -> str:
    """Validate a single nonhidden directory or artifact name."""
    if (not isinstance(name, str) or not name or name.startswith(".")
            or any(character in name for character in "/\\\0")):
        raise ValueError("A run or artifact name must be a single nonhidden path component.")
    return name


@contextmanager
def defer_interrupt() -> Iterator[None]:
    """Defer default Ctrl-C handling until a short publication or write finishes."""
    enabled = (current_thread() is main_thread()
               and signal.getsignal(signal.SIGINT) is signal.default_int_handler)
    pending = False

    def remember(signum: int, frame: object) -> None:
        nonlocal pending
        pending = True

    if enabled:
        signal.signal(signal.SIGINT, remember)
    try:
        yield
    finally:
        if enabled:
            signal.signal(signal.SIGINT, signal.default_int_handler)
            if pending:
                raise KeyboardInterrupt


def publish_directory(staged: Path, destination: Path, *, overwrite: bool) -> None:
    """Install a complete staged directory under a caller-held reservation.

    Keep any previous directory outside the temporary staging tree until the
    new one is installed. If restoration itself fails, the backup remains
    available for manual recovery.
    """
    backup = None
    with defer_interrupt():
        if destination.exists():
            if not overwrite:
                raise FileExistsError(destination)
            backup = destination.with_name(f".{destination.name}.previous-{uuid4().hex}")
            destination.rename(backup)
        try:
            staged.rename(destination)
        except BaseException:
            if backup is not None:
                backup.rename(destination)
            raise
    if backup is not None:
        try:
            shutil.rmtree(backup)
        except OSError as exc:
            warn(f"Published {destination}. Cleanup of the previous directory at {backup} failed: {exc}",
                 RuntimeWarning, stacklevel=2)


@contextmanager
def run_lock(run: Path, *, purpose: str) -> Iterator[None]:
    """Acquire one cooperating reader/writer reservation beside a run directory.

    Parameters
    ----------
    run : pathlib.Path
        Target run on the local filesystem. The parent must exist.
    purpose : str
        Operation recorded with the owner PID and host.

    Raises
    ------
    FileExistsError
        If another process or a stale lock owns the reservation.
    """
    owner = run.with_name(f".{run.name}.lock")
    owned = False
    try:
        with defer_interrupt():
            try:
                owner.mkdir()
            except FileExistsError as exc:
                raise FileExistsError(
                    f"Run is reserved by {owner}. Check its owner record before recovery."
                ) from exc
            owned = True
            write_json(owner / "owner.json", {"pid": os.getpid(), "host": socket.gethostname(),
                                             "time": timestamp(), "purpose": purpose,
                                             "slurm_job_id": os.getenv("SLURM_JOB_ID")})
        if run.is_symlink():
            raise ValueError(f"Run path may not be a symlink: {run}")
        yield
    finally:
        if owned:
            with defer_interrupt():
                (owner / "owner.json").unlink(missing_ok=True)
                owner.rmdir()


def read_run_records(run: Path) -> tuple[dict, dict, dict]:
    """Read immutable science, sampler settings and originating environment."""
    manifest = read_manifest(run)
    record = read_json(run / "exploration.json")
    environment = read_json(run / "environment.json")
    if record.get("schema") != EXPLORATION_SCHEMA:
        raise ValueError("Unsupported exploration schema.")
    if record.get("scientific_identity") != manifest["scientific_identity"]:
        raise ValueError("Scientific identity differs between run and manifest.")
    if record.get("environment_sha256") != sha256(canonical_json(environment)).hexdigest():
        raise ValueError("Execution environment record integrity check failed.")
    for key in ("n_walkers", "n_dim"):
        if type(record.get(key)) is not int or record[key] < 1:
            raise ValueError(f"Invalid exploration field {key}.")
    parameters = manifest["science"]["parameters"]
    if (not isinstance(parameters, list) or len(parameters) != record["n_dim"]
            or any(not isinstance(p, dict) or p.keys() != {"name", "meaning", "unit"}
                   or any(not isinstance(v, str) or not v for v in p.values()) for p in parameters)
            or len({p["name"] for p in parameters}) != record["n_dim"]):
        raise ValueError("Invalid sampled parameter layout in scientific manifest.")
    if type(record.get("store_blobs")) is not bool:
        raise ValueError("Invalid stored blob setting.")
    return manifest, record, environment


def bind_hdf(path: Path, record: dict) -> None:
    """Bind the initialized standard emcee group to the immutable settings."""
    with h5py.File(path, "r+") as handle:
        handle["mcmc"].attrs["lisa_exploration_sha256"] = sha256(canonical_json(record)).hexdigest()


def validate_hdf(group: h5py.Group, record: dict) -> int:
    """Validate sample storage and return the physical committed iteration count.

    Preallocated trailing rows are expected after interrupted sampling. Chain
    data and acceptance totals are readable only under the run reservation.
    """
    attrs = group.attrs
    if attrs.get("lisa_exploration_sha256") != sha256(canonical_json(record)).hexdigest():
        raise ValueError("HDF5 chain and immutable exploration settings disagree.")
    nwalkers, ndim = record["n_walkers"], record["n_dim"]
    if (attrs.get("nwalkers") != nwalkers or attrs.get("ndim") != ndim
            or not isinstance(attrs.get("iteration"), np.integer) or attrs["iteration"] < 0):
        raise ValueError("Invalid committed iteration count or HDF5 ensemble dimensions.")
    committed = int(attrs["iteration"])
    arrays = {"chain": ((nwalkers, ndim), np.dtype("float64")),
              "log_prob": ((nwalkers,), np.dtype("float64"))}
    has_blobs = bool(attrs.get("has_blobs", False))
    expected_blobs = record["store_blobs"]
    if ((committed and expected_blobs != has_blobs) or (not expected_blobs and has_blobs)
            or ("blobs" in group) != has_blobs):
        raise ValueError("HDF5 blob schema differs from exploration settings.")
    if has_blobs:
        arrays["blobs"] = ((nwalkers,), BLOBS_DTYPE)
    for name, (shape, dtype) in arrays.items():
        data = group.get(name)
        if (not isinstance(data, h5py.Dataset) or data.shape[1:] != shape
                or data.shape[0] < committed or data.dtype != dtype):
            raise ValueError(f"Invalid HDF5 dataset {name!r} for {committed} committed steps.")
    accepted = group.get("accepted")
    if not isinstance(accepted, h5py.Dataset) or accepted.shape != (nwalkers,):
        raise ValueError("Invalid stored acceptance counts.")
    counts = accepted[:]
    if not (np.isfinite(counts).all() and np.all(counts == np.floor(counts))
            and np.all((0 <= counts) & (counts <= committed))):
        raise ValueError("Acceptance counts disagree with committed iteration count.")
    return committed


@contextmanager
def read_chain(run: Path, record: dict) -> Iterator[tuple[h5py.Group, int]]:
    """Read a validated committed chain under a short cooperating reservation."""
    with run_lock(run, purpose="read chain"), h5py.File(run / "chain.h5", "r") as handle:
        if "mcmc" not in handle:
            raise ValueError("Missing standard emcee group in chain.h5.")
        group = handle["mcmc"]
        yield group, validate_hdf(group, record)
