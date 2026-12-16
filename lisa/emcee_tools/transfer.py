"""Source ensemble selection and scientific coordinate transfer for new runs."""

from collections.abc import Callable, Mapping
from pathlib import Path

from emcee import State
import numpy as np
from numpy.random import Generator

from .configured_initialization import GaussianOverrides, MoveSchedule, _check_positions, _resolve_overrides
from ..posterior.core.configured_posterior import ConfiguredPosterior
from ..posterior.core.run_spec import RunSpec
from ..sampling.run_directory import BLOBS_DTYPE, read_chain, read_run_records
from ..sampling.snapshot import read_snapshot


def _phase_roles(spec: RunSpec) -> dict[str, set[tuple[str, str, str | None, str]]]:
    """Describe the configured parametrization of phase coordinates by identity."""
    canonical = {p.name: p.canonical_name for p in spec.parameters}
    roles: dict[str, set] = {}
    for phase in spec.phases:
        for role in ("amplitude", "width", "phase_offset", "baseline"):
            name = getattr(phase, role)
            if isinstance(name, str):
                definition = (role, phase.family, phase.wave, phase.model)
                roles.setdefault(canonical[name], set()).add(definition)
    return roles


def source_ensemble(engine: ConfiguredPosterior, request: Mapping, destination: Path,
                    nwalkers: int, rng: Generator) -> tuple[np.ndarray | Callable, list[int], list[int], dict]:
    """Select whole stored rows and resolve compatible canonical columns.

    Parameters
    ----------
    engine : ConfiguredPosterior
        New-run scientific model and canonical layout.
    request : mapping
        Source path and method. Posterior samples accept zero-based discard
        and thin settings. A smaller last ensemble can use explicit
        'without_replacement' resampling.
    destination : pathlib.Path
        Reserved run path, which must differ from the source.
    nwalkers : int
        Number of walkers requested for the new exploration.
    rng : numpy.random.Generator
        Parent-owned source and initialization generator.

    Returns
    -------
    tuple
        Source rows or a bounded row reader, destination and source column indices, and selection
        provenance. Matched definitions require the same target, canonical
        name, scientific meaning, unit and phase roles where applicable.
    """
    if not isinstance(request, Mapping) or request.keys() - {"run", "method", "discard", "thin", "resample"}:
        raise ValueError("Invalid initialization source options.")
    if "run" not in request:
        raise ValueError("Initialization from a previous exploration requires its run path.")
    source = Path(request["run"]).expanduser().absolute()
    if source.resolve() == destination.resolve():
        raise ValueError("An exploration cannot overwrite its initialization source.")
    method = request.get("method", "posterior_samples")
    discard, thin = request.get("discard", 0), request.get("thin", 1)
    resample = request.get("resample")
    manifest, record, _ = read_run_records(source)
    previous = read_snapshot(source, manifest=manifest)
    if previous.object_name != engine.spec.object_name:
        raise ValueError("Cannot transfer coordinates between distinct configured scientific targets.")
    past_roles, roles = _phase_roles(previous), _phase_roles(engine.spec)
    previous_columns = {p["name"]: (index, p) for index, p in enumerate(manifest["science"]["parameters"])}
    destination_slots, source_slots = [], []
    for index, parameter in enumerate(engine.free_parameters):
        if parameter.name in previous_columns:
            slot, metadata = previous_columns[parameter.name]
            if ((parameter.meaning, parameter.unit) != (metadata["meaning"], metadata["unit"])
                    or past_roles.get(parameter.name) != roles.get(parameter.name)):
                raise ValueError(f"Incompatible scientific definition for {parameter.name!r}.")
            source_slots.append(slot)
            destination_slots.append(index)
    if not source_slots:
        raise ValueError("No compatible canonical free parameters in the source exploration.")

    provenance = {"method": method, "run": str(source), "source_run_id": record["run_id"],
                  "source_scientific_identity": manifest["scientific_identity"],
                  "matched_parameters": [engine.layout.names[i] for i in destination_slots]}
    with read_chain(source, record) as (group, committed):
        if not committed:
            raise ValueError("Initialization source has no committed samples.")
        if method == "posterior_samples":
            if (type(discard) is not int or not 0 <= discard < committed
                    or type(thin) is not int or thin < 1 or resample is not None):
                raise ValueError("Posterior sample selection requires valid discard and thin, without resample.")
            selected_steps = len(range(discard, committed, thin))
            walker_count = record["n_walkers"]

            def rows(size: int) -> np.ndarray:
                """Read only the steps selected for the current candidate batch."""
                selected = rng.integers(selected_steps * walker_count, size=size)
                steps, walkers = np.divmod(selected, walker_count)
                unique, inverse = np.unique(discard + steps * thin, return_inverse=True)
                with read_chain(source, record) as (current, current_length):
                    if current_length < committed:
                        raise ValueError("Initialization source lost previously committed samples.")
                    return current["chain"][unique][inverse, walkers]

            provenance.update(discard=discard, thin=thin)
        elif method == "last_ensemble":
            if "discard" in request or "thin" in request or resample not in (None, "without_replacement"):
                raise ValueError("Select the last ensemble with optional resample='without_replacement'.")
            rows = group["chain"][committed - 1]
            if len(rows) != nwalkers:
                if resample != "without_replacement" or nwalkers > len(rows):
                    raise ValueError("A smaller ensemble needs explicit resample='without_replacement'; "
                                     "use posterior_samples for more walkers.")
                selected = rng.choice(len(rows), nwalkers, replace=False)
                rows = rows[selected]
                provenance.update(resample=resample, source_walkers=selected.tolist())
        else:
            raise ValueError("Initialization method must be 'posterior_samples' or 'last_ensemble'.")
    provenance["source_committed_steps"] = committed
    return rows, destination_slots, source_slots, provenance


def last_ensemble(engine: ConfiguredPosterior, positions: np.ndarray, rng: Generator, *,
                  slots: list[int], source: np.ndarray, overrides: GaussianOverrides | None,
                  moves: MoveSchedule, store_blobs: bool) -> State:
    """Preserve each selected row, replace unmatched coordinates and re-score once."""
    positions[:, slots] = source
    for slot, mu, sigma in _resolve_overrides(engine.layout, overrides):
        positions[:, slot] = rng.normal(mu, sigma, size=len(positions))
    _check_positions(positions, engine.layout, moves)
    if len(np.unique(positions, axis=0)) != len(positions):
        raise ValueError("The transferred ensemble has duplicate walker rows.")
    scores = [engine.with_blobs(theta, strict_native_errors=True) for theta in positions]
    log_prob = np.array([item[0] for item in scores])
    if not np.isfinite(log_prob).all():
        raise ValueError("Last-ensemble transfer produced invalid complete vectors in the new scientific posterior.")
    blobs = np.array([item[1:] for item in scores], dtype=BLOBS_DTYPE) if store_blobs else None
    return State(positions, log_prob=log_prob, blobs=blobs)
