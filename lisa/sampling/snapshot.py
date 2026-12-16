"""Version 1 configured scientific snapshots with JSON records and NPZ columns.

JSON field names follow the resolved RunSpec records. Sequences preserve
scientific order. Each array descriptor binds an archive member, dtype,
shape and SHA-256 of C-order bytes. The scientific digest binds the schema,
the full resolved record and the explicit sampled parameter layout.
"""

from dataclasses import fields, is_dataclass
from functools import lru_cache
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
from types import UnionType
from typing import Literal, get_args, get_origin, get_type_hints
from zipfile import BadZipFile

import numpy as np
from numpy.typing import NDArray

from ..posterior.core.parameter_layout import ParameterLayout
from ..posterior.core.run_spec import ObservationColumn, RunSpec
from .provenance import ScientificSources, digest_file


SCIENTIFIC_SCHEMA = "lisa.configured-science/1"


def canonical_json(record: object) -> bytes:
    """Encode a finite JSON record for portable SHA-256 hashing."""
    return json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def write_json(path: Path, record: object) -> None:
    """Write a new finite JSON record, requiring the destination to be absent."""
    encoded = json.dumps(record, indent=2, allow_nan=False)
    with path.open("x", encoding="utf-8") as stream:
        stream.write(encoded + "\n")


def read_json(path: Path) -> dict:
    """Read an unambiguous JSON object or raise ValueError on invalid input."""
    def object_pairs(items: list[tuple[str, object]]) -> dict:
        record = dict(items)
        if len(record) != len(items):
            raise ValueError("JSON object contains duplicate fields.")
        return record

    try:
        record = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=object_pairs)
        if not isinstance(record, dict):
            raise ValueError("Expected a JSON object.")
        canonical_json(record)
        return record
    except (OSError, ValueError) as exc:
        raise ValueError(f"Invalid record {path}: {exc}") from exc


def _layout_record(spec: RunSpec) -> list[dict[str, str]]:
    """Describe independent coordinates in the same order used for scoring."""
    return [{"name": p.name, "meaning": p.meaning, "unit": p.unit}
            for p in ParameterLayout(spec.parameters).free_parameters]


def _encode(value: object, arrays: dict[str, NDArray]) -> object:
    """Project the resolved immutable record and register ordered NPZ columns."""
    if isinstance(value, ObservationColumn):
        array = value.values
        key = f"column_{len(arrays):05d}"
        arrays[key] = array
        return {"name": value.name, "array": key, "dtype": array.dtype.str, "shape": list(array.shape),
                "sha256": sha256(array.tobytes()).hexdigest()}
    if is_dataclass(value):
        return {field.name: _encode(getattr(value, field.name), arrays) for field in fields(value)}
    if isinstance(value, tuple):
        return [_encode(item, arrays) for item in value]
    if value is None or type(value) in (str, bool, int, float):
        return value
    raise TypeError(f"Unsupported resolved scientific value {type(value).__name__}.")


@lru_cache(maxsize=None)
def _field_types(cls: type) -> dict:
    """Cache trusted schema annotations, independent of stored input."""
    return get_type_hints(cls)


def _decode(value: object, kind: type, arrays: dict[str, NDArray], location: str) -> object:
    """Decode and type-check one version 1 field against the trusted schema."""
    origin = get_origin(kind)
    if kind is ObservationColumn:
        if isinstance(value, dict) and value.keys() == {"name", "array", "dtype", "shape", "sha256"}:
            key = value["array"]
            if isinstance(key, str) and key in arrays and isinstance(value["name"], str):
                array = arrays.pop(key)
                if (array.dtype.str == value["dtype"] and list(array.shape) == value["shape"]
                        and sha256(array.tobytes()).hexdigest() == value["sha256"]):
                    return ObservationColumn(value["name"], array)
    elif is_dataclass(kind):
        hints = _field_types(kind)
        if isinstance(value, dict) and value.keys() == hints.keys():
            return kind(**{key: _decode(value[key], hint, arrays, f"{location}.{key}")
                           for key, hint in hints.items()})
    elif origin is tuple and isinstance(value, list):
        types = get_args(kind)
        if types[-1] is Ellipsis:
            types = (types[0],) * len(value)
        if len(value) == len(types):
            return tuple(_decode(item, hint, arrays, f"{location}[{i}]")
                         for i, (item, hint) in enumerate(zip(value, types, strict=True)))
    elif origin is UnionType:
        # The schema's unions are scalars or disjoint tuple/scalar forms.
        for option in get_args(kind):
            try:
                return _decode(value, option, arrays, location)
            except ValueError:
                continue
    elif origin is Literal:
        if value in get_args(kind):
            return value
    elif type(value) is kind or (kind is float and type(value) is int):
        if type(value) is not float or isfinite(value):
            return value
    raise ValueError(f"Invalid resolved scientific field {location}.")


def write_snapshot(directory: Path, spec: RunSpec, *, sources: ScientificSources | None = None,
                   script: Path | None = None) -> dict:
    """Write an immutable configured snapshot in an unpublished directory.

    Parameters
    ----------
    directory : pathlib.Path
        Existing staging directory owned by the caller.
    spec : RunSpec
        Complete resolved science and immutable observation columns.
    sources : ScientificSources or None, optional
        Source bytes and observation input fingerprints, when available.
    script : pathlib.Path or None, optional
        Explicit exploration script to copy for human-readable provenance.

    Returns
    -------
    dict
        Scientific manifest including authoritative identity and layout.

    Notes
    -----
    The caller owns staging, publication and cleanup if a write fails.
    """
    arrays: dict[str, NDArray] = {}
    science = {"schema": SCIENTIFIC_SCHEMA, "spec": _encode(spec, arrays),
               "parameters": _layout_record(spec)}
    archive = directory / "observations.npz"
    with archive.open("xb") as stream:
        np.savez_compressed(stream, **arrays)
    manifest = {"science": science, "scientific_identity": sha256(canonical_json(science)).hexdigest(),
                "observations_sha256": digest_file(archive)}
    if sources is not None or script is not None:
        source_dir = directory / "source"
        source_dir.mkdir()
        record: dict = {}
        if sources is not None:
            (source_dir / "configuration.py").write_bytes(sources.configuration)
            record["configuration"] = {"path": str(sources.configuration_path),
                                       "sha256": sha256(sources.configuration).hexdigest()}
            record["observations"] = [{"dataset": name, "path": path, "sha256": digest}
                                      for name, path, digest in sources.observations]
        if script is not None:
            content = script.read_bytes()
            (source_dir / "exploration.py").write_bytes(content)
            record["script"] = {"path": str(script.resolve()), "sha256": sha256(content).hexdigest()}
        write_json(source_dir / "provenance.json", record)
    write_json(directory / "manifest.json", manifest)
    return manifest


def read_manifest(directory: Path) -> dict:
    """Validate metadata and scientific identity without opening observation data."""
    manifest = read_json(directory / "manifest.json")
    if manifest.keys() != {"science", "scientific_identity", "observations_sha256"}:
        raise ValueError("Invalid scientific manifest fields.")
    science = manifest["science"]
    if not isinstance(science, dict) or science.get("schema") != SCIENTIFIC_SCHEMA:
        raise ValueError("Unsupported configured scientific snapshot schema.")
    if science.keys() != {"schema", "spec", "parameters"}:
        raise ValueError("Invalid scientific snapshot fields.")
    if sha256(canonical_json(science)).hexdigest() != manifest["scientific_identity"]:
        raise ValueError("Scientific identity mismatch in manifest.")
    return manifest


def read_snapshot(directory: str | Path, *, manifest: dict | None = None) -> RunSpec:
    """Reconstruct verified resolved science without interpreting source scripts.

    Parameters
    ----------
    directory : str or pathlib.Path
        Scientific snapshot directory.
    manifest : dict or None, optional
        Manifest previously verified by the caller, for a pinned snapshot.

    Returns
    -------
    RunSpec
        Immutable scientific records independent of the original sources.

    Raises
    ------
    ValueError
        If files, schema, layout, data integrity or field types are invalid.
    """
    directory = Path(directory)
    if manifest is None:
        manifest = read_manifest(directory)
    archive = directory / "observations.npz"
    try:
        if digest_file(archive) != manifest["observations_sha256"]:
            raise ValueError("Embedded observation file integrity check failed.")
        with np.load(archive, allow_pickle=False) as data:
            if len(data.files) != len(set(data.files)):
                raise ValueError("Duplicate observation columns in archive.")
            arrays = {key: data[key] for key in data.files}
        spec = _decode(manifest["science"]["spec"], RunSpec, arrays, "RunSpec")
        if arrays or _layout_record(spec) != manifest["science"]["parameters"]:
            raise ValueError("Unused observation columns or incompatible canonical parameter layout.")
    except (OSError, TypeError, BadZipFile, EOFError) as exc:
        raise ValueError(f"Unreadable scientific snapshot at {directory}: {exc}") from exc
    return spec
