"""Source and numerical environment records independent of native model imports."""

from dataclasses import dataclass
from hashlib import sha256
from importlib.metadata import PackageNotFoundError, version
import os
from pathlib import Path
import platform
import subprocess
import sys
import sysconfig

from .. import __version__


@dataclass(frozen=True)
class ScientificSources:
    """Optional source provenance captured by the configured Python entry.

    Configuration text is owned as bytes. Observation source fingerprints
    contain canonical dataset identity, resolved path and SHA-256 digest.
    These inputs are independent of the authoritative resolved records.
    """

    configuration_path: Path
    configuration: bytes
    observations: tuple[tuple[str, str, str | None], ...]


def digest_file(path: Path) -> str:
    """Return a file's SHA-256 digest without loading the complete file."""
    from hashlib import file_digest

    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def software_environment() -> dict:
    """Collect software, platform and continuation compatibility metadata.

    Returns
    -------
    dict
        JSON-compatible version, working-tree, platform and runtime settings.
        The source digest covers Python files under lisa, including local
        edits. It is not a fingerprint of all native libraries or system state.
    """
    import h5py
    import numpy as np
    configurations = {"numpy": np.__config__}
    try:
        from scipy import __config__ as scipy_config
    except ImportError:
        pass
    else:
        configurations["scipy"] = scipy_config
    build_info = {}
    for package_name, config in configurations.items():
        dependencies = getattr(config, "CONFIG", {}).get("Build Dependencies", {})
        build_info[package_name] = {
            library: {key: dependencies[library][key]
                      for key in ("name", "version", "openblas configuration") if key in dependencies[library]}
            for library in ("blas", "lapack") if library in dependencies
        }
    native_runtime = {"hdf5": h5py.version.hdf5_version, "build_dependencies": build_info}
    package = Path(__file__).resolve().parents[1]
    source = sha256()
    for path in sorted(package.rglob("*.py")):
        source.update(path.relative_to(package).as_posix().encode() + b"\0")
        source.update(bytes.fromhex(digest_file(path)))

    def git(*args: str) -> str | None:
        try:
            return subprocess.check_output(
                ["git", "-C", str(package), *args], text=True, stderr=subprocess.DEVNULL,
                timeout=5,
            ).strip()
        except (OSError, subprocess.SubprocessError):
            return None

    dependencies = {}
    for name in ("numpy", "scipy", "batman-package", "emcee", "h5py", "astropy",
                 "pandas", "xarray", "arviz", "matplotlib", "corner"):
        try:
            dependencies[name] = version(name)
        except PackageNotFoundError:
            dependencies[name] = None
    status = git("status", "--porcelain")
    numerical_settings = {
        key: os.environ[key] for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS",
            "BLIS_NUM_THREADS", "NPY_DISABLE_CPU_FEATURES", "MKL_CBWR", "PYTHONHASHSEED")
        if key in os.environ
    }
    return {
        "lisa_version": __version__, "git_revision": git("rev-parse", "HEAD"),
        "git_dirty": None if status is None else bool(status), "source_sha256": source.hexdigest(),
        "python": platform.python_version(), "python_abi": sysconfig.get_config_var("SOABI"),
        "platform": platform.platform(), "architecture": platform.machine(), "byteorder": sys.byteorder,
        "dependencies": dependencies, "numerical_settings": numerical_settings, "native_runtime": native_runtime,
    }
