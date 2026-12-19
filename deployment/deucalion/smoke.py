"""Exercise a single configured EulerCam point and disposable HDF5 on Lustre."""

import importlib.metadata
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
import time


def main(source: Path, work: Path) -> None:
    """Check imports, provenance, affinity, one model point and HDF5 reopening.

    Parameters
    ----------
    source : Path
        Verified deployed source tree.
    work : Path
        Fresh job-specific writable directory on project storage.

    Raises
    ------
    RuntimeError
        If the interpreter, affinity, fixture score or native thread settings
        violate the smoke contract.
    """
    start = time.monotonic()
    affinity = sorted(os.sched_getaffinity(0))
    print("Host", platform.platform(), platform.libc_ver(), "affinity", affinity, flush=True)
    if platform.machine() != "x86_64" or sys.version_info[:3] != (3, 11, 11) or len(affinity) != 1:
        raise RuntimeError("Unexpected Linux interpreter or CPU affinity")

    import h5py
    import numpy as np
    import scipy
    import batman
    import radvel
    import lisa
    from lisa import Posterior
    from lisa.analysis import open_run
    from lisa.emcee_tools import explore, resume
    from lisa.sampling.provenance import software_environment
    from tests.architecture_refactoring.euler_cam import FILES, _prepare_euler_cam, nominal_points
    from threadpoolctl import threadpool_info

    print("Imports seconds", time.monotonic() - start, flush=True)
    if Path(lisa.__file__).resolve().parent != source / "lisa":
        raise RuntimeError("Unexpected LISA source")
    for module in (np, scipy, h5py, batman, radvel):
        if not Path(module.__file__).resolve().is_relative_to(Path(sys.prefix).resolve()):
            raise RuntimeError(f"Unexpected installation location for {module.__name__}")
    for requirement in (source / "deployment/deucalion/requirements.txt").read_text().splitlines():
        if not requirement or requirement.startswith("#"):
            continue
        name, expected = requirement.split("==")
        if importlib.metadata.version(name) != expected:
            raise RuntimeError(f"Unexpected version of {name}")
    print("Public entry points", explore, resume, open_run, flush=True)
    np.show_config()
    scipy.show_config()
    print(h5py.version.info, flush=True)

    fixture = json.loads((source / "tests/architecture_refactoring/reference_inputs.json").read_text())["cases"]["wasp-151"]
    fixture["data_sha256"] = {FILES[0]: fixture["data_sha256"][FILES[0]]}
    scratch = work / "fixture"
    scratch.mkdir()
    config, _ = _prepare_euler_cam("wasp-151", fixture, scratch)
    model = Posterior.from_config(config, backend="configured")
    point = nominal_points()["eccentric"]
    theta = np.array([point[name] for name in model.layout.names])
    scores = np.asarray(model.with_blobs(theta, strict_native_errors=True))
    if scores.shape != (3,) or not np.isfinite(scores).all():
        raise RuntimeError(f"Nonfinite or unexpected configured scores {scores}")
    print("Configured scores", scores.tolist(), flush=True)

    path = work / "smoke.h5"
    with h5py.File(path, "x") as handle:
        handle["theta"] = theta
        handle["scores"] = scores
        handle.flush()
    with h5py.File(path, "r") as handle:
        np.testing.assert_array_equal(handle["theta"][:], theta)
        np.testing.assert_array_equal(handle["scores"][:], scores)

    pools = threadpool_info()
    print("Native pools", json.dumps(pools), flush=True)
    if not pools or any(pool["num_threads"] != 1 for pool in pools):
        raise RuntimeError("Native thread pool inspection failed or exceeded one thread")
    # Retain loaded native objects, including libraries outside threadpoolctl.
    maps = Path("/proc/self/maps").read_text()
    (work / "native-maps.txt").write_text(maps)
    extensions = {Path(module.__file__).resolve() for module in list(sys.modules.values())
                  if getattr(module, "__file__", None) and str(module.__file__).endswith(".so")}
    with (work / "ldd.txt").open("x") as handle:
        for extension in sorted(extensions):
            handle.write(f"\n{extension}\n")
            result = subprocess.run(["ldd", str(extension)], capture_output=True, text=True, timeout=5)
            handle.write(result.stdout + result.stderr)
            if result.returncode or "not found" in result.stdout:
                raise RuntimeError(f"Unresolved native dependencies for {extension}")
    (work / "environment.json").write_text(json.dumps(software_environment(), indent=2))
    versions = sorted((dist.metadata["Name"], dist.version) for dist in importlib.metadata.distributions())
    (work / "versions.json").write_text(json.dumps(versions, indent=2))
    print("Peak RSS KiB", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
          "seconds", time.monotonic() - start, flush=True)
    print("SMOKE PASS", flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(strict=True), Path(sys.argv[2]).resolve(strict=True))
