"""Measure both solver paths within an isolated RadVel installation.

Use a separate overlay containing a working native RadVel wheel. This is a
solver-only control on the two original WASP-151 RV time grids. It is not a
full-posterior measurement or a comparison between RadVel versions.
"""

import json

import numpy as np
from radvel import kepler

from .benchmark_legacy import batches, timed
from .legacy_reference import HERE, environment, prepare_config
from contextlib import chdir
from pathlib import Path
from tempfile import TemporaryDirectory


def main() -> None:
    """Compare native and NumPy RV values in km/s and report warm timings.

    Period and amplitude come from the R01 named point. The test uses its
    eccentricity magnitude and a fixed argument of periastron in radians.
    It uses the epoch numerically as a test periastron time. Each solver
    receives the same (36,) float64 day values and orbital elements.
    """
    if not kepler.cext:
        raise RuntimeError("The isolated RadVel build has no importable compiled solver")
    fixture = json.loads((HERE / "reference_inputs.json").read_text())["cases"]["wasp-151"]
    point = fixture["named_vector"]
    selected = {name: digest for name, digest in fixture["data_sha256"].items() if name.startswith("RV_")}
    with TemporaryDirectory(prefix="lisa-r04-radvel-") as directory, chdir(directory):
        scratch = Path(directory).resolve()
        prepare_config("wasp-151", dict(fixture, data_sha256=selected), scratch)
        times = np.concatenate([
            np.loadtxt(scratch / "data" / name, skiprows=1, usecols=0) for name in selected
        ])
    orbit = (point["b_P"], point["b_tic"], np.hypot(point["b_ecosw"], point["b_esinw"]), 0.4, point["b_K"])

    def numpy_rv() -> np.ndarray:
        """Return the NumPy-solver RV array on the fixed time grid."""
        return kepler.rv_drive(times, orbit, use_c_kepler_solver=False)

    def compiled_rv() -> np.ndarray:
        """Return the native-solver RV array on the same grid."""
        return kepler.rv_drive(times, orbit, use_c_kepler_solver=True)

    numpy_values, numpy_first = timed(numpy_rv)
    compiled_values, compiled_first = timed(compiled_rv)
    difference = np.max(np.abs(numpy_values - compiled_values))
    print(json.dumps({
        "environment": environment(), "data_sha256": selected, "rows": times.size, "orbit": orbit,
        "max_abs_difference_km_s": float(difference),
        "agrees_at_model_tolerance": bool(np.allclose(compiled_values, numpy_values, rtol=1e-11, atol=1e-12)),
        "numpy_first_ns": numpy_first, "compiled_first_ns": compiled_first,
        "numpy": batches(numpy_rv, 0.1, 7), "compiled": batches(compiled_rv, 0.1, 7),
    }, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
