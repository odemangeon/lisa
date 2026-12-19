# Configured photometry example

Edit the paths and sampler settings in [the exploration script](explore_photometry.py), then run it from your configured LISA environment. A repeat invocation brings the existing run to the target length. Change the run name or output parent to start a new trajectory. Leave the guarded main entry point in place for spawn execution.

After exploration or continuation, open [the analysis notebook](analyze_photometry.ipynb) and set `RUN_PATH`. Review the settings at the top, then inspect traces and convergence history before choosing burn-in, thinning, an optional step range and any deliberate original walker IDs. The default retains every walker. Choose display parameters, visits and optional spline operations, and set explicit budgets for corner rows, prior draws, history endpoints and posterior prediction draws. The notebook compares estimators and resolved priors, reconstructs the embedded science, plots the calibrated visits and joint spline diagnostics, computes derived products and saves the pinned selection and figures in a named analysis directory. Choose a new `ANALYSIS_NAME` for each separate analysis or set `OVERWRITE_ANALYSIS=True` deliberately. [The reconstruction guide](../../docs/architecture_refactoring/B3A_RECONSTRUCTION.md) includes numerical array access and reusable plotting examples.

The example uses a current configured photometry model and emcee 3.1.6. The qualified notebook uses NumPy, h5py, SciPy, batman, pandas, Matplotlib, xarray, IPython/Jupyter and optional corner. The numerical analysis API can be used without Matplotlib or corner; ArviZ remains optional for exchange. The notebook skips corner with a visible message if that dependency is absent. See [the complete format and recovery limits](../../docs/architecture_refactoring/B3A.md).

## Launch and continue in a reproducible environment

Activate the Python environment that contains LISA and the qualified numerical libraries. Choose numerical thread settings in the launch shell before starting Python, so the parent and spawn workers inherit them before imports. For a new local run, the following is the one-thread qualification recipe. Edit the repository and configuration directory paths for your installation.

```sh
export LISA_REPO="/absolute/path/to/lisa-dev"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONHASHSEED=77
unset BLIS_NUM_THREADS NPY_DISABLE_CPU_FEATURES MKL_CBWR

cd /absolute/path/to/configuration
cp "$LISA_REPO/examples/configured_emcee/explore_photometry.py" explore_photometry.py
```

Edit the copied exploration script, especially CONFIGURATION, OUTPUT_FOLDER, RUN_NAME, TARGET_STEPS and WORKERS. For example, choose TARGET_STEPS = 100 and WORKERS = 2 for a small parallel exploration. The main guard is already present. Run the edited script in this shell.

```sh
python explore_photometry.py
```

For a separate continuation entry point, use [resume_photometry.py](resume_photometry.py). It reads the stored science, sampler state and evaluated ensemble from the run directory. Supply the cumulative iteration target and the local worker count. An already attained target returns successfully without appending steps.

```sh
python "$LISA_REPO/examples/configured_emcee/resume_photometry.py" \
    explorations/photometry --target-steps 150 --n-workers 2
```

For an existing exploration, reproduce its saved environment instead of assuming the example settings above match. The exact continuation contract checks the LISA Python source digest, Python version and ABI, platform, architecture, byte order, NumPy/SciPy/batman/emcee/h5py/Astropy versions, recorded numerical settings and recorded HDF5/BLAS/LAPACK runtime information. Other version and Git fields provide context. Unset means a key is absent in numerical_settings, whereas JSON null and a string value are distinct entries. Missing saved scalar fields and dependency versions retain the existing null-equivalence rule when the current value is null. A compatibility rejection identifies differing checked fields and saved/current values, including complete source digests and Git context. Large native-runtime values and unusually many differences are abbreviated. The rejection precedes sampling and leaves the run records untouched.

### IPython

Start IPython from the same configured launch shell. Run either guarded script in a separate interpreter using the active IPython environment's Python executable.

```python
import os
import sys
from pathlib import Path

resume_script = Path(os.environ["LISA_REPO"]) / "examples/configured_emcee/resume_photometry.py"
!"{sys.executable}" explore_photometry.py
!"{sys.executable}" "{resume_script}" explorations/photometry --target-steps 150 --n-workers 2
```

In IPython 9.7.0, repeated `%run` of the same script can clear `__main__.__spec__`. Python 3.11 spawn needs this attribute, even when its value is None. A missing attribute now produces a launcher error before a new run is published or a continuation session starts. Launching the guarded script in a fresh interpreter avoids the problem. A serial call or an already satisfied continuation target needs no spawn preflight. The example uses spawn with the original worker strategy.

### Inspect the saved environment

The self-contained run directory contains the originating environment. If source provenance was available, it also records the original configuration and observation paths and digests, and the exploration script. Inspect these files without modifying them.

```sh
RUN=explorations/photometry
python -m json.tool "$RUN/environment.json"
if [ -f "$RUN/source/provenance.json" ]; then
    python -m json.tool "$RUN/source/provenance.json"
fi
```

In the same launch shell, inspect the environment that a fresh continuation process captures before scientific reconstruction. Check the actual installed LISA path as well.

```sh
python - <<'PY'
import json
import lisa
from lisa.sampling.provenance import software_environment

print("LISA source:", lisa.__file__)
print(json.dumps(software_environment(), indent=2))
PY
```

RadVel 1.5.1 sets OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to "1" unconditionally at import. Importing `from lisa import Posterior` can reach the legacy RadVel module even for photometry. A minimal continuation script may capture its environment before that import. Explicit launch-shell settings avoid this import-dependent mismatch. NUMEXPR_NUM_THREADS is part of the example thread policy. It is absent from the existing continuation comparison keys.

The saved values record process environment variables and selected build/runtime library information. Already initialized libraries may use different actual thread counts, and spawn workers initialize their own numerical libraries. If the optional threadpoolctl package is available, inspect its supported native pools after importing the scientific stack (and, when investigating a real workload, after the relevant models are initialized).

```sh
python - <<'PY'
try:
    from threadpoolctl import threadpool_info
except ImportError:
    print("Optional threadpoolctl is unavailable in this environment.")
else:
    from lisa import Posterior
    print(threadpool_info())
PY
```

This optional inspection describes that process at that moment. It does not change the recorded compatibility fields or qualify the worker pools.

### Recover from a source digest mismatch

Use the saved Git revision as a starting point for recovering the exact originating LISA Python files. The digest includes the relative paths and contents of all Python files under the installed lisa package. A matching revision alone may be insufficient because the original run could include local edits. Git dirty state can also reflect unrelated files, so it is informational.

Recover the matching source in a separate checkout with the original interpreter and libraries. For a clean archived revision, a detached worktree is one option.

```sh
# Replace these paths with the saved revision and a new checkout directory.
git -C "$LISA_REPO" worktree add --detach /absolute/path/to/lisa-original SAVED_GIT_REVISION
export PYTHONPATH="/absolute/path/to/lisa-original${PYTHONPATH:+:$PYTHONPATH}"
```

Restore any original local Python edits in the separate checkout. Repeat the environment inspection above to verify the imported source path, full source digest, numerical settings and checked dependencies/runtime. Then use the guarded continuation script with the original run path and saved environment. Preserve the existing run directory and provenance records. The exact state and last-ensemble rescoring checks still apply.

Statistical reading remains available independently through `lisa.analysis.open_run` and the existing notebook, even when the current LISA source is incompatible with exact continuation. A new exploration using a changed scientific source can be started separately with a new run name and the supported initialization interface.

## Convergence progress

For analysis between continuation sessions, reread the committed selection and use the explicit per-parameter diagnostic and cumulative prefix history. The [convergence guide](../../docs/architecture_refactoring/B3A_CONVERGENCE.md) contains numerical examples, original step coordinates, qualification reasons and interval conventions.

## Explicit walker selection

For a deliberate analysis sensitivity comparison, use [original walker IDs and replayable selection provenance](../../docs/architecture_refactoring/B3A_WALKERS.md) with the existing get_posterior interface. All walkers remain the default; the same pinned step range and thinning can be replayed with the selected subset or with every walker.
