# B3a reproducible exploration and analysis

B2a is accepted at scientific checkpoint `2f4d3a4` and documentation checkpoint `07ec212`. The owner accepted and closed B3a.1–B3a.5 and accepted the investigation conclusions on 2026-12-18 within the documented configured scope. The legacy backend remains the default. The current two-season WASP-76 b configuration, observations and historical scripts and notebook remain archival inputs to qualification.

## Implementation stages

| Stage | Contract and local gate |
| --- | --- |
| B3a.1 | Schema-versioned JSON resolves the complete configured RunSpec. NPZ stores all ordered numerical and text columns without pickle. Field validation, array descriptors and content hashes establish scientific identity and integrity. Software and source provenance are separate. Verify reconstruction and scores without access to input files. |
| B3a.2 | A guarded script calls `explore` to create a self-contained directory. `resume` appends steps or reaches an idempotent target. Parent owns HDF and a run lock. Spawn workers build from the same immutable records. Qualify supported moves, stored state, numerical compatibility, safe overwrite, interruptions, and exact split versus uninterrupted runs. |
| B3a.3 | Read committed statistical samples with step/walker coordinates and named metadata, without building a scientific evaluator. Support explicit selection, exchange formats, autocorrelation checks, marginal and joint estimators, and scientifically re-evaluated comparison. |
| B3a.4 | Reuse configured photometry, inverse calibration, ordered shared fits and orbital conversions. Qualify observed and user-supplied grids, component batch retention, deterministic model bands, and numerical selection of actual joint samples. |
| B3a.5 | Add editable examples, named reproducible analysis export, production-config controls and timings. Preserve the dual-pandas suites, corrected R15b and archived references. |

B3b now meets its B3a acceptance prerequisite and still requires separate authorization. B3b must qualify the Linux/Deucalion environment, scheduler allocation and termination, shared/scratch filesystem and recovery, and resource limits before production sampling. Full release also requires the completed analysis workflow.

## Historical workflow

The exploration driver provided weighted moves, tuning, file-backed chains, worker selection and initialization from Gaussian approximations to fitted marginals. Preserve weighted moves and tuning for qualified move types and replace the independent marginal approximations with joint chain transfer. Per-walker minimization is deferred. The old notebook exposed log-posterior traces, explicit burn-in/thinning, autocorrelation, named arrays, trace/marginal/corner displays, ETIs/HDIs and fitted tables including a narrow-HDI mean. Retain these through statistical arrays, summaries and established plotting libraries. Use explicit circular domains for angular summaries. Walker-based Rhat has no convergence decision role. The old secondary-parameter hooks delegated to physical conversions and arbitrary Python functions, with independent Gaussian stellar draws in the notebook. Reuse qualified model conventions and let the caller supply and document aligned external samples.

## Configuration folders and outputs

For `Posterior.from_config(..., backend="configured")`, you can omit `run_folder`. An existing declaration may still be `None` or name an existing directory. Both backends accept strings and `os.PathLike` values such as `pathlib.Path` for both folders. The reader converts path-like values to filesystem strings after Python execution. Relative paths still use the caller's working directory. Configured `data_folder` retains home expansion, the special value `"default"` (including a path whose filesystem spelling is `default`), directory checks and absolute resolution. The loader leaves `run_folder` spelling unchanged. Neither folder is a RunSpec field. Copied configuration and input paths can appear in provenance.

Use `explore(output_folder=..., run_name=..., ...)` to select the run directory. Resume and analysis take the chosen run directly. Named exports and plots use their own destinations. A Python configuration that itself reads `run_folder` still needs to define it before use.

The legacy authoring hook still requires the declaration and writes `run_folder = None` in its template. Posterior shares a RunFolder with its model, instrument-category and noise objects. Its file lookup tries the supplied path first and then the folder. The historical parameter-file chooser uses that lookup. Legacy exploration, analysis and plotting scripts independently call `get_def_output_folders`, typically with the working directory or no arguments. Only the helper's own `run_folder` argument selects the parent of `outputs/`. Its alternative `output_folder` selects the output tree directly.

## Format and exact continuation

Each directory has `manifest.json` (schema `lisa.configured-science/1`), `observations.npz`, `exploration.json` (schema `lisa.emcee-exploration/1`), `environment.json`, `initial.npz`, and `chain.h5`. The latter uses emcee's standard `mcmc` group, float64 (iteration, walker, parameter) coordinates, natural log posterior, and optional structured float64 likelihood and prior blobs. The manifest binds resolved scientific settings and the ordered layout by canonical JSON SHA-256. Descriptors bind ordered arrays, dtype and bytes. A separate checksum covers the archive. HDF attributes bind immutable exploration settings including scientific and run identities, move weights, initialization and the originating environment. JSON Lines start/end events record execution settings, timings and stopping reasons. The copied configuration, exploration script and source file fingerprints under `source/` document provenance when available. `source_script=` identifies source explicitly for notebooks, wrappers and other entry points where `__main__` is insufficient.

The high-level entry supports StretchMove, DEMove and DESnookerMove in emcee 3.1.6. In that version each uses the inherited no-op `Move.tune`, and DEMove reconstructs its dimension-dependent `g0` on each proposal. This qualifies weighted mixtures and `tune=True` without storing adaptive state. The file commits every sampler iteration. emcee constructor options are controlled by LISA. The sampling escape hatch accepts `tune` and selected progress-bar settings. Low-level configured evaluation remains available for other emcee integrations.

For transfer, match exact canonical free names, meanings and units and check phase bindings within the same target. Aliases follow the new layout, and fixed parameters are not sampled. Unmatched slots use scientific prior draws. Explicit Gaussian overrides apply last. Joint source selection reads bounded batches and preserves row association. Last-ensemble transfer preserves walker order at equal size, or supports explicit smaller selection without replacement. Both evaluate the new complete vectors against the active posterior. Rank deficiency, duplicates and incompatible definitions fail explicitly. A longer source selection can supply a larger newly initialized ensemble. Transfer never appends to the source trajectory.

Continuation presently requires the recorded platform/ABI, relevant dependency versions, numerical settings and LISA Python source digest, along with exact rescoring of the stored last ensemble. It then uses stored scores, blobs and MT19937 state. A run interrupted before its first commit can use its verified evaluated initial ensemble. The recorded environment does not establish full native-library equivalence, and exact last-ensemble rescoring is a local compatibility check rather than a global equivalence proof.

### Launch and compatibility diagnostics

Follow the [reproducible launch and recovery instructions](../../examples/configured_emcee/README.md#launch-and-continue-in-a-reproducible-environment) for guarded exploration and separate continuation scripts, pre-import numerical settings and IPython subprocess execution. B3a-F2 reports all mismatched checked environment fields with saved/current values and run location. Git context is informational. Native-runtime details are bounded. The source and state validation criteria remain those of B3a. Missing main-module spec is detected before spawn-dependent initialization or continuation session recording. An already satisfied target skips both checks.

### Local locking and recovery

A sibling `.<run>.lock/owner.json` records purpose, host, PID and optional scheduler job. Cooperating chain readers and writers use the same local reservation. Immutable metadata can be inspected without opening HDF5. Standard emcee or h5py readers outside this interface must wait for an idle run. For a stale lock, first verify the host and PID, process start time where available, and scheduler job with the appropriate host or scheduler. If owner state is ambiguous, keep the lock. After positively establishing that no writer exists, archive the lock directory outside the reserved path and check the run with the normal reader. Keep a copy of the run before external HDF5 repair. A surviving stage or backup from abrupt termination should be inspected with the same validation before moving it into place.

Ordinary Ctrl-C during a proposal abandons it, and Ctrl-C during a normal HDF commit is deferred to the end of the write. Previously committed rows survive the qualified worker failures. A forced kill, custom signal handler, interrupted HDF5 write, storage failure or parallel filesystem may require separate recovery. B3b owns those qualifications and scheduler-specific termination.

## Statistical conventions

`open_run` pins run identity without constructing its science. Posterior selection is zero-based and half-open, with its first retained step at `discard`. Default thinning is one. The [explicit walker selection and replay guide](B3A_WALKERS.md) describes ordered original IDs, optional rationale, aligned products and selection reproduction after extension. All original walkers remain the default. Random subsampling is a separate operation which draws full joint vectors and returns original step/walker coordinates. Exports keep the natural-log posterior and optional total likelihood and prior aligned. ArviZ's chain axis represents interacting walkers. The conservative aggregate autocorrelation diagnostic uses emcee's walker-averaged autocorrelation and only reports estimates that meet the length requirement. The explicit [per-parameter diagnostic and cumulative prefix history](B3A_CONVERGENCE.md) expose provisional estimates, reasons for unavailable estimates, marginal summary evolution and original step coordinates.

The median is the default point estimate. The narrow marginal HDI mean averages samples in the shortest interval containing the requested empirical mass (3% by default). HDIs and ETIs report absolute bounds independently of the point estimate. The multimodal option estimates a histogram HDR, includes bins tied at its density threshold, and returns separate regions. Supply each periodic domain explicitly. Circular arcs can cross the origin; circular ETIs use a mean-centered branch. The joint HDR mean averages the highest stored-density fraction of joint draws. Stable ties follow step-major order and the selected walker column order. Constructed vectors can leave the fitted support. Comparison records scientific rescoring, differences and an empirical rank within the selected sample. It has no automatic typicality or convergence verdict.

## Scientific arrays

See [Configured scientific analysis and reconstruction](B3A_RECONSTRUCTION.md) for executable statistical plots, flux-frame equations, component keys, joint draws, derived products and named exports. [Spline alignment and diagnostic plots](B3A_SPLINES.md) explains native rows, fit coordinates and shared stages.

`run.predict` exposes the B2a forward mean, component identities, residuals, observations, reported and effective errors, corrected observations and optionally fitted stages from the same joint evaluation. Subset presentation does not alter fit membership. Fitted spline interpolation takes explicit native indicator coordinates within its fitted domain.

`run.predict_astrophysical` binds to the dataset's bandpass and exposure convention on the supplied time grid in days. The two phase exposure modes retain their existing meanings, including averaging the intrinsic-times-visible product in product mode. Intrinsic-only batch selections can skip building transit and visibility models. For individual components use tuples like `("phase_intrinsic", star, planet, model)`, `("phase_visible", star, planet, model)` or `("spline", operation)`. Batch arrays preserve actual joint sample identities. Their deterministic model bands omit observation noise. Representative samples minimize a weighted squared discrepancy on the selected component grid.

Derived orbital outputs use the configured eccentricity angle, density and scaled-axis conversions and expose the dimensionless projected separation at the inferior-conjunction anomaly. External stellar radius or other inputs explicitly carry physical units and source provenance. A vector must supply matching step/walker coordinates. Named Python callables can calculate additional quantities from the supplied inputs.

## End-to-end use and named analyses

The [editable exploration script](../../examples/configured_emcee/explore_photometry.py) and [analysis notebook](../../examples/configured_emcee/analyze_photometry.ipynb) are the normal entry points. The notebook demonstrates pinned selections, walker comparisons, convergence history, both credible interval families, resolved-prior comparisons, corner diagrams, calibrated visits, shared spline diagnostics, phase-folded and arbitrary grids, posterior model bands, representative draws and derived quantities.

A compact entry from Python:

```python
from lisa import Posterior
from lisa.analysis import open_run
from lisa.emcee_tools import explore, resume

model = Posterior.from_config("config_file.py", backend="configured")
result = explore(posterior=model, output_folder="explorations", run_name="photometry",
                 n_steps=100, walkers_per_parameter=4, seed=42)
resume(result.run, target_steps=150)
run = open_run(result.run)
selection = run.get_posterior(discard=50)
summary = selection.summary(estimator="marginal_hdi_mean", estimator_mass=.03)
run.save_analysis("initial", selection, summary=summary)
```

Analysis export records both the committed length at selection and the observed length at export. The half-open selection and ordered original walker IDs reproduce the same samples after extension. The replay_selection interface restores the pinned selection metadata, including the original committed length and optional rationale. Standard exports include marginal and joint estimator tables, derived quantities, optional batch arrays and requested figures. Selection seeds, exact prediction draw IDs, component identities, time grids, external arrays and available callable provenance are retained when those products are supplied. Use the extra settings field to record custom execution, representative-target weights or the source of a callable whose definition is unavailable. The export directory contains no automatic copy of the input chain.

## Qualification boundaries

- Statistical reads need the HDF group and resolved metadata. Loading observations verifies the embedded archive. Scientific predictions use the installed configured models and their native libraries. Exact resume additionally requires the recorded source and local numerical compatibility, and exact rescoring of the stored ensemble.
- The current WASP Python source uses unseeded Monte Carlo draws for two prior definitions. The qualification seeds this existing source externally. Sampler seeds control initialization and emcee separately from Python configuration execution. Reconstructing an existing exploration uses its frozen values.
- B3b remains unqualified. Remaining work includes the Linux/Deucalion environment, scheduler allocation and termination, spawn resource limits and the real HDF/filesystem recovery boundary. The analysis workflow acceptance requirement is met.
- Broad historical chain conversion, arbitrary adaptive moves, per-walker minimization, parallel model predictions, SLURM orchestration and a backend-default change remain outside B3a. The archived legacy scientific settings and exploration files retain their existing purpose.

[Detailed validation and reproduction](VALIDATION.md#b3a-scientific-persistence-and-workflow) · [Issue register](KNOWN_ISSUES.md#b3a-limitations-and-findings)

## Owner review

B3a-F1 was accepted and closed at `4af29f3fd205a89c115a6da5947928f65fe42c33`. KI-42 is resolved. KI-46 was accepted and closed at `a0898f8d347ffd2b3a48fca284e7a5b13a466470`. B3a-F2 was accepted and closed at `03e789d86cc04477883b75c3c1212de97a343065`. KI-43 and KI-44 are resolved within their authorized scope. B3a-F3 was accepted and closed at `4a544eb63ad5a449d4bb517a01aa95b62b9eadf2`. KI-45 is resolved. B3a-F4 is accepted and closed at `22b15d112d5077b3d29eba5dcb81e79b89135116`. B3a-F5 is locally qualified and awaiting owner review. [Validation](VALIDATION.md#b3a-f5-scientific-reconstruction-and-plots).

See the [investigation, runnable examples and approved roadmap](B3A_REVIEW.md). For spline plots use native indicator values with native member corrections. For training diagnostics pair fit coordinates with centered residuals. Sampled posterior and likelihood maxima can be exceeded by a rescored constructed vector. Neither sampled maximum is an optimized solution.
