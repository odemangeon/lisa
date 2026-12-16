# Evaluation architecture

D01–D06 are approved. Build configured scientific callables with importable in-package implementations and resolve model selection and parameter bindings at initialization. A serial sampler calls `posterior(theta)` with the free coordinates. Interface names and placement below illustrate the design. [Decision record](DECISIONS.md)

## From Python configuration to scientific construction

Keep the progressive authoring workflow. Dataset selections inform which model and parameter sections LISA generates. Ingest executable Python in the parent and preserve calculations such as reading observations to set prior bounds. Apply existing structural and scientific configuration checks and reuse model/configuration managers to derive requirements. Resolve paths, options, dataset relationships and parameter metadata into a normalized internal representation. Scientific factories consume that representation and perform supported-model construction. Theta-dependent checks, such as geometry constraints, run during evaluation.

Authoring can prompt and generate sections. A complete configuration can enter the noninteractive ingestion path. Resolve any authored Python calculations before initializing workers. Future typed configuration can use this same boundary, including improved reporting for missing, obsolete and inconsistent entries. Typed interfaces, new syntax, a GUI, general adapters and automatic rewrites are separate projects. [Future developments](FUTURE_DEVELOPMENTS.md)

## Build once

| Proposed interface | Responsibilities and existing code to reuse |
| --- | --- |
| `resolve_run(config_path) -> RunSpec` | Adapt the current Python interface and Posterior/Core_Model checks. Resolve paths and computed values in the parent. Copy sections before consuming mutable configuration. Record the ordered dataset records, active models/options, parameters, uncertainty models and matches. A complete resolved spec supports construction without running the config or authoring procedure in a worker. |
| Dataset records | Reuse registered loader classes and names in setup/dataset_inst. Each record supplies its identity, typed observable, native columns/units, read-only values, optional uncertainties, auxiliary columns and metadata. Time, exposure and time reference belong to records that use them. Load/check arrays once and preserve observation order, visit mapping and extra columns. Distinguish scored observables from data needed for matched regressors or joint residual fits. The same record can serve both roles. |
| `ParameterLayout` and component bindings | Resolve canonical identities, ties and freezes using existing containers. Choose deterministic free slots for equivalent resolved configurations within the same implementation, independently of sampler. Use one authoritative layout for ordered metadata (identity, meaning and units), local projections and numeric mappings. Retain naming conventions where practical and document any identity changes. Bind fixed values and transform dependencies. Each scientific callable exposes its own ordered free inputs and uses prebound slots. Compose callables with precomputed projections from the posterior layout. |
| Model factories | Start with in-package mappings keyed by role and existing category string, e.g. (transit, batman) or (GP, QPGeorge). A factory takes resolved options, ordered bindings and relevant records and returns an evaluator with the documented inputs, output shape, units, normalization and mutable-state ownership for that role. Reuse existing category lists/managers while migrating each factory. Missing dependencies fail at build with the selected model name. A new implementation of an existing role needs a factory/registration and contract tests. A new mathematical interaction needs an explicit change to its composer. |
| Configured simulator | An LC, RV or IND composer binds its active evaluators once. It produces predictions with explicit dataset identities and a deterministic output order and can expose named components. Use the actual equations and normalization from [CURRENT_ARCHITECTURE.md](CURRENT_ARCHITECTURE.md). Bind observed-time batman models and independent buffers per configuration/worker when supported. A prediction at a new time grid can require new library state, exposure integration or an explicit time vector. Keep this analysis interface separate from the bound sampling path. |
| Likelihood and residual adjustments | Build independent noise contributions, each with a tuple of scored dataset indices and any additional data it reads. Gaussian grouping initially follows instrument-model identity. Each GP name owns one ordered concatenation, permutation, jitter bindings and selected kernel implementation. Ordered spline/bispline operations upstream of scoring can require mean predictions for multiple groups. Compute the required predictions, run each shared adjustment once on fresh working arrays, then sum independent noise contributions. The group contract is defined by which observations it scores and reads. Kernel and covariance representation belong to the registered implementation, leaving room for S+LEAF and future multi-output groups with observable-specific responses. This preserves a coupled data-dependent calculation even where the final density is a sum. Avoid treating conditional per-dataset diagnostic functions as summands. |
| `log_prior(theta)`, `log_likelihood(theta)`, `posterior(theta)` | Build marginal/joint prior terms from existing distributions, preserving joint-term argument order, frozen arguments, support and current constants. Include each term once. Posterior owns the prior check and existing invalid-value behavior. Bind a scalar or emcee-blob adapter at initialization. Preserve metadata-bearing views required by prior draws, chain readers, per-dataset posteriors when defined, component diagnostics and GP predictions. |
| Sampling boundary | Expose log likelihood independently of prior or posterior. Keep prior definitions authoritative for log density, draws and future unit-cube transforms for marginal, joint and conditional distributions. Preserve and document the normalization conventions relevant to evidence. Keep emcee initialization, persistence, moves, blobs and convergence logic in the sampler layer. The same execution infrastructure can serve a future nested sampler. |

Proposed placement: a small builder and parameter layout under `lisa/posterior/core/`, concrete configured evaluators beside their existing `gravgroup`, `indicator_model`, `prior` and `likelihood` implementations, and a process backend in a sampler-neutral `lisa/sampling/` module. Keep `Posterior` as a facade and retain `convert.py`, dataset registration, LD definitions and analysis utilities where parity permits. Adapt `DatabaseFunc`/DocFunc boundaries before switching callers. Introduce each module when its first vertical slice needs it. During migration, dispatch a whole run to a supported backend explicitly. Partial mixing of group semantics can produce a numerically plausible wrong result.

For the first slice, the minimum runtime contracts could be expressed as follows. Factories run only at build time. A simulator can use its own slots directly. A group can gather residuals from several outputs.

```python
mean = transit_factories[key](options, bindings, observation)
flux = mean(local_free_values)      # float array on this record’s bound time grid
predictions = simulator(theta)      # tuple aligned with ordered modeled dataset IDs
adjustments.apply(theta, predictions)  # per-call working arrays, in configured order
term = group.log_likelihood(group_free_values, predictions)
```

The global likelihood owns this sequence. A composer supplies reference levels and insertion order. Each group consumes only the observation indices and parameter slots it declared at build time. Provide per-component and arbitrary-grid predictions through the facade as their scientific paths migrate.


### R05 single-transit configuration boundary

`lisa.posterior.core.resolve_run.resolve_run(path)` is an opt-in entry point for a complete Python configuration. It executes the file once in the caller's working directory. Legacy section loaders validate copies of the recognized dictionaries and resolve instrument assignments and parameters. The standard LC reader snapshots the selected observation table. A missing section yields an error. Users can continue to generate sections with `Posterior.configure_posterior`.

`RunSpec` owns the native columns as immutable buffers and exposes read-only NumPy views. It retains the observation order, dataset and instrument-model identities, flux uncertainties, time reference and configured exposure. It records the selected batman orbit and transit, quadratic limb darkening, contamination, optional constant instrument offset and one additive Gaussian term. Parameter records preserve their local and canonical identities, scientific units, fixed values and resolved normal or uniform prior arguments. Simple aliases share their canonical value and prior. Records are sorted by identity for reproducibility. Layout slots are a separate R06 responsibility.

The standard-pickle load is the plain-data reconstruction path. It requires the installed record classes and the payload. Scientific construction will consume these records without running the configuration, reading the observations again or consulting mutable legacy registries. R05 retains only the single-transit slice and reports unsupported active settings. [R05 qualification](VALIDATION.md#r05-resolved-configuration)


### R06 parameter layout and binding

For the qualified transit slice, RunSpec now supplies ordered tuples of transit and Gaussian records paired with the dataset records. The two-visit path requires one target and instrument, distinct instrument models and shared astrophysical input identities. The two instrument models can tie their offsets and jitters explicitly or give each its own canonical definitions. Single-visit accessors remain available.

`ParameterLayout(spec.parameters)` validates resolved definitions and assigns the independent canonical free parameters in lexicographic identity order. The ordered records carry names, meanings and physical units suitable for future chain-layout validation. `layout.bind(requirements)` takes ordered local identities. It precomputes the global gather, the mapping from local free slots to physical inputs and an immutable template of fixed values. `bind_visits(spec, layout)` uses that same interface and checks the dataset associations before compiling each EulerCam visit.

`projection.project(theta)` gathers the unique local free inputs from a one-dimensional global float64 vector. The local free metadata follows first occurrence of each canonical identity in the requested physical order. `projection.physical_values(local_theta)` expands to the full requested order, with fresh arrays for the caller. Aliases share one coordinate, and fixed parameters occupy no free slots. Model factories can request a subset in their own order, including an empty local free vector. The projection also supports a scalar transform with declared dependencies. Fully fixed dependencies are evaluated once, while varying transforms receive the relevant physical values at each call. The scientific formula and output units belong to its evaluator. [R06 qualification](VALIDATION.md#r06-parameter-layout-and-binding)


### R07 configured primary transit

`build_transit(dataset, transit, layout)` selects the importable `BatmanTransit` factory from the in-package role and category mapping. Supply the matching resolved records from RunSpec. Each visit binds only its orbital, radius and quadratic limb-darkening inputs through ParameterLayout. The evaluator exposes its positionally ordered free metadata through its projection. It retains native observation days and allocates one primary batman model and parameter object per visit.

The call returns the flux perturbation `batman_relative_flux - 1` in observation order. The legacy close-orbit guard and native RuntimeError return negative infinity for every row. The valid out-of-transit level is zero. Fixed conversions are prepared at initialization. Repeated evaluations supply current orbital and LD values to batman, which refreshes projected separation when its geometric inputs change. The evaluator operates serially and returns independent output arrays. R08 will use this component in the broader composition with the baseline, contamination, instrument offset, and likelihood. [R07 qualification](VALIDATION.md#r07-configured-batman-transit)


### R08 configured posterior and multi-planet extension

`ConfiguredPosterior(spec)` builds its own canonical R06 layout, binds one qualified primary component per dataset and compiles the visit-level flux and uncertainty terms. Its independent `log_prior(theta)` and `log_likelihood(theta)` methods, scalar call and `with_blobs(theta)` adapter all accept the same global float64 vector. The prior has one term per canonical free slot. The adapter returns posterior, likelihood and prior, with empty likelihood and prior fields after prior rejection. The observed-grid diagnostics carry component identities and owned arrays.

Multi-planet LC modeling is required in the general composer. The star and planet names belong to the scientific system. The dataset carries a separate instrument and instrument-model assignment. A planetary component uses the dataset, star, planet and configured model identity. Library registration selects a factory by role and implementation, and repeated factory calls can create independent batman evaluators for the same dataset. Planetary inputs can share canonical stellar density and bandpass limb darkening while binding independent planetary coordinates. An isolated structural test demonstrates that arrangement. Each instantiated component owns its native state.

The R08 visit originally took one transit perturbation. Dataset-level reference flux, contamination and offset are applied to that perturbation, and its visit-level jitter and Gaussian scoring are separate. In the R08 specification the transit record carried the calibration references. B1a moves them to a dataset-level record and composes named planetary components before calibration. The R06 layout and R07 factory already support multiple independent bindings on the same grid. B1a covers the initial primary-only multiple-planet case and aliases in the configured transit. [R08 validation](VALIDATION.md#r08-configured-eulercam-posterior)

### Scientific evaluation failures

Configured evaluators distinguish five outcomes when rejecting an input or reporting a failure.

| Outcome | Handling |
| --- | --- |
| Prior-support rejection | Return a negative-infinity prior and posterior score. A separately requested likelihood keeps its independent evaluation contract. |
| Explicit physical model-domain rejection | The model identifies the out-of-domain coordinates. Scientific scoring may return negative infinity. |
| Recognized numerical domain or convergence failure attributable to the evaluated coordinates | Translate the recognized failure at the component boundary so scientific scoring can return negative infinity and sampling can continue. |
| Invalid configuration or incompatible numerical input | Raise an informative exception for invalid options, bindings, shapes or types. |
| Unexpected library failure or programming error | Raise an informative exception when it can reliably be distinguished from a coordinate-dependent numerical failure. |

Apply the same scientific classification in walker initialization, MCMC, future nested sampling, and scientific evaluation and analysis. A recognized convergence failure should lead to a replacement candidate during walker placement and a rejected proposal during exploration. Consider a common scientific model-domain exception hierarchy with component-specific subclasses where appropriate. Keep `strict_native_errors` local to the temporary configured batman compatibility path. The current ordinary evaluation maps batman's `RuntimeError` to a rejection, and the initialization path propagates it. [Owner decision](DECISIONS.md) · [R10 investigation](IMPLEMENTATION_PLAN.md#r10-batman-numerical-failures)

### Public proof entry and process inputs

`Posterior.from_config(path, backend="configured")` builds the configured serial evaluator from a complete executable Python configuration. The backend selector defaults to `"legacy"`, which builds the legacy scalar function family. The existing `Posterior.configure_posterior` authoring workflow also remains available. Configured users pass the float64 vector in `engine.layout.names` order and can request `engine.log_prior(theta)`, `engine.log_likelihood(theta)`, `engine(theta)` or `engine.with_blobs(theta)`. The sampler and analysis migrations have their own acceptance tasks. [R09 qualification](VALIDATION.md#r09-independent-qualification)

For process initialization, resolve the configuration in the parent and pass the serialized RunSpec to an importable construction path using `ConfiguredPosterior(spec)`. The prepared layout, marginal closures and native batman objects are rebuilt per process. Package import still performs legacy setup and loads a wider dependency stack. The scientific constructor and bound calls consume resolved data independently of those registries. R25 provides spawn lifecycle, worker-local initialization and bounded startup error handling. [Process lifecycle](#serial-and-multiprocessing-lifecycle-d04)

## Four evaluations, from configuration to result

The following is interface pseudocode. Model names represent existing scientific choices. Names of the builders are proposals.

```python
spec = resolve_run(config_path)             # parent resolves the legacy configuration
layout = ParameterLayout(spec.parameters)   # canonical global coordinates
posterior = build_posterior(spec, layout)   # registries supply the selected implementations
theta = vector_in_order(layout.names, named_test_values)
logp = posterior(theta)
```

1. **One photometric transit.** Select one WASP-151 EulerCam visit, one batman transit, its LD law, exposure, contamination and offset settings, Gaussian jitter, and a closed set of priors. Bind the fixed orbital values and LD coefficients or their free slots. At a valid theta compute the geometry, integrated LC flux at this visit's times, then the Gaussian density with its normalization. Add the prior. At an invalid prior return before calling batman.
2. **Two photometric visits.** Resolve EulerCam visits 0 and 1 and both instrument-model assignments. Bind shared orbital slots and the configured duplicate DeltaF to the same canonical slot. Visit-specific times, exposure, jitter and any independently configured coefficients retain their own bindings. Evaluate both means, then their configured Gaussian contributions and one system prior. For a case with a shared residual spline, fit it once across its matched residuals before scoring either visit. For a same-name LC GP, score the two concatenated curves in one GP call.
3. **Photometry and RV.** The WASP-151 specification selects batman and RadVel against shared orbit parameters, with separate LD and RV amplitudes/offsets. Build means for each dataset. Score the configured photometric Gaussian terms, the K2 LC GP and the one RV GP covering CORALIE and SOPHIE. For the latter, concatenate both RV residuals, apply each jitter and the common time permutation, then evaluate the kernel. Sum these terms and one prior. Maintain the legacy angle convention in each library call.
4. **RV with modeled indicators.** In HELIOS, instantiate the RV baseline and Hα/CaHK means, then three QPGeorge groups. Each reads the same slots for P, tau and gamma, its own amplitude/jitter, and only its own residual series. The tau/P joint prior contributes once. An IND-FWHM dataset configured like a modeled indicator would use that same mechanism. If FWHM is instead a matched raw regressor, bind its interpolation to the RV mean and omit an FWHM density unless explicitly modeled. A common GP name would request a single scalar process at all member times. A physical multi-output activity model with observable-specific responses would require a separately approved scientific implementation.

A future transit-time observable would register an epoch/time/error record reader and its timing prediction factory, use the same named orbital slots as RV, and declare its likelihood membership. The sampler sees the same vector interface. Keep the existing high-level library interfaces during migration and leave room for a future model to consume precomputed orbital state. [Future developments](FUTURE_DEVELOPMENTS.md)

## Serial and multiprocessing lifecycle (D04)

The sampler-neutral implementation in `lisa.sampling.execution` consumes the resolved specification. Resolve in the guarded parent entry point, then construct the serial evaluator for preflight, serial calls, or both.

```python
from lisa.sampling.execution import build_serial_evaluator, evaluate_theta, spawn_posterior_pool

# Inside the guarded parent entry point, with spec and vectors resolved.
serial = build_serial_evaluator(spec, mode="blobs")
serial_results = list(map(serial, vectors))
with spawn_posterior_pool(spec, workers=2, mode="blobs") as pool:
    parallel_results = pool.map(evaluate_theta, vectors)
```

The spawn initializer constructs its own ConfiguredPosterior and binds the scalar or blob evaluation mode. The ordered free-parameter records are checked against the parent layout before the pool is yielded. A task transfers a float64 vector or a chunk of vectors plus Pool dispatch fields. RunSpec, including its owned observations, transfers during initialization. Pickle is a same-code, trusted local transport mechanism. The process layer depends on the resolved construction and numeric evaluation contracts. Sampler state, I/O and convergence remain at the parent sampler boundary.

The context owns the pool. Ordinary completion closes and joins it. Escaping errors or interrupts terminate and join it. A child reports its PID and construction traceback on failure, then returns from the initializer to avoid replacement loops. A readiness deadline also covers missing startup acknowledgments. Evaluation exceptions propagate through Pool results. Scientific rejection retains its negative-infinity contract. For a batch watchdog on a lost worker or stalled native call, let a timed `map_async(...).get(timeout=...)` fail out of the context.

Set BLAS/OpenMP/Accelerate thread limits in the launch environment before numerical imports. Use explicit spawn and a guarded script. R25 measures the available ARM64 environment. For Milestone B, the owner wants operational Linux, SLURM and Deucalion qualification brought forward for the first scientifically useful subset. Formal scaling remains R28 work. [R25 validation](VALIDATION.md#r25-local-spawn-execution) · [Milestone sequence](IMPLEMENTATION_PLAN.md)

## Scientific and statistical diagnostics

Complete predictions must be available per dataset. Preserve identifiable planetary, stellar and instrumental contributions, including transit, occultation, phase, applicable thermal/reflected light and separate linear, spline and bispline operations. Preserve conditional GP predictions and uncertainties, detrended observations and residuals. Support arbitrary grids where meaningful, alongside the observation grid. Component calls are independently available when their scientific dependencies permit. The whole prediction retains additive, multiplicative and ordered composition. A residual-derived correction uses the residuals and fitted scope defined by its model.

Keep diagnostics outside the hot sampling path while sharing the scientific implementations and equations. The combined prior, likelihood and posterior remain accessible, with individual prior terms and independent likelihood-group contributions. Dataset-specific views of shared covariance or common residual operations have different semantics from additive joint-likelihood terms. Qualify diagnostics with the corresponding migrations, then consolidate them in R24. Evaluate supported uses of automatic per-dataset posteriors and legacy function databases in that task.

## Exploration results and release

For new runs keep the HDF5 backend and its associated ordered JSON parameter names. Reconstruct the scientific callables from configuration and project saved values using the callable metadata. Associate the metadata with its HDF5 run and validate the recorded layout before interpreting results or resuming sampling. Compare ordered identifiers and dimension and retain enough run context to detect changes in their meaning or units. Two compatible implementations may use different vector orders. Reject incompatible or ambiguous layouts explicitly. Historical reordering/conversion can be handled separately using saved metadata.

Keep model and component evaluation on arbitrary grids, GP predictions and parameter projections available to the existing analysis tools through the facade. Verify relevant dill-based consumers before changing public interfaces. Historical serialized scientific objects and downstream pickle formats are outside the primary migration scope. [Current persistence paths](CURRENT_ARCHITECTURE.md)

Keep the reference backend available during migration and report supported features at configuration/build time. The operational photometry milestone can qualify a subset of configurations. The default switch requires separate owner approval after the release checks. [Implementation plan](IMPLEMENTATION_PLAN.md) · [Validation](VALIDATION.md)

The legacy backend and the R09 facade are transitional. The goal after qualification, adoption and operational validation is one configured engine for Bayesian modelling of exoplanets and stellar systems, including potential binary systems and related astronomical observables. Keep modularity tied to concrete needs in this scope. Separately authorize legacy retirement, public-interface simplification and any changes to class names or repository hierarchy.

## Prior operations and sampler initialization

The same prior definitions ultimately drive scalar log densities, random draws from the marginal and joint distributions, and deterministic unit-cube transformations for future nested sampling. `ConfiguredPrior(layout).sample(rng, n_samples)` returns a float64 matrix of shape `(n_samples, n_free_parameters)`, including one row for a singleton request and zero columns for a fully fixed layout. Columns follow the authoritative canonical order and physical units. Fixed values and aliases remain bindings. Each current term binds one free slot and draws one marginal column. Future joint terms must draw correlated coordinates together and place them using explicit ordered bindings. Future subset sampling must preserve the joint measure before projection. The legacy parameter-major interface has its own migration review.

The emcee placement helper `initialize_walkers` uses a caller-owned generator and evaluates complete candidates with the configured posterior. Optional Gaussian proposals use `mu` and `sigma` for exact canonical free names. A bounded draw budget, finite scores and emcee ensemble requirements govern placement. Direct prior sampling has its own sampler-independent contract. The normal density convention retains KI-23. Evidence normalization and deterministic transformations remain separate prior work. [Prior and initialization qualification](VALIDATION.md#r26a-configured-prior-sampling-and-walker-initialization)

The R26 emcee mapping interface must take an optional batch timeout and propagate failure to the parent-owned pool context. After timeout or infrastructure error, terminate and join workers and retain already committed HDF chain data for recovery. Keep the failed step out of the committed iteration count and avoid automatic scientific-task retry or reinterpretation as a rejected proposal.

### R26 configured exploration boundary

The guarded emcee driver selects configured exploration with `--backend configured`. Legacy remains its default. For new runs, the configured path takes resolved scientific inputs and either explicit walker-major positions with canonical names or a requested automatic walker count. The latter uses separate initialization and sampler randomness. The parent generates and scores the ensemble before starting workers and reuses accepted scores. The Python interface accepts emcee move settings. Both serial and spawn use the same scientific call contract. The spawn map passes an importable callback to R25 and applies the optional deadline at the actual emcee map boundary. A restart restores the committed state from HDF5.

The parent owns all HDF5 and JSON writes. Each new chain requires an unused file and a single HDF5 group, plus its ordered JSON sidecar. Restart and the read-only chain interface verify the sidecar, matching HDF5 metadata, dimensions, blob mode, canonical name/meaning/unit information and a versioned digest of resolved scientific records and observation contents. The persisted random state supplies restart reproducibility. Use the same qualified environment and emcee move settings on restart. Independent code or dependency changes and sampler move parameters are outside the digest's scope. [R26 contract and usage](VALIDATION.md#r26-configured-emcee-integration)


## Milestone B proposed extensions

Preserve the resolved construction, canonical layout and parent/worker boundaries. B0 proposes explicit ordered residual stages, independent realization groups, opt-in component diagnostics that reuse fitted state and a versioned scientific manifest for restart and analysis. Advance these slices alongside their tested scientific uses. The specific future sequencing and scientific choices require owner approval. [B0 proposed architecture and roadmap](MILESTONE_B.md)


### B1a photometric construction and diagnostics

The resolved RunSpec carries scored light curves, separately typed auxiliary indicators, primary-transit instances, one calibration per scored dataset, one independent Gaussian term per scored dataset and shared canonical parameter definitions. An indicator preserves source row order, its unit or native scale and its optional identity-matched companion. Time alignment for any future use is an explicit operation. A light curve's effective bandpass identity is the explicit `bandpasses_LC` instrument-model assignment when supplied and otherwise its instrument name. The single-host legacy configuration continues to define the supported primary-transit mapping. Separate transit instances preserve shared or independent orbits, radius ratios and ordered nonlinear or quadratic LD bindings.

`ConfiguredPosterior` builds one batman native evaluator per component and one Gaussian evaluator per scored dataset. It uses the sum of transit perturbations in `(1-c)*(1+p)+offset+drift*(t-tref)`, with the complete additive polynomial evaluated after dilution. The derivative basis `t-tref` and the quoted variances are prepared once. Each observation has variance `quoted_error**2+jitter**2`. Auxiliary inputs contribute neither a score nor a parameter. Multiple primaries retain the established additive convention.

`mean(theta)` returns only deterministic means. `predict(theta)` adds the named components, diluted and complete means, calibration terms, errors, residuals and visit scores through the same scientific operations. `VisitPrediction.undilute` removes the instrument polynomial and divides by the dilution on the observed grid, returning the zero-centered representation. Scientific diagnostics can select the desired result after evaluation. B2a will preserve the joint fitting scope and implement the owner's global spline order and failure policy. [B1a validation](VALIDATION.md#b1a-common-photometric-foundation) · [Approved decisions](DECISIONS.md#b1a-authorization-and-milestone-b-scientific-decisions)

### B1b analytic planetary light

The configured visit composes signed primary, visible phase and standalone secondary contributions before the existing calibration and one Gaussian score. `PhaseSpec` identifies a function instance and its planet, observed grid, parameter bindings and optional `VisibilitySpec`. Same-planet geometry can be reused within a visit when canonical orbit and radius bindings and the exposure grid agree. Each evaluator owns its batman secondary state separately from primary transit and from other processes.

Masked analytic functions multiply the intrinsic flux by uniform planetary visibility. A standalone eclipse adds a zero-centered signed perturbation and can accompany an unmasked phase. A standalone eclipse and masked phase for the same planet and visit require an unambiguous representation. The configured resolver/evaluator preserves explicit selections and the composer checks this combination before scoring. A future spatial brightness provider can supply an occultation-aware prediction with its own scientific integration.

`phase_exposure_LC` selects the optional `product` convention per instrument model. LISA samples intrinsic flux and instantaneous visibility together and averages their product once. The default `legacy` mode combines midpoint intrinsic phase with native averaged visibility, and batman owns primary and standalone eclipse exposure integration in both modes. Factor one evaluates the observation timestamp. `VisitPrediction` exposes model and geometry identities, intrinsic and visible phase flux, standalone eclipse arrays, and the complete astrophysical sum on the observed grid. [B1b conventions and validation](VALIDATION.md#b1b-analytic-phase-and-occultation)

### B2a ordered residual operations

`RunSpec.splines` records the global order, and each `SplineSpec` separately records the ordered member and axis matches. The axis records retain their native units. Exact timestamps establish the positional row association for each member. An evaluator binds static axes and scatter/sort mappings at construction. Each call computes all calibrated means, fits every operation once to its current joint residuals, and adds finite corrections before scoring the final means. The independent Gaussian scoring contract can consume final arrays even when means depend on a shared operation.

`predict(theta, datasets=...)` selects visits after the joint calculation. `spline_diagnostics(theta)` additionally retains the joint fit and input residuals of each operation. Corrections live in the observed flux frame and are removed along with the instrument polynomial before undilution. The scalar likelihood keeps only per-evaluation working means and spline scratch. Workers construct their own evaluators from resolved records. [B2a evidence](VALIDATION.md#b2a-ordered-spline-decorrelation)

Workers still receive the interpreted RunSpec and build native state locally. The existing R26 digest representation is used for equivalent Milestone A records. Extended records carry their additional semantics in the digest. A durable manifest and full restart provenance remain B3a work.

### B3a reproducible exploration and analysis

A configured posterior exposes its immutable RunSpec. A scientific snapshot encodes these records and their observation columns in versioned, verified JSON and NPZ. Configuration and exploration scripts are source provenance. Statistical access opens a committed HDF selection independently of scientific model construction. Scientific predictions instantiate the configured evaluator lazily and use its scoring and composition conventions. See [the staged contracts](B3A.md).
