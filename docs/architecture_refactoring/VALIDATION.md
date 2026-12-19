# Scientific regression and performance

## Results obtained during planning

Reference commit `dc87843912c73f84aa440b71341e7a4c36fc6085`. macOS arm64 (Darwin 25.6), local lisa-dev conda environment, Python 3.11.11, NumPy 2.1.3, SciPy 1.17.1, pandas 3.0.0, george 0.4.4, celerite2 0.3.2, batman-package 2.5.3, RadVel 1.5.1, emcee 3.1.6. Both examples used the unmodified scientific functions and complete configured observational inputs. The following results used **adapted temporary copies**. They serve as reproduction points for the reference engine. Target parity, parallel speedup and cross-platform validation are pending.

| Legacy run, one fixed vector | Free dimensions | ln prior | Joint ln likelihood | ln posterior | Sum of single-dataset ln likelihoods |
| --- | ---: | ---: | ---: | ---: | ---: |
| HELIOS | 12 | −9.477295049018027 | −1617.960446495987 | −1627.437741545005 | −1617.960446495987 |
| WASP-151 | 37 | 89.95919781449005 | −271337.034701194 | −271247.07550337946 | −293384.33393187926 |

For HELIOS, the RV, Hα and CaHK log likelihoods were −133.14618591898085, −572.4942304258095 and −912.3200301511968. For WASP-151 the joint result exceeds the sum of separately evaluated dataset likelihoods by 22047.2992306853. Use the actual all-entry as the oracle. The values above are test points, not fitted estimates.

**Reproduction recipe.** Copy the example directory to scratch and start the interpreter there, importing this checkout. For HELIOS, replace the two active tilde paths with the absolute scratch example and data directories. For WASP-151, split the legacy priors into `joint_priors = priors["joint_prior"]` (empty here) and `individual_priors` containing the remaining categories; remove only the null `joint_prior_ref` fields from the individual leaves. Preserve all categories, distribution arguments, units, ties and fixed values. An unadapted copy appends defaults and prompts for missing sections. HELIOS's unexpanded run_folder fails the existing directory check.

In this environment `Core_Dataset.load_dataset_content()` raises `TypeError` on pandas' removed `delim_whitespace` keyword; `get_dataset_content()` catches the exception and may return None. For this probe only, after configuration we loaded the tables in memory with equivalent whitespace/comment handling and populated the existing dataset objects. This bypasses normal ingestion and its column checks. R01 must qualify a reference environment or a separately justified compatibility solution and verify normal public ingestion separately from fixture-specific loading. HELIOS `get_initial_values(..., nb_values=1)` also hit an inhomogeneous-array error here. The exact test vectors below avoid dependence on random initialization.

```python
p = lisa.Posterior()
p.configure_posterior("config_file.py")
for dataset in p.dataset_db.get_datasets():
    table = pd.read_table(dataset.filepath, sep=r"\s+", comment="#")
    if "inst_flag" not in table:
        table["inst_flag"] = 0
    dataset._set_dataset_content(table)  # temporary reference probe only
p.create_allfunctions(with_blobs=True)
entry = p.lnposteriors.dataset_db["all"]
theta = np.array([values[name] for name in entry.param_model_names_list])
result = entry.function(theta)
```

Project theta into each dataset entry's own `param_model_names_list` to reproduce the last column. A fresh process with PYTHONHASHSEED=77 reproduced both name lists and A results. For an A/B/A check we reduced only RV_A by 10% at B. The B posterior was −1628.276197352256 for HELIOS and −284004.82645843714 for WASP-151. Both returned to the recorded A value. This exercised two configurations, without establishing purity for every optional component.

<details>
<summary>Exact free coordinates, in observed order, for both reference runs</summary>

HELIOS

```text
A_v0                        0.5
IND-Ha_HELIOS_inst_C0       0.5
IND-CaHK_HELIOS_inst_C0     0.5
RV_HELIOS_inst_jitter       1e-05
RV_A                        1.0
RV_P                        25.0
RV_tau                      50.0
RV_gamma                    2.0
IND-Ha_HELIOS_inst_jitter   1e-06
Ha_A                        0.01
IND-CaHK_HELIOS_inst_jitter 1e-06
CaHK_A                      0.01
```

WASP-151

```text
A_LDKp_ldc1                 0.5473859234917486
A_LDKp_ldc2                 0.12062808388948075
b_Rrat                      0.09121399748031464
b_P                         4.526119962269821
b_tic                       57741.13544804652
b_ecosw                     -0.03394430758110272
b_esinw                     0.0745694813062144
b_cosinc                    0.2205930082725455
A_rho                       0.7502026948939439
A_LDNG_ldc1                 0.4876484740093821
A_LDNG_ldc2                 0.48413474887635494
A_LDR_ldc1                  0.4753414625309522
A_LDR_ldc2                  0.13538907857690163
A_LDz_ldc1                  0.34101791066375475
A_LDz_ldc2                  0.12590308445493067
LC_K2_inst_contam           0.00425830290295828
LC_EulerCam_inst0_DeltaF    0.046373121587929125
LC_IAC80_inst0_DeltaF       2.8459158968110197e-05
LC_IAC80_inst1_DeltaF       -0.00879536343009052
LC_TRAPPIST_inst_DeltaF     -0.0008053665180656158
b_K                         0.0866309157883366
RV_CORALIE_inst_DeltaRV     0.05338589050999802
A_v0                        0.8196182632968863
LC_K2_inst_jitter           0.00012062866599032373
LC_A                        0.006030601284109274
LC_P                        34.27638337743084
LC_tau                      42.28519889144546
LC_gamma                    4.383511366886116
RV_SOPHIE_inst_jitter       0.0033465689148113615
RV_CORALIE_inst_jitter      0.0031245175104779995
RV_A                        0.08423424376202573
RV_tau                      76.60460130289049
RV_gamma                    1.011403654864916
LC_EulerCam_inst0_jitter    0.004785625830619356
LC_IAC80_inst0_jitter       0.03136244860256344
LC_IAC80_inst1_jitter       0.0008064603347508415
LC_TRAPPIST_inst_jitter     0.027839259619714438
```

</details>

**Multiprocessing experiment.** On each built example, `multiprocessing.reduction.ForkingPickler.dumps(entry.function)` raised AttributeError for the local `lnpost_withdataset` closure. The likelihood raised PicklingError resolving generated `lnlike` on `__main__` (its module is None); the prior raised AttributeError for local `joint_lnprior`. From a guarded script, a one-process `get_context("spawn").Pool(1)` mapped `abs` successfully, then `pool.map(entry.function, [theta])` failed with the same local-posterior error. This isolates task dispatch from scientific evaluation. emcee 3.1.6's EnsembleSampler.compute_log_prob maps its log-probability wrapper through pool.map. The experiment exercised the standard pool directly. No sampler chain was run.

**Legacy test sample.** In an isolated working directory, with this checkout first on PYTHONPATH, `python -m unittest tests.unit_tests.test_source_tools_lockabledict tests.unit_tests.test_1_source_posterior_core_posterior` ran four tests. Three passed. The posterior construction test errored on the obsolete object_name keyword. The full suite was not run.

## Definitive references for R01

R01 qualified both legacy cases on macOS ARM64 with Python 3.11.11, pandas 2.3.3, NumPy 2.1.3, SciPy 1.17.1 and Accelerate BLAS/LAPACK. [Reference inputs](../../tests/architecture_refactoring/reference_inputs.json) contains the scientific commit, original configuration/data SHA-256 values, named vectors and planning results. [Qualified report](../../tests/architecture_refactoring/qualified_reference.json) contains the exact dependency versions, platform and thread settings, resolved configuration values, public ingestion metadata, ordered names and legacy units (including unset units), and observed results by case.

| Case | Public ingestion | ln prior | Joint ln likelihood | ln posterior |
| --- | --- | ---: | ---: | ---: |
| HELIOS | 111 rows across 3 files | −9.477295049018027 | −1617.960446495987 | −1627.437741545005 |
| WASP-151 | 1701 rows across 8 files | 89.95919781449005 | −271337.034701194 | −271247.07550337946 |

All six prior, likelihood and posterior results exactly reproduce the planning values at the named vectors. Observed dataset metadata, resolved options, ordered parameter metadata, individual likelihoods and totals match across fresh runs with hash seeds 77 and 17. The qualified WASP-151 sum of single-dataset likelihoods differs from the planning value by about 5.8e-11 because the report uses an order-independent diagnostic sum. The joint likelihood is unchanged.

### Reproduce R01

Use the R01 checkpoint or a checkout with the baseline scientific files and the R01 fixtures. Use [the existing LISA environment](../../environment.yml) with the versions in the qualified report. Use pandas 2.3.3 for this legacy reference because it still accepts the public reader's `delim_whitespace` argument. The qualification used the existing local `lisa-dev` interpreter with the cached macOS ARM64 conda build `pandas-2.3.3-py311h3f644e9_1` on PYTHONPATH. A dedicated environment with pandas 2.3.3 can omit that overlay. The command below assumes the repository root and that the reference interpreter is active.

```sh
PYTHONHASHSEED=77 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
python -m tests.architecture_refactoring.legacy_reference > /tmp/lisa-r01-reference.json
```

The [runner](../../tests/architecture_refactoring/legacy_reference.py) verifies the source hashes before copying only the selected observations and configuration into temporary directories. HELIOS computes the same data-dependent prior limits in scratch and receives absolute scratch paths. For WASP-151 the adapter splits the legacy priors into current `joint_priors` and `individual_priors`, dropping only null `joint_prior_ref` fields. The generated inputs keep all enabled models, fixed values and parameter ties. Missing configuration sections fail on any attempt to prompt. The report represents scratch folders as relative paths so its case payloads can be compared across processes.

The runner calls `load_dataset_content()` directly, checking observable/time/error columns, finite data and instrument flag metadata, then constructs the real evaluators with their normal data access path. Source and data hashes matched the baseline, and `git diff dc87843 -- lisa examples environment.yml` remained empty. The pinned pandas path exercises public ingestion. The pandas 3 planning workaround is historical evidence only.

### Existing failures and diagnostics

- In the qualified environment, `python -m unittest tests.unit_tests.test_source_tools_lockabledict tests.unit_tests.test_1_source_posterior_core_posterior tests.unit_tests.test_source_posterior_core_dataset tests.unit_tests.test_3_source_posterior_exoplanet_indicator` ran six tests. Three passed. The posterior and indicator tests pass the obsolete `object_name` constructor argument, and the dataset test refers to the removed `dataset.Dataset` class. These errors occur before the old test bodies can exercise the reader. The full suite remains unqualified.
- After configuring the HELIOS fixture, `p.model.get_initial_values(list_paramnames=names, nb_values=1)` still raises NumPy's inhomogeneous-shape `ValueError`. With `output_dico=True`, the joint-prior entries `RV_tau` and `RV_P` have shape `(1,)` while the marginal entries are scalars. The same probe at `nb_values=2` returned a finite `(12, 2)` array. The reference evaluates the stored named vector directly.
- The legacy function builder logs repeated registrations for time arrays `t` and `l_t` and some shared parameters during construction. These diagnostics were reproducible in both processes, and construction and evaluation completed with the recorded results. pandas 2.3.3 also warns that the whitespace keyword is deprecated.

## R02 comparison harness

In the R01 reference environment, run from the checkout root.

```sh
PYTHONHASHSEED=77 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
VECLIB_MAXIMUM_THREADS=1 LOGURU_LEVEL=WARNING \
python -m unittest discover -s tests/architecture_refactoring -t .
```

[comparison.py](../../tests/architecture_refactoring/comparison.py) takes a mapping of stable output labels to `Probe` objects. Each probe declares its own ordered free-parameter identities, units and tolerance policy. `capture(probes, point)` projects canonical named values into each local vector and copies returned values. `assert_matches(reference, actual)` compares owned snapshots, checking identities and units, output labels, shapes, missing blob fields, NaN and signed infinity masks, then finite values at the approved tolerances. An adapter for the new backend can expose the same diagnostics without importing the legacy implementation. [Legacy adapter](../../tests/architecture_refactoring/legacy_probes.py)

- **Positive cases.** HELIOS and WASP-151 matched independently built legacy callables, including an evaluation adapter with the input layouts reversed. The tests compared observed-grid models and residuals, component and GP predictions on seven-point analysis grids, marginal and joint prior terms, grouped and dataset likelihoods, totals, scalar and blob posteriors, and log changes between nearby vectors. Saved R01 results matched again. The GP membership check distinguishes the three HELIOS groups with shared hyperparameters from the single WASP-151 RV group containing CORALIE and SOPHIE.
- **State and boundaries.** A/B/A and B/A/B sequences exercise changes in RV GP amplitude and, for WASP-151, transit radius ratio. HELIOS `RV_tau=-1` and WASP-151 `b_Rrat=-1` exercise rejection to `(-inf, None, None)` followed by a valid evaluation. Low stellar density drives the WASP-151 K2 transit component's geometry guard and reproduces the signed-infinity array before valid recovery. The legacy period prior in that fixture is an unbounded normal, so the prior rejection test uses the bounded radius ratio.
- **Deliberate failures.** Tests confirm that swapped bindings fail with correctly named inputs, alongside wrong units, shapes, blob fields, nonfinite masks and mutated inputs or state. For the actual WASP-151 likelihood, removing the EulerCam Gaussian `-N/2 log(2π)` constant fails the Gaussian comparison. Summing the two independent RV likelihoods fails the shared-GP comparison because it drops the cross-dataset covariance.
- **Result and scope.** Six tests passed in the qualified environment. The R01 command still reproduces its committed case report. R01's old-suite failures remain tracked. The GP display probes explicitly choose one prediction batch (KI-10), and the installed RadVel uses its Python/NumPy fallback (KI-11). These fixtures do not cover spline adjustments, occultations, phase curves, every prior family or other GP libraries. Extend coverage as those paths are migrated. [Known issues](KNOWN_ISSUES.md)

## R03 minimal EulerCam fixtures

`open_euler_cam(1)` stages visit 0 (148 rows, `LC_WASP-151_EulerCam.txt`). `open_euler_cam(2)` stages visits 0 and 1 (325 rows total including 177 from `LC_WASP-151_EulerCam_1.txt`). Each context yields the configured legacy posterior, resolved options and public ingestion metadata. It verifies the original configuration and selected file hashes against the R01 manifest. The test fails if the builder tries to prompt or changes the staged configuration. [Fixture builder](../../tests/architecture_refactoring/euler_cam.py)

| Retained quantity | Meaning and relationship |
| --- | --- |
| `b_P`, `b_tic` | Period in days and inferior conjunction epoch in the input time coordinate. Both visits use the same orbit. |
| `b_ecosw`, `b_esinw`, `b_cosinc`, `b_Rrat` | Dimensionless eccentricity components, cosine of inclination and planet/star radius ratio. |
| `A_rho`, `A_LDNG_ldc1`, `A_LDNG_ldc2` | Transit density in solar density units, used by the legacy conversion to scaled separation, and shared dimensionless quadratic limb-darkening coefficients. |
| `LC_EulerCam_inst0_DeltaF`, `LC_EulerCam_inst0_jitter` | Additive constant and additive standard deviation in normalized flux. In the two-visit case the original inst1 parameters alias inst0 and consume no extra slots or priors. Each visit retains its own instrument-model identity, timestamps and quoted errors. |
| Fixed `LC_EulerCam_inst0_contam` and, for two visits, `LC_EulerCam_inst1_contam` | Original contamination values of zero. Both cases have 11 free coordinates. |

The derived configurations retain the one-star, one-planet batman transit, shared LDNG assignment, EulerCam exposure settings (0.02043402778 days and supersampling factor 1), disabled stellar polynomial and decorrelations, original additive order-zero offsets, and normalized Gaussian errors with additive linear jitter. They keep each retained prior category, argument, unit and bound. They omit the other observables, instrument and LD assignments, RV/GP settings and their parameters and priors. The legacy LC schema requires disabled occultation and phase-curve entries, which contain empty model maps. The empty GP1D prior container is a legacy schema requirement and contributes no GP terms. [Known issues](KNOWN_ISSUES.md)

Both fixed vectors start from the qualified WASP-151 free values, with period and epoch at their original prior means (4.5334 and 57741.00885442065) and `cos(i)=0.045` to sample transit in both existing windows. The eccentric vector retains the original unequal components. The circular vector sets both components to zero as a test point in the same model with the same priors.

| Visits | Orbit | Joint log likelihood | Log prior | Log posterior |
| --- | --- | ---: | ---: | ---: |
| 1 | Eccentric | −7066.8240034970295 | 29.885287309773467 | −7036.938716187256 |
| 1 | Circular | −6892.131534510578 | 31.227852021661135 | −6860.903682488916 |
| 2 | Eccentric | −15559.880156267442 | 29.885287309773467 | −15529.994868957669 |
| 2 | Circular | −15111.199596024875 | 31.227852021661135 | −15079.971744003215 |

The independent check computes each variance as the squared quoted error plus squared jitter in flux units. It then evaluates `-0.5 * (sum(r²/v) + sum(log(v)) + n*log(2π))` using data minus model as the residual. Each visit and the sum match LISA at the approved Gaussian tolerances. An offset perturbation shifts both curves by the same amount, and changing the shared jitter to zero changes both densities while leaving the means intact. The same visit-0 mean and log likelihood agree between the one- and two-visit runs. Both orbital points have nonconstant transit predictions in the retained windows, and alternating the points restores the eccentric result. [EulerCam tests](../../tests/architecture_refactoring/test_euler_cam.py)

In the R01 reference environment, `python -m unittest tests.architecture_refactoring.test_euler_cam` passed three tests. The R02 discovery command passed all nine refactoring tests, including the six existing comparison tests. `python -m tests.architecture_refactoring.legacy_reference` reproduced the committed HELIOS and WASP-151 case records exactly. Legacy diagnostics remain visible and the wider legacy suite status remains as recorded in R01. The RadVel fallback and GP prediction default are tracked for their scheduled follow-up.

## Regression matrix for implementation

| Input or fixture source | Cases, observables and independent checks |
| --- | --- |
| [WASP-151](../../examples/WASP-151/config_file.py) and its data | Derive one batman/Gaussian transit, then two visits with ties, then the joint LC/RV case. Preserve cadence, instrument assignment, LD law/coefficients, density-derived a/R, jitter forms, eccentricity convention and nuisance terms. Include transit center and both contacts, out-of-transit flux, varied supersampling and RV quadratures. Compare whole/per-planet/per-instrument outputs. Check Gaussian normalization against a direct residual/variance sum. |
| [K2-19](../../examples/K2-19/datasets.txt) | Multi-instrument LC/RV and multiple planets in historical split-file configuration. Characterize which paths currently execute, then use a reviewed minimal configuration to cover multiple active planets, stellar density and shared orbital parameters. Keep the original files intact. |
| [HELIOS](../../examples/helios/config_file.py) and [FWHM input files](../../tests/unit_tests/input_files/dataset_indicators.txt) | Independent named GPs with shared hyperparameters versus one scalar GP across visits. Perturb one amplitude/jitter, then a shared slot, and compare the affected terms. Make a tiny same-name, unequal-length, interleaved-time test and compare the log density to direct covariance/factorization using the same kernel and diagonal jitter. Test GP prediction at new times and transfer back to input order. Exercise supported QP/QPC, rotation, SHO and Matérn variants and log parameter options individually. FWHM as a regressor and as a scored observable are distinct fixtures. |
| [CHEOPS decorrelation inputs](../../tests/unit_tests/input_files/dataset_decorrelation.txt) and [splinedec configuration](../../tests/dev_tests/splinedec/LC_param_file.py) | Use the checked-in visit 100 LC and matched indicators. Cover the linear scaling/edge interpolation, multiplicative then additive insertion, and configured ROLL spline followed by a bivariate X/Y fit. Compare raw means, residual vectors after each fit, fitted corrections and resulting ln likelihood. Add a small two-visit matched case to catch accidental per-visit fitting. |
| [EDepthV](../../tests/dev_tests/EDepthV) and [TTV development cases](../../tests/dev_tests/TTV) | Blueprints for varying photometric depth/timing, occultation and phase curves. Some listed observations (e.g. CHEOPS visit 10) are absent from this checkout. Use a short existing time grid or a deterministic synthetic grid in the same units; record exactly which models are enabled. Capture primary, secondary, separate phase families, occultation masks, contamination, flux zero/reference, geometry rejection and supersampling. Require a working optional-library reference before claiming support. |
| [Prior definitions](../../lisa/setup/prior.py) and [parameter/model tests](../../tests/unit_tests/test_planetstarmodel.py) | Catalog all active individual and joint categories. Fix free/frozen/aliased slots (including a joint input obtained via a constant where supported), exact bounds, just inside/outside, reciprocal/log/angle transforms, rho/eccentricity and transit constraints. Test an incomplete per-dataset joint prior and walker initialization separately from log-density evaluation. Compare prior normalization as implemented; random-draw tests do not establish an evidence transform. |
| Cross-cutting | Evaluate deterministic named vectors in both engines, in both scalar/blob modes. Include valid but poor fits, invalid geometry, zero/nonfinite or rejected inputs as the reference permits, ill-conditioned covariance and unsupported configurations. Record whether each returns a value, a mask/sentinel or raises. A/B/A, B/A/B and invalid→valid sequences against a fresh instance expose mutable state. Test same dataset in two simultaneous analyses. Verify the input arrays and theta remain intact. Exercise independent scientific objects and independent worker processes. Compare partial diagnostic views and ensure unsupported configurations are reported explicitly. |

Map the same physical values into each engine's own layout and align outputs by scientific identity and units. Compare bindings and derived quantities, component and complete predictions, residual vectors, intermediate spline corrections, fitted jitter and effective errors, individual and joint prior terms, individual and grouped likelihoods, totals, blobs and downstream predictions. Deliberately misbind a parameter, omit a normalizer or split a GP to verify that the harness detects these failures. Legacy behavior is the regression reference. Surprising formulas and results belong in separate characterization work, including the RV periastron and Baluev investigations.

## Parameter metadata and exploration compatibility

Rebuild equivalent configurations and require deterministic layouts within the same implementation. Check the metadata exposed by each callable against its actual positional inputs, including global/local projection, aliases, fixed values and derived/transformed dependencies. Exercise comparisons with different legacy and new parameter orders. Document any renamed identities and their units.

Exercise the public workflow from Python configuration through emcee HDF5 and ordered JSON, configuration-based reconstruction, and model, component and GP predictions for analysis on arbitrary grids. Reopen HDF5 with the corresponding JSON and test compatible same-layout resume. Include reordered, missing or ambiguous names and incompatible identity or unit cases. Require a clear error before an incompatible layout can be interpreted. Historical ordering or file conversion may be addressed separately.

## Approved provisional numerical thresholds (D06)

- Require exact structural and copied quantities after alignment by the declared identities. Check shapes, dataset associations, group membership and matching permutations, fixed values, contractual exception types, finite masks, infinity signs and blob fields/None positions. Check names and order against each implementation’s own metadata. Repeated equivalent builds must reproduce their layout.
- For float64, compare deterministic means/derived values elementwise with an initial rtol of 1e-11 and atol of 1e-12 in the fixture's stated units (e.g. normalized flux or the supplied RV unit). Near zero the absolute floor dominates. Compare phases/angles in the documented unit and on the same branch. Tighten to exact agreement for copies and index-only operations.
- For finite marginal/joint prior terms and Gaussian log densities, start with absolute error 1e-10 + 1e-12 × abs(reference). For well-conditioned GP and spline likelihoods, start with 1e-8 + 1e-11 × abs(reference). Check each term and the summed posterior; also compare the log-probability difference between nearby vectors. Factorization, native math and reduction order amplify rounding more than scalar copies. These are review thresholds, not measured error estimates.
- Detect ill-conditioned cases separately. Record data scales, jitter, kernel parameters and sensitivity across reference runs, alongside elementwise and absolute log errors. Keep numerical differences small compared with observational uncertainty and the log differences governing acceptance. A broad tolerance on a large negative posterior could hide a faulty component. Scientifically justify, document and obtain review for any tolerance relaxation.
- Use fixed initial walkers/state and RNG for tiny emcee API/restart checks. Validate persistence, metadata and results at matched states. Roundoff can change subsequent sampling trajectories. Fixed-vector and component comparisons are the primary scientific release gates.

## Benchmark protocol

The planning timing probe used an already built blob posterior at the A vector, 5 batches of 20 calls, one-thread OMP/OPENBLAS/VECLIB settings, no disk backend. Median batch means were **333 µs/call for HELIOS** (331–342) and **3.18 ms/call for WASP-151** (2.92–3.37). Measurements include the database/function lookup in the probe, ran alongside the other example, and omit import/build costs. Treat them as pilot observations. R04 should establish controlled serial baselines.

| Measurement | Reproducible procedure and outputs |
| --- | --- |
| Initialization | In new interpreters, measure import, config evaluation, ingestion, layout/build and first evaluation separately. Record file counts/bytes, rows per dataset/group, ndim, active kernels, hardware/CPU allocation and software versions. Separate cold imports from warm filesystem-cache runs. |
| Serial hot path | Bind the callback outside the timer. Benchmark local gather/transforms alone, model per dataset, adjustment stage, prior, likelihood and posterior. Warm up each case, cycle through known finite vectors, report median plus spread over at least five batches long enough to exceed timer noise. Include the cheap one-LC case and both real joint cases. Test rejected vectors separately. |
| Process throughput | Compare serial and spawn with one, two, four and eight workers within allocated cores and memory. Characterize scaling beyond eight experimentally. Use the same ordered batch of theta values and realistic walker half-ensemble sizes; time init separately from steady-state evaluations/s. Report speedup, efficiency, first-batch latency and calls needed to amortize pool startup at each workload. A small or fast case may favor serial. |
| IPC and memory | Measure serialized initializer bytes/time, task and reply bytes for scalar/blob cases, and latency through an identity map using the same vector batches/chunks. Increase observations with fixed ndim and check that per-task traffic stays constant. Record parent and each worker's baseline, post-build and peak RSS during factorization. Report shared pages/PSS where available and limits of summing RSS. Native allocations require process-level measurements. |
| Reproducibility and budget | Record BLAS implementation/threads, start method, batch size, dataset hashes, repetitions, worker count and local/HPC placement. Disable progress/file writes inside timed blocks. Alternate baseline and candidate runs on an idle host. Measure on macOS ARM64, Linux x86-64 and SLURM/Deucalion. Include a computationally expensive CHEOPS/TESS phase-curve configuration. Report wall time, process CPU time and allocated core-hours on HPC. |

The provisional objectives are equal or better serial performance, with a repeatable slowdown below about 5% generally acceptable depending on workload. Investigate 5–10%, and profile and explicitly review a repeatable slowdown above 10% on an important configuration. For expensive evaluations, target roughly 80% efficiency at four workers and 70% at eight, calculated as speedup over serial divided by worker count. These targets guide measurement and review. Report cases where serial is faster, verify that per-evaluation traffic is independent of observation count, and use the measurements to recommend worker counts and memory budgets. Tie substantial optimization to profiling results.

The planning timings remain pilot measurements. Record controlled benchmark results here and link the implementing commits from [PROGRESS.md](PROGRESS.md).

## R04 controlled reference measurements

Use the [R01 reference environment](#reproduce-r01) from the checkout root. The runner sets the documented native-thread environment variables to 1 and uses hash seed 77 before scientific imports in each fresh child. For repeat measurements, minimize other CPU-bound activity and use the same interpreter, native libraries and cache conditions.

```sh
python -m tests.architecture_refactoring.benchmark_legacy \
  --hardware 'Apple M3, 8 logical CPUs, 16 GiB RAM' > /tmp/lisa-r04.json
```

[Benchmark implementation](../../tests/architecture_refactoring/benchmark_legacy.py)

- Initialization uses five fresh interpreters per fixture with existing local dependency and filesystem caches. Imports include the scientific stack and benchmark adapters, following the launcher’s standard-library imports. Fixture staging is separate. `configure` includes parameter setup and validation. Its nested config-read samples isolate execution of the original Python config through the reader. The public ingestion stage explicitly reads and checks each table. Legacy function construction still performs its normal reads, which are timed within the build stages and recorded separately in the raw report. The timing instrumentation is removed before evaluation.
- The first blob posterior is measured after building. Hot timings prebind two finite float64 vectors per callable in its own order, with a 10% perturbation of additive jitter for EulerCam or `RV_A` for the GP cases. Each callback uses seven calibrated batches with a 100 ms minimum calibration target. There is no benchmark-side configuration access, dataset reading, name lookup or logging inside the timed callbacks. Timeit temporarily disables cyclic GC. The samples include Python dispatch and internal legacy costs, including RadVel's solver check.
- The projection control is four indexed NumPy gathers. Orbital and GP transformations remain inside the generated functions, so the control is a mapping estimate and does not isolate those transformations. The model, prior, likelihood and posterior timings overlap by design. A likelihood includes model evaluation, and a posterior includes both prior and likelihood.
- The spawn control uses an importable function on numeric vectors and a synthetic initializer payload of three float64 arrays' worth of bytes per observation. Initialization through the first map includes worker imports and startup. Steady map overhead includes transport, scheduling and a returning vector. Payload sizes are serialized-object sizes before pool framing. This measures transport only. Post-build child peak RSS in the report uses native `getrusage` units (bytes on macOS, KiB on Linux).
### Results on Apple M3

The primary baseline uses macOS ARM64, Python 3.11.11, pandas 2.3.3, RadVel 1.5.1 and Accelerate BLAS/LAPACK on an Apple M3 with 8 logical CPUs and 16 GiB RAM. The raw report records exact dependency versions, native-thread settings, active models, hashes, row counts, named vectors and timings. No cold filesystem cache or CPU isolation was imposed. [Raw baseline samples](../../tests/architecture_refactoring/benchmark_results/legacy_macos_arm64.json)

Initialization medians in milliseconds. Config execution and build reads are nested in their respective parent columns. The full model, likelihood, prior and posterior build stages are separate in the raw report.

| Case | Rows / ndim | Imports | Configure (config execution) | Explicit ingestion | Function build (nested reads) | First posterior |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| EulerCam, one visit | 148 / 11 | 2729 | 19.56 (6.05) | 1.18 | 13.50 (5.50) | 0.093 |
| EulerCam, two visits | 325 / 11 | 2634 | 32.22 (6.96) | 1.78 | 24.86 (10.26) | 0.142 |
| HELIOS | 111 / 12 | 2617 | 12.68 (8.05) | 1.75 | 19.30 (8.81) | 0.661 |
| WASP-151 | 1701 / 37 | 2619 | 121.47 (23.02) | 4.74 | 129.65 (43.83) | 4.391 |

The R04 completion message listed slightly different function-build times. The values in this table are authoritative: 13.50, 24.86, 19.30 and 129.65 ms, respectively. These are medians of the summed four construction stages within each of the five runs. The completion-message values do not reproduce the raw samples with that aggregation. [Raw baseline samples](../../tests/architecture_refactoring/benchmark_results/legacy_macos_arm64.json)

Hot evaluations in microseconds per callback. The posterior column reports median and full batch range. The other columns report medians.

| Case | Four projections | Model | Prior | Likelihood | Posterior, median [min–max] |
| --- | ---: | ---: | ---: | ---: | ---: |
| EulerCam, one visit | 0.41 | 9.25 | 2.51 | 25.26 | 29.04 [28.74–29.22] |
| EulerCam, two visits | 0.40 | 16.82 | 2.46 | 42.27 | 46.48 [46.00–47.27] |
| HELIOS | 0.40 | 5.20 | 1.79 | 319.77 | 323.60 [319.93–324.84] |
| WASP-151 | 0.45 | 145.96 | 6.54 | 3017.84 | 3047.13 [3008.39–3397.05] |

The largest import sample was 5.13 s for EulerCam visit 0. Its likelihood batch range was 24.49–125.73 µs, while its posterior came in at 28.74–29.23 µs. HELIOS first-call latency ranged from 0.63 to 10.39 ms. All samples were retained. Peak RSS at the end of startup was about 440–449 MiB by case median and includes the scientific import stack. No worker scientific memory or performance is inferred from this baseline.

**Multiprocessing control.** The standard multiprocessing pickler raised `AttributeError` on the local posterior closure for all four workloads. The one-worker spawn control reached its first successful map in a median of 74.26 ms (73.38–84.84). A steady map of 32 37-element vectors returning vectors took 0.198 ms per batch (0.197–0.200). Pickled sizes were 40,842 bytes for the initializer control, 447 for one vector, 21 for a scalar and 41 for a three-float tuple. Their median dump costs were 2.72, 3.96, 0.87 and 0.90 µs. These are control measurements only.

### RadVel solver control (KI-11)

The qualified RadVel 1.5.1 environment has no Python 3.11 ARM64 native solver. Its bundled `_kepler.cpython-39-x86_64-linux-gnu.so` is an x86-64 ELF shared object and cannot load in the macOS ARM64 interpreter. RadVel uses the NumPy fallback for the eccentric WASP-151 RV evaluations.

A cached `radvel-1.4.11-cp311-cp311-macosx_11_0_arm64.whl` contains an importable ARM64 Mach-O solver. Its SHA-256 is `df13ffc9e6524e386cecbfaae18537c2c0aca806a4cc8e58af713525ffbd1d45`. For reproduction, extract this wheel into a separate temporary directory, prepend that directory to PYTHONPATH in the qualified environment, set the same one-thread environment variables as for the primary baseline, and run `python -m tests.architecture_refactoring.benchmark_radvel`.

The isolated 1.4.11 solver control used the same eccentric orbit and the 36 original WASP-151 RV times for both calls. Compiled timings were 2.94 µs (2.92–3.01), versus 21.65 µs (21.43–21.77) for NumPy. The largest absolute prediction difference was 2.44e-10 km/s, outside the provisional model tolerance. These timings compare solvers within the older release on one test orbit. Qualifying a native solver for the reference version and assessing full posterior parity remain open. [Solver control implementation](../../tests/architecture_refactoring/benchmark_radvel.py) · [Raw solver samples](../../tests/architecture_refactoring/benchmark_results/radvel_1_4_11_macos_arm64.json)

**Regression.** `python -m unittest discover -s tests/architecture_refactoring -t .` passed all nine refactoring tests. `python -m tests.architecture_refactoring.legacy_reference` reproduced the committed HELIOS and WASP-151 cases exactly. Existing legacy test failures remain tracked. [Known issues](KNOWN_ISSUES.md)


## R04a legacy test-suite assessment

Run from the checkout root with the qualified R01 interpreter and pandas 2.3.3. The inventory runner records the host, Python and key package versions. It uses scratch copies of the test directory and inputs, headless plotting, fixed hash seed, single native threads, EOF on stdin and a 30-second timeout per child. It runs ordinary unittest discovery and isolated modules. The raw report retains per-case exceptions, the original loader diagnostics and output tails.

```sh
python -m tests.architecture_refactoring.inventory_legacy --timeout 30 --jobs 3 > /tmp/lisa-legacy-inventory.json
python -m unittest discover -s tests/architecture_refactoring -t .
```

Of 82 declarations in 29 modules, discovery attempted 58 real tests. There were 23 passes, 6 assertion failures and 29 errors. Eight import failures represented 24 declarations that never ran. Unittest counts those eight placeholders separately, yielding 66 slots. Five of the 29 real errors were missing `expecto` during Kelp PHOENIX setup. The isolated result passed one additional case because the dataset registry had not been reset by another module. No runs timed out and no case was skipped by unittest. Twenty-three development scripts were inventoried from source and left as manual demonstrations. The existing refactoring suite passed all nine tests. [Case inventory, dispositions and scientific coverage gaps](LEGACY_TEST_INVENTORY.md)

The dataset-alias defect reproduces with a fresh `DatabaseInstLvlDataset(object_stored="testfunc", database_name="test")`. Map `RV_K2-19_HARPS_0` to `default`, store `"bingo"` under `db["RV"]["HARPS"]["default"]`, and compare lookups. The canonical `RV_HARPS_default` returns the value while the dataset key returns an empty dictionary. The registry order failure reproduces by running `test_2_source_posterior_core_manager_inst_dataset` followed by `test_source_posterior_core_datasetinst_datasetdb` in one unittest process. [Known issues](KNOWN_ISSUES.md)


## R04c focused legacy maintenance

In the qualified R01 environment, repeat the R04a command with the same timeout and job settings.

```sh
python -m tests.architecture_refactoring.inventory_legacy --timeout 30 --jobs 3 > /tmp/lisa-legacy-r04c.json
python -m unittest discover -s tests/architecture_refactoring -t .
python -m tests.architecture_refactoring.legacy_reference
```

| Outcome | R04a discovery | R04c discovery and isolated modules |
| --- | ---: | ---: |
| Historical test modules | 29 | 29 |
| Declared cases | 82 | 86 |
| Attempted real cases | 58 | 67 |
| Passes | 23 | 57 |
| Assertion failures | 6 | 1 |
| Test errors | 29 | 9 |
| Import placeholders / cases blocked | 8 / 24 | 6 / 19 |
| Skips / timeouts | 0 / 0 | 0 / 0 |

R04c's per-case outcomes match between ordinary discovery and independently launched modules. A focused run of the 14 changed modules with the dataset database module had 38 passes and three errors. The three historical registry checks plus the formerly order-dependent dataset-database case passed in original and reverse order within one process, and the dataset test passed alone. Those order runs select the original three registry checks explicitly. The added category-without-instances test is an active production error in the full results.

The one assertion failure remains the KI-13 dataset alias reproduction. The nine errors include five deferred PHOENIX cases, one deferred secondary-chain case, and the three new production issues in dataset storage, listing empty registered categories, and default instrument full-category metadata (KI-17–KI-19). Their tests assert the intended behaviors directly. The old test files that exercise unrelated science or split-file interfaces were retained.

All nine refactoring tests passed. The HELIOS and WASP-151 qualified case records reproduced exactly, including their scientific results and metadata. No qualified environment change was required. [Original and refreshed per-case dispositions](LEGACY_TEST_INVENTORY.md#r04c-maintenance) · [Raw R04c inventory](../../tests/architecture_refactoring/legacy_inventory_r04c.json)

## R04d lookup and registry contract review

- **KI-13.** `Posterior.compute_model` accepts a dataset name and resolves it with `model.get_instmod_fullname` before accessing the function database. Chain-analysis and plotting code use the same public prediction route or resolve a full instrument-model key explicitly. Likelihood construction traverses the database by nested category, instrument and model keys. The inspected supported repository paths therefore do not depend on the failing direct dataset-key alias. The historical test remains evidence of the documented alias failure. R24 will qualify diagnostic consumers and determine whether direct alias support is needed. [Prediction lookup](../../lisa/posterior/core/posterior.py#L569) · [Analysis lookup](../../lisa/emcee_tools/emcee_tools.py#L653) · [Likelihood traversal](../../lisa/posterior/core/likelihood/core_likelihood.py#L421) · [Historical case](LEGACY_TEST_INVENTORY.md#test_source_posterior_core_databasefunc)
- **KI-14.** Package import runs `setup.dataset_inst`, which registers LC, RV and IND on the shared manager before public configuration or ingestion calls. The dataset list passes through `DatasetDatabase` to the manager, and configured model assignment uses the same filename validator. A fresh process importing `Posterior` found all three categories and returned `(False, None)` for `manager.validate_dataset_filename('invalid')`. The historical empty registry arose after replacement of the singleton in test setup. No supported initialization path in the trace reaches that state. R05 will qualify the setup and failure contract at the retained resolver boundary. Loading without registered categories is outside the supported interface. [Package setup](../../lisa/__init__.py#L13) · [Registry population](../../lisa/setup/dataset_inst.py#L12) · [Configuration ingestion](../../lisa/posterior/core/posterior.py#L223) · [Historical case](LEGACY_TEST_INVENTORY.md#test_source_posterior_core_datasetinst_datasetdb)

In the [qualified R01 environment](#reproduce-r01) with seed 77 and native thread counts set to one, `python -m unittest discover -s tests/architecture_refactoring -t .` passed all nine tests. `python -m tests.architecture_refactoring.legacy_reference` reproduced both HELIOS and WASP-151 exactly in `reference_commit` and `cases`. Production code, tests, and the historical raw reports are unchanged.

## R04b pandas reader compatibility

`Core_Dataset.load_dataset_content` was the only production caller of pandas' removed keyword. It now supplies `sep=r"\s+"` in whitespace mode. The public `delim_whitespace` toggle still supports pandas' tab default and explicit separators when false. Whitespace mode combined with an explicit separator still raises `ValueError`, now from the reader itself. Column validation, dataset and instrument routing, and flag insertion follow their existing paths. A direct pandas probe found that combining whitespace mode with a CSV `dialect` can choose a different separator after this translation. No supported repository workflow passes `dialect` to this reader, so that combination was outside the qualification.

The original reader under pandas 2.3.3 and the corrected reader under pandas 2.3.3 and 3.0.0 produced byte-identical [comparison records](../../tests/architecture_refactoring/reader_compatibility.py) (SHA-256 `4e57de862a07ade0e9128ce4684446bc1738e30217f1642d26434b2f26625a69`). This checks dataset and instrument identities, ordered rows and columns, all table values and dtypes, flags, and native time, observable and uncertainty arrays. HELIOS had 111 rows across three datasets, WASP-151 had 1,701 across eight, and the one- and two-visit EulerCam fixtures had 148 and 325 respectively. These selected tables used numeric observation columns and zero-inserted flags. The three parser regressions also cover an auxiliary column, supplied flags, mixed tabs and spaces, comments, blank lines, row skipping, inferred and absent headers, explicit separators and validation errors. The nine existing comparison and EulerCam tests and the three parser tests passed on both overlays.

The unchanged historical CLI reproduced the committed R01 report byte for byte from the pre-change tree with pandas 2.3.3. Its fixture hash checks and version guard remain in place. The candidate command uses the same verified fixture loaders and evaluation code, checks both complete scientific case records against the committed report, and compares a separate full ingestion snapshot. It writes no reference files. The sole production source change relative to the historical scientific tree is the intentional reader change. The reference commit, configuration and observation hashes, named vectors, recorded results and tolerances are preserved.

### Reproduce R04b

From the candidate checkout on the qualified macOS ARM64 host, use Python 3.11.11 from `lisa-dev`, NumPy 2.1.3, SciPy 1.17.1 and the existing dependencies listed in the [qualified report](../../tests/architecture_refactoring/qualified_reference.json). The only overlay change between candidate runs is pandas. These commands create scratch files and leave the environment unchanged.

```sh
r04b_dir=$(mktemp -d /private/tmp/lisa-r04b.XXXXXX)
mkdir "$r04b_dir/original"
git archive 68bc766 | tar -xf - -C "$r04b_dir/original"
cp tests/architecture_refactoring/reader_compatibility.py \
  "$r04b_dir/original/tests/architecture_refactoring/"

r04b_python=/opt/homebrew/anaconda3/envs/lisa-dev/bin/python
r04b_pandas2=/opt/homebrew/anaconda3/pkgs/pandas-2.3.3-py311h3f644e9_1/lib/python3.11/site-packages
r04b_pandas3=/opt/homebrew/anaconda3/pkgs/pandas-3.0.0-py311h3f644e9_0/lib/python3.11/site-packages
export MPLCONFIGDIR="$r04b_dir/mpl" NUMBA_CACHE_DIR="$r04b_dir/numba" XDG_CACHE_HOME="$r04b_dir/cache"
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=77 LOGURU_LEVEL=WARNING
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

(
  cd "$r04b_dir/original" || exit
  export PYTHONPATH="$PWD:$r04b_pandas2"
  "$r04b_python" -m tests.architecture_refactoring.legacy_reference > "$r04b_dir/historical.json"
  "$r04b_python" -m tests.architecture_refactoring.reader_compatibility > "$r04b_dir/original.json"
)
cmp tests/architecture_refactoring/qualified_reference.json "$r04b_dir/historical.json"

for r04b_overlay in "$r04b_pandas2" "$r04b_pandas3"; do
  export PYTHONPATH="$PWD:$r04b_overlay"
  "$r04b_python" -m unittest discover -s tests/architecture_refactoring -t .
  "$r04b_python" -m tests.architecture_refactoring.reader_compatibility > "$r04b_dir/corrected.json"
  cmp "$r04b_dir/original.json" "$r04b_dir/corrected.json"
done
```

## R04e GP prediction batching

The legacy signature defaulted to zero while only `None` selected the one-batch branch. The other branch repeatedly advanced the cursor by the supplied size. On a nonempty grid, zero appended empty chunks without advancing, and negative integers could move the cursor backwards. A line trace on the pre-change HELIOS RV prediction stopped the omitted-argument call after four empty chunks with the cursor still at zero. The same probe found two arrays of shape `(0,)` for an explicitly unchunked empty grid, while positive chunking failed at concatenation.

The analysis and plot helpers in `explore_analyze` default or forward `None`, and supplied plot script sizes are generally positive integers. The `emcee_tools` GP overlay and residual calls omit the argument. No supported caller used zero as a sentinel. Omitted and `None` now both select one batch. Positive integers, including NumPy integers, cap the number of grid samples per batch after supersampling. Zero, negative sizes, floats, booleans and other non-integer values raise `ValueError` for GP prediction. Empty grids follow the one-batch path. The deterministic model branch keeps its existing return contract. The separately identified RV phase-folded script tuple is tracked under KI-20. [Forwarding helper](../../lisa/explore_analyze/core_compute_load.py#L415) · [Omitting caller](../../lisa/emcee_tools/emcee_tools.py#L818) · [Public prediction method](../../lisa/posterior/core/posterior.py#L524)

The batching is applied in the shared public method, after selection of the full GP group and setup of its simulator. Both george and celerite2 generate their predictions through this path. The real-fixture checks exercise QPGeorge on the three independent HELIOS groups, the two instruments in the shared WASP-151 RV group, and WASP-151 K2. They check the number and order of prediction samples sent to each batch and verify the full conditioning times, data, and errors at every simulator call. For a seven-point grid, omitted, `None`, and sizes 1, 3, 7 and 10 agreed for the mean and marginal standard deviation under the existing model tolerance (`rtol=1e-11`, `atol=1e-12` in native units). The tests also check empty grids, overlapping sub-exposures, the sorted-grid guard, invalid sizes and deterministic prediction. The default-argument regression has a line budget to abort the historical loop safely. Celerite2 has no qualified prediction fixture in R04e. Its scientific and downstream qualification stays with the planned migrations. [GP implementations](../../lisa/posterior/core/likelihood/GP1D_noisemodelconfiguration.py) · [Prediction tests](../../tests/architecture_refactoring/test_gp_prediction.py)

Use the [R04b commands and overlays](#reproduce-r04b) with the R04e candidate checkout. `python -m unittest discover -s tests/architecture_refactoring -t .` passed **15 tests** on each of pandas 2.3.3 and 3.0.0, including both EulerCam fixtures. `python -m tests.architecture_refactoring.reader_compatibility` on both overlays produced the same byte-identical scientific and ingestion records as the original reader in R04b. The unchanged historical `legacy_reference` CLI again reproduced the qualified report byte for byte from the original tree on pandas 2.3.3. The candidate check used the same hash-verified input loaders, and the historical source commit, manifests, report, and numerical tolerances were preserved.

## R15a orbital convention characterization

With the [qualified R01 environment and R04b pandas 2.3.3 overlay](#reproduce-r04b), `python -m tests.architecture_refactoring.rv_orbital_convention` ran against RadVel 1.5.1 (NumPy fallback) and batman-package 2.5.3. The generated RV model matches the independent swapped-angle oracle and differs from the named-angle orbit. The actual generated batman parameters retain the named angle and conjunction epoch. The isolated alternative agreed with the independent named-angle RV oracle within the existing model tolerance, with a WASP-151 full-orbit difference of up to 28.610 m/s relative to the legacy curve. This was an investigation at fixed vectors. The characterization lives outside test discovery and requires no production changes. [Source trace, equations and numerical results](RV_ORBITAL_CONVENTION.md)

`python -m unittest discover -s tests/architecture_refactoring -t .` passed all 15 maintained tests. `python -m tests.architecture_refactoring.reader_compatibility` again matched the R04b original-reader scientific and ingestion report byte for byte (SHA-256 `4e57de862a07ade0e9128ce4684446bc1738e30217f1642d26434b2f26625a69`). The candidate check reproduced the committed HELIOS and WASP-151 case records exactly and exercised the existing input hash checks. Production files, the historical runner and reports, reference commit, named vectors and tolerances are unchanged. KI-08 stays open pending disposition of the scientific correction.

## R15b corrected RadVel scientific reference

Production commit `cb273746a780d3289ccf76bd424984b089aaa799` changes only the argument order at the shared RadVel emitter. The [R15b reference](../../tests/architecture_refactoring/corrected_reference_r15b.json) supersedes R01 for comparisons of the two systems with the corrected engine and future backends. It explicitly records that correction commit, the original scientific input commit and the pre-fix R15a experiment revision. The original R01 report, runner, input manifest, hashes, named vectors and tolerance constants remain intact.

The reference was derived from the historical report and the isolated R15a experiment rerun from `ebc2911`. Replace only the WASP-151 RV-dependent densities using that experiment, then recompute the diagnostic sum with `fsum`. The correction reproduced those results exactly. The parser and photometric fingerprints were generated on the pre-fix path. The corrected runner checks both fingerprints in addition to the complete case records. The maintained R02 comparisons now select R15b and still exercise reordering, repeated evaluations, group membership and error detection. EulerCam retains its R03 expectations.

| WASP-151 fixed vector | Historical R01 | Corrected R15b | Corrected minus historical |
| --- | ---: | ---: | ---: |
| CORALIE single-dataset log likelihood | −41161.675996341 | −41207.272230376 | −45.596234035 |
| SOPHIE single-dataset log likelihood | −38369.593851325 | −38389.341609068 | −19.747757742 |
| Shared RV GP log likelihood | −57483.970616981 | −57527.857886504 | −43.887269523 |
| Joint LC/RV log likelihood | −271337.034701194 | −271380.921970717 | −43.887269523 |
| Log posterior | −271247.075503379 | −271290.962772902 | −43.887269523 |
| Diagnostic sum of single-dataset log likelihoods | −293384.333931879 | −293449.677923656 | −65.343991777 |

The independent bisection oracle verifies generated planet-only and composed outputs for both instruments, all four quadrants, circular and equal-component controls, axes, low and moderate eccentricity, and the conjunction and extrema relations. The tests also exercise both frozen/free configurations and a non-symmetric informative prior. On the WASP-151 full orbit the RV oracle discrepancy is at most `7.40e-14 km/s`. At the original observation times, the independent dense covariance calculation agrees within `6.55e-11` in log density for individual and shared groups. It uses the exponential-squared and periodic factors with the shared GP period, plus the squared observation errors, instrument jitter, and george 0.4.4's existing `1.25e-12 (km/s)^2` white-noise floor. The first dense check omitted this floor and differed by `4.17e-6` for CORALIE. Including the installed default resolved the mismatch without changing production or relaxing tolerances. [Independent tests](../../tests/architecture_refactoring/test_rv_orbital_convention.py)

Both pandas overlays passed **18 tests**. The two corrected CLI reports were byte-identical (SHA-256 `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`). The WASP-151 prior, photometric means and diagnostic predictions, configuration and parameter metadata matched the pre-fix path. Ingestion matched for all four workloads. HELIOS case records and both EulerCam scientific regressions were unchanged. KI-21 remains separate.

### Reproduce R15b

Use the [R04b environment commands and overlays](#reproduce-r04b), updating `PYTHONPATH` to the checkout being exercised. In the corrected tree run both commands under pandas 2.3.3 and 3.0.0.

```sh
python -m unittest discover -s tests/architecture_refactoring -t .
python -m tests.architecture_refactoring.reader_compatibility --reference corrected > /tmp/lisa-r15b.json
```

For historical verification on pandas 2.3.3, the unchanged `python -m tests.architecture_refactoring.legacy_reference` reproduced `qualified_reference.json` byte for byte from the R04b `68bc766` archive. The unchanged `python -m tests.architecture_refactoring.rv_orbital_convention` from the `ebc2911` archive reproduced the pre-fix R15a JSON byte for byte. Run the latter from its pre-fix tree because it explicitly characterizes the swapped RV output. The corrected tree uses the same oracle in maintained passing tests.

## R05 resolved configuration

R05 qualifies the internal `resolve_run(config_path) -> RunSpec` entry point on the hash-verified single-visit EulerCam fixture. The resolver executes the Python file once per invocation in the caller's working directory. Legacy loaders check independent copies of its recognized sections and resolve the dataset, model, prior and parameter assignments. The resolver reads the selected table with the public LC reader and snapshots its columns in reader order. The original EulerCam fixture and numerical reference inputs are unchanged.

- The snapshot matches every legacy observation column, its numeric dtype, the uncertainty column, native time reference and configured exposure. It records the dataset and instrument-model associations, the named batman orbit and transit, quadratic LD coefficient order, contamination, constant instrument offset and one additive Gaussian jitter model.
- The eleven free identities and fixed contamination match the qualified fixture. Physical metadata specifies days for period and inferior-conjunction epoch, solar density for stellar density, and normalized flux for the offset and jitter. Every marginal prior category and argument agrees with the legacy loaded parameter. A variant ties the two limb-darkening inputs through one canonical parameter and retains a nonzero fixed contamination value.
- A Python variant reads the actual observations through LISA during execution, uses NumPy scalars for data-dependent prior arguments and supplies computed integration settings and explicit batman options. Two independent resolutions return equivalent records with different owned buffers. The execution counter advances once per call. Configuration dictionaries, the input table, source files and shared LISA instrument registrations retain their earlier contents.
- Standard pickle restores the RunSpec in a fresh process with a different working directory after the configuration and observations have been removed. The consumer accesses observation values, assignments, model settings and priors while configuration execution, reader calls and prompts are instrumented to fail. The returned records are equivalent, their buffers are read-only and the consumer directory stays empty.
- The public authoring test completes a file with a missing joint-prior section and successfully rereads it. This exposed an existing retry call to a missing instance method after appending the section. R05 routes that call through the existing configuration source. Noninteractive resolution of the incomplete input reports the missing section and performs no authoring.
- KI-12 remains a legacy file-schema requirement. An empty GP1D mapping passes schema validation and supplies no resolved parameter or uncertainty term. The test removes the key, supplies a nonempty value and selects GP noise to verify the respective diagnostics.
- The regular package setup registers LC and seeds its instrument bucket. EulerCam first use then succeeds with a private default registration. A synthetic empty registry exercises the KI-14 resolver diagnostic. A synthetic registered LC category without instrument instances reaches KI-18 through `Posterior.configure_posterior` and raises `KeyError`. The resolver reports the missing setup before ingestion. The public manager behavior is retained. [Issue register](KNOWN_ISSUES.md)
- Unsupported settings are rejected, including multiple visits, GP noise, active occultation, phase curves or decorrelation, joint priors and higher-order polynomials. Multiplicative jitter is outside R05. The legacy Gaussian loader validates the option without assigning it, so the resolver checks the requested setting as well as the loaded model to avoid silently substituting additive jitter. R11 owns qualification of the other standard Gaussian forms.

### Results and reproduction

Implementation checkpoint `b1bbc84`. On macOS ARM64, Python 3.11.11, NumPy 2.1.3 and SciPy 1.17.1, the maintained suite passed 25 tests on pandas 2.3.3 and 25 on pandas 3.0.0. Seven tests exercise R05. The corrected-reference command succeeded on both overlays and produced byte-identical results to the R15b qualification reports. Both reports have SHA-256 `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`. The historical R01 runner and report, corrected R15b reference and numerical tolerances have no changes in this task. Known legacy generation diagnostics and the RadVel fallback remain visible in the maintained checks. [R05 tests](../../tests/architecture_refactoring/test_resolve_run.py)

Use the qualified Python, pandas package overlays and environment settings in [Reproduce R04b](#reproduce-r04b). Run the following from the R05 checkout with each overlay on `PYTHONPATH`. Use a distinct report path for each overlay, then compare the files with `cmp`.

```sh
python -m unittest -v tests.architecture_refactoring.test_resolve_run
python -m unittest discover -s tests/architecture_refactoring -t .
python -m tests.architecture_refactoring.reader_compatibility --reference corrected > /tmp/lisa-r05.json
```

The sandboxed runs redirected ArviZ's macOS per-user warning cache to the writable scratch cache with a temporary `sitecustomize.py` adapter for `platformdirs.user_cache_dir("arviz", "arviz")`. This was a process environment adjustment outside the checkout.

## R06 parameter layout and binding

R06 ran on `dev` from the approved R05 checkpoint `bf4d7d4`. Implementation checkpoint `d108303` adds deterministic global free slots and build-time local projections over the resolved scientific records. The paired-visit extension keeps the existing Python front end, native observation records, batman transit and additive Gaussian scope. The original R03 fixture builder, its observations and its assertions are preserved. [Layout](../../lisa/posterior/core/parameter_layout.py) · [Paired fixture](../../tests/architecture_refactoring/euler_cam_independent.py)

| EulerCam fixture | Visits | Shared or single-visit astrophysical coordinates | Independent offsets | Independent jitters | Global free | Free per visit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A · R03 single visit | 1 | 9 | 1 | 1 | 11 | 11 |
| B · R03 shared nuisance parameters | 2 | 9 | 1 | 1 | 11 | 11 each |
| C · R06 independent nuisance parameters | 2 | 9 | 2 | 2 | 13 | 11 each |

- Both visit-specific contamination values are fixed in the two-visit fixtures. The physical vector has 12 entries per visit. Aliases retain their local identity and canonical target, while the independent root carries the prior or fixed value. The tests compare the new global and local coordinates with the legacy callable metadata and compare numerical values by identity in their scientific units. They reverse a local requirement order and confirm that the exposed metadata follows its actual positions.
- Independent equivalent resolutions and a reversed record iterable yield equivalent layouts. Reversing the authored dataset list reverses the observation and model records while preserving the parameter identities. Returned arrays can be changed independently of the input vector, separately constructed layouts and serialized RunSpec records.
- An all-fixed resolved EulerCam variant has zero global and local free coordinates and supplies every required physical value. A synthetic scalar transform over explicit dependencies runs once when fully fixed. A varying transform uses its precomputed dependency projection for each evaluation. The tests exercise aliases to both fixed and varying values.
- Construction rejects duplicate canonical definitions, alias chains and cycles, missing roots, unit conflicts, aliases with a second value or prior, unknown or repeated local identities, and inconsistent visit membership. The numerical entry points check the length, shape and float64 dtype. Scientific formulas and sampler integration remain later work.

### C fixture scientific checks

C reuses the hash-verified R03 observations, astrophysical models, frozen contamination values and prior definitions. It removes the two nuisance aliases and gives visit 1 its own copies of the normal flux-offset prior and uniform additive-jitter prior. The circular and eccentric points retain visit 0's R03 nuisance values. Visit 1 uses an offset larger by 0.003 and a jitter larger by 0.001 in normalized flux.

| Point | Visit 0 log likelihood | Visit 1 log likelihood | Joint log likelihood | Joint log prior |
| --- | ---: | ---: | ---: | ---: |
| Eccentric | -7066.8240034970295 | -6429.057229660448 | -13495.881233157477 | 34.470272296609494 |
| Circular | -6892.131534510578 | -6229.767808782681 | -13121.899343293258 | 35.81283700849716 |

The existing legacy evaluators and comparison harness established the reference means, normalized densities, Gaussian membership and posterior blobs. The independent Gaussian oracle used each observation's quoted error and the jitter bound from C's local projection. It agreed per visit and jointly under the existing tolerances. The marginal prior sum had 13 terms. With the nuisance values set equal, C reproduced B's means, residuals and joint likelihood for both orbital points. Changing the shared radius ratio changed both visit projections and transit means. Perturbing either offset moved only its visit's mean by the expected amount. Perturbing either jitter changed only its visit's likelihood and left both means unchanged. The original point reproduced after the perturbations. [Maintained tests](../../tests/architecture_refactoring/test_parameter_layout.py)

### KI-07 legacy construction diagnostics

A scoped probe wrapped `FunctionBuilder.add_parameter` and `add_variable_to_ldict` at legacy construction, classifying repeated parameters by canonical object identity and repeated time bindings by the equality of each complete array. It observed 2 equal-copy `t` bindings for A, 2 `t` plus 1 `l_t` each for B and C, and 9 `t` plus 3 `l_t` for WASP-151. The HELIOS probe found 6 repeat registrations through alias roots with `exist_ok=True`. B had 3 alias-root repeats, of which 2 emitted warnings. C had no alias-root repeats and shared the same 21 repeated astrophysical-object registrations as B. WASP-151 had 4 alias-root and 122 same-object repeats, with 4 warnings across them. No sampled repeat paired distinct same-name parameter objects or different time values.

The time helper requests data arrays during legacy construction. The variable builder's equal-copy branch still emits the “different content” message when overwrite is disabled despite the equal values. The repeat parameter registrations use shared objects or configured aliases. The legacy generator retains these diagnostics. R06 consolidates repeated bindings only when they use the same local role and object, validates canonical targets and rejects conflicting declarations. Its runtime path holds only positional mappings and constants. [Time helper](../../lisa/posterior/core/model/datasimulator_timeseries_toolbox.py#L27) · [Legacy variable registration](../../lisa/tools/function_from_text_toolbox.py#L353) · [Historical evidence](VALIDATION.md#existing-failures-and-diagnostics)

### Warmed projection and binding costs

Measured on qualified macOS ARM64 with Python 3.11.11, NumPy 2.1.3, SciPy 1.17.1 and pandas 2.3.3. The settings use one numerical thread. The R04 timing helper calibrated each callback against a 100 ms batch target and retained seven warmed samples with cyclic GC disabled. Times include Python dispatch, NumPy allocations and validation of vector shape and dtype. A callback covers all visits of its fixture. Binding alone starts with pre-gathered local vectors. Combined timing gathers and expands each vector together. [Raw R06 samples](../../tests/architecture_refactoring/benchmark_results/parameter_layout_macos_arm64.json)

| Fixture | R04 synthetic four gathers, µs | R06 gather, µs | R06 physical binding, µs | R06 gather and bind, µs |
| --- | ---: | ---: | ---: | ---: |
| A | 0.41 | 0.373 [0.370–0.376] | 0.529 [0.527–0.538] | 0.762 [0.757–0.770] |
| B | 0.40 | 0.610 [0.605–0.625] | 0.922 [0.919–0.931] | 1.394 [1.381–1.419] |
| C | — | 0.610 [0.604–0.611] | 0.937 [0.936–0.944] | 1.410 [1.399–1.418] |

R06 columns report median and full batch range. The R04 controls are four bare indexed NumPy gathers of legacy callable vectors. R06 measures actual visit bindings, including construction of their physical input arrays. The workloads and gather counts differ. These samples characterize overhead without asserting a performance threshold. Formal posterior performance remains R09. [R04 projection control](VALIDATION.md#results-on-apple-m3)


### Maintained regression qualification

The maintained suite passed 32 tests on pandas 2.3.3 and 32 on pandas 3.0.0, including seven R06 tests. The corrected-reference command succeeded on both overlays and matched each approved R15b output byte for byte. Both reports have SHA-256 `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`. The comparison policy, R03 fixtures and numerical assertions, corrected R15b records and immutable historical R01 records were preserved. R05's analysis of serialized RunSpec records remains covered by the maintained independent-process test in the current revision.

### Reproduce R06

Use the qualified Python, pandas overlays and numerical environment from [Reproduce R04b](#reproduce-r04b). Run the tests and corrected-reference command on each overlay with a distinct output file for comparison. Run the warmed benchmark serially under pandas 2.3.3. The sandboxed runs reused the R05 scratch redirection for ArviZ's per-user warning cache.

```sh
python -m unittest -v tests.architecture_refactoring.test_parameter_layout
python -m unittest discover -s tests/architecture_refactoring -t .
python -m tests.architecture_refactoring.reader_compatibility --reference corrected > /tmp/lisa-r06.json
python -m tests.architecture_refactoring.benchmark_parameter_layout
```

## R07 configured batman transit

R07 ran on `dev` from the approved R06 checkpoint `599c912`. Implementation checkpoint `9899fc4` adds the in-package `("transit", "batman")` factory and the observed-grid primary component. Construction reads the RunSpec visit records and binds the required nine physical inputs through R06. The legacy generator, default Posterior, R03 fixtures and comparison tolerances are preserved. [Factory and evaluator](../../lisa/posterior/exoplanet/model/gravgroup/configured_transit.py)

### Generated component and installed library

The captured observed-time `b_tr` function assigns `t0 = tic` on the original day origin and calculates `inc = degrees(acos(cosinc))`, `e = sqrt(ecosw**2 + esinw**2)` and `omega = degrees(atan2(esinw, ecosw))`. The latter keeps the named batman convention characterized in R15a. LISA's `getaoverr` converts period in days and transit density in solar density units to `a/Rstar` with its existing eccentric correction. Batman receives the radius ratio and both quadratic coefficients in their original order as `u = [ldc1, ldc2]`. These coefficients directly describe the law `I(mu)/I(1) = 1 - u1*(1-mu) - u2*(1-mu)**2`. The reported component is relative flux minus one. Its observation times and epoch share the native time origin. For supersampling greater than one, batman averages its evenly spaced native exposure subsamples between the two exposure edges. [Angle evidence](RV_ORBITAL_CONVENTION.md) · [Generated component](../../lisa/posterior/exoplanet/model/gravgroup/datasim_creator_lc.py#L2201) · [Density conversion](../../lisa/posterior/exoplanet/model/convert.py#L296)

Installed batman-package 2.5.3 creates the supersampled grid in `TransitModel.__init__`. `light_curve` refreshes its projected separation for changed orbital state and supplies the current radius and coefficients to the quadratic kernel. A native call trace confirmed that a change in radius and LD alone changed flux without recomputing separation, while an orbit change recomputed separation. The R07 evaluator creates one private TransitModel and TransitParams per visit and reuses them across serial calls. It precomputes the inclination, eccentricity pair and scaled axis when their dependencies are entirely fixed.

The legacy guard `a/Rstar < 1.5/(1-e) + Rp/Rstar` and an evaluation-time native RuntimeError both yield a vector of negative infinities. Valid missed transits yield zero perturbation. Outside the finite elliptic input domain, R07 reports ValueError before sending invalid coordinates to batman. The legacy raw component showed inconsistent behavior for out-of-domain coordinates, including a divide-by-zero exception for `e=1`, NaNs above one, and numerical flux for negative density or period. Those out-of-domain outputs are outside the qualified parity contract.

### Scientific and state qualification

- The matched legacy functions are the generated `b_tr` callables with the observed grid already bound. The comparison harness maps names using each callable's own order. A, B and C cover five qualified visit/configuration pairs with 148 or 177 rows. Each circular and unequal-component eccentric reference produces a nonconstant transit. Perturbations exercise period, epoch, density, inclination, radius, each LD coefficient and an unequal-component eccentric orbit in a different quadrant.
- A complementary deterministic grid spans both contacts and uses nonmonotonic row order, seven exposure subsamples and the R03 exposure of 0.02043402778 days. The result matches the actual generated supersampled component and an explicit average of seven point predictions on each exposure. Ingress and egress differ measurably from instantaneous predictions while retaining zero out-of-transit flux.
- Both mixed and all-fixed bindings preserve the named physical values and outputs. The measured fixed eccentricity and density conversions each run once. For the all-fixed R07 component, all nine values are supplied in the corresponding free legacy vector at the same physical point due to the fixed-LD issue below.
- Repeating identical inputs, alternating A/B/A and B/A/B, and recovering after guard failures, RuntimeError and rejected inputs restored the expected predictions. Separate evaluators and visits retained independent native state. Input vectors, earlier outputs and resolved records retained their values. A pickle-round-tripped RunSpec built and evaluated after the original sources were removed and the legacy instrument registry was cleared. The test disabled the configuration, observation reader and generated-code paths during that build and evaluation. [Maintained tests](../../tests/architecture_refactoring/test_configured_transit.py)

### KI-22 legacy limb-darkening bindings

The generated batman preamble constructs its LD list by concatenating text from `FunctionBuilder.get_text_4_parameter`. A fixed coefficient returns a float and raises TypeError during concatenation. With `duplicates['A_LDNG_ldc1'] = ['A_LDNG_ldc2']`, the emitter's default parameter listing skips the aliased coefficient. The resulting single-element list raises IndexError in installed batman's quadratic evaluation. R07 supports fixed LD from resolved physical values. It rejects aliased LD until the scientific contract is qualified and retains both legacy findings for separate owner disposition. [Emitter](../../lisa/posterior/exoplanet/model/gravgroup/datasim_creator_lc.py#L2248) · [Issue register](KNOWN_ISSUES.md)

### Initialization and warmed transit timing

Two serial benchmark runs used qualified macOS ARM64, Python 3.11.11, pandas 2.3.3, batman-package 2.5.3 and the one-thread launch settings. Each repeats five warm-process builds and seven calibrated batches per operation with a 100 ms calibration target. The legacy and configured hot callbacks alternate identical named inputs. The alternate changes period, epoch, density, radius and the quadratic coefficient so the tests include orbital separation refresh and coefficient updates. The reference is the direct observed-grid generated component for the same visit and uses its already initialized batman model. [Benchmark command](../../tests/architecture_refactoring/benchmark_configured_transit.py) · [Raw samples from both runs](../../tests/architecture_refactoring/benchmark_results/configured_transit_macos_arm64.json)

| Operation | R03 visit 0 (148 rows), µs | R03 visit 1 (177 rows), µs |
| --- | ---: | ---: |
| Configured initialization from resolved inputs | 35.62 [33.29–59.04] | 47.29 [32.21–84.46] |
| Legacy generated LC family initialization | 2997.88 [2854.08–3390.29] | 3322.19 [2946.79–4626.96] |
| Configured global-to-local projection | 0.24 [0.23–0.25] | 0.25 [0.24–0.36] |
| Configured local-to-physical binding | 0.39 [0.38–0.41] | 0.44 [0.40–0.59] |
| Configured transformations, guard and transit from physical inputs | 22.90 [22.08–52.10] | 26.61 [25.07–41.34] |
| Configured transit from local inputs | 23.01 [22.69–27.55] | 26.52 [25.93–34.05] |
| Legacy transit from local inputs | 22.26 [21.67–28.20] | 25.09 [24.72–25.58] |
| Configured projection, binding and transit from global inputs | 24.65 [22.97–37.97] | 26.46 [25.84–28.44] |
| Legacy projection and transit from global inputs | 24.35 [22.06–27.96] | 24.92 [24.70–26.45] |

The table shows pooled medians and full sample ranges. The configured initialization includes transit binding and native construction from RunSpec with a prebuilt layout. The legacy initializer reads the observation grid, generates the LC family, and initializes its native models before selecting `b_tr`. The two initialization workloads therefore have different scope. The global legacy timing includes a precomputed positional gather. Each operation was measured in its own batches, so medians are not additive. The warm timings show a small configured overhead at the pooled local-input medians and run-to-run variation, with formal posterior performance left to R09.

### Maintained regression qualification

A comparison trace counted 58 finite legacy comparisons over 9,164 flux values with maximum absolute difference zero. Geometry sentinels and output masks also matched. The maintained suite passed 39 tests on pandas 2.3.3 and 39 on pandas 3.0.0, including seven R07 tests. Both corrected-reference reports matched approved R15b output byte for byte with SHA-256 `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`. The original R03 fixtures and R01 and R15b inputs, assertions and reports retain their provenance.

### Reproduce R07

Use the qualified Python, pandas overlays and numerical environment from [Reproduce R04b](#reproduce-r04b). Run the tests and corrected-reference command on each overlay with a distinct output file for comparison. Run the benchmark serially under pandas 2.3.3. The sandboxed runs reused the R05 scratch redirection for ArviZ's per-user warning cache.

```sh
python -m unittest -v tests.architecture_refactoring.test_configured_transit
python -m unittest discover -s tests/architecture_refactoring -t .
python -m tests.architecture_refactoring.reader_compatibility --reference corrected > /tmp/lisa-r07.json
python -m tests.architecture_refactoring.benchmark_configured_transit
```

## R08 configured EulerCam posterior

R08 ran on `dev` from the approved R07 checkpoint `707375e`. Implementation checkpoint `f6eea7a` introduces the opt-in `ConfiguredPosterior(spec)`, which binds an R06 layout, R07 transit instances, dataset-level Gaussian terms and scalar marginal priors from the resolved records. All entry points consume a float64 vector of shape `(n_global_free,)` in canonical order and metadata units. Predictions expose a visit's planetary identity, transit perturbation, composed mean and data-minus-mean residual. The scientific engine and its blob adapter are sampler-independent. [Implementation](../../lisa/posterior/core/configured_posterior.py)

### Equations and failure contracts

The captured generated EulerCam component with contamination 0.125 used the order `(1 * (1 + batman_flux - 1)) * (1 - 0.125) + offset`. R08 composes the R07 zero-baseline perturbation `dF` as `(1 + dF) * (1 - contamination) + offset`. Transit geometry rejection propagates before these operations, including at a contamination fraction of one. Arrays follow native observation row order. The contamination fraction is dimensionless, and the transit flux, offset, observation, residual, quoted error and jitter use normalized flux.

For each Gaussian visit, `v = quoted_error**2 + jitter**2` and `r = observed_flux - mean`. The contribution is `-0.5 * sum(r**2/v + log(2*pi*v))`. The log variance depends on jitter and is included per observation. Bind the quoted variance once. The legacy emitted calculation first takes its square root, then squares it in the terms of the normalized density. The independent R03 oracle works directly with variance. Distinct visits keep independent Gaussian scores even when they read one shared jitter coordinate.

The two in-package scalar log-density factories are UniformPrior and NormalPrior. Both factory outputs include their support endpoints. Uniform contributes `-log(vmax - vmin)` on its support. The bounded normal uses its Gaussian log density on the configured bounds without division by the support probability. Fixed parameters consume no density slots and aliases use the density of their single canonical free root. Construction validates each independent marginal declaration. Supported prior and likelihood evaluations can be invoked separately, including a finite likelihood at negative jitter outside its uniform prior.

The generated joint posterior returns a scalar or `(posterior, likelihood, prior)`, with `(-inf, None, None)` on prior rejection. A finite prior with rejected geometry yields `(-inf, -inf, prior)`. The configured scalar and blob adapter preserve those cases. A nonfinite prior skips every visit. The configured density boundary maps nonfinite means, invalid variance, and invalid R07 physical inputs to `-inf`. This makes standalone scoring explicit when unsupported inputs would yield NaNs or exceptions in the raw generated likelihood. Model diagnostics retain the close-orbit sentinel or the R07 domain exception. A valid missed transit has a zero perturbation and a finite likelihood on R03. Wrong vector shape or dtype raises ValueError.

### Scientific parity and ownership

The maintained comparison uses the direct observed-grid generated transit, composed means and residuals, every marginal prior, per-visit and joint likelihood, and the scalar and blob posteriors at named physical coordinates. It checks eleven canonical free coordinates in A, eleven in B, and thirteen in C. The six baseline circular and eccentric blob comparisons differed by at most `2.55e-11` in natural-log density. Orbital and LD perturbations, nonzero fixed and varying contamination, and independent offset and jitter perturbations pass the existing tolerances. The per-visit and joint densities also agree with the independent R03 Gaussian calculation. Shared astrophysical changes affect both visits. Tied nuisances affect both B visits, while the independent C nuisance affects its visit. Shared priors appear once. The all-fixed control has an empty input, zero log prior and the same likelihood at the matching physical point.

Tests exercised A/B/A and B/A/B, invalid-to-valid recovery, a nonfinite model output, preservation of input vectors and earlier arrays, and separate posterior instances. Construction and evaluation also succeeded from a pickle-round-tripped RunSpec after removing both sources and clearing legacy instrument setup. The test disabled the prior registry, reader, configuration and source-generation paths. A structural same-grid test binds two planetary transit instances to one stellar density and the same ordered LD slots while using distinct planetary parameters and native state. It exercises no multi-planet composition. R10 owns that composition and representative legacy multi-planet regression, including per-planet views. [Maintained tests](../../tests/architecture_refactoring/test_configured_posterior.py)

KI-22 remains open for the legacy emitter. The resolver can encode LD aliases and the positional layout can expand them. R07's explicit factory guard is a qualification restriction because the generated quadratic component omits aliased coefficients and fails before producing a usable reference. The owner accepted fixed LD support in R07. R10 will qualify aliased coefficients for the configured backend. [Issue register](KNOWN_ISSUES.md#known-issues)

### Warmed R08 benchmark

Qualified macOS ARM64, Python 3.11.11, pandas 2.3.3 and batman-package 2.5.3 with numerical threads set to one. Each case repeats five warm-process builds and seven calibrated batches per operation using the R04/R06/R07 helper and a 100 ms calibration target. Candidate and legacy callbacks alternate equivalent physical vectors varying epoch, radius and jitter. The legacy scalar and blob callbacks are the generated path's respective adapters. Their local vectors were prepacked. The configured methods start from the canonical global vector and project internally.

| Initialization, median ms | A | B | C |
| --- | ---: | ---: | ---: |
| Resolve configuration | 16.637 | 29.009 | 29.317 |
| Configured scientific build from RunSpec | 0.236 | 0.222 | 0.270 |
| Legacy configuration | 19.557 | 31.839 | 32.229 |
| Legacy function family build | 14.200 | 23.141 | 25.814 |

| Warmed operation, median µs | A configured / legacy | B configured / legacy | C configured / legacy |
| --- | ---: | ---: | ---: |
| All configured projections and bindings | 2.04 / — | 4.05 / — | 4.05 / — |
| Composed model | 25.73 / 25.58 | 52.98 / 49.85 | 53.54 / 52.01 |
| Prior | 2.72 / 2.44 | 2.75 / 2.47 | 3.26 / 2.92 |
| Likelihood | 30.83 / 38.54 | 65.65 / 74.68 | 68.43 / 80.26 |
| Scalar posterior | 34.04 / 41.85 | 70.94 / 79.34 | 70.97 / 83.11 |
| Posterior with blobs | 33.76 / 41.81 | 70.91 / 80.82 | 70.80 / 81.32 |

Projection and binding time exercises all actual transit, baseline and jitter bindings without scientific evaluation. Model timing includes the configured transit and baseline bindings. Legacy build includes its wider diagnostic function family and normal reader work. Resolution includes input reads and RunSpec creation. Each warmed operation has its own batches, so the medians are not additive. These measurements characterize R08. Formal end-to-end performance qualification remains R09. [Raw timing samples](../../tests/architecture_refactoring/benchmark_results/configured_posterior_macos_arm64.json)

### Maintained regression qualification

The maintained suite passed 46 tests on both pandas 2.3.3 and 3.0.0, including seven R08 tests. The corrected-reference command succeeded on both overlays and matched approved R15b byte for byte with SHA-256 `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`. The qualified R03 fixtures, input manifests, historical R01 evidence, comparison thresholds and corrected R15b references retain their provenance.

### Reproduce R08

Use the qualified Python, pandas overlays and numerical environment from [Reproduce R04b](#reproduce-r04b). Run the tests and corrected-reference command on each overlay. Run the benchmark serially under pandas 2.3.3.

```sh
python -m unittest -v tests.architecture_refactoring.test_configured_posterior
python -m unittest discover -s tests/architecture_refactoring -t .
python -m tests.architecture_refactoring.reader_compatibility --reference corrected > /tmp/lisa-r08.json
python -m tests.architecture_refactoring.benchmark_configured_posterior
```

## R09 independent qualification

R09 reviews the approved R05–R08 implementation on `dev` from `be961be`. The bridge is `Posterior.from_config(path, backend="configured")`. This calls the existing resolver and configured constructor. Omitting the backend selects the legacy function family. The configuration remains executable Python and progressive authoring remains available through the existing facade. New qualification code is confined to the reference, diagnostic, reconstruction and timing paths. [Public entry](../../lisa/posterior/core/posterior.py) · [Gate scope](IMPLEMENTATION_PLAN.md#milestone-a--single-transit-proof)

### Architectural assessment against D01–D06

| Decision | Qualified evidence and boundary |
| --- | --- |
| D01 · Construction and execution | The resolver executes the Python source, uses shared configuration checks, and snapshots numeric columns and scalar/tuple definitions. Scientific construction takes resolved records and selects the batman factory before the first evaluation. Local gathers, constants and transformations use positional bindings. The evaluator owns its batman parameters and model per visit. Runtime visits compose and score directly with the bound components. The R06 aggregate `bind_visits` path remains a projection qualification helper. Runtime component selection and ordering use the narrower `layout.bind` interface. |
| D02 · Configuration and metadata | Authoring and read-only resolution share loaders. Resolution supplies independent copies of recognized sections, isolates the instrument registry during loading, and releases the legacy objects. Deterministic canonical ordering is independent of dataset order. Local order derives from the science role and bound identities. The supported simple aliases, freezes and derived dependencies have structural checks. Sampler states and future persistence must use the actual published layout. The resolved dataclasses and Python pickle serve the present same-code reconstruction contract. |
| D03 · Predictions and dependence | The single primary perturbation is separate from the visit's reference level, contamination and offset, and the Gaussian term owns its quoted variance. In A/B/C, one visit is scored per instrument model. B shares nuisance values via canonical slots while scoring both visits independently. C has distinct nuisance values and scores. The current score loop computes and scores one visit at a time. Shared residual adjustments or common GP groups will need a prediction pass over their dependencies before scoring. The proposed group interface can keep the posterior and sampler contracts. |
| D04 · Worker-local construction | RunSpec contains the input columns and resolved settings, while native models, compiled bindings and marginal closures are built per evaluator. The fresh-interpreter check reconstructs two engines from plain data with the sources removed. Package import still initializes the legacy setup and wider dependencies. R25 must qualify spawn initialization, thread settings, result ordering, bounded failure/interrupt cleanup and transport. |
| D05 · Statistical and sampler boundary | Independent prior and likelihood methods use the same canonical coordinates as the scalar posterior and the numeric/optional blob adapter. Gaussian likelihood is normalized and separable in the proof. Priors contribute once per free canonical root. Prior families, their required argument order, draws and transforms belong to the prior migrations. Current normalization implications are recorded below. |
| D06 · Explicit compatibility | Named-vector comparisons preserve fixture provenance and approved tolerances. The opt-in engine diagnoses active unsupported settings before evaluation. The remaining production scientific families and diagnostics continue on the legacy path and retain their scheduled acceptance tasks. |

### Extensibility and classified findings

| Classification | Evidence and consequence | Disposition |
| --- | --- | --- |
| Nonblocking implementation concern | The same-grid multi-planet structural control builds two batman models and two parameter objects with one stellar density and ordered LD slots plus distinct planetary slots. Changes in planet c leave planet b intact. Shared stellar changes reach both, and interleaving restores both base predictions. The visit composer and diagnostic record currently hold one transit, and the transit record carries dataset calibration references. | In R10, group components by dataset and apply calibration once after aggregating contributions. Separate per-dataset calibration from individual model records and retain per-component identities. The existing factory, layout and global callbacks can serve that design. Qualify whole and planet-only multi-planet parity on representative legacy configurations. |
| Known limitation of the qualified subset | The resolver accepts one or two visits of one target and instrument, with distinct instrument models and shared astrophysics. Different visits and implementations are identified separately from canonical stellar, planetary and instrument parameters. Shared bandpass LD and independent planetary inputs can use existing name bindings. Aliased LD is representable but rejected explicitly by the current factory. | R10 covers further visits/instruments, bandpass LD, aliased LD, calibration and per-planet outputs. R12–R14 extend the component model for eclipse masking and phase contributions, which need explicit flux composition rules. |
| Nonblocking implementation concern | The proof's visit association and per-visit score loop are intentionally specialized. Component bindings leave room for multiple model instances of one implementation. The current resolved records for transits and Gaussians have no common GP membership or dependency-only observations, and no separate shared residual adjustment stage. | Use R15/R16 for joint LC/RV/IND records, R19–R21 for independent/common covariance groups, and R22/R23 for scheduled ordered residual operations. Declare scored and read datasets independently, including shared hyperparameters without group merger. Qualify common groups against corrected legacy covariance references. |
| Deferred scientific or architectural development | Currently `ParameterLayout` uses each root's marginal prior to mark a sampled slot. A joint-only coordinate will need free status independent of marginal participation, and a joint density will need its own ordered binding. The bounded normal log density and draws agree on measure only after accounting for the retained mass. | Address joint and transformed terms in R18a/R18b. A future nested sampler can reuse the likelihood and layout after prior normalization, support and transforms have their own acceptance. Preserve the convention in R09. |
| Nonblocking implementation concern | Legacy setup happens at package import, and the parent resolver temporarily uses shared framework configuration infrastructure. Scientific evaluation owns no such state. Resolved inputs are pickleable within the qualified code/environment, and no durable or portable schema was established. | In R25 initialize via the resolved-data construction boundary and measure fresh-worker imports. Let R26 and R24 handle sampler persistence and analysis compatibility in their own tasks. |
| Deferred scientific or architectural development | KI-06 affects a HELIOS single-draw initialization with joint priors. Fixed-vector R25 supplies named coordinates, so it has no dependency on that shape issue. | R25a investigates KI-06 for the approved disposition required before R26. R26 retains its independent dependencies on R25 and R25a. |

### R09 statistical conventions

EulerCam jitter is an additive standard deviation in normalized flux. The variance and Gaussian density are defined in the R08 equations above. R09 checks with a rowwise scalar sum that includes `log(2*pi*v)` at every datum. With additive jitter, negating jitter preserves the standalone Gaussian score. Prior support can reject that same sampled point. Canonical fixed values provide physical inputs without marginal density terms, and B's shared free nuisance values contribute one offset prior and one jitter prior. Scalar Uniform and Normal density closures include both support endpoints. The separate legacy array-prior methods have differing endpoint behavior. Qualification uses the scalar closures that actually enter the posterior.

The bounded normal closure computes the ordinary normal density inside the configured support. Its integral is `Z = Phi((upper - mu)/sigma) - Phi((lower - mu)/sigma)`. The EulerCam inclination case has `Z ≈ 0.5`, so the normalized truncated log density is higher by `log(2)`. The existing rejection draws have the conditional distribution. With fixed limits and hyperparameters the constant cancels in within-run Metropolis ratios and the normalized posterior over the same fixed coordinates. A predictive or evidence calculation must use the intended normalized prior measure, especially across different supports or if the support probability depends on other fitted parameters. The density, draws and future prior transformations must use consistent measures in the prior and nested-sampling tasks. [KI-23](KNOWN_ISSUES.md)

Prior failure skips scientific scoring and yields scalar `-inf` or `(-inf, None, None)`. Model rejection with a finite prior yields `(-inf, -inf, prior)`. Standalone likelihood maps invalid transit domain and nonfinite density to `-inf`. Array shape or dtype mismatches raise ValueError. An observed-grid model diagnostic can retain the transit sentinel or raise a geometry exception. Recovery, returned-array ownership, equivalent resolved records and alternating vectors are covered separately.

### Independent scientific results

A uses one 148-row visit and 11 free coordinates. B and C use the same two 148- and 177-row visits, with 11 tied and 13 independent coordinates respectively. The oracle reads explicit physical names and the fixture's prior/calibration declarations. It constructs a fresh batman model from independently calculated eccentricity, periastron angle, inclination and scaled axis. It checks row-ordered transit, mean and residual arrays, each normal/uniform prior formula including support, independent normalized Gaussian scores per visit, joint likelihood, scalar and all three blob fields. The A variant has fixed contamination 0.125 and sampled offset 0.021. R07 retains its dense-grid exposure and fixed-LD tests. R08 retains the all-fixed and free-contamination controls.

| Maximum absolute configured/legacy difference | A | B | C |
| --- | ---: | ---: | ---: |
| Transit perturbation, normalized flux | 0 | 0 | 0 |
| Composed mean and residual, normalized flux | 2.22e-16 | 2.22e-16 | 2.22e-16 |
| One marginal prior, natural log | 0 | 0 | 0 |
| Total prior and prior blob, natural log | 3.55e-15 | 3.55e-15 | 7.11e-15 |
| Single visit likelihood, natural log | 1.18e-11 | 1.46e-11 | 1.27e-11 |
| Joint likelihood, scalar posterior and their blobs, natural log | 1.18e-11 | 2.55e-11 | 2.00e-11 |
| Nearby posterior change, natural log | 1.73e-11 | 2.91e-11 | 1.64e-11 |

Across the nine circular, unequal-component eccentric and nearby points, the configured/oracle discrepancies were at most `1.45e-15` for transit, `1.56e-15` for mean or residual, `8.89e-16` for a marginal prior, `1.07e-14` for total prior, `7.28e-12` for a visit score and `1.28e-11` for joint likelihood, scalar or posterior blob. Nearby configured posterior changes were about 2652.51, 5852.68 and 2084.67 natural-log units, agreeing with the independent oracle within `1.10e-11`. The held reference input is illustrative and far from a fitted optimum. The numerical policy is the approved R02/R03 policy.

The deliberate-failure controls detect swapped eccentricity-component binding, shifted composed mean/residual, duplicated total prior, missing Gaussian log variance/normalization and collapsing two visit scores under one visit name. These are comparison-harness controls against real outputs. The independent oracles check the calculations themselves. Other maintained regression coverage detects C nuisance leakage, B shared nuisance failure, transit support, exposure integration, incorrect output order and covariance grouping in the legacy fixtures. Extension tests are still required for multi-planet flux composition, shared GP covariance and shared residual predictions. [R09 qualification tests](../../tests/architecture_refactoring/test_r09_qualification.py)

### Public construction and state isolation

The public test exercises both backend selections on executable configurations, verifies one execution for the configured backend and checks a scalar through the default legacy facade. Unsupported active phase, eclipse, decorrelation, joint prior, GP noise and multiplicative jitter cases raise named diagnostics. Missing required configuration fails without an authoring prompt or file edit, and unknown backend names fail at selection. R05 already qualifies data-dependent executable Python and progressive authoring through the existing facade.

The R08 in-process control denies configuration, file access, registry lookup and source generation, checks earlier arrays and inputs, and checks both call orders. R09 additionally takes independently resolved equivalent records, serializes with standard pickle, removes original files by closing the fixture, and starts a fresh interpreter in an empty directory. With the instrument registry cleared and legacy configuration, data, generated function and input hooks disabled, two engines build their own batman state. Their A/B/A and B/A/B blobs exactly reproduce serial parent results and ordered metadata. Invalid prior rejection followed by valid calls also succeeds. The test starts an ordinary interpreter, and the process pool and sampler remain R25/R26 work. [State-isolation tests](../../tests/architecture_refactoring/test_configured_posterior.py) · [Fresh-interpreter test](../../tests/architecture_refactoring/test_r09_qualification.py)

### Serial performance qualification

Controlled runs used macOS 26.7.3 ARM64, Python 3.11.11, pandas 2.3.3, NumPy 2.1.3, SciPy 1.17.1, Accelerate and batman-package 2.5.3. The five numerical-library thread settings were one and the hash seed was 77. Each configuration used the same hash-verified input files and named float64 vectors for both engines. Benchmarks ran serially before the regression suite. There were five fresh starts per case and backend, ten warm-process builds, and two independent hot runs with seven calibrated batches apiece per operation and regime. Calibration targeted 100 ms per batch. The benchmark alternates backend order and uses the R04/R08 helper for warm timing. The full raw distributions include outliers. [Raw timing samples](../../tests/architecture_refactoring/benchmark_results/r09_eulercam_macos_arm64.json)

The bare interpreter launch median was 17.38 ms (17.33–17.91). Fresh package imports overlapped across backends, with an overall 2.59–3.65 s span. The additional configured modules took about 9 ms by case median. These are new-interpreter imports with a warm filesystem cache. Configuration timings include sixteen legacy executions versus one configured execution. Configured resolution reads each observation table once. Scientific build consumes RunSpec with zero additional reads. The legacy build includes the wider diagnostic function family and loaded the 1-visit and 2-visit tables 17 and 34 times respectively. Standalone staging and Python process teardown are outside the stage table. The construction figures therefore describe different responsibilities. Rows report medians.

| Stage (ms) | A legacy / configured | B legacy / configured | C legacy / configured |
| --- | ---: | ---: | ---: |
| Package import, fresh interpreter | 2629.795 / 2642.375 | 2714.513 / 2677.084 | 2813.226 / 2792.886 |
| Additional configured imports | 0.000 / 8.536 | 0.000 / 9.508 | 0.000 / 8.944 |
| Configuration and resolution, cold | 19.750 / 16.928 | 32.768 / 31.096 | 32.397 / 30.309 |
| Script execution within cold resolution | 6.027 / 0.419 | 6.991 / 0.500 | 7.110 / 0.505 |
| Scientific build, cold | 14.758 / 0.254 | 25.651 / 0.345 | 25.950 / 0.341 |
| First scalar evaluation after build | 0.094 / 0.077 | 0.151 / 0.144 | 0.146 / 0.125 |
| Configuration and resolution, warm | 20.497 / 16.750 | 32.703 / 29.894 | 32.677 / 29.447 |
| Scientific build, warm | 13.724 / 0.223 | 23.591 / 0.285 | 24.782 / 0.289 |

In the warmed table, each backend starts in its native global sampler order. Each legacy complete posterior takes that order directly. The legacy model receives a precomputed positional gather because it takes a narrower vector. Its separate projection control measures that gather. The configured projection control includes all three actual per-visit gathers and physical expansions (transit, baseline, jitter). It estimates about 5.5–6.0% of the alternating scalar cost and 10.8–11.0% of the repeated scalar cost. Those controls have different contents. Configured model timing includes the transit and baseline bindings. Legacy and configured likelihood timing includes the scientific mean and Gaussian score. The full scalar and blob timings are matched workloads. The timed callback call and vector selection are common to both backends. Brackets give full pooled batch ranges for the posterior rows. The raw samples give per-operation spread and individual calibrated iteration counts.

| Repeat (µs/call) | A legacy / configured | B legacy / configured | C legacy / configured |
| --- | ---: | ---: | ---: |
| Projection | 0.33 / 2.17 | 0.32 / 4.12 | 0.32 / 4.13 |
| Model | 10.39 / 10.59 | 17.83 / 21.12 | 17.95 / 21.09 |
| Prior | 2.59 / 2.80 | 2.57 / 2.78 | 2.92 / 3.13 |
| Likelihood | 25.12 / 17.36 | 43.93 / 34.37 | 44.86 / 34.33 |
| Scalar | 28.88 [28.67–29.31] / 20.10 [19.91–38.19] | 48.60 [47.99–74.18] / 37.36 [36.95–38.29] | 48.81 [47.97–69.32] / 38.17 [37.43–41.82] |
| Blob | 28.75 [28.25–29.59] / 20.28 [19.74–34.02] | 48.05 [47.63–49.09] / 37.56 [36.72–102.91] | 49.25 [48.50–50.20] / 38.13 [37.75–38.73] |

| Alternate (µs/call) | A legacy / configured | B legacy / configured | C legacy / configured |
| --- | ---: | ---: | ---: |
| Projection | 0.32 / 2.18 | 0.32 / 4.09 | 0.32 / 4.09 |
| Model | 26.56 / 26.77 | 53.99 / 57.23 | 53.86 / 57.65 |
| Prior | 2.59 / 2.79 | 2.57 / 2.79 | 2.91 / 3.13 |
| Likelihood | 41.39 / 33.42 | 80.28 / 70.95 | 80.64 / 70.65 |
| Scalar | 45.23 [44.82–45.85] / 36.52 [36.15–36.79] | 84.69 [84.03–97.90] / 74.13 [73.52–148.23] | 84.44 [84.18–85.42] / 74.33 [73.85–92.38] |
| Blob | 45.13 [44.35–45.95] / 36.29 [36.08–36.82] | 84.83 [83.99–139.69] / 74.13 [73.24–75.40] | 84.82 [83.92–334.82] / 74.37 [73.54–76.61] |

Both complete posterior interfaces met the serial objective on these fixtures. Pooled medians improved by about 12–20% with alternating vectors and 22–30% with repeated vectors. Each individual run's median showed an improvement despite wide occasional outliers. Standalone priors had a small repeatable slowdown of roughly 0.2 µs (pooled 7–9%). The standalone two-visit mean was 16–19% slower in repeated-vector runs (about 3.2 µs) and 5.5–7.6% slower on alternation. A's mean stayed within about 2.5%. Repeated points exercise batman's separation cache, so binding and composition form a larger fraction of a short evaluation.

The generated Gaussian path gathers by instrument model and formats group parameters, predictions and dataset arguments. It computes quoted error squared and jitter squared on each call, then takes a square root and scores with the resulting standard deviation. It concatenates observation, simulated and error arrays in the generated contribution. The configured Gaussian binds observations at build time, caches quoted error squared, evaluates directly in variance, and calls the simple visit term with already-associated arrays. The arithmetic intervention on identical frozen predictions independently toggled quoted-variance caching and the variance formula. All four variants agreed within the approved Gaussian tolerances. Pooled medians are shown below. [Legacy noise grouping and error calculation](../../lisa/posterior/core/likelihood/gaussian_noisemodels.py#L175) · [Legacy normalization emitter](../../lisa/posterior/core/likelihood/gaussian_noisemodelconfiguration.py#L137) · [Configured Gaussian](../../lisa/posterior/core/likelihood/configured_gaussian.py)

| Gaussian control, µs/call | A | B | C |
| --- | ---: | ---: | ---: |
| Recomputed quoted variance, square-root form | 5.52 | 10.99 | 11.09 |
| Recomputed quoted variance, direct variance | 4.99 | 9.85 | 10.02 |
| Precomputed quoted variance, square-root form | 5.26 | 10.44 | 10.43 |
| Precomputed quoted variance, direct variance | 4.77 | 9.28 | 9.29 |

Together the two arithmetic changes saved about 0.75 µs for A and 1.70–1.80 µs for B/C in the frozen-prediction control. Both interventions contributed. The whole alternating likelihood gap was about 8–10 µs, so this control explains only part of it. The source trace shows that the configured path avoids the legacy group-formatting and concatenation and changes where validation runs. Timing was insufficient to apportion the remainder among those changes. These data apply to the qualified independent Gaussian workloads. R28 covers release and cross-platform performance.

The targeted B/C profiling run kept the same native geometry, flux and baseline composition, while substituting pre-expanded transit inputs at the validated fixed point. Its predictions were exactly equal to those of the ordinary configured model. The isolated prior control kept the same scalar marginal closures and bypassed only the global vector validation. The values below are medians with full ranges from two seven-batch runs per case. [Profile samples](../../tests/architecture_refactoring/benchmark_results/r09_model_profile_macos_arm64.json)

| Repeated-vector profile (µs/call) | B | C |
| --- | ---: | ---: |
| Legacy model | 17.64 [17.32–22.65] | 17.64 [17.49–17.84] |
| Configured model | 20.88 [20.51–21.45] | 20.68 [20.40–21.14] |
| Configured model with pre-expanded transit inputs | 19.58 [19.35–19.84] | 19.53 [19.23–21.59] |
| Legacy prior | 2.58 [2.53–2.92] | 2.92 [2.89–2.96] |
| Configured prior | 2.74 [2.71–3.98] | 3.09 [3.05–3.12] |
| Configured prior with input validation bypassed | 2.59 [2.56–2.64] | 2.93 [2.90–3.37] |

Pre-expansion accounts for about 1.15–1.30 µs of the roughly 3 µs standalone model gap. The ablation leaves the configured per-visit baseline binding, geometry/domain checks and native update path in place. The residual gap is unresolved at the individual-operation level. The prior control attributes most of its small gap to input validation. The standalone model result is a nonblocking **performance concern**. Reassess it when R10 changes the composer and in R28's controlled suite. No optimization was required for the serial posterior performance gate. [KI-24](KNOWN_ISSUES.md)

### Maintained suite, references and reproduction

Both pandas 2.3.3 and 3.0.0 passed **51 maintained tests**. Five new R09 cases cover scientific parity and controls, public selection and diagnostics, nonzero contamination and offset composition, bounded normal support and normalization, and fresh-interpreter reconstruction. The existing same-grid two-planet test now verifies shared stellar changes and chronological restoration as well. The historical tests retain their existing dispositions.

The corrected legacy reports matched each other and the approved R15b SHA-256 `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`. From the original trees, the R01 report matched the committed historical reference (SHA-256 `eb1ca04c79bdc6abb6bc751c3d4fd6ebfd39c3c7582707241e67ebf0f747c2fc`) and the R15a experiment matched its accepted output (SHA-256 `427a10968943ece7e675fd63e2f9302865ab05161cfbbe97797f0911718d358b`). These are legacy reproduction checks. The configured A/B/C results use the independent qualification command and tests above. The R03 fixtures and input manifests, R01/R15b references and numerical tolerances retain their provenance.

Use the same qualified macOS ARM64 Python and pandas overlays as R04b. The sandboxed run used a small ArviZ cache adapter in scratch so importing the package did not write into the user cache. These commands recreate that environment. [R04b setup](#reproduce-r04b)

```sh
r09_root=$PWD
r09_dir=$(mktemp -d /private/tmp/lisa-r09.XXXXXX)
r09_python=/opt/homebrew/anaconda3/envs/lisa-dev/bin/python
r09_pandas2=/opt/homebrew/anaconda3/pkgs/pandas-2.3.3-py311h3f644e9_1/lib/python3.11/site-packages
r09_pandas3=/opt/homebrew/anaconda3/pkgs/pandas-3.0.0-py311h3f644e9_0/lib/python3.11/site-packages

export MPLCONFIGDIR="$r09_dir/mpl" NUMBA_CACHE_DIR="$r09_dir/numba" XDG_CACHE_HOME="$r09_dir/cache"
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=77 LOGURU_LEVEL=WARNING
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
mkdir -p "$r09_dir/bootstrap" "$r09_dir/historical" "$r09_dir/pre-fix"
cat > "$r09_dir/bootstrap/sitecustomize.py" <<'PY'
import os
from pathlib import Path
import platformdirs

_original = platformdirs.user_cache_dir

def _user_cache_dir(appname=None, *args, **kwargs):
    if appname == "arviz":
        return str(Path(os.environ["XDG_CACHE_HOME"]) / "arviz")
    return _original(appname, *args, **kwargs)

platformdirs.user_cache_dir = _user_cache_dir
PY

export PYTHONPATH="$r09_root:$r09_dir/bootstrap:$r09_pandas2"
"$r09_python" -m tests.architecture_refactoring.benchmark_r09 > "$r09_dir/benchmark.json"
"$r09_python" -m unittest -v tests.architecture_refactoring.test_r09_qualification
"$r09_python" -m tests.architecture_refactoring.test_r09_qualification > "$r09_dir/science.json"
for r09_round in 1 2; do
  for r09_case in B C; do
    "$r09_python" -m tests.architecture_refactoring.benchmark_r09 --model-profile "$r09_case" \
      > "$r09_dir/profile-$r09_case-$r09_round.json"
  done
done

for r09_version in 2.3.3 3.0.0; do
  r09_overlay=$r09_pandas2
  if [ "$r09_version" = 3.0.0 ]; then
    r09_overlay=$r09_pandas3
  fi
  export PYTHONPATH="$r09_root:$r09_dir/bootstrap:$r09_overlay"
  "$r09_python" -m unittest discover -s tests/architecture_refactoring -t .
  "$r09_python" -m tests.architecture_refactoring.reader_compatibility --reference corrected \
    > "$r09_dir/corrected-$r09_version.json"
done
cmp "$r09_dir/corrected-2.3.3.json" "$r09_dir/corrected-3.0.0.json"

git archive 68bc766 | tar -xf - -C "$r09_dir/historical"
git archive ebc2911 | tar -xf - -C "$r09_dir/pre-fix"
(
  cd "$r09_dir/historical" || exit
  export PYTHONPATH="$PWD:$r09_dir/bootstrap:$r09_pandas2"
  "$r09_python" -m tests.architecture_refactoring.legacy_reference > "$r09_dir/r01.json"
)
cmp tests/architecture_refactoring/qualified_reference.json "$r09_dir/r01.json"
(
  cd "$r09_dir/pre-fix" || exit
  export PYTHONPATH="$PWD:$r09_dir/bootstrap:$r09_pandas2"
  "$r09_python" -m tests.architecture_refactoring.rv_orbital_convention > "$r09_dir/r15a.json"
)
shasum -a 256 "$r09_dir/r01.json" "$r09_dir/r15a.json" "$r09_dir/corrected-2.3.3.json"
```

### R09 gate recommendation

**B. R09 passes with explicitly documented nonblocking limitations and R25 can be authorized.** The review found no blocking scientific or architectural defect in the qualified slice. It established a reconstructible serial evaluator, deterministic data-only inputs, an importable builder and scalar/blob contracts. R25 must still demonstrate actual spawn with two distinct workers, bounded failures and cleanup, and a task payload independent of observation count. R25a's KI-06 disposition applies to R26, which must separately qualify sampler initialization, persistence and restart. The narrower standalone model slowdown, finite-support prior normalization and scientific extrapolations remain recorded above. The existing production driver keeps its legacy backend. R09 ends here pending owner approval and separate authorization.

## R25 local spawn execution

R25 builds on approved R09 checkpoint `4d2cca4`. Its implementation is confined to the sampler-neutral sampling layer. The owner clarified the intended scientific scope, component and statistical diagnostics, and eventual retirement of the legacy engine. The architecture and plan now record these requirements for the appropriate migration and cleanup stages. [Decisions](DECISIONS.md) · [Diagnostic architecture](TARGET_ARCHITECTURE.md#scientific-and-statistical-diagnostics)

### Interfaces, ownership and failure handling

| Interface | Contract |
| --- | --- |
| `build_serial_evaluator(spec, mode=...)` | Constructs an evaluator from resolved records. Call in the parent for a scientific preflight or direct repeated evaluations, with no process transport. |
| `spawn_posterior_pool(spec, workers=..., mode=..., startup_timeout=...)` | Explicit spawn in a guarded caller. Owns the standard library pool for one context, waits for distinct worker readiness reports and compares the complete ordered free-parameter records to the parent layout. |
| `evaluate_theta(theta)` | Importable module-level dispatch. Accepts the configured global float64 vector and uses the worker-local evaluator. The engine is constructed once per worker lifetime and mode is selected at construction. Scalar returns log posterior; blob returns posterior, likelihood and prior. |

Workers receive the resolved settings and owned data at startup. They reconstruct their own native state, compiled bindings and marginal closures. RunSpec transport uses the trusted, same-code standard pickle contract. Each evaluation transports only a vector or chunk of vectors plus the ordinary Pool routing fields and returns numeric results. Pool maps retain input order. The worker and serial functions have no sampler state or persistence responsibilities. A future standalone likelihood mode can use the existing independent scientific likelihood through the same vector and result boundary.

The parent owns startup and exit. On normal context exit it closes and joins the workers. On an escaping exception or interrupt it terminates and joins them. During Pool construction the main thread briefly defers Python's default Ctrl-C so it can obtain and clean up the pool. The previous signal behavior is restored before readiness is checked. Callers with custom signal policies own their handling. The parent receives a PID and scientific construction traceback when initialization fails. A failed initializer returns after reporting, which prevents Pool from relaunching it while the parent tears down the pool. The startup deadline additionally catches a worker that never acknowledges readiness. A task exception comes back through the normal Pool result, while an invalid scientific point follows the existing negative-infinity contract. A native process exit can lose its in-flight result under Pool replacement. A caller that needs a deadline can use `map_async(...).get(timeout=...)` and allow the timeout to exit the context. [Execution code](../../lisa/sampling/execution.py)

### Scientific and lifecycle qualification

The guarded maintained tests resolve the hash-verified A/B/C fixtures, remove original inputs, and then construct the parent and worker engines. A has 148 observations and 11 coordinates. B has 148 and 177 observations with 11 shared-nuisance coordinates, and C uses those same visits with 13 coordinates and independent nuisances. The spawn initializer test clears the instrument registry and denies legacy configuration, data, source generation and interactive hooks. Startup still succeeds. The test probes record distinct worker PIDs, exactly one scientific construction per worker, and increasing worker-local task counts. The normal evaluation path carries no probe code or diagnostic state. [Maintained tests](../../tests/architecture_refactoring/test_spawn_execution.py)

All scalar and blob results match serial exactly at matched circular, eccentric, nearby, invalid-prior and invalid-model points. Ordered repeated and alternating calls preserve inputs, serialized records and earlier results. Every worker handles valid evaluation, a block containing rejection and valid evaluation again. Prior rejection returns scalar `-inf` or `(-inf, None, None)`. Model rejection with finite prior returns scalar `-inf` or `(-inf, -inf, prior)`. Both normal workers exit with code zero after close/join.

Fault tests use an incomplete resolved specification, an initializer that sends no readiness message, a wrong-shaped vector, an injected unexpected evaluation exception, parent SIGINT during construction and with pending tasks, and a worker process that exits without returning a result. Parent preflight rejects the incomplete specification. The worker check reports a traceback in the normal startup window and the silent initializer triggers the 0.2 s startup deadline. Wrong-shape failure leaves the worker available for its next scientific call. The unexpected error and SIGINT escape to the owner, and child processes are joined. The lost-result test uses a two-second batch watchdog and verifies that the surviving or replacement processes are also cleaned up. [Known issues](KNOWN_ISSUES.md)

### Transport and performance

The final measurement used macOS 26.7.3 ARM64 and Python 3.11.11 with pandas 2.3.3, NumPy 2.1.3, SciPy 1.17.1, Accelerate and batman-package 2.5.3. The numerical-library thread settings were all one and the hash seed was 77. Two independent pools were measured for each case and mode, with two workers per pool and five calibrated batches per operation in each run. Batch calibration targeted 30 ms. The batch sizes were 1, 8 and 32 vectors with chunksize 1. Warmed batches cycle through the same circular, eccentric and nearby named vectors in serial and spawn. The transport-only function returns a scalar or three floats from those same input vectors without scientific work. [Raw PIDs, settings and timing samples](../../tests/architecture_refactoring/benchmark_results/r25_eulercam_spawn_macos_arm64.json)

Each worker built the scientific evaluator exactly once and multiple probes ran on both PIDs. First-run PIDs were 46256/46257 and 46275/46276 for A scalar and blobs, 46294/46295 and 46319/46320 for B, and 46340/46341 and 46364/46365 for C. The raw report includes the six additional pools and one scientific construction duration per PID.

| Pooled startup stage in ms, median [range] | A | B | C |
| --- | ---: | ---: | ---: |
| Parent serial preflight | 0.260 [0.250–0.344] | 0.328 [0.297–0.412] | 0.363 [0.346–0.417] |
| Pool constructor return | 5.17 [4.37–6.67] | 4.67 [4.42–6.23] | 4.58 [4.48–5.60] |
| Pool startup through both workers ready | 2947 [2900–3021] | 2953 [2874–3043] | 3092 [2983–3225] |
| Scientific construction inside each worker | 0.333 [0.317–0.360] | 0.413 [0.378–0.536] | 0.426 [0.415–0.444] |
| First one-vector map after readiness | 0.372 [0.331–0.507] | 0.436 [0.395–0.622] | 0.501 [0.378–0.618] |
| Normal close and join | 480 [459–604] | 514 [491–533] | 504 [481–548] |

A separate fresh-interpreter import of the execution module took 2.752–2.939 s across three launches. It approximates the dependency import component of fresh-worker startup. The readiness time includes process start, imports, resolved-spec transport, construction and the handshake. The shutdown duration includes CPython worker and pool teardown. Startup and shutdown magnitudes are specific to the tested environment.

| µs per warmed batch, median at 1 / 8 / 32 vectors | Serial scientific | Spawn scientific | Spawn transport-only |
| --- | ---: | ---: | ---: |
| A scalar | 20 / 247 / 1016 | 109 / 261 / 808 | 73 / 150 / 430 |
| A blobs | 20 / 249 / 1013 | 109 / 262 / 805 | 71 / 150 / 425 |
| B scalar | 38 / 505 / 2005 | 131 / 363 / 1255 | 71 / 150 / 430 |
| B blobs | 38 / 490 / 1999 | 132 / 355 / 1219 | 73 / 153 / 433 |
| C scalar | 39 / 508 / 2027 | 133 / 362 / 1269 | 72 / 155 / 439 |
| C blobs | 39 / 499 / 2013 | 132 / 358 / 1223 | 73 / 157 / 433 |

One-vector maps had a higher median latency than direct calls. At 32 vectors the pool had lower warmed medians in all six workloads. Batch results varied, including B scalar eight-vector spawn batches of 344–876 µs and a B scalar 32-vector outlier at 2775 µs. The serial comparison excludes startup and shutdown, which are material for these inexpensive models. These measurements establish the cost for the qualified slice. R27/R28 own broader platform, memory and scaling qualification, including Linux x86-64 and Deucalion.

| Serialization in bytes | A | B | C |
| --- | ---: | ---: | ---: |
| Observations / free coordinates | 148 / 11 | 325 / 11 | 325 / 13 |
| RunSpec pickle transferred during worker startup | 8021 | 14592 | 14637 |
| One float64 vector pickle | 236 | 236 | 252 |
| Actual one-vector Pool task message | 332–334 | 332–334 | 348–350 |
| Scalar / finite blob pickle | 21 / 41 | 21 / 41 | 21 / 41 |
| Actual scalar / finite blob result message | 34–36 / 54–56 | 34–36 / 54–56 | 34–36 / 54–56 |

The actual message bodies were captured in a separate untimed map at the Pool pipe endpoints, excluding pipe framing. They include the dispatch function, chunk and routing fields. Serialized job indices account for routing-size variation. A and B have identical task lengths despite the change from 148 to 325 observation rows. C adds two float64 coordinates and sixteen serialized bytes per vector. The specification sizes exclude multiprocessing launch and queue metadata, and the specification is supplied separately to each spawned process.

### R25 regressions and reproduction

Both qualified pandas overlays passed **57 maintained tests**. The six new tests cover A/B/C ordered serial and spawn parity, invalid-to-valid recovery in each worker, validation and readiness failure, task error, parent SIGINT during startup and with pending tasks, and cleanup after a lost result. Corrected R15b reports were byte-identical across overlays and matched approved SHA-256 `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`. The archived R01 runner from `68bc766` reproduced the committed historical report (SHA-256 `eb1ca04c79bdc6abb6bc751c3d4fd6ebfd39c3c7582707241e67ebf0f747c2fc`). The R03 fixtures, input manifests, scientific references and numerical tolerances retain their provenance.

Use the interpreter, pandas overlays, one-thread exports and scratch ArviZ cache adapter from [R09 reproduction](#maintained-suite-references-and-reproduction). After its environment and cache setup, use the commands below from the repository root. Run the benchmark alone before the test suite. For serial and spawn calls in other scripts, set the thread limits before importing LISA or the numerical stack and place the pool call inside a guarded main.

```sh
r25_dir=$(mktemp -d /private/tmp/lisa-r25.XXXXXX)
export PYTHONPATH="$PWD:$r09_dir/bootstrap:$r09_pandas2"
"$r09_python" -m tests.architecture_refactoring.benchmark_r25 > "$r25_dir/benchmark.json"

for r25_version in 2.3.3 3.0.0; do
  r25_overlay=$r09_pandas2
  if [ "$r25_version" = 3.0.0 ]; then
    r25_overlay=$r09_pandas3
  fi
  export PYTHONPATH="$PWD:$r09_dir/bootstrap:$r25_overlay"
  "$r09_python" -m unittest discover -s tests/architecture_refactoring -t .
  "$r09_python" -m tests.architecture_refactoring.reader_compatibility --reference corrected \
    > "$r25_dir/corrected-$r25_version.json"
done
cmp "$r25_dir/corrected-2.3.3.json" "$r25_dir/corrected-3.0.0.json"

mkdir "$r25_dir/historical"
git archive 68bc766 | tar -xf - -C "$r25_dir/historical"
(
  cd "$r25_dir/historical" || exit
  export PYTHONPATH="$PWD:$r09_dir/bootstrap:$r09_pandas2"
  "$r09_python" -m tests.architecture_refactoring.legacy_reference > "$r25_dir/r01.json"
)
cmp tests/architecture_refactoring/qualified_reference.json "$r25_dir/r01.json"
shasum -a 256 "$r25_dir/r01.json" "$r25_dir/corrected-2.3.3.json" "$r25_dir/corrected-3.0.0.json"
```

### R25 gate recommendation

R25 is ready for approval on the qualified local ARM64 environment. The process layer has exact scalar and blob parity with serial for all three fixtures, bounded initializer failure handling and verified cleanup. Batch watchdog behavior is documented as KI-25. Cross-platform production use and formal scaling retain their scheduled validation. R25a remains a separate authorization for KI-06. R26 requires approved R25 and R25a disposition before sampler integration. The production backend and scientific equations continue unchanged.

## R25a prior-draw and initialization investigation

R25a began on clean `dev` at approved R25 checkpoint `7f85559`. The probe uses the public HELIOS and EulerCam fixtures and the same posterior entries that existing callers use. Legacy calls reset `np.random.seed(2506)` for each observed operation, with `PYTHONHASHSEED=77` for the legacy walker's set-derived fallback parameter order. The explicit-ensemble check uses `np.random.default_rng(2526)`. All matrices below are float64 unless the operation raises. [Reproducible focused probe](../../tests/architecture_refactoring/probe_prior_draws.py)

### KI-06 reproduction and binding

`posterior.model.get_initial_values(list_paramnames=names, nb_values=1)` on HELIOS raises NumPy `ValueError: setting an array element with a sequence` with detected leading shape `(12,)`. Calling the public `generate_random_init_pos(1, posterior)` produces the same failure. The dictionary call succeeds. The configured ten marginal uniforms return `numpy.float64` because `ravs` collapses a length-one result. The joint `tauP` call returns the two `ndarray` values of shape `(1,)`, even though its docstring promises a singleton float. The model appends both kinds to a list and calls NumPy `array` without homogenizing the sample axis. With two or more draws both types are one-dimensional arrays and the numerical assembly returns parameter-major rows. [Model aggregation](../../lisa/posterior/core/model/core_model.py#L726) · [Marginal and joint draws](../../lisa/posterior/core/prior/prior_function.py)

| Legacy `get_initial_values` numerical request | One draw | Two draws | 64 draws |
| --- | --- | --- | --- |
| HELIOS all, default or specified or reversed order | ValueError | (12, 2) | (12, 64) |
| HELIOS two marginals | (2,) | (2, 2) | (2, 64) |
| HELIOS joint pair, requested `RV_P, RV_tau` | (2, 1) | (2, 2) | (2, 64) |
| HELIOS `RV_tau` subset | (1, 1) | (1, 2) | (1, 64) |
| HELIOS mixed subset, `RV_tau, RV_A` | ValueError | (2, 2) | (2, 64) |
| EulerCam A and B all, default or specified or reversed order | (11,) | (11, 2) | (11, 64) |
| EulerCam C all, default or specified or reversed order | (13,) | (13, 2) | (13, 64) |
| EulerCam two marginals | (2,) | (2, 2) | (2, 64) |

Dictionary values are scalar for a singleton marginal (both Normal and Uniform), arrays of length one for a singleton HELIOS joint coordinate, and arrays of length `nb_values` for either kind on batch draws. The model groups joint members by prior reference and draws the whole joint pair once even for a subset. Subsetting one HELIOS joint member currently leaves an empty-string key in the dictionary for the omitted member. Numerical output indexes requested names and omits that unintended dictionary entry. Dictionary iteration order can differ from requested order because the joint values are inserted after marginals, in `sup, inf` order. At identical seeds every successful numerical result matched dictionary values reordered by the declared names. Reversing the *request* can change which random variate is drawn for each marginal. The order guarantee concerns parameter identities and assembly, and the probe compares at identical draw order.

The HELIOS posterior's order is `A_v0, IND-Ha_HELIOS_inst_C0, IND-CaHK_HELIOS_inst_C0, RV_HELIOS_inst_jitter, RV_A, RV_P, RV_tau, RV_gamma, IND-Ha_HELIOS_inst_jitter, Ha_A, IND-CaHK_HELIOS_inst_jitter, CaHK_A`. The joint prior internally binds `RV_tau` (decay timescale) before `RV_P` (period), both in days on the native time grid. Their legacy unit attributes are unset. The Hα and CaHK constants retain their native indicator units. The other HELIOS free records also have unset legacy unit metadata, and the draw path makes no unit conversion. The fixed RV offset and the CaHK/Ha aliases of RV period, decay time and gamma add no free coordinates. Explicit `CaHK_tau`, fixed `RV_HELIOS_inst_DeltaRV`, and the EulerCam B fixed contamination and visit-1 aliases are rejected by the legacy lookup. Use canonical free names. For an eligible free marginal with a stored value, source inspection shows the initializer repeats that value instead of drawing. [Parameter lookup](../../lisa/posterior/core/paramcontainer.py#L188)

EulerCam A/B legacy posterior order is `A_LDNG_ldc1, A_LDNG_ldc2, b_Rrat, b_P, b_tic, b_ecosw, b_esinw, b_cosinc, A_rho, LC_EulerCam_inst0_DeltaF, LC_EulerCam_inst0_jitter`. C inserts `LC_EulerCam_inst1_DeltaF` after the visit-0 offset and appends `LC_EulerCam_inst1_jitter`. The configured layout sorts canonical names independently. It records days for `b_P` and `b_tic`, solar density for `A_rho`, normalized flux for offsets and jitters, and dimensionless LD, radius ratio, inclination cosine and eccentricity components. The probe emits both layout records and metadata with the actual prior arguments.

### Statistical checks

The HELIOS joint distribution proposes both hidden Uniform(10,100) variables independently and redraws both coordinates of any pair with `tau < P`. For this fixture that gives the uniform distribution on the triangle `10 <= P <= tau <= 100`. The expected means are 70 and 40 days, the standard deviations are 21.213 days and the correlation is 0.5. In 16,384 seeded pairs the means were 69.987 and 39.925 days, the standard deviations were 21.143 and 21.177 days, and the correlation was 0.4983. All pairs satisfied support. The requested model rows `RV_P, RV_tau` exactly matched the direct joint sampler's arrays in reverse order. The active generated density gave `-8.99961934066053 = -2 log(90)` at (70,40) and rejected the swapped and out-of-bounds inputs. The density retains the product uniform normalization inside the triangle, which integrates to one half. Rejection draws follow the corresponding conditional law. The constant and the generated likelihood/posterior remain unchanged. This establishes the binding and law for the HELIOS fixture and leaves other joint families for prior migration.

A distinct initialization issue occurs when a caller overrides only one member of a joint group. With the override `RV_tau ~ Normal(40,1)` and the fallback joint draw supplying `RV_P`, 31 of 64 walkers violated `tau >= P`. The two coordinates now come from independent proposal sources and the wrapper performs no joint support check. This is separate from KI-06 and from direct joint-prior drawing.

For EulerCam, `NormalPrior.ravs` proposes Gaussian values and resamples draws outside configured bounds. `UniformPrior.ravs` uses its interval directly. Endpoint comparisons are inclusive in the active scalar density closures. The numerical upper endpoint of a continuous draw does not carry probability mass. In 16,384 draws per canonical free coordinate in each fixture, every coordinate was within support. The measured `Pr(b_cosinc <= 0.1)` was 0.6797 in A/B and 0.6804 in C, compared with the truncated-normal expectation 0.6827. Visit-0 mean jitter was 0.02483 normalized flux against an expected 0.025. The first 512 vectors in each case had finite configured prior and posterior scores. That fixture result supplies no general guarantee of valid initial proposals. The checks preserve KI-23. [Existing normalization conventions](#r09-statistical-conventions)

### Consumers and minimum R26 contract

| Consumer | Actual path and result |
| --- | --- |
| Legacy exploration driver and supported example helpers | `generate_random_init_pos` takes the legacy all-posterior names, draws unspecified parameters by a set-derived name order, adds optional normal overrides and reassembles in the posterior's order. It transposes parameter-major arrays into walker-major arrays. With 2 or 64 walkers it returns `(nwalker, n_free)` and matches identically seeded dictionary draws in that column order. HELIOS fails for one walker and EulerCam returns a flattened `(n_free,)` vector. The driver creates an even multiple of dimension for its default moves. Its fitted-value overrides and optional pre-minimization apply only to new starts. The utility itself has no check for nonfinite points, valid priors, model validity or ensemble rank. |
| Single-vector analysis | `generate_param_vector_from_priors` invokes the one-draw API, reorders by recorded posterior names and feeds `generate_param_dataframe_from_priors`. The repository prior-dispersion LC plotting script calls that wrapper once per sample. With a probe-only NumPy alias during analysis import, EulerCam produces a named `(n_free, 1)` DataFrame and HELIOS reproduces KI-06. This is an actual one-sample consumer even though ordinary emcee runs use multiple walkers. |
| Existing restart | The driver obtains `initial_state` from the last HDF sample or an in-memory last state. This path does not call prior draws. It is separate from initialization with new positions. Older split scripts with obsolete persistence calls create no additional compatibility requirement. |
| Qualified NumPy 2 import path | In both overlays, importing `lisa.explore_analyze.misc` directly raises `ImportError` on the removed `numpy.float_` alias. The current driver imports its output-folder helper from that module. The independently importable walker helper still reproduces KI-06 without an analysis shim. Resolve or avoid the incompatible driver import under explicitly authorized R26 work, and revisit broader analysis compatibility in R24. [KI-26](KNOWN_ISSUES.md) |

The qualified ConfiguredPosterior exposes density evaluation and canonical metadata through `layout.names` and `free_parameters`. RunSpec gives prior family and arguments in physical units. Resolved Normal and Uniform definitions can support direct draws by reusing their distribution semantics without consulting a legacy registry or building a legacy posterior. The current `ravs` methods use global NumPy state and squeeze a single sample. Any future configured draw entry point should give RNG ownership to the caller, normalize each sampled column to one sample axis, and assemble `(n_samples, n_free_parameters)`. Joint draws must preserve their pairwise correspondence even when projecting subsets. This shape matches walker-major orientation but carries direct-prior semantics. Random prior sampling, scoped walker placement, and later deterministic prior transformations remain separate operations.

**Recommendation B.** Retain KI-06 as a documented legacy defect. R26 can qualify the configured EulerCam sampler with explicit reproducible finite ensembles and has no dependency on legacy sampling. The probe built explicit trial ensembles around qualified named points with independently seeded small coordinate perturbations from the resolved prior scales. All 22, 22 and 26 walkers in A, B and C respectively had finite posteriors and passed emcee 3.1.6's installed independence check without running a chain. A new R26 run needs ordered float64 `(n_walkers, n_free)` positions, canonical metadata validation, finite posterior support and a suitably independent ensemble, with at least twice the dimension for the default red-blue move. Use the same positions and sampler seed in serial and spawn. A restart needs saved layout validation and resumes the persisted state. General prior drawing can be migrated and qualified separately. The approved R26 batch timeout and chain recovery checks remain explicit dependencies. [Implementation plan](IMPLEMENTATION_PLAN.md#milestone-a--spawn-and-emcee-proof)

### Reproduction and maintained regressions

The probe and maintained suite ran on macOS ARM64, Python 3.11.11, NumPy 2.1.3, SciPy 1.17.1 and emcee 3.1.6 under pandas 2.3.3 and 3.0.0, with numerical-library thread limits of one. The focused JSON reports matched apart from environment metadata. Both maintained runs passed **57 tests**. Corrected R15b reports matched one another and the accepted SHA-256 `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`. The scientific implementation, R25 executor, approved fixtures, reference inputs and numerical tolerances retain their provenance.

Use the interpreter, pandas overlays, thread limits, hash seed and cache adapter established in [R09 reproduction](#maintained-suite-references-and-reproduction). From the repository root, with that environment set up, run:

```sh
r25a_dir=$(mktemp -d /private/tmp/lisa-r25a.XXXXXX)
for r25a_version in 2.3.3 3.0.0; do
  r25a_overlay=$r09_pandas2
  if [ "$r25a_version" = 3.0.0 ]; then
    r25a_overlay=$r09_pandas3
  fi
  export PYTHONPATH="$PWD:$r09_dir/bootstrap:$r25a_overlay"
  "$r09_python" -m tests.architecture_refactoring.probe_prior_draws > "$r25a_dir/probe-$r25a_version.json"
  "$r09_python" -m unittest discover -s tests/architecture_refactoring -t .
  "$r09_python" -m tests.architecture_refactoring.reader_compatibility --reference corrected \
    > "$r25a_dir/corrected-$r25a_version.json"
done
cmp "$r25a_dir/corrected-2.3.3.json" "$r25a_dir/corrected-3.0.0.json"
shasum -a 256 "$r25a_dir"/corrected-*.json
```

## R26 configured emcee integration

R26 completes the technical emcee proof from approved R25a checkpoint `e62e0b9`. The guarded `script_EmceeExploration.py` retains legacy selection by default and adds `--backend configured`. Its resolved scientific engine is shared by the R25 serial and spawn paths. The emcee-specific API reuses `emcee_tools.explore` and keeps sampler state, HDF5 and metadata writes in the parent. Spawn sends RunSpec to each worker at initialization. Each map sends the importable evaluation callback and numeric vectors through the existing R25 pool. The driver now imports `get_def_output_folders` from the dependency-light tools module. The legacy output keys and tree are preserved, and broader NumPy 2 analysis import work remains R24. [Execution API](../../lisa/emcee_tools/configured_exploration.py) · [Guarded driver](../../script_and_functions/script_EmceeExploration.py)

### Explicit input and persisted state

A new run requires a finite float64 `(n_walkers, n_free)` matrix and exactly matching ordered canonical parameter names. The driver accepts an NPZ with keys `positions` and `parameter_names`, where the names are a one-dimensional Unicode string array. Values use the qualified layout's physical units. Fixed and alias values occupy no extra columns. Preflight checks selected red-blue move geometry, then emcee's independence check, then finite prior and posterior scores. It uses emcee's actual initial map and blob parsing and checks the results before reserving output files. The explicit ensemble is preserved. An emcee move or weighted move schedule can be supplied through the Python API or the driver's existing editable `moves` setting. Use the same move configuration on restart. The interface does not adapt moves.

The HDF5 group stores canonical names, meanings and units, layout schema version, configured engine and HDF backend identifiers, mode, walker count, group name and a SHA-256 digest of resolved scientific records. The digest includes the original data content, dataset and component bindings, model settings and priors after resolution. JSON at `<chain_path>.parameters.json` records the same ordered metadata. New-run file creation is exclusive. A restart or `open_configured_chain` checks the metadata in both files before reading committed samples. The checks include shape, float64 coordinates, saved likelihood/prior field schema and stored RNG state. A restart continues from `HDFBackend.get_last_sample()`. Layout verification prevents coordinate reinterpretation and the digest also prevents continuing against changed resolved settings or observation content. This does not fingerprint source changes, dependency versions or caller-provided move settings. Use the same qualified environment and the same move settings. Run one parent writer per path. Historical chains require their own conversion. [Read and restart implementation](../../lisa/emcee_tools/configured_exploration.py)

### Scientific agreement and restart

The proof used the R25a named ensembles, with NumPy generator seed 2526 for the explicit perturbation and emcee sampler seed 2601. With fresh identical 70% StretchMove (`a=1.8`) and 30% DEMove schedules, 22 walkers in A and B and 26 in C gave **exact** serial/two-worker spawn agreement for all five steps in scalar and blob modes. Initial log posterior and blob values matched for both actual emcee map paths, and also matched direct ConfiguredPosterior evaluation. Walker coordinates, log posterior, likelihood/prior blobs, acceptance counts, JSON metadata and all fields of the final random state matched. Chain shapes were `(5, 22, 11)` for A/B and `(5, 26, 13)` for C. Log probability and blob sequences had shape `(5, n_walkers)`. Existing named-vector legacy regression remains the scientific comparison across the two engines.

Both B modes ran from the guarded CLI in fresh interpreters. A two-step serial run followed by an independently reopened three-step spawn restart matched a five-step uninterrupted serial run exactly, including blobs, acceptance and random state. These CLI runs used the default stretch settings. Order, names, descriptor, mode, engine, digest and HDF dimensions were exercised by mismatch tests. Wrong shape/dtype, invalid prior/model, inadequate move count and dependent ensembles fail without creating output. [Maintained emcee tests](../../tests/architecture_refactoring/test_configured_emcee.py)

### R26 failure recovery

With `--batch-timeout` (or Python `batch_timeout`) enabled, emcee's `pool.map` uses R25's `map_async` and a parent-side deadline per mapped batch. It raises `TimeoutError` on a lost result. Task errors themselves propagate, including separately raised errors of timeout type. There is no automatic replay of scientific tasks. The R25 context cleans up both live and replacement workers when the error leaves the context.

Controlled tests injected an ordinary remote evaluation exception, a deliberate worker exit with status 73 under a one-second deadline, and parent SIGINT while a proposal was active. Each fault occurred inside a real emcee run just after step one had been committed to HDF5. The error reached the parent and no child process remained. All three HDF5 files could be reopened with exactly one usable committed step, including saved values and RNG state. Restarting each for three more steps matched the uninterrupted four-step chain exactly. emcee may preallocate capacity ahead of the committed iteration counter. Readers use committed iterations. The tests cover evaluation failures and the interruption of an active mapped proposal. Filesystem failures or interrupts during an HDF5 write itself are outside this result.

### R26 timing

Measured on macOS 26.7.3 ARM64 with Python 3.11.11, pandas 2.3.3, NumPy 2.1.3, SciPy 1.17.1 and emcee 3.1.6. All five numerical thread settings were one and the hash seed was 77. Two independent 12-step runs per case, mode and executor used fresh adequate ensembles, the same explicit and sampler seeds, the 70/30 stretch/DE mix, 22 or 26 walkers, and a 15 s spawn map deadline. Each run used one initial map of the full ensemble and two half-ensemble maps per committed step. Each configuration resolves once in the parent and creates its own HDF5 output. The benchmark excludes fixture staging and interpreter startup. [Raw timing and map counts](../../tests/architecture_refactoring/benchmark_results/r26_emcee_macos_arm64.json)

| Case and mode | End-to-end serial / spawn, ms | Warmed step serial / spawn, ms, median [range] | HDF5 commit serial / spawn, ms |
| --- | ---: | --- | ---: |
| A scalar | 51.87 / 3527.25 | 2.270 [2.168–2.349] / 2.356 [2.189–2.601] | 1.293 / 1.417 |
| A blobs | 51.94 / 3526.88 | 2.473 [2.404–2.536] / 2.540 [2.337–3.194] | 1.485 / 1.628 |
| B scalar | 74.56 / 3888.18 | 3.111 [3.076–3.205] / 2.982 [2.649–4.519] | 1.317 / 1.543 |
| B blobs | 82.93 / 3583.99 | 3.509 [3.295–4.746] / 3.060 [2.852–4.731] | 1.607 / 1.659 |
| C scalar | 82.71 / 3756.97 | 3.527 [3.391–4.770] / 3.097 [2.912–3.746] | 1.370 / 1.506 |
| C blobs | 88.76 / 4101.58 | 3.846 [3.665–5.018] / 3.444 [3.068–4.083] | 1.670 / 1.761 |

Parent resolution took 16.13–44.65 ms, and parent scientific construction 0.199–0.641 ms. Spawn readiness took 2.91–3.58 s and shutdown 0.453–0.658 s. Initial emcee evaluation took 0.873–2.303 ms across configurations and execution modes. HDF5 and sidecar setup took 1.293–6.658 ms and allocating capacity took 0.581–1.060 ms. Each warmed step includes proposal generation, two sampler map calls, acceptance bookkeeping and disk writes. The raw report separately records emcee map durations and HDF5 commits. Unlike the R25 fixed-vector benchmark, these timings include the sampler and persistence costs. At twelve steps, serial has lower wall time in all measured cases. R27 and R28 retain cross-platform and scaling qualification.

### R26 usage and reproduction

Invoke the guarded driver from the intended configuration directory with LISA installed or its checkout on `PYTHONPATH`. Set `lisa_root` to the checkout path. The configured branch requires `--chain` and an explicit `--steps` count. Supply the precomputed walker positions as an NPZ with `np.savez("walkers.npz", positions=positions, parameter_names=np.array(names))`, using exactly the layout's name order and physical units. The following commands show independent new runs and a resume of the parallel run. Use the same `--mode` and HDF5 group on restart. A configured `--seed` is a new-run option. The default `--workers 0` is serial. Omitting `--batch-timeout` uses the ordinary R25 map without a deadline.

```sh
python "$lisa_root/script_and_functions/script_EmceeExploration.py" \
  --backend configured --config config_file.py --chain serial.h5 \
  --positions walkers.npz --mode blobs --seed 2601 --steps 5

python "$lisa_root/script_and_functions/script_EmceeExploration.py" \
  --backend configured --config config_file.py --chain parallel.h5 \
  --positions walkers.npz --mode blobs --seed 2601 --steps 5 \
  --workers 2 --batch-timeout 15

python "$lisa_root/script_and_functions/script_EmceeExploration.py" \
  --backend configured --config config_file.py --chain parallel.h5 \
  --mode blobs --restart --steps 5 --workers 2 --batch-timeout 15
```

The Python entry `explore_configured(spec, chain_path, nsteps=..., positions=..., parameter_names=..., moves=..., ...)` accepts emcee move objects or a weighted schedule. In a guarded program, construct `spec` with `resolve_run`. Inspect saved samples with `open_configured_chain(spec, chain_path, mode=...)`, which returns a validated read-only HDFBackend. The existing production driver with no backend flag selects legacy.

Use the qualified R09 interpreter, pandas overlays, cache adapter and one-thread exports from [R09 reproduction](#maintained-suite-references-and-reproduction). From the repository root, after its environment setup, reproduce the benchmark, sampler tests and legacy comparisons using the commands below. Benchmark separately from the tests.

```sh
r26_dir=$(mktemp -d /private/tmp/lisa-r26.XXXXXX)
export PYTHONPATH="$PWD:$r09_dir/bootstrap:$r09_pandas2"
"$r09_python" -m tests.architecture_refactoring.benchmark_r26 > "$r26_dir/benchmark.json"
"$r09_python" -m unittest -v tests.architecture_refactoring.test_configured_emcee
for r26_version in 2.3.3 3.0.0; do
  r26_overlay=$r09_pandas2
  if [ "$r26_version" = 3.0.0 ]; then
    r26_overlay=$r09_pandas3
  fi
  export PYTHONPATH="$PWD:$r09_dir/bootstrap:$r26_overlay"
  "$r09_python" -m unittest discover -s tests/architecture_refactoring -t .
  "$r09_python" -m tests.architecture_refactoring.reader_compatibility --reference corrected \
    > "$r26_dir/corrected-$r26_version.json"
done
cmp "$r26_dir/corrected-2.3.3.json" "$r26_dir/corrected-3.0.0.json"

mkdir "$r26_dir/historical" "$r26_dir/pre-fix"
git archive 68bc766 | tar -xf - -C "$r26_dir/historical"
git archive ebc2911 | tar -xf - -C "$r26_dir/pre-fix"
(
  cd "$r26_dir/historical" || exit
  export PYTHONPATH="$PWD:$r09_dir/bootstrap:$r09_pandas2"
  "$r09_python" -m tests.architecture_refactoring.legacy_reference > "$r26_dir/r01.json"
)
cmp tests/architecture_refactoring/qualified_reference.json "$r26_dir/r01.json"
(
  cd "$r26_dir/pre-fix" || exit
  export PYTHONPATH="$PWD:$r09_dir/bootstrap:$r09_pandas2"
  "$r09_python" -m tests.architecture_refactoring.rv_orbital_convention > "$r26_dir/r15a.json"
)
shasum -a 256 "$r26_dir/r01.json" "$r26_dir/r15a.json" "$r26_dir"/corrected-*.json
```

### R26 regressions and gate

Both qualified pandas overlays passed **62 maintained tests**, including the five new configured emcee checks. The corrected R15b reports matched one another and the approved SHA-256 `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`. From their historical trees, R01 matched the committed historical reference (SHA-256 `eb1ca04c79bdc6abb6bc751c3d4fd6ebfd39c3c7582707241e67ebf0f747c2fc`) and R15a matched its prior investigation artifact (SHA-256 `427a10968943ece7e675fd63e2f9302865ab05161cfbbe97797f0911718d358b`). The R03 fixtures, input manifests, scientific references and tolerances retain their provenance.

**Recommendation.** Approve R26 and close Milestone A for the qualified configured EulerCam technical proof. Serial and spawn, exact restart and post-failure recovery are established on the tested ARM64 host. KI-26 is resolved at the exploration entry point, with analysis import compatibility still in the R24 scope. KI-25 retains the underlying local Pool limitation when used without a deadline. The production selection remains legacy. R26a, the proposed configured marginal-prior draws and automatic walker placement before operational photometric use, can be separately authorized. Scientific normalization, other model families, convergence-scale and cross-platform qualification retain their own tasks.

## R26a configured prior sampling and walker initialization

R26a started from the approved R26 qualification checkpoint `33f1b8e`. The owner closed Milestone A for the qualified local macOS ARM64 EulerCam subset and separately authorized R26a. The R26 recovery evidence covers failures during evaluation and interruption of active mapped proposals. Interrupted HDF5 writes and filesystem failure remain outside the recovery evidence.

`ConfiguredPrior` compiles the existing density and a direct draw operation from each resolved marginal distribution, then uses ordered slot bindings to assemble a sample-major matrix. Five new prior tests and seven existing configured posterior tests passed in the first checkpoint under pandas 2.3.3. [Prior tests](../../tests/architecture_refactoring/test_configured_prior.py)

### R26a prior measures and bindings

`ConfiguredPrior(ParameterLayout(spec.parameters)).sample(rng, n_samples)` accepts a caller-owned NumPy Generator and a positive integer count. It returns a float64 `(n_samples, n_free_parameters)` array in canonical `layout.names` order and the physical units of `layout.free_parameters`. A single sample retains both axes. A fully fixed layout returns the requested rows with zero columns and leaves generator state untouched. Aliases share their root value on projection and introduce zero additional draws. `ConfiguredPosterior.prior` exposes the same compiled prior used by its density methods. Direct sampling depends only on the resolved prior definitions and the generator. A fixture with prior-supported densities that violate the transit close-orbit guard still returns the complete direct draws.

Uniform draws use the configured endpoints. Unbounded normal draws use the resolved mean and standard deviation. For finite or one-sided normal limits, SciPy samples the normal conditional on its support using the bounds resolved by the existing density implementation. Both absolute `lims` and relative `sigma_lims` follow the existing conventions. The log-density callbacks retain inclusive bounds and the ordinary Gaussian normalizer inside normal support (KI-23). Future joint terms must draw coordinates together and place their sample blocks through explicit ordered bindings.

The statistical tests use 65,536 draws per column with NumPy generator seed 2602. References come from the analytic uniform moments and Gaussian CDF, quantile and conditional-moment formulae. Means use six standard errors, empirical CDFs use six binomial standard errors, and variances use six times a conservative standard error of `3 * variance / sqrt(n)`. All draws were strictly within the tested finite bounds. Measured CDFs are evaluated at the reference 10th, 50th and 90th percentiles.

| Prior | Observed range | Mean, observed / reference | Variance, observed / reference | Measured CDFs |
| --- | --- | --- | --- | --- |
| Uniform [3, 7] | [3.000112, 6.999949] | 5.002654 / 5.000000 | 1.335304 / 1.333333 | 0.09972, 0.50214, 0.89886 |
| Normal, mean −4 and scale 1.5 | [−10.234058, 2.200980] | −3.996049 / −4.000000 | 2.267628 / 2.250000 | 0.10034, 0.50040, 0.89836 |
| Normal, mean 10 and scale 2, limits [9, 14] | [9.000098, 13.999841] | 10.897347 / 10.891488 | 1.517159 / 1.506375 | 0.10062, 0.49893, 0.89764 |
| Normal, mean 0.5 and scale 2, upper limit at +1 sigma | [−9.315885, 2.499970] | −0.074552 / −0.075200 | 2.511780 / 2.518745 | 0.10011, 0.50002, 0.90042 |
| EulerCam inclination cosine, mean 0 and scale 0.1, limits [0, 1] | Positive to 0.414962 | 0.079823 / 0.079788 | 0.003635 / 0.003634 | 0.09990, 0.49815, 0.89969 |

The binding tests cover float64 singleton and batch shapes, equivalent generator states, canonical order and metadata, shared alias projections and fixed layouts. Invalid sample counts and generator types are rejected before random draws. [Maintained prior tests](../../tests/architecture_refactoring/test_configured_prior.py)

### R26a placement and exploration evidence

`initialize_walkers(engine, nwalkers=..., rng=..., overrides=..., max_attempts=..., mode=..., moves=...)` returns an emcee State with accepted walker coordinates, finite log posterior and optional named blobs. It uses complete prior draws as its base and replaces selected columns with Gaussian draws before scoring. The override mapping uses exact canonical free names and finite `mu` and positive finite `sigma` in physical units. Overrides affect placement only. Unknown names, duplicate JSON names, aliases, fixed names and invalid distribution arguments fail with actionable diagnostics. The generator is advanced in layout order for the Gaussian replacements, independent of mapping insertion order.

The total attempt budget defaults to `100 * nwalkers` and can be set to an integer at least as large as `nwalkers`. Rejections of nonfinite coordinates, nonfinite scientific priors or nonfinite posteriors consume a draw and lead to a new complete candidate. The budget and final ensemble errors report accepted walkers, attempted draws and the rejection counts. Placement uses emcee's existing move-count and independence checks. Explicit transit domain failures and the close-orbit sentinel remain scientific rejections. Unexpected errors, including native runtime failures, propagate during placement. Ordinary transit evaluation retains the approved R07 native RuntimeError sentinel.

Using initialization seed 2603, A/B/C each reproduced their 22/22/26-walker ensembles with both prior-only and named-override initialization. In a controlled A test with 22 attempts, 18 were accepted, with one nonfinite coordinate, one nonfinite prior and two nonfinite posteriors. Four replacements produced a full ensemble and the expected row ordering. Real Gaussian overrides outside prior support and within a scientifically invalid density range each exhausted a 30-draw budget with zero accepted. Degenerate but scientifically finite states failed the independence check, and undersized and invalid-split requests failed the move-count check.

With sampler seed 2601 and the R26 weighted move schedule, three-step trajectories were exactly equal across automatic serial, automatic two-worker spawn, and explicit positions supplied from the helper. The comparisons covered each fixture in prior-only scalar mode and named-override blob mode, including coordinates, log posterior, blobs, acceptance counts, JSON and HDF5 metadata validation and all fields of the final random state. The accepted scores were reused for the automatic initial state. The fresh guarded CLI ran two blob steps with named overrides in spawn and resumed for three more steps with the same move configuration, giving the same chain as uninterrupted serial sampling. Failed initialization left committed HDF5 and sidecar bytes intact, created no new output and started no workers. The R26 explicit NPZ and recovery tests remain in the suite. [Maintained placement and exploration tests](../../tests/architecture_refactoring/test_configured_initialization.py)

### R26a usage

Construct the resolved spec with `resolve_run`. The placement generator and emcee sampler seed are separate. On the CLI, omitting `--init-seed` creates a generator from system entropy and omitting `--seed` lets NumPy initialize the emcee random state from entropy. For reproducible new runs, supply both seeds and use identical qualified inputs and moves. Resume with the saved sampler random state and the original mode, group and move configuration.

```python
from numpy.random import default_rng

from lisa.emcee_tools.configured_exploration import explore_configured
from lisa.posterior.core.parameter_layout import ParameterLayout
from lisa.posterior.core.prior.configured_prior import ConfiguredPrior
from lisa.posterior.core.resolve_run import resolve_run


if __name__ == "__main__":
    spec = resolve_run("config_file.py")
    layout = ParameterLayout(spec.parameters)
    draws = ConfiguredPrior(layout).sample(default_rng(2602), n_samples=1)
    explore_configured(
        spec, "automatic.h5", nsteps=3, nwalkers=2 * len(layout.names),
        init_rng=default_rng(2603),
        init_overrides={"b_tic": {"mu": 57741.04, "sigma": 0.001}},
        seed=2601, mode="blobs", workers=2, batch_timeout=15,
    )
```

For the EulerCam A or B fixture, use 22 walkers. Set `lisa_root` to the checkout path and run in the configuration directory. The optional JSON file can contain `{"b_tic": {"mu": 57741.04, "sigma": 0.001}}`. Omitting its flag selects prior-only placement. For a new run with explicit positions, use `--positions walkers.npz` in place of `--walkers` and omit the initialization options. The Python explicit ensemble and `open_configured_chain` interfaces remain as in [R26 usage](#r26-usage-and-reproduction).

```sh
python "$lisa_root/script_and_functions/script_EmceeExploration.py" \
  --backend configured --config config_file.py --chain automatic.h5 \
  --walkers 22 --init-seed 2603 --init-overrides overrides.json \
  --init-max-attempts 2200 --mode blobs --seed 2601 --steps 3 \
  --workers 2 --batch-timeout 15

python "$lisa_root/script_and_functions/script_EmceeExploration.py" \
  --backend configured --config config_file.py --chain automatic.h5 \
  --restart --mode blobs --steps 3 --workers 2 --batch-timeout 15
```

### R26a reproduction

Use the [R09 qualified interpreter, cache adapter, one-thread exports and pandas overlays](#maintained-suite-references-and-reproduction). The focused test command includes the statistical, placement and automatic serial/spawn checks. Run the two-overlay test and reference loop and the two archived reference commands from [R26 usage and reproduction](#r26-usage-and-reproduction).

```sh
"$r09_python" -m unittest -v \
  tests.architecture_refactoring.test_configured_prior \
  tests.architecture_refactoring.test_configured_initialization \
  tests.architecture_refactoring.test_configured_emcee
```

### R26a regressions and gate

On macOS ARM64 with Python 3.11.11, NumPy 2.1.3, SciPy 1.17.1 and emcee 3.1.6, all **75 maintained tests** passed under pandas 2.3.3 and 3.0.0. Both corrected R15b reports reproduced byte for byte with the approved SHA-256 `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`. The archived R01 report matched the committed historical reference (`eb1ca04c79bdc6abb6bc751c3d4fd6ebfd39c3c7582707241e67ebf0f747c2fc`) and the archived R15a characterization matched its recorded SHA-256 `427a10968943ece7e675fd63e2f9302865ab05161cfbbe97797f0911718d358b`. The original R26 test expectations, reference files and tolerances were used in the regression.

**Recommendation.** Approve R26a and begin Milestone B planning under separate authorization, using representative production configurations to choose the photometric slices and qualify their priors, placement, components and diagnostics. The R26a chains are short integration proofs under local controlled conditions. Operational use beyond the qualified EulerCam subset, convergence, cross-platform scale and the deferred persistence and prior issues require their scheduled qualification. [Milestone B inputs](IMPLEMENTATION_PLAN.md) · [Known issues](KNOWN_ISSUES.md#r26a-scope-and-qualification-limits)

## R26a closing review

The closing task started on clean `dev` at `1ad4cd5` with the owner accepting the R26a implementation and qualification subject to the closing actions. A source search found `float_` only in the NumPy import in `lisa.explore_analyze.misc`. The correction removes that unused name. The driver continues to import `get_def_output_folders` from `lisa.tools.output_folders`, which `misc.py` still reexports when its dependencies are available.

On NumPy 2.1.3 with both pandas 2.3.3 and 3.0.0, a fresh `import lisa.explore_analyze.misc` initially failed at the unused import in `misc.py`. After the correction, the same command advanced to `lisa/explore_analyze/core_plot.py:7` and raised `ImportError: cannot import name 'float_' from 'numpy'` at that dependency's separate import. A fresh `runpy.run_path` of the guarded emcee driver passed under each overlay. Its `get_def_output_folders` binding was the shared helper, and `lisa.explore_analyze.misc` was absent from `sys.modules`. KI-26 remains closed for exploration and open on the analysis side for R24. The check qualifies the corrected import site and the driver's dependency boundary. [Known issues](KNOWN_ISSUES.md) · [Focused source change](../../lisa/explore_analyze/misc.py)

From the repository root, use the [qualified R09 environment](#maintained-suite-references-and-reproduction) and repeat the focused probe under each pandas overlay. The driver check exits successfully. The direct analysis import currently reports the documented `core_plot.py` blocker.

```sh
"$r09_python" - <<'PY'
import runpy
import sys

driver = runpy.run_path("script_and_functions/script_EmceeExploration.py")
from lisa.tools.output_folders import get_def_output_folders

assert driver["get_def_output_folders"] is get_def_output_folders
assert "lisa.explore_analyze.misc" not in sys.modules
PY
"$r09_python" -c 'import lisa.explore_analyze.misc'
```

Both qualified pandas overlays passed **75 maintained tests** with `python -m unittest discover -s tests/architecture_refactoring -t .`. The corrected R15b reports matched one another and the approved SHA-256 `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`. The R01 report from `68bc766` matched the committed historical reference (`eb1ca04c79bdc6abb6bc751c3d4fd6ebfd39c3c7582707241e67ebf0f747c2fc`). The R15a report from `ebc2911` reproduced the approved characterization (`427a10968943ece7e675fd63e2f9302865ab05161cfbbe97797f0911718d358b`). These reruns used the [R26 reproduction procedure](#r26-usage-and-reproduction).

The external review was static. The closure records the accepted scientific failure policy and the planned batman investigation, the deferred prior observations, and the developer-confirmed `PolarPrior` measure. The scientific implementation retains the qualified R26a behavior. Milestone A remains closed for EulerCam on local macOS ARM64. Interrupted HDF5 writes, filesystem failure, graceful scheduler termination and cluster persistence remain outside the recovery qualification. **R26a is approved and closed.** [Scientific failure policy](TARGET_ARCHITECTURE.md#scientific-evaluation-failures) · [Prior observations and PolarPrior measure](KNOWN_ISSUES.md#ki-28-legacy-prior-source-review) · [Owner decisions](DECISIONS.md)

## B0 production photometry investigation

Evidence uses the legacy scientific implementation at `c1166e7`, local macOS ARM64, Python 3.11.11, NumPy 2.1.3, pandas 2.3.3, SciPy 1.17.1, batman 2.5.3 and celerite2 0.3.2. B0 is an investigation. It qualifies neither configured production photometry nor cluster execution. [Requirements and proposed implementation](MILESTONE_B.md) · [Input fingerprints](b0_input_manifest.json) · [Numerical reference summary](b0_reference.json)

### Primary named references and scientific checks

Ran `probe_b0_photometry` against byte-identical scratch copies of the original configs. It redirects `run_folder`, supplies LISA's configuration logger and an initialized scratch sink to the WASP handler, preserves the supported section-load call sequence, and disables interactive authoring. The HD LDTk relative path resolves through a scratch link to its original read-only prior directory. Both primary configs executed 17 times per construction under the pinned global NumPy seed 42076. The probe verifies the named free sets of the existing fit and chain layouts (WASP 59, HD 43). WASP uses the fitted TSV medians and HD the named fitted pickle values. These are representative points scored under B0's pinned resolved priors. Exact chain-era hyperparameters and original chain-array values were outside the reference capture.

Each valid point uses the actual generated composed mean, scores and physical components. The probe recovers both Gaussian terms by zeroing the other term and its baseline in the component-only call. Their sum recovers the combined phase component within `2e-15` relative-flux absolute tolerance. The probe replays each SciPy stage independently, checks the final mean passed into the likelihood within `2e-13` absolute, and matches the normalized Gaussian contributions for WASP or the two independent group scores for HD. It sums active marginal prior terms to the stored prior, exercising actual prior reachability. Reports retain named free vectors, units as supplied by the legacy metadata, fixed/alias records, active prior arguments, contribution values and scientific array summaries with digests. Null legacy units are kept as observed and will need an explicit physical mapping during production layout qualification.

| Primary | Point | Log likelihood | Log prior | Log posterior |
| --- | --- | ---: | ---: | ---: |
| WASP-76 b | Saved fit | 132489.63028849 | 382.05816301 | 132871.68845151 |
| WASP-76 b | Transit epoch +0.00002 d | 132490.68882202 | 380.54847553 | 132871.23729755 |
| WASP-76 b | First Gaussian amplitude +3 ppm | 132489.05163143 | 382.05816301 | 132871.10979445 |
| HD 209458 b | Saved fit | 251906.67459229 | 182.95019759 | 252089.62478988 |
| HD 209458 b | Transit epoch +0.00002 d | 251905.87076974 | 182.98449954 | 252088.85526928 |
| HD 209458 b | CHEOPS cosine amplitude +3 ppm | 251906.65396424 | 182.95019759 | 252089.60416183 |

GPCH and GPT scores at the HD fit are 147340.47896641 and 104566.19562588. Direct conditioning at 17 in-range times with the residuals and jitter actually used for scoring reproduces the joint group log densities. The public plotting predictor uses the separately exposed per-visit corrections. At the fitted points those corrections differ from the scored corrections by up to 211 ppm (WASP) and 343 ppm (HD). At the sampled HD times the GPCH conditional mean changes by up to 0.023 ppm between the public plotting call and conditioning on the scored residuals, while GPT and prediction standard deviations agree to numerical precision. This is measured only at the selected grid and points. A direct eight-point Cholesky control using each fitted RotationTerm and heteroscedastic diagonal agreed with celerite2 within `1.4e-12` on normalized log likelihood and `2.1e-16` on the predictive mean at five new coordinates. Latent variance agreed within `1.5e-19`. This checks dense versus fast arithmetic given the chosen kernel. An independent implementation of the kernel parameterization remains an R21a acceptance check. Resolved bounded normals need additive log offsets of 0.0378483 (WASP) and 0.0216276 (HD) for normalized truncated densities under the captured definitions, with no shape change within their existing finite support. Jeffreys emitted density at 5, 10 and 100 for support [5, 100] matched SciPy while the direct method returned `None` at 10.

The spline-order comparison reused the same arrays and parameters throughout. The likelihood appends unseen stages as it encounters affected datasets. For example, HD emitted `T7, BKG7, XYyear3, ROLL7, T8, BKG8, ROLL8, T9, BKG9, ROLL9`. This means the shared XY stage saw visits 8 and 9 before their declared TF/BKG corrections. At the fitted points, enforcing the declared sequence in the independent replay changed log likelihood by +27.34351 (WASP) and +17.52453 (HD), with largest mean changes 308.00 ppm and 379.67 ppm. Across all six points the same effect remained. The declared-order experiment is a comparison with an alternative ordering and has no status as a corrected reference. Repeated fresh processes reproduced the scalar references exactly under the same seed. The HD check with hash seed 78 reproduced its fitted and perturbed densities and emitted order. That check does not establish order invariance to dataset reordering. No optimizer or long MCMC was run.

### Measured cost

Each primary used 13 warmed fixed-vector and 13 three-point alternating evaluations, one native thread per runtime. Model/spline/noise attribution wraps actual calls in a separate pass and times native spline construction by operation. Fixed/varying medians are from the uninstrumented calls. Startup begins after imports and separates configuration from generating all legacy functions. Peak RSS is the full probe process high-water mark on macOS and includes imports and diagnostic work, not the incremental sampler footprint.

| Workload | LC rows / dimensions | Resolve / build | Fixed median / range | Alternating median / range | Peak RSS |
| --- | --- | --- | --- | --- | --- |
| WASP-76 b | 19,528 / 59 | 1.27 s / 28.14 s | 14.17 ms / 13.87–14.45 ms | 14.74 ms / 14.04–15.05 ms | 466 MiB |
| HD 209458 b | 35,863 / 43 | 0.59 s / 4.33 s | 17.17 ms / 16.55–17.66 ms | 18.16 ms / 16.81–18.95 ms | 527 MiB |

| Median in alternating attribution pass | WASP-76 b | HD 209458 b |
| --- | ---: | ---: |
| Deterministic base mean | 1.29 ms | 2.62 ms |
| Univariate fitter sum | 3.94 ms | 3.98 ms |
| Bivariate fitter sum | 6.51 ms | 7.12 ms |
| Noise scores (Gaussian or RotationCelerite groups) | 0.19 ms | 1.79 ms |

WASP's 42 univariate fits each took 0.077–0.120 ms, and XY0/XY2/XY3 took 1.05/0.48/4.98 ms. HD's nine univariate fits took 0.415–0.455 ms each, and XYyear3 took 7.12 ms. Spline construction accounted for roughly 71% and 61% of the respective alternating median wall times (attribution and elapsed times come from separate passes). These figures leave out the separate FITPACK evaluation/reduction overhead. The first throughput target is to remove repeated scientific construction and reuse invariant indexing, leaving the measured fit work intact until an equivalence or scientific change is approved. No production performance optimization was carried out.

### Extended executability and controls

- The specified HD two-season run uses the actual spelling `run_PC_year1+2_woTESS_v0`. All 63 required files were absent at its configured home path. Redirecting only that path to `/Volumes/CAUP1bis/Data/lisa/HD209458` in a scratch copy reached the LDTk lookup and stopped because the home pickle lists `CHEOPS` and `TESS`, without `CHEOPS/CHEOPS.band`. A separate scratch attempt deliberately used the archived prior directory at `/Volumes/CAUP1bis/Projects/CHEOPS/Axis2/target_studied/HD209458/lisa_analysis/priors_definition`. Its distinct LDTk pickle provides the requested filter. With both archival inputs the generation passed, 29 free identities matched the saved names, and a named fit gave log likelihood 327588.89562836, log prior 52.53151903 and log posterior 327641.42714739 across 46,267 LC rows. The configuration has one SA rotation realization, an active eccentricity PolarPrior, shared roll followed by two centroid groups and then TF/BKG. Visits 1104 and 1105 share an instrument model. These are candidate extended results with an explicit input path override. Neither the chain-era source of the LDTk priors nor its actual resolved prior hyperparameters are proven.
- The mounted disk contains `run_All_v4_2gauss`, `run_All_v3kelp` and `run_All_v5kelp-refl` with common 261-file manifests. All historical inputs named in those manifests exist. The active LISA constructor raises `TypeError` on the archived drivers' `Posterior(object_name=...)` call and uses a different config interface. Historical drivers were inspected statically and the incompatible constructor was checked in isolation. No attempt executed the drivers, ran a chain, remapped their inputs onto home observations or recovered the historical environment.
- Kelp native thermal classes and the CHEOPS bandpass import from installed Kelp `0.5.1.dev32+g219a92284`. The standalone Cython thermal control used a blackbody at 6329 K, 20×100 integration, the CHEOPS filter binned by ten, a synthetic orbit and A/B/A hotspot shifts. A/B/A was array-identical for the repeated state. At 256 phases the first call took 0.43 s and warmed calls 2.3 ms. At 1,640 phases calls took 13.2–13.5 ms. The two grids produced approximately 1.76–12.59 ppm and a 0.58 ppm max hotspot-shift perturbation. This is a package-level smoke/timing control with a synthetic spectrum choice. The legacy LISA `kelp.jax` import fails with JAX 0.7.2 (`ModuleNotFoundError: jax.config`) and disables the combined emitter gate. Historical thermal PHOENIX and reflected-light performance remain pending.
- The isolated linear scaling check used times [1, 2, 3] and values [4, 8, 12]. With range scaling, predicted values at [0, 1.5, 2, 2.5, 4] were [-1, -0.5, 0, 0.5, 1]. A constant regressor returned zero across the interpolation and endpoint-fill cases. Production linear behavior with binding and composition remains B2b work.

### Reproduce the primary reports

Use the [R09 scratch cache adapter, interpreter and one-thread exports](#maintained-suite-references-and-reproduction) and its pandas 2.3.3 overlay. Run the two primary cases sequentially, with fresh output file paths. The current scientific code of the B0 checkout is the same legacy code as `c1166e7`. The capture harness lives in the B0 checkpoint. Inputs must match [the manifest](b0_input_manifest.json). The full scratch JSON includes each visit's min/max/RMS/digest for mean, component, stage and residual arrays. The compact reference contains selected per-visit summaries and the overall digest for each array-summary family.

```sh
b0_run=$(mktemp -d /private/tmp/lisa-b0.XXXXXX)
b0_targets="$HOME/Projects/CHEOPS/Axis2/target_studied"
export PYTHONHASHSEED=77 LOGURU_LEVEL=ERROR
"$r09_python" -m tests.architecture_refactoring.probe_b0_photometry wasp \
  "$b0_targets/WASP-76/lisa_analysis/run_CHEOPS_2seasons/config_file.py" \
  "$b0_run/wasp.json"
"$r09_python" -m tests.architecture_refactoring.probe_b0_photometry hd \
  "$b0_targets/HD209458/lisa_analysis/run_PC_year3NTESS_v0/config_file.py" \
  "$b0_run/hd.json"
```

Compare named points, bindings and scientific results. Array-summary set digests use SHA-256 of `json.dumps(group, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()` over keys `components`, `stages`, `base_mean`, `corrected_mean` and `residuals` in each scratch result. Exact hashes describe this interpreter and numerical stack. Cross-platform or new-backend qualification should compare arrays with documented numerical tolerances. The input files, chains and analysis products stayed external. The reference report holds summary evidence and the named probe values.

### Maintained regression checks

The maintained command `python -m unittest discover -s tests/architecture_refactoring -t .` passed all 75 tests under pandas 2.3.3 and all 75 under pandas 3.0.0. The R15b command `python -m tests.architecture_refactoring.reader_compatibility --reference corrected` reproduced SHA-256 `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8` byte for byte under both overlays. The B0 primary reports were captured under pandas 2.3.3. Production implementation files and historical reference suites were unmodified.


## B1a common photometric foundation

B1a implements the primary batman and independent normalized Gaussian slice of R10/R11/R16. It runs with the established macOS ARM64, Python 3.11.11, NumPy 2.1.3 and batman-package 2.5.3 environment. The two production inputs are verified against the B0 manifest. Both reduced configurations compile through the public configured entry and the legacy generator. They preserve the resolved B0 priors and physical values for active coordinates. WASP removes the two analytic Gaussian phase contributions, their eclipse masks, the inactive circular polar-prior definition and the ordered residual splines. HD removes both cosine phase components and their masks, the splines, and the two RotationCelerite groups and GP priors. HD scores the retained visit jitters with independent normalized Gaussian terms in this projection. No original scientific files change.

### Batman and composition controls

The qualified ARM64 extension contains the eccentric-anomaly iteration-cap diagnostic. The native solver caps the Newton iteration at 1000 and sets a generic RuntimeError. The installed Python `light_curve` method has no structured failure classification and also calls limb-darkening kernels. B1a retains the close-orbit restriction, the narrow RuntimeError guard around the single native flux call and the existing strict initialization option. Focused fault injection verifies ordinary rejection, propagation in strict mode and propagation of ValueError. Valid points recover exactly after rejection. A stable typed failure would allow both paths to adopt the same classification. [batman 2.5.3 native source](https://raw.githubusercontent.com/lkreidberg/batman/v2.5.3/c_src/_rsky.c)

Nonlinear LD uses the same fixed numerical constructor seed and integration options as the legacy observed-grid emitter. Each component updates all physical coefficients in batman order and retains independent mutable geometry. The synthetic passband fixture qualifies fixed/aliased nonlinear coefficients with a finer direct integration calculation and nontrivial exposure integration. Both primary projections compare compatible free-coefficient models directly to the legacy generator. The focused two-planet fixture compares the visible primary-transit perturbations with independently built batman and the generated legacy joint mean and posterior. It shares the stellar density and quadratic LD, uses separate planetary orbits and scores the composed visit once.

Both original current configurations were also exercised directly from their original working directories using the public `Posterior.from_config(..., backend="configured")` entry. Both stopped with an explicit active `phasecurve_model` diagnostic. The configured resolver supplies a temporary logger sink during its single execution so the WASP source can use its existing config-log guard without importing the legacy analysis stack or opening a log in the original run. Both source fingerprints matched after the calls. The legacy configuration reader retains its existing default globals.

### Projection evidence and reproduction

The two reduced workloads retained 19,528 scored rows in 14 WASP visits and 35,863 scored rows in seven HD visits, together with all 112 and 24 auxiliary inputs respectively. The canonical free dimensions are 52 and 28. The saved fitted values and B0 epoch perturbations were projected by identity. B0's phase-amplitude perturbation maps to the same reduced science as the fitted point because its parameter belongs to B1b. Additional isolated trials changed one visit offset, one visit jitter and one bandpass input. A 2 ppm additive offset changed exactly the selected visit mean. A 2 ppm jitter perturbation changed only the selected uncertainty array while the full mean remained identical. HD's TESS radius ratio changed the four TESS segments only. WASP's shared nonlinear coefficient changed the three visits with projected primary-transit samples at the captured ephemeris.

The probe compares every transit, planetary sum, dilution, offset, drift, complete mean, effective error, observed residual, Gaussian term and its total. It checks active marginal prior terms against legacy and verifies the B0 transit fingerprints available for the selected visits. Use the independent orbit calculation and direct batman with fixed and aliased coefficients bound through their physical values. The maintained fixture also builds an equivalent legacy model with all its limb-darkening coefficients free. Both backends receive the same physical values. The inverse-calibration round trip verifies the undiluted zero-centered frame and rejects zero dilution. Exact scalar and blob agreement between local serial and two-worker spawn was checked on the nonlinear passband and indicator fixture after its temporary sources were deleted. A/B/A and B/A/B and interleaving distinct engines check independent native state.

Use the [R09 interpreter, cache adapter and one-thread exports](#maintained-suite-references-and-reproduction). With pandas 2.3.3, the following commands resolve verified production inputs in scratch and retain only numeric summaries and raw timings.

```sh
b1a_dir=$(mktemp -d /private/tmp/lisa-b1a.XXXXXX)
"$r09_python" -m tests.architecture_refactoring.probe_b1a_photometry wasp "$b1a_dir/wasp.json"
"$r09_python" -m tests.architecture_refactoring.probe_b1a_photometry hd "$b1a_dir/hd.json"
"$r09_python" -m tests.architecture_refactoring.benchmark_r09   --init-repeats 2 --hot-repeats 1 --batches 5 --batch-seconds .06 > "$b1a_dir/euler-b1a.json"
```

The timing harness measures resolution and scientific construction separately, after imports and input verification. Warm timings use prepacked native-order points, independent model/likelihood/blob calls, seven batches of 90 evaluations per fixed or alternating case, and sequential workloads on one native thread. Each entry's first call is recorded separately. Subsequent first calls can reuse initialized observation grids. The scaling controls use the new engine with one, two or four original visits, plus deterministic decimation of the first visit for row-count variation with visit count fixed. Each timing comparison scores the same reduced scientific workload in both engines.

| Projected workload | Named point | Log likelihood | Log prior | Log posterior |
| --- | --- | ---: | ---: | ---: |
| WASP-76 b | Saved fit | 129994.68377613 | 359.92235217 | 130354.60612830 |
| WASP-76 b | Transit epoch +0.00002 d | 129995.90658541 | 358.41266469 | 130354.31925009 |
| HD 209458 b | Saved fit | 239010.03185100 | 165.36071571 | 239175.39256670 |
| HD 209458 b | Transit epoch +0.00002 d | 239006.73890826 | 165.39501766 | 239172.13392591 |

All six tested points per target reproduced across fresh runs. Maximum absolute differences between the configured stage arrays and their direct references were zero for both transit perturbations and composed means in these trials. Geometric conversion values also agreed exactly for the projected points. The report retains individual visit scores and the perturbations. The normalized joint scores are compared with the projected legacy likelihoods and independent sums using the existing tolerances. Full B0 likelihoods include other scientific components and have different meanings. [Raw timing and numerical evidence](../../tests/architecture_refactoring/benchmark_results/b1a_photometry_macos_arm64.json)

### Performance results

| Projection and backend | Resolve / build | First mean | Warm mean fixed / alternating | Warm likelihood fixed / alternating | Warm blob posterior fixed / alternating |
| --- | ---: | ---: | ---: | ---: | ---: |
| WASP-76 b configured | 364 / 446 ms | 0.942 ms | 0.442 / 0.653 ms | 0.567 / 1.040 ms | 0.580 / 0.804 ms |
| WASP-76 b legacy | 282 / 4,301 ms | 0.625 ms | 0.358 / 0.574 ms | 0.637 / 0.821 ms | 0.614 / 0.832 ms |
| HD 209458 b configured | 176 / 226 ms | 2.417 ms | 1.590 / 2.019 ms | 1.958 / 2.255 ms | 1.782 / 2.198 ms |
| HD 209458 b legacy | 126 / 1,596 ms | 2.018 ms | 1.588 / 2.002 ms | 1.847 / 2.318 ms | 1.857 / 2.487 ms |

WASP's projected standalone mean was slower in both captures (about 10–14% alternating). The alternating likelihood timing was variable. The final measured median was 1.040 ms versus 0.821 ms legacy with two configured batches at 2.79 and 3.00 ms per evaluation. The other capture gave 0.756 ms versus 0.782 ms. Both captures had similar or lower configured blob posterior times. The recorded stage/callback differences should guide diagnosis, without interpreting a noisy isolated likelihood result as an end-to-end speed difference.

At fixed first-visit size 410/820/1,640 rows, the configured WASP model took 0.041/0.073/0.136 ms. One, two and four original visits with 1,640/3,118/6,016 rows took 0.139/0.213/0.285 ms. HD's model for 1,620/3,240/6,480 rows of the first visit took 0.121/0.225/0.420 ms. One, two and four HD visits with 6,480/13,617/24,807 rows took 0.451/0.746/1.106 ms. Visit-count controls inherit actual phase coverage. A visit with more in-transit rows incurs more nonlinear intensity integration per point.

The established R09 benchmark was run on the pre-B1a checkout `a02451e` and the final B1a implementation. The shorter final repeat retains R09's calibrated per-call methodology and reports raw cold and hot samples. Configured alternating blob medians for EulerCam A/B/C were 36.64/75.09/74.40 µs before B1a and 37.91/76.77/77.81 µs after it. Fixed-vector scalar medians were 20.31/38.01/37.81 µs before and 21.33/40.41/41.88 µs after. Case C's repeated scalar increase and the pre-existing two-visit standalone model overhead are tracked in the review below. Configured cold resolution increased from 18.11/30.30/30.32 ms to 20.34/34.50/33.74 ms. Native construction remained under 0.4 ms for these controls.

A targeted case C comparison on both workspaces used `benchmark_r09 --model-profile C --batches 5 --batch-seconds .06`. The pre-B1a/B1a standalone means took 23.29/24.86 µs configured and 19.38/20.28 µs legacy. With pre-expanded transit arguments the configured means took 21.50/22.28 µs. This accounts for part of the existing two-visit overhead in KI-24 and measures its growth under B1a. The configured prior-alone medians were 3.55/3.58 µs. The new temporary logging sink cost a median 2.61 ms to add and remove across 21 samples. This explains much of the observed cold resolver increase and is outside model evaluation. The repeated scalar case C cost rose 4.07 µs in the full controls. The targeted measurements found smaller changes in the component paths, while the paired legacy model also ran more slowly in those processes. Keep the cost recorded and avoid optimizing this cheap workload speculatively. The measured production projection overhead is small beside the full-workload spline fits measured in B0.

### Integration and reference checks

On macOS ARM64, `python -m unittest discover -s tests/architecture_refactoring -t .` passed all **79 maintained tests** under each of pandas 2.3.3 and 3.0.0. The first runs identified a worker-readiness diagnostic regression caused by the new visit validation. The message again reports the requirement for one Gaussian term and adds the calibration and transit requirements. Both full reruns passed with the existing assertion and approved numerical tolerances.

The [R26 reproduction commands](#r26-usage-and-reproduction) reproduced the corrected R15b report byte for byte on both overlays (SHA-256 `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`). The archived R01 runner at `68bc766` matched the committed historical reference (`eb1ca04c79bdc6abb6bc751c3d4fd6ebfd39c3c7582707241e67ebf0f747c2fc`). The archived R15a runner at `ebc2911` reproduced the approved characterization (`427a10968943ace7e675fd63e2f9302865ab05161cfbbe97797f0911718d358b`).

For the A/B/C EulerCam emcee fixtures, the resolved scientific digests match those from `a02451e`. A case A chain initialized with the existing explicit ensemble and seed `121` ran for two steps on `a02451e` and continued for two steps on B1a. Its complete coordinate, log probability and blob arrays exactly matched the uninterrupted four-step chain from `a02451e`. This check covers equivalent Milestone A specifications and the R26 restart protocol. Production exploration and Linux/SLURM qualification are release gates in the roadmap.

## B1b analytic phase and occultation

### Legacy scientific conventions

In the table, `q = (t - tic)/P` uses the epoch of inferior conjunction and period in days. Analytic phases use a linear time angle, including on eccentric orbits. Eccentricity and the remaining orbital coordinates enter the occultation geometry separately. Fluxes are signed and have units of normalized stellar flux.

| Family | Intrinsic or standalone term | Phase, offsets and domain | Exposure and occultation |
| --- | --- | --- | --- |
| Gaussian | `Foffset + A exp(-(x-Phi)^2/(2 sigmaPhi^2))` | `x = 2*pi*(q - floor(q) - 0.5)` is zero half a period after `tic`. `Phi` and width are radians. Positive `Phi` shifts the peak later. The difference `x-Phi` is unwrapped, so the two sides of the wrap can differ. `A` is the peak above `Foffset`, with either sign permitted. Width sign drops out and zero width is mathematically undefined at the peak. The optional constant belongs to the individual component. | Legacy evaluates the expression at each midpoint. If enabled, multiply by secondary visibility averaged by batman. |
| Sine or cosine | `A/2 * wave` for the zero mode. `A/2 * (1 + wave)` for semi-amplitude mode. The parameter or numeric-floor mode adds `Foffset` to the latter. | `wave = sin` or `cos` at `2*pi*q/factor_period + Phi`. Offsets are radians, with positive phase advancing the wave. `abs(A)` is peak to peak. For cosine and `Phi=0`, the floor mode gives `A + Foffset` at `tic` and `Foffset` half a wave period later. Legacy also has a constant `C` option. | Same midpoint or midpoint-times-visibility convention as Gaussian. |
| Standalone batman secondary | `Frat * (V - 1)` | The signed `Frat` is the depth for a total occultation. Zero reference is out of eclipse. Batman derives a periodic superior-conjunction epoch from `tic`, `P`, eccentricity and periastron. Inclination, radius ratio and the scaled semimajor axis determine projected overlap. The latter uses either the existing density conversion or the direct `a/Rstar` binding. | Batman integrates the uniform-brightness visibility once using equally weighted, equally spaced endpoint samples for factors greater than one. Primary transit uses the same native sampling rule with its own separate model and limb darkening. |

The legacy emitter explicitly warns that Gaussian and sinusoidal phase shapes lack supersampling when the instrument factor is greater than one. Installed batman 2.5.3 builds the endpoint grid around every timestamp and averages native flux rows. LISA also has a midpoint-subdivision helper in `time_series_toolbox.py`, used by the dynamical Rebound emitter. The legacy gravity-group batman and analytic paths here do not call it. Factor one evaluates the timestamp itself, independent of the stored exposure duration. The two production configurations use factor one with the stored `0.02043402778 d` value. These settings carry no measurement of the actual exposure duration.

In an eccentric control (`P=2 d`, `a/Rstar=8`, `i=88 deg`, `e=0.13`, `omega=38 deg`, `Rrat=0.11`), a 250 ppm Gaussian with width `0.07 rad`, peak at `0.16 rad` and 40 ppm floor was evaluated across both contacts. The largest differences between the legacy midpoint flux times averaged visibility and the sample-wise product average were 0.055 ppm at `0.001 d` (41 samples), 12.982 ppm at `0.02043402778 d` (101 samples) and 58.909 ppm at `0.06 d` (501 samples). Using the product of separately averaged flux and visibility gave 0.049, 10.711 and 32.588 ppm respectively. The owner approved product averaging as opt-in. [KI-34](KNOWN_ISSUES.md#b1b-investigation-findings)

### Configured composition and integration

An unmasked phase adds its signed intrinsic flux. A masked phase multiplies its entire intrinsic flux, including its own baseline, by its selected planet's uniformly bright visibility. The WASP second Gaussian has zero baseline. A standalone eclipse adds its signed zero-outside term without changing the level or variability of other components. For an unmasked phase plus standalone eclipse, the selected independent depth determines how much flux is removed. Choosing that depth consistently with the planet flux at eclipse is the user's scientific responsibility.

Configured construction rejects standalone and masked contributions for the same planet and visit. With only the legacy selections available, this would be ambiguous even when the author intended separate physical terms. The legacy joint emitter also reused the mutable secondary flux scale, which can suppress the masked phase. Adding a depth of zero in the standalone part altered the mean by 285.24 ppm on a synthetic 413-row grid. An explicit future combination would need a separate physical flux identity and a documented eclipse rule. Two masked components with common bindings share visibility. Components with different planets or secondary geometries evaluate visibility separately. [KI-35](KNOWN_ISSUES.md#b1b-investigation-findings)

Set `phase_exposure_LC = {'LC_example_inst0': 'product'}` in the executable configuration to opt into sample-wise integration for the selected instrument model. LISA constructs the same equally spaced endpoint locations as native batman would use. It asks batman for instantaneous visibility at those locations, multiplies by instantaneous intrinsic flux and averages the product exactly once. Primary transits and standalone eclipses use native averaging in both settings. In default `legacy` mode, the phase shape remains instantaneous and any native mask is averaged. Diagnostics carry the integration choice, factor and resolved geometry. All directly returned diagnostic arrays use the observed row grid. The average of the product is the array that reconstructs the scored mean, alongside primary and standalone contributions. A product of the two separate diagnostic averages generally differs.

The supported legacy harmonics include sine, cosine, configurable period factor, zero and semi-amplitude modes, numeric floors, parameter-bound floors and offsets, and the named ellipsoidal and beaming cases. The unmasked constant variant is available. The legacy masked constant defines no radius binding and is rejected with a configuration diagnostic. Lambertian and the physical Kelp and SPIDERMAN paths remain outside the qualified subset. Phase periods and period factors must be positive, Gaussian widths nonzero, and native secondary geometry finite and elliptic. Flux and phase parameters retain their signed domains. KI-27's narrow runtime guard applies to the single native secondary flux call, with strict initialization propagation and validated subsequent recovery.

### Independent numerical controls

The circular eclipse control compares batman visibility to the analytic area of two intersecting discs, covering total, partial, grazing, and zero occultation. An eccentric, integrated standalone control derives conjunctions independently from the true and mean anomalies and then evaluates direct batman with positive and negative depths. A standalone configuration using the existing direct `a/Rstar` option also matches the independent secondary calculation. Primary transits continue to use the qualified density binding. Tests alternate orbital coordinates, inject a RuntimeError at the native call and confirm identical subsequent valid results. A separate control interleaves independently constructed configured evaluators, varies only one phase instance, checks the orbital wrap and exercises fixed and aliased coefficients. The same geometry is called once for both Gaussian instances. Independent planet epochs produce separate visibility arrays. The existing integrated-primary B1a controls continue to run.

The opt-in test verifies exact factor-one agreement for complete means and visible flux. For nontrivial factors, a 4,096-midpoint numerical integral supplies a separate reference across both contacts. The table gives maximum absolute error in ppm for the rapidly varying masked Gaussian. Durations are in days. At factor 101, the independent smooth cosine integral errors were about 0.000001, 0.00031 and 0.00266 ppm for these durations. At the longest duration, multiplying the separately averaged diagnostic arrays differed from their averaged product by 35.65 ppm at factor 101.

| Exposure (d) | Factor 1 | Factor 21 | Factor 101 |
| ---: | ---: | ---: | ---: |
| 0.001 | 0.457 | 0.0333 | 0.00672 |
| 0.02043402778 | 27.97 | 1.95 | 0.395 |
| 0.06 | 75.21 | 5.74 | 1.16 |

The 21-sample controls compare equivalent legacy and configured standalone, unmasked phase plus standalone, and masked two-Gaussian predictions at two named points. Errors are at floating-point scale. The phase-only unmasked public configuration also resolves with the same free scientific identities as the legacy entry. The configured product path changes only the authorized integration convention.

### Production projections

The [B0 manifest](b0_input_manifest.json) verifies the original configuration, observation and prior-dependency bytes. The two B1b scratch projections retain all authorized astrophysics, calibration and visit jitters. WASP keeps 19,528 scored rows, 112 auxiliary files, 59 free coordinates and 28 Gaussian instances across 14 visits. Its scratch configuration disables residual splines and removes the inactive PolarPrior definition. HD keeps all 35,863 scored rows, 24 auxiliary files, 34 free coordinates and seven cosine instances. Its projection disables residual splines, replaces the two RotationCelerite groups with normalized independent Gaussian scoring and removes the associated GP and Jeffreys priors. Both use the B0 resolved values and conditions. Both original public configured builds now stop with an explicit active `decorrelation_likelihood_LC` diagnostic. HD will also need its GP and prior work for release. No original scientific inputs were edited.

The probe compares legacy and independent predictions for transit, analytic phase, geometry, visibility, calibration, effective error, residual and one normalized Gaussian score per visit. Selected emitted B0 transit and phase fingerprints reproduce. Additional points perturb WASP Gaussian 2 or the HD TESS amplitude alone, and separately perturb each system's shared transit epoch. The first HD CHEOPS band is unaffected by the TESS-only shift. The maximum absolute configured versus legacy mean difference across both projections is `4.45e-16` normalized flux. The independent geometry calculation and direct secondary had maximum visible-fraction differences of `5.04e-11` (WASP) and `2.79e-11` (HD), with mean differences below `9e-15`. Gaussian totals and supported prior terms agree within the existing thresholds.

| Target | B0 named point | Projected log likelihood | Projected log prior |
| --- | --- | ---: | ---: |
| WASP-76 b | Saved fit | 131027.20385089 | 382.05816301 |
| WASP-76 b | Transit epoch perturbation | 131028.60322761 | 380.54847553 |
| WASP-76 b | Phase amplitude perturbation | 131026.85139805 | 382.05816301 |
| HD 209458 b | Saved fit | 238980.48639620 | 200.69583427 |
| HD 209458 b | Transit epoch perturbation | 238977.16660016 | 200.73013622 |
| HD 209458 b | Phase amplitude perturbation | 238957.67226300 | 200.69583427 |

### Reproduction

Use the [R09 interpreter, pandas overlays, cache adapter and one-thread exports](#maintained-suite-references-and-reproduction). Run the following sequentially with pandas 2.3.3 on an otherwise idle machine. The projection commands fingerprint the original inputs and write only the projected results and timings. The controls use scratch copies of maintained fixture data and an independently defined time grid.

```sh
b1b_dir=$(mktemp -d /private/tmp/lisa-b1b.XXXXXX)
for b1b_case in wasp hd controls; do
  "$r09_python" -m tests.architecture_refactoring.probe_b1b_photometry \
    "$b1b_case" "$b1b_dir/$b1b_case.json"
done
for b1b_case in wasp hd; do
  "$r09_python" -m tests.architecture_refactoring.probe_b1a_photometry \
    "$b1b_case" "$b1b_dir/b1a-$b1b_case.json"
done
"$r09_python" -m tests.architecture_refactoring.benchmark_r09 \
  --init-repeats 2 --hot-repeats 1 --batches 5 --batch-seconds .06 > "$b1b_dir/euler-b1b.json"
```

For the matched EulerCam baseline, run the same R09 command from an archive of `14d5f7d`, with that archive first in `PYTHONPATH`. The production and 21-sample controls use seven batches of 65 fixed or alternating calls after binding, with the first call recorded separately. Isolated configured timings measure primary transits, secondary geometry, orbital cycles, intrinsic phases, calibration and scoring. These stages are also recorded for attribution and are not additive timing budgets. The legacy scalar entry in the probe extracts the scalar from its generated blob callback. The first call of each entry is timed at the start of that callback's measurement and can reuse native geometry initialized by another callback. Regression and reference commands follow [R26 reproduction](#r26-usage-and-reproduction).

### Performance

Timings below are from sequential macOS ARM64 captures with Python 3.11.11, pandas 2.3.3, NumPy 2.1.3, batman 2.5.3 and one native thread. Each row describes a matching configured and legacy scientific workload. Product integration is a separate numerical convention measured against the configured legacy convention on the same synthetic control.

| B1b projection / backend | Resolve / build (ms) | First mean (ms) | Warm mean fixed / alternating (ms) | Warm scalar fixed / alternating (ms) | Warm blobs fixed / alternating (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| WASP configured | 943 / 433 | 1.733 | 0.982 / 1.318 | 1.156 / 1.488 | 1.155 / 1.502 |
| WASP legacy | 885 / 6,508 | 1.740 | 0.774 / 1.107 | 1.029 / 1.372 | 1.027 / 1.367 |
| HD configured | 301 / 218 | 3.065 | 1.901 / 2.480 | 2.078 / 2.740 | 2.074 / 2.738 |
| HD legacy | 265 / 2,565 | 2.737 | 1.810 / 2.388 | 2.166 / 2.698 | 2.169 / 2.777 |

WASP's standalone mean was about 19% slower in both captures for varying parameters. The varying blob cost was 8–10% higher. In the final capture the configured varying stage medians were 0.480 ms for primary transit, 0.340 ms for secondary visibility, 0.034 ms for phase cycles, 0.336 ms for the 28 intrinsic Gaussian instances, 0.061 ms for calibration and 0.146 ms for Gaussian scoring. Shared visibility used 14 native models and calls per evaluation for 28 phase instances. HD's varying mean ran about 4–6% slower and the blob medians differed by less than 2% in the two captures. HD spent 1.808 ms on its primary transits, 0.394 ms on secondary visibility and 0.149 ms on intrinsic phase functions in the final capture. Full WASP legacy timings in B0 are dominated by residual spline fits. These reduced numbers establish the analytic stage cost.

For 326 synthetic observations with factor 21, the configured standalone eclipse's fixed and varying blob medians were 0.064 and 0.829 ms. The equivalent legacy medians were 0.067 and 0.829 ms. On the two-band multi-phase control, the configured legacy convention took 0.163 / 1.274 ms fixed / varying for blobs and product took 0.211 / 1.323 ms. The added cost was about 0.05 ms in each regime. The changing eccentric geometry dominates the varying path at this row count. The raw report also records the standalone and unmasked-plus-eclipse parity errors and complete timing samples.

For unchanged EulerCam A/B/C workloads, varying configured blob medians went from 37.46 / 74.94 / 76.09 µs on B1a to 37.35 / 75.73 / 75.56 µs on B1b. Fixed scalar medians went from 20.86 / 40.23 / 39.04 µs to 21.22 / 39.02 / 39.30 µs. Cold configured science builds stayed below 0.37 ms and the first scalar calls below 0.14 ms. The B1a-only WASP and HD projections reproduced all comparison and perturbation records exactly. Their B1b-captured varying configured blob medians were 0.782 and 2.151 ms, within 3% of the 0.804 and 2.198 ms previously recorded for B1a. [Raw timing, parity and integration evidence](../../tests/architecture_refactoring/benchmark_results/b1b_photometry_macos_arm64.json)

### Integration and chain compatibility

The focused spawn control serializes the resolved two-band fixture and deletes the source fixture before workers start. It uses two masked Gaussian components and five-sample product integration in one band, plus an unmasked cosine in the other. The bounded two-worker map matched serial scalar and blob outputs exactly for alternating points. Valid native output recovered exactly after rejected points and fault injection. The B1a A/B/C and both complete B1a projection digests stayed identical across the B1b implementation. An EulerCam A chain ran for two steps on `14d5f7d` and resumed for two steps on B1b with the same explicit ensemble and seed `121`. Its coordinate, log probability and blob arrays exactly matched the uninterrupted four-step chain from `14d5f7d`.

The first maintained suite runs exposed an incomplete-occultation diagnostic regression. B1b now reports that an active `occultation_model` needs assigned batman instances, preserving the existing check. All **87 maintained tests** passed on both pandas 2.3.3 and 3.0.0 with `python -m unittest discover -s tests/architecture_refactoring -t .` after the final direct-axis check was added. Existing scientific tolerances and assertions were retained. The corrected R15b reports both matched SHA-256 `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`. Archived R01 at `68bc766` matched `eb1ca04c79bdc6abb6bc751c3d4fd6ebfd39c3c7582707241e67ebf0f747c2fc`, and R15a at `ebc2911` matched `427a10968943ace7e675fd63e2f9302865ab05161cfbbe97797f0911718d358b`.

### B1b closing stellar control

The public resolver binds ellipsoidal and beaming components without an eclipse mask. At three totality rows, both Gaussian phase contributions are zero and the combined astrophysical perturbation equals the stellar harmonics. `PhaseSpec.is_stellar` identifies these two families. Their arrays remain independently accessible, and `intrinsic_planet_flux` excludes them. The control checks the authoring path and rejects an invalid resolved record carrying an eclipse geometry for a stellar term. All nine tests passed with `python -m unittest -v tests.architecture_refactoring.test_b1b_photometry` under pandas 2.3.3. [Owner decisions](DECISIONS.md#b1b-closure-and-b2a-authorization)

## B2a ordered spline decorrelation

The legacy generator concatenates each operation's participating datasets in the insertion order of its `match datasets` mapping. A residual is observed flux minus the current calibrated mean, in the observed normalized-flux frame, before the next operation. Univariate operations concatenate X, apply NumPy's default `argsort`, then center the permuted residual by its unweighted mean. They fit `UnivariateSpline` and predict at the original observed X rows. Bivariate operations preserve member and row order when gathering paired X and Y, center in that order, fit `SmoothBivariateSpline`, and evaluate paired observations with `grid=False`. The corrected runner precomputes the univariate order and its inverse. Each production operation uses cubic fits, unit weights, SciPy's default smoothing target (the number of group observations with unit weights) and adaptive knot selection. No time-based interpolation or observation uncertainty weighting enters the fit. [Legacy univariate emitter](../../lisa/posterior/core/likelihood/decorrelation/spline_decorrelation.py) · [Legacy bivariate emitter](../../lisa/posterior/core/likelihood/decorrelation/bispline_decorrelation.py)

KI-30 changes the inter-operation order. `order_models` determines when each operation runs, independent of the order in which the user lists the light curves. Match mapping order still affects concatenation, including the treatment of tied coordinates. Representative current temperature series have 30–76 distinct coordinates among thousands of rows per visit. Both targets have unique scored timestamps within each visit. The resolver requires exact, unique positional timestamps and matching companion identities, and does not infer a different mapping from roughly matching times. The maintained fixture has unsorted and tied indicator values. Its independent replay distinguishes declared from dataset-first order and confirms exact stage, subset, detrending and source-free serial/spawn comparisons under pandas 2.3.3.

The first direct check of the untouched WASP configuration resolved 45 operations and 59 free coordinates and returned a finite likelihood (`132516.97380141`) at the B0 fitted vector. Its source computes a stochastic stellar-density prior, so the direct check establishes full configuration support and a likelihood, independently of the exact B0-pinned prior. The PolarPrior declaration references two explicitly frozen eccentricity coordinates, so it contributes no free joint prior term under the existing legacy convention. Configured support still rejects active joint priors. The untouched HD configuration reports unsupported active GP prior settings.

### FITPACK fit validity and diagnostics

Each operation adds its corrections only after all of its observed predictions have been checked for finiteness. Nonfinite fit inputs or outputs and recognized smoothing convergence failures reject the complete proposal. Invalid row matches and impossible static fit settings fail during construction. Unexpected library exceptions and unfamiliar warning statuses propagate. The guarded calls capture SciPy 1.17.1 FITPACK warnings locally in each serial evaluator, avoiding repeated warning output during sampling.

Neither production workload emitted a fit warning at its checked points. A tied-coordinate bivariate control returned FITPACK rank status `ier=-19` and an observed sum of squared residuals of `4.499715068755052` against target `4.5`. The validation accepts rank warnings only when knots, coefficients and predictions are finite and the observed objective satisfies the smoothing bound and agrees with FITPACK's value. A second real FITPACK fit returned an insufficient-storage warning and was rejected before applying any rows. Unclassified statuses, including repeated workspace requests from severely degenerate controls, remain explicit errors. The test checks subsequent valid evaluation and propagation of an injected unexpected error.

Visit diagnostics retain initial and final means, every applicable correction in global order, their sum, the final observed residual and the independent normalized Gaussian score. `instrument_corrected` subtracts the polynomial and splines. `undilute` divides that result by the signed dilution and subtracts one. `undiluted_error` divides the observed uncertainty by the magnitude of dilution. An optional joint stage trace retains raw member-order residuals, centered fit-order residuals, fit status and the fitted object. `FittedSpline.predict` uses explicit indicator values, accepts interpolation within the observed univariate range or bivariate convex hull, and raises for requests outside that domain. No refit or arbitrary time-to-indicator mapping enters the prediction.

### Legacy, independent and configured comparisons

Fresh read-only runs of the original B0 legacy capture reproduce the original likelihood, prior, posterior and declared-order replay for all three named points on both targets. A second comparison pins the same B0 prior definitions. It holds the independent Gaussian scoring convention fixed between the emitted order and the declared order. The WASP scratch run includes all active scientific terms. The HD scratch run replaces the two GP likelihood groups with the existing visit-specific additive jitter Gaussian terms and omits the corresponding GP hyperparameters and Jeffreys priors. Both retain all spline operations and original observation arrays.

At the saved fit, the WASP joint Gaussian log likelihood increases by `27.34351292` and the HD projected Gaussian log likelihood increases by `102.69224123`. The largest observed mean changes are `308.00 ppm` and `379.67 ppm`. B0's `+17.52` HD difference applies to the GP-scored model. The Gaussian projection changes the comparison density and preserves the same ordered mean correction. These fixed-point differences establish the numerical impact of execution order. B7a addresses historical inference.

| Target | Emitted-order Gaussian log likelihood | Declared-order Gaussian log likelihood | Maximum change in mean (ppm) |
| --- | ---: | ---: | ---: |
| WASP-76 b | 132489.63028849 | 132516.97380141 | 308.00 |
| HD 209458 b projection | 246265.38678688 | 246368.07902812 | 379.67 |

The probe compares original, centered and fitted residual stages with direct SciPy, checks the updated and final calibrated means, reconstructs the joint Gaussian likelihood and verifies each active marginal prior term. It repeats these checks at the B0 fitted, epoch and phase-amplitude points and at separate phase shape, planetary baseline, contamination, local calibration and jitter perturbations. On HD, for example, a 30 ppm calibration perturbation on visit 7 leaves the initial means of visits 8 and 9 identical and changes their corrected means by up to 25.82 and 13.94 ppm. All four TESS segments retain identical means. The late change follows the shared fitted spline. The fixture separately verifies that an independent univariate correction stays independent of other visits.

### Reproduction

Use the [R09 interpreter, pandas overlays, cache adapter and one-thread exports](#maintained-suite-references-and-reproduction). With pandas 2.3.3, the original-reference test repeats the [B0 read-only commands](#b0-production-photometry-investigation) at the verified current sources. The following commands capture B2a controlled reference comparisons, fitted-stage timing and the synthetic memory control sequentially. The output contains scalar evidence and timings. Scoring arrays remain local to the evaluator and scratch instruments.

```sh
b2a_dir=$(mktemp -d /private/tmp/lisa-b2a.XXXXXX)
for b2a_case in wasp hd synthetic; do
  "$r09_python" -m tests.architecture_refactoring.probe_b2a_spline \
    "$b2a_case" "$b2a_dir/$b2a_case.json"
done
"$r09_python" -m tests.architecture_refactoring.benchmark_r09 \
  --init-repeats 2 --hot-repeats 1 --batches 5 --batch-seconds .06 > "$b2a_dir/euler-b2a.json"
```

### Performance and compatibility

Sequential measurements used macOS ARM64, Python 3.11.11, pandas 2.3.3, NumPy 2.1.3, SciPy 1.17.1 and one native thread. Each fixed or varying series uses five batches of five evaluations. The legacy callback uses the emitted order. The independent replay uses declared order with baseline predictions from configured photometry and repeats its input preparation. The replay likelihood timing starts from prepacked physical vectors and precomputed variances. Direct stage instrumentation separately measures FITPACK construction, residual gathering, centering and warning classification, prediction, and scatter.

| Projection | Configured resolve / build (ms) | First configured blobs (ms) | Configured warm scalar fixed / varying (ms) | Configured warm blobs fixed / varying (ms) | Legacy warm blobs fixed / varying (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| WASP-76 b | 1007 / 447 | 15.01 | 15.09 / 15.61 | 15.18 / 15.57 | 14.72 / 15.12 |
| HD 209458 b | 314 / 228 | 16.42 | 17.83 / 17.05 | 16.67 / 18.35 | 17.20 / 18.31 |

Varying configured likelihood calls took 15.34 ms for WASP and 16.53 ms for HD. The independent declared-order replay took 16.74 and 19.16 ms, and the legacy emitted-order likelihood took 15.02 and 17.61 ms. Varying configured means took 15.14 and 16.53 ms, visit diagnostics 15.77 and 17.63 ms, and full fitted-stage diagnostics 15.34 and 17.91 ms. The raw batches show measurement variation across the two density paths and across diagnostic calls.

| Fitted-point stage | WASP-76 b (ms) | HD 209458 b (ms) |
| --- | ---: | ---: |
| Initial astrophysical and calibrated means | 1.181 | 1.968 |
| Residual gathering across operations | 0.161 | 0.066 |
| Univariate FITPACK calls | 4.044 | 4.099 |
| Bivariate FITPACK calls | 6.752 | 7.340 |
| Prediction across operations | 2.531 | 2.456 |
| Scatter and dispatch | 0.188 | 0.075 |
| Gaussian scoring | 0.206 | 0.211 |

The 11-visit WASP `XY3` operation fits 14,968 rows and spent 5.16 ms in FITPACK and 0.93 ms in prediction. The three-visit HD `XYyear3` operation fits 20,614 rows and spent 7.34 and 1.26 ms in those stages. Adaptive FITPACK fitting remains the largest cost. Centering and warning checks took roughly 0.52 ms for WASP and 0.20 ms for HD. The legacy order can affect adaptive fit cost by changing the residual inputs. The independent replay times the same scientific order as the configured evaluation.

The two-band timing fixture uses visibility for both bands because the legacy per-dataset emitter fails on its mixed-mask variant. The configured scientific tests retain the mixed case. Varying synthetic blob calls took 0.260 ms configured and 0.228 ms legacy. The configured synthetic worker peak RSS was about 463 MB per process on macOS, including interpreter and libraries. It covers the bounded shared-spline fixture. Production probe processes peaked at 527 MB for WASP and 597 MB for HD with both backends and diagnostic comparisons loaded. [KI-36](KNOWN_ISSUES.md#b2a-investigation-finding)

The final maintained suite passed all **94 tests** with pandas 2.3.3 and 3.0.0. The source-free two-worker test matched serial scalar and blob values exactly. The bounded emcee test wrote and reopened a two-step spline-enabled chain. EulerCam A continued an older B1b HDF chain for two steps and reproduced the uninterrupted chain coordinates, log probabilities and blobs exactly. A/B/C and both B1a and B1b projections retained identical resolved digests. Corrected R15b reports under both overlays matched SHA-256 `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`. Archived R01 and R15a reproduced their approved digests `eb1ca04c79bdc6abb6bc751c3d4fd6ebfd39c3c7582707241e67ebf0f747c2fc` and `427a10968943ace7e675fd63e2f9302865ab05161cfbbe97797f0911718d358b`. [R26 reproduction](#r26-usage-and-reproduction)

The spline-free B1a and B1b projection controls repeated their stored scientific comparisons and perturbation records exactly. EulerCam A/B/C varying blob medians were 37.29 / 75.24 / 74.96 µs with B2a and 37.35 / 75.73 / 75.56 µs in B1b. EulerCam A fixed scalar rose from 21.22 to 23.70 µs in the separate R09 captures. A same-process comparison of the earlier and current no-spline scoring paths measured 20.81 and 20.93 µs per fixed A blob call. The HD B1b projection's varying blobs measured 3.02 ms in the B2a capture versus 2.74 ms in the B1b report. In a ten-pair comparison using the earlier and current scoring methods on the same initial conditions, the median paired change was 0.018 ms. These follow-ups qualify the scale of the dispatch change under paired conditions. [Raw timing, parity and worker memory records](../../tests/architecture_refactoring/benchmark_results/b2a_spline_macos_arm64.json)

## B3a scientific persistence and workflow

### B3a.1 resolved snapshot

`python -m unittest -v tests.architecture_refactoring.test_b3a_snapshot` passed both focused tests. The synthetic fit exactly preserved all resolved records, parameter order, row data and full scores after deleting its source directory and reconstructing in a fresh interpreter. Unknown schemas, altered identity and layout, and a damaged NPZ archive were rejected.

The unchanged current WASP configuration resolved 14 scored curves, 112 auxiliary series, 59 independent parameters and all 45 declared spline operations. A separate interpreter blocked access to the original configuration and observation paths and returned the identical tuple of posterior, likelihood and prior scores at the archived B0 fit point, `(132899.06047801292, 132516.97380141309, 382.0866765998266)`. One local measurement took 1.52 s for configuration and construction, 0.124 s for snapshot writing, 0.050 s for validated snapshot reading, and 0.522 s for fresh model construction. The compressed observation archive occupied 1,949,909 bytes.

The first dual-overlay run surfaced two watchdog test failures. Moving only the abrupt-exit callback to a dependency-light test fixture kept the original one-second deadline and assertion that the task exits with status 73. Both focused watchdog checks then passed. With the new lazy scientific imports, the original callbacks could spend that deadline importing unrelated integration fixtures before reaching the simulated failure. Full dual-overlay verification continues with the next checkpoint.

### B3a.2 local exploration and continuation

`python -m unittest -v tests.architecture_refactoring.test_b3a_exploration` passed four tests. The production move schedule (DEMove 0.8, DESnookerMove 0.2 with tune enabled) produced identical nine-step EulerCam chain arrays, log posteriors, structured blobs, acceptances and MT19937 state when split after four serial steps and continued in a new interpreter with two workers after input deletion. The scalar test interrupted and recovered after a committed step and a worker batch deadline. Focused controls exercised full joint transfer, last-ensemble transfer, explicit Gaussian precedence, new parameters, staging protection, competing locks, unsafe options, environment and move mismatch, missing random state and target semantics.

### B3a.3 statistical analysis

`python -m unittest -v tests.architecture_refactoring.test_b3a_statistics` passed five tests. Seeded Gaussian and exponential controls checked scale, central estimates, narrow-HDI means and ETI/HDI differences. Correlated Gaussian, curved support, two-mode and circular boundary fixtures covered density-ranked vectors, invalid marginal constructions, disjoint intervals, small and constant samples, and stable ties. A fresh interpreter blocked batman and RadVel imports, opened the persisted chain and exported a frame without importing the configured science. Step/walker IDs and blobs matched across sample selection, pandas, xarray and ArviZ, and explicit reconstruction reproduced the sampled scores. A short chain reported insufficient autocorrelation length.

### B3a.4 deterministic predictions and derived quantities

`python -m unittest -v tests.architecture_refactoring.test_b3a_predictions tests.architecture_refactoring.test_b1b_photometry tests.architecture_refactoring.test_b2a_spline` passed 18 tests. A subset fit retained every shared stage exactly once, reproduced the configured joint mean, and verified corrected observations and observational/effective error scales. Fitted spline predictions used the retained training axes and rejected out-of-domain coordinates. Transit and intrinsic/visible phase components matched the observed-grid implementation on a reversed product-exposure grid to (10^{-14}). Batch rows agreed with individual predictions. Intrinsic-only batches completed with spline and visibility calls disabled. A controlled target recovered an actual stored joint vector and its original IDs. Derived values agreed with configured batman parameters, an independent eccentric-conjunction projection and explicitly aligned stellar-radius samples.

### B3a.5 integration and current WASP qualification

The named analysis regression writes a selection before and after extension, replays its explicit range at the later length, verifies aligned derived and prediction exports, and tests overwrite rejection and rollback. Eight code cells in the editable example notebook ran in a local Jupyter kernel against the bounded current WASP run. The file generated trace, observed/corrected/residual visit and deterministic model-band PNGs, as well as marginal and estimator-comparison tables and derived parameters. The editable notebook is saved without its qualification outputs. The notebook schema and all changed Python sources parsed successfully.

The original configuration generates Monte Carlo priors on each Python execution (KI-39). An uncontrolled rerun changed the two resolved Normal distributions and their prior scores while leaving the B2a likelihood identical. The end-to-end probe uses NumPy seed 321 before executing the untouched configuration, resulting in the fixed-point tuple `(132899.03625461634, 132516.97380141309, 382.06245320323836)`. Reconstructed scientific inputs use the exact persisted prior specifications, including limb-darkening prior values resolved by the original config. The independent historical spline-order checks in B2a still apply.

The bounded WASP proof runs 118 walkers over 59 parameters, 14 light curves, 19,528 scored rows, 112 auxiliary series and the complete 45-operation declared sequence. Three uninterrupted serial steps are compared with one serial step and a two-step local spawn continuation in a fresh interpreter whose audit hook blocks the original configuration and observational inputs. Chain, log posterior, blobs, acceptance totals and sampler random state must match exactly. The probe then saves a named analysis, continues to four total steps, and checks that the original three-step selection can be reconstructed exactly. It rechecks original file fingerprints. The short qualification chains do not provide converged scientific inference or a performance comparison between posterior estimators. For 500 and 1,000 batch rows the probe samples with replacement from the 354 retained source draws to measure computation and memory at those sizes.

```sh
b3a_dir=$(mktemp -d /private/tmp/lisa-b3a.XXXXXX)
"$r09_python" -m tests.architecture_refactoring.probe_b3a_wasp \
  "$b3a_dir/wasp" > "$b3a_dir/wasp.json"
"$r09_python" -m unittest discover -s tests/architecture_refactoring -t .
"$r09_python" -m tests.architecture_refactoring.reader_compatibility --reference corrected
```

Use the [qualified interpreter and pandas overlays](#maintained-suite-references-and-reproduction). [Reproduce archived references](#reproduce-r01) with the pinned revisions from the B2a regression instructions.

#### Local performance

The final capture used macOS ARM64, Python 3.11.11, pandas 2.3.3, NumPy 2.1.3, SciPy 1.17.1, emcee 3.1.6, HDF5 1.14.3 and one native numerical thread. These are elapsed times on the local qualification host. The B2a controlled timing results remain the comparable scoring baseline. [Raw profile and environment](../../tests/architecture_refactoring/benchmark_results/b3a_wasp_macos_arm64.json)

| Operation | Measured time |
| --- | ---: |
| Resolve original configuration and build posterior | 1.55 s |
| Place and score 118 initial walkers | 1.97 s |
| Stage authoritative science and chain | 0.24 s |
| Cold two-worker context through readiness, including interpreter and imports | 7.35 s |
| First and repeated map of two fitted-point vectors on ready workers | 18.1 ms / 16.8 ms |
| Shut down the two-worker context | 0.55 s |
| Fresh continuation validation, including exact rescoring of 118 walkers | 2.94 s |
| Read verified observation snapshot / construct the configured model | 46 ms / 462 ms |
| Open immutable metadata / select all 354 chain samples | 5.1 ms / 2.7 ms |
| Marginal summaries / joint estimator comparison | 7.3 ms / 158 ms |
| One observed visit including full spline trace / one arbitrary 1,000-point grid | 21.8 ms / 42.2 ms |
| Write named analysis with tables and optional prediction export | 0.27 s |

| Prediction batch | 100 draws | 500 draws | 1,000 draws | Retained at 1,000 |
| --- | ---: | ---: | ---: | ---: |
| Intrinsic phase, 1,000 grid points | 0.004 s | 0.017 s | 0.038 s | 7.6 MiB |
| Full astrophysical model, same grid | 0.059 s | 0.134 s | 0.254 s | 7.6 MiB |
| Complete observed model, 14 light curves | 1.92 s | 9.31 s | 18.94 s | 149.0 MiB |
| Observed mean, corrected observations and total spline across 14 curves | 2.05 s | 9.35 s | 19.96 s | 447.0 MiB |

The parent process RSS high-water mark was 691 MiB across the sequential batches, including interpreter, scientific libraries, worker orchestration, retained arrays and allocator reuse. Retained bytes were counted from output arrays directly. Single evaluation measurements include grid construction where applicable. These measurements do not extrapolate aggregate worker RSS or scheduler resources.

#### Final regression gate

All **111 maintained tests** passed on both pandas 2.3.3 and 3.0.0. The suite retains all pre-B3a tests and adds 17 focused checks. The corrected R15b reports both matched `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`. Archived R01 and R15a reproduced `eb1ca04c79bdc6abb6bc751c3d4fd6ebfd39c3c7582707241e67ebf0f747c2fc` and `427a10968943ace7e675fd63e2f9302865ab05161cfbbe97797f0911718d358b`. The example script completed a bounded two-step EulerCam workflow and returned an already-satisfied target on the next invocation. The rollback control preserved the previous named directory after a simulated publication error. The source-digest gate rejected attempts to continue when LISA code was edited between experimental subprocess runs. All final exact-continuation checks ran against stable source.

### B3a folder ingestion

On local macOS ARM64, compared the staged single-visit EulerCam input against the `lisa` tree archived from `51154ce`. Configured resolution already accepted `data_folder = Path('data')` with a string run folder, producing the same RunSpec. Legacy ingestion rejected it. A Path run folder failed both loaders and omission failed configured resolution at `objectnameNfolders`. The updated configured loader returned equal records for all three variants. An isolated custom path-like object returning `b'data'` from `__fspath__` also produced the same RunSpec and legacy string paths for both fields. Use fresh scratch sources after legacy authoring because it can append defaults before prompting.

The only in-tree caller of `look4runfile` is the historical `Core_Model._choose_parameter_file_path`. No current caller of that chooser was found. Its creation branch tries to join the wrapper itself. `Posterior.save_post_instance` references the obsolete `get_run_folder()` and has its own pickle destination. Neither participates in B3a. The script, notebook and plotting calls to `get_def_output_folders` use independent arguments. [Folder contract](B3A.md#configuration-folders-and-outputs)

With the B3a environment and pandas 2.3.3, `python -m unittest tests.architecture_refactoring.test_resolve_run` passed 9 tests and `python -m unittest tests.unit_tests.test_source_tools_default_folders_data_run` passed 9. New checks cover unchanged source on omission, equivalent relative strings and Paths, shared legacy state, invalid directory rejection and legacy authoring. A one-step seeded exploration with a different declared lookup directory wrote `explicit/trial/chain.h5` and its scientific snapshot reconstructed the baseline RunSpec.

Foreground `python -m unittest discover -v -s tests/architecture_refactoring -t .` passed **113 tests each** on pandas 2.3.3 and 3.0.0, including source-independent reconstruction and exact serial/spawn continuation. Initial shell background jobs failed the SIGINT recovery check and stalled in a second interrupt test. Those jobs were stopped. The isolated foreground recovery test and both full foreground runs passed without code changes. Keep this suite in the foreground so the shell does not suppress SIGINT. No snapshot schema or resume compatibility checks changed. Exact continuation of an older run still requires its recorded LISA source digest.

### B3a owner review investigation

Owner evidence from two-season WASP-76 b CHEOPS analysis, 2026-12-18. Successive 100-step continuations on an Apple M3 (4 performance and 4 efficiency cores) were timed by the owner. Different blocks, no controlled repeats or uncertainty estimates. Ratios divide serial time by each wall time. These measurements establish neither an optimal worker count nor cluster scaling.

| Workers | Wall seconds | Speedup |
|---|---:|---:|
| Serial | 377 | 1.00 |
| 2 | 190 | 1.98 |
| 4 | 105 | 3.59 |
| 6 | 80 | 4.71 |
| 8 | 71 | 5.31 |

Owner reported an apparent 281.113566 ppm T0 spread, zero spread from direct evaluation and zero maximum difference after sorting both value arrays. At 10,000 steps the owner estimated N/τ ≈ 19–37. At 20,000 most were ≈ 46–52 and two ≈ 13–14 with no stationary walker–parameter pairs reported. The public diagnostic returned False and two null estimates. These figures describe the owner's analysis. No long chain was rerun here.

**Independent check.** On macOS ARM64, Python 3.11.11, pandas 2.3.3, source `4b03bcf`, read the archived B3a `wasp-final-reviewed/full` scientific snapshot (3 steps × 118 walkers × 59 parameters) at step 0, walker 0. No continuation. T0 had 1,640 rows, 42 distinct temperatures, 708 downward transitions, minimum positive spacing 0.0000305175781 and median 0.00997924805. The retained cubic had only endpoints −11.97512817 and −11.59558105 (inspected internally). Grouping native corrections by fit-order temperatures gave 274.892180 ppm maximum peak-to-peak spread. Grouping by native temperatures gave exactly zero. The difference from the owner's apparent spread is consistent with using a different vector.

Reproduction with the [examples](B3A_REVIEW.md#working-examples) and the same vector: initialize each visit with a copy of `model.initial_mean`. Iterate all returned stages, concatenate observations minus running means by match, and compare with `residuals`. Apply default NumPy argsort for one axis or identity for two. Compare the permuted axes and permuted residual minus its global mean with the recorded coordinates and centered buffer. All exact. Compare public interpolation on each native axis tuple with its stored correction and the visit's named correction. Maximum absolute difference zero over 45 operations and 56 member arrays. Add corrections sequentially. Every final mean equaled both the visit and `posterior_model.mean(theta)` exactly. A visit-only request preserved its mean. Summed visit log likelihood and `posterior_model.log_likelihood(theta)` both gave 132518.65960773136. Reversing every column of every scored and companion record together in an in-memory copy gave zero T0 interpolation discrepancy and 1.44e-18 maximum difference from reversed original corrections. No general bitwise permutation guarantee follows.

**Import and launcher probes.** In a fresh interpreter with OMP and MKL variables unset, a Python audit hook on `os.putenv` and warning stack capture showed the import paths in the [review](B3A_REVIEW.md#execution-and-continuation). A guarded scratch script called `multiprocessing.spawn.get_preparation_data("test")`. Direct Python and first `%run` in IPython 9.7.0 succeeded. Repeating `%run` for the same file in that session reproduced the missing `__spec__` AttributeError at CPython 3.11.11 spawn.py:193 before any child or scientific work.

**Focused verification.** Using the B3a pandas 2.3.3 environment, `python -m unittest tests.architecture_refactoring.test_b2a_spline tests.architecture_refactoring.test_b3a_predictions tests.architecture_refactoring.test_b3a_statistics tests.architecture_refactoring.test_b3a_exploration tests.architecture_refactoring.test_b3a_analysis_export` passed 21 tests in 14.539 s. Both Python blocks in B3A_REVIEW.md ran together with MPLBACKEND=Agg and LISA_RUN set to the archived full directory. The 20 aligned draws gave the expected radius scaling and step/walker coordinates, callable source was captured from the script and the mean summary had 1,640 rows. A separate fresh resume import and software_environment probe confirmed absent OMP and MKL entries before importing Posterior and both recorded as "1" afterwards. No owner chain was extended.

### B3a-F1 spline alignment

On local macOS ARM64, Python 3.11.11, from `7ccac65`, the production AST matched the baseline after excluding docstrings and the two component-selection message literals. The source fingerprint necessarily changes. Continue older runs with their original matching code. No sampler, spline, calibration, persistence or compatibility logic changed.

- With the B3a pandas 2.3.3 environment, `python -m unittest -v tests.architecture_refactoring.test_b2a_spline tests.architecture_refactoring.test_b3a_predictions tests.architecture_refactoring.test_b3a_analysis_export` passed 12 tests in 5.325 s.
- [Prediction regression](../../tests/architecture_refactoring/test_b3a_predictions.py) rotates all light-curve and indicator rows together. Tied native roll values give identical corrections while the deliberate sorted/native pairing creates a spread exceeding 1 ppm. A shared univariate R1 and bivariate XY both use 73 then 61 rows, reversing the displayed dataset order. The test checks fit coordinates, raw and centered targets, independent SciPy replay, direct native evaluation, named corrections, full/subset means and Gaussian likelihood. The existing public batch test now checks both single-vector messages.
- Set `MPLBACKEND=Agg` and `LISA_RUN` to the archived B3a `wasp-final-reviewed/full` directory. Extract each document's fenced Python blocks in order and run as one Python script per document. [Alignment examples](B3A_SPLINES.md) and [review examples](B3A_REVIEW.md#working-examples) passed. This checks T0, XY0 member 1 outside the displayed subset, cumulative replay and direct evaluations. Repeating the independent archived probe gave zero maximum correction discrepancy over 56 arrays, identical log likelihood 132518.65960773136 and zero native T0 interpolation discrepancy on reversed rows.
- Corrected R15b via `python -m tests.architecture_refactoring.reader_compatibility --reference corrected` on both overlays and R01/R15a via archived `legacy_reference` at `68bc766` and `rv_orbital_convention` at `ebc2911` all matched the [B3a reference outputs](#final-regression-gate) byte for byte.

**KI-46.** A preliminary one-step seed-7 run of the new synthetic fixture without initialization overrides reached the SciPy 1.17.1 univariate maxit warning during walker placement in R1. The univariate message in _fitpack2.py:53 begins “The maximal number of iterations”, while the bivariate text at line 1161 and LISA's case-sensitive prefix begin “the maximal number of iterations”. The resulting unexpected-warning RuntimeError aborts initialization. The accepted B2a policy distinguishes recognized smoothing failures from unexpected statuses. No failure handling was changed. The maintained alignment test shares the existing narrow initialization around named_point and checks that fixed vector independently of sampling. Broad-prior robustness needs a separate decision and test.

Final foreground `python -m unittest discover -v -s tests/architecture_refactoring -t .` passed **114 tests on pandas 2.3.3 and 114 on pandas 3.0.0**, including exact serial/spawn continuation. Existing optional hash warnings and legacy generator diagnostics did not fail the suites.

### KI-46 FITPACK maximum-iteration warning

Owner authorization followed acceptance of F1 at `4af29f3fd205a89c115a6da5947928f65fe42c33`. The accepted B2a policy distinguishes recognized proposal-dependent numerical failures (negative-infinity likelihood), invalid static inputs and unexpected errors (explicit exceptions), and qualified bivariate rank warnings (subject to all existing finite-output and objective checks). See [decisions](DECISIONS.md#b1a-authorization-and-milestone-b-scientific-decisions) and [B2a validity](#fitpack-fit-validity-and-diagnostics).

**Reproduction.** Used the qualified local macOS ARM64 environment, Python 3.11.11, NumPy 2.1.3, SciPy 1.17.1, pandas 2.3.3 and the established single-thread settings. Repeat the F1 two-visit fixture with shared R1, reverse member order and the first row moved to the end of each light curve and companion indicator. The original seed-7 one-step exploration uses prior-only initialization, default walker count (96 for 24 free parameters) and default placement budget. On F1 it aborted on draw 29, following ten nonfinite-posterior rejections. Instrumenting the classifier without altering its result identified R1, univariate, UserWarning, from the actual SciPy fit. Its message begins `The maximal number of iterations maxit`. The exception was an unexpected spline warning RuntimeError. No run was published.

To repeat the experiment, run the following in a fresh scratch context with the [qualified environment](#maintained-suite-references-and-reproduction). It is the same setup as the F1 alignment regression without the narrow initialization overrides.

```python
from pathlib import Path
from tempfile import TemporaryDirectory
from lisa import Posterior
from lisa.emcee_tools import explore
from tests.architecture_refactoring.test_b2a_spline import spline_fixture

extra = """
decorrelation_likelihood_LC['model_definitions']['R1']['match datasets'].update(
    uni(0)['match datasets'])
"""
with TemporaryDirectory() as output, spline_fixture(extra) as (config, sections):
    for name in sections["l_dataset"]:
        path = Path(sections["data_folder"]) / name
        header, *rows = path.read_text().splitlines()
        path.write_text("\n".join([header, *rows[1:], rows[0]]) + "\n")
    engine = Posterior.from_config(config, backend="configured")
    result = explore(posterior=engine, output_folder=output,
                     run_name="aligned", n_steps=1, seed=7)
    print(result)
```

**Warning audit and correction.** Reviewed the installed SciPy 1.17.1 `interpolate/_fitpack2.py` curfit and surfit status dictionaries (lines 39–69 and 1150–1185) and the constructors' warning dispatch. The table gives the observed classification with the correction. Each status text was also passed through the classifier with its documented UserWarning category.

| Status | Univariate curfit | Bivariate surfit | LISA disposition |
|---|---|---|---|
| 1 · Storage exhausted | Same existing prefix | Same existing prefix | Reject |
| 2 · Impossible smoothing result | Same existing prefix | Same existing prefix | Reject |
| 3 · Iteration limit | Uppercase `The` | Lowercase `the` | Reject both after KI-46 |
| 4 and 5 · No more knots | — | Same existing prefix | Reject |
| 10 · Error on entry | Unclassified | Unclassified | Explicit exception |
| Rank deficiency | — | Text for -3 and numeric negative statuses below -2 | Existing conditional rank acceptance |

There were no other analogous capitalization or prefix mismatches among the recognized messages. Unknown positive statuses such as a repeated workspace request, unrecognized messages and other warning categories remain explicit errors. The accepted bivariate rank validation remains unchanged. Added only the uppercase maximum-iteration prefix to the existing tuple. The classifier still requires UserWarning, and a matching message raises SplineDomainError before evaluating or applying the returned approximation. The existing scalar, blob and per-visit likelihood paths translate this error to negative infinity. Initialization counts the resulting nonfinite posterior and redraws subject to its existing attempt budget. Unexpected exceptions still propagate.

**Regression checks.** Added three deterministic tests in [test_b2a_spline.py](../../tests/architecture_refactoring/test_b2a_spline.py). Both complete documented warning messages are emitted at the respective SciPy constructor boundaries with an unusable fit sentinel. Verify no correction evaluation, no mean mutation and no recorded diagnostic for a rejected fit. Check likelihood, scalar posterior, strict and ordinary blob paths, per-visit terms and diagnostic exceptions. A bounded all-failed initialization counts rejected posteriors and exhausts its budget. A single failed candidate is replaced while every valid row, posterior score and likelihood/prior blob retains exact identity. Unknown UserWarning messages and a matching message with the wrong category propagate in posterior evaluation and initialization. The pre-correction regression run failed the two univariate subcases and passed the remaining subcases. Existing tests also exercise actual bivariate rank/storage warnings, unexpected native exceptions, and successful recovery.

**Native broad-prior repetition.** With the correction, the same seed-7 exploration placed 96 walkers in 170 draws. All 74 rejections were nonfinite posteriors, including ten native R1 iteration-limit warnings. It then evaluated 96 sampling proposals (55 prior and two posterior rejections) and committed one step with shape (1, 96, 24) and finite stored posterior values. No maximum-iteration warning occurred during that sampling step. Deterministic constructor tests exercise posterior rejection for both variants independently of the distribution of sampling proposals. This result is a bounded synthetic experiment.

**Successful-fit parity.** Before and after the correction, the F1 fixture's valid named point had identical float64 posterior, likelihood and prior `(-8223.874761027695, -8241.345022940253, 17.470261912558005)`, both mean arrays and all six operation/member correction arrays byte for byte. Also reconstructed step 0, walker 0 of the archived WASP B3a snapshot using the archived F1 source and the corrected checkout. The scores were `(132896.3726483885, 132518.65960773136, 377.71304065712695)` in both. The digest of shapes, dtypes and contiguous bytes of scores, final means, all 45 stages' raw and centered residuals, fit coordinates and 56 member corrections matched exactly (`758ddc193052a0fb7cedb91224799a7cf01303b74f3fc7a075951f134cd05132`). The source digest changes under the existing exact-continuation policy.

The focused command `python -m unittest -v tests.architecture_refactoring.test_b2a_spline tests.architecture_refactoring.test_b3a_predictions tests.architecture_refactoring.test_configured_initialization` passed 21 tests in 24.147 s under pandas 2.3.3. The corrected R15b reports on both qualified overlays and archived R01/R15a reports matched the accepted reference outputs byte for byte, using the reference commands in [B3a-F1 validation](#b3a-f1-spline-alignment).

Final foreground `python -m unittest discover -v -s tests/architecture_refactoring -t .` passed **117 tests on pandas 2.3.3 and 117 on pandas 3.0.0** (130.758 s and 130.757 s). The reproduction example above was executed directly from this documentation and produced `committed_steps=1, stopping_reason='requested_steps'` on the corrected checkout. The maintained suites retained the existing exact serial/spawn continuation checks.

### B3a-F2 strict resume and launcher diagnostics

The owner closed KI-46 at `a0898f8d347ffd2b3a48fca284e7a5b13a466470` and authorized only B3a-F2. The acceptance and authorization record is `ccbc393`. The maintained baseline was 117 tests on each qualified pandas overlay. All controls used temporary EulerCam fixtures or archived software in scratch directories on local macOS ARM64, Python 3.11.11, NumPy 2.1.3, SciPy 1.17.1 and the qualified environment.

**Comparison contract.** Reviewed the existing checked keys in exploration.py and unchanged capture code in sampling/provenance.py. The eight checked top-level fields and six checked dependency versions use the original equality expressions, including the saved-side dict.get behavior for absent scalar fields. Display-only missing markers distinguish absent entries, null and concrete values without adding a compatibility criterion. Git revision and dirty state provide informational context. The source digest is printed in full when it differs. Numerical-settings differences list the individual keys. Native runtime differences identify changed nested fields, with a 240-character value threshold and at most 24 detail lines before reporting the omitted count. Exact state validation, snapshot integrity, move definitions and stored-ensemble rescoring remain in their accepted order. A reached target returns after persisted record/HDF validation before environment capture or launcher checks. Statistical reads remain independent.

**Launcher contract.** The new preflight detects absence of the attribute that spawn accesses, and accepts an attribute set to None. It is called for positive resolved worker counts in high-level exploration before placement and destination creation, and during a continuation extension after the compatibility check but before scientific reconstruction and session recording. The actual shared spawn pool also checks before acquiring multiprocessing resources. Serial execution and a resolved zero-worker auto request remain valid with the missing attribute. The code neither edits the interpreter state nor changes the multiprocessing context.

**Maintained regressions.** The five added tests in [test_b3a_exploration.py](../../tests/architecture_refactoring/test_b3a_exploration.py) exercise:
- Every existing checked top-level field and all six checked dependency versions differing simultaneously, including missing/null/changed numerical settings, complete source digests, Git context and bounded native build strings. Actual publication binds the controlled originating environment. Compare every temporary run file byte for byte, verify release of the reservation and read the chain independently after rejection.
- Same-source continuation with changed informational Git, LISA version and pandas records. Preserve the old saved-missing/current-null comparison for scalar fields and dependency versions.
- A 30-field native-runtime difference control with the detail cap, truncation and the subsequent checked dependency difference.
- Missing versus None main-module spec, shared pool preflight before resource acquisition, no destination creation on new-run rejection, preservation of an existing run on overwrite or resume rejection, already-reached targets skipping compatibility even with missing spec, zero-worker auto resolution and unaffected serial continuation.
- The real editable exploration script with temporary paths, two workers recorded in its history and exact agreement with a two-step serial run.

The pre-existing nine-step split-versus-uninterrupted test now extends the serial split run with two workers in a fresh guarded invocation of [resume_photometry.py](../../examples/configured_emcee/resume_photometry.py). It preserves the exact chain, log posterior, blobs, acceptance and final random state comparisons. Other existing serial/spawn and state-recovery tests remain.

**Real workflow controls.** Three read/write controls used isolated small runs:
1. A seed-42 one-step exploration recorded OMP_NUM_THREADS=1 and MKL_NUM_THREADS=1. A separate minimal resume interpreter with both keys removed rejected target 2 and printed both saved="1" current=<missing> lines, Git context and no-append confirmation. All run files were byte-identical across rejection. Relaunching the same guarded script with the saved settings committed step 2.
2. Created a one-step run using the Python package archived from `a0898f8` with originating digest `4bb023c28c4aff3ea3d28f9f2b2f7e5105dfc51e706fe94c4766efa5ad366326`. A resume under the F2 package (digest `1e3ddaa1e11906bb588c728b7a1ca51cfd55d035954cead6e2270a0d4730cbce`) rejected it, printing both full hashes and saved Git null/current revision and dirty-state context. The entire directory was byte-identical across rejection. Independent statistical reading and the already-met target both succeeded.
3. In IPython 9.7.0, used the guarded resume example with two spawn workers and target 2. The first %run continued the initial one-step run successfully. Repeating %run for target 3 in the same session reproduced the missing-spec condition and yielded the preflight message before any file changed. Launching the same script with !{sys.executable} then committed step 3.

**Launch guide.** [The reproducible environment recipe](../../examples/configured_emcee/README.md#launch-and-continue-in-a-reproducible-environment) covers the edited guarded script, separate guarded resume, IPython subprocess use, saved JSON fields, pre-import variables and restoration of the originating source in a separate checkout. The installed RadVel 1.5.1 import writes the three previously identified variables. The source inspection example reproduced the F2 digest above. The optional threadpoolctl package is absent from the qualified environment, so actual native pool measurement was unavailable and the optional example reports this absence. The recorded settings and selected runtime metadata have their original scope. No library installation or change to the recorded environment schema was needed.

**Reference gate.** Corrected R15b reports on both pandas overlays and archived R01/R15a reports matched byte for byte using the established F1/KI-46 commands. Their SHA-256 digests are respectively `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`, `eb1ca04c79bdc6abb6bc751c3d4fd6ebfd39c3c7582707241e67ebf0f747c2fc` and `427a10968943ace7e675fd63e2f9302865ab05161cfbbe97797f0911718d358b`.

Final foreground `python -m unittest discover -v -s tests/architecture_refactoring -t .` passed **122 tests on pandas 2.3.3 and 122 on pandas 3.0.0** (138.592 s for each), including the explicit guarded-script worker-count assertion and existing exact serial and spawn continuation checks. The optional threadpoolctl example executed its unavailable-package message. All existing solver, sampling, convergence and persistence policies retain their qualification boundaries. No owner's existing exploration directory was used for a write or migration.

### B3a-F3 parameter convergence and history

The owner accepted F2 at `03e789d86cc04477883b75c3c1212de97a343065`, resolved KI-43 and KI-44 within their authorized diagnostic and launcher scope, and authorized F3 only. Acceptance and intake are recorded in `e7cef79`. The maintained baseline was 122 tests on each overlay. Production changes are confined to analysis. The aggregate routine in sampling/convergence.py, the exploration stopping monitor and all scientific, persistence and compatibility implementations retain the accepted behavior.

**Statistical contract.** The opt-in report uses emcee 3.1.6's walker-averaged autocorrelation on each stored-coordinate column with its default window rule. On AutocorrError it recovers the current estimate, validates a finite positive tau and applies the same retained length criterion N ≥ tol × tau. The one-parameter failure policy identifies any nonfinite sample and any finite constant walker series, retaining original walker IDs. Fewer than four retained steps makes tau unavailable, with constant-series IDs still available when at least two rows exist. Nonfinite samples take precedence. No rows or walkers are dropped. Approximate ESS and the additional-step projection use the formulas approved in B3A_REVIEW.md. A positive tau below one can yield ESS larger than the total number of draws. The projection is conditional on stable tau and spacing, and length qualification does not establish convergence.

The [public API and executable guide](B3A_CONVERGENCE.md) document report types, canonical metadata, original step coordinates and prefix endpoints. History holds a pinned selection and summarization settings, slices the already-loaded chain at increasing cumulative endpoints and calculates finite marginal medians with the existing linear/circular convention and intervals via the existing interval routines. Nonfinite marginals have unavailable summaries. Finite short or constant marginals still have descriptive summaries. The median-only operation avoids calculating unrelated marginal summaries. Each prefix consumes a view, with one parameter flattened for the marginal calculations and only summary records retained. Frequency is expressed in retained steps, with the final full selection included. Explicit endpoints are exclusive original committed steps within the parent selection.

**Deterministic regression cases.** Six new tests in [test_b3a_convergence.py](../../tests/architecture_refactoring/test_b3a_convergence.py) cover:
- A seeded independent series and stationary AR(1) control with nontrivial discard and thinning. Compare directly to emcee's unqualified estimates, and check original units, ESS, projection, names, slots and the aggregate result before/after the new reporting operation. With a lower qualifying tolerance the legacy aggregate and the per-parameter quantities match exactly.
- Mixed independent, constant, nonfinite and nonpositive-tau columns. Identify exact original walker IDs, including constant and nonfinite walkers in the same marginal, without losing the unrelated valid estimate. The real alternating control has a nonpositive tau.
- One-, two- and three-step prefixes without calling the estimator, explicit nonfinite/nonpositive estimator returns and propagation of an unexpected native exception.
- Fixed discard/thin history with irregular original stop coordinates and regular retained frequency. Compare to independent equivalent selections, direct emcee estimates and the original marginal/interval routines for ETI, HDI and multimodal regions, including an explicit periodic domain and a late nonfinite value. Check prefix counts and coordinates, final included prefix and stable metadata.
- Invalid threshold, endpoint, frequency and interval requests.
- An actual eight-step configured EulerCam run with a deliberately stringent aggregate stopping criterion. All eight aggregate checks were unqualified, the requested length was committed, and the chain, scores, blobs, acceptance and final random state matched a separate run with identical seed and no stopping monitor. Patched analysis reporting entry points failed if called inside sampling. A separate interpreter blocked batman, RadVel and Matplotlib and reopened the stored statistics after the original fixture directory was removed. It verified the per-parameter report and cumulative prefix history, with byte-identical run files across reading.

The focused command `python -m unittest -v tests.architecture_refactoring.test_b3a_convergence tests.architecture_refactoring.test_b3a_statistics` passed 11 tests in 2.437 s on pandas 2.3.3.

**Representative outputs.** The seeded synthetic control uses four walkers, an independent Gaussian series and an AR(1) series with coefficient 0.99 and stationary initial variance. Discard 13 original steps and retain every third row before exclusive stop 2040 of 2048 committed steps. This leaves 676 retained steps per walker, 2704 joint rows and h=3. The aggregate at tol=50 is unavailable. The opt-in report gives:

| Parameter | Status | Tau retained | Tau original | N/tau | Approx. ESS | Projected extra original steps |
|---|---|---:|---:|---:|---:|---:|
| white | qualified | 1.023128 | 3.069385 | 660.7188 | 2642.88 | 0 |
| slow | provisional | 43.514528 | 130.543585 | 15.5350 | 62.14 | 4500 |

Prefix history at retained frequency 225, with a 68% equal-tailed interval, illustrates the change in the slow parameter's estimates. The slow estimate is provisional at every displayed endpoint.

| Exclusive stop | Last original step | Retained steps/walker | Joint rows | Slow N/tau | Slow median | Slow 68% ETI |
|---:|---:|---:|---:|---:|---:|---|
| 688 | 685 | 225 | 900 | 12.9158 | -1.5960 | [-7.7522, 4.4458] |
| 1363 | 1360 | 450 | 1800 | 18.2331 | -1.2079 | [-7.7824, 5.3011] |
| 2038 | 2035 | 675 | 2700 | 15.5012 | -0.1620 | [-7.6833, 6.5047] |
| 2040 | 2038 | 676 | 2704 | 15.5350 | -0.1620 | [-7.6754, 6.5019] |

Reproduce the synthetic data from the maintained fixture using the qualified environment. The reports display all parameters, with the full selection identity and numerical fields available as records.

```python
from tests.architecture_refactoring.test_b3a_convergence import _mixed_selection

posterior = _mixed_selection()
for row in posterior.parameter_diagnostics().parameters:
    print(row.name, row.status, row.tau_retained, row.tau_original,
          row.n_over_tau, row.effective_samples, row.projected_additional_steps)
for prefix in posterior.diagnostic_history(every=225, credible_levels=(.68,), interval="eti").prefixes:
    slow = prefix.report.parameters[1]
    print(prefix.report.selection.stop, prefix.last_step, prefix.retained_steps,
          prefix.retained_samples, slow.n_over_tau, prefix.medians[1],
          prefix.credible_intervals[1][0].regions)
```

**Persisted WASP qualification input.** Used isolated temporary copies of the archived reviewed full run (3 steps × 118 walkers × 59 parameters) and the earlier qualified split run (4 × 118 × 59). Both opened successfully through open_run despite their earlier source revisions. For the reviewed full run all 59 marginals reported insufficient steps, with 28 constant walkers identified in the first limb-darkening parameter across three steps. For the four-step split, the first three prefixes were insufficient and all 59 became constant-series status at the fourth step. The first parameter A_LDC_ldc1 identified 17 such walkers, including original IDs 1, 9 and 10. Its four-step median was -0.0397987355 and 68% HDI was [-0.0397994439, -0.0397974098]. Marginal summaries are descriptive and the qualification chains are too short for inference. Both copies had byte-identical contents across the reads. The two Python example blocks in B3A_CONVERGENCE.md also ran against a temporary copy of the reviewed full run, blocking batman, RadVel and Matplotlib imports and checking that the configured scientific engine was not imported. No original owner chain was extended or modified. Long-chain numerical examples above are controlled synthetic data.

**Performance observation.** After the maintained suites, measured a separate seeded 4096-step, 16-walker, 12-parameter float64 synthetic chain (6 MiB of sample coordinates) with the qualified single-thread local numerical environment. Six columns were independent and six used AR(1) coefficient 0.97. After warming, one diagnostic report had a median wall time of 0.0350 s (three repeats 0.0344, 0.0350, 0.0355 s). Four cumulative prefixes at retained frequency 1024 with a single 68% HDI had a median of 0.1566 s (0.1566, 0.1588, 0.1565 s). The measurement is in-memory and includes report construction and marginal intervals. It is not a scaling prediction for a 20,000-step production ensemble. The history cost grows with the sum of prefix FFTs and marginal sorting operations. No repeated disk reading, scientific evaluation, simultaneous sampler reads or full posterior model reconstruction is required.

**Final regression gate.** Foreground `python -m unittest discover -v -s tests/architecture_refactoring -t .` passed **128 tests on pandas 2.3.3 and 128 on pandas 3.0.0**, each in 139.916 s on the qualified local macOS ARM64 interpreter (Python 3.11.11, NumPy 2.1.3, SciPy 1.17.1). Corrected R15b reports on both overlays and archived R01/R15a outputs matched the accepted reference reports byte for byte using the established F1/KI-46/F2 reproduction commands. Source digests change when the new analysis code is installed under the existing strict continuation contract. The original source remains required for exact extension of earlier runs.

### B3a-F4 explicit walker selection and replay

The owner accepted F3 at `4a544eb63ad5a449d4bb517a01aa95b62b9eadf2` after testing both diagnostic interfaces on the actual two-season WASP-76 b chain. KI-45 is resolved. F4 authorization and acceptance were recorded at `c3d8b2a` with the accepted baseline of 128 tests on each overlay. All following controls use temporary configured fixtures or isolated copies of archived qualification runs.

**Selection and compatibility contract.** The existing get_posterior interface adds optional ordered original walker IDs and a user rationale. The default retains the original full-chain HDF read and ordering. The explicit read uses increasing HDF column IDs followed by an inverse permutation on the selected arrays only. The same selection applies to coordinates, log posterior and optional natural-log likelihood/prior blobs. Flattened draws use retained step-major and requested walker column order, including density ties and seeded sampling. The selected original IDs label DataFrame, xarray and ArviZ coordinates. Parameter diagnostics map constant and nonfinite walker positions to their original IDs. Both aggregate and prefix diagnostics operate on the selected grid. The existing plotting helper receives those columns in requested order and the actual step axis. The run-wide acceptance totals remain an original-ensemble statistic.

The immutable Selection record owns the walker tuple and optional rationale. Its JSON-compatible form omits unused walker fields, retaining the original six-field record for the default all-walker selection. Older records with the walker fields absent therefore replay as all original walkers. replay_selection validates run/science identity and the pinned bounds, checks that the current committed length still covers the record and uses the existing reader for the original grid. It restores the original committed-length metadata even after extension. Standard summaries and comparison objects record parent selection metadata in-memory; named exports check it where supplied, and preserve the original method-settings payload separately from the top-level selection. Predictions and derived coordinates are checked against the pinned selection using original walker membership. Old untagged products remain accepted as before. No sampling or science snapshot formats change. Existing strict source-fingerprint compatibility continues to apply to sampling extensions.

**Maintained regressions.** Four additional tests in [test_b3a_walkers.py](../../tests/architecture_refactoring/test_b3a_walkers.py) exercise:
- Default reads against direct HDF data, reordered noncontiguous IDs and reversed full order, exact selection of chain and each blob, preserved original coordinates and deterministic seeded draws. Independent NumPy calculations check mean, median, equal-tailed intervals, sampled maxima, narrow-HDI mean and joint-HDR mean. DataFrame, xarray and ArviZ coordinates and values match, and actual trace plot lines follow selected column order. The original chain is byte-identical across analysis.
- Invalid IDs and unsupported input types (including duplicate, negative and out-of-range IDs, Boolean values, floats, empty selections and invalid array shapes), invalid rationale, and one selected walker from a scalar-only exploration. Blob absence is preserved.
- Aggregate and individual convergence estimates on a controlled subset, with correct original IDs for constant and nonfinite series and preserved step spacing and counts in prefix reports. Unrelated estimates remain available.
- Scientific rescoring and prediction arrays match selected complete stored vectors, and aligned external physical inputs and derived quantities retain original draw identities. Named analysis exports include requested IDs and rationale, check incompatible standard summary/comparison provenance and derived walker IDs, retain predicted and derived draw coordinates and preserve prior output files. A temporary extension from seven to nine steps reproduces the original selected and legacy all-walker records, exact arrays, seeded draws, predictions and derived values. Invalid run identity and missing original committed extent are rejected.

The final focused command `python -m unittest -v tests.architecture_refactoring.test_b3a_walkers tests.architecture_refactoring.test_b3a_analysis_export tests.architecture_refactoring.test_b3a_statistics tests.architecture_refactoring.test_b3a_convergence` passed 17 tests in 3.163 s on pandas 2.3.3, with headless Matplotlib.

**Archived WASP compatibility and explicit selection.** On an isolated copy of the archived `wasp-qualified/split` directory, the original B3a all-walker analysis `bounded_qualification` recorded three committed steps. The run now has four. Replayed its original six-field selection record with 3 × 118 × 59 rows/columns, retained the recorded committed length of three, and recalculated its parameter_summary.tsv byte for byte with the exported method settings. The 12 intrinsic prediction draw identities regenerated exactly from the older prediction-selection record and seed.

The following separate selection deliberately chose original IDs [117, 31, 2] for an identity-propagation control, without using any classification or score to choose the IDs. The read shape was (4, 3, 59), and chain, posterior, likelihood and prior agreed exactly with direct all-walker NumPy selection. A seed-42 six-draw selection had original (step, walker) coordinates [(1, 2), (2, 117), (3, 31), (3, 2), (1, 31), (0, 117)]. The saved selected prediction and derived products retained these identities, and replay_selection restored the exact selection and original record. Every pre-existing file of the isolated archive copy retained its original SHA-256 digest after reading and the new named export.

| Four-step selection | Qualified length criterion | Provisional | Constant series | Invalid tau |
|---|---:|---:|---:|---:|
| All 118 walkers | 0 | 0 | 59 | 0 |
| Explicit IDs [117, 31, 2] | 13 | 19 | 0 | 27 |

This tiny persisted control illustrates why changing the analyzed ensemble can change the length-criterion outcomes. Four steps per walker are inadequate for scientific inference, and the 13 length-qualified values provide no proof of convergence or validity of a selected posterior. The IDs are a qualification control, with no scientific selection recommendation implied. At the two-step prefix the subset reports insufficient steps for every parameter, and its four-step prefix has 12 retained joint rows. Interacting walkers and potential selection bias require the corresponding all-walker comparison.

**User guide.** The three executable Python blocks in [B3A_WALKERS.md](B3A_WALKERS.md) ran together against a separate temporary copy of the same four-step WASP snapshot. They read the original and selected walkers, compared summaries and diagnostics, produced repeatable draws, saved a new named analysis and replayed the selection and matching all-walker range. Batman, RadVel and Matplotlib imports were blocked for this purely statistical example and the scientific engine remained unimported. All pre-existing files in that copy retained their hashes. No owner exploration was extended or modified.

**Final regression gate.** Foreground `python -m unittest discover -v -s tests/architecture_refactoring -t .` passed **132 tests on pandas 2.3.3 and 132 on pandas 3.0.0** (140.788 s and 140.787 s) on the qualified local macOS ARM64 environment (Python 3.11.11, NumPy 2.1.3, SciPy 1.17.1 and the established thread settings). Corrected R15b reports on both overlays and archived R01/R15a outputs matched the accepted reference reports byte for byte with the previous reproduction commands. Their digests remain `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`, `eb1ca04c79bdc6abb6bc751c3d4fd6ebfd39c3c7582707241e67ebf0f747c2fc` and `427a10968943ece7e675fd63e2f9302865ab05161cfbbe97797f0911718d358b`, respectively. Sampling and stopping checks remain intact.

### B3a-F5 scientific reconstruction and plots

The owner formally accepted F4 at `22b15d112d5077b3d29eba5dcb81e79b89135116`; the acceptance and separate F5 authorization are recorded in `87ee1c6`. The baseline was 132 maintained tests on each qualified pandas overlay. F5 extends the existing trace and observation plots and adds corner, resolved-prior/posterior marginals, convergence history, astrophysical components, deterministic prediction bands and retained spline diagnostics. The only change within the scientific model package exposes detached read-only knot coordinates using SciPy's existing `get_knots()` on `FittedSpline`. The fitting implementation, likelihood, prior scoring and draws, sampler, continuation and snapshot format retain their accepted contracts. The new [reconstruction guide](B3A_RECONSTRUCTION.md) defines units, reference levels, identities, frame transformations and explicit computational budgets.

**Focused regression evidence.** The four tests in [test_b3a_plotting.py](../../tests/architecture_refactoring/test_b3a_plotting.py) check original step and reordered walker/parameter coordinates, passed corner values and labels, shared-bin marginal densities from the actual persisted prior sampled with an explicit generator, insufficient and degenerate samples, lazy optional dependencies, length qualification markers and threshold, actual prefix endpoints, nonfinite estimates and median/credible-region artist coordinates. Native and fit-order scatter arrays, member residuals before/after each operation, cumulative correction, retained SciPy knot coordinates including bivariate boundary multiplicity, complete means, fitted-noise errorbar endpoints, folded grid components and pointwise band polygon bounds match the underlying numerical records. The plot tests prohibit refitting and automatic display where applicable. The notebook display function is exercised with a mocked display, checking one display call, deregistration from pyplot and retention of the figure object. The initial headless inspection also identified unavailable-marker clipping when every prefix estimate was unavailable and overlapping subplot labels. Explicit original-step axis limits and constrained layout correct these presentation issues. An all-constant history regression verifies visible marker endpoints. The final focused command `python -m unittest -v tests.architecture_refactoring.test_b3a_plotting tests.architecture_refactoring.test_b3a_analysis_export` passed six tests on each overlay (1.959 s and 1.988 s), including the final display and knot-marker assertions and existing named export/replay tests.

**Headless notebook.** Executed the actual 13-code-cell [notebook](../../examples/configured_emcee/analyze_photometry.ipynb) through `nbclient` using the qualified `lisa-b3a` Python kernel, Jupyter IPC and the inline Matplotlib backend (Matplotlib 3.10.8, corner 2.2.3). Only scratch notebook settings were overridden. The synthetic fixture had two visits with 61 and 73 rows, local R0/R1 and joint XY operations, five steps, 96 walkers and 24 parameters. The isolated WASP snapshot had 14 light curves, 112 auxiliary series, 45 operations, three steps, 118 walkers and 59 parameters. For both, the code retained explicit original IDs `[11, 2, 7]`, compared to all walkers, displayed the first three parameters and first two visits, used history every two retained steps, 100 grid points, a corner cap of 30, 100 prior draws and four joint predictions, and included illustrative aligned stellar-radius draws. Both named exports contained 19 tracked files, including 12 figures. Each notebook produced exactly 12 inline PNGs in its eight plotting cells (2, 1, 1, 2, 2, 2, 1, 1), with no duplicate display or cell error. Each replay restored the original walker IDs and chain exactly. Every pre-existing run file retained its SHA-256 digest. The actual owner exploration was never changed. The tiny chains are functional controls only.

A third headless control used a five-step EulerCam case A run with 44 walkers and 11 parameters, the default all-walker selection, no spline operations or analytic phase components, and `corner` deliberately unavailable. The notebook explicitly reported missing components, the optional dependency and how to select a comparison subset. It saved and displayed seven figures, matched replay, and preserved all previous run files. All executions used isolated run directories. The local sandbox initially denied kernel IPC socket binding; the notebook runs succeeded using authorized local kernel execution outside that restriction.

**Shared scientific reconstruction.** The actual WASP notebook selected T0 and XY0, with XY0's two-member training scope retained. The complete [reconstruction guide](B3A_RECONSTRUCTION.md) also executed on the isolated archived WASP copy. In a separate control, only the last member of the 11-member XY3 operation was requested. All 11 corrections and 14,968 paired training rows remained available. The member contained 1,151 native rows; its indicator/correction and cumulative arrays matched the native numerical artists exactly, the joint training panels matched both axes and centered residuals, and both eight-entry FITPACK knot vectors and their unique displayed locations matched the retained SciPy object. No previous archive files changed. The default empty transit model extension in the synthetic example revealed an existing batch-component-key limitation (KI-47). The grid plot accepts this actual retained identity, and the guide gives the structured numerical access path. No unexpected scientific or statistical discrepancy was observed.

**Representative local costs.** Wall times below are small functional controls on the qualified local macOS ARM64 host, not extrapolated to production chain lengths. The headless notebook times include startup, scientific reconstruction, diagnostics, display rendering, export and replay and were measured while maintained tests were running. The warmed WASP fit-and-render controls were measured after the maintained suites. The guide's first block includes imports and plotting, and the full guide includes one hundred joint arbitrary-grid predictions.

| Control | Wall time |
| --- | ---: |
| Synthetic 13-cell notebook (12 figures) | 6.76 s |
| Isolated WASP 13-cell notebook (12 figures) | 8.06 s |
| EulerCam conditional notebook (7 figures) | 3.99 s |
| All eight guide blocks on WASP | 2.94 s |
| Warm WASP joint observed reconstruction, one displayed visit, all 45 operations | 16.6 ms |
| XY3 six-panel plot creation and Agg render, 14,968 training rows | 460 ms |

**Final regression gate.** Foreground `python -m unittest discover -v -s tests/architecture_refactoring -t .` passed **136 tests on pandas 2.3.3 and 136 on pandas 3.0.0** (138.900 s each) with the final production plotting source. The subsequent final focused runs cover the additional assertions above. The established corrected R15b reports on both overlays and archived R01/R15a outputs independently reproduced byte for byte, using the existing archived trees at `68bc766` and `ebc2911`. The SHA-256 digests are respectively `ea029370095614cddd4cc52038ac3b109b092179b06dbea540e7ca99da287be8`, `eb1ca04c79bdc6abb6bc751c3d4fd6ebfd39c3c7582707241e67ebf0f747c2fc`, and `427a10968943ece7e675fd63e2f9302865ab05161cfbbe97797f0911718d358b`. No maintained test failures remain. Strict source-digest compatibility continues to require the originating Python source for exact continuation of previous explorations. F5 is qualified locally and awaits owner acceptance. B3b is separately gated.

## B3b initial investigation

On clean dev at `54bd39f5bb74458f0046cdf36f94a09a573de0fb`, the owner confirmed F5 on the actual WASP-76 b exploration and closed the qualified local scope. The preceding 136-test results per overlay and notebook evidence stand. KI-47 remains open.

Reviewed installation files, configured import paths, sampling provenance, exploration worker selection and compatibility checks, comparison policies, B2a and B3a probes and the Deucalion sources linked in [B3B.md](B3B.md#deployment-decision). Read package versions with `/opt/homebrew/anaconda3/envs/lisa-dev/bin/python -B` using sys.version and importlib.metadata.version. The local base has pandas 3.0.0, h5py 3.13.0 and Astropy 7.2.0. The proposed first pandas overlay is 2.3.3. The [candidate table](B3B.md#environment-evidence-required) records local evidence only. The WASP probe's exact fixed likelihood and host paths preclude using it unchanged as the portability criterion.

Documentation checks used `git diff --cached --check`, a relative link target check on added Markdown and `bash -n` on both inventory blocks. No scientific suite rerun, Linux environment solve, SSH connection, installation, transfer or job. Partition eligibility, billing, quotas, native runtime and KI-38 remain unverified.

## B3b.1a preparation

Clean dev at d0d8553 at intake. Owner supplied the login, Slurm, module and storage inventory recorded in B3B.md. Reviewed eager imports in Posterior and configured exploration (including RadVel, PyAstronomy, statsmodels and corner), the guarded optional backends, local importlib.metadata dependencies and package versions, PyPI wheel listings for SciPy 1.17.1 and batman-package 2.5.3, and Conda explicit export documentation. RadVel 1.5.1 metadata requires UltraNest and tables; the local versions are 4.5.0 and 3.10.2. The proposed Linux build retains the two source distributions and wheel artifacts. Neither the Linux solve nor native builds have been verified.

Local syntax checks passed for the three shell files, Bash command blocks in the deployment and B3b documentation and Python AST parsing. On the existing macOS Python 3.11.11 environment, the standalone smoke fixture construction and explicit configured eccentric evaluation passed with posterior −7036.938716187267, likelihood −7066.82400349704 and prior 29.885287309773464. This is a finite-point smoke control, not a new qualified reference. Font-cache warnings arose from the sandbox home permissions. The Linux smoke directs caches to its unique work directory. Actual Linux affinity, glibc, threadpool, HDF5 Lustre and accounting remain untested. No scientific changes, transfers, installations or jobs.
