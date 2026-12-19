# B3a scientific owner review, 18 December 2026

The two-season WASP-76 b review found exploration, continuation and reconstruction useful. The main gaps are interpretation, discoverability and diagnostics. The owner accepted this investigation and closed B3a on 2026-12-18. See the [approved roadmap](#approval-plan-and-gates) and [B3a-F1 alignment reference](B3A_SPLINES.md). The legacy backend remains the default. [Measurements and reproduction](VALIDATION.md#b3a-owner-review-investigation) · [Current contract](B3A.md)

## Spline alignment verdict

**No scientific misalignment found.** A diagnostic can pair two equal-length arrays with different row identities. Sorting both sets of predictions and finding equal multisets cannot prove row alignment. The replay checked each native row, the entering residual at every stage, the resulting means and the actual likelihood. No evidence here supports changing flexibility, knots or the accepted KI-30 ordering.

[OrderedSpline](../../lisa/posterior/core/likelihood/decorrelation/configured_spline.py#L181) uses the declared sequence, including all members even for subset display. The source of row identity is [SplineMatch](../../lisa/posterior/core/run_spec.py#L411). Each indicator must belong to its visit and have exactly matching timestamps in row order. Duplicate timestamps are rejected. Repeated indicator values are allowed subject to fit requirements.

| Stage field | Alignment and use |
|---|---|
| `residuals` | Concatenated in `definition.matches` order, native rows within each visit. Observed flux minus calibrated mean including every preceding applicable correction. |
| `fitted.coordinates` | One axis uses NumPy's default argsort of the concatenation, including its tie convention. Two axes retain concatenated paired rows. |
| `centered_residuals` | Fit order, with one unweighted mean removed over the entire operation. Pair with fitted coordinates. No separate per-visit centering. |
| `corrections[j]` | Member j, native rows. Univariate evaluation is inverse-permuted before splitting. Bivariate evaluation uses paired points with grid disabled. Pair with the original indicator or visit times. |

For a shared fit, slice raw residuals by cumulative member lengths. Never slice globally sorted training rows by those offsets. Each correction is added to the running mean, so the outgoing raw residual is input residual minus correction. The mean removed for training is not added to the correction. Subtracting a correction only from the final residual would apply it twice.

[ConfiguredPosterior](../../lisa/posterior/core/configured_posterior.py#L457) uses the same apply path for scoring and diagnostics. The fast path may reuse a temporary bivariate residual buffer. The diagnostic path preserves the raw values. [Prediction capture](../../lisa/posterior/core/configured_posterior.py#L621) records the exact operation arrays and filters displayed visits. Each call recomputes from the supplied vector.

[The B2a fixture](../../tests/architecture_refactoring/test_b2a_spline.py#L62) has chronological times, unsorted rounded roll with ties, unequal lengths 61/73 and shared XY. [Independent replay](../../tests/architecture_refactoring/spline_reference.py) checks direct FITPACK, order sensitivity, native corrections, subset scope and Gaussian scores. [B3a tests](../../tests/architecture_refactoring/test_b3a_predictions.py#L24) cover prediction subsets, interpolation domains, batch values, aligned derivation and grid exposure. Missing durable checks include the user's exact mixed-order trap, an explicitly nonchronological aligned visit and a shared univariate fit with ties across members. The scratch reversal in VALIDATION addresses the second empirically.

## Working examples

Use a compatible local WASP snapshot. Set the environment variable `LISA_RUN` to its directory. These first-row and small random selections demonstrate interfaces only. Use a reviewed burn-in and range for inference.

```python
import os
import numpy as np
import matplotlib.pyplot as plt
from lisa.analysis import ExternalInput, open_run

run = open_run(os.environ["LISA_RUN"])
dataset = "LC_WASP-76_CHEOPS_0"
posterior = run.get_posterior(discard=0, thin=1)
theta = posterior.get_chain()[0, 0]
result = run.predict(theta, datasets=[dataset], include_splines=True)
visit = result.visit(dataset)
stage = next(s for s in result.splines if s.definition.name == "T0")
matches = stage.definition.matches
j = next(i for i, m in enumerate(matches) if m.dataset == dataset)
records = run.observations

def indicator(name):
    record = records[name]
    return next(c.values for c in record.columns if c.name == record.value_column)

axes = tuple(indicator(key) for key in matches[j].indicators)
correction = stage.corrections[j]
np.testing.assert_array_equal(stage.fitted.predict(*axes), correction)
start = sum(len(c) for c in stage.corrections[:j])
raw = stage.residuals[start:start + len(correction)]
x, = axes  # T0 is univariate
grid = np.unique(x)
fig, ax = plt.subplots(1, 2, layout="constrained")
ax[0].scatter(x, raw * 1e6, s=2, label="Entering residual")
ax[0].scatter(x, (raw - correction) * 1e6, s=2, label="After T0")
ax[0].plot(grid, stage.fitted.predict(grid) * 1e6, color="black", label="T0 correction")
ax[0].set(xlabel=matches[j].indicators[0], ylabel="Observed frame [ppm]")
ax[0].legend()
ax[1].scatter(visit.time, correction * 1e6, s=2)
ax[1].set(xlabel="Native time [days]", ylabel="T0 correction [ppm]")
```

The curve shows the additive correction fitted to centered residuals. To overlay a trend on the raw input level, label and add the global training mean separately. For two axes call `predict(x, y)` with paired rows inside the training convex hull. Use color or a second coordinate panel. One coordinate alone need not define a function. Knots currently require private SciPy access. A public read-only view is proposed below.

[derive_orbit](../../lisa/analysis/derived.py#L44) already supports physical radius, explicit uncertainty draws and custom functions. The following stellar inputs are illustrative, independent of the chain, and are not estimates for WASP-76. Substitute jointly sampled inputs where correlated.

```python
draws = posterior.draw_samples(20, seed=43)
fixed = ExternalInput(1.0, "solar_radius", {"source": "unit example"})
basic = run.derive_orbit(draws, dataset=dataset, external={"stellar_radius": fixed})
radii = np.random.default_rng(71).normal(1.0, 0.02, len(draws.values))
stellar = ExternalInput(radii, "solar_radius",
                        {"source": "example", "law": "independent Normal(1, 0.02)", "seed": 71},
                        step=draws.step, walker=draws.walker)

def radius_solar(parameters, external):
    return parameters["radius_ratio"] * external["stellar_radius"]

derived = run.derive_orbit(draws, dataset=dataset,
                           external={"stellar_radius": stellar},
                           functions={"radius_solar": (radius_solar, "solar_radius")})
np.testing.assert_array_equal(derived.step.values, draws.step)
np.testing.assert_array_equal(derived.walker.values, draws.walker)
np.testing.assert_allclose(derived.planet_radius, basic.planet_radius * radii)
print(derived, derived.attrs["functions"])
batch = run.predict(draws, datasets=[dataset], components=["mean", ("spline", "T0")])
print(batch.summary("mean", dataset=dataset).median.shape)
```

Select `planet=` and `star=` to disambiguate available geometry. The implementation searches transits first, falling back to secondary geometry when the dataset has no transits. One matching orbit is required. The xarray Dataset has dimension sample, original step and walker coordinates, unit per variable, parent selection, seed, external values, units, provenance and alignment. A scalar broadcasts. Vectors require matching coordinates in order. The caller owns the uncertainty law and correlations. Functions receive fitted, fixed, aliased and standard derived arrays plus the external mapping. They return one finite number per draw. Module, qualified name, unit and available source are recorded. Interactive source may be unavailable, and captured source alone cannot reproduce a closure or its environment.

## Execution and continuation

**Confirmed import side effect.** The installed RadVel 1.5.1 `radvel/__init__.py:3–7` deliberately disables multithreading by unconditionally assigning MKL_NUM_THREADS, NUMEXPR_NUM_THREADS and OMP_NUM_THREADS to "1", even over user settings. Importing Posterior reaches [the RV simulator](../../lisa/posterior/exoplanet/model/gravgroup/datasim_creator_rv.py#L9) through the gravitational model registry, even for photometry. This is upstream policy leaking into the process, with no explicit LISA thread configuration at that point. Existing native pools may already be initialized. A minimal `from lisa.emcee_tools import resume` left all three unset. [software_environment](../../lisa/sampling/provenance.py#L89) records OMP and MKL when present, omits absent keys and does not track NUMEXPR there. The measured before/after settings explain the failure.

**Expected strict rejection.** [explore](../../lisa/emcee_tools/exploration.py#L490) records the current environment. [resume](../../lisa/emcee_tools/exploration.py#L578) checks it before engine reconstruction and rescoring when extending a run. Reaching an already satisfied target skips extension checks. Inspect environment.json and launch a fresh process with the recorded settings before imports. For the reported pair use `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python continue_run.py` and reproduce all other saved settings and native runtime. If the Python source digest changed after folder ingestion, restore the exact original source in a separate checkout including any local changes. A revision alone cannot prove equality. Keep the saved files intact. Statistical reading remains available independently.

B3a-F2 reports mismatched checked fields, for example `numerical_settings.OMP_NUM_THREADS saved="1" current=<missing>`. The diagnostic distinguishes missing from null, shows full mismatched source hashes, revision and dirty-state context, checked dependency differences and bounded native runtime details. It identifies the run, offers remediation and confirms that no steps were appended. The [existing comparison keys](../../lisa/emcee_tools/exploration.py#L162), exact state checks and rescoring still govern continuation. Isolating eager RV imports remains separate work with legacy registry and native runtime tests.

**Confirmed launcher limitation.** IPython 9.7.0 `InteractiveShell.new_main_mod` (interactiveshell.py:1111–1139) clears a cached module dictionary on repeated file execution. The name guard runs but the module may lack `__spec__`. Python 3.11 spawn accesses it directly before looking up its name. An attribute set to None is valid. Launch a guarded script with `python explore_photometry.py` or from IPython with `!{sys.executable} explore_photometry.py` after importing sys. B3a-F2 checks for an absent attribute when spawn workers are required, before publication or starting a continuation session. The diagnostic recommends a fresh interpreter and the process strategy remains spawn.

The implemented diagnostics and launcher guidance are documented in the [launch recipe](../../examples/configured_emcee/README.md#launch-and-continue-in-a-reproducible-environment).

**Optional warning.** [LC simulator](../../lisa/posterior/exoplanet/model/gravgroup/datasim_creator_lc.py#L31) imports PyTransit 2.6.18, whose OpenCL model imports PyOpenCL 2025.1 tools, then pytools 2025.1.1 persistent_dict.py:49–57. Missing siphash24.siphash13 selects hashlib.sha256 for persistent dictionary hashing. Potential cache cost, no evidence of an effect on inference or LISA checksums. No dependency or global warning suppression recommended.

## Statistical interpretation and proposed report

[PosteriorSelection.diagnostics](../../lisa/analysis/samples.py#L177) delegates to [autocorrelation](../../lisa/sampling/convergence.py#L22). Fewer than four retained steps, any constant walker–parameter series, emcee AutocorrError or any invalid or short estimate suppress all values. Even one ratio below the default 50 suffices. The reported long-chain result is consistent with that conservative contract. Lack of stationary pairs cannot establish mixing.

B3a-F3 implements an [opt-in per-parameter report and diagnostic history](B3A_CONVERGENCE.md) alongside the existing aggregate and stopping policy. Use emcee's returned estimate on a length failure, or its equivalent quiet estimator, only for finite nondegenerate series. Report separate reasons for insufficient rows, constant pairs with walker IDs, nonfinite samples, invalid τ and insufficient length. Keep estimates unavailable for invalid columns and flag valid short estimates as provisional. Never feed them to automatic stopping.

For N retained steps per walker, spacing h, W selected walkers and τ in retained steps, display τh in original steps, N/τ, approximate ESS = WN/τ and projected extra original steps h × max(0, ceil(tol × τ) − N). Label this last number conditional on stable τ and retained spacing. A 20,000-step unthinned ratio of 13–14 projects roughly 51,400–56,900 additional steps at tol 50, with substantial uncertainty. Interacting walkers limit ESS interpretation. Show a fixed post-discard sequence of increasing prefixes, with τ, ratio, marginal medians and interval bounds over committed steps alongside traces. Distinguish cumulative summaries from optional disjoint windows. Neither threshold crossing nor a stable plot proves stationarity.

F4 implements [explicit ordered walker selection and replay](B3A_WALKERS.md), preserving all walkers and unthinned retained rows by default. Original IDs and optional rationale propagate through scores, blobs, step coordinates, exports, replay and seeded full-vector subsampling. Compare against all walkers at the same pinned range and spacing. Never auto-prune or interpret occupancy fractions as mode probabilities. [Sample maxima](../../lisa/analysis/samples.py#L226) select stored rows, with likelihood requiring blobs. A constructed estimator may score higher than the best sampled vector, lie outside support or fall between modes. Use `run.compare_estimators` to rescore and retain that distinction. [Statistics tests](../../tests/architecture_refactoring/test_b3a_statistics.py) cover ranks, ties, invalid vectors, missing blobs and short-chain behavior. [Exploration tests](../../tests/architecture_refactoring/test_b3a_exploration.py) cover continuation, environment rejection and accumulated monitoring.

## Reconstruction reference and plotting proposal

Organize a task-based guide around the working examples, a component-key table, formulas, shapes and common failures. Link [run methods](../../lisa/analysis/run.py#L181), [component mapping](../../lisa/analysis/predictions.py#L174), [visit calibration](../../lisa/posterior/core/configured_posterior.py#L228), [grid](../../lisa/posterior/core/photometric_grid.py) and [phase conventions](../../lisa/posterior/exoplanet/model/gravgroup/configured_phase.py#L16).

- One canonical vector gives ObservedPrediction → visit(dataset) → ObservedVisit → model (VisitPrediction). Native time is in dataset days. Flux is normalized, with differences multiplied by 10⁶ for ppm. With zero-centered astrophysical signal A, dilution D = 1 − contamination, offset plus drift B, and cumulative spline S, initial_mean = D(1 + A) + B, mean = initial_mean + S, residual = observation − mean. Instrument-corrected data subtract B and S. Astrophysical data then divide by signed D and subtract one. Zero D precludes inversion. Effective errors combine measurement and jitter in quadrature. Divide errors by |D| in the astrophysical frame.
- The arbitrary-time result AstrophysicalPrediction exposes total, transits, phases, visibility and occultations without instrumental corrections. Use the dataset's time system, bandpass and exposure convention. For masked planetary light distinguish intrinsic, visible and removed flux. In legacy mode intrinsic is instantaneous with possibly averaged visibility. Product mode averages their product. Stellar terms and signed standalone eclipses must remain distinct.
- JointSamples give PredictionBatch.values keyed by PredictionKey, arrays shaped (sample, time) with original step/walker IDs. Explain summaries, deterministic bands, representative actual draws and memory costs. Single-vector selection errors should point to `result.visit(dataset).model.mean` or `grid.total` and suggest `posterior.draw_samples(1, seed=43)` for a sampled batch. That draws another vector. For the same theta use structured attributes.

[Configured plotting](../../lisa/analysis/plotting.py) already returns editable figures and axes for plot_traces (log posterior or named walkers' parameter series) and plot_observed (observed, astrophysical or residual). [Legacy helpers](../../lisa/emcee_tools/emcee_tools.py) include plot_chains, corner, plot_marginalized_distrib, geweke_plot, overplot_data_model, plot_model, plot_residuals and phase folding. [explore_analyze](../../lisa/explore_analyze) also has posterior_plot, hist_lnprob, LC/RV/indicator, time-series, phase-folded and periodogram routines. Their legacy inputs and selection rules need no port for this scope.

Propose small functions accepting supplied axes where practical and returning (figure, axes), with lazy Matplotlib imports. Reuse existing selections, prior joint draws with declared measure, summaries and predictions. Offer marginal overlays, optional corner with explicit ordered names, trace and convergence panels, corrected curves with selected components in a common frame, and one-stage diagnostics. Show observed flux versus indicator for context, actual entering residuals, centered fit and knot positions, outgoing residuals and corrections versus time. Label shared membership, both axes for 2D and native units. Expose read-only knot coordinates separately from fit internals. No refitting in plotting code.

[Notebook](../../examples/configured_emcee/analyze_photometry.ipynb) currently uses first names and first dataset, silently skips an unsuitable corner selection and explicitly displays live figures. Add Markdown before each choice, explicit parameter/visit/planet and selection cells, warnings for short chains, missing extras and degenerate displays, and one display route per figure (close after explicit display while retaining the handle). Demonstrate the examples, estimators, sample IDs, intrinsic versus visible components and export replay. Preserve separate seeded computational subsets and full statistical summaries.

## Derived scope and effort

- **Available now.** Standard xarray outputs are eccentricity, omega (degrees from the configured eccentricity components), scaled_semimajor_axis (a/R★), inclination (degrees), impact_parameter = |cos i| (a/R★)(1−e²)/(1+e sin ω), and radius_ratio. Positive stellar_radius in solar_radius adds planet_radius in jupiter_radius via getRp. No new radius implementation needed.
- **Small extension.** Expose bound inferior conjunction epoch tic and period in days, explicit cycle index and time system, scaled periastron distance and projected geometry. Distinguish conjunction convention from minimum projected separation.
- **Moderate, science review required.** For superior conjunction reuse [configured batman timing](../../lisa/posterior/exoplanet/model/gravgroup/configured_occultation.py#L120). For periastron use the same eccentric anomaly and epoch branch, flag circular non-identifiability. Audit [legacy conversions](../../lisa/posterior/exoplanet/model/convert.py) including gettp and approximate gettsc_Winn2010 against eccentric, wrap and circular controls before adoption.
- **Moderate to substantial.** Removed planetary signal at a specified time is already accessible as intrinsic minus visible for corresponding masked contributions. A scalar eclipse depth needs an agreed reference epoch, baseline, passband, cadence, partial visibility and standalone sign convention. Contact durations T14, T23 and ingress need matched geometry and a grazing/no-contact policy. Validate contact roots against the forward model before promoting legacy getD14/getD23 or approximations. No new science is authorized.

## Approval plan and gates

The owner approved this priority order on 2026-12-18. The owner accepted and closed B3a-F1 at `4af29f3fd205a89c115a6da5947928f65fe42c33`. KI-46 was accepted at `a0898f8`. B3a-F2 is accepted and closed at `03e789d86cc04477883b75c3c1212de97a343065`. B3a-F3 is accepted and closed at `4a544eb63ad5a449d4bb517a01aa95b62b9eadf2` after the owner's scientific review. B3a-F4 is accepted and closed at `22b15d112d5077b3d29eba5dcb81e79b89135116`. B3a-F5 is authorized. B3b and later tasks require separate authorization.

| Task | Bounded deliverable | Acceptance check |
|---|---|---|
| B3a-F1 · Accepted and closed | Alignment reference, regression fixtures and both single-vector error messages | Native ties, reversed rows and shared univariate/bivariate membership reproduce direct corrections, scores and subset views. Both errors give valid routes. |
| B3a-F2 · Accepted and closed | Strict compatibility differences, launcher preflight and environment recipe | Missing versus changed values, hashes, same-source continuation, guarded spawn, absent versus null spec and unchanged files on rejection. No gate changes. |
| B3a-F3 · Accepted and closed | Opt-in provisional diagnostic table and prefix history | Mixed long/short, constant and invalid series, thinned units, stable IDs and unchanged stopping behavior. |
| B3a-F4 · Accepted and closed | Explicit walker subset and replay provenance | Reordered noncontiguous IDs survive blobs, exports, subsampling and reconstruction. Reject duplicate/out-of-range IDs. |
| B3a-F5 · Authorized | Guide, lightweight plots and revised example notebook | Execute headlessly on a small and shared case, verify plotted row values, knot metadata, warning paths, single display and optional imports. |

**Disposition.** B3a is accepted and closed. B3b requires separate authorization. Establish a reproducible launch environment, recorded thread settings versus actual native pools, strict resume and guarded spawn before declaring operational readiness. Local M3 timings cannot qualify scheduler, filesystem or recovery behavior. Plotting, expanded statistical reports and new derived science need not delay that work.
