# Per-parameter convergence diagnostics and cumulative history

The existing `PosteriorSelection.diagnostics(tol=50)` method remains the conservative aggregate check used by the established convergence policy. For analysis, the opt-in methods `parameter_diagnostics` and `diagnostic_history` return numerical records from the selected chain. They permit inspection of provisional autocorrelation estimates even when the aggregate is unavailable.

Read a selection between continuation sessions, once the writer has released its cooperative lock. The selection pins the committed length, original zero-based step range, stride, walker identities, run identity and resolved scientific identity. Subsequent reports operate on those already-read arrays. Read a fresh selection to include newly committed steps.

## Current per-parameter report

Set the environment variable LISA_RUN to a self-contained configured run directory. The following example computes a report on all committed steps. Choose a scientific discard and thinning definition for the actual analysis.

```python
import os
from lisa.analysis import open_run

run = open_run(os.environ["LISA_RUN"])
posterior = run.get_posterior(discard=0, thin=1)
aggregate = posterior.diagnostics(tol=50)
report = posterior.parameter_diagnostics(tol=50)

print("Aggregate qualified:", aggregate.reliable)
print("Name | status | tau (retained) | tau (original) | N/tau | ESS | extra steps")
for row in report.parameters:
    print(row.name, row.status, row.tau_retained, row.tau_original,
          row.n_over_tau, row.effective_samples, row.projected_additional_steps)
    if row.constant_walkers or row.nonfinite_walkers:
        print("  constant walkers:", row.constant_walkers,
              "nonfinite walkers:", row.nonfinite_walkers)
    if not row.qualified:
        print(" ", row.reason)
```

The [ConvergenceReport](../../lisa/analysis/convergence.py) holds the selection and requested tolerance. Each ParameterDiagnostic in its parameters tuple refers to the canonical sampled parameter and zero-based layout slot. Its parameter metadata has name, meaning and physical unit. Counts and time estimates use the retained rows and all walkers in the selection. The report can be consumed directly without pandas, graphical packages or scientific model reconstruction.

| Status | Meaning |
|---|---|
| qualified | Valid finite positive autocorrelation estimate satisfying the requested length criterion. |
| provisional | Valid finite positive estimate, with too few retained steps for that criterion. |
| insufficient_steps | Fewer than four retained steps. |
| constant_series | At least one finite walker series for this parameter is constant. |
| nonfinite_samples | At least one walker series contains nonfinite samples. |
| invalid_tau | Estimation returned a nonfinite or nonpositive autocorrelation time. |

Nonfinite samples take precedence, followed by insufficient steps, constant series and estimate validity. The report retains original IDs of nonfinite walkers and of finite constant series (with at least two retained steps), including constant series in shorter prefixes. An invalid parameter has its estimates set to None. Other parameters still receive their own reports. All explicitly selected walkers remain part of the calculation. The default retains every original walker. Constant series may be normal in very short prefixes where several consecutive proposals were rejected.

## Statistical interpretation

Use N for the number of retained steps per walker, W for the number of walkers, h for the original step spacing (thin), and τ for the emcee walker-averaged integrated autocorrelation estimate in retained-step units. The same autocorrelation calculation and window rule used in the aggregate check give the reported estimate. If the emcee length check raises AutocorrError, its current estimate is considered provisional when finite and positive. The criterion for qualification is N ≥ tol × τ.

| Field | Formula or unit |
|---|---|
| tau_retained | τ in retained steps |
| tau_original | h × τ in original committed steps |
| n_over_tau | N / τ, dimensionless |
| effective_samples | W × N / τ, approximate effective joint sample count for this marginal |
| projected_additional_steps | h × max(0, ceil(tol × τ) − N), in original steps |

Approximate ESS uses the average within-walker autocorrelation of the selected ensemble. [Explicit walker selection and interpretation](B3A_WALKERS.md) describe the effect of excluding walkers and the need for comparison with the all-walker selection. Interactions between ensemble walkers limit its interpretation. It can exceed the nominal draw count for a valid positive estimate below one retained step. The projection is conditional on both a stable τ and the same retained spacing. As sampling length increases, τ and the projection can change in either direction. A length-qualified estimate, or visually stable history, cannot establish stationarity, adequate exploration of multiple modes or convergence. A short-chain result is provisional. The automatic stopping rule continues to use only the existing conservative aggregate diagnostic and its session stability test.

The autocorrelation calculation uses the coordinates in which the sampler stored the parameters. Explicit circular domains described below apply to the marginal summaries.

## Cumulative diagnostic history

Use an exclusive stop coordinate in the same original committed step units as `get_posterior(stop=...)`, or choose a positive evaluation frequency in retained steps per walker. Frequency-based history includes the full selection as its final prefix, even when the last increment is smaller. Explicit stops are strictly increasing within the parent selection and each must add at least one retained step.

```python
history = posterior.diagnostic_history(every=500, tol=50,
                                       credible_levels=(.68,), interval="eti")
for prefix in history.prefixes:
    print("Exclusive stop", prefix.report.selection.stop,
          "last original step", prefix.last_step,
          "retained steps per walker", prefix.retained_steps,
          "retained joint rows", prefix.retained_samples)
    for row in prefix.report.parameters[:3]:
        bounds = prefix.credible_intervals[row.slot]
        print(row.name, row.status, row.n_over_tau, prefix.medians[row.slot],
              None if bounds is None else bounds[0].regions)

# Alternatively use explicit original exclusive endpoints. Here, split the
# already selected rows into a half-length prefix and the full selection.
n = len(posterior.steps)
stops = ([posterior.selection.start + (n // 2) * posterior.selection.thin,
          posterior.selection.stop] if n > 1 else [posterior.selection.stop])
explicit = posterior.diagnostic_history(stops=stops, credible_levels=(.68,))
```

The returned ConvergenceHistory retains the parent selection, requested probability masses, interval method, histogram bins, circular settings and length tolerance. Each DiagnosticPrefix has a ConvergenceReport for that prefix plus the actual last retained original coordinate, retained counts, marginal medians and credible Interval objects. Index the medians and credible_intervals tuples by the report row's slot. Intervals retain their absolute bounds and, for the multimodal method, potentially multiple disjoint regions. A periodic domain is explicit, for example `circular={"angle": Circular(360.)}` for a sampled parameter named angle in degrees after importing Circular from lisa.analysis. Boundary-crossing arcs retain the existing orientation convention. Nonfinite marginal inputs return None for the median and all interval bounds. Finite provisional, short or constant marginals still yield descriptive medians and intervals over the complete prefix.

History contains cumulative samples with fixed discard and spacing, with no reinterpretation of each prefix as a separate independently initialized chain. The selected rows can become a very large array. Each prefix calculation uses a view of that already-read chain, and the history retains only diagnostic and marginal summary records. No extra reads of HDF5 or observation inputs are needed. Autocorrelation performs FFTs over each full retained walker series at each endpoint (roughly O(P W N log N) for P parameters). The empirical intervals require marginal sorting or quantiles for each requested mass. These calculations are repeated across cumulative prefixes. Select a modest number of endpoints and probability masses for long chains. Timing evidence for a controlled case and the archived WASP qualification examples is recorded in [VALIDATION.md](VALIDATION.md#b3a-f3-parameter-convergence-and-history).
