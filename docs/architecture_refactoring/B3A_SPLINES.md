# Spline alignment and diagnostic plots

**Plot a stored correction against its member's original indicator. Plot training residuals against the fit coordinates.** Sorting a univariate indicator for fitting changes row identity, even for one visit. A plot mixing these orders can show multiple apparent corrections at a single temperature. Matching sorted distributions cannot establish row agreement.

Use [run.predict](../../lisa/analysis/run.py) with one physical vector in canonical parameter order and `include_splines=True`. The returned [ObservedPrediction](../../lisa/analysis/predictions.py) contains selected visits and the complete ordered sequence of [SplinePrediction](../../lisa/posterior/core/likelihood/decorrelation/configured_spline.py) records. A display subset changes neither fitted members nor upstream operations. For multiple posterior samples use JointSamples and component keys as described in [B3a](B3A.md#scientific-arrays). Fitted traces require one vector.

The optional `plot_spline(stage, visit, run.observations)` helper returns a six-panel figure showing the native member and the complete joint fit. `stage.fitted.knots` gives independent read-only coordinate arrays from SciPy: univariate boundary and interior knot locations, or bivariate vectors including repeated boundary knots. The recorded degrees and smoothing are on `stage.definition`, and fit status is on `stage.fitted`. See the [reconstruction guide](B3A_RECONSTRUCTION.md#ordered-spline-diagnostics).

## Row conventions

Native means stored row order, even when timestamps are nonchronological. Within each match the light curve and all indicators have identical unique timestamps at corresponding indices. Indicator values may repeat. Let j index `stage.definition.matches`, nⱼ be its row count and N their sum.

| Object | Rows and interpretation |
|---|---|
| `match.dataset`, `match.indicators` | Keys in `run.observations`. Each indicator record's value column has nⱼ rows in native units, paired with the light curve and its native times in days. Bivariate axes are X then Y. |
| `stage.residuals` | N entering residuals, concatenated in declared match order, native within each member. Slice by cumulative nⱼ, independent of visit display order. |
| `stage.fitted.coordinates` | Tuple of N-row training arrays. A univariate fit applies NumPy's default argsort to the full concatenated indicator. A bivariate fit keeps both paired arrays in concatenated native order. |
| `stage.centered_residuals` | Same permutation as training coordinates, then subtraction of one unweighted mean over the entire operation. Tied rows keep their individual residuals. Use the returned pairs to preserve the solver's tie convention. |
| `stage.corrections[j]` | nⱼ additive values in native order. Univariate predictions are inverse-permuted before splitting. Bivariate predictions use paired rows. Never slice globally sorted training coordinates by member lengths. |

All residuals and corrections are normalized observed flux. Multiply by 10⁶ for ppm. With observation y and entering mean m, the raw input is y − m. Adding correction c gives the next mean m + c and outgoing residual (y − m) − c, up to rounding. Centering is for fitting only. Do not add the removed mean to c. At each visit start with `model.initial_mean`, including dilution, offset and drift. Add only operations matching that visit in execution order. Their sum is `model.cumulative_spline`. The final `model.residual` already includes every correction.

## Executable WASP examples

Run the blocks in order with `LISA_RUN` pointing to an existing two-season WASP-76 b B3a directory. The first stored vector illustrates alignment only. For other configurations choose names from the returned stages and matches. Matplotlib is needed only for these plots.

```python
import os
import numpy as np
import matplotlib.pyplot as plt
from lisa.analysis import open_run

run = open_run(os.environ["LISA_RUN"])
theta = run.get_posterior(stop=1).get_chain()[0, 0]
dataset = "LC_WASP-76_CHEOPS_0"
result = run.predict(theta, datasets=[dataset], include_splines=True)
records = run.observations
stages = {stage.definition.name: stage for stage in result.splines}

def indicator(key):
    record = records[key]
    return next(col.values for col in record.columns if col.name == record.value_column)

def member(stage, name):
    matches = stage.definition.matches
    j = next(i for i, match in enumerate(matches) if match.dataset == name)
    axes = tuple(indicator(key) for key in matches[j].indicators)
    c = stage.corrections[j]
    start = sum(len(part) for part in stage.corrections[:j])
    entering = stage.residuals[start:start + len(c)]
    np.testing.assert_array_equal(stage.fitted.predict(*axes), c)
    return axes, c, entering, entering - c
```

### Native correction and fit-order training residuals

T0 has repeated temperatures. Use unique values only for the smooth line. Keep all observed rows for the scatter. The second panel compares the fitted correction with its actual centered targets.

```python
stage = stages["T0"]
(x,), correction, entering, leaving = member(stage, dataset)
(train_x,) = stage.fitted.coordinates
grid = np.unique(x)
fig, ax = plt.subplots(1, 2, layout="constrained")
ax[0].scatter(x, correction * 1e6, s=6)
ax[0].set(xlabel="Native temperature", ylabel="Correction [ppm]")
ax[1].scatter(train_x, stage.centered_residuals * 1e6, s=4)
ax[1].plot(grid, stage.fitted.predict(grid) * 1e6, color="black")
ax[1].set(xlabel="Training temperature", ylabel="Centered residual [ppm]")
plt.show()
```

### Inspect a second member of a shared fit

XY0 jointly trains on visits 0 and 1. Visit 1 is absent from the returned visit list above but present in the shared trace. The same member slicing works for shared univariate fits. Evaluate both bivariate coordinates together. Different Y at identical X can legitimately give different corrections. Interpolation is restricted to the training interval or paired convex hull.

```python
shared = stages["XY0"]
other = shared.definition.matches[1].dataset
(x, y), c, before, after = member(shared, other)
visit = run.predict(theta, datasets=[other]).visit(other)
fig, ax = plt.subplots(1, 2, layout="constrained")
points = ax[0].scatter(x, y, c=c * 1e6, s=5)
fig.colorbar(points, ax=ax[0], label="XY0 correction [ppm]")
ax[0].set(xlabel="Centroid X", ylabel="Centroid Y")
ax[1].scatter(visit.time, before * 1e6, s=3, label="Entering XY0")
ax[1].scatter(visit.time, after * 1e6, s=3, label="Leaving XY0")
ax[1].set(xlabel="Native time [days]", ylabel="Residual [ppm]")
ax[1].legend()
plt.show()
```

### Replay a visit through all applicable operations

Use the running mean for the next subtraction, preserving the forward model's arithmetic order. Check direct evaluation for every member, including hidden visits, without fitting again.

```python
visit = result.visit(dataset)
running = visit.model.initial_mean.copy()
total = np.zeros_like(running)
for stage in result.splines:
    for match in stage.definition.matches:
        axes, c, before, after = member(stage, match.dataset)
        if match.dataset == dataset:
            np.testing.assert_array_equal(before, visit.observation - running)
            running += c
            total += c
            np.testing.assert_allclose(after, visit.observation - running, atol=1e-15, rtol=0)
np.testing.assert_array_equal(total, visit.model.cumulative_spline)
np.testing.assert_array_equal(running, visit.model.mean)
np.testing.assert_array_equal(visit.observation - running, visit.model.residual)
```

For the independent likelihood replay and observed mixed-order discrepancy see [validation](VALIDATION.md#b3a-owner-review-investigation).
