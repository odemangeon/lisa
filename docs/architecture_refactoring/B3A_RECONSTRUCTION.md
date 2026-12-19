# Configured scientific analysis and reconstruction

The configured analysis API opens a saved exploration and reads its resolved parameter layout, data, priors and original sample coordinates. The [example notebook](../../examples/configured_emcee/analyze_photometry.ipynb) brings together the following operations with editable cost and selection settings. The examples below use `LISA_RUN` pointing to an existing configured photometry run. Use the actual dataset time system throughout.

## Selections, statistical plots and priors

```python
import os
import numpy as np
import matplotlib.pyplot as plt
from lisa.analysis import ExternalInput, open_run
from lisa.analysis.plotting import (
    plot_traces, plot_corner, plot_marginals, plot_convergence,
    plot_observed, plot_astrophysical, plot_prediction_band, plot_spline,
)

run = open_run(os.environ['LISA_RUN'])
posterior = run.get_posterior(discard=0, thin=1)
names = list(run.parameter_names[:2])  # replace with canonical names in the desired order
fig, axes = plot_traces(posterior, names, walkers=posterior.walkers[:2])
fig, axes = plot_corner(posterior, names)
prior = run.posterior_model.prior.sample(np.random.default_rng(42), 2000)
fig, axes = plot_marginals(posterior, names, prior_draws=prior)
history = posterior.diagnostic_history(every=500, tol=50.)
fig, axes = plot_convergence(history, names)
```

All walker traces use original committed zero-based step coordinates; `walkers=` selects original IDs in the requested display order. `parameters=None` selects every free parameter; omitting trace parameters retains the existing log-posterior plot. Corner and marginal histograms consume all supplied rows in the selected canonical column order. For an explicitly budgeted corner plot, pass `posterior.draw_samples(1000, seed=7)` when at least that many rows are available. Degenerate, insufficient or nonfinite corner rows produce a warning and explanatory panel. Marginals use shared bins and density normalization. Draws from the reconstructed `ConfiguredPrior.sample` use the actual saved resolved joint prior, including coupled support and its existing sampling policy. Keep every column in canonical physical units. Plotting does not infer a density from a configured parameter range. Histogram values are empirical and depend on draw count and bins. The retained prior implementation and draw measure are documented in [R26a prior measures](VALIDATION.md#r26a-prior-measures-and-bindings); existing prior-policy limitations remain in the issue register.

The [convergence guide](B3A_CONVERGENCE.md) defines original-step τ, retained N/τ, the length qualification threshold, and the interval estimators. In history plots, filled markers are length-qualified estimates, hollow markers are provisional; crosses near the bottom denote unavailable values. The last retained step is the horizontal coordinate, even with discard and thinning. Intervals use the recorded regions (including periodic wrap); the test of length qualification is only one part of convergence assessment. To compare a subset, construct a separate `run.get_posterior` with the same pinned range and thin plus original walker IDs and an explicit rationale. See [walker selection and replay](B3A_WALKERS.md) for examples and the statistical interpretation.

Plotting imports Matplotlib only when a plot is requested, and `plot_corner` additionally imports optional `corner` for valid data. The numerical results can be accessed without either dependency. Functions return `(figure, ax)` for a single panel, flat arrays for traces, marginals and splines, a square array for corner and `(parameter, 3)` for convergence history. The corner warning panel is one-dimensional. Single-panel functions take `ax=`, multi-panel functions take `axes=` with the appropriate number of axes from a common figure; corner takes `figure=`. No function shows or saves figures. In an inline notebook, use `display(fig); plt.close(fig)` to display once while keeping the figure object for customization or named export. For interactive desktop use, call `plt.show()` when desired.

## Observation-grid reconstruction

```python
dataset = run.spec.datasets[0].name
names_of_visits = [record.name for record in run.spec.datasets[:2]]
theta = posterior.get_estimate('max_posterior')
observed = run.predict(theta, datasets=names_of_visits, include_splines=True)
visit = observed.visit(dataset)
fig, axes = plt.subplots(4, 1, sharex=True, layout='constrained')
for frame, ax in zip(('observed', 'instrument_corrected', 'astrophysical', 'residual'), axes):
    plot_observed(visit, frame=frame, uncertainty='effective', ax=ax)
```

`theta` is a sampled physical vector in canonical order, with the highest stored posterior among the selected samples. `run.predict` returns native observation rows. Every shared decorrelation operation uses its original full membership, including visits outside `names_of_visits`. The complete mean is the qualified forward model, starting with normalized stellar continuum one. For each visit let `A = model.astrophysical` be the zero-centered sum of primary and planetary/stellar phase and standalone eclipse contributions, `D = model.dilution` the multiplicative calibration factor one minus contamination, `B = model.offset + model.drift` the additive baseline in normalized observed flux, and `S = model.cumulative_spline` the total ordered spline correction. Then the initial mean is `D*(1+A) + B` and the complete mean adds `S` in the configured operation order. The stored forward arrays retain the exact arithmetic order used in likelihood scoring.

| Frame | Observed values | Model values | Uncertainty |
|---|---|---|---|
| `observed` | `visit.observation` | `model.mean` | quoted or effective |
| `instrument_corrected` | `visit.instrument_corrected_observation` = y − B − S | `model.diluted_model` = D(1+A) | quoted or effective |
| `astrophysical` | `visit.astrophysical_observation` = (y − B − S)/D − 1 | `model.astrophysical` = A | quoted or effective divided by abs(D) |
| `residual` | `model.residual` = y − mean | zero | quoted or effective |

All fluxes are dimensionless normalized flux. For zero-centered quantities multiply by 10⁶ for ppm. Quoted errors come from `visit.observed_error`; effective errors from `model.effective_error` include the visit's fitted white-noise jitter in quadrature. The inverse error scales condition on the chosen calibration, jitter and spline fit; they do not propagate uncertainty of those fitted quantities. A zero or nonfinite dilution cannot be inverted. The supported configured Gaussian likelihood uses the effective noise scale. `plot_observed` draws the mean in increasing time, while its observations retain native row identities.

For custom plots, use the public arrays directly, for example combining two visits in a common zero-centered flux frame:

```python
fig, ax = plt.subplots()
for v in observed.visits:
    ax.errorbar(v.time, 1e6*v.astrophysical_observation,
                yerr=1e6*v.astrophysical_effective_error, fmt='.', label=v.model.dataset)
ax.set(xlabel='Time [days, dataset time system]', ylabel='Undiluted flux minus one [ppm]')
ax.legend()
```

## Astrophysical components and arbitrary time grids

Choose the dataset for its actual filter, geometry, bindings and exposure settings. If a primary geometry is available and unique for the desired planet, use its resolved period and inferior conjunction epoch from the parameter layout (including aliases and fixed parameters). For an explicit grid without geometry, use the native time span or supply times directly. Set `star` and `planet` explicitly when multiple orbits exist.

```python
from lisa.posterior.core.parameter_layout import ParameterLayout
orbits = [t for t in run.spec.transits if t.dataset == dataset]
period, epoch = None, None
if len(orbits) == 1:
    orbit = orbits[0]
    bindings = dict(orbit.orbital_parameters)
    projection = ParameterLayout(run.spec.parameters).bind((bindings['P'], bindings['tic']))
    period, epoch = projection.physical_values(projection.project(theta))
    time = epoch + period*np.linspace(-.5, .5, 400, endpoint=False)
else:
    time = np.linspace(visit.time.min(), visit.time.max(), 400)
grid = run.predict_astrophysical(theta, dataset=dataset, time=time)
components = ['astrophysical']
for transit in grid.transits:
    p = transit.identity
    components.append(('transit', p.star, p.planet, p.model))
for phase in grid.phases:
    p = phase.definition
    components.extend([('phase_intrinsic', p.star, p.planet, p.model),
                       ('phase_visible', p.star, p.planet, p.model)])
for eclipse in grid.occultations:
    p = eclipse.geometry
    components.append(('occultation', p.star, p.planet, eclipse.definition.model))
fig, ax = plot_astrophysical(grid, components, period=period, epoch=epoch)
```

The grid returns times in the requested order and astronomical signals only. The plotting function optionally folds and sorts the displayed phase `((time-epoch)/period + .5) % 1 - .5` (a single-orbit grid avoids overlaid paths). This is a display coordinate with phase zero at the supplied epoch. The astrophysical prediction uses the configured exposure convention at those midpoints. In legacy-factorized exposure mode the intrinsic function is evaluated at the exposure midpoint and multiplied by the separately averaged visibility; product mode averages the product on the exposure subgrid. Individual standalone occultation components use their configured eclipse sign and normalization. Intrinsic planetary flux refers to the analytic light before occultation; visible planetary flux includes masking where configured. Stellar phase terms remain visible and are separate from planetary sums. Some models include occultation solely through masked phase contributions. A standalone eclipse is present only if explicitly configured. The total includes the visible contributions, so adding intrinsic and visible curves together would double count. Visibility is a dimensionless fraction; plot it on its own scale, for example `ax.plot(grid.time, grid.visibility[0].fraction)` when a visibility component exists.

| Component key | Numerical result |
|---|---|
| `"astrophysical"`, `"transit"` | Total astronomical signal, sum of primary transits (`grid.total`, `grid.transit`) |
| `("transit", star, planet, model)` | One configured primary transit (`grid.transits[i].flux`); the plotting helper accepts the actual default empty model extension |
| `("phase_intrinsic", star, planet, model)`, `("phase_visible", star, planet, model)` | Analytic component and exposed/masked version (`grid.phases[i].intrinsic`, `.visible`) |
| `("occultation", star, planet, model)` | Standalone eclipse (`grid.occultations[i].flux`) |
| `("intrinsic_planet_flux", star, planet)`, `("visible_planet_flux", star, planet)` | Sums of selected nonstellar analytic contributions; omit star and planet for the total planetary analytic flux |
| `("visibility", star, planet, orbital_model, radius_ratio_binding)` | Visible fraction (`grid.visibility[i].fraction`); separate units |
| `"mean"`, `"initial_mean"`, `"diluted_model"`, `"residual"`, `"effective_error"`, `("spline", operation)`, `"cumulative_spline"` | Observed-grid batch keys, aligned with the visit |

The table follows the existing [component mapping](../../lisa/analysis/predictions.py). For a single vector, numerical predictions expose the structured results directly. Batch component selections use `JointSamples` and the existing nonempty-string key convention; use the structured single-vector transit for an empty default extension. Unknown or absent batch components raise an explicit error. The `plot_astrophysical` helper likewise identifies unavailable requested components. You can also draw each `.flux` array directly, including any default-named transit.

## Ordered spline diagnostics

The [spline alignment guide](B3A_SPLINES.md) explains native row order, training order and shared membership. The convenience plot shows original indicator values, member entering/leaving residuals, fit-order centered targets and the fitted univariate curve or paired bivariate scatter, the native per-operation correction, before/after residuals versus time and cumulative correction versus time.

```python
for stage in observed.splines:
    if any(match.dataset == dataset for match in stage.definition.matches):
        fig, panels = plot_spline(stage, visit, run.observations)
        print(stage.definition.name, [m.dataset for m in stage.definition.matches],
              stage.definition.degrees, stage.definition.smoothing, stage.fitted.status)
        print(stage.fitted.knots)
        break
```

`stage.fitted.knots` provides detached read-only native-coordinate arrays from the retained SciPy fit. Univariate `get_knots()` contains boundary and interior knot locations; bivariate vectors include boundary multiplicities. Displayed markers use unique locations for legibility. The actual degree, smoothing and complete match list remain in `stage.definition`; status is recorded on the fitted diagnostic object. The plotted univariate curve evaluates the existing fit within its training interval. Bivariate color diagnostics preserve paired coordinates and avoid extrapolation outside the joint domain. For a shared fit the training panel and knots include every member, and the native panels show only the requested member. These diagnostics require a single physical vector and `include_splines=True`.

## Joint prediction bands and derived quantities

```python
draws = posterior.draw_samples(min(100, posterior.get_chain(flat=True).shape[0]), seed=43)
batch = run.predict_astrophysical(draws, dataset=dataset, time=time, components=['astrophysical'])
fig, ax = plot_prediction_band(batch, dataset=dataset, period=period, epoch=epoch,
                               ylabel='Undiluted flux minus one')
summary = batch.summary('astrophysical', dataset=dataset, credible_levels=(.68, .95))
representative = batch.representative_sample('astrophysical', method='closest_to_mean')
print(representative.step, representative.walker)
```

Draws are reproducible full joint vectors with original step and walker IDs. The pointwise empirical equal-tailed bands of the deterministic model summarize variation across those vectors; they include no observation noise or simultaneous band guarantee. For full observed-grid predictions use `run.predict(draws, datasets=[dataset], components=['mean'])`, retaining the same shared fits per vector. The numerical cost grows with joint draw count, grids and spline scope. Choose the draw budget explicitly; `max_bytes` bounds retained model arrays. For custom summaries select `batch.values[PredictionKey(dataset, ('astrophysical',))]` (import `PredictionKey` from `lisa.analysis`), with shape `(n_draws, n_times)`.

The standard `derive_orbit` returns the existing configured eccentricity, omega in degrees, scaled semimajor axis, inclination in degrees, dimensionless impact parameter at the configured inferior conjunction anomaly, and radius ratio. It requires a unique configured primary or secondary geometry. For example, with a unique primary geometry as above, add a user-supplied stellar radius measurement and a custom geometrical area ratio. The radius measurement below is illustrative; replace the numbers, distribution and source with the actual scientific input.

```python
if len(orbits) == 1:
    seed = 44
    radii = np.random.default_rng(seed).normal(1., .02, len(draws.values))
    external = {'stellar_radius': ExternalInput(
        radii, 'solar_radius', {'source': 'illustrative input', 'law': 'independent Gaussian',
                                'mu': 1., 'sigma': .02, 'seed': seed},
        step=draws.step, walker=draws.walker)}

    def area_ratio(parameters, external_inputs):
        return parameters['radius_ratio']**2

    derived = run.derive_orbit(draws, dataset=dataset, star=orbit.star, planet=orbit.planet,
                               external=external, functions={'area_ratio': (area_ratio, 'dimensionless')})
    print(derived.to_dataframe().describe())
    print(derived.planet_radius.attrs)
```

The area ratio is geometric; an observed transit depth depends on the configured light-curve model. Stellar radius in solar radii also yields planet radius in Jupiter radii. Use `ExternalInput` for fixed scalar measurements or arrays with exact joint-sample step/walker coordinates. Other named stellar or planetary inputs and units can be consumed by custom functions. Preserve covariance by constructing correlated external quantities jointly with the relevant samples when appropriate. For independent external uncertainties, record the distribution, seed and measurement provenance. Derived arrays retain units, coordinates, parent selection and available callable provenance. Standard secondary epochs, eclipse-depth and duration definitions await independent scientific qualification.

## Named analysis and replay

```python
import json
analysis = run.save_analysis('reconstruction_example', posterior,
                             summary=posterior.summary(), predictions={'grid': batch},
                             figures={'prediction': fig}, settings={'draw_seed': 43})
record = json.loads((analysis/'analysis.json').read_text())
replayed = run.replay_selection(record['selection'])
np.testing.assert_array_equal(replayed.chain, posterior.chain)
np.testing.assert_array_equal(replayed.walkers, posterior.walkers)
```

Choose a unique analysis name or authorize overwrite explicitly. Supply `derived=derived` when computed, additional tables and the exact choices used to produce them. Named products record the selected range, original IDs, predictions and supplied scientific provenance separately within the run's analysis directory. Replay restores the pinned selection even after subsequent extension. See [format and continuation](B3A.md#format-and-exact-continuation) for the stricter source and environment requirements on sampling.
