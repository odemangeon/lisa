# R15a orbital convention investigation

**KI-08 is confirmed for the generated RadVel Keplerian.** The active batman path interprets the named components in their documented order. The RV emitter reverses the arguments of `getomega_fast`, changing the eccentric orbit that shares those components. Both models receive the same eccentricity and nominal conjunction epoch. The RV amplitude is unchanged by the swap. No compensating transformation restores the named angle in the RV path. This investigation changes no production code or reference files.

## Conventions and equations

Write `x = ecosw = e cos(ω)` and `y = esinw = e sin(ω)`. The eccentricity is `hypot(x, y)` and the angle is `atan2(y, x)`, in radians on `[-π, π]` with the usual `atan2` endpoint convention. The separately declared `secosw` and `sesinw` are square-root eccentricity components. Neither is used in the configured `ecosw-esinw` basis. `getomega_deg_fast` and the downstream `getomega_deg` return the angle in degrees on `[-180°, 180°]`. In the circular limit there is no physical periastron orientation. The phase measured from inferior conjunction remains well defined.

Use the relative planet orbit with its line-of-sight coordinate positive **toward** the observer, `z_p = r sin(f+ω) sin(i)`. Positive measured stellar velocity is **away** from the observer, since the stellar reflex displacement is opposite the planetary displacement in a common frame. The resulting stellar velocity formula uses the same numerical angle as batman's transit geometry. RadVel's paper calls its parameter the stellar argument of periastron in its away-positive RV convention. In a common fixed frame the stellar and planetary periastron directions are opposite, as the LISA metadata comment notes. That geometric statement does not call for adding π to the numerical angle at the RadVel/batman interface. The coordinate definitions and the measured RV sign must be considered together. [Winn (2010), §2.1](https://arxiv.org/pdf/1001.2010) · [Fulton et al. (2018), §2.1](https://arxiv.org/pdf/1801.01947) · [Kreidberg (2015), §2](https://arxiv.org/abs/1507.08285)

For `u = f + ω`, the conjunction phase references are `u = π/2` (inferior, planet in front) and `u = 3π/2` (superior). LISA supplies `tic` in days on the observation time origin as the first of these phase references. RadVel 1.5.1 and batman-package 2.5.3 both use these longitudes for epoch conversion, with `ω` in radians in RadVel and degrees in batman. This is exact for an edge-on orbit. At finite inclination, a geometric eclipse midpoint is near the local minimum of projected separation `r sqrt(cos²u + cos²i sin²u)`. It need not occur at exactly the nominal conjunction epoch, and a conjunction need not produce an eclipse. The harness independently minimizes this separation on the front hemisphere near the nominal transit.

The harness uses the following equations and solves the forward Kepler equation by monotonic bisection, independent of both libraries and of LISA's conversion utilities.

```text
r/a = (1 − e²) / (1 + e cos f)
E(f) = atan2(sqrt(1 − e²) sin f, e + cos f)
M(f) = E(f) − e sin E(f)
tp = tic − P M(π/2 − ω)/(2π)
M(t) = wrap_to_±π(2π(t − tp)/P) = E − e sin E
f(t) = atan2(sqrt(1 − e²) sin E, cos E − e)
RV(t) = K [cos(f(t) + ω) + e cos ω]
```

The signed `E(f)` gives a periastron representative within half a period of `tic`. Epochs separated by an integer period are equivalent. Compare superior conjunction modulo the period because library utilities may return an earlier or later cycle. At nominal inferior conjunction the orbital RV is `K e cos ω = K x`. For a circular orbit it is `−K sin(2π(t − tic)/P)`, with a descending zero crossing at `tic`. RV extrema for the single offset-free Keplerian occur at `u = 0` and `π`. LISA supplies `P` and epochs in days and `K` in the same velocity units as the data (km/s for this fixture). RadVel preserves the input velocity units. Instrument and stellar offsets are separate additive terms.

## Source and generated-code trace

| Path | Observed convention |
| --- | --- |
| Configuration and model metadata | WASP-151 selects the shared `OrbitalModelBatman` basis `ecosw-esinw`, `cosinc`, `use_tic=True` and a density-based `a/R⋆`. The RV model adds `K` and reads the named orbit parameters from that same model. `Planet` declares both the direct and square-root bases separately. [Configuration](../../examples/WASP-151/config_file.py#L65) · [Parameter definitions](../../lisa/posterior/exoplanet/model/celestial_bodies.py#L74) · [Orbital metadata](../../lisa/posterior/exoplanet/model/gravgroup/planetstarmodel.py#L254) |
| Conversion utilities | `getomega_fast(ecosw, esinw)` returns `atan2(esinw, ecosw)`. `getomega`, `getomega_deg` and `getomega_deg_fast` use the same order. `gettp(P, tc, ecosw, esinw)` uses the named order. `gettp_fast(P, tic, e, ω)` takes the angle already computed, and both epoch helpers use `f = π/2 − ω`. The `getMref_4_tic*` helpers also use that inferior-conjunction longitude before shifting to a reference epoch. [Angle helpers](../../lisa/posterior/exoplanet/model/convert.py#L472) · [Periastron helpers](../../lisa/posterior/exoplanet/model/convert.py#L794) · [Reference anomaly](../../lisa/posterior/exoplanet/model/convert.py#L1141) |
| RadVel emitter and prediction | `get_RV_keplerian` resolves the components by name and calls the helper as `(esinw, ecosw)` in the planet-only and composed outputs. It passes the resulting angle and its corresponding `tp` directly to `rv_drive(t, [P, tp, e, ω, K])`. `Posterior.compute_model` selects the generated entry by dataset and projects free parameters by name. No later sign, epoch or angle change cancels the inversion. In RadVel 1.5.1 the circular fast path and qualified NumPy fallback implement the positive-receding convention above. [Emitter](../../lisa/posterior/exoplanet/model/gravgroup/datasim_creator_rv.py#L785) · [Public prediction](../../lisa/posterior/core/posterior.py#L591) · [RadVel API](https://radvel.readthedocs.io/_/downloads/en/stable/pdf/#page=94) |
| batman transit and occultation | The common builder emits `getomega_deg_fast(ecosw, esinw)`, assigns `w` in degrees and `t0 = tic`, and uses `inc = degrees(acos(cosinc))`. For secondary models it uses batman's `get_t_secondary` with those same parameters. Installed batman converts primary/secondary longitudes to mean-anomaly phases, operates on a common day origin, and uses `t0` for primary and `t_secondary` for secondary. The configured WASP-151 run enables the primary transit only. [Shared builder](../../lisa/posterior/exoplanet/model/gravgroup/datasim_creator_lc.py#L2204) · [Secondary epoch emission](../../lisa/posterior/exoplanet/model/gravgroup/datasim_creator_lc.py#L2342) · [batman API implementation](https://github.com/lkreidberg/batman/blob/master/batman/transitmodel.py) |
| Other branches and downstream use | The PyTransit branch emits the same reversed call in radians. Its full execution and model-library convention were outside this qualification (KI-21). The isolated REBOUND template uses `(ecosw, esinw)` and converts `tic` to a mean anomaly, with its dynamical predictions outside R15a. The Spiderman source retrieves the named order through the degree helper. Analytic phase curves can use `tic` directly and may include a batman occultation. The secondary-parameter script derives `ecc` and `omega` in the named order, then uses them for `a/R⋆` and impact parameter. Downstream RV plots and chain analysis use the generated public predictors, so recomputing a derived angle alone cannot change their RV curves. [PyTransit](../../lisa/posterior/exoplanet/model/gravgroup/datasim_creator_lc.py#L920) · [REBOUND](../../lisa/posterior/exoplanet/model/gravgroup_dynam/datasim_creator_rebound.py#L439) · [Spiderman](../../lisa/posterior/exoplanet/model/gravgroup/datasim_creator_lc.py#L1175) · [Secondary parameters](../../script_and_functions/secondary_parameters.py#L21) · [Analysis prediction](../../lisa/explore_analyze/core_compute_load.py#L415) |

The harness intercepts the builder's text return without changing it and evaluates the actual generated functions. The CORALIE Keplerian uses `[K, P, tic, ecosw, esinw]` and emits the following lines.

```python
ecc_b = sqrt(p_vect[3] * p_vect[3] + p_vect[4] * p_vect[4])
omega_b = getomega_fast(p_vect[4], p_vect[3])
tp_b = gettp_fast(p_vect[1], p_vect[2], ecc_b, omega_b)
return rv_drive(t, [p_vect[1], tp_b, ecc_b, omega_b, p_vect[0]], use_c_kepler_solver=True)
```

The EulerCam component uses `[ldc1, ldc2, Rrat, P, tic, ecosw, esinw, cosinc, rho]`. It emits `omega_b_deg = getomega_deg_fast(p_vect[5], p_vect[6])`, `params_b_LC_EulerCam_inst0.t0 = p_vect[4]` and `params_b_LC_EulerCam_inst0.w = omega_b_deg`. The RV inversion is therefore `ω_RV = π/2 − ω (mod 2π)`, a reflection in component space. A fixed sign flip or a 180° change would not repair it.

## Independent numerical checks

The synthetic controls use the real generated CORALIE model at named vectors with `P = 4.5 d`, `tic = 100.25 d` and `K = 86 m/s`. Each grid spans one period with 1,025 regular times plus both sets of exact conjunction and RV-extremum times. Direct RadVel and the independent oracle were checked with the existing model tolerance (`rtol=1e-11`, `atol=1e-12` in km/s). The largest library or legacy-versus-swapped-oracle error, including WASP-151, was about `8.28e-14 km/s`. Independent epoch calculations matched the library and LISA helpers up to floating-point rounding modulo a period. The edge-on circular control passed the analytic sine test.

| Case | `ecosw` | `esinw` | Named ω (°) | Legacy RV ω (°) | Legacy minus named RV, max / RMS (m/s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Circular | 0 | 0 | undefined | undefined | <0.001 / <0.001 |
| Low eccentricity, quadrant I | 0.002 | 0.009 | 77.471 | 12.529 | 1.957 / 1.036 |
| Moderate, quadrant II | −0.12 | 0.25 | 115.641 | −25.641 | 69.919 / 44.299 |
| Moderate, quadrant III | −0.30 | −0.07 | −166.866 | −103.134 | 88.456 / 38.689 |
| Moderate, quadrant IV | 0.19 | −0.34 | −60.803 | 150.803 | 103.390 / 61.641 |
| Zero cosine, positive sine | 0 | 0.20 | 90 | 0 | 40.490 / 25.039 |
| Zero cosine, negative sine | 0 | −0.20 | −90 | 180 | 66.251 / 31.774 |
| Positive cosine, zero sine | 0.20 | 0 | 0 | 90 | 40.490 / 25.039 |
| Negative cosine, zero sine | −0.20 | 0 | 180 | −90 | 66.251 / 31.774 |
| Equal components | 0.15 | 0.15 | 45 | 45 | <0.001 / <0.001 |

## WASP-151 fixed point

The hash-verified input is the R01 named vector with `P = 4.526119962269821 d`, `tic = 57741.13544804652 d`, `K = 86.630915788 m/s`, `ecosw = −0.03394430758110272`, `esinw = 0.0745694813062144` and `cosinc = 0.2205930082725455`. It is a regression point, not a fitted solution. The isolated alternative replaces the angle binding only while building and evaluating a second posterior. It leaves the nominal vector, offsets, other science, prior terms and shared RV GP unchanged. Its RV matches the named-component oracle at observed times and on a full orbit. No fit was performed.

| Quantity | Named / experimental RV | Legacy RV |
| --- | ---: | ---: |
| Eccentricity | 0.081931822630 | 0.081931822630 |
| Argument of periastron (°) | 114.475206 | −24.475206 |
| Nearest periastron (fixture days) | 57741.396876175 | 57739.806330277 |
| Offset-free RV at nominal `tic` (m/s) | −2.941 | +6.460 |
| Superior conjunction inferred from the orbit (fixture days) | 57743.300446176 | 57743.613298084 |

The swap preserves the numerical inferior-conjunction epoch because `tp` is recalculated from each angle. It shifts the periastron representative by 1.590546 days and inferred superior conjunction by 0.312852 days in the same cycle. The generated light-curve component receives the named angle and `tic`. Using its actual inclination (77.256°), the projected minimum occurs about 86 seconds after nominal `tic` at `2.300 R⋆`, outside `1 + Rp/R⋆ = 1.0912`. The qualified point produces no transit. Both a direct batman call and the generated EulerCam component give unit flux there. A controlled edge-on vector with the same other values produces a minimum relative flux of `0.989017` in both paths. The actual configured occultation and phase curves are disabled, so the superior-conjunction difference is an orbital comparison rather than a measured eclipse shift.

| RV grid | Samples | Alternative minus legacy, max / RMS (m/s) | Quoted uncertainty min / median / max (m/s) | Max / RMS in quoted σ |
| --- | ---: | ---: | ---: | ---: |
| CORALIE observation times | 7 | 28.405 / 15.917 | 22 / 34 / 47 | 1.24 / 0.59 |
| SOPHIE observation times | 29 | 27.504 / 13.198 | 11 / 12 / 17 | 2.38 / 1.05 |
| Full orbit including events | 1,030 | 28.610 / 15.636 | — | — |

The full-orbit difference is about 33% of `K` at maximum and 18% RMS. The uncertainty comparison uses the quoted observation errors before jitter or GP covariance. The alternative produces identical EulerCam planet-component flux at the same vector.

| Natural-log density | Legacy | Isolated alternative | Change |
| --- | ---: | ---: | ---: |
| CORALIE single-dataset likelihood | −41161.675996 | −41207.272230 | −45.596234 |
| SOPHIE single-dataset likelihood | −38369.593851 | −38389.341609 | −19.747758 |
| Shared RV GP likelihood | −57483.970617 | −57527.857887 | −43.887270 |
| Joint LC/RV likelihood | −271337.034701 | −271380.921971 | −43.887270 |
| Prior | 89.959198 | 89.959198 | 0 |
| Posterior | −271247.075503 | −271290.962773 | −43.887270 |

The single-dataset contributions are separate diagnostic evaluations. They do not add to the joint RV GP likelihood because its covariance crosses instrument boundaries. The lower density of the alternative at this one vector is a consequence of changing the RV model at fixed parameters. It neither tests goodness of fit after refitting nor measures the bias of any published result.

## Scientific consequences and proposed disposition

- **Circular or equal-component orbits.** Swapping two zeros leaves the circular signal unchanged at the same `tic`. Equal components also conceal the issue even when eccentric. Free eccentric fits near zero can still have angle-sensitive posterior mass.
- **RV-only eccentric fits.** If the eccentricity components enter only the affected Keplerian and the model has no other angle-sensitive terms or constraints, the old RV predictions can be recovered in a corrected model by relabeling `(x_new, y_new) = (y_old, x_old)`, with `P`, `tic`, `e` and `K` unchanged. The swap has unit absolute Jacobian. Historical samples thus describe the new model with the **swapped original prior**. The intended prior must be invariant or explicitly transformed for direct reinterpretation. Directional priors, fixed components, asymmetric bounds, joint priors and external angle measurements need individual review. Recompute angle-dependent quantities from transformed samples and keep chain provenance.
- **Joint analyses and downstream quantities.** With shared eccentric components, one swap cannot preserve the legacy RV and the correctly ordered batman transit geometry at the same time. It can change inferred duration or density through `e sin ω`, eclipse timing through the orientation, and derived or phase-curve quantities that depend on the shared orbit. Occultation and phase components are affected through fit coupling where enabled. R15a does not qualify every light-curve branch. Scalar eccentricity is invariant under the coordinate swap at a fixed point, but its fitted posterior need not be invariant in a coupled model. For suspect existing analyses, inspect the LISA revision, the `radvel` emitter selection, the enabled LC/occultation/phase components, whether axes are fixed or constrained, and the saved parameter order. Compare a few saved predictions with a corrected calculation before deciding whether relabeling, re-derivation, or a refit is warranted.

**Proposed correction.** With separate approval, change the call at `datasim_creator_rv.py` to `getomega_fast(ecosw, esinw)` in the shared Keplerian emitter, retaining the existing epoch equation, RV sign, canonical parameter names and units. Treat the PyTransit emitter as a separately qualified path. Add passing generated-model regressions against the independent oracle for unequal components in all quadrants, axis and circular controls, both output shapes and physical agreement with the shared batman ephemeris. Recheck grouped RV likelihood, fixed and informative prior bindings, named saved-chain projections, and the legacy-versus-corrected reference distinction. Version or explicitly label affected derived products and keep the original R01 reference as historical evidence. Do not silently reinterpret saved chains or overwrite qualified results.

**Timing recommendation.** Apply the approved RV correction during R15 before qualifying the migrated RV evaluator and joint LC/RV scientific baseline. R05's single-transit batman resolver can proceed independently once authorized. If an active eccentric legacy RV analysis needs the correction earlier, approve a separate targeted legacy patch with the same reference-preservation rules. KI-08 stays open until the owner decides.

## Reproduction

In the qualified R01 environment and R04b pandas 2.3.3 overlay, run the commands below from the historical R15a checkout `ebc2911`. The JSON includes full generated text, individual angle and epoch comparisons, and numerical discrepancies for every vector. The characterization module is separate from discovery and asserts agreement of the pre-fix executable with the observed swapped convention, as well as independent correctness of the experimental RV calculation. [Harness](../../tests/architecture_refactoring/rv_orbital_convention.py) · [Qualified environment](VALIDATION.md#reproduce-r04b)

```sh
python -m tests.architecture_refactoring.rv_orbital_convention > /tmp/lisa-r15a.json
python -m unittest discover -s tests/architecture_refactoring -t .
python -m tests.architecture_refactoring.reader_compatibility > /tmp/lisa-r15a-reference-check.json
```

## R15b disposition

The owner approved R15a and separately authorized the correction immediately before R05. Commit `cb27374` implements the proposed call-order fix in the shared RadVel emitter. The corrected reference is pinned to that commit, and future architecture comparisons should select it. Earlier LISA analyses using the reversed call in the generated RadVel path retain their original provenance. A saved chain can be relabeled only if the RV-only model and transformed prior justify it. Joint LC/RV fits and asymmetric, informative, fixed or joint constraints require checking the original analysis before deciding whether re-derivation or refitting is necessary. No historical products were rewritten. KI-21 remains open for numerical PyTransit qualification. [Corrected reference and validation](VALIDATION.md#r15b-corrected-radvel-scientific-reference)
