# Explicit walker selection and reproducible analysis

The public reader accepts an ordered walker selection in addition to the existing discard, stop and thinning definitions. Walker selection is an explicit analysis decision. The persisted exploration and its sampling trajectory remain intact.

## Select and compare

Set LISA_RUN to a self-contained configured exploration directory. This example uses three original IDs chosen to illustrate ordered selection. Choose the IDs and rationale deliberately for your investigation.

```python
import os
import numpy as np
from lisa.analysis import open_run

run = open_run(os.environ["LISA_RUN"])
all_walkers = run.get_posterior(discard=0, thin=1)

selected = run.get_posterior(
    discard=all_walkers.selection.start,
    stop=all_walkers.selection.stop,
    thin=all_walkers.selection.thin,
    walkers=[11, 2, 7],
    walker_rationale="Explicit sensitivity comparison with all walkers.",
)
print(selected.steps, selected.walkers, selected.chain.shape)
np.testing.assert_array_equal(selected.chain, all_walkers.chain[:, selected.walkers, :])

all_summary = all_walkers.summary(credible_levels=(.68,))
selected_summary = selected.summary(credible_levels=(.68,))
print(all_summary["median"], selected_summary["median"])

print(all_walkers.diagnostics(), selected.diagnostics())
for row in selected.parameter_diagnostics().parameters:
    print(row.name, row.status, row.n_over_tau,
          row.constant_walkers, row.nonfinite_walkers)
history = selected.diagnostic_history(every=500, credible_levels=(.68,))
```

With the default walkers=None, all original walkers are read in stored order. An explicit walkers argument accepts an ordered nonempty sequence of unique original zero-based integer IDs, or a one-dimensional NumPy integer array. IDs must be less than the stored ensemble size. Booleans, floats, negative IDs, duplicates, empty selections, strings, unordered sets and invalid multidimensional arrays are rejected. The rationale is optional free text, stored in the Selection record. An explicit sequence of all walkers is also supported, including a different requested order.

The chain axes are retained step, selected walker and canonical parameter. Every score and optional likelihood/prior blob uses the same first two axes. The reader gathers the selected HDF columns in increasing order for storage compatibility, then restores the requested order. It reads only the selected walker columns. A single selected walker retains its length-one walker axis.

The step coordinates are original zero-based committed indices. The walker coordinates in `posterior.walkers` are original IDs, in the requested order. Stable flattening, sampled maxima, joint-density ties and seeded sampling use step-major order followed by the requested walker column order. A reordered selection changes that population order even if the set of IDs is identical.

## Joint draws, exchange and science

```python
draws = selected.draw_samples(min(6, selected.log_posterior.size), seed=42)
again = selected.draw_samples(len(draws.values), seed=42)
np.testing.assert_array_equal(draws.values, again.values)
np.testing.assert_array_equal(draws.step, again.step)
np.testing.assert_array_equal(draws.walker, again.walker)
print(list(zip(draws.step, draws.walker)))
```

The same pinned selection and sampling options reproduce the joint draws. DataFrame indices use the original (step, walker) pairs, xarray coordinates use the original walker axis, and ArviZ's chain coordinate contains those original walker IDs. ArviZ's chain axis still represents interacting ensemble walkers.

Existing prediction, representative-sample, external-input and derived-quantity interfaces accept these JointSamples with their original coordinates, including when a selected walker ID exceeds the number of selected columns. Existing `plot_traces` plots the selected columns against original steps in requested order. See `posterior.walkers` to identify the lines. `run.acceptance_fraction` remains a run-level statistic over the full committed ensemble. Index by original walker ID for corresponding walkers, keeping its whole-chain time scope in mind.

## Save and reproduce the selection

Choose a new analysis name for the sensitivity comparison. The top-level selection in analysis.json records the run and scientific identities, committed length at selection, original half-open bounds, thin and the requested walker IDs in order, together with the rationale when supplied. All-walker records without a rationale retain the earlier metadata form (the optional walker fields are absent). Old analysis.json selection records can be replayed directly. The analysis format and original trajectory formats are unchanged.

```python
import json

saved = run.save_analysis("walker_sensitivity", selected, summary=selected_summary)
record = json.loads((saved / "analysis.json").read_text())
replayed = run.replay_selection(record["selection"])
np.testing.assert_array_equal(replayed.chain, selected.chain)
np.testing.assert_array_equal(replayed.walkers, selected.walkers)
assert replayed.selection == selected.selection

# Match the same pinned range and spacing with all original walkers.
comparison = run.replay_selection({
    **record["selection"],
    "walkers": None,
    "walker_rationale": None,
})
np.testing.assert_array_equal(comparison.chain[:, replayed.walkers, :], replayed.chain)
```

After extension, replay_selection reopens the saved original bounds, ordered walker IDs and rationale, retains the original committed-length metadata and verifies run and scientific identity. The current run must still contain the recorded committed length. The previous all-walker record with no walker fields resolves to all original walkers. Calling get_posterior with saved bounds and IDs instead also reads the same sample arrays, while pinning the currently observed committed length.

Named exports record the exact original step/walker coordinates and selection seed for predicted and derived products. Standard summaries and estimator comparisons generated from a selection carry parent-selection metadata, checked when exporting. Their exported method options retain the established form. Existing untagged tables remain accepted, and the user is responsible for alignment of custom products. Predictions and derived quantities with recorded samples are checked against the selected identity and coordinates.

## Statistical interpretation

Excluding poorly mixing walkers can bias posterior estimates, including inferred probabilities and credible intervals. It is an explicit user decision. Walkers interact within an ensemble and are not independently initialized MCMC chains. The fraction of walkers occupying a mode is generally not an estimate of that mode's posterior probability. Improved autocorrelation diagnostics after exclusion therefore do not establish validity of the resulting posterior.

The aggregate analysis diagnostic and per-parameter reports use the actual selected ensemble and report original walker IDs for problematic series. They do not change the sampler's automatic stopping rule. Keep the corresponding all-walker analysis, using the same step range and thinning, to assess sensitivity to the selection. The qualification evidence includes a deliberately small archived WASP selection that illustrates changed diagnostic results without establishing convergence. See [F4 validation](VALIDATION.md#b3a-f4-explicit-walker-selection-and-replay).
