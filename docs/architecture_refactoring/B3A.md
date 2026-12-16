# B3a reproducible exploration and analysis

B2a is accepted at scientific checkpoint `2f4d3a4` and documentation checkpoint `07ec212`. The owner authorizes B3a for the configured backend. The legacy backend remains the default. The current two-season WASP-76 b configuration, observations and historical scripts and notebook remain archival inputs to qualification.

## Implementation stages

| Stage | Contract and local gate |
| --- | --- |
| B3a.1 | Schema-versioned JSON resolves the complete configured RunSpec. NPZ stores all ordered numerical and text columns without pickle. Field validation, array descriptors and content hashes establish scientific identity and integrity. Software and source provenance are separate. Verify reconstruction and scores without access to input files. |
| B3a.2 | A guarded script calls `explore` to create a self-contained directory. `resume` appends steps or reaches an idempotent target. Parent owns HDF and a run lock. Spawn workers build from the same immutable records. Qualify supported moves, stored state, numerical compatibility, safe overwrite, interruptions, and exact split versus uninterrupted runs. |
| B3a.3 | Read committed statistical samples with step/walker coordinates and named metadata, without building a scientific evaluator. Support explicit selection, exchange formats, autocorrelation checks, marginal and joint estimators, and scientifically re-evaluated comparison. |
| B3a.4 | Reuse configured photometry, inverse calibration, ordered shared fits and orbital conversions. Qualify observed and user-supplied grids, component batch retention, deterministic model bands, and numerical selection of actual joint samples. |
| B3a.5 | Add editable examples, named reproducible analysis export, production-config controls and timings. Preserve the dual-pandas suites, corrected R15b and archived references. |

After owner acceptance of B3a.1 and B3a.2, B3b can begin independently from B3a.3–B3a.5. B3b must qualify the Linux/Deucalion environment, scheduler allocation and termination, shared/scratch filesystem and recovery, and resource limits before production sampling. Full release also requires the completed analysis workflow.

## Historical workflow

The exploration driver provided weighted moves, tuning, file-backed chains, worker selection and initialization from Gaussian approximations to fitted marginals. Preserve weighted moves and tuning for qualified move types and replace the independent marginal approximations with joint chain transfer. Per-walker minimization is deferred. The old notebook exposed log-posterior traces, explicit burn-in/thinning, autocorrelation, named arrays, trace/marginal/corner displays, ETIs/HDIs and fitted tables including a narrow-HDI mean. Retain these through statistical arrays, summaries and established plotting libraries. Use explicit circular domains for angular summaries. Walker-based Rhat has no convergence decision role. The old secondary-parameter hooks delegated to physical conversions and arbitrary Python functions, with independent Gaussian stellar draws in the notebook. Reuse qualified model conventions and let the caller supply and document aligned external samples.
