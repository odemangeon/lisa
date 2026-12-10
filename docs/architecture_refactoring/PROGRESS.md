# Refactoring handoff

**Status.** Milestone A. **R01 approved. R02 authorized and in progress.** The active task builds a comparison harness and tracks existing issues. R03 awaits separate approval.

**Git.** The legacy scientific baseline is `dc87843912c73f84aa440b71341e7a4c36fc6085` on `dev`. The approved decisions were consolidated in `e3982c6`. R01 staged its fixture runner and pinned inputs in `f6a6ae7`. The follow-up checkpoint records qualified results and test status.

| Resume question | Read |
| --- | --- |
| What changed in the approved design? | [DECISIONS.md](DECISIONS.md) and [TARGET_ARCHITECTURE.md](TARGET_ARCHITECTURE.md). Preserve executable Python and progressive authoring, deterministic per-engine metadata with named regression mappings, independent likelihood access, and serial/spawn on macOS ARM64, Linux x86-64 and SLURM/Deucalion. |
| Where is the executable reference? | The [R01 runner](../../tests/architecture_refactoring/legacy_reference.py), [pinned inputs](../../tests/architecture_refactoring/reference_inputs.json) and [qualified report](../../tests/architecture_refactoring/qualified_reference.json). [Reproduction procedure](VALIDATION.md#reproduce-r01) |
| What is the active R02 scope? | Start with the R01 references above, R02 in the [implementation plan](IMPLEMENTATION_PLAN.md), and the [regression matrix and tolerances](VALIDATION.md#regression-matrix-for-implementation). The source index locates Posterior.create_allfunctions and the DocFunc metadata. [CURRENT_ARCHITECTURE.md](CURRENT_ARCHITECTURE.md) |
| What work follows? | R02–R04 establish tests and performance baselines. R05–R09 build the single-transit proof. R25–R26 immediately follow with spawn/emcee. Milestones B–D deliver operational photometry, complete the required migration and qualify release. Each task needs its own authorization. [Implementation plan](IMPLEMENTATION_PLAN.md) |
| What is deferred? | [FUTURE_DEVELOPMENTS.md](FUTURE_DEVELOPMENTS.md) records nested sampling, PyTransit, shared orbital state, explicit spline knots and later extensions. |

## Baseline and open work

- R01 exercised the public reader on all 11 datasets under pandas 2.3.3. Two clean runs matched the planning prior/likelihood/posterior values and each other's dataset metadata and ordered parameters. Existing tests sampled three passes and three obsolete API errors. The HELIOS one-draw shape error and legacy construction diagnostics are recorded. Full-suite status and qualified performance baselines remain open. [VALIDATION.md](VALIDATION.md)
- Before RV migration, complete R15a's focused investigation of the argument-of-periastron convention. Characterize Baluev separately in R11a. Decisions about scientific corrections and Baluev's future are pending that evidence.
- At the start of Milestone B, request production CHEOPS/TESS configs for 55 Cancri e, HD 209458 b and LTT 9779 b. Also request a real shared multi-visit spline case unless the production examples cover it. The fixture is required before R22/R23. No production RV/FWHM configuration is available. HELIOS covers the owner's previous shared-hyperparameter pattern. Establish final performance recommendations after measurement.

Use [KNOWN_ISSUES.md](KNOWN_ISSUES.md) for stable issue IDs, evidence, workarounds and scheduled investigations. Follow [AGENTS.md](../../AGENTS.md) for the documentation contract for new code.

**R02 intermediate checkpoint.** The backend-independent comparator and four focused unit tests pass. Next attach the legacy scientific probes to the R01 fixtures, verify them with independent evaluator builds, and test the deliberate normalization and GP-grouping failures. The separately scheduled issue investigations remain pending.

## Checkpoint procedure

Before each task verify its authorization, prerequisites, branch and working tree. Break the task into small, independently verifiable steps. At each meaningful checkpoint, update this handoff with the task ID, completed work and relevant paths, test commands and results, unresolved failures, remaining steps and the exact next action. Include the commit reference when available. Put measured evidence in VALIDATION and owner decisions in DECISIONS.

Commit coherent, validated steps with their checkpoint updates where appropriate. If the remaining budget is too small for the next substantial step, use it to verify the current step and leave a resumable checkpoint. Identify any unfinished changes and checks still pending so the next session can resume from the recorded state.
