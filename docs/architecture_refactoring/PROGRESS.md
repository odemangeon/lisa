# Refactoring handoff

**Status.** Milestone A. **R01–R04a and R04c approved. R04d complete. R04b awaits separate authorization.**

**Git.** The legacy scientific baseline is `dc87843912c73f84aa440b71341e7a4c36fc6085` on `dev`. The approved decisions were consolidated in `e3982c6`. R01 staged its fixture runner and pinned inputs in `f6a6ae7`. R01 qualification is in `49ba3ac`. R02 committed the generic comparison core and issue register in `d7104c0`. R02 legacy validation landed in `85f49bd`. R03 staged the EulerCam fixture builders in `aa5ef16`. R03 validation is in `fa04354`. R04 smoke and runner checkpoint is `5475a12`. The final R04 measurements and qualification are in `5683dcd`.

| Resume question | Read |
| --- | --- |
| What changed in the approved design? | [DECISIONS.md](DECISIONS.md) and [TARGET_ARCHITECTURE.md](TARGET_ARCHITECTURE.md). Preserve executable Python and progressive authoring, deterministic per-engine metadata with named regression mappings, independent likelihood access, and serial/spawn on macOS ARM64, Linux x86-64 and SLURM/Deucalion. |
| Where is the executable reference? | The [R01 runner](../../tests/architecture_refactoring/legacy_reference.py), [pinned inputs](../../tests/architecture_refactoring/reference_inputs.json) and [qualified report](../../tests/architecture_refactoring/qualified_reference.json). [Reproduction procedure](VALIDATION.md#reproduce-r01) |
| What did R04a establish? | [Legacy inventory](LEGACY_TEST_INVENTORY.md) records 82 declarations, recovery of cases hidden by import errors, and proposed dispositions. [Commands and evidence](VALIDATION.md#r04a-legacy-test-suite-assessment) |
| What work follows? | R04b is next. R04e and the independent R15a investigation follow with separate authorization before R05. R05–R09 build the single-transit proof. R25–R26 immediately follow with spawn/emcee. Milestones B–D deliver operational photometry, complete the required migration and qualify release. Each task needs its own authorization. [Implementation plan](IMPLEMENTATION_PLAN.md) |
| What is deferred? | [FUTURE_DEVELOPMENTS.md](FUTURE_DEVELOPMENTS.md) records nested sampling, PyTransit, shared orbital state, explicit spline knots and later extensions. |

## Baseline and open work

- R01 exercised the public reader on all 11 datasets under pandas 2.3.3. Two clean runs matched the planning prior/likelihood/posterior values and each other's dataset metadata and ordered parameters. Existing tests sampled three passes and three obsolete API errors. The HELIOS one-draw shape error and legacy construction diagnostics are recorded. R04a characterized the full legacy suite. Repairs remain open. [VALIDATION.md](VALIDATION.md)
- Before RV migration, complete R15a's focused investigation of the argument-of-periastron convention. Characterize Baluev separately in R11a. Decisions about scientific corrections and Baluev's future are pending that evidence.
- At the start of Milestone B, request production CHEOPS/TESS configs for 55 Cancri e, HD 209458 b and LTT 9779 b. Also request a real shared multi-visit spline case unless the production examples cover it. The fixture is required before R22/R23. No production RV/FWHM configuration is available. HELIOS covers the owner's previous shared-hyperparameter pattern. Establish final performance recommendations after measurement.

Use [KNOWN_ISSUES.md](KNOWN_ISSUES.md) for stable issue IDs, evidence, workarounds and scheduled investigations. Follow [AGENTS.md](../../AGENTS.md) for the documentation contract for new code.

**R02 validation.** Six tests pass, covering the generic comparator and both legacy scientific cases. Correctly reordered metadata passes. Wrong bindings, normalization and covariance grouping are detected. R01 reports still reproduce after reusing the fixture builder. The newly tracked GP prediction default and RadVel solver availability are KI-10 and KI-11. The scheduled investigations remain pending. [Test results](VALIDATION.md#r02-comparison-harness)

**R03 validation.** Both EulerCam configurations build noninteractively and produce finite circular/eccentric results. The independent normalized Gaussian checks pass per visit and jointly, and the original aliases respond in both visits. All nine refactoring tests pass and R01 case reports reproduce exactly. KI-12 tracks the required empty GP1D prior container in a Gaussian-only configuration. [Fixtures and validation](VALIDATION.md#r03-minimal-eulercam-fixtures)

## Checkpoint procedure

Before each task verify its authorization, prerequisites, branch and working tree. Break the task into small, independently verifiable steps. At each meaningful checkpoint, update this handoff with the task ID, completed work and relevant paths, test commands and results, unresolved failures, remaining steps and the exact next action. Include the commit reference when available. Put measured evidence in VALIDATION and owner decisions in DECISIONS.

Commit coherent, validated steps with their checkpoint updates where appropriate. If the remaining budget is too small for the next substantial step, use it to verify the current step and leave a resumable checkpoint. Identify any unfinished changes and checks still pending so the next session can resume from the recorded state.

**R04 validation.** Recorded controlled startup and hot evaluation timings for both EulerCam fixtures, HELIOS and WASP-151. The legacy closure failed multiprocessing serialization for all four workloads. The spawn control measured transport only. The RadVel fallback is characterized, and the isolated older native wheel exceeded the provisional prediction tolerance on the solver control. Nine refactoring tests passed and the R01 report reproduced exactly. The R06 independent-offset/jitter fixture requirement is recorded. [Benchmarks and raw samples](VALIDATION.md#r04-controlled-reference-measurements)

**R04a validation.** The inventory runner was committed in `6af8693`. Ordinary discovery attempted 58 actual cases (23 pass, 6 failures, 29 errors). Eight import errors blocked another 24 declarations. Isolated runs passed one more case. All nine refactoring tests passed. KI-13 and KI-14 track confirmed lookup/registry findings. Review the [recommended maintenance order](LEGACY_TEST_INVENTORY.md#scientific-coverage-gaps-and-maintenance-order) before authorizing a correction or beginning R05.

**R04c validation.** The focused test refresh and registry isolation landed in `e4c14cb`. Ordinary discovery and independent runs agree on 57 passes, one assertion failure and nine errors, with another 19 declarations blocked at import. The former ordering failure passes in both orders. The nine refactoring tests passed and the R01 scientific references reproduce exactly. KI-13 and the production part of KI-14 remain open for R04d. KI-17–KI-19 are newly exposed divergences for separately approved follow-up. [Focused maintenance and results](VALIDATION.md#r04c-focused-legacy-maintenance)

**Post-R04c review.** Historical tests are evidence of earlier behavior. Use their current relevance and coverage to decide their disposition. The owner approved this review and closed the general legacy test maintenance phase. Address outstanding tests with their migrations. Historical split-file compatibility is outside scope. Check KI-18 during R05 loader qualification. Defer KI-17 and KI-19 pending evidence of a supported caller. The review used existing test outcomes and a focused caller check. [Test dispositions](LEGACY_TEST_INVENTORY.md#post-r04c-relevance-review) · [Issue relevance](KNOWN_ISSUES.md#post-r04c-relevance-review)

**R04d validation.** The supported lookup and setup paths justified deferring KI-13 to R24 diagnostic qualification and KI-14 to R05 resolver qualification. No production or test change was needed. All nine refactoring tests passed and the HELIOS and WASP-151 R01 records matched exactly. KI-17 and KI-19 remain deferred pending supported callers. KI-18 stays with R05 loader qualification. R04b is the next task and awaits separate authorization. [Evidence and commands](VALIDATION.md#r04d-lookup-and-registry-contract-review)
