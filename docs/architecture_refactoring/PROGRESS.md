# Refactoring handoff

**Status.** Milestone A. **R01–R03 approved. R04 authorized and in progress.**

**Git.** The legacy scientific baseline is `dc87843912c73f84aa440b71341e7a4c36fc6085` on `dev`. The approved decisions were consolidated in `e3982c6`. R01 staged its fixture runner and pinned inputs in `f6a6ae7`. R01 qualification is in `49ba3ac`. R02 committed the generic comparison core and issue register in `d7104c0`. R02 legacy validation landed in `85f49bd`. R03 staged the EulerCam fixture builders in `aa5ef16`. The follow-up checkpoint records R03 scientific validation.

| Resume question | Read |
| --- | --- |
| What changed in the approved design? | [DECISIONS.md](DECISIONS.md) and [TARGET_ARCHITECTURE.md](TARGET_ARCHITECTURE.md). Preserve executable Python and progressive authoring, deterministic per-engine metadata with named regression mappings, independent likelihood access, and serial/spawn on macOS ARM64, Linux x86-64 and SLURM/Deucalion. |
| Where is the executable reference? | The [R01 runner](../../tests/architecture_refactoring/legacy_reference.py), [pinned inputs](../../tests/architecture_refactoring/reference_inputs.json) and [qualified report](../../tests/architecture_refactoring/qualified_reference.json). [Reproduction procedure](VALIDATION.md#reproduce-r01) |
| What should R04 open once authorized? | Start with R04 in the [implementation plan](IMPLEMENTATION_PLAN.md), the [EulerCam fixture and nominal points](../../tests/architecture_refactoring/euler_cam.py), the [R01 runner](../../tests/architecture_refactoring/legacy_reference.py) and the [benchmark protocol](VALIDATION.md#benchmark-protocol). Characterize the RadVel fallback before or during baseline preparation (KI-11). |
| What work follows? | R04 establishes performance baselines for the completed R03 transit fixtures and the joint cases. R04a inventories the legacy test suite before R05. R05–R09 build the single-transit proof. R25–R26 immediately follow with spawn/emcee. Milestones B–D deliver operational photometry, complete the required migration and qualify release. Each task needs its own authorization. [Implementation plan](IMPLEMENTATION_PLAN.md) |
| What is deferred? | [FUTURE_DEVELOPMENTS.md](FUTURE_DEVELOPMENTS.md) records nested sampling, PyTransit, shared orbital state, explicit spline knots and later extensions. |

## Baseline and open work

- R01 exercised the public reader on all 11 datasets under pandas 2.3.3. Two clean runs matched the planning prior/likelihood/posterior values and each other's dataset metadata and ordered parameters. Existing tests sampled three passes and three obsolete API errors. The HELIOS one-draw shape error and legacy construction diagnostics are recorded. Full-suite status and qualified performance baselines remain open. [VALIDATION.md](VALIDATION.md)
- Before RV migration, complete R15a's focused investigation of the argument-of-periastron convention. Characterize Baluev separately in R11a. Decisions about scientific corrections and Baluev's future are pending that evidence.
- At the start of Milestone B, request production CHEOPS/TESS configs for 55 Cancri e, HD 209458 b and LTT 9779 b. Also request a real shared multi-visit spline case unless the production examples cover it. The fixture is required before R22/R23. No production RV/FWHM configuration is available. HELIOS covers the owner's previous shared-hyperparameter pattern. Establish final performance recommendations after measurement.

Use [KNOWN_ISSUES.md](KNOWN_ISSUES.md) for stable issue IDs, evidence, workarounds and scheduled investigations. Follow [AGENTS.md](../../AGENTS.md) for the documentation contract for new code.

**R02 validation.** Six tests pass, covering the generic comparator and both legacy scientific cases. Correctly reordered metadata passes. Wrong bindings, normalization and covariance grouping are detected. R01 reports still reproduce after reusing the fixture builder. The newly tracked GP prediction default and RadVel solver availability are KI-10 and KI-11. The scheduled investigations remain pending. [Test results](VALIDATION.md#r02-comparison-harness)

**R03 validation.** Both EulerCam configurations build noninteractively and produce finite circular/eccentric results. The independent normalized Gaussian checks pass per visit and jointly, and the original aliases respond in both visits. All nine refactoring tests pass and R01 case reports reproduce exactly. KI-12 tracks the required empty GP1D prior container in a Gaussian-only configuration. [Fixtures and validation](VALIDATION.md#r03-minimal-eulercam-fixtures)

## Checkpoint procedure

Before each task verify its authorization, prerequisites, branch and working tree. Break the task into small, independently verifiable steps. At each meaningful checkpoint, update this handoff with the task ID, completed work and relevant paths, test commands and results, unresolved failures, remaining steps and the exact next action. Include the commit reference when available. Put measured evidence in VALIDATION and owner decisions in DECISIONS.

Commit coherent, validated steps with their checkpoint updates where appropriate. If the remaining budget is too small for the next substantial step, use it to verify the current step and leave a resumable checkpoint. Identify any unfinished changes and checks still pending so the next session can resume from the recorded state.

**R04 intermediate checkpoint.** The benchmark runner completed a WASP-151 smoke pass, including the spawn control and legacy serialization check. Next qualify all four full runs, record raw samples and test the locally cached ARM64 RadVel wheel in a separate overlay.
