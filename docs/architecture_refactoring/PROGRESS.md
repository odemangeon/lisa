# Refactoring handoff

**Status.** Milestone A, **R01 in progress** with owner approval. The fixture runner reproduced both legacy posteriors through the public reader. Next record the qualification results, rerun from a fresh process and check the relevant legacy tests. R02 awaits separate authorization.

**Git.** The legacy scientific baseline is `dc87843912c73f84aa440b71341e7a4c36fc6085` on `dev`. The approved decisions were consolidated in `e3982c6`.

| Resume question | Read |
| --- | --- |
| What changed in the approved design? | [DECISIONS.md](DECISIONS.md) and [TARGET_ARCHITECTURE.md](TARGET_ARCHITECTURE.md). Preserve executable Python and progressive authoring, deterministic per-engine metadata with named regression mappings, independent likelihood access, and serial/spawn on macOS ARM64, Linux x86-64 and SLURM/Deucalion. |
| What is the active scope? | **R01** in [IMPLEMENTATION_PLAN.md](IMPLEMENTATION_PLAN.md). Qualify the HELIOS and WASP-151 references. The runner and original-file hashes are checked in at this checkpoint. [Validation procedure](VALIDATION.md#definitive-references-for-r01) |
| What should R01 open in the repository? | [HELIOS config](../../examples/helios/config_file.py), [WASP-151 config](../../examples/WASP-151/config_file.py), [config ingestion](../../lisa/posterior/core/config_file.py), [public dataset reader](../../lisa/posterior/core/dataset_and_instrument/dataset.py), and only the relevant tests. [CURRENT_ARCHITECTURE.md](CURRENT_ARCHITECTURE.md) indexes the legacy paths. |
| What work follows? | R02–R04 establish tests and performance baselines. R05–R09 build the single-transit proof. R25–R26 immediately follow with spawn/emcee. Milestones B–D deliver operational photometry, complete the required migration and qualify release. Each task needs its own authorization. [Implementation plan](IMPLEMENTATION_PLAN.md) |
| What is deferred? | [FUTURE_DEVELOPMENTS.md](FUTURE_DEVELOPMENTS.md) records nested sampling, PyTransit, shared orbital state, explicit spline knots and later extensions. |

## Baseline and open work

- The planning probes used temporary adaptations and reproduced both all-posteriors at fixed vectors and after an A/B/A sequence. A macOS spawn pool reproduced the callback serialization failure. Pilot timings and a four-test sample (three passes, one obsolete constructor error) are recorded. The public ingestion baseline, full-suite status and qualified performance measurements are pending. [VALIDATION.md](VALIDATION.md)
- The R01 first run qualified pandas 2.3.3 for both cases and builds current-syntax configuration copies from the original example hashes. The fixture runner checks all 11 datasets through the unmodified public reader. A repeat run and the legacy test sample remain to be recorded.
- Before RV migration, complete R15a's focused investigation of the argument-of-periastron convention. Characterize Baluev separately in R11a. Decisions about scientific corrections and Baluev's future are pending that evidence.
- At the photometry milestone, request production CHEOPS/TESS configs for 55 Cancri e, HD 209458 b and LTT 9779 b. Request the real shared-spline case at R22/R23. No production RV/FWHM configuration is available. HELIOS covers the owner's previous shared-hyperparameter pattern. Establish final performance recommendations after measurement.

## Checkpoint procedure

Before each task verify its authorization, prerequisites, branch and working tree. Break the task into small, independently verifiable steps. At each meaningful checkpoint, update this handoff with the task ID, completed work and relevant paths, test commands and results, unresolved failures, remaining steps and the exact next action. Include the commit reference when available. Put measured evidence in VALIDATION and owner decisions in DECISIONS.

Commit coherent, validated steps with their checkpoint updates where appropriate. If the remaining budget is too small for the next substantial step, use it to verify the current step and leave a resumable checkpoint. Identify any unfinished changes and checks still pending so the next session can resume from the recorded state.
