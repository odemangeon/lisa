# B3b · Linux and Deucalion operational qualification

**B3b.0, 2026-12-19.** Planning and prerequisite investigation only. The owner has SSH access and reports 48,000 CPU core-hours and 400 GPU-hours. Use CPU only. At B3b.0, no cluster observations or jobs. B3b.1a records the owner inventory below. Preserve the [accepted local workflow](B3A.md), legacy default, reference files and all existing explorations. This is the [WASP subset](MILESTONE_B.md#scientific-and-operational-qualification) of R27–R29. Exclude MPI, multiple nodes, accelerators, new science, example work, broader analysis and production sampling.

## Sequence and review gates

Effort estimates are engineering days excluding queues, support and owner review. Each row needs the preceding evidence and owner review before proceeding. Split .4 into independent experiments. Record commands, manifests, raw measurements, failures and explicit pass, fail or unavailable status in [validation](VALIDATION.md) and [issues](KNOWN_ISSUES.md). A missing required check blocks the corresponding claim.

| Stage | Estimate and reasoning | Entry and required evidence to pass |
| --- | --- | --- |
| .1 Environment | Small–medium, 1–2 days, high | Owner inventory and approved cost ceiling. Rebuild a pinned Linux x86-64 environment, verify paths and imports offline on a compute node, exercise a disposable HDF5 round trip and capture runtime and accounting. |
| .2 Linux science | Medium, 1–2 days, high | .1 and frozen macOS comparison data. All three EulerCam fixtures pass structural, numerical, independent oracle and rejection checks in fresh Linux processes. |
| .3 Single-node execution | Medium, 2–3 days, high | .2. Verify actual spawn, isolation, binding, cleanup and exact short Linux chains. Obtain repeated serial and parallel resource measurements on the intended partition. |
| .4 Interruption and recovery | Large, 3–5 days, extra high | .3 and verified storage rules. Demonstrate controlled stop and exact restart across allocations, classify hard failures, verify exclusion and restore a known-good copy. Document unsupported failure windows. |
| .5 Current WASP-76 b | Medium–large, 2–4 days, extra high | .1–.4 and authorized private inputs. Pass actual fixed-vector, short exploration, continuation and analysis checks. Recommend measured limits or withhold release. Owner decides production separately. |

**B3b.1a prepared.** Owner inventory is complete and the [deployment recipe and smoke job](../../deployment/deucalion/README.md) are ready for review. B3b.1b requires explicit owner approval, including the installation practice and cost ceiling. No cluster installation, transfer or job has occurred.

## Confirmed owner inventory (B3b.1a)

Login x86_64, glibc 2.28, Slurm 23.11.8; initial module list empty. CPU account `f202607717cpcaa0x` with 48,000 core-hours, GPU account `f202607717cpcaa0g` with 400 GPU-hours, both normal QoS. CPU only.

| Property | dev-x86 | normal-x86 |
| --- | --- | --- |
| Nodes | 8 | 492 |
| CPUs / allocatable memory per node | 128 / 247808 MiB | 128 / 247808 MiB |
| Reported S:C:T | 8:16:1 | 8:16:1 |
| Maximum / default time | 4 h / 2 h | 48 h / 2 h |
| OverSubscribe / DefMemPerNode | EXCLUSIVE / UNLIMITED | EXCLUSIVE / UNLIMITED |
| Preemption / GraceTime | OFF / 0 | OFF / 0 |

Accounts and QoS unrestricted at partition level. Charging policy remains unknown. Reported topology is Slurm's view and needs actual affinity verification. Modules include Anaconda3/2023.07-2 and Anaconda3/2025.06-1, recent GCC and AOCL libraries. Home `/home/odemangeon` is writable NFS4 (shared 40 TB, 22 TB available). Project `/projects/F202607717CPCAA0` is writable Lustre with reported 1,000 GB capacity/available, consistent with allocation. Effective byte and inode quotas are unconfirmed. PROJECT, SCRATCH and TMPDIR unset; cdp works. Owner is sole user.

The selected recipe bootstraps a conda-forge CPython 3.11.11 prefix through Anaconda3/2025.06-1, pins the scientific wheel set and builds RadVel and UltraNest from retained source archives if the prescribed builds succeed. The recipe and limitations, site support questions, commands and charge calculation are in [deployment README](../../deployment/deucalion/README.md). The smoke uses 1 CPU, 4 GiB and 5 minutes. Charging needs confirmation independently of exclusive allocation. KI-38 remains open.

## Original owner inventory commands

On the Deucalion login shell run these read-only commands once. No credentials, full environment, unrelated account listings or private paths are needed. Redact names consistently, retaining the account suffix. Return relevant lines and any errors.

```bash
uname -m
getconf GNU_LIBC_VERSION
sinfo --version
billing
sacctmgr -nP show association where user="$USER" format=Cluster,Account,Partition,QOS,DefaultQOS
sinfo -p dev-x86,normal-x86 -o '%P %a %l %c %m %z %t'
scontrol show partition dev-x86
scontrol show partition normal-x86
module -t list 2>&1
module -t avail 2>&1 | grep -Ei 'python|conda|mamba|gcc|openblas|flexiblas|hdf5|scipy|singularity'
printf 'PROJECT=%s SCRATCH=%s TMPDIR=%s\n' "${PROJECT-}" "${SCRATCH-}" "${TMPDIR-}"
type cdp
```

With the actual project directory from the project portal or site instructions, replace the placeholder below. The Slurm account and directory can differ.

```bash
project_dir='/projects/REPLACE_WITH_PROJECT_DIRECTORY'
for path in "$HOME" "$project_dir" "${SCRATCH-}"; do
    [ -n "$path" ] && [ -d "$path" ] || continue
    findmnt -T "$path" -no TARGET,FSTYPE
    df -hP "$path"
    df -iP "$path"
    if test -w "$path"; then printf '%s writable\n' "$path"; fi
done
```

Report the x86 association, usable balance and limits, partition access, sharing, CPU/memory defaults, time limits, module versions and mount types. Login architecture and modules are preliminary. Confirm project byte and inode quotas, retention, backups, purge policy, permitted temporary paths and billing minimum or whole-node rule via portal or support if unclear. Filesystem free space does not establish a quota. Missing scratch is acceptable. No cluster SSH session is assumed here.

## Deployment decision

The [technical specifications](https://docs.deucalion.acnca.pt/deuc_supercomp/deucalion/) list two 64-core AMD EPYC 7742 CPUs and 256 GB per x86 node. Prefer x86-64 for the intended Linux target, native wheel availability and worker memory headroom. ARM A64FX is a different target with 32 GB. The [site announcements](https://docs.deucalion.acnca.pt/) identify x86 accounts by suffix x and report dev-x86 internet access. The owner confirmed the x86 account entitlement.

Use dev-x86 for short preparation and smoke checks, then normal-x86 for representative bounded repeats and cross-job persistence. The [Slurm guide](https://docs.deucalion.acnca.pt/deuc_supercomp/jobs/) lists 4 h and 48 h limits respectively and requires jobs under `/projects/$project`. Check live policy before use. Assume offline normal jobs. Keep home (published 25 GB and 20,000 files) for small personal settings only.

Under the approved project root use `/projects/F202607717CPCAA0/lisa/` with restrictive permissions. Separate immutable `src/<revision>/`, `env/<build>/`, `inputs/<manifest>/`, per-job `work/<job-id>/` and `logs/`, durable `runs/<unique-name>/`, `reports/` and versioned `backups/`. Run from project storage. Set writable caches and temporary directories there. Use approved scratch only for replaceable temporary files after checking visibility and purge policy. Keep live runs, sibling locks and stage directories together on the verified shared project filesystem. Never rely on node-local storage surviving termination. Preserve an independent authorized backup before project expiry.

Transfer a clean pinned checkout or verified Git archive from the reviewed local revision (do not assume remote dev contains it). Record commit, archive hashes and LISA source digest. Include tracked tests and WASP-151 fixture dependencies. Avoid copying a working directory, macOS environment or existing chains. Verify hashes after transfer. Stage private WASP inputs only at .5 with permission, separately from Git. Preserve originals, record logical paths, checksums and any path-only mapping in a disposable copy. Verify resolved data, settings and bindings before sampling. Run trusted Python configurations from the expected directory. Use explicit output paths and fresh names.

### Environment evidence required

[README](../../README.md) describes conda develop and separate PyGLS. [environment.yml](../../environment.yml) pins Python 3.11 but leaves most versions open, references moving Kelp Git source and a Mac LISAPATH, and omits direct h5py. No validated Linux lock is established. The B3b.1a recipe selects an isolated x86 Python 3.11 prefix and pinned wheel set. Avoid mixed module and bundled numerical libraries. Point PYTHONPATH at the pinned checkout, disable user site packages, remove stale LISAPATH and verify imported file locations in parent and children.

Start with these local versions as candidates. Confirm Linux availability, transitive compatibility and actual imports before freezing. Record any substitution and requalify it before use.

| Role | Candidate versions |
| --- | --- |
| Exact continuation dependencies and interpreter | CPython 3.11.11, NumPy 2.1.3, SciPy 1.17.1, batman-package 2.5.3, emcee 3.1.6, h5py 3.13.0, Astropy 7.2.0 |
| Ingestion and imports | pandas 2.3.3 first (3.0.0 also locally qualified), Loguru 0.7.3, dill 0.4.0, PyAstronomy 0.24.0, uncertainties 3.2.4, tqdm 4.67.3 |
| Check registry and optional imports | RadVel 1.5.1, PyTransit 2.6.18, george 0.4.4, celerite2 0.3.2, Numba 0.61.0, statsmodels 0.14.6 |
| Analysis if exercised | Matplotlib 3.10.8 with Agg, xarray 2024.11.0, ArviZ 0.23.4, corner 2.2.3 |

Trace imports of Posterior, explore, resume, open_run and fixture builders in clean processes. PyAstronomy is imported by the LC generator. Optional registry imports can add startup cost or fail through transitive packages. Exclude unused Kelp/JAX, PyGLS and inactive backends where probes permit. No change to import behavior. Record missing optional features. Check package consistency, full resolved builds, hashes, module list, Python ABI, OS/kernel, glibc, CPU features, BLAS/LAPACK provider (prefer one OpenBLAS stack), SciPy FITPACK, Fortran/C++ and OpenMP runtimes, batman extension and serial HDF5 linked to h5py. Capture NumPy/SciPy build reports, h5py version info, actual loaded libraries and threadpoolctl where available. Check linked objects for missing or duplicate runtimes. Archive a rebuildable lock, offline artifacts and smoke logs. Repeat in a clean allocation.

## Linux scientific comparisons

Use the [EulerCam builders](../../tests/architecture_refactoring/euler_cam.py), independent nuisance fixture and [R09 controls](../../tests/architecture_refactoring/test_r09_qualification.py). Start with test_euler_cam and test_r09_qualification, then test_spawn_execution, test_configured_emcee and test_b3a_exploration in .3–.4 under tests.architecture_refactoring. Review subprocess counts before setting allocations. Use temporary copies. Compare one visit A, two tied visits B and independent nuisance C (11, 11, 13 coordinates) at the same circular, eccentric, perturbed, boundary and invalid points. Freeze macOS arrays and named float64 vectors with input hashes. Compare Linux configured results to those arrays and independently to same-host legacy and analytic controls where scientifically equivalent.

Require exact names, bindings, fixed values, units, row order, dimensions, copied inputs, support decisions and nonfinite classifications. Check transit, composed means, errors, residuals, per-visit normalized Gaussian terms, prior, likelihood, posterior and blobs. For finite results use absolute error ≤ atol + rtol × absolute reference. [Comparison policies](../../tests/architecture_refactoring/comparison.py) give (rtol, atol) of (1e-11, 1e-12) for models, (1e-12, 1e-10) for prior/Gaussian and (1e-11, 1e-8) for spline outputs. Retain stricter local tests and [B2a replay](../../tests/architecture_refactoring/probe_b2a_spline.py) checks including stage errors below 2e-12 and visit/joint likelihood (2e-12, 1e-8) against independent recomputation. Report worst absolute and scaled errors by quantity, point, visit and row. Investigate failures before advancing. Never update references or widen thresholds to obtain a pass. Cross-platform trajectory equality is outside this comparison.

## Single-node measurements

One node, one Slurm task, one guarded Python parent via srun with explicit CPUs per task and core binding. Verify physical cores and affinity in every process. Parent alone owns emcee and HDF. Explicit spawn workers each construct one evaluator. For W workers request C = W + 1 usable cores, with W = 0 for serial. Check [auto selection](../../lisa/emcee_tools/exploration.py) against affinity and SLURM_CPUS_PER_TASK. Cap explicit counts too. Avoid SMT double counting. Follow the [launch settings](../../examples/configured_emcee/README.md#launch-and-continue-in-a-reproducible-environment) before imports including hash seed 77 and one thread for OpenMP, MKL, OpenBLAS, Accelerate, Numba and NumExpr. Pin BLIS to one if used and preserve that setting throughout. Verify active pools and thread counts after imports including RadVel.

Proposed ceilings pending owner review, one job at a time. Start with one CPU for five minutes for smoke, then at most three CPUs for ten minutes per job, serial and W = 1, 2. Only extend to W = 4 after evidence and review. Bound initial timing to three batches of 32 evaluations per setting and chains to four iterations each. Use explicit finite startup and map deadlines inside the wall limit, leaving cleanup time. Stop on unexpected allocation, memory pressure, oversubscription, timeout or scientific mismatch. Before each stage list all jobs including retries and cap cumulative charges. At per-core rates the first smoke is at most 0.0834 core-hours, versus 10.67 if billed for 128 cores for five minutes, before site rounding. No automatic retries or arrays.

- Record distinct worker PIDs, construction counts, ordered scalar/blob results, A/B/A and invalid-to-valid recovery per PID. Require serial parity, isolation between independent runs, correct shutdown and no surviving children. Compare serial and spawn Linux chains exactly in a matched environment.
- Time fresh imports, resolution, initial ensemble, pool creation, readiness, worker builds, first call, warmed varying valid calls, transport-only maps, HDF commits and teardown separately with monotonic clocks. Keep raw samples and ranges. Report completed evaluations/s, committed iterations/s and end-to-end wall time separately. For equal work report speedup Tserial/Tparallel, worker efficiency speedup/W and allocation efficiency speedup/C. Include initialization in the end-to-end comparison.
- Measure peak concurrent memory of parent, workers and helpers via the job/step cgroup peak where visible, recording scope and cache inclusion. Sample synchronized process-tree RSS and Linux smaps_rollup PSS at startup and during batches, reporting peak sums and cadence. RSS can double count shared pages. Separate per-process peaks and Slurm MaxRSS cannot establish the aggregate. Report sampling gaps and OOM events.
- Capture sstat during and sacct after execution with job and step IDs, State, ExitCode, ElapsedRaw, AllocCPUS, AllocTRES, TotalCPU, MaxRSS and ReqMem. Compute allocated core-hours = AllocCPUS × elapsed seconds / 3600 once per job, CPU utilization = TotalCPU seconds / allocated CPU seconds. Reconcile billing TRES, rounding and site billing separately. Record queue delay independently.

## Recovery experiments

Use only disposable EulerCam runs, a seeded uninterrupted Linux control and an independently verified closed backup. Log job/step, host, PID, signal target and timestamp, phase, last known commit, lock, exit status, process cleanup and files seen from a later allocation. Never experiment on owner chains.

| Case | Intervention and acceptance |
| --- | --- |
| Filesystem | Verify exclusive sibling lock creation with competing processes, reader/writer exclusion, same-filesystem rename and closed-file visibility after job exit. Stage a closed copy to a unique temporary destination, verify hashes and normal reads before publishing by rename. Interrupt a copy and reject incomplete staging. Keep the previous backup. Repeat on any approved scratch path before relying on it. |
| Graceful | First stop at a bounded target. Then test a scheduler advance warning to the batch shell with a verified forwarding mechanism delivering ordinary SIGINT only to the Python parent. Check delivery during proposal and during commit separately. Require abandoned proposal or deferred complete commit as appropriate, joined workers, closed HDF and released lock before wall time. A warning alone provides no forwarding guarantee. |
| Worker loss | Kill one identified disposable worker during a map. Require bounded watchdog failure, pool cleanup and exact continuation from the last committed sample in a new job. Include failure before first commit with verified initial state. |
| Abrupt | Separately test scheduler cancellation/TERM, actual short wall timeout and forced KILL between commits. Record real signal routing and grace interval. Treat these as uncontrolled until proven otherwise. Verify no remaining writer before inspecting a stale lock. Require verified exact recovery or isolation and restoration of the previous backup. |
| Interrupted HDF5 write | On a sacrificial copy instrument the write boundary in a test harness. Interrupt between row/state updates and attempt a timed kill inside a write. Distinguish simulated partial updates from confirmed in-write interruption. A missed window remains untested. Check readability, row extent versus committed iteration, scores, blobs, acceptance totals and RNG against the control. A readable file can contain inconsistent state. Quarantine ambiguous or damaged copies even if rescoring passes. |

Follow [locking and recovery](B3A.md#local-locking-and-recovery). Verify scheduler completion and owner host, PID and start identity before archiving a stale lock. Leave ambiguous locks in place. Preserve evidence before intervention. Never disable HDF5 locking, truncate, patch metadata or repair in place. If safe continuation cannot be established, restore a verified closed backup under a fresh name and quantify lost steps. Withhold an in-place recovery claim. Undetected corruption blocks reliance on that path.

**Exact continuation is a separate gate.** Use a fresh interpreter and an extending target with original input access blocked. Retain all [compatibility checks](../../lisa/emcee_tools/exploration.py) including LISA Python digest, Python version/ABI, platform, architecture, byte order, six checked packages, numerical settings and native runtime record. Git revision is context. Verify snapshot, run identity, layout, sampler settings, state and exact last-ensemble rescoring. Compare coordinates, scores, blobs, acceptance counts and MT19937 state exactly against the uninterrupted control through the resumed target. Check idempotence separately. Require rejection without append for an incompatible environment including a disposable macOS-to-Linux control. Never bypass differences between compute nodes or use scientific tolerances for restart.

## Actual workflow and recommendation

Use the current two-season [B0 inventory](b0_input_manifest.json) and named fit and perturbation points. The [local probe](../../tests/architecture_refactoring/probe_b3a_wasp.py) assumes local paths, an exact macOS likelihood and larger prediction budgets. Prepare a separate bounded comparison using the accepted configured declared order, preserving that probe. Set NumPy seed 321 before resolution (KI-39), record actual prior values and compare a common frozen resolved specification across platforms separately from ingestion. Investigate different resolutions before claiming equivalence.

Verify 14 light curves, 112 auxiliary series, 59 coordinates and all 45 ordered operations. Compare phase, visibility, calibration, joint training membership, native corrections, residuals and scores under the scientific gate. Repeat resource measurements on actual vectors. Use the B3a initialization overrides, seed 42, 118 walkers, blobs, tuned DE/snooker weights 0.8/0.2. Compare three uninterrupted steps to one plus two in a fresh spawn job. Check a controlled stop, closed stage-out, read-only statistical selection, one joint spline reconstruction and replay after extension to four steps. No convergence inference.

Report a conservative worker count from measured throughput, affinity and cost, including serial if fastest. Size memory from repeated aggregate peaks plus stated headroom, storage from snapshot and per-step growth including backup space, wall time from startup, measured step rate and shutdown/staging margin. Give projected core-hours per 1,000 steps with uncertainty and fraction of the confirmed balance. Restrict recommendations to tested builds, filesystem, worker counts and partition. If short timings are unstable, request a separately capped repeat before recommending production.
