# Deucalion B3b.1a preparation

Run deployment and installation only after owner approval for B3b.1b and confirmation of site installation practice. These commands assume Bash on Deucalion. Start from the reviewed preparation commit, with a clean local tree. The first job is a single configured fixed-point evaluation and HDF5 smoke test. Later scientific qualification needs separate review.

## Transfer the pinned subset

On the Mac, in lisa-dev, use the reviewed full commit ID (replace the placeholder).

```bash
revision=REPLACE_WITH_REVIEWED_FULL_COMMIT
git status --short
git rev-parse --verify "$revision^{commit}"
stage=$(mktemp -d)
mkdir "$stage/source"
git archive "$revision" lisa deployment/deucalion tests/__init__.py \
    tests/architecture_refactoring examples/WASP-151/config_file.py \
    examples/WASP-151/data/LC_WASP-151_EulerCam.txt \
    examples/WASP-151/data/LC_WASP-151_EulerCam_1.txt \
    examples/configured_emcee script_and_functions/script_EmceeExploration.py \
    | tar -xf - -C "$stage/source"
printf '%s\n' "$revision" > "$stage/source/REVISION"
(
    cd "$stage/source" || exit
    find . -type f ! -name SHA256SUMS -exec shasum -a 256 {} + > SHA256SUMS
)
tar -czf "$stage/lisa-$revision.tar.gz" -C "$stage/source" .
(cd "$stage" && shasum -a 256 "lisa-$revision.tar.gz" > "lisa-$revision.tar.gz.sha256")
ls -lh "$stage"/lisa-*
```

This allowlist includes the two tracked EulerCam observations, original WASP-151 configuration and fixture/reference code. It intentionally excludes private WASP-76 b inputs, all historical exploration files, the rest of the example data and unit/dev test observations. The existing EulerCam builder verifies its own inputs against the historical reference manifest. The subset is sufficient for the first smoke and EulerCam work. Record any later extension of the archive separately. Scientific inputs stay in the versioned source for these tracked fixtures. Future external observations belong in inputs/<manifest>.

On Deucalion, create the approved tree and a unique transfer directory.

```bash
umask 077
root=/projects/F202607717CPCAA0/lisa
mkdir -p "$root"/{src,env,inputs,runs,work,logs,reports,backups}
incoming=$(mktemp -d "$root/work/incoming.XXXXXXXX")
printf '%s\n' "$incoming"
ls -ld "$root" "$root"/{src,env,inputs,runs,work,logs,reports,backups}
```

Back on the Mac in the same shell as the archive commands, substitute the actual SSH host alias and printed incoming path.

```bash
cluster=REPLACE_WITH_WORKING_SSH_ALIAS
incoming=REPLACE_WITH_PRINTED_INCOMING_PATH
scp "$stage/lisa-$revision.tar.gz" "$stage/lisa-$revision.tar.gz.sha256" "$cluster:$incoming/"
```

On Deucalion in the same shell that created incoming, substitute the same full revision. Use a fresh directory, so an existing deployment causes mkdir to fail. Check the listing before extracting.

```bash
revision=REPLACE_WITH_REVIEWED_FULL_COMMIT
cd "$incoming"
sha256sum -c "lisa-$revision.tar.gz.sha256"
tar -tzf "lisa-$revision.tar.gz"
```

```bash
(
    set -e
    umask 077
    mkdir "$root/src/$revision"
    tar -xzf "$incoming/lisa-$revision.tar.gz" -C "$root/src/$revision"
    cd "$root/src/$revision"
    sha256sum -c SHA256SUMS
    test "$(cat REVISION)" = "$revision"
    chmod -R a-w .
)
```

Keep the transfer archive and checksum. The source manifest covers the deployed subset. The archive has no .git directory, so LISA Git fields may be null. The REVISION file, archive hash and LISA source digest retain provenance. A partial failed extraction stays isolated for inspection. Use a fresh versioned deployment after resolving it.

## Build the isolated environment

Anaconda3/2025.06-1 is the proposed bootstrap. Conda-forge supplies only the interpreter and pip plus their dependencies, under a separate project prefix. The solver sees the detected glibc rather than an override. The pinned scientific stack uses PyPI wheels compatible with CPython 3.11 and glibc 2.28. SciPy 1.17.1 publishes a matching manylinux_2_28 wheel and batman-package 2.5.3 a manylinux2014 wheel. RadVel 1.5.1 is an eager dependency and pulls in UltraNest, tables and documentation/notebook dependencies through its metadata. The two source distributions are deliberately built against pinned NumPy and Cython with the host compiler. UltraNest 4.5.0 and tables 3.10.2 match the local environment. The build is single-threaded and source builds of other packages fail. Confirm with support whether these short compiler operations are permitted on the login node. If prohibited, arrange an approved separately costed build session or build an equivalent artifact on Linux x86-64 glibc 2.28. This checkpoint does not approve any build job.

The pip-wheel approach avoids combining AOCL, MKL or site numerical modules with independently packaged SciPy and batman. Wheels can carry separate OpenBLAS/OpenMP runtimes; inspect loaded objects and thread settings before acceptance. Kelp/JAX, PyTransit, george, celerite2, PyGLS and ldtk are excluded for this slice, subject to import verification. ArviZ, corner, pandas, matplotlib, statsmodels and PyAstronomy cover eager imports and supported analysis. The direct pins are candidates; a Linux solve and native build have not yet been tested. Stop and report errors in the log if the solver or pinned source builds fail. Do not silently substitute versions or install a new compiler/runtime on the cluster.

After the owner authorizes installation, run from a clean login shell with a fresh build label.

```bash
build=py311-b3b-001
bash "$root/src/$revision/deployment/deucalion/build-env.sh" "$revision" "$build"
```

The build produces Conda explicit package URLs/builds and checksums, retained package cache, source archives, pinned wheel set and hashes, pip freeze/list/inspect, compiler and solver output and completion marker. Preserve them with the prefix. For offline reconstruction, recreate a new prefix with the retained Conda cache and explicit list (`conda create --offline --prefix NEW_PREFIX --file conda-explicit.txt` with CONDA_PKGS_DIRS pointing at the retained packages directory). Verify wheels.sha256 and install all retained wheels directly with the new interpreter using `-m pip install --no-index --no-deps wheels/*.whl` from the build directory, then run pip check and compare the recorded distributions and runtime. Requalify the rebuilt environment before continuation. No Conda activation or network access is required on compute nodes.

## Submit once after review

The script requests one core, 4 GiB memory, one task, one node, dev-x86 and five minutes. Exclusive partition allocation may grant all 128 cores despite the request. The srun step binds the Python process to one core. The job checks source hashes, build identity, interpreter/ABI, all pinned distributions and dependency consistency, native configuration, affinity and single-thread pools, runs one configured EulerCam eccentric point, writes and reopens a unique HDF5 file in the job work directory, checks exact values and captures linked-library, environment and peak RSS records. No MCMC is performed.

```bash
cd "$root"
job=$(sbatch --parsable "$root/src/$revision/deployment/deucalion/smoke.sbatch" "$revision" "$build")
printf '%s\n' "$job"
```

While running and after completion, substitute the printed numeric job ID (remove any cluster suffix).

```bash
job=REPLACE_WITH_JOB_ID
squeue -j "$job"
scontrol show job "$job"
sstat -j "$job.batch,$job.0" --format=JobID,MaxRSS,AveRSS,AveCPU
sacct -j "$job" --format=JobID,JobName,Partition,State,ExitCode,ElapsedRaw,ReqCPUS,AllocCPUS,ReqMem,AllocTRES,TotalCPU,MaxRSS -P
billing -a f202607717cpcaa0x
```

Send stdout/stderr, accounting and work/smoke-JOBID reports. Acceptance requires COMPLETED exit 0 and SMOKE PASS, finite configured scores, successful HDF reopening, no missing linked objects, correct project filesystem and one-core/one-thread settings. Confirm observed dependency versions and native libraries and reconcile billing. If unsuccessful, retain logs and stop for diagnosis. No automatic retry.

At exact elapsed five minutes, one requested core costs 1/12 = 0.08334 core-hours (0.000174% of 48,000). A whole node costs 128/12 = 10.6667 core-hours (0.02223%). Additional rounding or a minimum billing interval may increase either amount. There is no confirmed absolute maximum until support confirms charging rules. GPU charge is zero.

## Site questions and read-only checks

```bash
root=/projects/F202607717CPCAA0
df -hP "$root"
df -iP "$root"
findmnt -T "$root"
lfs quota -u "$USER" "$root"
id -Gn
lfs quota -g "$(id -gn)" "$root"
billing -a f202607717cpcaa0x
module show Anaconda3/2025.06-1
command -v gcc
gcc --version
```

Lustre user/group quota output may omit project-ID quotas. Ask support for the actual quota ID, byte and inode limits, enforcement and grace periods. Ask how exclusive dev-x86 allocation is charged for a one-CPU five-minute request, including minimum charge, rounding, cancelled/failed jobs and whether AllocTRES reflects the bill. Ask when project storage becomes read-only or deleted after expiry and how extensions/export work. Ask whether backups/snapshots exist, their retention and restoration guarantees, and whether user-managed copies are needed. Confirm allowed project-side package caches, installation downloads and brief single-core native compiles on login nodes, permitted temporary paths and any cleanup policies. The proposed job uses project storage throughout, so an unset SCRATCH is fine.
