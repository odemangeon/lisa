#!/bin/bash
#SBATCH --job-name=lisa-b3b-smoke
#SBATCH --account=f202607717cpcaa0x
#SBATCH --partition=dev-x86
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/projects/F202607717CPCAA0/lisa/logs/smoke-%j.out
#SBATCH --error=/projects/F202607717CPCAA0/lisa/logs/smoke-%j.err
set -euo pipefail
umask 077
root=/projects/F202607717CPCAA0/lisa
revision=${1:?supply source revision}
build=${2:?supply environment build}
[[ "$revision" =~ ^[0-9a-f]{40}$ && "$build" =~ ^[a-zA-Z0-9_-]+$ ]]
source_dir="$root/src/$revision"
env_dir="$root/env/$build/python"
work="$root/work/smoke-$SLURM_JOB_ID"
mkdir "$work"
mkdir "$work/tmp" "$work/cache" "$work/mpl"
cd "$work"
# Launch the isolated interpreter directly, with no external numerical modules.
module purge
unset LD_LIBRARY_PATH
export PYTHONPATH="$source_dir"
export PATH="$env_dir/bin:/usr/bin:/bin"
export TMPDIR="$work/tmp" XDG_CACHE_HOME="$work/cache" MPLCONFIGDIR="$work/mpl"
source "$source_dir/deployment/deucalion/runtime.sh"
test -x "$env_dir/bin/python"
test -f "$root/env/$build/BUILD_COMPLETE"
test "$(cat "$root/env/$build/source-revision")" = "$revision"
(cd "$source_dir" && sha256sum --quiet -c SHA256SUMS)
test "$(cat "$source_dir/REVISION")" = "$revision"
hostname
date -Is
uname -a
getconf GNU_LIBC_VERSION
lscpu
findmnt -T "$work"
test "$(findmnt -T "$work" -n -o FSTYPE)" = lustre
scontrol show job "$SLURM_JOB_ID"
module list
"$env_dir/bin/python" -m pip check
srun --ntasks=1 --cpus-per-task=1 --cpu-bind=cores \
    /usr/bin/time -v "$env_dir/bin/python" -u "$source_dir/deployment/deucalion/smoke.py" "$source_dir" "$work"
date -Is
