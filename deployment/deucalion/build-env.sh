#!/bin/bash
# Run only after B3b.1b approval, on a permitted x86 installation host.
set -euo pipefail
umask 077
root=/projects/F202607717CPCAA0/lisa
revision=${1:?supply source revision}
build=${2:?supply a fresh build name}
[[ "$revision" =~ ^[0-9a-f]{40}$ && "$build" =~ ^[a-zA-Z0-9_-]+$ ]]
source_dir="$root/src/$revision"
base="$root/env/$build"
test "$(uname -m)" = x86_64
test "$(getconf GNU_LIBC_VERSION)" = 'glibc 2.28'
test -z "${SLURM_JOB_ID-}"
test "$(cat "$source_dir/REVISION")" = "$revision"
(cd "$source_dir" && sha256sum --quiet -c SHA256SUMS)
mkdir "$base"
mkdir "$base/packages" "$base/tmp" "$base/cache" "$base/bootstrap-wheels" "$base/sdists" "$base/wheels"
exec > >(tee "$base/build.log") 2>&1
cd "$base"
export TMPDIR="$base/tmp" XDG_CACHE_HOME="$base/cache" MPLCONFIGDIR="$base/cache/mpl"
export IPYTHONDIR="$base/cache/ipython" JUPYTER_CONFIG_DIR="$base/cache/jupyter"
export CONDA_PKGS_DIRS="$base/packages" CONDA_ENVS_PATH="$root/env"
# Ignore personal Conda and pip configuration and pre-existing Python paths.
printf 'channels: [conda-forge]\nchannel_priority: strict\n' > "$base/condarc"
export CONDARC="$base/condarc" PIP_CONFIG_FILE=/dev/null
unset PYTHONPATH LD_LIBRARY_PATH CONDA_OVERRIDE_GLIBC CONDA_SUBDIR
unset PIP_INDEX_URL PIP_EXTRA_INDEX_URL PIP_FIND_LINKS PIP_TARGET PIP_PREFIX PIP_USER
unset PIP_CONSTRAINT PIP_BUILD_CONSTRAINT PIP_NO_INDEX PIP_NO_BINARY PIP_ONLY_BINARY
module purge
module load Anaconda3/2025.06-1
module list
conda --version
conda info
source "$source_dir/deployment/deucalion/runtime.sh"
conda create --yes --prefix "$base/python" --override-channels -c conda-forge \
    --strict-channel-priority python=3.11.11 pip=26.0.1
conda list --prefix "$base/python" --explicit --md5 > "$base/conda-explicit.txt"
conda list --prefix "$base/python" --json > "$base/conda-packages.json"
python="$base/python/bin/python"
"$python" -m pip debug --verbose > "$base/pip-tags.txt"
# Use the host compiler for the two allowed source distributions. Capture it;
# no architecture-specific optimization flags or parallel builds.
command -v gcc
command -v g++
gcc --version
g++ --version
export CC=gcc CXX=g++ MAKEFLAGS=-j1 CMAKE_BUILD_PARALLEL_LEVEL=1
unset CFLAGS CXXFLAGS CPPFLAGS LDFLAGS
pip_args=(--disable-pip-version-check --no-cache-dir)
"$python" -m pip "${pip_args[@]}" download --index-url https://pypi.org/simple \
    --only-binary=:all: --dest bootstrap-wheels \
    numpy==2.1.3 Cython==3.0.12 setuptools==72.1.0 wheel==0.45.1
sha256sum bootstrap-wheels/*.whl > bootstrap.sha256
"$python" -m pip "${pip_args[@]}" install --no-index --find-links bootstrap-wheels \
    numpy==2.1.3 Cython==3.0.12 setuptools==72.1.0 wheel==0.45.1
# Retain the source archives and use the exact installed build dependencies.
"$python" -m pip "${pip_args[@]}" download --index-url https://pypi.org/simple \
    --no-deps --no-build-isolation --no-binary=:all: --dest sdists \
    radvel==1.5.1 ultranest==4.5.0
sha256sum sdists/* > sdists.sha256
"$python" -m pip "${pip_args[@]}" wheel --index-url https://pypi.org/simple \
    --no-build-isolation --only-binary=:all: --wheel-dir wheels \
    -r "$source_dir/deployment/deucalion/requirements.txt" sdists/*
sha256sum wheels/*.whl > wheels.sha256
sha256sum -c wheels.sha256
# Install every resolved wheel directly offline. The checksum manifest and
# wheel filenames together pin the exact transitive distributions and builds.
"$python" -m pip "${pip_args[@]}" install --no-index --no-deps wheels/*.whl
"$python" -m pip check
"$python" -m pip freeze --all > "$base/pip-freeze.txt"
"$python" -m pip list --format=json > "$base/pip-packages.json"
"$python" -m pip inspect > "$base/pip-inspect.json"
printf '%s\n' "$revision" > "$base/source-revision"
touch "$base/BUILD_COMPLETE"
