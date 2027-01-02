#!/usr/bin/env bash
NAME="GROMACS with PLUMED"
VERSION="2022.5"
SHA256="083cc3c424bb93ffe86c12f952e3e5b4e6c9f6520de5338761f24b75e018c223" # pragma: allowlist secret
SUMMARY="GROMACS patched with PLUMED, for REST2, FEP/REST, and biased sampling."
# shellcheck source=install_scripts/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
# shellcheck source=install_scripts/gromacs_common.sh
source "$(dirname "${BASH_SOURCE[0]}")/gromacs_common.sh"

EXTRA_HELP+="

Put the plumed executable (plumed.sh) on PATH, or load its modulefile with
--module. The PLUMED release must provide a patch for exactly this version."

repo="$(cd "$(dirname "$0")/.." && pwd)"
HREX_CHECK="$repo/src/mdtbx/skills/md-install/scripts/check_hrex.sh"
[[ -f "$HREX_CHECK" ]] || HREX_CHECK="$repo/check_hrex.sh"

verify_build() {
    reports "-plumed" "$1" mdrun -h
    check_step "Equal Hamiltonians in HREX" bash "$HREX_CHECK" "$1"
}

parse_arguments "$@"
begin
need mpicc mpic++ plumed
engine="gromacs-$VERSION"
engines="$(plumed patch -l 2>&1 | grep -oE 'gromacs-[0-9.]+' | sort -u | paste -sd ' ' -)"
[[ " $engines " == *" $engine "* ]] ||
    fail "PLUMED $(plumed info --version) has no patch for $engine, only: $engines"
gromacs_fetch
apply_patch() (cd "$SOURCE" && plumed patch -p -e "$engine")
step "Apply PLUMED patch" apply_patch
CHECKS+=("plumed: $(plumed info --long-version) $(command -v plumed)")
# The CUDA defaults of 2022.5 miss the newest GPUs.
targets=()
[[ "$GPU" != CUDA ]] || targets=("-DGMX_CUDA_TARGET_SM=70;80;86;89;90;100;120")
# The patch adds -plumed to the help text that this test compares.
export GTEST_FILTER="-MdrunTest.WritesHelp"
gromacs_build "$([[ "$DOUBLE" == ON ]] && echo gmx_mpi_d || echo gmx_mpi)" \
    -DGMX_MPI=ON \
    -DGMX_THREAD_MPI=OFF \
    -DGMX_BUILD_OWN_FFTW=ON \
    -DCMAKE_C_COMPILER=mpicc \
    -DCMAKE_CXX_COMPILER=mpic++ \
    "${targets[@]}"
