#!/usr/bin/env bash
NAME="GROMACS"
VERSION="2025.1"
SHA256="0adf621a80fd8043f8defec84ce02811c0cdf42a052232890932d81f25c4d28a" # pragma: allowlist secret
SUMMARY="GROMACS with an MPI library, for several nodes or -multidir."
# shellcheck source=install_scripts/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
# shellcheck source=install_scripts/gromacs_common.sh
source "$(dirname "${BASH_SOURCE[0]}")/gromacs_common.sh"

CUFFTMP=""
EXTRA_HELP+="
  --cufftmp DIR      cuFFTMp of the NVIDIA HPC SDK, for PME on several GPUs;
                     the MPI library must be CUDA-aware"
parse_option() {
    if [[ "$1" == --cufftmp ]]; then
        CUFFTMP="$(directory "${2:-}")"
    else
        gromacs_option "$@"
    fi
}

verify_build() {
    [[ -z "$CUFFTMP" ]] || expect "$2" "Multi-GPU FFT" "cuFFTMp"
}

parse_arguments "$@"
[[ -z "$CUFFTMP" || "$GPU" == CUDA ]] || fail "--cufftmp needs --gpu CUDA"
begin
need mpicc mpic++
options=()
if [[ -n "$CUFFTMP" ]]; then
    options=(-DGMX_USE_CUFFTMP=ON "-DcuFFTMp_ROOT=$CUFFTMP")
fi
gromacs_fetch
gromacs_build "$([[ "$DOUBLE" == ON ]] && echo gmx_mpi_d || echo gmx_mpi)" \
    -DGMX_MPI=ON \
    -DGMX_BUILD_OWN_FFTW=ON \
    -DCMAKE_C_COMPILER=mpicc \
    -DCMAKE_CXX_COMPILER=mpic++ \
    "${options[@]}"
