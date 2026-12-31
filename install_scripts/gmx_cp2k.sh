#!/usr/bin/env bash
NAME="GROMACS with CP2K"
VERSION="2025.1"
SHA256="0adf621a80fd8043f8defec84ce02811c0cdf42a052232890932d81f25c4d28a" # pragma: allowlist secret
SUMMARY="GROMACS linked to libcp2k, for QM/MM. CPU only, double precision."
# shellcheck source=install_scripts/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
# shellcheck source=install_scripts/gromacs_common.sh
source "$(dirname "${BASH_SOURCE[0]}")/gromacs_common.sh"

CP2K_DIR=""
EXTRA_HELP="
CP2K options:
  --cp2k-dir DIR     directory with libcp2k.a or libcp2k.so (required)
  --simd LEVEL       GMX_SIMD, for example AVX2_256; default: this CPU

Give the FFTW, BLAS, and LAPACK that CP2K was built with after --, for example
  -- -DFFTW_LIBRARY=... -DFFTW_INCLUDE_DIR=... -DGMX_BLAS_USER=... \\
     -DGMX_LAPACK_USER=... -DCP2K_LINKER_FLAGS=\"...\""
parse_option() {
    case "$1" in
        --cp2k-dir) CP2K_DIR="$(directory "${2:-}")" ;;
        --simd) SIMD="${2:?--simd needs a value}" ;;
        *) return 1 ;;
    esac
}

parse_arguments "$@"
GPU=OFF
DOUBLE=ON
compgen -G "$CP2K_DIR/libcp2k.*" > /dev/null ||
    fail "No libcp2k in --cp2k-dir '$CP2K_DIR'"
begin
need mpicc mpic++
gromacs_fetch
gromacs_build gmx_mpi_d \
    -DGMX_MPI=ON \
    -DBUILD_SHARED_LIBS=OFF \
    -DGMXAPI=OFF \
    -DGMX_INSTALL_NBLIB_API=OFF \
    -DGMX_CP2K=ON \
    -DCP2K_DIR="$CP2K_DIR" \
    -DCMAKE_C_COMPILER=mpicc \
    -DCMAKE_CXX_COMPILER=mpic++
