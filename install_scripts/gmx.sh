#!/usr/bin/env bash
NAME="GROMACS"
VERSION="2025.1"
SHA256="0adf621a80fd8043f8defec84ce02811c0cdf42a052232890932d81f25c4d28a" # pragma: allowlist secret
SUMMARY="GROMACS with thread-MPI, for one node."
# shellcheck source=install_scripts/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
# shellcheck source=install_scripts/gromacs_common.sh
source "$(dirname "${BASH_SOURCE[0]}")/gromacs_common.sh"

parse_arguments "$@"
begin
need gcc g++
gromacs_fetch
gromacs_build "$([[ "$DOUBLE" == ON ]] && echo gmx_d || echo gmx)" \
    -DGMX_MPI=OFF \
    -DGMX_BUILD_OWN_FFTW=ON \
    -DCMAKE_C_COMPILER=gcc \
    -DCMAKE_CXX_COMPILER=g++
