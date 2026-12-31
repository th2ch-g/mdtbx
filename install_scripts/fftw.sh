#!/usr/bin/env bash
NAME="FFTW"
VERSION="3.3.10"
SHA256="56c932549852cddcfafdab3820b0200c7742675be92179e59e6215b340e26467" # pragma: allowlist secret
SUMMARY="FFTW with MPI and threads. Double precision; add '-- --enable-float' for single."
# shellcheck source=install_scripts/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

parse_arguments "$@"
begin
need make gcc gfortran mpicc
fetch "https://www.fftw.org/fftw-${VERSION}.tar.gz"
cd "$SOURCE" || exit
step "Configure" ./configure --prefix="$PREFIX" CC=gcc MPICC=mpicc F77=gfortran \
    --enable-mpi --enable-threads --enable-shared "${EXTRA[@]}"
step "Compile" make -j "$JOBS"
check_step "Numerical tests" make -C tests check
step "Install" make install
finish "libraries: $PREFIX/lib"
