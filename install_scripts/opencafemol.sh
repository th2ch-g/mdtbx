#!/usr/bin/env bash
NAME="OpenCafeMol"
VERSION="16e03539883218ec4602509c180a90e72ee5ca48" # pragma: allowlist secret
SUMMARY="Coarse-grained MD on OpenMM. --version takes a commit."
# shellcheck source=install_scripts/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

OPENMM_ROOT=""
EXTRA_HELP="
  --openmm-root DIR  OpenMM installation with include/ and lib/ (required)"
parse_option() {
    [[ "$1" == --openmm-root ]] || return 1
    OPENMM_ROOT="$(directory "${2:-}")"
}

parse_arguments "$@"
[[ -f "$OPENMM_ROOT/include/OpenMM.h" ]] ||
    fail "No include/OpenMM.h in --openmm-root '$OPENMM_ROOT'"
begin
need cmake g++
fetch_commit https://github.com/yutakasi634/OpenCafeMol.git
# RPATH, unlike RUNPATH, comes before LD_LIBRARY_PATH: a conda OpenMM needs the
# libstdc++ next to it, which can be newer than the one of a compiler module.
step "Configure" cmake -S "$SOURCE" -B "$WORK/build" \
    -DCMAKE_EXE_LINKER_FLAGS="-Wl,--disable-new-dtags,-rpath,$OPENMM_ROOT/lib" \
    -DCMAKE_INSTALL_RPATH="$OPENMM_ROOT/lib" \
    -DOPENMM_ROOT="$OPENMM_ROOT" -DCMAKE_INSTALL_PREFIX="$PREFIX" "${EXTRA[@]}"
step "Compile" cmake --build "$WORK/build" --parallel "$JOBS"
check_step "ctest" ctest --test-dir "$WORK/build" --output-on-failure -j "$JOBS"
step "Install" cmake --install "$WORK/build"
finish "openmm: $OPENMM_ROOT"
