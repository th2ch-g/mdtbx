#!/usr/bin/env bash
NAME="Open Babel"
VERSION="3-1-1"
SHA256="c97023ac6300d26176c97d4ef39957f06e68848d64f1a04b0b284ccff2744f02" # pragma: allowlist secret
SUMMARY="obabel, for converting chemical file formats."
# shellcheck source=install_scripts/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

parse_arguments "$@"
begin
need cmake g++
fetch "https://github.com/openbabel/openbabel/archive/refs/tags/openbabel-${VERSION}.tar.gz"
# 3.1.1 uses clock() without its header, which GCC 13 and later reject.
step "Configure" cmake -S "$SOURCE" -B "$WORK/build" \
    -DCMAKE_CXX_FLAGS="-include ctime" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PREFIX" "${EXTRA[@]}"
step "Compile" cmake --build "$WORK/build" --parallel "$JOBS"
# testdistgeom.py is not valid Python 3. The other tests read CML files, whose
# support is dropped when libxml2 is absent.
excluded='pytest_distgeom'
if grep -q 'disabling CML support' "$WORK"/logs/*-Configure.log; then
    excluded+='|test_gzip_1|test_multicml_1|test_isomorphism_[56]|test_rotor_[234]|pytest_sym'
    CHECKS+=("CML format: not supported, libxml2 not found")
fi
check_step "ctest" ctest --test-dir "$WORK/build" --output-on-failure -j "$JOBS" \
    -E "^($excluded)\$"
step "Install" cmake --install "$WORK/build"
# The sources of 3.1.1 still call themselves 3.1.0.
reports "Open Babel" "$PREFIX/bin/obabel" -V
finish "binary: $PREFIX/bin/obabel"
