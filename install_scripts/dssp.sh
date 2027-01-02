#!/usr/bin/env bash
NAME="DSSP"
VERSION="4.5.6"
SHA256="940062a5c97be30546af045020761dbba68d4ca64cbaf2343b3765c0bf1f10b3" # pragma: allowlist secret
SUMMARY="mkdssp and its Python module, for secondary-structure assignment."
# shellcheck source=install_scripts/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

parse_arguments "$@"
begin
need cmake g++ python3
fetch "https://github.com/PDB-REDO/dssp/archive/refs/tags/v${VERSION}.tar.gz"
# The module would otherwise be installed into the Python that runs the build.
sed -i 's|"${Python_SITELIB}"|lib/python|' "$SOURCE/python-module/CMakeLists.txt"
step "Configure" cmake -S "$SOURCE" -B "$WORK/build" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DBUILD_PYTHON_MODULE=ON -DBUILD_TESTING=ON "${EXTRA[@]}"
step "Compile" cmake --build "$WORK/build" --parallel "$JOBS"
step "Install" cmake --install "$WORK/build"
# The tests read the mmCIF dictionary from the install directory.
check_step "ctest" ctest --test-dir "$WORK/build" --output-on-failure
# The sources of 4.5.6 still call themselves 4.5.5, so do not compare the number.
reports "mkdssp version" "$PREFIX/bin/mkdssp" --version
finish "binary: $PREFIX/bin/mkdssp" "python module: $PREFIX/lib/python"
