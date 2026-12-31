#!/usr/bin/env bash
NAME="US-align"
VERSION="23f14ffcf8647f2dc1c0e01043db3a7f3a661c28" # pragma: allowlist secret
SUMMARY="US-align and TM-align, for structure comparison. --version takes a commit."
# shellcheck source=install_scripts/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

parse_arguments "$@"
begin
need make g++
fetch_commit https://github.com/pylelab/USalign.git
step "Compile" make -C "$SOURCE" -j "$JOBS" "${EXTRA[@]}"
mkdir "$PREFIX/bin"
find "$SOURCE" -maxdepth 1 -type f -perm -u+x ! -name '*.*' -exec cp {} "$PREFIX/bin/" \;
# -v prints the version and exits with status 1.
version_text() { "$PREFIX/bin/USalign" -v || true; }
reports "US-align (Version" version_text
finish "binary: $PREFIX/bin/USalign"
