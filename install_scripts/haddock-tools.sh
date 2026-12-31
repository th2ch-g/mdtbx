#!/usr/bin/env bash
NAME="haddock-tools"
VERSION="3d01bf838dcd48a521c8264f8ffc25bdb79588d9" # pragma: allowlist secret
SUMMARY="Helper programs for HADDOCK. --version takes a commit."
# shellcheck source=install_scripts/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

parse_arguments "$@"
begin
need make g++
fetch_commit https://github.com/haddocking/haddock-tools.git
step "Compile" make -C "$SOURCE" -j "$JOBS" "${EXTRA[@]}"
rm -rf "$SOURCE/.git"
cp -R "$SOURCE/." "$PREFIX/"
finish "scripts: $PREFIX"
