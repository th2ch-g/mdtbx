#!/usr/bin/env bash
NAME="MolecularNodes for Blender"
VERSION="4.5.9"
SHA256="5a886c5092b7b6bf95a22083b3c7fca5176263d2f10a4e9cdf6b6cc3992c7bc0" # pragma: allowlist secret
SUMMARY="Blender (Homebrew) and the MolecularNodes add-on. macOS arm64 only."
# shellcheck source=install_scripts/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

parse_arguments "$@"
[[ "$(uname -s)" == Darwin ]] || fail "This installer is for macOS"
begin
need brew
step "Install Blender" brew install --cask blender "${EXTRA[@]}"
archive="molecularnodes-${VERSION}-macos_arm64.zip"
download "https://github.com/BradyAJohnston/MolecularNodes/releases/download/v${VERSION}/${archive}" "$PREFIX/$archive"
finish "add-on: $PREFIX/$archive (install it from the Blender preferences)"
