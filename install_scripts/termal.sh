#!/usr/bin/env bash
NAME="termal"
VERSION="1.2.0"
SHA256="82ffaf8e9a5e2d151587ee92a3c8d376231029c8312c6e1bb59b89ed35fb1d9e" # pragma: allowlist secret
SUMMARY="termal binary, a terminal viewer for alignments. Linux x86_64."
# shellcheck source=install_scripts/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

parse_arguments "$@"
no_extra_options
begin
download "https://github.com/sib-swiss/termal/releases/download/v${VERSION}/termal-v${VERSION}-x86_64-unknown-linux-gnu.tar.gz" "$WORK/archive"
mkdir "$PREFIX/bin"
step "Unpack" tar -xf "$WORK/archive" -C "$PREFIX/bin" ./termal
reports "$VERSION" "$PREFIX/bin/termal" --version
finish "binary: $PREFIX/bin/termal"
