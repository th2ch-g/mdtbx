#!/usr/bin/env bash
NAME="SeqKit"
VERSION="2.10.0"
SHA256="d8b160af8548639691a6f2ad153bff068c8047a3f99f61ea16ee50cf2e793dab" # pragma: allowlist secret
SUMMARY="SeqKit binary, for FASTA and FASTQ files."
# shellcheck source=install_scripts/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

PLATFORM=linux_amd64
EXTRA_HELP="
  --platform NAME    default: $PLATFORM; another one needs --sha256"
parse_option() {
    [[ "$1" == --platform ]] || return 1
    PLATFORM="${2:?--platform needs a value}"
}

parse_arguments "$@"
no_extra_options
begin
download "https://github.com/shenwei356/seqkit/releases/download/v${VERSION}/seqkit_${PLATFORM}.tar.gz" "$WORK/archive"
mkdir "$PREFIX/bin"
step "Unpack" tar -xf "$WORK/archive" -C "$PREFIX/bin" seqkit
reports "$VERSION" "$PREFIX/bin/seqkit" version
finish "binary: $PREFIX/bin/seqkit"
