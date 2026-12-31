#!/usr/bin/env bash
NAME="haddock3"
VERSION="5a10c354a47c83b98808f4b1e467ec14f7842ec9" # pragma: allowlist secret
SUMMARY="HADDOCK3 in its own Python environment. --version takes a commit."
# shellcheck source=install_scripts/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

PYTHON=3.10
EXTRA_HELP="
  --python VERSION   Python for the environment; default: $PYTHON"
parse_option() {
    [[ "$1" == --python ]] || return 1
    PYTHON="${2:?--python needs a version}"
}

parse_arguments "$@"
begin
need uv gcc
fetch_commit https://github.com/haddocking/haddock3.git
step "Create environment" uv venv --python "$PYTHON" --allow-existing "$PREFIX"
step "Install" uv pip install --python "$PREFIX/bin/python" "$SOURCE" "${EXTRA[@]}"
step "Start haddock3" "$PREFIX/bin/haddock3" --version
finish "binary: $PREFIX/bin/haddock3"
