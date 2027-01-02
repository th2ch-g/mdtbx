#!/usr/bin/env bash
# Homebrew chooses the version and the location, so there is no --prefix.
set -euo pipefail

case "${1:-}" in
    "") ;;
    --help | -h)
        echo "Install the Avogadro molecule editor with Homebrew (macOS only)."
        exit 0
        ;;
    *)
        echo "Unknown option: $1" >&2
        exit 1
        ;;
esac
[[ "$(uname -s)" == Darwin ]] || {
    echo "This installer is for macOS" >&2
    exit 1
}
brew install --cask avogadro
