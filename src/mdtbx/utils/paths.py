"""Shared filesystem path helpers."""

import hashlib
from pathlib import Path


def fingerprint(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def ensure_output_parent(path: str | Path) -> Path:
    """Expand a user path and create its parent directory."""
    output_path = Path(path).expanduser()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    return output_path
