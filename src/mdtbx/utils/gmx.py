"""Helpers shared by the GROMACS-backed subcommands."""

import os
import tempfile
from contextlib import contextmanager
from pathlib import Path


def gmx_index_args(index):
    """Return the gmx index option as argv elements."""
    return ["-n", str(index)] if index is not None else []


@contextmanager
def gmx_tempfile(suffix=".xvg", directory="."):
    """Yield a unique temp filename in the current directory, removed on exit.

    The placeholder is removed before yielding so gmx creates the output
    without generating a backup. The file is always cleaned up, even if
    reading it raises. Unique names also avoid collisions between concurrent
    runs in the same directory.
    """
    fd, path = tempfile.mkstemp(suffix=suffix, dir=directory)
    os.close(fd)
    Path(path).unlink()
    try:
        yield path
    finally:
        Path(path).unlink(missing_ok=True)
