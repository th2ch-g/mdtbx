"""Helpers shared by the GROMACS-backed subcommands."""

import os
import re
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path

from ..logger import generate_logger

LOGGER = generate_logger(__name__)


@contextmanager
def grompp_log(tpr):
    path = Path(tpr).with_suffix(".grompp.log")
    try:
        with path.open("w") as stream:
            yield {"stdout": stream, "stderr": subprocess.STDOUT}
    except subprocess.CalledProcessError:
        LOGGER.error("Preprocessing failed. See %s", path)
        raise
    LOGGER.info("Preprocessing log saved to %s", path)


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


def gmx_groups(index):
    groups = []
    for line in Path(index).read_text().splitlines():
        line = line.partition(";")[0].strip()
        if match := re.fullmatch(r"\[(.+)\]", line):
            groups.append((match[1].strip(), []))
        elif line:
            if not groups:
                raise ValueError(f"Missing GROMACS group header in {index}")
            groups[-1][1].extend(int(field) - 1 for field in line.split())
    return groups


def gmx_group(groups, selection):
    import numpy as np

    key = selection.casefold()
    if key.isdigit():
        matches = [int(key)] if int(key) < len(groups) else []
    else:
        matches = [i for i, (name, _) in enumerate(groups) if name.casefold() == key]
    if len(matches) != 1:
        raise ValueError(f"Unknown or ambiguous GROMACS group: {selection}")
    number = matches[0]
    atoms = np.array(groups[number][1], dtype=int)
    if not atoms.size or np.any(atoms < 0):
        raise ValueError(f"Invalid GROMACS group: {selection}")
    return number, atoms
