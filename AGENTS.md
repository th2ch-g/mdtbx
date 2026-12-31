# AGENTS.md

This file provides guidance to coding agents such as Claude Code
(claude.ai/code) when working with code in this repository.
`CLAUDE.md` imports this file.

## Overview

`mdtbx` is a CLI toolbox for molecular dynamics simulations. It supports
system preparation, simulation execution, trajectory analysis, and free-energy
calculations.

External tools: AMBER, PyMOL, Open Babel, GROMACS, Gaussian 16
Force fields: ff14SB, TIP3P, GAFF2, Lipid21, GLYCAM06-j

## Design principles

`mdtbx` is used by coding agents. The skills in `src/mdtbx/skills/` are the entry
point and say how a study is done; the commands do the parts where a mistake is
easy to make and hard to notice.

- Add a command only when an agent cannot do the work reliably with GROMACS,
  MDTraj, or another library in the environment. Keep it to **one function**.
- Put instructions, checks, and stop conditions in a skill, not in a script that
  only calls commands in order.
- Never hide a difference between the request and the result: no silent
  fallback, no automatic tolerance, no unexplained `-maxwarn`.
- `run()` returns a dictionary with outputs and units for `--json`. Raise
  `ValueError` or `FileNotFoundError` for bad input (exit code 2); a failed
  external program ends with 3.

When you run a calculation rather than change the code, start with
`mdtbx skill md-plan`.

## Development commands

```bash
# Set up the environment
pixi install

# Run the CLI
pixi run mdtbx <subcommand>
pixi run gmx ...           # Run the GROMACS binary from the pixi environment
                           # (preprocessing and analysis only -- see below)

# Test
pixi run test              # Run the full test suite
pixi run test-fast         # Stop after the first failure (-x)

# Format and lint
pixi run r                 # Run ruff format and ruff check
pixi run ruff-format       # Format only
pixi run ruff-lint         # Lint only
pre-commit run --all-files # Run all pre-commit hooks

# Update
pixi run update            # Run git pull and pixi install

# Configure PyMOL
pixi run pymolrc           # Generate ~/.pymolrc

# JupyterLab on a remote host
pixi run jupyter_remote

# Build the bilingual Sphinx documentation (English + Japanese)
pixi run -e docs docs
pixi run -e docs docs-linkcheck
```

## Architecture

```text
src/
  mdtbx/
    __main__.py  # Entry point and explicit runtime preparation
    cli.py       # Automatic subcommand discovery and dispatch via pkgutil
    config.py    # Global constants
    logger.py    # Logger factory
    utils/       # General utilities, shared libraries, and utility commands
    build/       # System-building commands
    trajectory/  # PaCS-MD trajectories and mdrun tuning
    analysis/    # Free-energy commands
    cv/          # Principal-component analysis
    skills/      # Skills for coding agents, with templates and check scripts

tests/
  conftest.py         # Shared fixtures and PyMOL mocks
  fixtures/           # Test data
  test_utils/         # Tests for src/mdtbx/utils/
  test_build/         # Tests for src/mdtbx/build/
  test_trajectory/    # Tests for src/mdtbx/trajectory/
  test_analysis/      # Tests for src/mdtbx/analysis/
  test_cv/            # Tests for src/mdtbx/cv/
  test_cli.py         # CLI registration tests for all subcommands
  test_docs.py        # Documentation consistency tests
  test_skills/        # Tests for skill content, scripts, and example code
  test_package.py     # Packaging and import-side-effect tests
  test_pymol_plugins/ # Tests for pymol-plugins/

pymol-plugins/
  pymol_plugins/ # PyMOL plugins such as builders, visualizers, selectors, and AI commands

docs/            # Bilingual Sphinx documentation (English canonical, Japanese via gettext)
install_scripts/ # Builds of GROMACS, PLUMED, and related tools (used by md-install)
```

### Subcommand pattern

Each command module under `src/mdtbx/build/`, `src/mdtbx/trajectory/`,
`src/mdtbx/analysis/`, `src/mdtbx/cv/`, or `src/mdtbx/utils/` implements these
two functions:

```python
def add_subcmd(subparsers):
    # Define the argparse subcommand and its arguments

def run(args):
    # Implement the command
```

At startup, `cli.py` scans the category packages
(`utils`/`build`/`trajectory`/`analysis`/`cv`) and **automatically registers**
modules that expose `add_subcmd`. Adding a command only requires placing its
module in the correct directory; `cli.py` does not need to change. Libraries
and helpers without `add_subcmd` are skipped. When a subcommand name is given
on the command line, only that module is imported to keep startup fast;
`--help` without a subcommand imports everything.

Import shared helpers and parsers through `..utils`:

```python
from ..utils.atom_selection_parser import AtomSelector
from ..utils.parse_top import GromacsTopologyParser
from ..utils.proc import run_cmd                 # Run subprocesses and log success
from ..utils.tleap import run_tleap              # Write tleap.in, run tleap, and clean up
from ..utils.gmx import gmx_index_args, to_gmx_index, gmx_tempfile
from ..utils.pymol_session import pymol_session  # Reinitialize PyMOL and load a structure
from ..utils.common_args import add_topology_arg, add_trajectory_arg, add_output_arg
```

### Configuration (`src/mdtbx/config.py`)

- `MAXWARN`: maximum number of warnings accepted by `grompp`
- `GAUSSIAN_CMD`, `STRUCTURE_OPTIMIZATION`, and
  `SINGLE_POINT_CALCULATION`: Gaussian settings
- Density and molecular-volume constants for TIP3P, TIP4P, TIP5P, and OPC water
  models
- Importing `mdtbx` is side-effect free. The CLI entry point explicitly calls
  `prepare_runtime()` to expose `.pixi/envs/default/bin`; PyMOL plugin loading
  remains isolated in the separate `pymol-plugins` distribution.

## GROMACS: two installations, two roles

| installation      | role                                   |
| ----------------- | -------------------------------------- |
| `pixi run gmx`    | preprocessing and analysis             |
| installer GROMACS | production `mdrun` with GPU and PLUMED |

The conda-forge build reports `GPU support: OpenCL` and does not detect NVIDIA
GPUs, so `pixi run gmx mdrun -nb gpu` fails with "no GPU is detected". This is
expected: production MD is not meant to run through the pixi GROMACS.

The CLI entry point prepends the project pixi `bin` to `PATH` when running from
a source checkout, so a bare `gmx` inside mdtbx resolves to the pixi build.
Point subcommands that launch `mdrun` at the intended binary explicitly:

```bash
mdtbx run_fep          --gmx $TOOLS/gromacs/2025.1/gromacs-2025.1/bin/gmx ...
mdtbx run_abfe         --gmx $TOOLS/gromacs/2025.1/gromacs-2025.1/bin/gmx ...
mdtbx analyze_fep_rest --gmx $TOOLS/gromacs/2022.5-mpi-plumed/gromacs-2022.5/bin/gmx_mpi ...
mdtbx opt_perf --mdrun-command "$TOOLS/gromacs/2025.1/gromacs-2025.1/bin/gmx mdrun -deffnm prd"
```

## Environment management

- Package management: `pixi` with both conda and pip dependencies
- Python version: fixed at 3.10
- Reproducibility: maintained through `pixi.lock`
- Container support: build with `Dockerfile`
