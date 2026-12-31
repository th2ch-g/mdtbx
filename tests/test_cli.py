"""
CLI subcommand registration tests

Confirms that every subcommand registers with argparse. No external tool
(PyMOL, Gromacs, ...) is invoked.
"""

import subprocess
import sys

import pytest


def _registered_commands():
    from argparse import _SubParsersAction

    from mdtbx.cli import create_parser

    parser = create_parser()
    action = next(a for a in parser._actions if isinstance(a, _SubParsersAction))
    return sorted(action.choices)


def test_cli_importable():
    """The cli module imports without error"""
    from mdtbx.cli import cli, create_parser

    assert callable(cli)
    assert callable(create_parser)


def test_mdtraj_pkg_resources_warning_is_hidden():
    result = subprocess.run(
        [sys.executable, "-m", "mdtbx", "pca", "--help"],
        check=True,
        capture_output=True,
        text=True,
    )

    assert "pkg_resources is deprecated as an API" not in result.stderr


def test_all_subcommands_registered():
    """
    Every subcommand is registered with argparse and its --help works
    (exiting with SystemExit(0))
    """
    from mdtbx.cli import cli

    with pytest.raises(SystemExit) as exc_info:
        # --help raises SystemExit(0)
        import sys

        sys.argv = ["mdtbx", "--help"]
        cli()
    assert exc_info.value.code == 0


@pytest.mark.parametrize("subcmd", _registered_commands())
def test_subcommand_help(subcmd):
    """--help of each subcommand exits successfully"""
    import sys

    from mdtbx.cli import cli

    sys.argv = ["mdtbx", subcmd, "--help"]
    with pytest.raises(SystemExit) as exc_info:
        cli()
    assert exc_info.value.code == 0
