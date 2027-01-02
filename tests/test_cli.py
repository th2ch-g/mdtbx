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


def _run_cli(monkeypatch, capfd, func, *flags, **defaults):
    import argparse

    from mdtbx import cli

    def fake_parser(_commands=None):
        parser = argparse.ArgumentParser()
        parser.add_argument("--json", action="store_true")
        parser.add_argument("--debug", action="store_true")
        subparsers = parser.add_subparsers(dest="_command")
        subparsers.add_parser("fake").set_defaults(func=func, **defaults)
        return parser

    monkeypatch.setattr(cli, "create_parser", fake_parser)
    monkeypatch.setattr(sys, "argv", ["mdtbx", *flags, "fake"])
    code = 0
    try:
        cli.cli()
    except SystemExit as error:
        code = error.code
    return code, capfd.readouterr()


def _raise(error):
    def run(_args):
        raise error

    return run


@pytest.mark.parametrize(
    ("error", "code"),
    [
        (ValueError("bad input"), 2),
        (FileNotFoundError("missing"), 2),
        (subprocess.CalledProcessError(7, ["gmx", "grompp"]), 3),
        (RuntimeError("tleap failed"), 3),
        (AttributeError("bug"), 1),
    ],
)
def test_failures_have_distinct_exit_codes(monkeypatch, capfd, error, code):
    from mdtbx import cli

    messages = []
    monkeypatch.setattr(cli.LOGGER, "error", messages.append)
    actual, captured = _run_cli(monkeypatch, capfd, _raise(error))
    assert actual == code
    assert "Traceback" not in captured.err
    assert messages[0].startswith("fake: ")


def test_debug_keeps_the_original_exception(monkeypatch, capfd):
    with pytest.raises(ValueError, match="bad input"):
        _run_cli(monkeypatch, capfd, _raise(ValueError("bad input")), "--debug")


def test_json_stdout_contains_only_the_result(monkeypatch, capfd):
    import json

    def run(_args):
        print("library output")
        subprocess.run(["echo", "child output"], check=True)
        return {"outputs": ["a.gro"]}

    code, captured = _run_cli(monkeypatch, capfd, run, "--json")
    assert code == 0
    assert json.loads(captured.out) == {
        "status": "ok",
        "command": "fake",
        "outputs": ["a.gro"],
    }
    assert "child output" in captured.err


def test_json_reports_errors(monkeypatch, capfd):
    import json

    code, captured = _run_cli(monkeypatch, capfd, _raise(ValueError("bad")), "--json")
    assert code == 2
    assert json.loads(captured.out)["message"] == "bad"


def test_json_rejects_unsupported_commands_before_running(monkeypatch, capfd):
    code, captured = _run_cli(
        monkeypatch, capfd, _raise(AssertionError), "--json", json_result=False
    )
    assert code == 2
    assert "does not support --json" in captured.out
