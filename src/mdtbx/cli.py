"""Command-line entry point."""

import argparse
import contextlib
import importlib
import json
import os
import pkgutil
import subprocess
import socket
import sys
import time
import warnings
from importlib import metadata
from pathlib import Path

from . import analysis, build, cv, trajectory, utils
from .logger import generate_logger, print_panel
from .utils.gmx_log import IncompleteRunError

LOGGER = generate_logger(__name__)

# Category packages scanned for subcommand modules. Each subcommand module
# exposes add_subcmd(subparsers); library modules without it are skipped.
_SUBCOMMAND_PACKAGES = (utils, build, trajectory, analysis, cv)


def get_version():
    try:
        return metadata.version("mdtbx")
    except metadata.PackageNotFoundError:
        return "unknown"


def _module_for_command(name: str) -> str | None:
    """Resolve conventional command modules without importing unrelated code."""
    for package in _SUBCOMMAND_PACKAGES:
        if (Path(next(iter(package.__path__))) / f"{name}.py").is_file():
            return f"{package.__name__}.{name}"
    return None


def _register_module(subparsers, module_name: str) -> None:
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message=r"pkg_resources is deprecated as an API\.",
            category=UserWarning,
            module=r"mdtraj\.geometry\.order",
        )
        module = importlib.import_module(module_name)
    add_subcmd = getattr(module, "add_subcmd", None)
    if add_subcmd is None:
        return
    add_subcmd(subparsers)


def _register_subcommands(subparsers, commands: set[str] | None = None) -> None:
    """Import every module under the category packages exposing add_subcmd."""
    if commands is not None:
        modules = {_module_for_command(name) for name in commands}
        if None not in modules:
            for module_name in sorted(modules):
                _register_module(subparsers, module_name)
            return
    for package in _SUBCOMMAND_PACKAGES:
        for info in sorted(
            pkgutil.iter_modules(package.__path__), key=lambda item: item.name
        ):
            _register_module(subparsers, f"{package.__name__}.{info.name}")


def create_parser(commands: set[str] | None = None) -> argparse.ArgumentParser:
    """Create the top-level argument parser with every registered subcommand."""
    parser = argparse.ArgumentParser(description="ToolBox for MD simulation")
    parser.add_argument(
        "-V",
        "--version",
        action="version",
        version=f"%(prog)s {get_version()}",
        help="Print version",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Print one JSON result to stdout; logs stay on stderr",
    )
    parser.add_argument(
        "--debug", action="store_true", help="Show the traceback on failure"
    )
    subparsers = parser.add_subparsers(dest="_command")
    _register_subcommands(subparsers, commands)
    return parser


EXIT_UNEXPECTED = 1
EXIT_INVALID_INPUT = 2
EXIT_EXECUTION_FAILED = 3


def _exit_code(error: Exception) -> int:
    if isinstance(error, subprocess.CalledProcessError | RuntimeError):
        return EXIT_EXECUTION_FAILED
    if isinstance(error, ValueError | KeyError | OSError):
        return EXIT_INVALID_INPUT
    return EXIT_UNEXPECTED


def _describe(error: Exception) -> str:
    if isinstance(error, subprocess.CalledProcessError):
        command = error.cmd if isinstance(error.cmd, str) else " ".join(error.cmd)
        return f"external command failed with exit code {error.returncode}: {command}"
    return str(error) or type(error).__name__


@contextlib.contextmanager
def _stdout_to_stderr():
    """Keep child-process and library output out of the JSON stream."""
    sys.stdout.flush()
    saved = os.dup(1)
    try:
        os.dup2(2, 1)
        with contextlib.redirect_stdout(sys.stderr):
            yield
    finally:
        os.dup2(saved, 1)
        os.close(saved)


def _elapsed(seconds: float) -> str:
    if seconds < 60:
        return f"{seconds:.1f} s"
    minutes, seconds = divmod(round(seconds), 60)
    hours, minutes = divmod(minutes, 60)
    return f"{hours} h {minutes:02d} min" if hours else f"{minutes} min {seconds:02d} s"


def _run_command(args, command: str) -> int:
    if args.json and not getattr(args, "json_result", True):
        raise ValueError(f"{command} does not support --json")
    started = time.monotonic()
    framed = getattr(args, "framed_log", True)
    if framed:
        hidden = {"func", "json", "json_result", "debug", "framed_log", "_command"}
        print_panel(
            f"mdtbx {command}",
            {key: value for key, value in vars(args).items() if key not in hidden},
            style="cyan",
            footer=(
                f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {socket.gethostname()}  "
                f"mdtbx {get_version()}\n{Path.cwd()}"
            ),
        )
    with _stdout_to_stderr() if args.json else contextlib.nullcontext():
        result = args.func(args)
    if framed:
        elapsed = time.monotonic() - started
        print_panel(
            f"✔ {command} finished in {_elapsed(elapsed)}",
            result if isinstance(result, dict) else {},
            style="green",
        )
    if args.json:
        if not isinstance(result, dict):
            raise TypeError(f"{command} returned no result")
        print(json.dumps({"status": "ok", "command": command, **result}, default=str))
    return 0


def cli() -> None:
    selected = next((item for item in sys.argv[1:] if not item.startswith("-")), None)
    parser = create_parser({selected} if selected else None)
    args = parser.parse_args()
    if not hasattr(args, "func"):
        parser.error("a subcommand is required")

    command = args._command
    try:
        _run_command(args, command)
    except Exception as error:
        if args.debug:
            raise
        code = _exit_code(error)
        message = _describe(error)
        LOGGER.error(f"{command}: {message}")
        if code == EXIT_UNEXPECTED:
            LOGGER.error("Unexpected error; rerun with --debug for the traceback")
        if args.json:
            print(
                json.dumps(
                    {
                        "status": "incomplete"
                        if isinstance(error, IncompleteRunError)
                        else "error",
                        "command": command,
                        "type": type(error).__name__,
                        "message": message,
                    }
                )
            )
        raise SystemExit(code) from error
