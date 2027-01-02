import argparse
import json
import os
import shlex
import subprocess
import sys
from pathlib import Path

from ..logger import generate_logger
from .analysis_history import record_analysis
from .proc import run_cmd

LOGGER = generate_logger(__name__)


def add_subcmd(subparsers):
    """Register the project-environment command runner."""
    parser = subparsers.add_parser(
        "cmd",
        help="Run a command within the mdtbx project environment.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--record-analysis",
        metavar="FILE",
        help="Append GROMACS transformation inputs, selections and output hashes",
    )
    parser.add_argument(
        "command",
        nargs=argparse.REMAINDER,
        help="The command and its arguments to execute.",
    )
    parser.set_defaults(func=run, json_result=False, framed_log=False)


def _packing_logs(command):
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    parser.add_argument("--packlog", default="packmol")
    parser.add_argument("--log", default="packmol-memgen.log")
    parser.add_argument("--json")
    options, _ = parser.parse_known_args(command[1:])
    if options.json:
        config = json.loads(Path(options.json).read_text())
        if not isinstance(config, dict):
            raise ValueError("Packmol-Memgen expects a JSON object")
        # Memgen loads JSON over fresh defaults, discarding other CLI options.
        options = parser.parse_args([])
        for name in ("log", "packlog"):
            if name in config:
                if not isinstance(config[name], str):
                    raise ValueError(f"Packmol-Memgen {name} must be a string")
                setattr(options, name, config[name])
    paths = (Path(options.log), Path(options.packlog + ".log"))
    return [(path, path.stat() if path.is_file() else None) for path in paths]


def _packing_problem(logs):
    reused = False
    for index, (path, before) in enumerate(logs):
        if not path.is_file():
            if reused:
                LOGGER.warning("Cannot verify reused packing without %s", path)
            continue
        after = path.stat()
        if (
            not reused
            and before
            and before.st_ino == after.st_ino
            and before.st_mtime_ns == after.st_mtime_ns
            and before.st_size == after.st_size
        ):
            continue
        with path.open("rb") as stream:
            # Memgen appends to its log even when it reuses an earlier packing.
            if (
                index == 0
                and before
                and before.st_ino == after.st_ino
                and before.st_size <= after.st_size
            ):
                stream.seek(before.st_size)
            for line in stream:
                if index == 0 and b"Skipping PACKMOL" in line:
                    reused = True
                if any(
                    message in line
                    for message in (
                        b"ENDED WITHOUT PERFECT PACKING",
                        b"Lipid piercing finder failed",
                        b"Lipid piercing removal failed",
                    )
                ):
                    return f"Inspect {path}: {line.decode(errors='replace').strip()}"
    return None


def run(args):
    if not args.command:
        raise ValueError("No command provided to run")

    package = Path(__file__).resolve().parents[1]
    command = list(args.command)
    packing_logs = []
    if command[0] == "packmol-memgen":
        if not {"-h", "--help"} & set(command):
            packing_logs = _packing_logs(command)
        amberhome = os.environ.get("AMBERHOME")
        amber_packmol = Path(amberhome, "bin", "packmol") if amberhome else None
        if (
            "--packmol" not in command
            and amber_packmol is not None
            and amber_packmol.is_file()
            and os.access(amber_packmol, os.X_OK)
        ):
            command.extend(["--packmol", str(amber_packmol)])

    project_root = package.parent.parent
    if package.parent.name == "src" and (project_root / "pyproject.toml").is_file():
        command = ["pixi", "run", "--manifest-path", str(project_root), *command]
    else:
        if command[0] in {"python", "python3"}:
            command[0] = sys.executable
        LOGGER.info("Using the installed mdtbx environment")
    command_str = shlex.join(command)

    LOGGER.info(f"Executing command: {command_str}")
    try:
        with record_analysis(
            getattr(args, "record_analysis", None), args.command
        ) as options:
            run_cmd(command, **options)
        if problem := _packing_problem(packing_logs):
            raise RuntimeError(problem)
        LOGGER.info("Command finished successfully.")
    except subprocess.CalledProcessError as error:
        if problem := _packing_problem(packing_logs):
            LOGGER.error(problem)
        LOGGER.error(f"Command failed with exit code {error.returncode}.")
        sys.exit(error.returncode)
