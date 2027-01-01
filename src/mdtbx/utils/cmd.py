import argparse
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


def run(args):
    if not args.command:
        raise ValueError("No command provided to run")

    package = Path(__file__).resolve().parents[1]
    command = list(args.command)
    run_options = {}
    if command[0] == "packmol-memgen":
        compat_dir = Path(__file__).resolve().parents[1] / "_compat" / "packmol_memgen"
        env = os.environ.copy()
        current_pythonpath = env.get("PYTHONPATH")
        pythonpath_parts = [str(compat_dir)]
        if current_pythonpath:
            pythonpath_parts.append(current_pythonpath)
        env["PYTHONPATH"] = os.pathsep.join(pythonpath_parts)
        run_options["env"] = env
        amberhome = env.get("AMBERHOME")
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
            run_cmd(command, **run_options, **options)
        LOGGER.info("Command finished successfully.")
    except subprocess.CalledProcessError as error:
        LOGGER.error(f"Command failed with exit code {error.returncode}.")
        sys.exit(error.returncode)
