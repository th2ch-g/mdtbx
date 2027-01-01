import argparse
import shlex
import shutil
import subprocess
from pathlib import Path

from ..logger import generate_logger
from .fep import (
    load_fep_manifest,
    record_window,
    require_correct_lj_pme,
    verify_fep_window,
    verify_plumed,
    verify_window_record,
)
from .proc import run_cmd

LOGGER = generate_logger(__name__)


def add_subcmd(subparsers):
    parser = subparsers.add_parser(
        "run_fep",
        help="Run prepared GROMACS FEP windows",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--path",
        default="fep",
        type=str,
        help="FEP setup directory or manifest",
    )
    parser.add_argument(
        "--start-window",
        default=0,
        type=int,
        help="First window index",
    )
    parser.add_argument(
        "--end-window",
        type=int,
        help="Last window index, inclusive",
    )
    parser.add_argument(
        "--multidir",
        action="store_true",
        help="Run selected windows in one GROMACS multidir invocation",
    )
    parser.add_argument(
        "--replex",
        default=0,
        type=int,
        help="Replica-exchange interval for multidir runs",
    )
    parser.add_argument(
        "--ntmpi",
        type=int,
        help="MPI rank count for the launcher or thread-MPI mdrun",
    )
    parser.add_argument(
        "--ntomp",
        type=int,
        help="OpenMP thread count per rank",
    )
    parser.add_argument(
        "--maxh",
        type=float,
        help="Maximum run time [hours]",
    )
    parser.add_argument(
        "--nsteps",
        type=int,
        help=(
            "Maximum integration steps for this invocation; when continuing "
            "from a checkpoint these steps are added after the saved step"
        ),
    )
    parser.add_argument(
        "--no-continue",
        action="store_true",
        help="Do not continue from existing checkpoints",
    )
    parser.add_argument(
        "--gmx",
        type=str,
        help="GROMACS executable; FEP/REST defaults to the setup executable",
    )
    parser.add_argument(
        "--mpi-launcher",
        help=(
            "External MPI launcher template, for example "
            "'mpirun -np {ntmpi}' or 'srun --ntasks {ntmpi}'"
        ),
    )
    parser.add_argument(
        "--gpu-offload",
        action="store_true",
        help="Enable the validated single-GPU GROMACS offload preset",
    )
    parser.set_defaults(func=run)


def _selected_windows(base, manifest, start, end):
    windows = manifest["windows"]
    last = len(windows) - 1 if end is None else end
    if start < 0 or last < start or last >= len(windows):
        raise ValueError(
            f"Window range must satisfy 0 <= start <= end < {len(windows)}"
        )
    return [
        (window["index"], (base / window["directory"]).resolve())
        for window in windows[start : last + 1]
    ]


def _runtime_options(args, *, external_mpi=False):
    options = []
    if args.ntmpi is not None:
        if args.ntmpi <= 0:
            raise ValueError("--ntmpi must be positive")
        if not external_mpi:
            options.extend(["-ntmpi", str(args.ntmpi)])
    if args.ntomp is not None:
        if args.ntomp <= 0:
            raise ValueError("--ntomp must be positive")
        options.extend(["-ntomp", str(args.ntomp)])
    if args.maxh is not None:
        if args.maxh <= 0:
            raise ValueError("--maxh must be positive")
        options.extend(["-maxh", str(args.maxh)])
    if args.nsteps is not None:
        if args.nsteps < -2:
            raise ValueError("--nsteps must be -2 or greater")
        options.extend(["-nsteps", str(args.nsteps)])
    if getattr(args, "gpu_offload", False):
        options.extend(
            [
                "-pin",
                "on",
                "-nb",
                "gpu",
                "-pme",
                "gpu",
                "-pmefft",
                "gpu",
                "-bonded",
                "gpu",
                "-update",
                "cpu",
            ]
        )
    return options


def _mpi_prefix(args, *, is_fep_rest, window_count, multidir):
    template = getattr(args, "mpi_launcher", None)
    # GROMACS supports -multidir only with an external MPI library.
    if template is None and not is_fep_rest and not multidir:
        return []
    if template is None:
        template = "mpirun -np {ntmpi}"
    ranks = args.ntmpi
    if ranks is None:
        ranks = window_count if multidir else 1
    if ranks <= 0:
        raise ValueError("--ntmpi must be positive")
    if multidir and (ranks < window_count or ranks % window_count):
        raise ValueError(
            "External MPI rank count must be a positive multiple of the "
            "selected window count"
        )
    try:
        command = template.format(
            ntmpi=ranks,
            ntomp=args.ntomp if args.ntomp is not None else 1,
        )
    except (KeyError, ValueError) as error:
        raise ValueError(f"Invalid --mpi-launcher template: {error}") from error
    prefix = shlex.split(command)
    if not prefix:
        raise ValueError("--mpi-launcher must not be empty")
    if "/" in prefix[0]:
        prefix[0] = str(Path(prefix[0]).expanduser().absolute())
    return prefix


def _check_hrex(args, gmx):
    script = (
        Path(__file__).resolve().parents[1] / "skills/md-install/scripts/check_hrex.sh"
    )
    control = argparse.Namespace(mpi_launcher=args.mpi_launcher, ntmpi=2, ntomp=1)
    launcher = _mpi_prefix(control, is_fep_rest=True, window_count=2, multidir=True)
    run_cmd(["bash", str(script), gmx, *launcher], log="HREX control passed")


def _run_windows(command, selected, manifest, gmx, cwd=None):
    for binary in (command[0], gmx):
        if not shutil.which(binary):
            raise FileNotFoundError(f"Executable not found: {binary}")
    deffnm = manifest["deffnm"]
    stderr = selected[0][1] / f"{deffnm}.mdrun.log"
    continuing = "-cpi" in command
    if continuing:
        for index, directory in selected:
            finished = verify_window_record(
                manifest, directory, index, allow_pending=True
            )
            if not finished and directory != stderr.parent and stderr.exists():
                # A hard kill can interrupt distribution of the previous MPI log.
                target = directory / stderr.name
                if not target.exists() or stderr.read_bytes().startswith(
                    target.read_bytes()
                ):
                    shutil.copyfile(stderr, target)
    records = [directory / f"{deffnm}.run.json" for _, directory in selected]
    if not continuing or not stderr.exists():
        records.append(stderr)
    previous = {p: p.read_bytes() if p.exists() else None for p in records}
    mode = "a" if continuing else "w"
    start = None
    launched = False
    try:
        for index, directory in selected:
            record_window(manifest, directory, index, pending=True)
        with stderr.open(mode) as stream:
            start = stream.tell()
            if start:
                stream.write("\n")
                stream.flush()
            try:
                run_cmd(command, cwd=cwd, stderr=stream)
                launched = True
            except (subprocess.CalledProcessError, KeyboardInterrupt):
                launched = True
                LOGGER.error("See %s for mdrun diagnostics", stderr)
                raise
    except (OSError, ValueError):
        if not launched:
            for path, data in previous.items():
                if data is None:
                    path.unlink(missing_ok=True)
                elif not path.exists() or path.read_bytes() != data:
                    path.write_bytes(data)
            if start and continuing:
                with stderr.open("r+b") as stream:
                    stream.truncate(start)
        raise
    finally:
        if launched:
            for _, directory in selected[1:]:
                with (
                    stderr.open("rb") as source,
                    (directory / stderr.name).open(mode + "b") as target,
                ):
                    source.seek(start)
                    shutil.copyfileobj(source, target)
    for index, directory in selected:
        record_window(manifest, directory, index)
    progress = []
    for index, directory in selected:
        result = verify_fep_window(gmx, directory, deffnm, index)
        progress.append(result)
        LOGGER.info("Finished FEP window %d at step %d", index, result["last_step"])
    return progress


def run(args):
    base, manifest = load_fep_manifest(args.path)
    selected = _selected_windows(
        base,
        manifest,
        args.start_window,
        args.end_window,
    )
    deffnm = manifest["deffnm"]
    is_fep_rest = manifest.get("workflow") == "fep-rest"
    mpi_prefix = _mpi_prefix(
        args,
        is_fep_rest=is_fep_rest,
        window_count=len(selected),
        multidir=args.multidir,
    )
    runtime_options = _runtime_options(args, external_mpi=bool(mpi_prefix))
    gmx = args.gmx or manifest.get("gmx_executable", "gmx")

    if "/" in gmx:
        gmx = str(Path(gmx).expanduser().resolve())
    for index, directory in selected:
        tpr = directory / f"{deffnm}.tpr"
        if not tpr.is_file():
            raise FileNotFoundError(f"TPR for window {index} not found: {tpr}")

    mdps = [directory / f"{deffnm}.mdp" for _index, directory in selected]
    require_correct_lj_pme(
        gmx,
        [path.read_text() for path in mdps if path.is_file()],
        lj_pme=manifest.get("lj_pme"),
    )

    if args.replex < 0:
        raise ValueError("--replex must be non-negative")
    if args.replex and not args.multidir:
        raise ValueError("--replex requires --multidir")
    if is_fep_rest and not args.multidir:
        raise ValueError("FEP/REST must be run with --multidir")
    if is_fep_rest and not args.replex:
        raise ValueError("FEP/REST requires a positive --replex interval")

    if args.multidir:
        checkpoints = [
            (directory / f"{deffnm}.cpt").is_file() for _index, directory in selected
        ]
        if not args.no_continue and any(checkpoints) and not all(checkpoints):
            raise ValueError(
                "All selected windows must have checkpoints for multidir continuation"
            )
        command = [
            *mpi_prefix,
            gmx,
            "mdrun",
            "-multidir",
            *[str(directory) for _index, directory in selected],
            "-s",
            f"{deffnm}.tpr",
            "-deffnm",
            deffnm,
            *runtime_options,
        ]
        if not args.no_continue and all(checkpoints):
            command.extend(["-cpi", f"{deffnm}.cpt"])
        if args.replex:
            command.extend(["-replex", str(args.replex)])
        if is_fep_rest:
            plumed_file = verify_plumed(base, manifest)
            _check_hrex(args, gmx)
            command.extend(["-plumed", str(plumed_file), "-hrex", "-dlb", "no"])
        progress = _run_windows(command, selected, manifest, gmx)
        return {
            "windows": [index for index, _directory in selected],
            "progress": progress,
        }

    progress = []
    for index, directory in selected:
        command = [
            *mpi_prefix,
            gmx,
            "mdrun",
            "-s",
            f"{deffnm}.tpr",
            "-deffnm",
            deffnm,
            *runtime_options,
        ]
        checkpoint = directory / f"{deffnm}.cpt"
        if not args.no_continue and checkpoint.is_file():
            command.extend(["-cpi", checkpoint.name])
        progress.extend(
            _run_windows(command, [(index, directory)], manifest, gmx, directory)
        )
    return {"windows": [index for index, _directory in selected], "progress": progress}
