import argparse
import shutil
import tempfile
from pathlib import Path

from ..logger import generate_logger
from ..utils.amber import normalize_mol2_charges, replace_mol2_coordinates
from ..utils.proc import run_cmd
from ..utils.tleap import run_tleap
from .esp import add_qm_args, antechamber_format, calculate_esp, read_esp_coordinates

LOGGER = generate_logger(__name__)


def add_subcmd(subparsers):
    """
    mdtbx gen_resp -s structure.mol -m multiplicity -c charge
    """
    parser = subparsers.add_parser(
        "gen_resp",
        help="Generate RESP charges for Ligand with Gaussian or PySCF",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "-s",
        "--structure",
        required=True,
        type=str,
        help="Compound(Structure) file (.mol or .mol2)",
    )

    parser.add_argument(
        "-r",
        "--resname",
        default="UNK",
        type=str,
        help="Residue name",
    )

    parser.add_argument(
        "-m", "--multiplicity", default=1, type=int, help="Multiplicity"
    )

    parser.add_argument("-c", "--charge", default=0, type=int, help="Charge")

    add_qm_args(parser)

    parser.add_argument(
        "--no-opt", action="store_true", help="Do not optimize structure"
    )

    parser.set_defaults(func=run)


def _antechamber(args, source, filetype, output, output_type, *options):
    run_cmd(
        [
            "antechamber",
            "-i",
            str(source),
            "-fi",
            filetype,
            "-o",
            str(output),
            "-fo",
            output_type,
            "-at",
            "gaff2",
            "-nc",
            str(args.charge),
            "-m",
            str(args.multiplicity),
            "-rn",
            args.resname,
            "-pf",
            "y",
            *options,
        ],
        cwd=Path(output).parent,
    )


def _fit_resp(args, esp, output):
    """Run the standard two-stage RESP fit on an ESP file."""
    source = Path(args.structure).resolve()
    with tempfile.TemporaryDirectory(prefix="mdtbx-resp-") as temporary:
        work = Path(temporary)
        typed = work / "typed.mol2"
        _antechamber(args, source, antechamber_format(source), typed, "mol2")
        replace_mol2_coordinates(typed, read_esp_coordinates(esp))
        _antechamber(args, typed, "mol2", work / "typed.ac", "ac")
        # resp truncates long paths and exits with 0 even when it cannot open them.
        shutil.copyfile(esp, work / "molecule.esp")
        previous = None
        for stage in ("resp1", "resp2"):
            run_cmd(
                ["respgen", "-i", "typed.ac", "-o", f"{stage}.in", "-f", stage],
                cwd=work,
            )
            command = ["resp", "-O", "-i", f"{stage}.in", "-o", f"{stage}.out"]
            command += ["-p", f"{stage}.pch", "-e", "molecule.esp"]
            command += ["-t", f"{stage}.chg"]
            if previous is not None:
                command += ["-q", previous]
            run_cmd(command, cwd=work)
            previous = f"{stage}.chg"
            if not (work / previous).is_file():
                raise RuntimeError(f"RESP fitting failed in {stage}")
        _antechamber(
            args,
            typed,
            "mol2",
            work / "fitted.mol2",
            "mol2",
            "-c",
            "rc",
            "-cf",
            previous,
        )
        Path(output).write_text((work / "fitted.mol2").read_text())


def run(args):
    esp = calculate_esp(args, optimize=not args.no_opt)
    _fit_resp(args, esp, f"{args.resname}.mol2")
    LOGGER.info(f"{args.resname}.mol2 generated")
    residual = normalize_mol2_charges(f"{args.resname}.mol2", args.charge)

    cmd = [
        "parmchk2",
        "-i",
        f"{args.resname}.mol2",
        "-f",
        "mol2",
        "-o",
        f"{args.resname}.frcmod",
        "-s",
        "gaff2",
    ]
    run_cmd(cmd, log=f"{args.resname}.frcmod generated")

    # tleap
    cmd_tleap = f"""
source leaprc.gaff2
loadamberparams {args.resname}.frcmod
{args.resname} = loadmol2 {args.resname}.mol2
saveoff {args.resname} {args.resname}.lib
quit
    """
    run_tleap(cmd_tleap)
    LOGGER.info(f"{args.resname}.lib generated")
    return {
        "outputs": [f"{args.resname}.{ext}" for ext in ("mol2", "frcmod", "lib")],
        "qm": args.qm,
        "charge_e": args.charge,
        "charge_residual_spread_e": residual,
    }
