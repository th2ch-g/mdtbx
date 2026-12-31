import argparse
from pathlib import Path

from ..config import GAUSSIAN_CMD, SINGLE_POINT_CALCULATION, STRUCTURE_OPTIMIZATION
from ..logger import generate_logger
from ..utils.amber import normalize_mol2_charges
from ..utils.proc import run_cmd
from ..utils.tleap import run_tleap
from .gaussian import (
    configure_gaussian_input,
    convert_to_gaussian_input,
    run_gaussian,
)

LOGGER = generate_logger(__name__)


def add_subcmd(subparsers):
    """
    mdtbx gen_resp -s structure.mol -m multiplicity -c charge
    """
    parser = subparsers.add_parser(
        "gen_resp",
        help="Generate RESP charges for Ligand with Gaussian",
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

    parser.add_argument(
        "--memory", default="60", type=int, help="Memory(GB) for Gaussian"
    )

    parser.add_argument(
        "--threads", default=16, type=int, help="Number of threads for Gaussian"
    )

    parser.add_argument(
        "--no-opt", action="store_true", help="Do not optimize structure"
    )

    parser.set_defaults(func=run)


def run(args):
    filetype = Path(args.structure).suffix[1:]
    if not args.no_opt:
        convert_to_gaussian_input(
            args.structure,
            filetype,
            "structure_optimization.gjf",
        )
        configure_gaussian_input(
            "structure_optimization.gjf",
            checkpoint="structure_optimization.chk",
            memory_gb=args.memory,
            threads=args.threads,
            route=STRUCTURE_OPTIMIZATION,
            charge=args.charge,
            multiplicity=args.multiplicity,
        )
        run_gaussian(
            GAUSSIAN_CMD,
            "structure_optimization.gjf",
            "structure_optimization.log",
        )
        LOGGER.info("structure_optimization.log generated")

        convert_to_gaussian_input(
            "structure_optimization.log",
            "gout",
            "single_point_calculation.gjf",
        )

    else:
        convert_to_gaussian_input(
            args.structure,
            filetype,
            "single_point_calculation.gjf",
        )

    configure_gaussian_input(
        "single_point_calculation.gjf",
        checkpoint="single_point_calculation.chk",
        memory_gb=args.memory,
        threads=args.threads,
        route=SINGLE_POINT_CALCULATION,
        charge=args.charge,
        multiplicity=args.multiplicity,
    )
    run_gaussian(
        GAUSSIAN_CMD,
        "single_point_calculation.gjf",
        "single_point_calculation.log",
    )
    LOGGER.info("single_point_calculation.log generated")

    cmd = [
        "antechamber",
        "-i",
        "single_point_calculation.log",
        "-fi",
        "gout",
        "-o",
        f"{args.resname}.mol2",
        "-fo",
        "mol2",
        "-c",
        "resp",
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
    ]
    run_cmd(cmd, log=f"{args.resname}.mol2 generated")
    residual = normalize_mol2_charges(f"{args.resname}.mol2", args.charge)

    for path in ("QOUT", "esout", "punch", "qout"):
        Path(path).unlink(missing_ok=True)
    LOGGER.info("QOUT esout punch qout removed")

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
        "charge_e": args.charge,
        "charge_residual_spread_e": residual,
    }
