import argparse

from pymol import cmd, editor

from ..logger import generate_logger
from ..utils.pymol_session import pymol_session
from .pdb_caps import repair_caps

LOGGER = generate_logger(__name__)


def add_subcmd(subparsers):
    parser = subparsers.add_parser(
        "addnme",
        help="Add NME to protein",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "-s",
        "--structure",
        required=True,
        type=str,
        help="Structure file (can be parsed in PyMOL)",
    )
    parser.add_argument(
        "-o", "--output_prefix", default="out_nme", type=str, help="Output file prefix"
    )

    parser.set_defaults(func=run)


def run(args):
    output = f"{args.output_prefix}.pdb"
    with pymol_session(cmd, args.structure):
        cmd.select("oxts", "name OXT")
        cmd.remove("oxts")
        LOGGER.info("OXTs removed")
        for chain in cmd.get_chains("target and polymer.protein"):
            residues = "polymer.protein"
            if chain:
                residues += f" and chain {chain}"
            selection = f"last (target and {residues} and name C)"
            if cmd.count_atoms(selection) != 1:
                raise ValueError(f"No C-terminal carbon in chain '{chain}'")
            # Builders may leave a hydrogen where the cap has to bond.
            cmd.remove(f"hydro and (neighbor ({selection}))")
            editor.attach_amino_acid(selection, "nme")
            LOGGER.info(f"NME added to chain '{chain}'")
        cmd.set("retain_order", 0)
        cmd.sort()
        cmd.save(output)
    repair_caps(output)
    return {"outputs": [output]}
