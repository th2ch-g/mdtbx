import argparse
import math

from pymol import cmd

from ..config import SYSTEM_NAME
from ..logger import generate_logger
from ..utils.pymol_session import pymol_session
from .pdb_caps import repair_caps

LOGGER = generate_logger(__name__)


def _tleap_residue_numbers(
    atom_records: list[tuple[int, str, str, str]],
) -> dict[int, int]:
    """Map PyMOL atom indices to tleap's sequential residue numbers."""
    mapping: dict[int, int] = {}
    previous_key: tuple[str, str, str] | None = None
    residue_number = 0
    for atom_index, segi, chain, resi in sorted(atom_records):
        key = (segi, chain, resi)
        if key != previous_key:
            residue_number += 1
            previous_key = key
        mapping[atom_index] = residue_number
    return mapping


def add_subcmd(subparsers):
    """
    mdtbx find_bond -s structure -s1 selection -s2 selection -c cutoff -o output
    """
    parser = subparsers.add_parser(
        "find_bond",
        help="Find bond (e.g. CYS-CYS)",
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
        "-s1",
        "--selection1",
        type=str,
        default="resn CYS and name SG",
        help="Selection 1 (can be parsed in PyMOL)",
    )

    parser.add_argument(
        "-s2",
        "--selection2",
        default="resn CYS and name SG",
        type=str,
        help="Selection 2 (can be parsed in PyMOL)",
    )

    parser.add_argument(
        "-c",
        "--cutoff",
        default=3.0,
        type=float,
        help="Cutoff distance [angstrom]",
    )

    parser.add_argument(
        "-o",
        "--output",
        type=str,
        help="Output file name",
    )

    parser.add_argument(
        "-op",
        "--output-pdb",
        type=str,
        help="Output PDB file with CYS renamed to CYX for SS-bonded residues",
    )

    parser.set_defaults(func=run)


def _select_bonds(pairs, atoms):
    """Pair atoms from the shortest distance, using every residue atom once.

    ``atoms`` maps a PyMOL index to its tleap residue, residue name, atom name,
    and coordinates. Alternate locations of one atom count as the same atom.
    """
    candidates = []
    for first, second in pairs:
        a, b = sorted((first[1], second[1]))
        if atoms[a]["residue"] == atoms[b]["residue"]:
            continue
        candidates.append((math.dist(atoms[a]["xyz"], atoms[b]["xyz"]), a, b))
    used = set()
    bonds = []
    for _distance, a, b in sorted(candidates):
        keys = {(atoms[index]["residue"], atoms[index]["name"]) for index in (a, b)}
        if used & keys:
            continue
        used |= keys
        bonds.append((a, b))
    return sorted(bonds)


def _is_cysteine_sulfur(atom):
    return atom["resn"] in {"CYS", "CYX"} and atom["name"] == "SG"


def run(args):
    with pymol_session(cmd, args.structure):
        records = []
        cmd.iterate_state(
            1,
            "target",
            "records.append((index, segi, chain, resi, resn, name, (x, y, z)))",
            space={"records": records},
        )
        residues = _tleap_residue_numbers([record[:4] for record in records])
        atoms = {
            index: {"residue": residues[index], "resn": resn, "name": name, "xyz": xyz}
            for index, _segi, _chain, _resi, resn, name, xyz in records
        }
        pairs = cmd.find_pairs(args.selection1, args.selection2, cutoff=args.cutoff)
        bonds = _select_bonds(pairs, atoms)
        bonds_str = "\n".join(
            "bond "
            + " ".join(
                f"{SYSTEM_NAME}.{atoms[index]['residue']}.{atoms[index]['name']}"
                for index in bond
            )
            for bond in bonds
        )

        if args.output is not None:
            with open(args.output, "w") as f:
                f.write(bonds_str)
            LOGGER.info(f"{args.output} generated")
        elif bonds:
            LOGGER.info(f"{len(bonds)} bonds found")
            print(bonds_str)
        else:
            LOGGER.info("No bond found")

        disulfides = [
            bond
            for bond in bonds
            if all(_is_cysteine_sulfur(atoms[index]) for index in bond)
        ]
        if args.output_pdb is not None:
            # Select by atom index because chains can share residue numbers.
            for index in [index for bond in disulfides for index in bond]:
                cmd.alter(f"byres (target and index {index})", "resn='CYX'")
            cmd.remove("target and resn CYX and name HG+HG1")
            cmd.save(args.output_pdb, "target")
            repair_caps(args.output_pdb)
            LOGGER.info(f"{args.output_pdb} generated")
        return {
            "outputs": [p for p in (args.output, args.output_pdb) if p is not None],
            "bonds": [[atoms[a]["residue"], atoms[b]["residue"]] for a, b in bonds],
            "disulfides": len(disulfides),
        }
