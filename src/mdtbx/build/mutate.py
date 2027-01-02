import argparse
from pathlib import Path

from pymol import cmd as pymol_cmd

from ..logger import generate_logger
from ..utils.pymol_session import pymol_session

LOGGER = generate_logger(__name__)

ROTAMER_OBJECT = "mutation"  # Created by the PyMOL mutagenesis wizard.

SUPPORTED_MUTANTS = {
    "ALA",
    "ARG",
    "ARGN",
    "ASN",
    "ASP",
    "ASPH",
    "CYS",
    "GLN",
    "GLU",
    "GLUH",
    "GLY",
    "HID",
    "HIE",
    "HIP",
    "ILE",
    "LEU",
    "LYS",
    "LYSN",
    "MET",
    "PHE",
    "PRO",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
}


def add_subcmd(subparsers):
    """
    mdtbx mutate -s input.pdb --selection "chain A and resi 42" --mutant VAL -o mutated.pdb
    """
    parser = subparsers.add_parser(
        "mutate",
        help="Mutate one residue with the PyMOL mutagenesis wizard",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "-s",
        "--structure",
        required=True,
        type=str,
        help="Input structure file (PDB etc.)",
    )
    parser.add_argument(
        "--selection",
        required=True,
        type=str,
        help="PyMOL atom selection for the target residue",
    )
    parser.add_argument(
        "-m",
        "--mutant",
        required=True,
        type=str,
        help="Target residue name (e.g. VAL, HIE, HIP)",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="mutant.pdb",
        type=str,
        help="Output structure file",
    )
    parser.add_argument(
        "--output_prefix",
        type=str,
        help="Deprecated alias for output prefix. Writes <prefix>.pdb",
    )
    parser.add_argument(
        "--rotamer",
        default=None,
        type=int,
        help="Rotamer index (1-based, most probable first). "
        "If omitted, use the rotamer with the least strain",
    )
    parser.add_argument(
        "--hydrogens",
        default="auto",
        choices=["auto", "keep", "none"],
        help="Hydrogen handling mode in the mutagenesis wizard",
    )

    parser.set_defaults(func=run)


def _residues(selection: str) -> set:
    space = {"residues": set()}
    pymol_cmd.iterate(
        selection,
        "residues.add((model, segi, chain, resi, resn))",
        space=space,
    )
    return space["residues"]


def _count_selected_residues(selection_name: str) -> int:
    return len(_residues(f"byres ({selection_name})"))


def run(args):
    mutant = args.mutant.upper()
    if mutant not in SUPPORTED_MUTANTS:
        raise ValueError(f"Unsupported mutant residue: {mutant}")
    if args.rotamer is not None and args.rotamer < 1:
        raise ValueError("--rotamer must be 1 or larger")

    structure_path = Path(args.structure)
    if args.output_prefix is not None:
        output_pdb = Path(f"{args.output_prefix}.pdb")
    else:
        output_pdb = Path(args.output)
    object_name = "target"
    selection_name = "_mutate_input"

    with pymol_session(pymol_cmd, str(structure_path), name=object_name):
        pymol_cmd.select(selection_name, f"({object_name}) and ({args.selection})")

        residue_count = _count_selected_residues(selection_name)
        if residue_count != 1:
            raise ValueError(
                f"Selection must match exactly one residue, but got {residue_count}: {args.selection}"
            )
        partial = pymol_cmd.count_atoms(
            f"byres ({selection_name}) and not ({selection_name})"
        )
        if partial:
            # The wizard replaces the residue the selection touches, so atoms
            # left out of the selection would survive next to the new side chain.
            raise ValueError(
                f"Selection must cover the whole residue, but {partial} of its "
                f"atoms are outside it: {args.selection}"
            )
        before = _residues(object_name)

        pymol_cmd.wizard("mutagenesis")
        wizard = pymol_cmd.get_wizard()
        wizard.set_mode(mutant)
        wizard.set_hyd(args.hydrogens)
        wizard.do_select(selection_name)
        if ROTAMER_OBJECT not in pymol_cmd.get_names():
            raise ValueError(
                f"The residue needs one N, C, and O atom each: {args.selection}"
            )
        rotamers = pymol_cmd.count_states(ROTAMER_OBJECT)
        if args.rotamer is not None:
            if args.rotamer > rotamers:
                raise ValueError(
                    f"--rotamer {args.rotamer} is out of range: "
                    f"{mutant} has {rotamers} rotamers here"
                )
            pymol_cmd.frame(args.rotamer)
        rotamer = pymol_cmd.get_state()
        wizard.apply()
        pymol_cmd.set_wizard()
        remaining = {residue[:4] for residue in _residues(object_name)}
        lost = sorted(residue for residue in before if residue[:4] not in remaining)
        if lost:
            # The wizard deletes an ACE or NME bonded to the target residue.
            names = ", ".join(
                "/".join(str(field) for field in residue[2:] if field)
                for residue in lost
            )
            raise ValueError(
                f"Mutating {args.selection} would remove {names}. Mutate before "
                "adding caps with addace and addnme, or select an uncapped residue"
            )
        pymol_cmd.save(str(output_pdb), object_name)

    LOGGER.info(f"{output_pdb} generated")
    return {
        "outputs": [str(output_pdb)],
        "mutant": mutant,
        "rotamer": rotamer,
        "rotamers_available": rotamers,
    }
