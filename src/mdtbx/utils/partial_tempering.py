import argparse
import re
from pathlib import Path

from ..logger import generate_logger
from .atom_selection_parser import AtomSelector
from .parse_top import GromacsTopologyParser

LOGGER = generate_logger(__name__)


def add_subcmd(subparsers):
    """
    mdtbx partial_tempering -s $SELECTION_TEMPERING -p rep${rep}/gmx_pre.top -o rep${rep}/gmx_pre2.top
    """
    parser = subparsers.add_parser(
        "partial_tempering",
        help="Add _ to selected atom groups in gromacs topology file",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "-p", "--topology", type=str, required=True, help="GROMACS topology file (.top)"
    )
    parser.add_argument(
        "-s",
        "--selection",
        type=str,
        required=True,
        help="Selection (Custom atom selection language)",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=str,
        default="output.top",
        help="Output topology file (.top)",
    )
    parser.add_argument(
        "--require-update",
        action="store_true",
        help="Fail unless at least one selected atom type is newly marked",
    )

    parser.set_defaults(func=run)


def _conditional_lines(lines: list[str]) -> set[int]:
    """Return the indices of the lines inside #ifdef or #ifndef blocks."""
    depth = 0
    inside = set()
    for index, line in enumerate(lines):
        directive = line.split(maxsplit=1)[:1]
        if directive in (["#ifdef"], ["#ifndef"], ["#if"]):
            depth += 1
        elif directive == ["#endif"]:
            depth -= 1
        elif depth:
            inside.add(index)
    return inside


def run(args):
    selector = AtomSelector(args.selection)
    parser = GromacsTopologyParser(args.topology)

    all_moleculetypes = parser.get_all_moleculetypes()
    partial = [
        name
        for name in all_moleculetypes
        if not parser.moleculetype_dict[name].complete
    ]
    if partial:
        raise ValueError(
            f"Atoms of {', '.join(partial)} come from an include, so a selection "
            "cannot reach them. Preprocess the topology with gmx grompp -pp"
        )
    if parser.external_moleculetypes:
        LOGGER.warning(
            "Molecules defined in included files are not selected: %s",
            ", ".join(parser.external_moleculetypes),
        )
    selected_atoms: list[dict[str, str | int]] = []

    for moleculetype in all_moleculetypes:
        atoms = parser.get_atoms_in(moleculetype)
        for atom in atoms:
            if selector.eval(atom):
                selected_atoms.append(atom)

    topology_path = Path(args.topology)
    output_path = Path(args.output)
    with topology_path.open() as f:
        lines = f.readlines()

    conditional = _conditional_lines(lines)
    conditional_atoms = sum(
        atom["linenumber"] in conditional for atom in selected_atoms
    )
    if conditional_atoms:
        raise ValueError(
            f"{conditional_atoms} selected atoms are inside #ifdef blocks, so the "
            "atoms in use depend on the MDP define. Preprocess the topology with "
            "gmx grompp -pp and use that file"
        )

    updated_count = 0
    expected_updates = 0
    for atom in selected_atoms:
        atom_type = atom["atom_type"]
        if not isinstance(atom_type, str) or atom_type.endswith("_"):
            continue
        expected_updates += 1
        pattern = rf"^(\s*(?:\S+\s+){{1}}){re.escape(atom_type)}(?=\s|$)"
        replacement = rf"\g<1>{atom_type}_"
        atom_linenumber = atom["linenumber"]
        if not isinstance(atom_linenumber, int):
            raise TypeError("Atom line number must be an integer")
        lines[atom_linenumber], replacements = re.subn(
            pattern, replacement, lines[atom_linenumber], count=1
        )
        updated_count += replacements

    if updated_count != expected_updates:
        raise RuntimeError(
            f"Updated {updated_count} atom lines; expected {expected_updates}"
        )
    if getattr(args, "require_update", False) and updated_count == 0:
        raise ValueError(
            f"Selection produced no new atom-type updates: {args.selection}"
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w") as f:
        f.writelines(lines)

    LOGGER.info("Updated %d selected atoms in %s", updated_count, output_path)
    return {
        "outputs": [str(output_path)],
        "updated_atoms": updated_count,
        "unselectable_moleculetypes": parser.external_moleculetypes,
    }
