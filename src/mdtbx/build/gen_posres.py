import argparse
import os
import re
from pathlib import Path

from ..utils.atom_selection_parser import AtomSelector, Protein
from ..utils.parse_top import GromacsTopologyParser
from ..utils.common_args import add_selection_arg, add_topology_arg
from ..logger import generate_logger

LOGGER = generate_logger(__name__)


def _preprocessor_symbol(output_prefix: str) -> str:
    symbol = re.sub(r"[^A-Z0-9_]", "_", Path(output_prefix).name.upper())
    if not symbol or symbol[0].isdigit():
        symbol = f"_{symbol}"
    return symbol


def _check_modified_residues(selector, atoms, molecule):
    residues = {}
    for atom in atoms:
        if not Protein().eval(atom):
            residues.setdefault((atom["resid"], atom["resname"]), []).append(atom)
    for (number, name), group in residues.items():
        if not {"N", "CA", "C", "O"} <= {atom["name"] for atom in group}:
            continue
        if any(
            selector.eval({**atom, "_protein": True}) and not selector.eval(atom)
            for atom in group
        ):
            raise ValueError(
                f"{molecule} residue {number} ({name}) has a peptide backbone but is "
                "outside the protein selection. Include it by residue and atom name "
                f"or explicitly exclude it with 'and not resname {name}'."
            )


def add_subcmd(subparsers):
    """
    mdtbx gen_posres -p topology.top -s "protein and backbone"
    """
    parser = subparsers.add_parser(
        "gen_posres",
        help="Generate POSRES",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    add_topology_arg(parser, help="Topology file (.top)")

    add_selection_arg(
        parser,
        help="Selection for positional restraints. (Custom atom selection language like MDtraj)",
    )

    parser.add_argument(
        "-o",
        "--output_prefix",
        default="posres",
        type=str,
        help="Output file prefix (This also will be constant name)",
    )

    parser.set_defaults(func=run)


def run(args):
    selector = AtomSelector(args.selection)
    parser = GromacsTopologyParser(args.topology)

    with open(args.topology) as f:
        lines = f.readlines()

    topology_path = Path(args.topology).resolve()
    const = _preprocessor_symbol(args.output_prefix)
    force_const = const + "_FC"
    all_moleculetypes = parser.get_all_moleculetypes()
    if re.search(r"\b(protein|backbone|sidechain)\b", args.selection):
        for molecule in all_moleculetypes:
            _check_modified_residues(selector, parser.get_atoms_in(molecule), molecule)
    LOGGER.info(f"all_moleculetypes: {all_moleculetypes}")
    if parser.external_moleculetypes:
        LOGGER.warning(
            "Molecules defined in included files are not selected: %s",
            ", ".join(parser.external_moleculetypes),
        )
    pad_count = 0
    restrained = {}
    outputs = []
    for moleculetypes in all_moleculetypes:
        atoms = parser.get_atoms_in(moleculetypes)
        target_atom_indices = []
        for atom in atoms:
            if selector.eval(atom):
                target_atom_indices.append(atom["index"])

        if len(target_atom_indices) == 0:
            LOGGER.info(f"No target atoms in {moleculetypes}")
            LOGGER.info(f"Skip {moleculetypes}")
            continue

        restrained[moleculetypes] = len(target_atom_indices)
        itp_path = Path(f"{args.output_prefix}_{moleculetypes}.itp")
        outputs.append(str(itp_path))
        itp_path.parent.mkdir(parents=True, exist_ok=True)
        with itp_path.open("w") as f:
            f.write(f"#ifdef {const}\n")
            f.write("[ position_restraints ]\n")
            f.write(f"; {args.selection}\n")
            f.write(";  i funct       fcx        fcy        fcz\n")
            for atom_index in target_atom_indices:
                f.write(f"{atom_index} 1 {force_const} {force_const} {force_const}\n")
            f.write("#endif\n")
        LOGGER.info(f"{itp_path} generated")

        target_insert_linenumber = parser.get_insert_linenumber_in(moleculetypes)
        include_path = os.path.relpath(itp_path.resolve(), topology_path.parent)
        include_directive = f'#include "{Path(include_path).as_posix()}"'
        if not any(line.strip() == include_directive for line in lines):
            lines.insert(
                target_insert_linenumber + 1 + pad_count,
                f"\n{include_directive}\n",
            )
            LOGGER.info(f"{itp_path} inserted")
            pad_count += 1

    if not restrained:
        raise ValueError(f"No atoms selected for restraints: {args.selection}")

    with open(args.topology, "w") as f:
        f.writelines(lines)
    return {
        "outputs": [*outputs, str(args.topology)],
        "define": const,
        "force_constant_define": force_const,
        "restrained_atoms_per_moleculetype": restrained,
        "unselectable_moleculetypes": parser.external_moleculetypes,
    }
