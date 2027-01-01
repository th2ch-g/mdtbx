import argparse
from pathlib import Path

from ..logger import generate_logger
from ..utils.amber import split_frcmod
from ..utils.proc import run_cmd
from .esp import add_qm_args, antechamber_format, calculate_esp

LOGGER = generate_logger(__name__)


def add_subcmd(subparsers):
    """
    mdtbx gen_modres_resp
    """
    parser = subparsers.add_parser(
        "gen_modres_resp",
        help="Generate modified residue parameters with Gaussian or PySCF",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "-s",
        "--structure",
        required=True,
        type=str,
        help="Compound(Structure) file (.mol or .mol2). ",
    )

    parser.add_argument(
        "-r",
        "--resname",
        default="UNK",
        type=str,
        help="Residue name",
    )

    parser.add_argument(
        "--sepbond1",
        type=str,
        nargs=2,
        # default=["N", "C"],
        help="Residue atom and cap atom of the N-terminal bond, e.g. N1 C2",
    )

    parser.add_argument(
        "--sepbond2",
        type=str,
        nargs=2,
        # default=["C", "N"],
        help="Residue atom and cap atom of the C-terminal bond, e.g. C6 N2",
    )

    parser.add_argument(
        "--atomcharge",
        type=str,
        nargs="*",
        default=[],
        # default=["N:-0.4175", "HA:0.2719", "C:0.5973", "O:-0.5679"],
        help="Fixed atom charge",
    )

    parser.add_argument(
        "-m", "--multiplicity", default=1, type=int, help="Multiplicity"
    )

    parser.add_argument("-c", "--charge", default=0, type=int, help="Charge")

    add_qm_args(parser)

    parser.set_defaults(func=run)


def _finish_main_chain(text, tail):
    """Put the tail carbon and its branch last and mark it as main chain.

    tleap attaches side atoms to the preceding main-chain atom, so the residue
    connects correctly only when nothing follows the tail branch.
    """
    lines = text.splitlines()
    start = next(i for i, line in enumerate(lines) if line.split()[1:2] == ["DUMM"])
    stop = next(i for i in range(start, len(lines)) if not lines[i].strip())
    rows = [line.split() for line in lines[start:stop]]
    branch = {row[0] for row in rows if row[1] == tail}
    if len(branch) != 1:
        raise ValueError(f"Tail atom {tail} not found in the prep file")
    for row in rows:
        if row[4] in branch:
            branch.add(row[0])
    ordered = [row for row in rows if row[0] not in branch]
    ordered += [row for row in rows if row[0] in branch]
    numbers = {row[0]: index for index, row in enumerate(ordered, start=1)}
    output = []
    for row in ordered:
        _number, name, atom_type, tree, *references = row[:7]
        parents = [int(numbers.get(value, value)) for value in references]
        distance, angle, dihedral, charge = (float(value) for value in row[7:11])
        output.append(
            f"{numbers[row[0]]:4d}  {name:<4s}  {atom_type:<4s}  "
            f"{'M' if name == tail else tree}"
            f"{parents[0]:5d}{parents[1]:4d}{parents[2]:4d}"
            f"{distance:10.3f}{angle:10.3f}{dihedral:10.3f}{charge:10.6f}"
        )
    return "\n".join([*lines[:start], *output, *lines[stop:]]) + "\n"


def run(args):
    # ref: https://qiita.com/tacoma/items/02474d9aaa99b903e4ee
    # hint: Check Structure as PDB before running. You can check by antechamber or obabel
    # hint: Need cap atom for specifying SEP_BOND

    atom_charges = []
    for atom_charge in args.atomcharge:
        atom_name, separator, charge = atom_charge.partition(":")
        if not separator or not atom_name or not charge:
            raise ValueError("--atomcharge values must use ATOM:CHARGE format")
        atom_charges.append(f"ATOM_CHARGE {atom_name} {charge}")

    esp = calculate_esp(args, optimize=False)

    cmd = [
        "antechamber",
        "-fi",
        antechamber_format(args.structure),
        "-i",
        args.structure,
        "-fo",
        "ac",
        "-o",
        f"{args.resname}.ac",
        "-pf",
        "y",
        "-rn",
        args.resname,
        "-at",
        "amber",
        "-s",
        "2",
        "-nc",
        str(args.charge),
        "-m",
        str(args.multiplicity),
    ]
    run_cmd(cmd, log=f"{args.resname}.ac generated")

    atom_charges = "\n".join(atom_charges)
    if args.sepbond1 is not None:
        sep_bond1 = f"SEP_BOND {args.sepbond1[0]} {args.sepbond1[1]}"
    else:
        sep_bond1 = ""

    if args.sepbond2 is not None:
        sep_bond2 = f"SEP_BOND {args.sepbond2[0]} {args.sepbond2[1]}"
    else:
        sep_bond2 = ""

    content = f"""
INPUT_FILE {args.resname}.ac
CONF_NUM 1
ESP_FILE {esp}
{sep_bond1}
{sep_bond2}
{atom_charges}
NET_CHARGE {args.charge}
PREP_FILE: {args.resname}.prep
RESIDUE_FILE_NAME: {args.resname}.res
RESIDUE_SYMBOL: {args.resname}
    """

    with open(f"{args.resname}.in", "w") as f:
        f.write(content)

    cmd = ["residuegen", f"{args.resname}.in"]
    run_cmd(cmd, log=f"{args.resname}.prep generated")
    if args.sepbond2 is not None:
        prep = Path(f"{args.resname}.prep")
        prep.write_text(_finish_main_chain(prep.read_text(), args.sepbond2[0]))

    cmd = [
        "parmchk2",
        "-i",
        f"{args.resname}.prep",
        "-f",
        "prepi",
        "-o",
        f"{args.resname}_parm10.frcmod",
        "-s",
        "parm10",
    ]
    run_cmd(cmd, log=f"{args.resname}_parm10.frcmod generated")

    cmd = [
        "parmchk2",
        "-i",
        f"{args.resname}.prep",
        "-f",
        "prepi",
        "-o",
        f"{args.resname}_gaff2.frcmod",
        "-s",
        "gaff2",
    ]
    run_cmd(cmd, log=f"{args.resname}_gaff2.frcmod generated")

    terms = split_frcmod(
        f"{args.resname}_parm10.frcmod", f"{args.resname}_gaff2.frcmod"
    )
    if terms["missing"]:
        LOGGER.warning(
            "No parameter in parm10 or GAFF2: %s", ", ".join(terms["missing"])
        )
    if terms["default"]:
        LOGGER.warning("Generic default parameters: %s", ", ".join(terms["default"]))

    return {
        "outputs": [
            f"{args.resname}.prep",
            f"{args.resname}_parm10.frcmod",
            f"{args.resname}_gaff2.frcmod",
        ],
        "qm": args.qm,
        "charge_e": args.charge,
        "missing_parameters": terms["missing"],
        "default_parameters": terms["default"],
    }
