from pathlib import Path

from ..logger import generate_logger

LOGGER = generate_logger(__name__)


def normalize_methyl_hydrogen_names(line: str) -> str:
    """Normalize PyMOL methyl hydrogen names to AMBER-style PDB names."""
    for index in range(1, 4):
        replacement = f" H{index} "
        line = line.replace(f"{index}HH3", replacement, 1)
        line = line.replace(f"HH3{index}", replacement, 1)
    return line


def terminal_atom(cmd, chain: str, name: str, partner: str, pick) -> str:
    """Select the N or C at the chain end that no peptide bond uses.

    PyMOL's first and last follow its internal atom order, which need not be the
    sequence order.
    """
    cap = {"N": "ACE", "C": "NME"}[name]
    residues = f"target and polymer.protein and chain '{chain}'"
    bonded = f"({residues}) and name {name} and neighbor (resn {cap})"
    if cmd.count_atoms(bonded):
        raise ValueError(f"Chain '{chain}' already has {cap}")
    atoms: list[tuple[int, int]] = []
    cmd.iterate(
        f"({residues}) and not resn ACE+NME and name {name} "
        f"and not neighbor (name {partner})",
        "atoms.append((resv, index))",
        space={"atoms": atoms},
    )
    if not atoms:
        raise ValueError(f"No free terminal {name} in chain '{chain}'")
    if len(atoms) > 1:
        LOGGER.warning(
            "Chain '%s' is broken after or before residues %s; only its end is capped",
            chain,
            ", ".join(str(number) for number, _index in sorted(atoms)),
        )
    return f"target and index {pick(atoms)[1]}"


def attach_cap(cmd, editor, atom: str, cap: str) -> None:
    # A named selection keeps pointing at the atom when removal shifts indices.
    cmd.select("cap_site", atom)
    # A protonated terminus has no free valence; tleap rebuilds the amide H.
    cmd.remove("hydro and (neighbor cap_site)")
    editor.attach_amino_acid("cap_site", cap)
    cmd.delete("cap_site")


def repair_caps(path: str | Path) -> None:
    """Give caps Amber atom names and put TER records only between chains."""
    lines = Path(path).read_text().splitlines(keepends=True)

    def cap(index):
        if 0 <= index < len(lines) and lines[index].startswith(("ATOM", "HETATM")):
            name = lines[index][17:20]
            return name if name in {"ACE", "NME"} else None
        return None

    repaired = []
    for index, line in enumerate(lines):
        if line.startswith("TER") and (
            cap(index - 1) is not None or cap(index + 1) == "NME"
        ):
            continue
        name = cap(index)
        if name is not None:
            line = normalize_methyl_hydrogen_names(line)
        if name == "NME":
            line = line.replace("CH3", "C  ", 1)
        repaired.append(line)
        if name == "NME" and (
            cap(index + 1) != "NME" or lines[index + 1][21:27] != line[21:27]
        ):
            repaired.append("TER\n")
    Path(path).write_text("".join(repaired))
