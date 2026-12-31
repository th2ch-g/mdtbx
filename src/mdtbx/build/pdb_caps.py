from pathlib import Path


def normalize_methyl_hydrogen_names(line: str) -> str:
    """Normalize PyMOL methyl hydrogen names to AMBER-style PDB names."""
    for index in range(1, 4):
        replacement = f" H{index} "
        line = line.replace(f"{index}HH3", replacement, 1)
        line = line.replace(f"HH3{index}", replacement, 1)
    return line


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
