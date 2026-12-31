import re
from dataclasses import dataclass
from pathlib import Path


@dataclass
class MoleculeType:
    name: str
    atoms: list[dict[str, str | int]]
    start_line: int
    end_line: int | None


class GromacsTopologyParser:
    def __init__(self, topology_file: str):
        all_moleculetypes: list[str] = []
        moleculetype_dict: dict[str, MoleculeType] = {}
        current_section: str | None = None
        start_line_section: int | None = None
        current_moleculetype: str | None = None
        last_line = -1
        topology_path = Path(topology_file)

        with topology_path.open() as f:
            for idx, raw_line in enumerate(f):
                last_line = idx
                line = raw_line.partition(";")[0].strip()

                if line == "":
                    continue

                if line.startswith("#"):
                    continue

                if line.startswith("[") and line.endswith("]"):
                    section = line[1:-1].strip().lower()
                    if (
                        section in {"moleculetype", "system", "molecules"}
                        and current_moleculetype is not None
                        and moleculetype_dict[current_moleculetype].end_line is None
                    ):
                        moleculetype_dict[current_moleculetype].end_line = idx - 1
                    if section in {"moleculetype", "system", "molecules"}:
                        current_moleculetype = None
                    if section == "atoms" and current_moleculetype is None:
                        raise ValueError(
                            f"Atoms section has no preceding moleculetype at "
                            f"{topology_path}:{idx + 1}"
                        )
                    current_section = section
                    start_line_section = idx
                    continue

                if current_section == "moleculetype":
                    moleculetype_name = line.split()[0]
                    if moleculetype_name in moleculetype_dict:
                        raise ValueError(
                            f"Duplicate moleculetype '{moleculetype_name}' "
                            f"at {topology_path}:{idx + 1}"
                        )
                    if start_line_section is None:
                        raise RuntimeError("Missing moleculetype section start")
                    all_moleculetypes.append(moleculetype_name)
                    moleculetype_dict[moleculetype_name] = MoleculeType(
                        moleculetype_name, [], start_line_section, None
                    )
                    current_moleculetype = moleculetype_name
                    current_section = None
                    continue

                if current_section == "atoms":
                    if current_moleculetype is None:
                        continue
                    splits = line.split()
                    if len(splits) < 5:
                        raise ValueError(
                            f"Malformed atom record at {topology_path}:{idx + 1}"
                        )
                    try:
                        atom_index = int(splits[0])
                        resid = int(splits[2])
                    except ValueError as exc:
                        raise ValueError(
                            f"Invalid atom index or residue ID at "
                            f"{topology_path}:{idx + 1}"
                        ) from exc
                    atom_type = splits[1]
                    resname = splits[3]
                    atom_name = splits[4]

                    atom = {
                        "atom_type": atom_type,
                        "index": atom_index,
                        "resid": resid,
                        "resname": resname,
                        "name": atom_name,
                        "moleculetype": current_moleculetype,
                        "linenumber": idx,
                    }

                    moleculetype_dict[current_moleculetype].atoms.append(atom)
        if current_section == "moleculetype":
            raise ValueError(
                f"Moleculetype declaration is missing at "
                f"{topology_path}:{last_line + 1}"
            )
        if (
            current_moleculetype is not None
            and moleculetype_dict[current_moleculetype].end_line is None
        ):
            moleculetype_dict[current_moleculetype].end_line = last_line

        self.topology_file = topology_file
        self.all_moleculetypes = all_moleculetypes
        self.moleculetype_dict = moleculetype_dict

    def get_all_moleculetypes(self) -> list[str]:
        return self.all_moleculetypes

    def get_atoms_in(self, moleculetypes: str) -> list[dict[str, str | int]]:
        return self.moleculetype_dict[moleculetypes].atoms

    def get_insert_linenumber_in(self, moleculetypes: str) -> int:
        end_line = self.moleculetype_dict[moleculetypes].end_line
        if end_line is None:
            raise ValueError(f"Moleculetype '{moleculetypes}' has no complete block")
        return end_line


@dataclass(frozen=True)
class MoleculeBlock:
    name: str
    count: int
    first_atom: int | None  # One-based; None when an earlier size is unknown.
    atom_names: list[str] | None


def _expanded_lines(path: Path, seen: frozenset = frozenset()):
    """Yield topology lines, following includes found next to the topology."""
    if path in seen:
        raise ValueError(f"Recursive topology include: {path}")
    for line in path.read_text().splitlines():
        match = re.match(r'\s*#include\s+"([^"]+)"', line)
        included = path.parent / match.group(1) if match else None
        if included is not None and included.is_file():
            yield from _expanded_lines(included.resolve(), seen | {path})
        else:
            yield line


def molecule_blocks(path: str | Path) -> list[MoleculeBlock]:
    """Return the [ molecules ] entries with their global atom offsets."""
    section = None
    current = None
    names: dict[str, list[str]] = {}
    molecules = []
    for line in _expanded_lines(Path(path).resolve()):
        code = line.partition(";")[0].strip()
        if not code or code.startswith("#"):
            continue
        header = re.fullmatch(r"\[\s*(\w+)\s*\]", code)
        if header:
            section = header.group(1).lower()
            continue
        fields = code.split()
        if section == "moleculetype":
            current = names.setdefault(fields[0], [])
        elif section == "atoms" and current is not None:
            current.append(fields[4])
        elif section == "molecules":
            molecules.append((fields[0], int(fields[1])))
    blocks = []
    offset: int | None = 1
    for name, count in molecules:
        atom_names = names.get(name)
        blocks.append(MoleculeBlock(name, count, offset, atom_names))
        if offset is not None and atom_names is not None:
            offset += count * len(atom_names)
        else:
            offset = None
    return blocks
