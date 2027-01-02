"""Facts read back from built Amber systems."""

from collections import Counter
from pathlib import Path

WATER_RESNAMES = {"WAT", "HOH", "SOL"}
CHARGE_TOLERANCE = 0.01


def summarize_amber_system(parm_path: str | Path) -> dict:
    """Count molecules and sum charges from the topology, not from the request."""
    import parmed as pmd

    structure = pmd.load_file(str(parm_path))
    residues = Counter(residue.name for residue in structure.residues)
    ions = Counter(
        residue.name for residue in structure.residues if len(residue.atoms) == 1
    )
    return {
        "atoms": len(structure.atoms),
        "waters": sum(residues[name] for name in WATER_RESNAMES),
        "ions": dict(ions),
        "net_charge_e": round(sum(atom.charge for atom in structure.atoms), 4),
    }


def check_net_charge(net_charge: float, *, neutral: bool) -> None:
    """Reject fractional totals and, for ionized systems, any residual charge."""
    if abs(net_charge - round(net_charge)) > CHARGE_TOLERANCE:
        raise RuntimeError(f"Total charge is not an integer: {net_charge:.4f} e")
    if neutral and abs(net_charge) > CHARGE_TOLERANCE:
        raise RuntimeError(f"System is not neutral: {net_charge:.4f} e")


def _mol2_atom_rows(lines):
    """Return the indices of the atom records in split MOL2 text."""
    start = lines.index("@<TRIPOS>ATOM") + 1
    rows = []
    for index in range(start, len(lines)):
        if lines[index].startswith("@"):
            break
        if lines[index].strip():
            rows.append(index)
    return rows


def replace_mol2_coordinates(path: str | Path, coordinates) -> None:
    """Overwrite MOL2 coordinates in place, keeping atom names and types."""
    path = Path(path)
    lines = path.read_text().splitlines()
    rows = _mol2_atom_rows(lines)
    if len(rows) != len(coordinates):
        raise ValueError(
            f"{path} has {len(rows)} atoms but {len(coordinates)} were given"
        )
    for index, (x, y, z) in zip(rows, coordinates):
        serial, name, _x, _y, _z, *rest = lines[index].split()
        lines[index] = (
            f"{serial:>7} {name:<8}{x:10.4f}{y:10.4f}{z:10.4f} {' '.join(rest)}"
        )
    path.write_text("\n".join(lines) + "\n")


def normalize_mol2_charges(path: str | Path, charge: int) -> float:
    """Spread the antechamber rounding residual evenly; return that residual."""
    path = Path(path)
    lines = path.read_text().splitlines()
    rows = _mol2_atom_rows(lines)
    charges = [round(float(lines[index].split()[8]) * 1_000_000) for index in rows]
    residual = charge * 1_000_000 - sum(charges)
    if abs(residual) > CHARGE_TOLERANCE * 1_000_000:
        raise RuntimeError(
            f"Charges in {path} sum to {sum(charges) / 1e6:.6f} e, expected {charge}"
        )
    share, remainder = divmod(residual, len(rows))
    for order, (index, value) in enumerate(zip(rows, charges)):
        value += share + (order < remainder)
        prefix, _, _ = lines[index].rpartition(lines[index].split()[8])
        lines[index] = f"{prefix}{value / 1e6:.6f}"
    path.write_text("\n".join(lines) + "\n")
    return residual / 1e6


FRCMOD_TERM_SIZES = {
    "MASS": 1,
    "BOND": 2,
    "ANGL": 3,
    "DIHE": 4,
    "IMPR": 4,
    "NONB": 1,
}


def _frcmod_terms(lines):
    """Yield (line, term) pairs; term is None for titles and section headers."""
    section = None
    for line in lines:
        if line[:4] in FRCMOD_TERM_SIZES:
            section = line[:4]
            yield line, None
        elif section is None or not line.strip():
            yield line, None
        elif FRCMOD_TERM_SIZES[section] == 1:
            yield line, (section, line.split()[0])
        else:
            size = FRCMOD_TERM_SIZES[section]
            types = [line[3 * index : 3 * index + 2].strip() for index in range(size)]
            if section == "IMPR":  # The third atom is central.
                types = [types[2], *sorted(types[:2] + types[3:])]
            else:
                types = min(types, types[::-1])
            yield line, (section, *types)


def split_frcmod(primary: str | Path, fallback: str | Path) -> dict:
    """Make two parmchk2 files complementary and report what is not measured.

    parmchk2 writes zeros with an ATTN note for a term it cannot assign. Those
    lines are removed from primary, and fallback keeps only these terms, so that
    it cannot replace a parameter of the primary force field. Terms that primary
    fills with a generic default are kept, because that is how the force field
    treats them, but they are reported so that they can be looked at.
    """
    primary, fallback = Path(primary), Path(fallback)
    first = list(_frcmod_terms(primary.read_text().splitlines()))
    second = list(_frcmod_terms(fallback.read_text().splitlines()))
    unassigned = {term for line, term in first if term and "ATTN" in line}
    defaults = {
        term
        for line, term in first
        if term and "ATTN" not in line and "default value" in line
    }
    assigned = {term for line, term in second if term and "ATTN" not in line}
    for path, rows in (
        (primary, [line for line, _ in first if "ATTN" not in line]),
        (
            fallback,
            [
                line
                for line, term in second
                if term is None or (term in unassigned and "ATTN" not in line)
            ],
        ),
    ):
        path.write_text("\n".join(rows) + "\n")
    return {
        "missing": _term_names(unassigned - assigned),
        "default": _term_names(defaults),
    }


def _term_names(terms) -> list[str]:
    return [" ".join((term[0], "-".join(term[1:]))) for term in sorted(terms)]
