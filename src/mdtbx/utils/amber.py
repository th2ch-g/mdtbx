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
