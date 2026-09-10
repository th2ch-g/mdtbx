"""Repair compatibility defects in the supported PACKMOL-Memgen release."""

import builtins
import importlib.util


if not hasattr(builtins, "unicode"):
    setattr(builtins, "unicode", str)


def _write_ter_pdb(molecules, outfile="test.pdb"):
    """Keep Packmol hexadecimal serials inside the five-column PDB field."""
    with open(outfile, "w") as handle:
        for molecule in sorted(molecules, key=lambda item: item[0]):
            for atom in sorted(
                molecules[molecule], key=lambda item: (item[4], item[1])
            ):
                serial = str(atom[3]) if atom[3] < 100000 else format(atom[3], "x")
                xyz = molecules[molecule][atom]
                handle.write(
                    "ATOM  {:>5} {:>4} {:>3}{:>2}{:>4d}    "
                    "{:>8.3f}{:>8.3f}{:>8.3f}   1.00  0.00           {:1}\n".format(
                        serial,
                        "{:<3}".format(atom[2]),
                        atom[0],
                        molecule[1],
                        atom[1],
                        xyz[0],
                        xyz[1],
                        xyz[2],
                        atom[0][0],
                    )
                )
            handle.write("TER\n")
        handle.write("END\n")
    return outfile


def _small_rings(coordinates):
    """Find chordless three- to seven-membered rings in a prepared residue."""
    import numpy as np

    if len(coordinates) < 3:
        return []
    distance = np.linalg.norm(coordinates[:, None] - coordinates[None, :], axis=2)
    graph = {
        index: set(np.flatnonzero((row < 1.7) & (row > 0)))
        for index, row in enumerate(distance)
    }
    cycles = set()

    def walk(start, path):
        for target in graph[path[-1]]:
            if target == start and len(path) >= 3:
                ring = tuple(path)
                if ring[1] > ring[-1]:
                    continue
                if any(
                    graph[node].intersection(ring)
                    - {ring[index - 1], ring[(index + 1) % len(ring)]}
                    for index, node in enumerate(ring)
                ):
                    continue
                cycles.add(ring)
            elif target > start and target not in path and len(path) < 7:
                walk(start, [*path, target])

    for start in graph:
        walk(start, [start])
    return [coordinates[list(ring)] for ring in sorted(cycles)]


def _crossing_segments(origins, directions, polygon):
    """Intersect bond segments with the centroid-triangulated ring disk."""
    import numpy as np

    center = polygon.mean(axis=0)
    hits = set()
    for index in range(len(polygon)):
        first = polygon[index] - center
        second = polygon[(index + 1) % len(polygon)] - center
        h = np.cross(directions, second)
        determinant = h @ first
        valid = abs(determinant) > 1e-10
        inverse = np.divide(1, determinant, out=np.zeros_like(determinant), where=valid)
        offset = origins - center
        u = inverse * np.sum(offset * h, axis=1)
        q = np.cross(offset, first)
        v = inverse * np.sum(directions * q, axis=1)
        t = inverse * (q @ second)
        crossed = valid & (u >= 0) & (v >= 0) & (u + v <= 1) & (t > 0) & (t < 1)
        hits.update(int(value) for value in np.flatnonzero(crossed))
    return sorted(hits)


def _find_piercing_lipids(pdb, outfile="noclash.pdb", verbose=False):
    """Remove phospholipids that clash with sterols or cross small solute rings."""
    import numpy as np
    from packmol_memgen.lib import utils

    molecules = utils.pdb_parse_TER(pdb, onlybb=False)
    lipids = {
        key: atoms
        for key, atoms in molecules.items()
        if any(atom[0] in utils.tails for atom in atoms)
    }
    sterols = {
        key: atoms
        for key, atoms in molecules.items()
        if any(atom[0] in utils.sterols for atom in atoms)
    }
    midpoints = []
    origins = []
    directions = []
    owners = []
    for key, atoms in lipids.items():
        coordinates = np.array(list(atoms.values()))
        first, second = np.triu_indices(len(coordinates), k=1)
        bonded = np.linalg.norm(coordinates[first] - coordinates[second], axis=1) < 1.7
        points = (coordinates[first[bonded]] + coordinates[second[bonded]]) / 2
        midpoints.extend(points)
        origins.extend(coordinates[first[bonded]])
        directions.extend(coordinates[second[bonded]] - coordinates[first[bonded]])
        owners.extend([key] * len(points))
    if not midpoints:
        return set()
    midpoints = np.array(midpoints)
    origins = np.array(origins)
    directions = np.array(directions)
    removed = set()
    for atoms in sterols.values():
        coordinates = {atom[2].strip(): xyz for atom, xyz in atoms.items()}
        for ring in utils.sterol_ring_probes:
            if any(name not in coordinates for name in ring):
                raise ValueError("A sterol ring is missing required atoms")
            center = np.mean([coordinates[name] for name in ring], axis=0)
            for index in np.flatnonzero(
                np.linalg.norm(midpoints - center, axis=1) < 2.5
            ):
                removed.add(owners[index])
    for key, atoms in molecules.items():
        if key in lipids or key in sterols or len(atoms) < 3:
            continue
        residues = {}
        for atom, xyz in atoms.items():
            residues.setdefault(atom[:2], []).append(xyz)
        for coordinates in residues.values():
            for polygon in _small_rings(np.array(coordinates)):
                center = polygon.mean(axis=0)
                radius = np.linalg.norm(polygon - center, axis=1).max() + 0.85
                near = np.flatnonzero(
                    np.linalg.norm(midpoints - center, axis=1) <= radius
                )
                hits = _crossing_segments(origins[near], directions[near], polygon)
                removed.update(owners[near[index]] for index in hits)
    utils.logger.debug("Ring postprocessing selected %d phospholipids", len(removed))
    return removed


if importlib.util.find_spec("packmol_memgen") is not None:
    from packmol_memgen.lib import utils as _memgen_utils

    # Postprocessing renames CHARMM CHL1 to Amber CHL before this lookup.
    _memgen_utils.sterols.add("CHL")
    _memgen_utils.pdb_write_TER = _write_ter_pdb
    _memgen_utils.find_piercing_lipids = _find_piercing_lipids
