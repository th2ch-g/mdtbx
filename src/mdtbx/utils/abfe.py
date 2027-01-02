import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad

# GAS_CONSTANT_KJ is also re-exported for existing importers of this module.
from ..config import GAS_CONSTANT_KJ
from .fep import FEP_MANIFEST
from .paths import fingerprint

ABFE_MANIFEST = "abfe_manifest.json"
ABFE_SCHEMA_VERSION = 1
STANDARD_VOLUME_NM3 = 1.6605390671738466
# Dihedrals are undefined when three consecutive anchors are collinear.
COLLINEAR_LIMITS_DEG = (20.0, 160.0)


def _non_collinear(angles):
    low, high = np.radians(COLLINEAR_LIMITS_DEG)
    return ((angles > low) & (angles < high)).all(axis=0)


def _anchor_geometry_from_frame(frame, anchors):
    import mdtraj as md

    if len(anchors) != 6 or len(set(anchors)) != 6:
        raise ValueError("Six distinct Boresch anchor atoms are required")
    zero_based = [index - 1 for index in anchors]
    if any(index < 0 or index >= frame.n_atoms for index in zero_based):
        raise ValueError("Boresch anchor index is outside the structure")
    distance = float(
        md.compute_distances(frame, [[zero_based[2], zero_based[3]]])[0, 0]
    )
    angles = [
        float(value)
        for value in md.compute_angles(
            frame,
            [
                [zero_based[1], zero_based[2], zero_based[3]],
                [zero_based[2], zero_based[3], zero_based[4]],
            ],
        )[0]
    ]
    dihedrals = [
        float(value)
        for value in md.compute_dihedrals(
            frame,
            [
                [zero_based[0], zero_based[1], zero_based[2], zero_based[3]],
                [zero_based[1], zero_based[2], zero_based[3], zero_based[4]],
                [zero_based[2], zero_based[3], zero_based[4], zero_based[5]],
            ],
        )[0]
    ]
    if distance <= 0:
        raise ValueError("Boresch anchor distance must be positive")
    triplets = [zero_based[:3], zero_based[3:]]
    if not _non_collinear(md.compute_angles(frame, triplets)).all():
        raise ValueError("Three Boresch anchors on one side are nearly collinear")
    for angle in angles:
        degrees = math.degrees(angle)
        if not 45.0 <= degrees <= 135.0:
            raise ValueError("Boresch anchor angles must be between 45 and 135 degrees")
    return {
        "distance_nm": distance,
        "angles_rad": angles,
        "dihedrals_rad": dihedrals,
    }


def calculate_anchor_geometry(structure, anchors):
    import mdtraj as md

    return _anchor_geometry_from_frame(md.load(str(structure)), anchors)


def _trajectory_chunks(trajectory, topology, stride):
    import mdtraj as md

    if stride <= 0:
        raise ValueError("Anchor trajectory stride must be positive")
    yield from md.iterload(
        str(trajectory),
        top=str(topology),
        stride=stride,
        chunk=1000,
    )


def _trajectory_anchor_statistics(trajectory, topology, anchor_sets, stride):
    import mdtraj as md

    if not anchor_sets:
        raise ValueError("No Boresch anchor candidates were provided")
    zero_based = [[index - 1 for index in anchors] for anchors in anchor_sets]
    distance_pairs = [[anchors[2], anchors[3]] for anchors in zero_based]
    angle_indices = [
        indices
        for anchors in zero_based
        for indices in (
            [anchors[1], anchors[2], anchors[3]],
            [anchors[2], anchors[3], anchors[4]],
        )
    ]
    dihedral_indices = [
        indices
        for anchors in zero_based
        for indices in (
            [anchors[0], anchors[1], anchors[2], anchors[3]],
            [anchors[1], anchors[2], anchors[3], anchors[4]],
            [anchors[2], anchors[3], anchors[4], anchors[5]],
        )
    ]
    side_indices = [side for a in zero_based for side in (a[:3], a[3:])]
    candidate_count = len(anchor_sets)
    side_valid = np.ones((candidate_count, 2), dtype=bool)
    distance_sum = np.zeros(candidate_count)
    distance_square_sum = np.zeros(candidate_count)
    angle_sum = np.zeros((candidate_count, 2))
    angle_square_sum = np.zeros((candidate_count, 2))
    dihedral_sin_sum = np.zeros((candidate_count, 3))
    dihedral_cos_sum = np.zeros((candidate_count, 3))
    frame_count = 0

    for chunk in _trajectory_chunks(trajectory, topology, stride):
        if chunk.n_frames == 0:
            continue
        if any(
            index < 0 or index >= chunk.n_atoms
            for anchors in zero_based
            for index in anchors
        ):
            raise ValueError("Boresch anchor index is outside the trajectory topology")
        distances = md.compute_distances(chunk, distance_pairs)
        angles = md.compute_angles(chunk, angle_indices).reshape(
            chunk.n_frames,
            candidate_count,
            2,
        )
        side_valid &= _non_collinear(md.compute_angles(chunk, side_indices)).reshape(
            candidate_count, 2
        )
        dihedrals = md.compute_dihedrals(chunk, dihedral_indices).reshape(
            chunk.n_frames,
            candidate_count,
            3,
        )
        distance_sum += np.sum(distances, axis=0)
        distance_square_sum += np.sum(distances**2, axis=0)
        angle_sum += np.sum(angles, axis=0)
        angle_square_sum += np.sum(angles**2, axis=0)
        dihedral_sin_sum += np.sum(np.sin(dihedrals), axis=0)
        dihedral_cos_sum += np.sum(np.cos(dihedrals), axis=0)
        frame_count += chunk.n_frames
    if frame_count == 0:
        raise ValueError("Anchor trajectory contains no sampled frames")

    distance_mean = distance_sum / frame_count
    distance_variance = np.maximum(
        distance_square_sum / frame_count - distance_mean**2,
        0.0,
    )
    angle_mean = angle_sum / frame_count
    angle_variance = np.maximum(
        angle_square_sum / frame_count - angle_mean**2,
        0.0,
    )
    mean_sin = dihedral_sin_sum / frame_count
    mean_cos = dihedral_cos_sum / frame_count
    dihedral_mean = np.arctan2(mean_sin, mean_cos)
    resultant = np.clip(np.hypot(mean_sin, mean_cos), 1.0e-15, 1.0)
    dihedral_variance = -2.0 * np.log(resultant)

    results = []
    for index, anchors in enumerate(anchor_sets):
        geometry = {
            "distance_nm": float(distance_mean[index]),
            "angles_rad": [float(value) for value in angle_mean[index]],
            "dihedrals_rad": [float(value) for value in dihedral_mean[index]],
        }
        if geometry["distance_nm"] <= 0 or not side_valid[index].all():
            continue
        if any(
            not 45.0 <= math.degrees(angle) <= 135.0 for angle in geometry["angles_rad"]
        ):
            continue
        standard_deviations = {
            "distance_nm": float(math.sqrt(distance_variance[index])),
            "angles_rad": [float(math.sqrt(value)) for value in angle_variance[index]],
            "dihedrals_rad": [
                float(math.sqrt(value)) for value in dihedral_variance[index]
            ],
        }
        results.append((anchors, geometry, standard_deviations, frame_count))
    return results


def calculate_trajectory_anchor_geometry(
    trajectory,
    topology,
    anchors,
    *,
    stride=1,
):
    if len(anchors) != 6 or len(set(anchors)) != 6:
        raise ValueError("Six distinct Boresch anchor atoms are required")
    results = _trajectory_anchor_statistics(
        trajectory,
        topology,
        [list(anchors)],
        stride,
    )
    if not results:
        raise ValueError(
            "Boresch anchor mean angles must be between 45 and 135 degrees and "
            "the anchors on each side must not be collinear"
        )
    _anchors, geometry, standard_deviations, frame_count = results[0]
    return geometry, standard_deviations, frame_count


def _minimum_image(delta, frame):
    if frame.unitcell_vectors is None:
        return delta
    box = frame.unitcell_vectors[0]
    return delta - np.round(delta @ np.linalg.inv(box)) @ box


def _bond_graph(frame, indices, cutoff):
    ordered = np.array(sorted(int(index) for index in indices))
    xyz = frame.xyz[0][ordered]
    graph = {int(index): set() for index in ordered}
    for position, atom in enumerate(ordered):
        delta = _minimum_image(xyz[position + 1 :] - xyz[position], frame)
        neighbors = ordered[position + 1 :][np.linalg.norm(delta, axis=1) <= cutoff]
        for neighbor in neighbors:
            graph[int(atom)].add(int(neighbor))
            graph[int(neighbor)].add(int(atom))
    return graph


def _candidate_anchors(
    frame,
    *,
    receptor_selection,
    ligand_selection,
    search_distance,
    bond_cutoff,
    receptor_atom_names,
):
    """Yield (receptor-ligand distance, anchors, geometry) for one frame."""
    if search_distance <= 0 or bond_cutoff <= 0:
        raise ValueError("Anchor search distances must be positive")
    topology = frame.topology
    heavy = set(topology.select("not element H").tolist())
    receptor = heavy & set(topology.select(receptor_selection).tolist())
    receptor = {
        index for index in receptor if topology.atom(index).name in receptor_atom_names
    }
    ligand = heavy & set(topology.select(ligand_selection).tolist())
    if not receptor or not ligand:
        raise ValueError("Receptor or ligand anchor selection is empty")
    if receptor & ligand:
        raise ValueError("Receptor and ligand selections overlap")

    receptor_graph = _bond_graph(frame, receptor, bond_cutoff)
    ligand_graph = _bond_graph(frame, ligand, bond_cutoff)
    xyz = frame.xyz[0]
    ligand_atoms = np.array(sorted(ligand))
    found = False
    for receptor_3 in sorted(receptor):
        delta = _minimum_image(xyz[ligand_atoms] - xyz[receptor_3], frame)
        distances = np.linalg.norm(delta, axis=1)
        for ligand_1, distance in zip(ligand_atoms.tolist(), distances.tolist()):
            if distance > search_distance:
                continue
            receptor_paths = [
                (receptor_1, receptor_2)
                for receptor_2 in sorted(receptor_graph[receptor_3])
                for receptor_1 in sorted(receptor_graph[receptor_2] - {receptor_3})
            ]
            ligand_paths = [
                (ligand_2, ligand_3)
                for ligand_2 in sorted(ligand_graph[ligand_1])
                for ligand_3 in sorted(ligand_graph[ligand_2] - {ligand_1})
            ]
            for receptor_1, receptor_2 in receptor_paths:
                for ligand_2, ligand_3 in ligand_paths:
                    atoms = (
                        receptor_1,
                        receptor_2,
                        receptor_3,
                        ligand_1,
                        ligand_2,
                        ligand_3,
                    )
                    anchors = [atom + 1 for atom in atoms]
                    try:
                        geometry = _anchor_geometry_from_frame(frame, anchors)
                    except ValueError:
                        continue
                    found = True
                    yield distance, anchors, geometry
    if not found:
        raise ValueError("Could not identify a valid Boresch anchor set")


def select_boresch_anchors(
    structure,
    *,
    receptor_selection,
    ligand_selection,
    search_distance=0.5,
    bond_cutoff=0.22,
    receptor_atom_names=("CB", "CA", "C", "N", "O"),
):
    import mdtraj as md

    def score(candidate):
        distance, _anchors, geometry = candidate
        return distance + sum(abs(math.cos(angle)) for angle in geometry["angles_rad"])

    _distance, anchors, geometry = min(
        _candidate_anchors(
            md.load(str(structure)),
            receptor_selection=receptor_selection,
            ligand_selection=ligand_selection,
            search_distance=search_distance,
            bond_cutoff=bond_cutoff,
            receptor_atom_names=receptor_atom_names,
        ),
        key=score,
    )
    return anchors, geometry


def select_trajectory_boresch_anchors(
    trajectory,
    topology,
    *,
    receptor_selection,
    ligand_selection,
    distance_spring,
    angle_spring,
    dihedral_spring,
    stride=1,
    search_distance=0.5,
    bond_cutoff=0.22,
    receptor_atom_names=("CB", "CA", "C", "N", "O"),
):
    for value in (distance_spring, angle_spring, dihedral_spring):
        if value <= 0:
            raise ValueError("Boresch spring constants must be positive")
    try:
        first_frame = next(_trajectory_chunks(trajectory, topology, stride))[0]
    except StopIteration as error:
        raise ValueError("Anchor trajectory contains no sampled frames") from error
    candidates = [
        anchors
        for _distance, anchors, _geometry in _candidate_anchors(
            first_frame,
            receptor_selection=receptor_selection,
            ligand_selection=ligand_selection,
            search_distance=search_distance,
            bond_cutoff=bond_cutoff,
            receptor_atom_names=receptor_atom_names,
        )
    ]

    stable_candidates = []
    for anchors, geometry, deviations, frame_count in _trajectory_anchor_statistics(
        trajectory,
        topology,
        candidates,
        stride,
    ):
        score = (
            distance_spring * deviations["distance_nm"] ** 2
            + angle_spring * sum(value**2 for value in deviations["angles_rad"])
            + dihedral_spring * sum(value**2 for value in deviations["dihedrals_rad"])
        )
        stable_candidates.append((score, anchors, geometry, deviations, frame_count))
    if not stable_candidates:
        raise ValueError("Could not identify a stable Boresch anchor set")
    score, anchors, geometry, deviations, frame_count = min(
        stable_candidates,
        key=lambda item: item[0],
    )
    return anchors, geometry, deviations, frame_count, score


def boresch_pull_settings(
    geometry,
    *,
    distance_spring,
    angle_spring,
    dihedral_spring,
    release,
):
    for value in (distance_spring, angle_spring, dihedral_spring):
        if value <= 0:
            raise ValueError("Boresch spring constants must be positive")
    distance = geometry["distance_nm"]
    angle_a, angle_b = [math.degrees(value) for value in geometry["angles_rad"]]
    dihedral_a, dihedral_b, dihedral_c = [
        math.degrees(value) for value in geometry["dihedrals_rad"]
    ]
    settings = {
        "pull": "yes",
        "pull-nstxout": 0,
        "pull-nstfout": 0,
        "pull-ngroups": 6,
        "pull-ncoords": 6,
        "pull-pbc-ref-prev-step-com": "yes",
    }
    for index in range(1, 7):
        settings[f"pull-group{index}-name"] = f"ABFE_{index}"
        settings[f"pull-group{index}-pbcatom"] = "0"

    definitions = [
        ("distance", "3 4", distance, distance_spring),
        ("angle", "3 2 3 4", angle_a, angle_spring),
        ("angle", "4 3 4 5", angle_b, angle_spring),
        ("dihedral", "1 2 2 3 3 4", dihedral_a, dihedral_spring),
        ("dihedral", "2 3 3 4 4 5", dihedral_b, dihedral_spring),
        ("dihedral", "3 4 4 5 5 6", dihedral_c, dihedral_spring),
    ]
    for index, (geometry_name, groups, reference, spring) in enumerate(
        definitions,
        start=1,
    ):
        settings[f"pull-coord{index}-type"] = "umbrella"
        settings[f"pull-coord{index}-geometry"] = geometry_name
        settings[f"pull-coord{index}-groups"] = groups
        settings[f"pull-coord{index}-dim"] = "Y Y Y"
        settings[f"pull-coord{index}-start"] = "no"
        settings[f"pull-coord{index}-init"] = f"{reference:.10g}"
        settings[f"pull-coord{index}-k"] = f"{spring:.10g}"
        settings[f"pull-coord{index}-kB"] = "0" if release else f"{spring:.10g}"
    return settings


def write_anchor_index(path, anchors, base_index=None):
    output = ""
    if base_index is not None:
        output = Path(base_index).read_text()
        if output and not output.endswith("\n"):
            output += "\n"
    for index, atom_index in enumerate(anchors, start=1):
        output += f"[ ABFE_{index} ]\n{atom_index}\n\n"
    Path(path).write_text(output)


def boresch_standard_state_correction(
    geometry,
    *,
    temperature,
    distance_spring,
    angle_spring,
    dihedral_spring,
    symmetry_number=1,
):
    if temperature <= 0:
        raise ValueError("Temperature must be positive")
    if symmetry_number <= 0:
        raise ValueError("Symmetry number must be positive")
    distance = geometry["distance_nm"]
    angle_a, angle_b = geometry["angles_rad"]
    sine_product = math.sin(angle_a) * math.sin(angle_b)
    if distance <= 0 or sine_product <= 0:
        raise ValueError("Invalid Boresch reference geometry")
    rt = GAS_CONSTANT_KJ * temperature

    def integral(weight, center, spring, low, high):
        width = 10.0 * math.sqrt(rt / spring)
        value, _error = quad(
            lambda x: weight(x) * math.exp(-0.5 * spring * (x - center) ** 2 / rt),
            max(low, center - width),
            min(high, center + width),
            points=[center],
        )
        return value

    configuration = integral(lambda r: r * r, distance, distance_spring, 0.0, math.inf)
    for angle in (angle_a, angle_b):
        configuration *= integral(math.sin, angle, angle_spring, 0.0, math.pi)
    # Harmonic dihedral restraints are periodic about their reference.
    configuration *= (
        integral(lambda _x: 1.0, 0.0, dihedral_spring, -math.pi, math.pi) ** 3
    )
    return rt * math.log(
        8.0 * math.pi**2 * STANDARD_VOLUME_NM3 / symmetry_number / configuration
    )


def cycle_fingerprint(base, manifest):
    """Bind the correction parameters to the five prepared runs in role order."""
    cycle = {key: value for key, value in manifest.items() if key != "cycle_sha256"}
    legs = {}
    for role, name in cycle["legs"].items():
        if name != role:
            raise ValueError(f"Unexpected ABFE leg directory for {role}: {name}")
        legs[role] = fingerprint(base / name / FEP_MANIFEST)
    payload = json.dumps([cycle, legs], sort_keys=True, allow_nan=False)
    return hashlib.sha256(payload.encode()).hexdigest()


def load_abfe_manifest(path):
    source = Path(path).expanduser()
    manifest_path = source if source.is_file() else source / ABFE_MANIFEST
    if not manifest_path.is_file():
        raise FileNotFoundError(f"ABFE manifest not found: {manifest_path}")
    data = json.loads(manifest_path.read_text())
    if data.get("schema_version") != ABFE_SCHEMA_VERSION:
        raise ValueError("Unsupported ABFE manifest schema")
    legs = data.get("legs")
    expected = {
        "solvent_charge",
        "solvent_vdw",
        "complex_charge",
        "complex_vdw",
        "complex_restraint",
    }
    if not isinstance(legs, dict) or set(legs) != expected:
        raise ValueError("ABFE manifest does not contain the required legs")
    if not data.get("cycle_sha256"):
        raise ValueError("Unverified ABFE cycle. Repeat setup_abfe in a new directory")
    if data["cycle_sha256"] != cycle_fingerprint(manifest_path.parent, data):
        raise ValueError("ABFE cycle settings or leg manifests changed since setup")
    return manifest_path.parent, data
