import argparse
import re
from pathlib import Path
import tempfile

import numpy as np

from ..logger import generate_logger
from ..utils.common_args import (
    add_gmx_args,
    add_output_arg,
    add_topology_arg,
    add_trajectory_arg,
)
from ..utils.gmx import gmx_index_args
from ..utils.mdtraj import select_atom_indices
from ..utils.numpy_io import save_npy, save_npz
from ..utils.paths import ensure_output_parent
from ..utils.proc import run_cmd

LOGGER = generate_logger(__name__)


def _per_atom_metadata(topology, atom_indices):
    atom_names = np.array([topology.atom(index).name for index in atom_indices])
    residue_ids = np.array(
        [topology.atom(index).residue.resSeq for index in atom_indices]
    )
    residue_names = np.array(
        [topology.atom(index).residue.name for index in atom_indices]
    )
    chain_ids = np.array(
        [topology.atom(index).residue.chain.index for index in atom_indices]
    )
    return atom_names, residue_ids, residue_names, chain_ids


def _corresponding_atoms(trj, ref, selection, reference, group):
    label = f"selection_{group}"
    atoms = select_atom_indices(trj, selection, label=f"{label}_trj")
    other = select_atom_indices(ref, reference, label=f"{label}_ref")
    if atoms.size != other.size or any(
        trj.atom(i).name != ref.atom(j).name
        or (group == "cal" and trj.atom(i).residue.name != ref.atom(j).residue.name)
        for i, j in zip(atoms, other)
    ):
        raise ValueError(
            f"{label}_trj and {label}_ref must select matching atoms in the same order"
        )
    return atoms, other


def _save_pca_npz(
    output_npz,
    pc,
    components,
    explained_variance,
    explained_variance_ratio,
    mean_xyz,
    atom_indices,
    metadata,
    args,
):
    atom_names, residue_ids, residue_names, chain_ids = metadata
    output_path = save_npz(
        output_npz,
        scores=pc,
        components=components,
        explained_variance=explained_variance,
        explained_variance_ratio=explained_variance_ratio,
        mean_xyz=mean_xyz,
        atom_indices=atom_indices,
        atom_names=atom_names,
        residue_ids=residue_ids,
        residue_names=residue_names,
        chain_ids=chain_ids,
        coordinate_unit="nm",
        unit_scale_to_angstrom=10.0,
        topology_path=args.topology,
        trajectory_path=args.trajectory,
        reference_path=args.topology if args.gmx else args.reference,
        selection_cal_trj=args.selection_cal_trj,
        selection_cal_ref=args.selection_cal_trj
        if args.gmx
        else args.selection_cal_ref,
        selection_fit_trj=args.selection_fit_trj,
        selection_fit_ref=args.selection_fit_trj
        if args.gmx
        else args.selection_fit_ref,
    )
    LOGGER.info(f"Saved PCA metadata to {output_path}")
    return output_path


def _save_pca_metadata(output_npz, pc, pca_model, trj, atom_indices_cal, args):
    return _save_pca_npz(
        output_npz,
        pc,
        pca_model.components_.reshape(pca_model.n_components_, -1, 3),
        pca_model.explained_variance_,
        pca_model.explained_variance_ratio_,
        pca_model.mean_.reshape(-1, 3),
        atom_indices_cal,
        _per_atom_metadata(trj.top, atom_indices_cal),
        args,
    )


def _load_gmx_projections(path, n_components):
    """Read the time-score blocks that gmx anaeig writes one after another."""
    values = np.loadtxt(path, ndmin=2)
    if values.shape[1] != 2 or len(values) % n_components:
        raise ValueError(f"Expected {n_components} time-score blocks in {path}")
    blocks = values.reshape(n_components, -1, 2)
    if not np.array_equal(blocks[:, :, 0], np.tile(blocks[0, :, 0], (n_components, 1))):
        raise ValueError(f"Projection blocks in {path} have different times")
    return blocks[:, :, 1].T


def _gmx_groups(index):
    groups = []
    for line in Path(index).read_text().splitlines():
        line = line.partition(";")[0].strip()
        if match := re.fullmatch(r"\[(.+)\]", line):
            groups.append((match[1].strip(), []))
        elif line:
            if not groups:
                raise ValueError(f"Missing GROMACS group header in {index}")
            groups[-1][1].extend(int(field) - 1 for field in line.split())
    return groups


def _gmx_group(groups, selection):
    key = selection.casefold()
    if key.isdigit():
        matches = [int(key)] if int(key) < len(groups) else []
    else:
        matches = [i for i, (name, _) in enumerate(groups) if name.casefold() == key]
    if len(matches) != 1:
        raise ValueError(f"Unknown or ambiguous GROMACS group: {selection}")
    number = matches[0]
    atoms = np.array(groups[number][1], dtype=int)
    if not atoms.size or np.any(atoms < 0):
        raise ValueError(f"Invalid GROMACS group: {selection}")
    return number, atoms


def _source_metadata(path, indices):
    if Path(path).suffix.lower() == ".tpr":
        import MDAnalysis

        atoms = MDAnalysis.Universe(path).atoms[indices]
        return (
            atoms.names.astype(str),
            atoms.resids,
            atoms.resnames.astype(str),
            atoms.segindices,
        )
    import mdtraj as md

    return _per_atom_metadata(md.load_topology(path), indices)


def _save_gmx_pca_metadata(
    output_npz,
    pc,
    average_structure_path,
    eigenvector_path,
    eigenvalue_path,
    atom_indices,
    args,
):
    import mdtraj as md

    average_trj = md.load(average_structure_path)
    eigenvec_trj = md.load(eigenvector_path, top=average_structure_path)
    all_eigenvalues = np.loadtxt(eigenvalue_path, ndmin=2)[:, -1]
    eigenvalues = all_eigenvalues[: args.n_components]
    if len(eigenvalues) < args.n_components:
        raise ValueError(f"Not enough eigenvalues in {eigenvalue_path}")

    time = getattr(eigenvec_trj, "time", None)
    if time is None or len(time) == 0:
        raise ValueError("Failed to detect frames in eigenvec.trr")
    average_frame_candidates = np.where(np.isclose(time, 0.0))[0]
    if average_frame_candidates.size == 0:
        raise ValueError("Average structure frame (t=0) not found in eigenvec.trr")
    component_start = int(average_frame_candidates[0]) + 1
    component_end = component_start + args.n_components
    components = eigenvec_trj.xyz[component_start:component_end]
    if components.shape[0] < args.n_components:
        raise ValueError("Not enough eigenvector frames in eigenvec.trr")

    if len(atom_indices) != average_trj.n_atoms:
        raise ValueError("GROMACS average and index group sizes differ")
    eigenvalue_sum = all_eigenvalues.sum()
    if np.isclose(eigenvalue_sum, 0.0):
        explained_variance_ratio = np.zeros_like(eigenvalues)
    else:
        explained_variance_ratio = eigenvalues / eigenvalue_sum

    return _save_pca_npz(
        output_npz,
        pc,
        components,
        eigenvalues,
        explained_variance_ratio,
        average_trj.xyz[0],
        atom_indices,
        _source_metadata(args.topology, atom_indices),
        args,
    )


def add_subcmd(subparsers):
    """
    mdtbx pca --topology structure.pdb --trajectory trajectory.xtc --reference reference.pdb --selection_cal_trj "resid 1 to 10" --selection_cal_ref "resid 1 to 10" --selection_fit_trj "resid 11 to 20" --selection_fit_ref "resid 11 to 20" -o cv.npy -n 4
    """
    parser = subparsers.add_parser(
        "pca",
        help="Extract PCA",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    add_topology_arg(parser)
    add_trajectory_arg(parser)
    parser.add_argument(
        "-r",
        "--reference",
        type=str,
        help="Reference structure (.gro, .pdb), required for MDTraj only",
    )
    parser.add_argument(
        "-sct",
        "--selection_cal_trj",
        type=str,
        required=True,
        help="MDTraj selection or GROMACS group name or number with --gmx",
    )
    parser.add_argument(
        "-scr",
        "--selection_cal_ref",
        type=str,
        help="Reference atoms corresponding to --selection_cal_trj, in the same order (MDTraj)",
    )
    parser.add_argument(
        "-sft",
        "--selection_fit_trj",
        type=str,
        required=True,
        help="MDTraj selection or GROMACS group name or number with --gmx",
    )
    parser.add_argument(
        "-sfr",
        "--selection_fit_ref",
        type=str,
        help="Selection for reference (MDtraj Atom selection language)",
    )
    add_gmx_args(parser)
    parser.add_argument(
        "-n",
        "--n_components",
        type=int,
        default=10,
        help="Number of components",
    )
    add_output_arg(parser, default="pca.npy")
    parser.add_argument(
        "-oz",
        "--output_npz",
        type=str,
        default=None,
        help="Output PCA metadata file (.npz)",
    )
    parser.add_argument(
        "-oa",
        "--output_average",
        type=str,
        default=None,
        help="Output average structure file (.pdb, .gro)",
    )

    parser.set_defaults(func=run)


def run(args):
    if args.n_components < 1:
        raise ValueError("--n_components must be positive")
    extra = []
    if args.gmx:
        if args.reference or args.selection_cal_ref or args.selection_fit_ref:
            LOGGER.warning(
                "The GROMACS backend fits to --topology; --reference, "
                "--selection_cal_ref and --selection_fit_ref are ignored"
            )
        with tempfile.TemporaryDirectory(prefix="mdtbx-pca-", dir=".") as temp_dir:
            temp_path = Path(temp_dir)
            eigenvalue_path = temp_path / "eigenval.xvg"
            eigenvector_path = temp_path / "eigenvec.trr"
            projection_path = temp_path / "proj.xvg"

            if args.output_average is not None:
                average_structure_path = ensure_output_parent(args.output_average)
            else:
                average_structure_path = temp_path / "average.pdb"
            index = args.index
            if not index:
                index = temp_path / "groups.ndx"
                run_cmd(
                    ["gmx", "make_ndx", "-f", args.topology, "-o", str(index)],
                    input="q\n",
                )
            groups = _gmx_groups(index)
            fit, _ = _gmx_group(groups, args.selection_fit_trj)
            group, indices = _gmx_group(groups, args.selection_cal_trj)

            cmd = [
                "gmx",
                "covar",
                "-s",
                args.topology,
                "-f",
                args.trajectory,
                *gmx_index_args(index),
                "-xvg",
                "none",
                "-o",
                str(eigenvalue_path),
                "-v",
                str(eigenvector_path),
            ]
            cmd.extend(
                ["-av", str(average_structure_path), "-l", str(temp_path / "covar.log")]
            )
            LOGGER.info("gmx covar started")
            run_cmd(
                cmd,
                input=f"{fit}\n{group}\n",
                log="gmx covar finished",
            )

            cmd = [
                "gmx",
                "anaeig",
                "-s",
                args.topology,
                "-f",
                args.trajectory,
                *gmx_index_args(index),
                "-v",
                str(eigenvector_path),
                "-proj",
                str(projection_path),
                "-xvg",
                "none",
                "-eig",
                str(eigenvalue_path),
                "-first",
                "1",
                "-last",
                str(args.n_components),
            ]
            LOGGER.info("gmx anaeig started")
            run_cmd(
                cmd,
                input=f"{fit}\n{group}\n",
                log="gmx anaeig finished",
            )

            pc = _load_gmx_projections(projection_path, args.n_components)
            if args.output_npz is not None:
                metadata = _save_gmx_pca_metadata(
                    args.output_npz,
                    pc,
                    average_structure_path,
                    eigenvector_path,
                    eigenvalue_path,
                    indices,
                    args,
                )
    else:
        if not args.reference or not args.selection_cal_ref:
            raise ValueError("MDTraj requires --reference and --selection_cal_ref")
        if args.selection_fit_ref is None:
            args.selection_fit_ref = args.selection_fit_trj
        import mdtraj as md
        from sklearn.decomposition import PCA

        trj = md.load(args.trajectory, top=args.topology)
        ref = md.load(args.reference)[0]
        atom_indices_cal, _ = _corresponding_atoms(
            trj.topology,
            ref.topology,
            args.selection_cal_trj,
            args.selection_cal_ref,
            "cal",
        )
        atom_indices_fit_trj, atom_indices_fit_ref = _corresponding_atoms(
            trj.topology,
            ref.topology,
            args.selection_fit_trj,
            args.selection_fit_ref,
            "fit",
        )
        trj.superpose(
            ref,
            0,
            atom_indices=atom_indices_fit_trj,
            ref_atom_indices=atom_indices_fit_ref,
        )
        max_components = min(trj.n_frames, atom_indices_cal.size * 3)
        if args.n_components > max_components:
            raise ValueError(
                f"--n_components must not exceed {max_components} for this trajectory"
            )
        pca_model = PCA(n_components=args.n_components)
        pc = pca_model.fit_transform(
            trj.xyz[:, atom_indices_cal, :].reshape(trj.n_frames, -1)
        )
        if args.output_npz is not None:
            metadata = _save_pca_metadata(
                args.output_npz, pc, pca_model, trj, atom_indices_cal, args
            )
        if args.output_average is not None:
            # `gmx covar -av` writes the average of the analysis group only,
            # so restrict the MDtraj average to the same selection.
            average_trj = trj.atom_slice(atom_indices_cal)
            ave_xyz = average_trj.xyz.mean(axis=0, keepdims=True)
            average_path = ensure_output_parent(args.output_average)
            md.Trajectory(ave_xyz, average_trj.topology).save(average_path)
            LOGGER.info(f"Saved average structure to {average_path}")
    if args.output_npz is not None:
        extra.append(str(metadata))
    if args.output_average is not None:
        extra.append(str(Path(args.output_average).expanduser()))
    output_path = save_npy(args.output, pc)
    LOGGER.info(f"Saved to {output_path}")
    return {
        "outputs": [str(output_path), *extra],
        "shape": list(pc.shape),
        "coordinate_unit": "nm",
    }
