import argparse
import hashlib
import json
import math
import re
import shutil
from functools import cache
from pathlib import Path

import numpy as np

from ..config import GAS_CONSTANT_KJ
from ..logger import generate_logger
from ..utils.convergence import convergence_ranges, sample_range
from ..utils.fep import (
    begin_leg_analysis,
    verify_fep_windows,
    KJ_TO_KCAL,
    load_fep_manifest,
    require_correct_lj_pme,
    write_leg_result,
)
from ..utils.paths import fingerprint
from ..utils.proc import run_cmd

LOGGER = generate_logger(__name__)


def add_subcmd(subparsers):
    parser = subparsers.add_parser(
        "analyze_fep_rest",
        help="Analyze PLUMED FEP/REST replicas by cross-Hamiltonian reruns",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--path",
        default="fep_rest",
        help="FEP/REST setup directory or manifest",
    )
    parser.add_argument(
        "-b", "--begin", type=float, default=0.0, help="Begin time [ps]"
    )
    parser.add_argument("-e", "--end", type=float, help="End time [ps]")
    parser.add_argument(
        "--subsample",
        type=int,
        default=1,
        help="Use every Nth energy sample",
    )
    parser.add_argument(
        "-o",
        "--output",
        help="Output JSON file",
    )
    parser.add_argument(
        "--gmx",
        help="GROMACS executable; defaults to the setup executable",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Regenerate cached cross-Hamiltonian energies",
    )
    parser.add_argument(
        "--gpu-offload",
        action="store_true",
        help="Enable GPU nonbonded and PME offload for reruns",
    )
    parser.add_argument(
        "--ntomp",
        type=int,
        default=1,
        help="OpenMP thread count for each rerun",
    )
    parser.add_argument(
        "--convergence-blocks",
        type=int,
        default=0,
        help="Number of equal-duration convergence blocks; 0 disables analysis",
    )
    parser.add_argument(
        "--allow-partial",
        action="store_true",
        help="Analyze incomplete windows and mark the result as partial",
    )
    parser.set_defaults(func=run)


def _parse_energy_xvg(path):
    times = []
    values = []
    with Path(path).open() as handle:
        for line in handle:
            if not line.strip() or line[0] in {"#", "@"}:
                continue
            fields = line.split()
            if len(fields) < 2:
                continue
            times.append(float(fields[0]))
            values.append(float(fields[1]))
    if not times:
        raise ValueError(f"No energy samples found in {path}")
    times = np.asarray(times)
    values = np.asarray(values)
    if not np.all(np.isfinite(times)) or not np.all(np.isfinite(values)):
        raise ValueError(f"Non-finite energy samples in {path}")
    if np.any(np.diff(times) <= 0):
        raise ValueError(f"Energy sample times are not strictly increasing in {path}")
    return times, values


def _filtered_energy(path, begin, end, subsample):
    times, values = _parse_energy_xvg(path)
    mask = times >= begin
    if end is not None:
        mask &= times <= end
    return times[mask][::subsample], values[mask][::subsample]


def _aligned_difference(reference_path, target_path, begin, end, subsample):
    reference_times, reference = _filtered_energy(
        reference_path,
        begin,
        end,
        subsample,
    )
    target_times, target = _filtered_energy(
        target_path,
        begin,
        end,
        subsample,
    )
    if reference_times.shape != target_times.shape or not np.allclose(
        reference_times, target_times, rtol=0.0, atol=1e-3
    ):
        raise ValueError(
            f"Rerun frames do not match between {reference_path} and {target_path}"
        )
    differences = target - reference
    if len(differences) < 2:
        raise ValueError("FEP/REST analysis requires at least 2 aligned samples")
    return differences


def _engine_identity(gmx):
    path = shutil.which(gmx)
    if not path:
        raise FileNotFoundError(f"GROMACS executable not found: {gmx}")
    version = run_cmd([path, "--version"], capture_output=True, text=True).stdout
    build = version.partition("GROMACS version:")[2] or version
    identity = {
        "executable": fingerprint(path),
        "build": hashlib.sha256(build.encode()).hexdigest(),
    }
    prefix = Path(path).resolve().parent.parent
    digest = cache(fingerprint)
    for folder in ("lib", "lib64"):
        for lib in (prefix / folder).glob("libgromacs*"):
            if re.search(r"\.(?:so(?:\.\d+)*|dylib)$", lib.name) and lib.is_file():
                identity[f"{folder}/{lib.name}"] = digest(lib.resolve())
    return identity


def _rerun_energy(args, trajectory, tpr, output_dir, engine, digest=fingerprint):
    potential = output_dir / "potential.xvg"
    metadata = output_dir / "potential.json"
    inputs = {
        "trajectory": digest(trajectory),
        "tpr": digest(tpr),
        "engine": engine,
        "ntomp": args.ntomp,
        "gpu_offload": args.gpu_offload,
    }
    if not args.force and potential.is_file() and metadata.is_file():
        try:
            saved = json.loads(metadata.read_bytes())
        except ValueError:
            saved = None
        if saved == {**inputs, "potential": fingerprint(potential)}:
            return potential
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata.unlink(missing_ok=True)
    partial = output_dir / "potential.partial.xvg"
    partial.unlink(missing_ok=True)
    command = [
        args.gmx,
        "mdrun",
        "-s",
        str(tpr),
        "-rerun",
        str(trajectory),
        "-e",
        "rerun.edr",
        "-g",
        "rerun.log",
        "-deffnm",
        "rerun",
        "-ntomp",
        str(args.ntomp),
    ]
    if getattr(args, "gpu_offload", False):
        command.extend(
            [
                "-pin",
                "on",
                "-nb",
                "gpu",
                "-pme",
                "gpu",
                "-pmefft",
                "gpu",
                "-bonded",
                "gpu",
                "-update",
                "cpu",
            ]
        )
    run_cmd(command, cwd=output_dir)
    run_cmd(
        [
            args.gmx,
            "energy",
            "-f",
            "rerun.edr",
            "-o",
            partial.name,
        ],
        cwd=output_dir,
        input="Potential\n",
    )
    if not partial.is_file():
        raise FileNotFoundError(f"Potential energy output not found: {partial}")
    _parse_energy_xvg(partial)
    partial.replace(potential)
    metadata.write_text(
        json.dumps({**inputs, "potential": fingerprint(potential)}) + "\n"
    )
    for trajectory_output in (output_dir / "rerun.trr", output_dir / "rerun.xtc"):
        if trajectory_output.is_file():
            trajectory_output.unlink()
    return potential


def _statistical_inefficiency(series):
    from pymbar.timeseries import statistical_inefficiency

    if np.var(series) < 1e-20:
        return 1.0
    return float(statistical_inefficiency(series))


def _bar_influence(forward, reverse, delta_f):
    """Linear response of the BAR root to each forward and reverse sample."""
    from scipy.special import expit

    offset = np.log(len(forward) / len(reverse))
    p = expit(delta_f - offset - forward)
    q = expit(offset - reverse - delta_f)
    slope = np.sum(p * (1.0 - p)) + np.sum(q * (1.0 - q))
    if slope <= 0:
        raise ValueError("Neighboring FEP/REST states have no phase-space overlap")
    return (
        -(p - p.mean()) * len(forward) / slope,
        (q - q.mean()) * len(reverse) / slope,
    )


def _variance_of_mean(series):
    return _statistical_inefficiency(series) * float(np.var(series)) / len(series)


def _bar_pair(forward, reverse):
    from pymbar import MBAR, bar
    from pymbar.utils import BoundsError, ConvergenceError, DataError, ParameterError

    if not np.isfinite(forward).all() or not np.isfinite(reverse).all():
        raise ValueError("Non-finite reduced work")
    if np.ptp(forward) < 1e-8 and np.ptp(reverse) < 1e-8:
        if abs(forward.mean() + reverse.mean()) > 1e-6:
            raise ValueError("Inconsistent constant forward and reverse work")
        return float(forward.mean()), 1.0

    # PyMBAR's bar_overlap uses an assert for this two-state consistency check.
    # It must also run under python -O. Each sample's own potential is the zero.
    counts = np.array([len(forward), len(reverse)])
    potentials = np.zeros((2, counts.sum()))
    potentials[1, : counts[0]] = forward
    potentials[0, counts[0] :] = reverse
    try:
        delta_f = float(bar(forward, reverse, compute_uncertainty=False)["Delta_f"])
        if not math.isfinite(delta_f):
            raise ValueError("Non-finite BAR estimate")
        model = MBAR(potentials, counts)
        mbar_f = float(model.f_k[1] - model.f_k[0])
        if not np.isclose(mbar_f, delta_f):
            raise ValueError(
                f"BAR ({delta_f:.10g} kT) and MBAR ({mbar_f:.10g} kT) disagree"
            )
        scalar = model.compute_overlap()["scalar"]
        if np.imag(scalar) != 0:
            raise ValueError(f"Non-real overlap estimate ({scalar})")
        overlap = float(np.real(scalar))
    except (
        AssertionError,
        ArithmeticError,
        np.linalg.LinAlgError,
        BoundsError,
        ConvergenceError,
        DataError,
        ParameterError,
    ) as error:
        raise ValueError(f"PyMBAR failed ({type(error).__name__})") from error
    if not math.isfinite(overlap) or overlap <= 0:
        raise ValueError(f"Invalid overlap estimate ({overlap})")
    return delta_f, overlap


def _calculate_bar(
    energy_paths,
    state_count,
    temperature,
    begin,
    end,
    subsample,
):
    beta = 1.0 / (GAS_CONSTANT_KJ * temperature)
    pair_results = []
    total = 0.0
    # Each state's samples enter both adjacent BAR pairs; add their responses
    # before taking variances so that the shared samples stay correlated.
    responses = [0.0] * state_count
    for state in range(state_count - 1):
        forward, reverse = (
            beta
            * _aligned_difference(
                energy_paths[(source, source)],
                energy_paths[(source, target)],
                begin,
                end,
                subsample,
            )
            for source, target in ((state, state + 1), (state + 1, state))
        )
        try:
            delta_f, overlap = _bar_pair(forward, reverse)
            response_a, response_b = _bar_influence(forward, reverse, delta_f)
        except ValueError as error:
            interval = (
                f"{begin:g} to {end:g} ps" if end is not None else f"from {begin:g} ps"
            )
            raise ValueError(
                f"Cannot verify FEP/REST overlap for states {state} and {state + 1} "
                f"({interval}, {len(forward)} forward and {len(reverse)} reverse samples). "
                f"{error}. Check rerun energies and exchange statistics. "
                "If sampling is insufficient, add intermediate windows or extend sampling."
            ) from error
        responses[state] = responses[state] + response_a
        responses[state + 1] = responses[state + 1] + response_b
        uncertainty = (
            math.sqrt(_variance_of_mean(response_a) + _variance_of_mean(response_b))
            / beta
        )
        delta_g = delta_f / beta
        pair_results.append(
            {
                "state_a": state,
                "state_b": state + 1,
                "delta_g_kj_mol": delta_g,
                "uncertainty_kj_mol": uncertainty,
                "overlap": overlap,
                "forward_samples": len(forward),
                "reverse_samples": len(reverse),
            }
        )
        total += delta_g
    variance = sum(_variance_of_mean(response) for response in responses)
    return pair_results, total, math.sqrt(variance) / beta


def _convergence_entry(index, begin, end, delta_g, uncertainty):
    return {
        "index": index,
        "begin_ps": begin,
        "end_ps": end,
        "delta_g_kj_mol": delta_g,
        "uncertainty_kj_mol": uncertainty,
        "delta_g_kcal_mol": delta_g * KJ_TO_KCAL,
        "uncertainty_kcal_mol": uncertainty * KJ_TO_KCAL,
    }


def run(args):
    if args.begin < 0:
        raise ValueError("--begin must be non-negative")
    if args.end is not None and args.end <= args.begin:
        raise ValueError("--end must be greater than --begin")
    if args.subsample <= 0:
        raise ValueError("--subsample must be positive")
    if args.ntomp <= 0:
        raise ValueError("--ntomp must be positive")
    convergence_blocks = getattr(args, "convergence_blocks", 0)
    if convergence_blocks == 1 or convergence_blocks < 0:
        raise ValueError("--convergence-blocks must be 0 or at least 2")

    base, manifest = load_fep_manifest(args.path)
    if manifest.get("workflow") != "fep-rest":
        raise ValueError("Manifest is not a FEP/REST calculation")
    output_path = (
        Path(args.output).expanduser() if args.output else base / "fep_rest_result.json"
    )
    sources = begin_leg_analysis(args.path, base, manifest, output_path)
    temperature = float(manifest["physical_temperature"])
    args.gmx = args.gmx or manifest.get("gmx_executable", "gmx_mpi")
    if "/" in str(args.gmx):
        args.gmx = str(Path(args.gmx).expanduser().absolute())
    deffnm = manifest["deffnm"]
    windows = manifest["windows"]
    # The reruns below evaluate energies, so the same releases are excluded.
    require_correct_lj_pme(args.gmx, [], lj_pme=manifest.get("lj_pme"))
    trajectories = [
        (base / window["directory"] / f"{deffnm}.trr").resolve() for window in windows
    ]
    tprs = [
        (base / window["directory"] / f"{deffnm}.tpr").resolve() for window in windows
    ]
    for path in [*trajectories, *tprs]:
        if not path.is_file():
            raise FileNotFoundError(f"FEP/REST input not found: {path}")

    allow_partial = getattr(args, "allow_partial", False)
    statuses = verify_fep_windows(args.gmx, base, manifest, allow_partial=allow_partial)
    rerun_root = base / "rerun_energy"
    engine = _engine_identity(args.gmx)
    digest = cache(fingerprint)
    energy_paths = {}
    for simulation in range(len(windows)):
        evaluation_states = {
            simulation,
            max(0, simulation - 1),
            min(len(windows) - 1, simulation + 1),
        }
        for evaluation in sorted(evaluation_states):
            energy_paths[(simulation, evaluation)] = _rerun_energy(
                args,
                trajectories[simulation],
                tprs[evaluation],
                rerun_root / f"sim_{simulation:03d}_eval_{evaluation:03d}",
                engine,
                digest,
            )
    start, stop, partial = sample_range(
        statuses,
        ((simulation, path) for (simulation, _), path in energy_paths.items()),
        args.begin,
        args.end,
        allow_partial=allow_partial,
        rerun=True,
    )
    ranges = (
        convergence_ranges(
            energy_paths.values(),
            start,
            stop,
            convergence_blocks,
        )
        if convergence_blocks
        else None
    )
    analysis_begin = ranges["effective_begin_ps"] if ranges else start
    analysis_end = ranges["effective_end_ps"] if ranges else stop

    pair_results, delta_g, uncertainty = _calculate_bar(
        energy_paths,
        len(windows),
        temperature,
        analysis_begin,
        analysis_end,
        args.subsample,
    )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output = {
        "partial": partial,
        "method": "neighbor BAR from cross-Hamiltonian reruns",
        "workflow": "fep-rest",
        "mode": "transform",
        "rbfe": manifest.get("rbfe"),
        "temperature_k": temperature,
        "delta_g_kj_mol": delta_g,
        "uncertainty_kj_mol": uncertainty,
        "delta_g_kcal_mol": delta_g * KJ_TO_KCAL,
        "uncertainty_kcal_mol": uncertainty * KJ_TO_KCAL,
        "begin_ps": analysis_begin,
        "end_ps": analysis_end,
        "subsample": args.subsample,
        "pairs": pair_results,
    }
    if convergence_blocks:
        block_estimates = []
        cumulative_estimates = []
        for index, (range_begin, range_end) in enumerate(ranges["blocks"]):
            _pairs, value, error = _calculate_bar(
                energy_paths,
                len(windows),
                temperature,
                range_begin,
                range_end,
                args.subsample,
            )
            block_estimates.append(
                _convergence_entry(index, range_begin, range_end, value, error)
            )
        for index, (range_begin, range_end) in enumerate(ranges["cumulative"][:-1]):
            _pairs, value, error = _calculate_bar(
                energy_paths,
                len(windows),
                temperature,
                range_begin,
                range_end,
                args.subsample,
            )
            cumulative_estimates.append(
                _convergence_entry(index, range_begin, range_end, value, error)
            )
        final_begin, final_end = ranges["cumulative"][-1]
        cumulative_estimates.append(
            _convergence_entry(
                convergence_blocks - 1,
                final_begin,
                final_end,
                delta_g,
                uncertainty,
            )
        )
        output["convergence"] = {
            "effective_begin_ps": ranges["effective_begin_ps"],
            "effective_end_ps": ranges["effective_end_ps"],
            "block_estimates": block_estimates,
            "cumulative_estimates": cumulative_estimates,
        }
    write_leg_result(output_path, output, sources)
    LOGGER.info(
        "FEP/REST Delta G = %.3f +/- %.3f kJ/mol",
        delta_g,
        uncertainty,
    )
    return output
