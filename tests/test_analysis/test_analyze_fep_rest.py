import os
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from mdtbx.analysis import analyze_fep_rest
from mdtbx.utils.fep import preparation_hashes, hrex_input, record_window
from mdtbx.utils.paths import fingerprint


pytestmark = pytest.mark.usefixtures("fep_tpr_parameters")


def _energy(path, values):
    path.write_text(
        '@ title "Potential"\n'
        + "".join(f"{index}.0 {value}\n" for index, value in enumerate(values))
    )
    return path


def test_calculate_bar_uses_cross_hamiltonian_energies(tmp_path):
    paths = {
        (0, 0): _energy(tmp_path / "00.xvg", [0.0, 1.0, 2.0]),
        (0, 1): _energy(tmp_path / "01.xvg", [2.0, 3.0, 4.0]),
        (1, 1): _energy(tmp_path / "11.xvg", [5.0, 6.0, 7.0]),
        (1, 0): _energy(tmp_path / "10.xvg", [3.0, 4.0, 5.0]),
    }

    pairs, total, uncertainty = analyze_fep_rest._calculate_bar(
        paths,
        2,
        300.0,
        0.0,
        None,
        1,
    )

    assert total == pytest.approx(2.0)
    assert uncertainty == pytest.approx(0.0, abs=1e-7)
    assert pairs[0]["forward_samples"] == 3


@pytest.mark.parametrize(
    "change",
    [
        "trajectory",
        "tpr",
        "engine",
        "library",
        "versioned_library",
        "build",
        "energy",
        "metadata",
        "ntomp",
        "gpu_offload",
        "force",
    ],
)
def test_rerun_cache_checks_contents_and_settings(tmp_path, monkeypatch, change):
    engine = tmp_path / "bin/engine"
    name = (
        "libgromacs_mpi.so.10.0.0"
        if change == "versioned_library"
        else "libgromacs_mpi.so"
    )
    library = tmp_path / "lib" / name
    library.parent.mkdir()
    engine.parent.mkdir()
    trajectory = tmp_path / "trajectory.trr"
    tpr = tmp_path / "state.tpr"
    for path in (engine, trajectory, tpr, library):
        path.write_text(path.name)
    engine.chmod(0o755)
    calls = []

    version = "one"

    def fake_run(command, cwd=None, **kwargs):
        if command[1] == "--version":
            return SimpleNamespace(stdout=f"GROMACS version: {version}")
        calls.append(command[1])
        if command[1] == "energy":
            (cwd / command[-1]).write_text("0 1\n")

    monkeypatch.setattr(analyze_fep_rest, "run_cmd", fake_run)
    args = SimpleNamespace(force=False, gmx=str(engine), ntomp=1, gpu_offload=False)
    output = tmp_path / "rerun"

    def rerun():
        return analyze_fep_rest._rerun_energy(
            args, trajectory, tpr, output, analyze_fep_rest._engine_identity(args.gmx)
        )

    potential = rerun()
    assert rerun() == potential
    assert calls == ["mdrun", "energy"]
    files = dict(
        trajectory=trajectory,
        tpr=tpr,
        engine=engine,
        library=library,
        versioned_library=library,
        energy=potential,
        metadata=output / "potential.json",
    )
    if change in files:
        path = files[change]
        mtime = path.stat().st_mtime_ns
        path.write_text("0 2\n")
        os.utime(path, ns=(mtime, mtime))
    elif change == "build":
        version = "two"
    else:
        setattr(args, change, 2 if change == "ntomp" else True)
    assert rerun().read_text() == "0 1\n"
    assert calls == ["mdrun", "energy"] * 2


def test_rerun_energy_invalidates_cache_after_trajectory_update(tmp_path, monkeypatch):
    output_dir = tmp_path / "rerun"
    output_dir.mkdir()
    trajectory = tmp_path / "trajectory.trr"
    tpr = tmp_path / "state.tpr"
    cached = output_dir / "potential.xvg"
    trajectory.write_text("trajectory")
    tpr.write_text("tpr")
    cached.write_text("0 1\n")
    os.utime(cached, ns=(1_000_000_000, 1_000_000_000))
    os.utime(trajectory, ns=(2_000_000_000, 2_000_000_000))
    calls = []

    def fake_run(command, cwd=None, **_kwargs):
        calls.append(command)
        if command[1] == "energy":
            Path(cwd, command[command.index("-o") + 1]).write_text("0 2\n")

    monkeypatch.setattr(analyze_fep_rest, "run_cmd", fake_run)
    args = type(
        "Args",
        (),
        {"force": False, "gmx": "gmx_mpi", "gpu_offload": False, "ntomp": 1},
    )()

    analyze_fep_rest._rerun_energy(
        args, trajectory, tpr, output_dir, {"executable": "mock"}
    )

    assert [command[1] for command in calls] == ["mdrun", "energy"]


def test_rerun_energy_sets_openmp_threads(tmp_path, monkeypatch):
    output_dir = tmp_path / "rerun"
    calls = []

    def fake_run(command, cwd=None, **_kwargs):
        calls.append((command, cwd))
        if command[1] == "mdrun":
            Path(cwd, "rerun.trr").write_text("temporary trajectory")
        elif command[1] == "energy":
            Path(cwd, command[command.index("-o") + 1]).write_text("0 1\n")

    monkeypatch.setattr(analyze_fep_rest, "run_cmd", fake_run)
    args = type(
        "Args",
        (),
        {"force": False, "gmx": "gmx_mpi", "gpu_offload": False, "ntomp": 8},
    )()

    trajectory = tmp_path / "trajectory.trr"
    tpr = tmp_path / "state.tpr"
    trajectory.write_text("trajectory")
    tpr.write_text("tpr")
    analyze_fep_rest._rerun_energy(
        args,
        trajectory,
        tpr,
        output_dir,
        {"executable": "mock"},
    )

    assert calls[0][0][calls[0][0].index("-ntomp") + 1] == "8"
    assert not (output_dir / "rerun.trr").exists()


def test_run_reuses_rerun_energies_for_convergence(tmp_path, monkeypatch):
    windows = []
    for index in range(2):
        directory = tmp_path / f"lambda_{index:03d}"
        directory.mkdir()
        (directory / "rest.trr").write_text("trajectory")
        (directory / "rest.tpr").write_text("tpr")
        (directory / "rest.mdrun.log").write_text("")
        (directory / "rest.log").write_text(
            f"Input Parameters:\n   integrator = md\n   init-step = 0\n   dt = 0.1\n   nsteps = 10\n   init-lambda-state = {index}\n\n"
            " Step Time\n 10 1.0\nFinished mdrun\n"
        )
        (directory / "rest.grompp.log").write_text(f"grompp {index}")
        (directory / "rest.edr").write_text("energy")
        (directory / "rest.cpt").write_text("checkpoint")
        windows.append(
            {
                "index": index,
                "directory": directory.name,
                **preparation_hashes(directory / "rest.tpr"),
            }
        )
    plumed = tmp_path / "plumed.dat"
    plumed.write_text(hrex_input(1))
    (tmp_path / "fep_manifest.json").write_text(
        json.dumps(
            {
                "schema_version": 1,
                "prepared": True,
                "workflow": "fep-rest",
                "mode": "transform",
                "deffnm": "rest",
                "physical_temperature": 300.0,
                "plumed_file": plumed.name,
                "plumed_stride": 1,
                "plumed_sha256": fingerprint(plumed),
                "run_id": "first",
                "rbfe": {"leg": "solvent"},
                "windows": windows,
            }
        )
    )
    manifest = json.loads((tmp_path / "fep_manifest.json").read_text())
    for window in windows:
        record_window(manifest, tmp_path / window["directory"], window["index"])
    energy = tmp_path / "energy.xvg"
    energy.write_text("".join(f"{step / 10} 0\n" for step in range(11)))
    rerun_calls = []
    bar_calls = []

    def fake_rerun(*rerun_args):
        rerun_calls.append(rerun_args)
        return energy

    def fake_bar(_paths, _count, _temperature, begin, end, _subsample):
        bar_calls.append((begin, end))
        return [], float(begin), 0.1

    monkeypatch.setattr(analyze_fep_rest, "_rerun_energy", fake_rerun)
    monkeypatch.setattr(
        analyze_fep_rest, "_engine_identity", lambda gmx: {"executable": "mock"}
    )
    monkeypatch.setattr(analyze_fep_rest, "_calculate_bar", fake_bar)
    args = SimpleNamespace(
        path=str(tmp_path),
        begin=0.0,
        end=None,
        subsample=1,
        output=None,
        gmx="gmx_mpi",
        force=False,
        gpu_offload=False,
        ntomp=1,
        convergence_blocks=2,
    )
    analyze_fep_rest.run(args)

    output = json.loads((tmp_path / "fep_rest_result.json").read_text())
    assert len(rerun_calls) == 4
    assert len(bar_calls) == 4
    assert len(output["convergence"]["block_estimates"]) == 2
    proof = tmp_path / "fep_rest_result.json.verified"
    assert proof.is_file()
    plumed.write_text(plumed.read_text() + "r: RESTRAINT ARG=p.x AT=1.5 KAPPA=10\n")
    with pytest.raises(ValueError, match="PLUMED input changed"):
        analyze_fep_rest.run(args)
    assert not proof.exists()
    assert len(rerun_calls) == 4


def _harmonic_samples(tmp_path, repeat=1):
    """Two harmonic states with k=1 and k=4 kT, so Delta F = ln(4)/2 kT."""
    import numpy as np

    from mdtbx.config import GAS_CONSTANT_KJ

    rt = GAS_CONSTANT_KJ * 300.0
    rng = np.random.default_rng(1)
    paths = {}
    for state, spring in enumerate((1.0, 4.0)):
        x = np.repeat(rng.normal(0.0, spring**-0.5, 4000), repeat)
        for target, target_spring in enumerate((1.0, 4.0)):
            paths[(state, target)] = _energy(
                tmp_path / f"{state}{target}.xvg", rt * 0.5 * target_spring * x**2
            )
    return paths, rt


def test_bar_matches_the_analytic_harmonic_free_energy(tmp_path):
    import math

    paths, rt = _harmonic_samples(tmp_path)

    _pairs, total, error = analyze_fep_rest._calculate_bar(
        paths, 2, 300.0, 0.0, None, 1
    )

    assert 0.0 < error < 0.1
    assert abs(total - rt * math.log(4.0) / 2) < 4 * error


def test_repeated_samples_do_not_shrink_the_bar_uncertainty(tmp_path):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    errors = [
        analyze_fep_rest._calculate_bar(
            _harmonic_samples(tmp_path / name, repeat)[0], 2, 300.0, 0.0, None, 1
        )[2]
        for name, repeat in (("a", 1), ("b", 20))
    ]

    assert errors[1] == pytest.approx(errors[0], rel=0.3)


def test_disjoint_states_are_rejected(tmp_path):
    zero = _energy(tmp_path / "zero.xvg", [0.0] * 3)
    high = _energy(tmp_path / "high.xvg", [1000.0] * 3)
    paths = {(0, 0): zero, (0, 1): high, (1, 1): zero, (1, 0): high}

    with pytest.raises(ValueError, match="overlap"):
        analyze_fep_rest._calculate_bar(paths, 2, 300.0, 0.0, None, 1)


def test_inconsistent_bar_overlap_identifies_pair_and_interval(tmp_path):
    from mdtbx.config import GAS_CONSTANT_KJ

    rt = GAS_CONSTANT_KJ * 310.0
    zero = _energy(tmp_path / "zero.xvg", [0.0] * 4)
    paths = {(i, j): zero for i in range(3) for j in range(3)}
    paths[1, 2] = _energy(tmp_path / "forward.xvg", [0, rt, 2 * rt, 0])
    paths[2, 1] = _energy(tmp_path / "reverse.xvg", [0, 60 * rt, 1000 * rt, 0])
    with pytest.raises(
        ValueError,
        match=r"overlap.*states 1 and 2.*1 to 2 ps.*BAR .* and MBAR .* disagree",
    ):
        analyze_fep_rest._calculate_bar(paths, 3, 310.0, 1.0, 2.0, 1)


def test_overlap_matches_pymbar_for_unequal_sample_counts():
    import numpy as np
    from pymbar.other_estimators import bar, bar_overlap

    forward = np.array([0.3, 0.1, 1.2, -0.5, 0.9])
    reverse = np.array([-0.4, 0.0, 0.5])
    delta_f, overlap = analyze_fep_rest._bar_pair(forward, reverse)
    assert delta_f == pytest.approx(bar(forward, reverse)["Delta_f"])
    assert overlap == pytest.approx(bar_overlap(forward, reverse))


@pytest.mark.parametrize("overlap", [0.0, float("nan"), 0.5 + 0.01j])
def test_invalid_overlap_cannot_produce_a_result(monkeypatch, overlap):
    import numpy as np
    import pymbar

    monkeypatch.setattr(
        pymbar.MBAR, "compute_overlap", lambda self: {"scalar": overlap}
    )
    with pytest.raises(ValueError, match="overlap estimate"):
        analyze_fep_rest._bar_pair(np.array([0.0, 1.0]), np.array([1.0, 0.0]))


def test_non_finite_energies_are_rejected(tmp_path):
    path = _energy(tmp_path / "nan.xvg", [1.0, float("nan"), 3.0])

    with pytest.raises(ValueError, match="Non-finite"):
        analyze_fep_rest._parse_energy_xvg(path)
