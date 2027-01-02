import json
import os
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

from mdtbx.utils import run_fep
from mdtbx.utils.fep import hrex_input, preparation_hashes
from mdtbx.utils.paths import fingerprint


pytestmark = pytest.mark.usefixtures("fep_tpr_parameters")


@pytest.fixture(autouse=True)
def executables(tmp_path, monkeypatch):
    for name in ("gmx", "gmx_mpi", "mpirun", "srun"):
        (tmp_path / name).write_text("unused")
        (tmp_path / name).chmod(0o755)
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ["PATH"])


def _plumed(base):
    file = base / "plumed.dat"
    file.write_text(hrex_input(10))
    return dict(
        workflow="fep-rest",
        plumed_file=file.name,
        plumed_sha256=fingerprint(file),
        plumed_stride=10,
    )


def _fep_setup(tmp_path, count=3):
    base = tmp_path / "fep"
    base.mkdir()
    windows = []
    for index in range(count):
        name = f"lambda_{index:03d}"
        directory = base / name
        directory.mkdir()
        (directory / "fep.tpr").write_text("tpr")
        (directory / "fep.grompp.log").write_text(f"grompp {index}")
        windows.append(
            {
                "index": index,
                "directory": directory.name,
                **preparation_hashes(directory / "fep.tpr"),
            }
        )
    manifest = {
        "schema_version": 1,
        "prepared": True,
        "mode": "decouple",
        "deffnm": "fep",
        "windows": windows,
    }
    (base / "fep_manifest.json").write_text(json.dumps(manifest))
    return base


def _outputs(directory):
    index = int(directory.name.split("_")[-1])
    (directory / "fep.xvg").write_text("samples")
    (directory / "fep.trr").write_text("trajectory")
    (directory / "fep.log").write_text(
        f"Input Parameters:\n   integrator = md\n   init-step = 0\n   dt = 0.1\n   nsteps = 10\n   init-lambda-state = {index}\n\n"
        " Step Time\n 10 1.0\nFinished mdrun\n"
    )
    (directory / "fep.edr").write_text("energy")
    (directory / "fep.cpt").write_text("checkpoint")


def _capture_mdrun(monkeypatch):
    calls = []

    def simulate(command, **kwargs):
        calls.append((command, kwargs))
        if "mdrun" not in command:
            return
        if "-multidir" in command:
            for name in command[command.index("-multidir") + 1 : command.index("-s")]:
                _outputs(Path(name))
        else:
            _outputs(kwargs["cwd"])

    monkeypatch.setattr(run_fep, "run_cmd", simulate)
    return calls


def _args(base, **overrides):
    values = {
        "path": str(base),
        "start_window": 0,
        "end_window": None,
        "multidir": False,
        "replex": 0,
        "ntmpi": None,
        "ntomp": None,
        "maxh": None,
        "nsteps": None,
        "no_continue": False,
        "gmx": "gmx",
        "mpi_launcher": None,
        "gpu_offload": False,
    }
    values.update(overrides)
    return SimpleNamespace(**values)


def test_run_selected_windows_sequentially_and_continues(tmp_path, monkeypatch):
    base = _fep_setup(tmp_path)
    _outputs(base / "lambda_001")
    (base / "lambda_001/fep.mdrun.log").write_text("previous diagnostics\n")
    run_fep.record_window(
        json.loads((base / "fep_manifest.json").read_text()), base / "lambda_001", 1
    )
    calls = _capture_mdrun(monkeypatch)

    run_fep.run(
        _args(
            base,
            start_window=1,
            end_window=2,
            ntomp=2,
            nsteps=10,
        )
    )

    assert len(calls) == 2
    assert calls[0][1]["cwd"] == (base / "lambda_001").resolve()
    assert calls[0][0][-2:] == ["-cpi", "fep.cpt"]
    assert "-cpi" not in calls[1][0]
    assert "previous diagnostics" in (base / "lambda_001/fep.mdrun.log").read_text()
    assert calls[0][0][calls[0][0].index("-ntomp") + 1] == "2"
    assert calls[0][0][calls[0][0].index("-nsteps") + 1] == "10"


def test_multidir_uses_one_mdrun_invocation(tmp_path, monkeypatch):
    base = _fep_setup(tmp_path)
    calls = _capture_mdrun(monkeypatch)

    run_fep.run(_args(base, multidir=True, replex=100))

    assert len(calls) == 1
    command = calls[0][0]
    assert command[:6] == ["mpirun", "-np", "3", "gmx", "mdrun", "-multidir"]
    assert "-replex" in command
    assert command[command.index("-replex") + 1] == "100"


def test_gpu_offload_adds_validated_gromacs_options(tmp_path, monkeypatch):
    base = _fep_setup(tmp_path)
    calls = _capture_mdrun(monkeypatch)

    run_fep.run(_args(base, gpu_offload=True))

    command = calls[0][0]
    assert command[command.index("-nb") + 1] == "gpu"
    assert command[command.index("-pme") + 1] == "gpu"
    assert command[command.index("-update") + 1] == "cpu"


def test_multidir_rejects_partial_checkpoint_set(tmp_path):
    base = _fep_setup(tmp_path)
    (base / "lambda_000" / "fep.cpt").write_text("checkpoint")

    with pytest.raises(ValueError, match="All selected windows"):
        run_fep.run(_args(base, multidir=True))


def test_run_rejects_invalid_window_range(tmp_path):
    base = _fep_setup(tmp_path)

    with pytest.raises(ValueError, match="Window range"):
        run_fep.run(_args(base, start_window=2, end_window=1))


def test_fep_rest_adds_plumed_hrex_options(tmp_path, monkeypatch):
    base = _fep_setup(tmp_path)
    manifest_path = base / "fep_manifest.json"
    manifest = json.loads(manifest_path.read_text())
    plumed = base / "plumed.dat"
    manifest.update(_plumed(base), gmx_executable="gmx_mpi")
    manifest_path.write_text(json.dumps(manifest))
    calls = _capture_mdrun(monkeypatch)

    run_fep.run(_args(base, multidir=True, replex=100, gmx=None))

    control, command = [call[0] for call in calls]
    assert control[1].endswith("check_hrex.sh")
    assert control[2:] == ["gmx_mpi", "mpirun", "-np", "2"]
    assert command[:5] == ["mpirun", "-np", "3", "gmx_mpi", "mdrun"]
    assert "-plumed" in command
    assert command[command.index("-plumed") + 1] == str(plumed.resolve())
    assert "-hrex" in command
    assert command[command.index("-dlb") + 1] == "no"

    plumed.write_text(plumed.read_text() + "r: RESTRAINT ARG=p.x AT=1.5 KAPPA=10\n")
    with pytest.raises(ValueError, match="PLUMED input changed"):
        run_fep.run(_args(base, multidir=True, replex=100, gmx=None))
    assert len(calls) == 2


def test_fep_rest_accepts_scheduler_launcher_template(tmp_path, monkeypatch):
    base = _fep_setup(tmp_path)
    manifest_path = base / "fep_manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest.update(_plumed(base))
    manifest_path.write_text(json.dumps(manifest))
    calls = _capture_mdrun(monkeypatch)

    run_fep.run(
        _args(
            base,
            multidir=True,
            replex=100,
            ntmpi=6,
            mpi_launcher="srun --ntasks {ntmpi}",
        )
    )

    control, command = [call[0] for call in calls]
    assert control[-3:] == ["srun", "--ntasks", "2"]
    assert command[:4] == ["srun", "--ntasks", "6", "gmx"]
    assert "-ntmpi" not in command


def test_fep_rest_rejects_incompatible_external_rank_count(tmp_path):
    base = _fep_setup(tmp_path)
    manifest_path = base / "fep_manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["workflow"] = "fep-rest"
    manifest_path.write_text(json.dumps(manifest))

    with pytest.raises(ValueError, match="multiple"):
        run_fep.run(_args(base, multidir=True, replex=100, ntmpi=4))


def test_fep_rest_requires_exchange(tmp_path):
    base = _fep_setup(tmp_path)
    manifest_path = base / "fep_manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["workflow"] = "fep-rest"
    manifest_path.write_text(json.dumps(manifest))

    with pytest.raises(ValueError, match="--multidir"):
        run_fep.run(_args(base))


def test_stops_at_first_incomplete_window(tmp_path, monkeypatch):
    base = _fep_setup(tmp_path)
    calls = []

    def stop(command, cwd, **kwargs):
        calls.append(command)
        _outputs(cwd)
        path = cwd / "fep.log"
        path.write_text(path.read_text().replace("10 1.0", "5 0.5"))

    monkeypatch.setattr(run_fep, "run_cmd", stop)
    with pytest.raises(RuntimeError, match="expected step 10, last step 5"):
        run_fep.run(_args(base, maxh=0.001))
    assert len(calls) == 1


def test_multidir_diagnostics_follow_each_window(tmp_path, monkeypatch):
    base = _fep_setup(tmp_path)

    def warning(command, **kwargs):
        for directory in base.glob("lambda_*"):
            _outputs(directory)
        kwargs["stderr"].write(
            "Water molecule starting at atom 10 can not be settled.\n"
        )

    monkeypatch.setattr(run_fep, "run_cmd", warning)
    with pytest.raises(RuntimeError, match="Numerical warning"):
        run_fep.run(_args(base, multidir=True))
    logs = list(base.glob("lambda_*/fep.mdrun.log"))
    assert len(logs) == 3
    assert all("settled" in p.read_text() for p in logs)
    monkeypatch.setattr(run_fep, "run_cmd", lambda *a, **kw: None)
    run_fep.run(_args(base, multidir=True, no_continue=True))
    assert all(not p.read_text() for p in logs)


def test_hrex_control_failure_prevents_mdrun(tmp_path, monkeypatch):
    base = _fep_setup(tmp_path)
    path = base / "fep_manifest.json"
    data = json.loads(path.read_text())
    data.update(_plumed(base))
    path.write_text(json.dumps(data))

    def fail(command, **kwargs):
        assert command[1].endswith("check_hrex.sh")
        raise RuntimeError("HREX control failed")

    monkeypatch.setattr(run_fep, "run_cmd", fail)
    with pytest.raises(RuntimeError, match="HREX control"):
        run_fep.run(_args(base, multidir=True, replex=10))
    assert not list(base.glob("lambda_*/fep.mdrun.log"))


@pytest.mark.parametrize(
    "failure", [subprocess.CalledProcessError(1, "mdrun"), KeyboardInterrupt()]
)
def test_multidir_failed_restart_preserves_every_stderr(tmp_path, monkeypatch, failure):
    base = _fep_setup(tmp_path)
    manifest = json.loads((base / "fep_manifest.json").read_text())
    for i, d in enumerate(sorted(base.glob("lambda_*"))):
        _outputs(d)
        (d / "fep.mdrun.log").write_text(f"first {i}")
        run_fep.record_window(manifest, d, i)

    def failed(command, **kwargs):
        kwargs["stderr"].write("LINCS WARNING\n")
        raise failure

    monkeypatch.setattr(run_fep, "run_cmd", failed)
    with pytest.raises(type(failure)):
        run_fep.run(_args(base, multidir=True))
    for i, d in enumerate(sorted(base.glob("lambda_*"))):
        assert (d / "fep.mdrun.log").read_text() == f"first {i}\nLINCS WARNING\n"


def test_changed_samples_are_rejected_before_resume(tmp_path, monkeypatch):
    base = _fep_setup(tmp_path)
    directory = base / "lambda_000"
    _outputs(directory)
    (directory / "fep.mdrun.log").write_text("first run\n")
    run_fep.record_window(
        json.loads((base / "fep_manifest.json").read_text()), directory, 0
    )
    (directory / "fep.xvg").write_text("different")
    monkeypatch.setattr(
        run_fep, "run_cmd", lambda *a, **kw: pytest.fail("should not run")
    )
    with pytest.raises(ValueError, match="Changed window output"):
        run_fep.run(_args(base))


@pytest.mark.parametrize("launcher", ["missing-launcher", "mpirun"])
@pytest.mark.parametrize("no_continue", [False, True])
def test_failed_exec_keeps_completed_window(tmp_path, launcher, no_continue):
    base = _fep_setup(tmp_path)
    manifest = json.loads((base / "fep_manifest.json").read_text())
    before = {}
    for i, d in enumerate(sorted(base.glob("lambda_*"))):
        _outputs(d)
        (d / "fep.mdrun.log").write_text("previous log")
        run_fep.record_window(manifest, d, i)
        for path in d.iterdir():
            before[path] = path.read_bytes()
    with pytest.raises(OSError):
        run_fep.run(
            _args(
                base,
                multidir=True,
                mpi_launcher=str(tmp_path / launcher),
                no_continue=no_continue,
            )
        )
    assert all(path.read_bytes() == data for path, data in before.items())


def test_preparation_failure_keeps_earlier_completion(tmp_path):
    base = _fep_setup(tmp_path)
    path = base / "fep_manifest.json"
    manifest = json.loads(path.read_text())
    manifest["windows"][1]["tpr_sha256"] = "different"
    path.write_text(json.dumps(manifest))
    first = base / "lambda_000"
    _outputs(first)
    (first / "fep.mdrun.log").write_text("saved")
    run_fep.record_window(manifest, first, 0)
    with pytest.raises(ValueError, match="TPR changed"):
        run_fep.run(_args(base, multidir=True, no_continue=True))
    assert run_fep.verify_window_record(manifest, first, 0)


@pytest.mark.parametrize(
    "change", ["deferred", "missing_hash", "grompp", "cpt", "edr", "unrecorded"]
)
def test_preflight_rejects_bad_last_window_before_launch(tmp_path, monkeypatch, change):
    base = _fep_setup(tmp_path)
    path = base / "fep_manifest.json"
    manifest = json.loads(path.read_text())
    last = base / "lambda_002"
    if change == "deferred":
        manifest["prepared"] = False
    elif change == "missing_hash":
        del manifest["windows"][-1]["tpr_sha256"]
    elif change == "grompp":
        (last / "fep.grompp.log").write_text("another window")
    elif change == "unrecorded":
        (last / "fep.log").write_text("aborted")
    else:
        _outputs(last)
        (last / "fep.mdrun.log").write_text("saved")
        run_fep.record_window(manifest, last, 2)
        (last / f"fep.{change}").unlink()
    path.write_text(json.dumps(manifest))
    calls = _capture_mdrun(monkeypatch)
    with pytest.raises((ValueError, FileNotFoundError)):
        run_fep.run(_args(base))
    assert calls == []
    assert not (base / "lambda_000/fep.run.json").exists()


@pytest.mark.parametrize("multidir", [False, True])
@pytest.mark.parametrize("started", [False, True])
def test_nonzero_launcher_exit_preserves_only_unchanged_runs(
    tmp_path, monkeypatch, multidir, started
):
    base = _fep_setup(tmp_path)
    manifest = json.loads((base / "fep_manifest.json").read_text())
    dirs = sorted(base.glob("lambda_*"))
    for i, directory in enumerate(dirs):
        _outputs(directory)
        (directory / "fep.mdrun.log").write_text(f"original {i}")
        run_fep.record_window(manifest, directory, i)

    def fail(command, **kwargs):
        kwargs["stderr"].write("MPI launch failed\n")
        if started:
            (dirs[0] / "fep.edr").write_text("new energy")
        raise subprocess.CalledProcessError(1, command)

    monkeypatch.setattr(run_fep, "run_cmd", fail)
    with pytest.raises(subprocess.CalledProcessError):
        run_fep.run(_args(base, multidir=multidir, mpi_launcher="mpirun --bad"))
    for i, directory in enumerate(dirs):
        changed = started and (i == 0 or multidir)
        assert run_fep.verify_window_record(
            manifest, directory, i, allow_pending=True
        ) == (not changed)
        assert (
            "MPI launch failed" in (directory / "fep.mdrun.log").read_text()
        ) == changed
    if not started:
        assert "MPI launch failed" in (dirs[0] / "fep.launch-failed.log").read_text()
