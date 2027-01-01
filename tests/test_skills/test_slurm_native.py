"""Optional native checks of the copy-ready Slurm runner."""

import hashlib
import os
from pathlib import Path
import re
import subprocess

import pytest


GROMACS = os.environ.get("MDTBX_TEST_GROMACS")
RUNNER = Path(__file__).parents[2] / "src/mdtbx/skills/md-run/scripts/run_slurm.sh"
pytestmark = pytest.mark.skipif(not GROMACS, reason="Set MDTBX_TEST_GROMACS")


def run(command, directory, environment=None, check=True):
    env = os.environ.copy()
    for key in (
        "SLURM_SUBMIT_DIR",
        "SYSTEM_DIR",
        "OMP_NUM_THREADS",
        "STOP_AFTER",
        "PRODUCTION_SEGMENTS",
        "PRODUCTION_PREFIX",
        "MAXWARN",
        "MINIMIZATION_GROMACS_BIN",
    ):
        env.pop(key, None)
    return subprocess.run(
        command,
        cwd=directory,
        env={**env, **(environment or {})},
        text=True,
        capture_output=True,
        check=check,
    )


def prepare(directory, restrained):
    atoms = [(x, y, z) for x in (0.8, 2.2) for y in (0.8, 2.2) for z in (0.8, 2.2)]
    gro = "Native runner validation\n8\n"
    for index, (x, y, z) in enumerate(atoms, 1):
        gro += f"{index:5d}{'ARG':<5}{'AR':>5}{index:5d}{x:8.3f}{y:8.3f}{z:8.3f}\n"
    (directory / "gmx.gro").write_text(gro + "3.00000 3.00000 3.00000\n")
    (directory / "index.ndx").write_text("[ System ]\n1 2 3 4 5 6 7 8\n")
    (directory / "restraints.itp").write_text(
        "[ position_restraints ]\n1 1 100 100 100\n"
    )
    (directory / "gmx.top").write_text(
        "[ defaults ]\n1 2 yes 1 1\n[ atomtypes ]\nAR 39.948 0 A 0.34 0.997\n"
        "[ moleculetype ]\nARG 1\n[ atoms ]\n1 AR 1 ARG AR 1 0 39.948\n"
        '#ifdef POSRES\n#include "restraints.itp"\n#endif\n'
        "[ system ]\nNative runner validation\n[ molecules ]\nARG 8\n"
    )
    common = (
        "cutoff-scheme = Verlet\nnstlist = 10\nrlist = 0.8\n"
        "coulombtype = Cut-off\nrcoulomb = 0.8\nrvdw = 0.8\n"
        "constraints = none\nnstlog = 20\nnstenergy = 20\nnstxout-compressed = 20\n"
    )
    (directory / "mini.mdp").write_text(
        common + "integrator = steep\nnsteps = 2000\nemtol = 1000\n"
    )
    dynamics = (
        common + "integrator = md\ndt = 0.001\nnsteps = 200\n"
        "tcoupl = v-rescale\ntc-grps = System\ntau-t = 0.1\nref-t = 310\n"
        "pcoupl = C-rescale\npcoupltype = isotropic\ntau-p = 0.5\n"
        "compressibility = 0.001\nref-p = 50\nrefcoord-scaling = com\n"
    )
    for stage in ("eq1", "eq2", "eq3", "eq4", "eq5", "eq6", "prd"):
        mdp = dynamics + ("define = -DPOSRES\n" if restrained else "")
        mdp += (
            "gen-vel = yes\ngen-seed = 42\n"
            if stage == "eq1"
            else "continuation = yes\n"
        )
        (directory / f"{stage}.mdp").write_text(mdp)
    runner = RUNNER.read_text().replace("MDRUN_LAUNCHER=(srun)", "MDRUN_LAUNCHER=()")
    options = "(-ntmpi 1 -ntomp 1 -nb cpu -pme cpu -bonded cpu -update cpu)"
    runner = re.sub(r"(?m)^MDRUN_OPTIONS=.*$", f"MDRUN_OPTIONS={options}", runner)
    runner = re.sub(
        r"(?m)^MINIMIZATION_OPTIONS=.*$", f"MINIMIZATION_OPTIONS={options}", runner
    )
    (directory / "run_slurm.sh").write_text(runner)


def reference_metadata(directory, stage):
    text = run([GROMACS, "dump", "-s", f"{stage}.tpr"], directory).stdout
    com = re.search(r"posres-com\[\s*0\]=\{([^}]+)\}", text)
    references = re.findall(r"posres_xA\[\s*\d+\]=\{([^}]+)\}", text)

    def values(row):
        return tuple(float(value) for value in row.split(","))

    return values(com[1]) if com else (), [values(row) for row in references]


@pytest.mark.parametrize("restrained", [False, True])
def test_native_segments_and_restart(tmp_path, restrained):
    prepare(tmp_path, restrained)
    environment = {
        "GROMACS_BIN": GROMACS,
        "MINIMIZATION_GROMACS_BIN": GROMACS,
        "SLURM_JOB_ID": "native-test",
        "PRODUCTION_SEGMENTS": "2",
    }
    result = run(["bash", "run_slurm.sh"], tmp_path, environment, check=False)
    if result.returncode:
        logs = "\n".join(
            path.read_text()[-4000:] for path in tmp_path.glob("*.grompp.log")
        )
        pytest.fail(result.stderr[-5000:] + logs)
    starts = [
        re.search(
            r"init-step\s*=\s*(\d+)",
            run([GROMACS, "dump", "-s", name], tmp_path).stdout,
        )[1]
        for name in ("prd1.tpr", "prd2.tpr")
    ]
    assert starts == ["0", "200"]
    if restrained:
        first_com, first = reference_metadata(tmp_path, "prd1")
        second_com, second = reference_metadata(tmp_path, "prd2")
        assert first and len(first) == len(second)
        assert first_com == pytest.approx(second_com, abs=0.0005)
        for before, after in zip(first, second):
            assert before == pytest.approx(after, abs=0.0015)
        assert (tmp_path / "prd2.reference.gro").is_file()
    else:
        assert not (tmp_path / "prd2.reference.gro").exists()
    tprs = {
        path: (hashlib.sha256(path.read_bytes()).hexdigest(), path.stat().st_mtime_ns)
        for path in tmp_path.glob("*.tpr")
    }
    result = run(["bash", "run_slurm.sh"], tmp_path, environment)
    assert result.stdout.count("already complete, checksums verified") == 9
    for path, (digest, modified) in tprs.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
        assert path.stat().st_mtime_ns == modified
    for name in ("prd1.xtc", "prd2.edr"):
        output = tmp_path / name
        saved = output.rename(tmp_path / (name + ".saved"))
        result = run(["bash", "run_slurm.sh"], tmp_path, environment, check=False)
        assert result.returncode != 0
        assert "Changed completed outputs" in result.stderr
        saved.rename(output)
    with (tmp_path / "prd.mdp").open("a") as handle:
        handle.write("; A changed protocol must not reuse the old TPR.\n")
    result = run(["bash", "run_slurm.sh"], tmp_path, environment, check=False)
    assert result.returncode != 0
    assert "Inputs changed for prd1" in result.stderr


def test_review_boundary_and_interrupted_minimization(tmp_path):
    prepare(tmp_path, False)
    environment = {
        "GROMACS_BIN": GROMACS,
        "SLURM_JOB_ID": "native-test",
        "STOP_AFTER": "mini",
    }
    run(["bash", "run_slurm.sh"], tmp_path, environment)
    assert not (tmp_path / "eq1.tpr").exists()
    (tmp_path / "mini.outputs.sha256").unlink()
    (tmp_path / "mini.gro").unlink()
    (tmp_path / "mini.log").write_text("Interrupted\n")
    script = tmp_path / "run_slurm.sh"
    script.write_text(script.read_text().replace("24:00:00", "36:00:00"))
    environment["STOP_AFTER"] = "eq1"
    result = run(["bash", "run_slurm.sh"], tmp_path, environment)
    assert "restarting from the verified TPR" in result.stdout
    assert (tmp_path / "mini.gro").exists()
    assert (tmp_path / "eq1.outputs.sha256").exists()
    assert not (tmp_path / "eq2.tpr").exists()


def test_nested_include_is_verified_on_restart(tmp_path, monkeypatch):
    monkeypatch.setenv("SLURM_SUBMIT_DIR", str(tmp_path.parent))
    monkeypatch.setenv("OMP_NUM_THREADS", "8")
    prepare(tmp_path, True)
    nested = tmp_path / "toppar"
    nested.mkdir()
    (tmp_path / "restraints.itp").rename(nested / "atoms.itp")
    (tmp_path / "restraints.itp").write_text('#include "toppar/atoms.itp"\n')
    environment = {
        "GROMACS_BIN": GROMACS,
        "SLURM_JOB_ID": "native-test",
        "STOP_AFTER": "eq1",
    }
    command = ["bash", "run_slurm.sh"]
    run(command, tmp_path, environment)
    assert run(command, tmp_path, environment).stdout.count("checksums verified") == 2
    (nested / "atoms.itp").write_text("[ position_restraints ]\n1 1 200 200 200\n")
    changed = run(command, tmp_path, environment, check=False)
    assert changed.returncode != 0
    assert "Inputs changed" in changed.stderr
    (nested / "atoms.itp").unlink()
    missing = run(command, tmp_path, environment, check=False)
    assert missing.returncode != 0
    assert "Cannot resolve include" in missing.stderr


def test_native_unconverged_minimization_is_not_complete(tmp_path):
    prepare(tmp_path, False)
    lines = (tmp_path / "gmx.gro").read_text().splitlines()
    lines[3] = lines[3][:36] + f"{1.15:8.3f}"
    (tmp_path / "gmx.gro").write_text("\n".join(lines) + "\n")
    mdp = (tmp_path / "mini.mdp").read_text()
    (tmp_path / "mini.mdp").write_text(
        mdp.replace("nsteps = 2000", "nsteps = 1").replace(
            "emtol = 1000", "emtol = 1e-12"
        )
    )
    environment = {
        "GROMACS_BIN": GROMACS,
        "MINIMIZATION_GROMACS_BIN": GROMACS,
        "SLURM_JOB_ID": "native-test",
        "PRODUCTION_SEGMENTS": "2",
    }
    for _ in range(2):
        result = run(["bash", "run_slurm.sh"], tmp_path, environment, check=False)
        assert result.returncode != 0
        assert "Minimization did not reach" in result.stderr
        assert (tmp_path / "mini.gro").exists()
        assert not (tmp_path / "mini.outputs.sha256").exists()
        assert not (tmp_path / "eq1.tpr").exists()


def test_runtime_warning_on_stderr_blocks_completion(tmp_path):
    prepare(tmp_path, False)
    wrapper = tmp_path / "gromacs-wrapper"
    wrapper.write_text(
        '#!/usr/bin/env bash\n"${MDTBX_TEST_GROMACS:?}" "$@"\nstatus=$?\n'
        'printf "GROMACS reminds you: a word like infinity here\\n" >&2\n'
        'if [[ "$1" == mdrun && "$*" == *"-deffnm eq1"* ]]; then\n'
        '    printf "LINCS WARNING\\n" >&2\nfi\nexit "$status"\n'
    )
    wrapper.chmod(0o755)
    result = run(
        ["bash", "run_slurm.sh"],
        tmp_path,
        {
            "GROMACS_BIN": str(wrapper),
            "MINIMIZATION_GROMACS_BIN": str(wrapper),
            "SLURM_JOB_ID": "native-test",
        },
        check=False,
    )
    assert result.returncode != 0
    assert "Numerical warning in eq1" in result.stderr
    assert (tmp_path / "eq1.gro").is_file()
    assert not (tmp_path / "eq1.outputs.sha256").exists()
    assert not (tmp_path / "eq2.tpr").exists()


def test_native_fep_completion_and_extension(tmp_path):
    from mdtbx.utils.fep import verify_fep_window
    from mdtbx.utils.gmx_log import IncompleteRunError

    prepare(tmp_path, False)
    stage = tmp_path / "eq1.mdp"
    stage.write_text(
        stage.read_text()
        + "free-energy = yes\nfep-lambdas = 0 1\ninit-lambda-state = 0\nnstcalcenergy = 10\nnstdhdl = 10\n"
    )
    run(
        [
            GROMACS,
            "grompp",
            "-c",
            "gmx.gro",
            "-p",
            "gmx.top",
            "-f",
            "eq1.mdp",
            "-o",
            "fep.tpr",
        ],
        tmp_path,
    )
    command = [
        GROMACS,
        "mdrun",
        "-deffnm",
        "fep",
        "-ntmpi",
        "1",
        "-ntomp",
        "1",
        "-nb",
        "cpu",
    ]
    run(command + ["-nsteps", "100"], tmp_path)
    with pytest.raises(IncompleteRunError, match="expected step 200, last step 100"):
        verify_fep_window(GROMACS, tmp_path, "fep", 0)
    run(command + ["-cpi", "fep.cpt", "-nsteps", "200"], tmp_path)
    status = verify_fep_window(GROMACS, tmp_path, "fep", 0)
    assert status["target_step"] == status["last_step"] == 300
