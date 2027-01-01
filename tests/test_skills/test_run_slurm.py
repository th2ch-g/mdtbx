import os
import re
import subprocess
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).parents[2]
SKILLS = REPOSITORY_ROOT / "src" / "mdtbx" / "skills"
RUNNER = SKILLS / "md-run" / "scripts" / "run_slurm.sh"
MDP_STAGES = ("mini", "eq1", "eq2", "eq3", "eq4", "eq5", "eq6", "prd")


def run_check(script: Path, working_directory: Path, environment: dict[str, str]):
    merged_environment = dict(os.environ)
    merged_environment.update(environment)
    return subprocess.run(
        ["bash", str(script), "--check"],
        cwd=working_directory,
        env=merged_environment,
        check=True,
        capture_output=True,
        text=True,
    )


def test_the_runner_never_submits_or_deletes():
    text = RUNNER.read_text()

    assert RUNNER.stat().st_mode & 0o111
    assert "set -euo pipefail" in text
    assert re.search(r"^\s*(?:sbatch|pjsub)\b", text, re.MULTILINE) is None
    assert re.search(r"^\s*rm\b", text, re.MULTILINE) is None


def test_membrane_restraint_macros_match_the_templates():
    for stage in ("mini", "eq1", "eq2", "eq3", "eq4", "eq5", "eq6"):
        mdp = (SKILLS / "md-setup/mdp/membrane" / f"{stage}.mdp").read_text()
        assert "-DPOSRES_LIPID" in mdp
        assert "-DPOSRES_LIPID_FC=" in mdp
        expected = "none" if stage == "mini" else "h-bonds"
        assert re.search(rf"^constraints\s*=\s*{expected}$", mdp, re.MULTILINE)


def test_slurm_check_requires_installer_gromacs_without_running_it(tmp_path: Path):
    for filename in (
        "gmx.gro",
        "gmx.top",
        "index.ndx",
        *(f"{stage}.mdp" for stage in MDP_STAGES),
    ):
        (tmp_path / filename).write_text("\n")
    (tmp_path / "prd.mdp").write_text("dt = 0.002 ; ps\nnsteps = 500000\n")
    fake_gromacs = tmp_path / "installer-gmx"
    fake_gromacs.write_text("#!/usr/bin/env bash\nexit 99\n")
    fake_gromacs.chmod(0o755)

    result = run_check(
        RUNNER,
        tmp_path,
        {
            "GROMACS_BIN": str(fake_gromacs),
            "SYSTEM_DIR": str(tmp_path),
            "PRODUCTION_SEGMENTS": "2",
        },
    )

    assert "prd1..prd2" in result.stdout
    assert "2 x 1 ns = 2 ns" in result.stdout
    assert "still contains CHANGE_ME" in result.stdout
    assert not (tmp_path / "mini.tpr").exists()

    script = tmp_path / "run_slurm.sh"
    script.write_text(RUNNER.read_text())
    result = run_check(
        script,
        tmp_path,
        {
            "GROMACS_BIN": str(fake_gromacs),
            "SLURM_SUBMIT_DIR": str(tmp_path.parent),
            "SYSTEM_DIR": "",
        },
    )
    assert f"System directory: {tmp_path}" in result.stdout


def test_slurm_starts_eq1_without_a_minimization_checkpoint():
    text = (RUNNER).read_text()

    assert "run_stage eq1 eq1.mdp mini.gro" in text
    assert "run_stage eq1 eq1.mdp mini.gro mini.cpt" not in text


def test_slurm_uses_previous_structure_as_restraint_reference():
    text = (RUNNER).read_text()

    assert 'if [[ "$stage" =~ ^eq[1-6]$ ]]' in text
    assert 'restraint_reference="$previous_structure"' in text
    assert '-r "$restraint_reference"' in text


def test_slurm_rejects_a_pixi_gromacs_alias(tmp_path: Path):
    for filename in (
        "gmx.gro",
        "gmx.top",
        "index.ndx",
        *(f"{stage}.mdp" for stage in MDP_STAGES),
    ):
        (tmp_path / filename).write_text("\n")
    pixi_gromacs = tmp_path / ".pixi" / "envs" / "default" / "bin" / "gmx"
    pixi_gromacs.parent.mkdir(parents=True)
    pixi_gromacs.write_text("#!/usr/bin/env bash\nexit 99\n")
    pixi_gromacs.chmod(0o755)
    alias = tmp_path / "gmx-alias"
    alias.symlink_to(pixi_gromacs)
    environment = dict(os.environ)
    environment.update(
        {
            "GROMACS_BIN": str(alias),
            "SYSTEM_DIR": str(tmp_path),
        }
    )

    result = subprocess.run(
        ["bash", str(RUNNER), "--check"],
        cwd=tmp_path,
        env=environment,
        capture_output=True,
        text=True,
    )

    assert result.returncode != 0
    assert "Use installer GROMACS" in result.stderr


def test_concurrent_run_stops_before_any_stage(tmp_path):
    for name in ("gmx.gro", "gmx.top", "index.ndx", *(f"{s}.mdp" for s in MDP_STAGES)):
        (tmp_path / name).touch()
    engine = tmp_path / "unused"
    engine.write_text("#!/usr/bin/env bash\nexit 99\n")
    engine.chmod(0o755)
    lock = tmp_path / ".mdtbx.lock"
    lock.mkdir()
    result = subprocess.run(
        ["bash", str(RUNNER)],
        cwd=tmp_path,
        text=True,
        capture_output=True,
        env={
            "PATH": os.environ["PATH"],
            "GROMACS_BIN": str(engine),
            "SYSTEM_DIR": str(tmp_path),
            "SLURM_JOB_ID": "1",
        },
    )
    assert result.returncode and "Cannot lock" in result.stderr
    assert lock.is_dir()
    assert not list(tmp_path.glob("*.sha256"))
