"""Tests for trajectory/opt_perf using small grid-sampled shell commands."""

import json
import types

import pytest


class TestOptPerfRun:
    def _make_args(self, script_path, tmp_path):
        return types.SimpleNamespace(
            command_template=None,
            mdrun_command=(
                f"sh {script_path} {{log_path}} {{n_gpu}} {{n_core}} "
                "{ntomp} {ntmpi} {gpu_ids}"
            ),
            mpi_launcher=None,
            mpi_mode="auto",
            log_name="md.log",
            workdir=str(tmp_path / "trials"),
            sampler="grid",
            seed=0,
            n_trials=None,
            n_gpu=[1, 2],
            n_core=[4, 8],
            ntomp=[1, 2],
            ntmpi=[1, 4],
            gpu_env="cuda_visible_devices",
            output=str(tmp_path / "best.json"),
            history_output=str(tmp_path / "history.csv"),
        )

    def test_run_finds_best_trial(self, tmp_path, monkeypatch):
        monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "0,1")
        from mdtbx.trajectory.opt_perf import run

        script = tmp_path / "fake_mdrun.sh"
        script.write_text(
            "#!/bin/sh\n"
            "log_path=$1\n"
            "n_gpu=$2\n"
            "n_core=$3\n"
            "ntomp=$4\n"
            "ntmpi=$5\n"
            "gpu_ids=$6\n"
            "perf=$((n_gpu * 1000 + n_core * 100 + ntomp * 10 + ntmpi + ${#gpu_ids}))\n"
            'cat > "$log_path" <<EOF\n'
            "               Performance:       $perf          0.194\n"
            "EOF\n"
        )
        script.chmod(0o755)

        args = self._make_args(script, tmp_path)
        run(args)

        best = json.loads((tmp_path / "best.json").read_text())
        assert best["params"] == {
            "n_core": 8,
            "n_gpu": 2,
            "ntmpi": 4,
            "ntomp": 2,
        }
        assert (tmp_path / "history.csv").exists()

    def test_build_command_template_appends_missing_mdrun_args(self):
        from mdtbx.trajectory.opt_perf import _build_command_template

        args = types.SimpleNamespace(
            command_template=None,
            mdrun_command="gmx mdrun -deffnm prd",
            mpi_launcher=None,
            mpi_mode="auto",
        )

        command = _build_command_template(args)
        assert "{log_path}" in command
        assert "{ntomp}" in command
        assert "{ntmpi}" in command

    def test_build_command_template_supports_external_mpi_launcher(self):
        from mdtbx.trajectory.opt_perf import _build_command_template

        args = types.SimpleNamespace(
            command_template=None,
            mdrun_command="gmx_mpi mdrun -deffnm prd -gpu_id {gpu_ids}",
            mpi_launcher="mpirun -np {ntmpi}",
            mpi_mode="auto",
        )

        command = _build_command_template(args)
        assert command.startswith("mpirun -np {ntmpi} gmx_mpi mdrun")
        assert command.count("{ntmpi}") == 1
        assert "{log_path}" in command
        assert "{ntomp}" in command

    def test_zero_gpu_candidate_is_supported(self):
        from mdtbx.trajectory.opt_perf import _validate_candidates

        assert _validate_candidates("n_gpu", [1, 0, 0], minimum=0) == [0, 1]
        with pytest.raises(ValueError, match="non-negative"):
            _validate_candidates("n_gpu", [-1], minimum=0)

    def test_relative_workdir_uses_absolute_log_path(self, tmp_path, monkeypatch):
        from mdtbx.trajectory.opt_perf import run

        script = tmp_path / "fake_mdrun.sh"
        script.write_text(
            '#!/bin/sh\nlog_path="$1"\nprintf "Performance: 1.0 0.0\\n" > "$log_path"\n'
        )
        script.chmod(0o755)
        monkeypatch.chdir(tmp_path)

        args = self._make_args(script, tmp_path)
        args.workdir = "trials"
        args.output = "best.json"
        args.history_output = "history.csv"
        args.n_gpu = [1]
        args.n_core = [1]
        args.ntomp = [1]
        args.ntmpi = [1]
        run(args)

        best = json.loads((tmp_path / "best.json").read_text())
        expected_log = tmp_path / "trials" / "trial_0000" / "md.log"
        assert best["log_path"] == str(expected_log)
        assert expected_log.exists()

    def test_failed_trial_does_not_abort_remaining_trials(self, tmp_path, monkeypatch):
        monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "0,1")
        from mdtbx.trajectory.opt_perf import run

        script = tmp_path / "sometimes_fails.sh"
        script.write_text(
            "#!/bin/sh\n"
            'log_path="$1"\n'
            'n_gpu="$2"\n'
            'if [ "$n_gpu" -eq 1 ]; then exit 2; fi\n'
            'printf "Performance: 42.0 0.0\\n" > "$log_path"\n'
        )
        script.chmod(0o755)
        args = self._make_args(script, tmp_path)
        args.mdrun_command = f"sh {script} {{log_path}} {{n_gpu}}"
        args.n_gpu = [1, 2]
        args.n_core = [1]
        args.ntomp = [1]
        args.ntmpi = [1]

        run(args)

        best = json.loads((tmp_path / "best.json").read_text())
        assert best["value"] == 42.0
        assert best["params"]["n_gpu"] == 2
        history = (tmp_path / "history.csv").read_text()
        assert "\n1,42.0,2,1,1,1," in history or "\n0,42.0,2,1,1,1," in history

    def test_all_failed_trials_raise_clear_error(self, tmp_path):
        from mdtbx.trajectory.opt_perf import run

        script = tmp_path / "always_fails.sh"
        script.write_text("#!/bin/sh\nexit 3\n")
        script.chmod(0o755)
        args = self._make_args(script, tmp_path)
        args.mdrun_command = f"sh {script}"
        args.n_gpu = [1]
        args.n_core = [1]
        args.ntomp = [1]
        args.ntmpi = [1]

        with pytest.raises(RuntimeError, match="No trial completed"):
            run(args)

    def test_invalid_n_trials_is_rejected_before_workdir_creation(self, tmp_path):
        from mdtbx.trajectory.opt_perf import run

        args = self._make_args(tmp_path / "unused.sh", tmp_path)
        args.n_trials = 0

        with pytest.raises(ValueError, match="--n-trials"):
            run(args)

        assert not (tmp_path / "trials").exists()

    @pytest.mark.parametrize("log_name", ["", "../md.log", "/tmp/md.log", "."])
    def test_log_name_must_stay_inside_trial_directory(self, tmp_path, log_name):
        from mdtbx.trajectory.opt_perf import run

        args = self._make_args(tmp_path / "unused.sh", tmp_path)
        args.log_name = log_name

        with pytest.raises(ValueError, match="--log-name"):
            run(args)

    def test_unknown_command_field_is_rejected(self, tmp_path):
        from mdtbx.trajectory.opt_perf import run

        args = self._make_args(tmp_path / "unused.sh", tmp_path)
        args.command_template = "gmx mdrun -g {unknown}"
        args.mdrun_command = None

        with pytest.raises(ValueError, match="unknown"):
            run(args)

    def test_output_parent_directories_are_created(self, tmp_path):
        from mdtbx.trajectory.opt_perf import run

        script = tmp_path / "fake_mdrun.sh"
        script.write_text(
            '#!/bin/sh\nlog_path="$1"\nprintf "Performance: 1.0 0.0\\n" > "$log_path"\n'
        )
        script.chmod(0o755)
        args = self._make_args(script, tmp_path)
        args.n_gpu = [1]
        args.n_core = [1]
        args.ntomp = [1]
        args.ntmpi = [1]
        args.output = str(tmp_path / "reports" / "best.json")
        args.history_output = str(tmp_path / "reports" / "history.csv")

        run(args)

        assert (tmp_path / "reports" / "best.json").is_file()
        assert (tmp_path / "reports" / "history.csv").is_file()


def test_trials_use_the_assigned_devices():
    from mdtbx.trajectory.opt_perf import _visible_devices

    assert _visible_devices(2, None) == "0,1"
    assert _visible_devices(1, "3,GPU-abc") == "3"
    assert _visible_devices(0, "3") == ""
    with pytest.raises(ValueError, match="2 GPUs requested"):
        _visible_devices(2, "3")


def test_relative_run_input_is_available_in_the_trial_directory(tmp_path):
    from mdtbx.trajectory.opt_perf import _link_run_inputs

    (tmp_path / "prd.tpr").write_text("input")
    trial_dir = tmp_path / "trial"
    trial_dir.mkdir()

    _link_run_inputs(tmp_path, trial_dir)
    _link_run_inputs(tmp_path, trial_dir)

    assert (trial_dir / "prd.tpr").read_text() == "input"
