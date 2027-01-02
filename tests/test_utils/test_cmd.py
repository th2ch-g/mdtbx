import os
import subprocess
import sys
from argparse import Namespace
from pathlib import Path

import pytest

from mdtbx.utils import cmd


def test_record_analysis_checks_both_segments_and_reduction(tmp_path, monkeypatch):
    import io
    import json
    from mdtbx.utils.analysis_history import analysis_parents
    from mdtbx.utils.paths import fingerprint
    from mdtbx.utils import analysis_history

    monkeypatch.chdir(tmp_path)
    Path("p.tpr").write_text("p.tpr")
    _trajectory("a.xtc", [0, 1, 2])
    _trajectory("b.xtc", [2, 3, 4])
    groups = analysis_history._groups
    monkeypatch.setattr(
        analysis_history,
        "_groups",
        lambda tpr, index: (
            groups(tpr, index)
            if index
            else [("System", list(range(10))), ("Protein", [0, 1]), ("Backbone", [0])]
        ),
    )

    def write_output(command, **kwargs):
        output = command[command.index("-o") + 1]
        if output == "joined.xtc":
            _trajectory(output, [0, 1, 2, 3, 4])
        else:
            for number in kwargs["input"].splitlines():
                kwargs["stdout"].write(f"Selected {number}: 'group'\n")
            Path(output).write_text(output)

    monkeypatch.setattr(cmd, "run_cmd", write_output)

    def record(command, stdin=""):
        monkeypatch.setattr(sys, "stdin", io.StringIO(stdin))
        cmd.run(Namespace(command=command.split(), record_analysis="history.json"))

    record("gmx trjcat -f a.xtc b.xtc -o joined.xtc")
    record(
        "gmx trjconv -s p.tpr -f joined.xtc -o fit.xtc -fit rot+trans",
        "Backbone\nProtein\n",
    )
    record("gmx convert-tpr -s p.tpr -o fit.tpr", "Protein\n")
    facts = {
        "tpr_sha256": fingerprint("fit.tpr"),
        "trajectory_sha256": fingerprint("fit.xtc"),
        "history": json.loads(Path("history.json").read_text()),
    }
    runs = {
        fingerprint("p.tpr"): {"trajectories": [fingerprint("a.xtc")]},
        "segment2": {"trajectories": [fingerprint("b.xtc")]},
    }
    assert analysis_parents(facts, runs) == set(runs)

    assert not analysis_parents(facts | {"trajectory_sha256": "other"}, runs)
    assert not analysis_parents(facts | {"tpr_sha256": "other"}, runs)
    assert not analysis_parents(
        facts, {fingerprint("p.tpr"): runs[fingerprint("p.tpr")]}
    )
    facts["history"][-1]["selections"] = ["Backbone"]
    assert not analysis_parents(facts, runs)

    Path("fit.ndx").write_text("[ System ]\n1 2\n[ Atom ]\n1\n")
    record(
        "gmx trjconv -s fit.tpr -n fit.ndx -f fit.xtc -o again.xtc -fit trans",
        "Atom\nSystem\n",
    )
    facts.update(
        trajectory_sha256=fingerprint("again.xtc"),
        history=json.loads(Path("history.json").read_text()),
    )
    assert analysis_parents(facts, runs) == set(runs)

    Path("other.ndx").write_text("[ Same ]\n1 2\n[ Reversed ]\n2 1\n")
    for subset in ("Same", "Reversed"):
        record(f"gmx convert-tpr -s p.tpr -n other.ndx -o {subset}.tpr", subset + "\n")
        facts.update(
            tpr_sha256=fingerprint(f"{subset}.tpr"),
            history=json.loads(Path("history.json").read_text()),
        )
        assert bool(analysis_parents(facts, runs)) == (subset == "Same")

    Path("index.ndx").write_text("[ System ]\n1 2 3\n[ Protein ]\n1 2\n")
    runs[fingerprint("p.tpr")]["atoms"] = 3
    record(
        "gmx trjconv -s p.tpr -n index.ndx -f joined.xtc -o whole.xtc -pbc mol -center",
        "Protein\nSystem\n",
    )
    record("gmx trjconv -s p.tpr -n index.ndx -f whole.xtc -o reduced.xtc", "1\n")
    record("gmx convert-tpr -s p.tpr -n index.ndx -o reduced.tpr", "Protein\n")
    facts.update(
        tpr_sha256=fingerprint("reduced.tpr"),
        trajectory_sha256=fingerprint("reduced.xtc"),
        history=json.loads(Path("history.json").read_text()),
    )
    assert analysis_parents(facts, runs) == set(runs)


@pytest.mark.parametrize(
    "options,answers",
    [
        ("", "N\nCA\n"),
        ("-center", "CA\n"),
        ("-fit rot+trans", "N\nN\nCA\n"),
        ("-pbc cluster", "N\n"),
        ("-fit none", "N\nCA\n"),
    ],
)
def test_surplus_or_missing_answers_are_rejected(
    tmp_path, monkeypatch, options, answers
):
    import io
    from mdtbx.utils.analysis_history import record_analysis

    monkeypatch.chdir(tmp_path)
    for name in ("run.xtc", "run.tpr", "index.ndx"):
        Path(name).touch()
    monkeypatch.setattr(sys, "stdin", io.StringIO(answers))
    command = f"gmx trjconv -s run.tpr -f run.xtc -o sub.xtc -n index.ndx {options}"
    with pytest.raises(ValueError, match="group selections"):
        with record_analysis("history.json", command.split()):
            pytest.fail("should reject before launch")
    assert not Path("history.json").exists()


def test_record_checks_the_group_gromacs_consumed(tmp_path, monkeypatch):
    import io
    from mdtbx.utils.analysis_history import record_analysis

    monkeypatch.chdir(tmp_path)
    Path("run.tpr").touch()
    Path("index.ndx").write_text("[ CA ]\n2 4\n[ N ]\n1 3\n")
    command = "gmx convert-tpr -s run.tpr -o sub.tpr -n index.ndx".split()
    monkeypatch.setattr(sys, "stdin", io.StringIO("CA\n"))
    with pytest.raises(ValueError, match="GROMACS selected"):
        with record_analysis("history.json", command) as options:
            options["stdout"].write("Selected 1: 'N'\n")
    assert not Path("history.json").exists()


def _trajectory(path, times):
    import mdtraj as md
    import numpy as np

    with md.formats.XTCTrajectoryFile(str(path), mode="w") as f:
        f.write(np.zeros((len(times), 10, 3), dtype="f"), np.array(times, dtype="f"))


@pytest.mark.parametrize("reset", [False, True])
def test_overlapping_segments_cannot_become_parents(tmp_path, monkeypatch, reset):
    import io
    import json
    from mdtbx.utils.analysis_history import record_analysis, analysis_parents

    monkeypatch.chdir(tmp_path)
    _trajectory("a.xtc", [0, 1, 2, 3])
    _trajectory("b.xtc", [0, 1, 2, 3] if reset else [2, 3, 4, 5])
    command = "gmx trjcat -f a.xtc b.xtc -o joined.xtc".split()
    with pytest.raises(ValueError, match="Overlapping"):
        with record_analysis("history.json", command):
            pytest.fail("should stop before trjcat")
    assert not Path("history.json").exists()
    command.append("-settime")
    monkeypatch.setattr(sys, "stdin", io.StringIO("0\nc\n"))
    with record_analysis("history.json", command):
        _trajectory("joined.xtc", range(7))
    history = json.loads(Path("history.json").read_text())
    assert history[0].pop("join") == {"frames": 7, "first_ps": 0, "last_ps": 6}
    with pytest.raises(ValueError, match="frame-time"):
        analysis_parents({"history": history}, {})


def test_dropped_frame_rejects_history(tmp_path, monkeypatch):
    from mdtbx.utils.analysis_history import record_analysis

    monkeypatch.chdir(tmp_path)
    _trajectory("a.xtc", [0, 1, 2])
    _trajectory("b.xtc", [2, 3, 4])
    with pytest.raises(ValueError, match="retain"):
        with record_analysis(
            "history.json", "gmx trjcat -f a.xtc b.xtc -o joined.xtc".split()
        ):
            _trajectory("joined.xtc", [0, 1, 2, 4])
    assert not Path("history.json").exists()


def test_installed_package_uses_its_interpreter_without_a_manifest(
    tmp_path, monkeypatch
):
    monkeypatch.setattr(
        cmd, "__file__", str(tmp_path / "site-packages/mdtbx/utils/cmd.py")
    )
    commands = []
    monkeypatch.setattr(cmd, "run_cmd", commands.append)
    cmd.run(Namespace(command=["python", "-V"]))
    cmd.run(Namespace(command=["gmx", "--version"]))
    assert commands == [[sys.executable, "-V"], ["gmx", "--version"]]


def test_cmd_run_uses_argv_list(monkeypatch):
    captured = {}

    def fake_run(command, check, **kwargs):
        captured["command"] = command
        captured["check"] = check

    monkeypatch.setattr(cmd.subprocess, "run", fake_run)

    cmd.run(Namespace(command=["python", "-c", "print('hello world')"]))

    assert isinstance(captured["command"], list)
    assert captured["command"][:3] == ["pixi", "run", "--manifest-path"]
    assert captured["command"][4:] == ["python", "-c", "print('hello world')"]
    assert captured["check"] is True


def test_cmd_run_exits_with_subprocess_return_code(monkeypatch):
    def fake_run(command, check, **kwargs):
        raise subprocess.CalledProcessError(returncode=7, cmd=command)

    monkeypatch.setattr(cmd.subprocess, "run", fake_run)

    with pytest.raises(SystemExit) as exc_info:
        cmd.run(Namespace(command=["python", "-V"]))

    assert exc_info.value.code == 7


@pytest.mark.parametrize("pythonpath", [None, "user-modules"])
def test_packmol_memgen_inherits_python_environment(monkeypatch, pythonpath):
    if pythonpath is None:
        monkeypatch.delenv("PYTHONPATH", raising=False)
    else:
        monkeypatch.setenv("PYTHONPATH", pythonpath)
    calls = []

    def capture(argv, **options):
        assert "env" not in options
        assert os.environ.get("PYTHONPATH") == pythonpath
        calls.append(argv[4:])

    monkeypatch.setattr(cmd, "run_cmd", capture)
    args = ["packmol-memgen", "--packmol", "chosen-packmol", "--help"]
    cmd.run(Namespace(command=args))
    assert calls == [args]


def test_cmd_packmol_memgen_prefers_amber_packmol(monkeypatch, tmp_path):
    captured = {}
    packmol = tmp_path / "bin" / "packmol"
    packmol.parent.mkdir()
    packmol.write_text("")
    packmol.chmod(0o755)

    def fake_run(command, check, **kwargs):
        captured["command"] = command

    monkeypatch.setenv("AMBERHOME", str(tmp_path))
    monkeypatch.setattr(cmd.subprocess, "run", fake_run)

    cmd.run(Namespace(command=["packmol-memgen", "--help"]))

    assert captured["command"][-2:] == ["--packmol", str(packmol)]


@pytest.mark.parametrize(
    "log, message",
    [
        ("packing.log", "ENDED WITHOUT PERFECT PACKING"),
        ("mem.log", "Lipid piercing finder failed"),
        ("mem.log", "Lipid piercing removal failed"),
    ],
)
def test_memgen_checks_new_diagnostics_only(tmp_path, monkeypatch, log, message):
    monkeypatch.chdir(tmp_path)
    args = Namespace(
        command=["packmol-memgen", "--packlog", "packing", "--log=mem.log"]
    )

    def write_log(command, **kwargs):
        with Path(log).open("a") as handle:
            handle.write(message + "\n")

    monkeypatch.setattr(cmd, "run_cmd", write_log)
    with pytest.raises(RuntimeError, match=message):
        cmd.run(args)
    log, message = "mem.log", "completed"
    cmd.run(args)


@pytest.mark.parametrize("exit_code", [0, 1])
def test_memgen_rechecks_reused_packing(tmp_path, monkeypatch, caplog, exit_code):
    monkeypatch.chdir(tmp_path)
    args = Namespace(command=["packmol-memgen", "--pdb", "system.pdb"])
    packing = Path("packmol.log")
    memgen = Path("packmol-memgen.log")

    def pack(command, **kwargs):
        with memgen.open("a") as handle:
            if packing.exists():
                handle.write("Packed PDB bilayer.pdb found. Skipping PACKMOL\n")
                return
            handle.write("Running Packmol...\n")
        packing.write_text("ENDED WITHOUT PERFECT PACKING:\n")
        if exit_code:
            raise subprocess.CalledProcessError(exit_code, command)

    monkeypatch.setattr(cmd, "run_cmd", pack)
    if exit_code:
        with pytest.raises(SystemExit) as stopped:
            cmd.run(args)
        assert stopped.value.code == exit_code
        assert "ENDED WITHOUT PERFECT PACKING" in caplog.text
    else:
        with pytest.raises(RuntimeError, match="ENDED WITHOUT PERFECT PACKING"):
            cmd.run(args)
    with pytest.raises(RuntimeError, match="ENDED WITHOUT PERFECT PACKING"):
        cmd.run(args)
    packing.write_text("Success!\n")
    cmd.run(args)


@pytest.mark.parametrize("key", ["log", "packlog"])
def test_memgen_json_log_names(tmp_path, monkeypatch, key):
    monkeypatch.chdir(tmp_path)
    config = Path("config.json")
    args = [
        "packmol-memgen",
        "--log",
        "ignored.log",
        "--packlog",
        "ignored",
        "--json",
        str(config),
    ]
    config.write_text("{}")
    assert [str(p) for p, _ in cmd._packing_logs(args)] == [
        "packmol-memgen.log",
        "packmol.log",
    ]
    config.write_text('{"log":"custom.log","packlog":"out"}')
    assert [str(p) for p, _ in cmd._packing_logs(args)] == ["custom.log", "out.log"]
    config.write_text('{"' + key + '":null}')
    with pytest.raises(ValueError, match=key):
        cmd._packing_logs(args)
