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

    monkeypatch.chdir(tmp_path)
    for path in ("p.tpr", "a.xtc", "b.xtc"):
        Path(path).write_text(path)

    def write_output(command, **kwargs):
        output = command[command.index("-o") + 1]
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
