import json
from types import SimpleNamespace

import pytest

from mdtbx.analysis import analyze_fep
from mdtbx.utils.fep import preparation_hashes, record_window


pytestmark = pytest.mark.usefixtures("fep_tpr_parameters")


def _fep_setup(tmp_path):
    base = tmp_path / "fep"
    base.mkdir()
    windows = []
    for index in range(2):
        name = f"lambda_{index:03d}"
        directory = base / name
        directory.mkdir()
        (directory / "fep.tpr").write_text("tpr")
        (directory / "fep.mdrun.log").write_text("")
        (directory / "fep.xvg").write_text(
            "".join(f"{step / 10} 0\n" for step in range(11))
        )
        (directory / "fep.log").write_text(
            f"Input Parameters:\n   integrator = md\n   init-step = 0\n   dt = 0.1\n   nsteps = 10\n   init-lambda-state = {index}\n\n"
            " Step Time\n 10 1.0\nFinished mdrun\n"
        )
        (directory / "fep.grompp.log").write_text(f"grompp {index}")
        (directory / "fep.edr").write_text("energy")
        (directory / "fep.cpt").write_text("checkpoint")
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
        "mode": "transform",
        "deffnm": "fep",
        "windows": windows,
    }
    (base / "fep_manifest.json").write_text(json.dumps(manifest))
    _record(base)
    return base


def _record(base):
    manifest = json.loads((base / "fep_manifest.json").read_text())
    for window in manifest["windows"]:
        record_window(manifest, base / window["directory"], window["index"])


def _args(base, **overrides):
    values = {
        "path": str(base),
        "begin": 0.0,
        "end": None,
        "temperature": None,
        "output_prefix": None,
        "gmx": "gmx",
    }
    values.update(overrides)
    return SimpleNamespace(**values)


@pytest.mark.parametrize(
    "suffix", ["xvg", "tpr", "mdrun.log", "log", "edr", "grompp.log", "cpt"]
)
def test_rejects_swapped_window_files_even_for_partial_analysis(tmp_path, suffix):
    base = _fep_setup(tmp_path)
    path = base / "lambda_000" / f"fep.{suffix}"
    path.write_text(path.read_text().replace(" 0\n", " 9\n") + "# changed\n")
    with pytest.raises(
        ValueError, match="Changed window output|recorded run|changed since setup"
    ):
        analyze_fep.run(_args(base, allow_partial=True))


def test_record_is_required_and_bound_to_the_manifest(tmp_path):
    base = _fep_setup(tmp_path)
    path = base / "fep_manifest.json"
    path.write_text(json.dumps(json.loads(path.read_text()) | {"run_id": "other"}))
    with pytest.raises(ValueError, match="recorded run"):
        analyze_fep.run(_args(base))
    (base / "lambda_000/fep.run.json").unlink()
    with pytest.raises(ValueError, match="Missing run record"):
        analyze_fep.run(_args(base))


def test_unfinished_window_can_only_return_partial(tmp_path, monkeypatch):
    base = _fep_setup(tmp_path)
    manifest = json.loads((base / "fep_manifest.json").read_text())
    record_window(manifest, base / "lambda_001", 1, pending=True)
    with pytest.raises(RuntimeError, match="Unfinished window"):
        analyze_fep.run(_args(base))
    monkeypatch.setattr(analyze_fep, "_bar_estimate", lambda *a: (1.0, 0.1, ""))
    assert analyze_fep.run(_args(base, allow_partial=True))["partial"]


def test_parse_total_accepts_gromacs_bar_table():
    stdout = "total  0 - 2,  DG 1.250 +/- 0.200\n"

    assert analyze_fep._parse_total(stdout) == (1.25, 0.2)


def test_failed_reanalysis_revokes_combination(tmp_path, monkeypatch):
    base = _fep_setup(tmp_path)
    manifest = base / "fep_manifest.json"
    manifest.write_text(
        json.dumps(
            json.loads(manifest.read_text())
            | {"run_id": "one", "rbfe": {"leg": "complex"}}
        )
    )
    _record(base)
    args = _args(base, temperature=310.0, output_prefix=str(tmp_path / "result.v1"))
    monkeypatch.setattr(analyze_fep, "_bar_estimate", lambda *a: (1.0, 0.1, ""))
    analyze_fep.run(args)
    receipt = tmp_path / "result.v1.json.verified"
    assert receipt.is_file()
    (base / "lambda_000/fep.xvg").write_text("changed")
    with pytest.raises(ValueError, match="Changed window output"):
        analyze_fep.run(args)
    assert not receipt.exists()


def test_run_executes_bar_and_writes_machine_readable_result(tmp_path, monkeypatch):
    base = _fep_setup(tmp_path)
    captured = {}

    def fake_run_cmd(command, **kwargs):
        captured["command"] = command
        captured["kwargs"] = kwargs
        return SimpleNamespace(
            stdout="BAR output\n",
            stderr="total  0 - 2,  DG -4.184 +/- 0.4184\n",
        )

    monkeypatch.setattr(analyze_fep, "run_cmd", fake_run_cmd)

    analyze_fep.run(
        _args(
            base,
            begin=0.1,
            end=0.5,
            temperature=310.0,
            output_prefix=str(tmp_path / "result.v1"),
        )
    )

    command = captured["command"]
    assert command[:2] == ["gmx", "bar"]
    assert command[command.index("-b") + 1] == "0.1"
    assert command[command.index("-e") + 1] == "0.5"
    assert command[command.index("-temp") + 1] == "310.0"
    assert captured["kwargs"] == {"capture_output": True, "text": True}

    output = json.loads((tmp_path / "result.v1.json").read_text())
    assert output["delta_g_kj_mol"] == -4.184
    assert output["delta_g_kcal_mol"] == pytest.approx(-1.0)
    assert output["windows"] == 2
    assert (tmp_path / "result.v1.log").is_file()


def test_run_reports_missing_delta_h_file(tmp_path):
    base = _fep_setup(tmp_path)
    (base / "lambda_001" / "fep.xvg").unlink()

    with pytest.raises(FileNotFoundError, match="Missing Delta H"):
        analyze_fep.run(_args(base))


def test_run_rejects_invalid_time_range(tmp_path):
    base = _fep_setup(tmp_path)

    with pytest.raises(ValueError, match="greater than"):
        analyze_fep.run(_args(base, begin=10.0, end=5.0))


def test_run_adds_block_and_cumulative_convergence(tmp_path, monkeypatch):
    base = _fep_setup(tmp_path)
    calls = []

    def fake_run_cmd(command, **_kwargs):
        calls.append(command)
        begin = float(command[command.index("-b") + 1])
        return SimpleNamespace(
            stdout=f"total 0 - 1, DG {begin:.3f} +/- 0.100\n",
            stderr="",
        )

    monkeypatch.setattr(analyze_fep, "run_cmd", fake_run_cmd)
    analyze_fep.run(_args(base, convergence_blocks=2))

    output = json.loads((base / "bar.json").read_text())
    assert len(output["convergence"]["block_estimates"]) == 2
    assert len(output["convergence"]["cumulative_estimates"]) == 2
    assert len(calls) == 4


def test_incomplete_window_requires_explicit_partial_analysis(tmp_path, monkeypatch):
    base = _fep_setup(tmp_path)
    log = base / "lambda_001" / "fep.log"
    log.write_text(log.read_text().replace("10 1.0", "5 0.5"))
    log.with_suffix(".xvg").write_text("".join(f"{i / 10} 0\n" for i in range(6)))
    _record(base)
    with pytest.raises(RuntimeError, match="expected step 10, last step 5"):
        analyze_fep.run(_args(base))
    assert not (base / "bar.json").exists()
    monkeypatch.setattr(analyze_fep, "_bar_estimate", lambda *a: (1.0, 0.1, ""))
    assert analyze_fep.run(_args(base, allow_partial=True))["partial"] is True


@pytest.mark.parametrize("blocks", [0, 2])
def test_missing_tail_requires_explicit_partial_analysis(tmp_path, monkeypatch, blocks):
    base = _fep_setup(tmp_path)
    path = base / "lambda_001/fep.xvg"
    path.write_text("".join(f"{i / 10} 0\n" for i in range(6)))
    _record(base)
    calls = []

    def estimate(*args):
        calls.append(args)
        return 1.0, 0.1, ""

    monkeypatch.setattr(analyze_fep, "_bar_estimate", estimate)
    with pytest.raises(RuntimeError, match="expected 11 samples, found 6"):
        analyze_fep.run(_args(base, convergence_blocks=blocks))
    assert not calls
    result = analyze_fep.run(_args(base, convergence_blocks=blocks, allow_partial=True))
    assert result["partial"] is True
    assert result["end_ps"] == calls[0][4] == 0.5


@pytest.mark.parametrize("damage", ["gap", "repeat", "nan", "extra", "state"])
def test_bad_sample_grid_stops_even_partial_analysis(tmp_path, damage):
    base = _fep_setup(tmp_path)
    path = base / "lambda_001/fep.xvg"
    rows = path.read_text().splitlines()
    if damage == "gap":
        del rows[4]
    elif damage == "repeat":
        rows[4] = rows[3]
    elif damage == "nan":
        rows[4] = "0.4 nan"
    elif damage == "extra":
        rows.append("1.1 0")
    else:
        rows.insert(0, '@ subtitle "T = 310 (K) state 0: fep-lambda = 0"')
    path.write_text("\n".join(rows))
    _record(base)
    with pytest.raises(ValueError, match="fep.xvg"):
        analyze_fep.run(_args(base, begin=0.6, allow_partial=True))


def test_time_step_mismatch_at_equal_step_count(tmp_path, monkeypatch):
    from mdtbx.utils import fep

    base = _fep_setup(tmp_path)
    params = fep._tpr_parameters

    def mixed(gmx, path):
        p = params(gmx, path)
        if p["init-lambda-state"] == "1":
            p["dt"] = "0.2"
        return p

    monkeypatch.setattr(fep, "_tpr_parameters", mixed)
    log = base / "lambda_001/fep.log"
    log.write_text(
        log.read_text().replace("dt = 0.1", "dt = 0.2").replace("10 1.0", "10 2.0")
    )
    _record(base)
    with pytest.raises(ValueError, match="dt_ps"):
        analyze_fep.run(_args(base, allow_partial=True))
