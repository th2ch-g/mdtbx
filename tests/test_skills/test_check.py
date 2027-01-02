"""Deliberately wrong systems, runs, and records must stop the workflow."""

import json
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pytest
import yaml

from mdtbx.utils import skill

SCRIPTS = skill.available()["md-check"] / "scripts"
sys.path.insert(0, str(SCRIPTS))
import check  # noqa: E402
import facts as facts_module  # noqa: E402

TOPOLOGY = """
[ defaults ]
1 2 yes 0.5 0.8333
[ atomtypes ]
OW 15.999 0 A 0.315 0.636
HW 1.008 0 A 0 0
NA 22.99 0 A 0.244 0.366
CL 35.45 0 A 0.448 0.149
CT 12.01 0 A 0.34 0.36
[ moleculetype ]
ETH 3
[ atoms ]
1 CT 1 LIG C1 1 0.1 12.01
2 CT 1 LIG C2 1 -0.1 12.01
[ bonds ]
1 2 1 0.15 200000
#ifdef POSRES
[ position_restraints ]
1 1 500 500 500
#endif
[ moleculetype ]
WAT 1
[ atoms ]
1 OW 1 WAT O 1 -0.834 15.999
2 HW 1 WAT H1 1 0.417 1.008
3 HW 1 WAT H2 1 0.417 1.008
[ settles ]
1 1 0.09572 0.15139
[ moleculetype ]
NA 1
[ atoms ]
1 NA 1 Na+ Na+ 1 1 22.99
[ moleculetype ]
CL 1
[ atoms ]
1 CL 1 Cl- Cl- 1 -1 35.45
[ system ]
test
[ molecules ]
ETH 1
WAT 20
NA 2
CL {chloride}
"""


def _system(directory, chloride=2):
    atoms = [("LIG", "C1", 0, 0, 0), ("LIG", "C2", 0.15, 0, 0)]
    molecules = [atoms]
    molecules += [
        [
            ("WAT", "O", 0, 0, 0),
            ("WAT", "H1", 0.096, 0, 0),
            ("WAT", "H2", -0.024, 0.093, 0),
        ]
    ] * 20
    molecules += [[("Na+", "Na+", 0, 0, 0)]] * 2 + [
        [("Cl-", "Cl-", 0, 0, 0)]
    ] * chloride
    lines, serial = [], 0
    for number, molecule in enumerate(molecules):
        origin = [0.3 + 0.6 * (number // 5**axis % 5) for axis in range(3)]
        for residue, name, *offset in molecule:
            serial += 1
            x, y, z = (start + shift for start, shift in zip(origin, offset))
            lines.append(
                f"{number + 1:5d}{residue:<5}{name:>5}{serial:5d}{x:8.3f}{y:8.3f}{z:8.3f}"
            )
    (directory / "conf.gro").write_text(
        f"test\n{serial}\n" + "\n".join(lines) + "\n3 3 3\n"
    )
    (directory / "topol.top").write_text(TOPOLOGY.format(chloride=chloride))
    (directory / "md.mdp").write_text(
        "integrator = md\nnsteps = 50\ndt = 0.001\ncoulombtype = PME\n"
        "rcoulomb = 1.0\nrvdw = 1.0\ntcoupl = v-rescale\ntc-grps = System\n"
        "tau-t = 1\nref-t = 310\ndefine = -DPOSRES\ncomm-mode = none\n"
        "nstxout-compressed = 10\n"
    )
    process = subprocess.run(
        "gmx grompp -f md.mdp -c conf.gro -r conf.gro -p topol.top -o md.tpr -maxwarn 5",
        shell=True,
        cwd=directory,
        capture_output=True,
        text=True,
    )
    assert process.returncode == 0, process.stderr
    (directory / "grompp.log").write_text(process.stderr)


def _facts(directory, *options):
    subprocess.run(
        [sys.executable, str(SCRIPTS / "facts.py"), "-s", "md.tpr", *options]
        + ["-o", "facts.json"],
        cwd=directory,
        check=True,
        capture_output=True,
    )
    return json.loads((directory / "facts.json").read_text())


ITEMS = [
    ("sodium", "setup", 2, {"code": "system/ions/Na+(+1)"}),
    ("chloride", "setup", 2, {"code": "system/ions/Cl-(-1)"}),
    ("restraints", "setup", 1, {"code": "system/restraints/atoms"}),
    ("temperature", "run", [310], {"code": "mdp/ref-t"}),
    ("pose", "setup", 3, {"agent": "count contacts"}),
    ("forcefield", "setup", "suitable", "user"),
]


def _protocol(directory):
    path = directory / "protocol.yaml"
    items = [
        {
            "id": name,
            "stage": stage,
            "expected": expected,
            "check": how,
            "source": "user",
        }
        for name, stage, expected, how in ITEMS
    ]
    path.write_text(yaml.safe_dump({"items": items}))
    return str(path)


def _statuses(directory, protocol, stage="setup"):
    output = directory / "check.json"
    code = check.main(
        ["run", protocol, "--stage", stage, "--facts", str(directory / "facts.json")]
        + ["-o", str(output)]
    )
    results = json.loads(output.read_text())["results"]
    return code, {row["id"]: row["status"] for row in results}


@pytest.fixture(scope="module")
def good(tmp_path_factory):
    directory = tmp_path_factory.mktemp("good")
    _system(directory)
    return directory


def test_facts_describe_the_run_input(good):
    facts = _facts(good, "--grompp-log", "grompp.log")
    system = facts["system"]
    assert (system["atoms"], system["water"], system["charge"]) == (66, 20, 0)
    assert system["ions"] == {"Na+(+1)": 2, "Cl-(-1)": 2}
    assert system["ion_molar"]["Na+(+1)"]["per_box_volume"] == pytest.approx(
        0.123, abs=1e-3
    )
    assert system["restraints"]["atoms"] == 1
    assert system["restraints"]["groups"][0]["force_constants"] == [[500, 500, 500]]
    assert facts["mdp"]["ref-t"] == [310]
    assert facts["mdp"]["time_ns"] == pytest.approx(5e-5)


def test_every_item_needs_an_approval_and_a_result(good, capsys):
    _facts(good, "--grompp-log", "grompp.log")
    protocol = _protocol(good)
    arguments = [
        "run",
        protocol,
        "--stage",
        "setup",
        "--facts",
        str(good / "facts.json"),
    ]
    assert check.main(arguments) == 1
    assert "not been approved" in capsys.readouterr().out

    check.main(["approve", protocol])
    code, statuses = _statuses(good, protocol)
    assert code == 1
    assert statuses["sodium"] == statuses["restraints"] == "match"
    assert statuses["pose"] == statuses["forcefield"] == "unverified"

    evidence = good / "contacts.txt"
    evidence.write_text("3")
    check.main(
        ["evidence", protocol, "pose", "--actual", "3", "--command", "count"]
        + ["--file", str(evidence), "--facts", str(good / "facts.json")]
    )
    check.main(
        [
            "decide",
            protocol,
            "forcefield",
            "--actual",
            "suitable",
            "--reason",
            "ok",
            "--facts",
            str(good / "facts.json"),
        ]
    )
    _code, statuses = _statuses(good, protocol)
    assert statuses["pose"] == statuses["forcefield"] == "match"
    evidence.write_text("4")
    assert _statuses(good, protocol)[1]["pose"] == "unverified"

    items = yaml.safe_load(open(protocol))
    items["items"][0]["expected"] = 3
    open(protocol, "w").write(yaml.safe_dump(items))
    capsys.readouterr()
    assert check.main(arguments) == 1
    assert "changed since the approval: sodium" in capsys.readouterr().out


def test_a_missing_ion_is_reported_and_a_decision_covers_only_it(tmp_path):
    _system(tmp_path, chloride=1)
    _facts(tmp_path, "--grompp-log", "grompp.log")
    protocol = _protocol(tmp_path)
    check.main(["approve", protocol])
    code, statuses = _statuses(tmp_path, protocol)
    assert code == 1
    assert statuses["chloride"] == statuses["fixed/charge"] == "mismatch"

    check.main(
        [
            "decide",
            protocol,
            "chloride",
            "--actual",
            "1",
            "--reason",
            "accepted",
            "--facts",
            str(tmp_path / "facts.json"),
        ]
    )
    assert _statuses(tmp_path, protocol)[1]["chloride"] == "accepted"
    check.main(
        [
            "decide",
            protocol,
            "chloride",
            "--actual",
            "0",
            "--reason",
            "accepted",
            "--facts",
            str(tmp_path / "facts.json"),
        ]
    )
    assert _statuses(tmp_path, protocol)[1]["chloride"] == "mismatch"


def test_changed_inputs_make_the_facts_stale(tmp_path, capsys):
    _system(tmp_path)
    _facts(tmp_path, "--grompp-log", "grompp.log")
    protocol = _protocol(tmp_path)
    check.main(["approve", protocol])
    (tmp_path / "md.tpr").write_bytes(b"other")
    assert _statuses(tmp_path, protocol)[0] == 1
    assert "changed or missing" in capsys.readouterr().out


@pytest.mark.parametrize(
    ("changes", "failed"),
    [
        ({}, set()),
        ({"last_step": 40}, {"fixed/last-step"}),
        ({"finished": False}, {"fixed/finished"}),
        ({"lincs_warnings": 2}, {"fixed/lincs-warnings"}),
        ({"not_finite": True}, {"fixed/finite"}),
        ({"last_step": None}, {"fixed/last-step"}),
    ],
)
def test_incomplete_runs_are_detected(changes, failed):
    log = {"finished": True, "last_step": 50, "lincs_warnings": 0, "not_finite": False}
    values = {"mdp": {"integrator": "md", "nsteps": 50}, "log": log | changes}
    record = {"decisions": {}}
    bad = {
        f"fixed/{name}"
        for name, expected, actual in check.fixed_checks("run", values)
        if check._judge(name, expected, actual, record) != "match"
    }
    assert bad == failed


@pytest.mark.parametrize(
    ("expected", "actual", "result"),
    [
        (300, 300.001, True),
        (300, 300.1, False),
        (27, 28, False),
        (0, 1e-9, False),
        ({"min": 1, "max": 2}, 1.5, True),
        ({"max": 2}, 2.1, False),
        ({"max": 2}, "2", False),
        ({"A": 1}, {"A": 1, "B": 1}, False),
        ([310, 310], [310], False),
        (True, 1, False),
        ("PME", "pme", True),
    ],
)
def test_agreement_has_no_hidden_tolerance(expected, actual, result):
    assert check.agrees(expected, actual) is result


def test_grompp_messages_are_collected(tmp_path):
    path = tmp_path / "grompp.log"
    path.write_text(
        "Command line:\n  gmx grompp -f md.mdp\n"
        "NOTE 1 [file md.mdp]:\n  A note\n  on two lines\n\n"
        "WARNING 1 [file topol.top, line 3]:\n  Bad thing\n\n"
        "This run will generate roughly 1 Mb of data\n"
    )
    result = facts_module.describe_grompp(path)
    assert result == {
        "notes": ["A note on two lines"],
        "warnings": ["Bad thing"],
        "errors": [],
    }


@pytest.mark.parametrize(
    "message", ["", "Fatal error:\nBad topology", "truncated output"]
)
def test_incomplete_grompp_cannot_pass(tmp_path, message):
    path = tmp_path / "grompp.log"
    path.write_text(message)
    assert facts_module.describe_grompp(path)["errors"]


def test_failed_grompp_does_not_validate_an_old_tpr(good):
    log = good / "failed.grompp.log"
    with log.open("w") as stream:
        process = subprocess.run(
            ["gmx", "grompp", "-f", "missing.mdp", "-o", "md.tpr"],
            cwd=good,
            stdout=stream,
            stderr=subprocess.STDOUT,
        )
    assert process.returncode != 0
    facts = _facts(good, "--grompp-log", log.name)
    assert facts["grompp"]["errors"]
    assert any(
        name == "grompp-errors" and actual
        for name, _, actual in check.fixed_checks("setup", facts)
    )


def test_diagnostics_include_mdrun_stderr_and_ignore_permittivity(tmp_path):
    log = tmp_path / "prd1.log"
    log.write_text("  epsilon-rf = inf\nFinished mdrun\n")
    assert not facts_module.describe_log(log)["not_finite"]
    stderr = tmp_path / "prd1.mdrun.log"
    stderr.write_text("LINCS WARNING\nPotential Energy  = NaN\n")
    facts = facts_module.describe_log(log, stderr)
    assert facts["not_finite"]
    assert facts["lincs_warnings"] == 1


def test_reapproval_invalidates_changed_decisions_and_evidence(tmp_path):
    protocol = _protocol(tmp_path)
    check.main(["approve", protocol])
    file = tmp_path / "facts.json"
    file.write_text('{"system": {"water": 10}}')
    evidence = tmp_path / "measurement"
    evidence.write_text("3")
    check.main(
        [
            "evidence",
            protocol,
            "pose",
            "--actual",
            "3",
            "--command",
            "count",
            "--file",
            str(evidence),
            "--facts",
            str(file),
        ]
    )
    for name, value in [("forcefield", "suitable"), ("sodium", "1")]:
        check.main(
            [
                "decide",
                protocol,
                name,
                "--actual",
                value,
                "--reason",
                "accepted",
                "--facts",
                str(file),
            ]
        )
    data = check.load_protocol(protocol)
    data["items"][-1]["what"] = "A different force field"
    data["items"][-2]["check"]["agent"] = "count other contacts"
    (tmp_path / "protocol.yaml").write_text(yaml.safe_dump(data))
    check.main(["approve", protocol])
    record = check.load_record(protocol)
    (scope,) = record["stages"].values()
    (previous,) = record["approvals"][0]["stages"].values()
    assert scope["evidence"] == {}
    assert set(scope["decisions"]) == {"sodium"}
    assert previous["evidence"]["pose"]["actual"] == 3
    assert previous["decisions"]["forcefield"]["actual"] == "suitable"


def test_protocol_template_scopes_production_targets():
    protocol = check.load_protocol(
        skill.available()["md-plan"] / "assets/protocol.yaml"
    )
    record = {"decisions": {}, "evidence": {}}
    facts = {
        "mdp": {"integrator": "md", "ref-t": [310], "time_ns": 10},
        "log": {"time_ns": 0.125},
    }
    with pytest.raises(check.ProtocolError, match="--phase"):
        check.evaluate(protocol, record, "run", facts)
    with pytest.raises(check.ProtocolError, match="incompatible"):
        check.evaluate(protocol, record, "run", facts, "minimization")
    for phase in ("equilibration", "production"):
        rows, _ = check.evaluate(protocol, record, "run", facts, phase)
        statuses = {row["id"]: row["status"] for row in rows}
        assert "fixed/last-step" in statuses
        if phase == "production":
            assert statuses["length"] == "mismatch"
            assert statuses["temperature"] == "match"
        else:
            assert "length" not in statuses


def test_absent_ion_is_zero_only_with_an_inventory():
    path = "system/ions/Cl-(-1)"
    assert check.lookup({"system": {"ions": {}}}, path) == 0
    assert check.lookup({"system": {}}, path) is None
    assert check.lookup({"system": {"ions": {}}}, "system/ions/missing") is None
    assert check.lookup({"system": {"ions": {"CL(-1)": 2}}}, path) is None


def test_run_evidence_and_exceptions_do_not_transfer_between_segments(tmp_path):
    path = _protocol(tmp_path)
    protocol = check.load_protocol(path)
    protocol["items"][-2].update(stage="run", phase="production")
    (tmp_path / "protocol.yaml").write_text(yaml.safe_dump(protocol))
    check.main(["approve", path])
    log = {"lincs_warnings": 1, "last_step": 100}
    file = tmp_path / "prd1.json"
    file.write_text(json.dumps({"log": log}))
    options = ["--facts", str(file), "--phase", "production"]
    check.main(
        [
            "decide",
            path,
            "fixed/lincs-warnings",
            "--actual",
            "1",
            "--expected",
            "0",
            "--reason",
            "reviewed",
            *options,
        ]
    )
    check.main(
        [
            "evidence",
            path,
            "pose",
            "--actual",
            "3",
            "--command",
            "count",
            "--file",
            str(file),
            *options,
        ]
    )
    record = check.load_record(path)

    def statuses(step, phase="production"):
        facts = {"log": dict(log, last_step=step)}
        rows, _ = check.evaluate(protocol, record, "run", facts, phase)
        return {row["id"]: row["status"] for row in rows}

    assert statuses(100)["fixed/lincs-warnings"] == "accepted"
    assert statuses(100)["pose"] == "match"
    assert statuses(200)["fixed/lincs-warnings"] == "mismatch"
    assert statuses(200)["pose"] == "unverified"
    assert statuses(100, "equilibration")["fixed/lincs-warnings"] == "mismatch"


@pytest.mark.parametrize("stage", ["setup", "analysis"])
def test_measurements_and_decisions_are_bound_to_their_facts(tmp_path, stage):
    path = _protocol(tmp_path)
    protocol = check.load_protocol(path)
    for item in protocol["items"]:
        item["stage"] = stage
    (tmp_path / "protocol.yaml").write_text(yaml.safe_dump(protocol))
    check.main(["approve", path])
    facts = tmp_path / "facts.json"
    facts.write_text('{"system":{"water":10}}')
    evidence = tmp_path / "count"
    evidence.write_text("3")
    check.main(
        [
            "evidence",
            path,
            "pose",
            "--actual",
            "3",
            "--command",
            "count",
            "--file",
            str(evidence),
            "--facts",
            str(facts),
        ]
    )
    check.main(
        [
            "decide",
            path,
            "forcefield",
            "--actual",
            "suitable",
            "--reason",
            "ok",
            "--facts",
            str(facts),
        ]
    )
    assert _statuses(tmp_path, path, stage)[1]["pose"] == "match"
    facts.write_text('{"system":{"water":11}}')
    _, statuses = _statuses(tmp_path, path, stage)
    assert statuses["pose"] == statuses["forcefield"] == "unverified"
    check.main(
        [
            "decide",
            path,
            "forcefield",
            "--actual",
            "rejected",
            "--reason",
            "wrong",
            "--facts",
            str(facts),
        ]
    )
    assert _statuses(tmp_path, path, stage)[1]["forcefield"] == "mismatch"


def test_run_checks_the_verified_setup_and_its_sources(tmp_path):
    path = _protocol(tmp_path)
    protocol = check.load_protocol(path)
    protocol["items"] = protocol["items"][:1]
    (tmp_path / "protocol.yaml").write_text(yaml.safe_dump(protocol))
    check.main(["approve", path])
    tpr = tmp_path / "setup.tpr"
    tpr.write_bytes(b"setup")
    setup = {
        "system": {"charge": 0, "ions": {"Na+(+1)": 2}, "atom_identity": "a"},
        "grompp": {"errors": [], "warnings": []},
        "sources": facts_module._sources([tpr]),
    }
    file = tmp_path / "facts.json"
    file.write_text(json.dumps(setup))
    assert _statuses(tmp_path, path)[0] == 0
    run = {
        "system": {"atom_identity": "a"},
        "mdp": {"nsteps": 10},
        "log": {
            "finished": True,
            "last_step": 10,
            "lincs_warnings": 0,
            "not_finite": False,
        },
    }
    file.write_text(json.dumps(run))
    assert _statuses(tmp_path, path, "run")[0] == 0
    file.write_text(json.dumps(run | {"system": {"atom_identity": "b"}}))
    assert _statuses(tmp_path, path, "run")[1]["fixed/setup-system"] == "mismatch"
    file.write_text(
        json.dumps(setup | {"grompp": {"errors": ["failed"], "warnings": []}})
    )
    assert _statuses(tmp_path, path)[0] == 1
    file.write_text(json.dumps(run))
    assert _statuses(tmp_path, path, "run")[1]["fixed/setup-system"] == "unverified"
    file.write_text(json.dumps(setup))
    assert _statuses(tmp_path, path)[0] == 0
    file.write_text(json.dumps(run))
    tpr.write_bytes(b"changed")
    assert _statuses(tmp_path, path, "run")[0] == 1


def test_analysis_requires_a_current_verified_run(tmp_path):
    path = _protocol(tmp_path)
    protocol = check.load_protocol(path)
    protocol["items"] = [protocol["items"][3]]
    protocol["items"][0]["phase"] = "production"
    Path(path).write_text(yaml.safe_dump(protocol))
    check.main(["approve", path])
    source = tmp_path / "segment.xtc"
    source.write_text("trajectory")
    run = {
        "runner_phase": "production",
        "system": {"atom_identity": "system"},
        "tpr_sha256": "input",
        "runner_trajectories": facts_module._sources([source]),
        "mdp": {"integrator": "md", "nsteps": 10, "ref-t": [310]},
        "log": {
            "finished": True,
            "last_step": 10,
            "not_finite": False,
            "lincs_warnings": 0,
        },
    }
    facts = tmp_path / "facts.json"
    facts.write_text(json.dumps(run))
    invocation = ["run", path, "--stage", "run", "--facts", str(facts), "--phase"]
    with pytest.raises(check.ProtocolError, match="Runner stage"):
        check.main([*invocation, "equilibration"])
    assert check.main([*invocation, "production"]) == 0
    analysis = {
        "tpr_sha256": "input",
        "trajectory_sha256": facts_module.fingerprint(source),
        "trajectory": {"gaps": 0, "repeated_or_backward": 0, "frames": 41},
    }

    def verify(**changes):
        facts.write_text(json.dumps(analysis | changes))
        return _statuses(tmp_path, path, "analysis")[0]

    assert verify() == 0
    assert verify(analysis_phase="equilibration") == 1
    assert verify(tpr_sha256="other") == 1
    assert verify(trajectory_sha256="other") == 1
    source.write_text("changed")
    assert verify() == 1
    source.write_text("trajectory")
    run["log"]["finished"] = False
    facts.write_text(json.dumps(run))
    assert check.main([*invocation, "production"]) == 1
    assert verify() == 1


def test_unscoped_protocol_does_not_promote_an_external_run():
    facts = {"tpr_sha256": "external", "mdp": {"integrator": "md"}}
    with pytest.raises(check.ProtocolError, match="--phase"):
        check.evaluate({"items": []}, {}, "run", facts)
    record = {}
    scope = check._scope({"items": []}, record, "run", facts, "equilibration")
    check._record_run(record, facts, scope, True)
    assert record["verified_runs"]["external"]["phase"] == "equilibration"


def test_run_diagnostics_detect_mixed_stages_and_preprocessing_failure(tmp_path):
    log = tmp_path / "eq1.log"
    log.write_text(
        "Input Parameters:\n   dt = 0.001\n   ld-seed = 28\n\n"
        "   Step    Time\n   1000    1.00000\nFinished mdrun\n"
    )
    facts = {
        "mdp": {"dt": 0.002, "ld-seed": 29, "nsteps": 1000},
        "log": facts_module.describe_log(log),
        "energy": {},
        "energy_times": {"first_ps": 0, "last_ps": 1},
        "grompp": {"warnings": ["warning"], "errors": ["error"]},
    }
    rows, _ = check.evaluate({"items": []}, {}, "run", facts)
    assert {r["id"] for r in rows if r["status"] != "match"} == {
        "fixed/log-dt",
        "fixed/log-ld-seed",
        "fixed/last-ps",
        "fixed/energy-last-ps",
        "fixed/grompp-errors",
        "fixed/grompp-warnings",
    }


def test_time_range_includes_start_time_and_initial_step():
    facts = {
        "mdp": {"dt": 0.002, "init-step": 5000, "nsteps": 5000, "tinit": 3},
        "log": {"last_step": 10000, "last_ps": 23},
        "energy": {},
        "energy_times": {"first_ps": 13, "last_ps": 23},
    }
    times = [
        (expected, actual)
        for name, expected, actual in check.fixed_checks("run", facts)
        if name.endswith("-ps")
    ]
    assert times == [(23, 23), (13, 13), (23, 23)]


def test_runner_file_membership_and_integrity(tmp_path):
    tpr, log, edr, other = [
        tmp_path / name for name in ("eq1.tpr", "eq1.log", "eq1.edr", "eq2.edr")
    ]
    grompp = tmp_path / "eq1.grompp.log"
    mdrun = tmp_path / "eq1.mdrun.log"
    xtc = tmp_path / "eq1.xtc"
    for file in (tpr, log, edr, other, grompp, mdrun, xtc):
        file.write_bytes(b"data")
    for kind, files in [
        ("prepared", [tpr, grompp]),
        ("outputs", [log, mdrun, edr, xtc]),
    ]:
        tpr.with_suffix(f".{kind}.sha256").write_text(
            "".join(
                f"{facts_module.fingerprint(file)}  {file.name}\n" for file in files
            )
        )

    def errors(energy, trajectory=None):
        args = SimpleNamespace(
            tpr=tpr,
            log=log,
            energy=energy,
            mdrun_log=None,
            grompp_log=None,
            trajectory=trajectory,
        )
        groups = facts_module.runner_inputs(args)
        sources = [tpr, log, energy, mdrun, grompp, trajectory]
        return facts_module.verify_run_files(
            tpr, groups, facts_module._sources([p for p in sources if p and p.exists()])
        )

    assert errors(edr) == []
    args = SimpleNamespace(
        tpr=tpr, grompp_log=grompp, log=None, trajectory=None, energy=None
    )
    groups = facts_module.runner_inputs(args)
    assert list(groups) == ["prepared"]
    assert (
        facts_module.verify_run_files(tpr, groups, facts_module._sources([tpr, grompp]))
        == []
    )
    args.grompp_log = tmp_path / "eq2.grompp.log"
    args.grompp_log.write_bytes(grompp.read_bytes())
    assert facts_module.verify_run_files(
        tpr,
        facts_module.runner_inputs(args),
        facts_module._sources([tpr, args.grompp_log]),
    )
    assert errors(other)
    assert not errors(edr, xtc)
    xtc.write_bytes(b"changed")
    assert errors(edr, xtc)
    grompp.unlink()
    assert "missing eq1.grompp.log" in errors(edr)
    grompp.write_bytes(b"data")
    edr.write_bytes(b"edit")
    assert errors(edr)
    tpr.with_suffix(".outputs.sha256").unlink()
    assert "missing eq1.outputs.sha256" in errors(edr)


@pytest.mark.parametrize("shift", [0, 45])
def test_leaflets_flag_orientation_against_position_even_across_pbc(shift):
    def lipid(first, head, tail):
        positions = np.zeros((3, 3))
        positions[:, 2] = (np.array([head, tail, tail]) + shift) % 94
        return SimpleNamespace(
            names=np.array(["P31", "C1", "C2"]), indices=[first], positions=positions
        ), "OL-PA-PC"

    fragments = [lipid(0, 28, 45), lipid(3, 66, 49), lipid(6, 41.13, 40.32)]
    leaves, unknown = facts_module._leaflets(fragments, 94)
    assert leaves == {side: {"OL-PA-PC": 1} for side in ("upper", "lower", "unknown")}
    assert unknown == [7]


def test_strict_json_and_constraint_diagnostics(tmp_path):
    parameters = facts_module.read_run_parameters("   epsilon-rf = inf\n")
    assert parameters["epsilon-rf"] == "inf"
    json.dumps(parameters, allow_nan=False)
    log = tmp_path / "stage.log"
    log.write_text("One or more water molecules can not be settled.\n")
    assert facts_module.describe_log(log)["constraint_failures"] == 1


def test_energy_output_cadence_and_recorded_extension():
    facts = {
        "mdp": {"dt": 0.002, "init-step": 303, "nsteps": 303, "nstenergy": 100},
        "log": {
            "last_step": 806,
            "last_ps": 1.612,
            "restart_step": 606,
            "override_steps": 200,
        },
        "energy": {},
        "energy_times": {"first_ps": 0.8, "last_ps": 1.612},
    }
    times = {name: expected for name, expected, _ in check.fixed_checks("run", facts)}
    assert times["energy-first-ps"] == 0.8
    assert times["last-step"] == 806
    assert times["last-ps"] == pytest.approx(1.612)


@pytest.mark.parametrize("bounds", ["{max: 1e-3}", "{min: true}", "{min: 2, max: 1}"])
def test_invalid_range_is_a_protocol_error(tmp_path, bounds):
    path = tmp_path / "protocol.yaml"
    path.write_text(
        "items:\n  - id: limit\n    stage: run\n    source: user\n"
        f"    expected: {bounds}\n    check: {{code: mdp/dt}}\n"
    )
    with pytest.raises(check.ProtocolError, match="limit"):
        check.load_protocol(path)


def test_grompp_requires_actual_preprocessing(tmp_path):
    path = tmp_path / "wrong.log"
    path.write_text(
        "Command line:\n  gmx dump -s foo.tpr\nGROMACS reminds you: hello\n"
    )
    assert facts_module.describe_grompp(path)["errors"]


def test_flat_bottom_restraint_count(tmp_path):
    _system(tmp_path)
    top = tmp_path / "topol.top"
    top.write_text(top.read_text().replace("1 1 500 500 500", "1 2 1 0.12 250"))
    subprocess.run(
        [
            "gmx",
            "grompp",
            "-f",
            "md.mdp",
            "-c",
            "conf.gro",
            "-r",
            "conf.gro",
            "-p",
            "topol.top",
            "-o",
            "flat.tpr",
        ],
        cwd=tmp_path,
        check=True,
    )
    f = _facts(tmp_path, "-s", "flat.tpr")
    restraints = f["system"]["restraints"]
    assert restraints["atoms"] == 1
    flat = restraints["groups"][0]["flat_bottom"][0]
    assert flat == pytest.approx(
        {"geometry": 1, "radius_nm": 0.12, "k_kj_mol_nm2": 250}
    )


@pytest.mark.parametrize("change,duplicates,gaps", [(0, 0, 0), (-1, 1, 1), (1, 1, 1)])
def test_late_trajectory_timestamps(change, duplicates, gaps):
    times = np.arange(1000000, 1000201, dtype=np.float32)
    times[42] += change
    universe = SimpleNamespace(
        atoms=[0],
        load_new=lambda path: None,
        trajectory=[SimpleNamespace(time=float(t)) for t in times],
    )
    observed = facts_module.describe_trajectory(universe, "late.xtc")
    assert observed["repeated_or_backward"] == duplicates

    assert observed["gaps"] == gaps


@pytest.mark.parametrize("path", ["mdp/time_ns", "log/time_ns"])
def test_run_length_is_measured_after_extension(path):
    item = {"id": "length", "source": "user", "stage": "run", "check": {"code": path}}
    facts = {"mdp": {"time_ns": 0.004}, "log": {"time_ns": 0.006}}
    for expected, status in [(0.004, "mismatch"), (0.006, "match")]:
        item["expected"] = expected
        rows, _ = check.evaluate({"items": [item]}, {}, "run", facts, "production")
        assert rows[-1]["status"] == status


def test_empty_energy_interval_is_not_a_valid_average(tmp_path, monkeypatch):
    monkeypatch.setattr(
        facts_module.subprocess,
        "run",
        lambda *a, **kw: SimpleNamespace(
            returncode=0,
            stdout="All statistics are over 0 points\nTemperature -nan -- -nan 0 (K)\n",
        ),
    )
    with pytest.raises(ValueError, match="No energy samples"):
        facts_module.describe_energy(
            "gmx", tmp_path / "fake.edr", ["Temperature"], 1000
        )
    rows, _ = check.evaluate(
        {"items": []}, {}, "run", {"energy": {"Temperature": {"average": "-nan"}}}
    )
    assert any(
        row["id"] == "fixed/finite-Temperature" and row["status"] == "mismatch"
        for row in rows
    )


@pytest.mark.parametrize("stride,count", [(0.04, 501), (0.1, 20001)])
def test_fractional_interval_with_mixed_float32_precision(stride, count):
    times = (np.arange(count) * stride).astype(np.float32)

    def describe(values):
        universe = SimpleNamespace(
            atoms=[0],
            load_new=lambda path: None,
            trajectory=[SimpleNamespace(time=float(t)) for t in values],
        )
        return facts_module.describe_trajectory(universe, "fractional.xtc")

    assert describe(times)["gaps"] == 0
    assert describe(np.delete(times, 10))["gaps"] == 1


def test_quiet_grompp_needs_preprocessing_evidence(tmp_path):
    log = tmp_path / "grompp.log"
    quiet = "Generating 1-4 interactions: fudge = 1\nThis run will generate roughly 0 Mb of data\n"
    log.write_text(quiet)
    assert not facts_module.describe_grompp(log)["errors"]
    for failure in ["Killed", "Software inconsistency error:\nBad input"]:
        log.write_text(quiet + failure + "\n")
        assert facts_module.describe_grompp(log)["errors"]


def test_reverse_times_are_not_gaps(tmp_path):
    universe = SimpleNamespace(atoms=[0], load_new=lambda path: None, trajectory=[])
    with pytest.raises(ValueError, match="No trajectory frames"):
        facts_module.describe_trajectory(universe, tmp_path / "empty.xtc")
    universe.trajectory = [SimpleNamespace(time=t) for t in (30, 20, 10, 5)]
    result = facts_module.describe_trajectory(universe, tmp_path / "reverse.xtc")
    assert result["gaps"] == 0 and result["repeated_or_backward"] == 3
    assert "interval_ps" not in result


def test_one_short_interval_invalidates_uniform_trajectory():
    times = np.arange(101) * 0.2
    times[75:] -= 0.1
    universe = SimpleNamespace(
        atoms=[0],
        load_new=lambda _: None,
        trajectory=[SimpleNamespace(time=t) for t in times.astype(np.float32)],
    )
    observed = facts_module.describe_trajectory(universe, "short.xtc")
    assert observed["interval_ps"] == 0.2
    assert observed["gaps"] == 0
    assert ("trajectory-short_intervals", 0, 1) in list(
        check.fixed_checks("analysis", {"trajectory": observed})
    )
