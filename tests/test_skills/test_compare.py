"""Windows of one calculation may differ only in what defines them."""

import subprocess
import sys

import pytest

from mdtbx.utils import skill

sys.path.insert(0, str(skill.available()["md-check"] / "scripts"))
import compare  # noqa: E402

DUMP = """\
run.tpr:
inputrec:
   integrator                     = md
   nsteps                         = 5000
   ld-seed                        = {seed}
   rcoulomb                       = {cutoff}
   init-lambda-state              = {state}
grpopts:
   ref-t:         310
"""


@pytest.fixture
def dump(monkeypatch):
    outputs = {}

    def fake_run(command, **kwargs):
        return subprocess.CompletedProcess(command, 0, outputs[command[-1]], "")

    monkeypatch.setattr(compare.subprocess, "run", fake_run)
    return outputs


@pytest.mark.parametrize(
    "cutoff, state, expect, code",
    [
        (0.9, 1, ["init-lambda-state"], 0),
        (0.9, 1, [], 1),
        (1.0, 1, ["init-lambda-state"], 1),
        (0.9, 0, ["init-lambda-state"], 1),
        (0.9, 0, [], 0),
    ],
    ids=["window", "not expected", "cutoff changed", "same window twice", "replicas"],
)
def test_only_expected_differences_pass(dump, cutoff, state, expect, code):
    dump["a.tpr"] = DUMP.format(seed=1, cutoff=0.9, state=0)
    dump["b.tpr"] = DUMP.format(seed=2, cutoff=cutoff, state=state)
    arguments = ["a.tpr", "b.tpr"] + (["--expect", *expect] if expect else [])
    assert compare.main(arguments) == code


def test_ensemble_temperature_follows_the_reference(dump):
    for name, value in {"a.tpr": 310, "b.tpr": 320}.items():
        text = DUMP.format(seed=1, cutoff=0.9, state=0).replace("310", str(value))
        dump[name] = text.replace("grp", f"   ensemble-temperature = {value}\ngrp")
    assert compare.main(["a.tpr", "b.tpr", "--expect", "ref-t"]) == 0
    assert compare.main(["a.tpr", "b.tpr"]) == 1
