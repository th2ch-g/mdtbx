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


PULL = """\
   pull-group 1:
     atom (1):
        atom[0]=4
     weight: not available
     pbcatom                        = -1
   pull-ncoords                   = 2
   pull-coord 0:
   type                           = umbrella
   dim (3):
      dim[0]=1
   init                           = {init}
   k                              = {k}
   kB                             = {k}
   pull-coord 1:
   type                           = umbrella
   init                           = {other}
   k                              = 500
   kB                             = 500
   disre                          = No
grpopts:
"""


@pytest.mark.parametrize(
    "init, k, other, code",
    [(1.1, 1000, 1, 0), (1.1, 3000, 1, 1), (1.1, 1000, 1.1, 1), (1.0, 1000, 1, 1)],
    ids=["window", "force constant", "other coordinate", "same window twice"],
)
def test_every_pull_coordinate_is_compared(dump, init, k, other, code):
    base = DUMP.format(seed=1, cutoff=0.9, state=0)
    values = [(1.0, 1000, 1), (1.2, 1000, 1), (init, k, other)]
    for number, (first, constant, second) in enumerate(values):
        pull = PULL.format(init=first, k=constant, other=second)
        dump[f"{number}.tpr"] = base.replace("grpopts:\n", pull)
    arguments = [*dump, "--expect", "pull-coord1-init"]
    assert compare.main(arguments) == code
    found = compare.read_run_parameters(dump["2.tpr"])
    assert (found["pull-coord1-k"], found["pull-coord2-init"]) == (k, other)
    assert (found["pull-group1-atom[0]"], found["disre"]) == (4, "No")


@pytest.mark.parametrize("tolerance, code", [(0.005, 0), (-1, 1)])
def test_a_chosen_pair_list_radius_is_compared(dump, tolerance, code):
    base = DUMP.format(seed=1, cutoff=0.9, state=0)
    for radius in (1.0, 1.2):
        extra = f"   verlet-buffer-tolerance = {tolerance}\n   rlist = {radius}\n"
        dump[f"{radius}.tpr"] = base.replace("grpopts:", extra + "grpopts:")
    assert compare.main([*dump]) == code


def test_ensemble_temperature_follows_the_reference(dump):
    for name, value in {"a.tpr": 310, "b.tpr": 320}.items():
        text = DUMP.format(seed=1, cutoff=0.9, state=0).replace("310", str(value))
        dump[name] = text.replace("grp", f"   ensemble-temperature = {value}\ngrp")
    assert compare.main(["a.tpr", "b.tpr", "--expect", "ref-t"]) == 0
    assert compare.main(["a.tpr", "b.tpr"]) == 1


@pytest.mark.parametrize(
    "kb,free_energy,status", [(1200, "no", 0), (900, "no", 1), (1200, "yes", 1)]
)
def test_derived_umbrella_spring_must_follow_k(dump, kb, free_energy, status):
    for i, k in enumerate([1000, 1000, 1200]):
        body = PULL.format(init=0.38 + 0.02 * i, k=k, other=1)
        if i == 2:
            body = body.replace("kB                             = 1200", f"kB = {kb}")
        dump[str(i)] = DUMP.format(seed=i, cutoff=0.9, state=0).replace(
            "grpopts:", f"   free-energy = {free_energy}\n" + body
        )
    assert (
        compare.main([*dump, "--expect", "pull-coord1-init", "pull-coord1-k"]) == status
    )
