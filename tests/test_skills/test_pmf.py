"""Recover known profiles from synthetic umbrella samples."""

import sys
from types import SimpleNamespace

import numpy as np
import pytest

from mdtbx.utils import skill

sys.path.insert(0, str(skill.available()["md-enhanced"] / "scripts"))
import pmf  # noqa: E402

KT = pmf.GAS_CONSTANT * 300


def draw(energy, grid, window, count, rng, unit=1.0, periodic=False):
    bias = (
        0.5 * window["k"] * (pmf.offset(grid, window["center"], periodic) * unit) ** 2
    )
    weight = np.exp(-(energy - energy.min() + bias) / KT)
    step = grid[1] - grid[0]
    values = rng.choice(grid, size=count, p=weight / weight.sum())
    return values + rng.uniform(-step / 2, step / 2, count)


def windows(centers, k):
    return [{"center": c, "k": k, "temperature": 300.0} for c in centers]


def test_distance_profile_and_jacobian():
    rng = np.random.default_rng(1)
    grid = np.linspace(0.3, 2.0, 4001)
    energy = 40 * (grid - 1.0) ** 2 - 2 * KT * np.log(grid)
    setup = windows(np.arange(0.5, 1.71, 0.1), 600.0)
    samples = [draw(energy, grid, w, 3000, rng) for w in setup]
    edges = np.linspace(0.5, 1.7, 31)
    r, found, error, overlap, _ = pmf.profile(
        samples, setup, edges, angular=False, periodic=False, jacobian=True
    )
    expected = 40 * (r - 1.0) ** 2
    difference = found - expected
    assert np.std(difference) < 0.3
    assert np.all(error < 1.0)
    assert np.diag(overlap, 1).min() > pmf.MINIMUM_OVERLAP


def test_dihedral_profile_crosses_the_periodic_boundary():
    rng = np.random.default_rng(2)
    grid = np.linspace(-180, 180, 3600, endpoint=False)
    energy = 8 * (1 + np.cos(np.radians(grid) * 2 - 0.5))
    setup = windows(np.arange(-180, 180, 20), 100.0)
    samples = [
        pmf.offset(draw(energy, grid, w, 3000, rng, np.pi / 180, True), 0, True)
        for w in setup
    ]
    edges = np.linspace(-180, 180, 37)
    phi, found, _, _, _ = pmf.profile(
        samples, setup, edges, angular=True, periodic=True
    )
    expected = 8 * (1 + np.cos(np.radians(phi) * 2 - 0.5))
    assert len(phi) == 36
    assert np.std(found - expected) < 0.3


def test_windows_without_overlap_are_reported():
    rng = np.random.default_rng(3)
    setup = windows([0.5, 2.0], 5000.0)
    samples = [rng.normal(w["center"], np.sqrt(KT / w["k"]), 2000) for w in setup]
    overlap = pmf.profile(
        samples, setup, np.linspace(0.3, 2.2, 40), angular=False, periodic=False
    )[3]
    assert overlap[0, 1] < pmf.MINIMUM_OVERLAP


def test_pullx_column_is_chosen_by_legend(tmp_path):
    path = tmp_path / "pullx.xvg"
    rows = "".join(f"{t} {t + 1} {t + 2} {-t}\n" for t in range(20))
    path.write_text(
        '@ s0 legend "1"\n@ s1 legend "1 ref"\n@ s2 legend "2"\n' + rows + "20 1"
    )
    assert pmf.read_pullx(path, 2, 5).tolist() == [-t for t in range(5, 20)]
    with pytest.raises(ValueError, match="no column"):
        pmf.read_pullx(path, 3, 0)


def test_pullx_without_legends_is_read_only_when_unambiguous(tmp_path):
    path = tmp_path / "pullx.xvg"
    path.write_text("".join(f"{t} {t + 1}\n" for t in range(20)))
    assert pmf.read_pullx(path, 1, 0)[0] == 1
    path.write_text("".join(f"{t} {t + 1} {t + 2}\n" for t in range(20)))
    for coordinate in (1, 2):
        with pytest.raises(ValueError, match="no column"):
            pmf.read_pullx(path, coordinate, 0)


COORDINATE = """
   pull-coord {number}:
   type                           = umbrella
   geometry                       = distance
   dim (3):
      dim[0]={x}
      dim[1]=1
      dim[2]=1
   start                          = false
   init                           = {init}
   rate                           = 0
   k                              = 1000
   kB                             = 1000"""


@pytest.mark.parametrize(
    "second, x, options, message",
    [
        ((1.0, 1.0), 1, [], None),
        ((1.0, 1.1), 1, [], "differ in other_coordinates"),
        ((1.0, 1.0), 0, ["--jacobian"], "three dimensions"),
    ],
    ids=["same bias", "other centre moves", "not three-dimensional"],
)
def test_other_coordinates_and_dimensions(
    tmp_path, monkeypatch, capsys, second, x, options, message
):
    rng = np.random.default_rng(4)
    dumps, tprs, pullx = {}, [], []
    for number, other in enumerate(second):
        center = 1.0 + 0.05 * number
        dumps[f"{number}.tpr"] = (
            "\n   ref-t:  300\n"
            + COORDINATE.format(number=0, init=center, x=x)
            + COORDINATE.format(number=1, init=other, x=1)
            + "\n   disre = No\n"
        )
        values = rng.normal(center, np.sqrt(KT / 1000), 500)
        path = tmp_path / f"{number}.xvg"
        path.write_text(
            '@ s0 legend "1"\n@ s1 legend "2"\n'
            + "".join(f"{time} {value} 1\n" for time, value in enumerate(values))
        )
        tprs.append(f"{number}.tpr")
        pullx.append(str(path))
    monkeypatch.setattr(
        pmf.subprocess,
        "run",
        lambda command, **_kwargs: SimpleNamespace(stdout=dumps[command[-1]]),
    )
    arguments = ["--tpr", *tprs, "--pullx", *pullx, "-b", "0", "--bins", "10"]
    arguments += ["-o", str(tmp_path / "pmf.csv"), *options]
    if message is None:
        assert pmf.main(arguments) == 0
        assert '"2":' in capsys.readouterr().out
    else:
        with pytest.raises(SystemExit) as stopped:
            pmf.main(arguments)
        assert message in f"{stopped.value}{capsys.readouterr().err}"
