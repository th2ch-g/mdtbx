"""Recover known profiles from synthetic umbrella samples."""

import sys
from types import SimpleNamespace

import numpy as np
import pytest

from mdtbx.utils import skill

sys.path.insert(0, str(skill.available()["md-enhanced"] / "scripts"))
import pmf  # noqa: E402

KT = pmf.GAS_CONSTANT * 300


@pytest.fixture
def reus(tmp_path, monkeypatch):
    rng = np.random.default_rng(21)
    tprs, inputs, files = [], [], []
    for i, center in enumerate([0.38, 0.40]):
        folder = tmp_path / str(i)
        folder.mkdir()
        (folder / "index.ndx").write_text("[ X ]\n1\n[ Y ]\n2\n")
        path = folder / "plumed.dat"
        path.write_text(
            "a: GROUP NDX_FILE=index.ndx NDX_GROUP=X\n"
            "b: GROUP NDX_FILE=index.ndx NDX_GROUP=Y\n"
            "d: DISTANCE ATOMS=a,b\n"
            f"r: RESTRAINT ARG=d AT={center} KAPPA=1000\n"
            "PRINT ARG=d,r.bias STRIDE=20 FILE=COLVAR\n"
        )
        values = rng.normal(center, 0.045, 300)
        sample = folder / f"COLVAR.{i}"
        sample.write_text(
            "#! FIELDS time d r.bias\n"
            + "".join(
                f"{time:.6f} {v:.6f} {500 * (v - center) ** 2:.6f}\n"
                for time, v in enumerate(values)
            )
        )
        tprs.append(str(folder / "run.tpr"))
        inputs.append(str(path))
        files.append(str(sample))
    monkeypatch.setattr(
        pmf.subprocess,
        "run",
        lambda *a, **kw: SimpleNamespace(stdout="  ref-t:  300\n"),
    )
    return [
        "--tpr",
        *tprs,
        "--plumed",
        *inputs,
        "--colvar",
        *files,
        "-b",
        "5",
        "--bins",
        "8",
        "-o",
        str(tmp_path / "output.csv"),
    ]


def test_plumed_reus_profile(reus, tmp_path):
    assert pmf.main(reus) == 0
    data = np.loadtxt(tmp_path / "output.csv", delimiter=",", skiprows=1)
    assert data.shape[1] == 3 and np.isfinite(data).all()
    assert data[:, 1].min() == 0


def test_colvar_from_another_window_fails(reus):
    i = reus.index("--colvar") + 1
    reus[i], reus[i + 1] = reus[i + 1], reus[i]
    with pytest.raises(ValueError, match="bias does not match"):
        pmf.main(reus)


def test_reus_rejects_group_changes(reus, tmp_path):
    (tmp_path / "1/index.ndx").write_text("[ X ]\n3\n[ Y ]\n2\n")
    with pytest.raises(SystemExit, match="index files differ"):
        pmf.main(reus)


def test_reus_rejects_other_bias(reus, tmp_path):
    with (tmp_path / "1/plumed.dat").open("a") as f:
        f.write("second: RESTRAINT ARG=d AT=0.3 KAPPA=10\n")
    with pytest.raises(ValueError, match="Unsupported PLUMED action"):
        pmf.main(reus)


def test_reus_restart_requires_ordered_samples(reus, tmp_path):
    source = tmp_path / "0/plumed.dat"
    source.write_text("RESTART\n" + source.read_text())
    with (tmp_path / "0/COLVAR.0").open("a") as handle:
        handle.write("#! FIELDS time d r.bias\n0 0.38 0\n")
    with pytest.raises(ValueError, match="unordered"):
        pmf.main(reus)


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


GROUPS = """
   pull-group 0:
     atom: not available
     pbcatom = -1
   pull-group 1:
     atom (1):
        atom[0]=8
     pbcatom = -1
   pull-group 2:
     atom (1):
        atom[0]=25
     pbcatom = -1
   pull-ncoords = 1
"""


COORDINATE = """
   pull-coord {number}:
   type                           = umbrella
   geometry                       = distance
   group[0]                       = 1
   group[1]                       = 2
   dim (3):
      dim[0]={x}
      dim[1]=1
      dim[2]=1
   start                          = false
   init                           = {init}
   rate                           = 0
   k                              = 1000
   kB                             = 1000"""


def test_dihedral_arc_does_not_test_the_unsampled_sector(tmp_path, monkeypatch):
    rng = np.random.default_rng(10)
    angles = [150, 160, 170, 180, -170, -160, -150]
    paths = []
    for angle in angles:
        path = tmp_path / f"{angle}.xvg"
        samples = pmf.offset(rng.normal(angle, 9.2, 2000), 0, True)
        np.savetxt(path, np.column_stack((np.arange(2000), samples)))
        paths.append(str(path))

    def dump(command, **kwargs):
        section = COORDINATE.format(number=0, init=command[-1], x=1)
        section = section.replace("distance", "dihedral").replace("1000", "100")
        return SimpleNamespace(stdout="  ref-t: 310\n" + GROUPS + section)

    monkeypatch.setattr(pmf.subprocess, "run", dump)
    args = ["--tpr", *map(str, angles), "--pullx", *paths, "-b", "0"]
    failed = tmp_path / "cycle.csv"
    assert pmf.main([*args, "--dihedral-scan", "cycle", "-o", str(failed)]) == 1
    assert not failed.exists()
    passed = tmp_path / "arc.csv"
    assert pmf.main([*args, "-o", str(passed)]) == 0
    assert passed.is_file()


def test_dihedral_order_keeps_full_cycles_and_long_arcs():
    setup = windows([-180, -90, 0, 90], 100)
    assert pmf.window_order(setup, True, "auto")[1]
    long = windows([-170, -110, -50, 10, 70], 100)
    assert not pmf.window_order(long, True, "auto")[1]
    assert pmf.window_order(long, True, "cycle")[1]
    assert not pmf.window_order(windows(range(-100, 101, 20), 100), True, "auto")[1]
    assert not pmf.window_order(long, True, "arc")[1]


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
            + GROUPS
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


@pytest.mark.parametrize("change", ["atom", "pbcatom", "direction"])
def test_pull_groups_must_match_before_mbar(tmp_path, monkeypatch, change):
    def dump(command, **kwargs):
        other = command[-1] == "b.tpr"
        text = (
            "\n  ref-t: 310\n"
            + GROUPS
            + COORDINATE.format(number=0, init=0.71 + 0.01 * other, x=1)
        )
        if other:
            if change == "atom":
                text = text.replace("atom[0]=8", "atom[0]=18")
            elif change == "pbcatom":
                text = text.replace("pbcatom = -1", "pbcatom = 8")
            else:
                text = text.replace("= 1\n   group[1]", "= 2\n   group[1]").replace(
                    "= 2\n   dim", "= 1\n   dim"
                )
        return SimpleNamespace(stdout=text)

    monkeypatch.setattr(pmf.subprocess, "run", dump)
    paths = [tmp_path / f"{i}.xvg" for i in range(2)]
    for i, path in enumerate(paths):
        path.write_text("".join(f"{t} {t + i}\n" for t in range(20)))
    with pytest.raises(SystemExit, match="differ in"):
        pmf.main(["--tpr", "a.tpr", "b.tpr", "--pullx", *map(str, paths), "-b", "0"])


@pytest.mark.parametrize("row", ["9 0.1", "8 0.1", "10 inf", "10 nan", "10", "10 1 2"])
def test_pullx_invalid_sample(tmp_path, row):
    path = tmp_path / "samples.xvg"
    rows = [f"{i} {i}" for i in range(20)]
    rows[10] = row
    path.write_text("\n".join(rows))
    with pytest.raises(ValueError):
        pmf.read_pullx(path, 1, 12)


def test_copied_pullx_is_rejected_before_mbar(tmp_path, monkeypatch):
    paths = [tmp_path / f"{i}.xvg" for i in (1, 2)]
    for path in paths:
        path.write_text(f"# {path.name}\n" + "".join(f"{i} {i}\n" for i in range(15)))
    monkeypatch.setattr(
        pmf.subprocess, "run", lambda *a, **kw: SimpleNamespace(stdout="")
    )
    monkeypatch.setattr(pmf, "read_window", lambda *a: {})
    with pytest.raises(ValueError, match="Identical sample"):
        pmf.main(["--tpr", "1.tpr", "2.tpr", "--pullx", *map(str, paths), "-b", "0"])
