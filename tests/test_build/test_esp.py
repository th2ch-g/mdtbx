import shutil
import types

import numpy as np
import pytest

from mdtbx.build import esp, gen_modres_resp, gen_resp
from mdtbx.build.pyscf_esp import (
    MK_RADII,
    SHELL_FACTORS,
    electrostatic_potential,
    merz_kollman_grid,
)

WATER = (
    ["O", "H", "H"],
    np.array([[0.0, 0.0, 0.0], [0.9572, 0.0, 0.0], [-0.24, 0.9266, 0.0]]),
)
WATER_MOL = """water
  test

  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 O   0  0
    0.9572    0.0000    0.0000 H   0  0
   -0.2400    0.9266    0.0000 H   0  0
  1  2  1  0
  1  3  1  0
M  END
"""


def test_esp_file_round_trip(tmp_path):
    symbols, coordinates = WATER
    path = tmp_path / "water.esp"

    esp.write_esp(path, coordinates, [[3.0, 0.0, 0.0]], [0.5])

    assert esp.read_esp_coordinates(path) == pytest.approx(coordinates, abs=1e-6)
    assert path.read_text().splitlines()[0] == "    3    1    0"


def test_grid_points_lie_outside_every_scaled_radius():
    symbols, coordinates = WATER

    points = merz_kollman_grid(symbols, coordinates)

    distances = np.linalg.norm(points[:, None] - coordinates[None], axis=2)
    scaled = distances / np.array([MK_RADII[symbol] for symbol in symbols])
    assert scaled.min() >= min(SHELL_FACTORS) - 1e-6
    assert len(points) > 300


def test_grid_rejects_elements_without_a_radius():
    with pytest.raises(ValueError, match="Zn"):
        merz_kollman_grid(["Zn"], [[0.0, 0.0, 0.0]])


def test_ion_potential_approaches_the_point_charge_limit():
    potential = electrostatic_potential(
        ["Na"],
        [[0.0, 0.0, 0.0]],
        [[0.0, 0.0, 10.0]],
        charge=1,
        multiplicity=1,
        memory_gb=1,
    )

    assert potential[0] == pytest.approx(0.529177210903 / 10.0, rel=1e-4)


@pytest.mark.skipif(shutil.which("resp") is None, reason="AmberTools is unavailable")
def test_gen_resp_with_pyscf_gives_symmetric_water_charges(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "water.mol").write_text(WATER_MOL)
    args = types.SimpleNamespace(
        structure="water.mol",
        resname="MOL",
        multiplicity=1,
        charge=0,
        qm="pyscf",
        memory=2,
        threads=1,
        no_opt=True,
    )

    result = gen_resp.run(args)

    lines = (tmp_path / "MOL.mol2").read_text().splitlines()
    start = lines.index("@<TRIPOS>ATOM") + 1
    oxygen, *hydrogens = (float(line.split()[8]) for line in lines[start : start + 3])
    assert result["qm"] == "pyscf"
    assert -0.95 < oxygen < -0.70
    assert hydrogens[0] == pytest.approx(hydrogens[1], abs=1e-3)
    assert oxygen + sum(hydrogens) == pytest.approx(0.0, abs=1e-6)


def test_gen_modres_resp_validates_atom_charge_format(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    args = types.SimpleNamespace(
        structure="residue.mol2",
        resname="MOD",
        sepbond1=None,
        sepbond2=None,
        atomcharge=["invalid"],
        multiplicity=1,
        charge=0,
        qm="pyscf",
        memory=2,
        threads=1,
    )

    with pytest.raises(ValueError, match="ATOM:CHARGE"):
        gen_modres_resp.run(args)


def test_tail_branch_becomes_the_end_of_the_main_chain():
    text = (
        "header\n"
        "   1  DUMM  DU    M    0  -1  -2     0.000      .0        .0      .00000\n"
        "   2  DUMM  DU    M    1   0  -1     1.449      .0        .0      .00000\n"
        "   3  DUMM  DU    M    2   1   0     1.523   111.21       .0      .00000\n"
        "   4  N1    N     M    3   2   1     1.540   111.208  -180.000 -0.4\n"
        "   5  C3    CT    M    4   3   2     1.466    42.955    53.015 -0.1\n"
        "   6  C6    C     S    5   4   3     1.545   107.221    23.757  0.6\n"
        "   7  O2    O     E    6   5   4     1.228   123.216   -94.009 -0.5\n"
        "   8  H5    H1    E    5   4   3     1.096   108.833   141.582  0.1\n"
        "\nLOOP\n"
    )

    lines = gen_modres_resp._finish_main_chain(text, "C6").splitlines()

    rows = [line.split() for line in lines[4:9]]
    assert [row[1] for row in rows] == ["N1", "C3", "H5", "C6", "O2"]
    assert rows[3][3] == "M"
    assert rows[4][4:7] == ["7", "5", "4"]
    assert lines[-1] == "LOOP"
