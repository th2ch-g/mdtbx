"""Recover known profiles from synthetic umbrella samples."""

import sys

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
