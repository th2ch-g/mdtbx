"""Run the code of the md-msm skill on trajectories with a known answer."""

import re

import numpy as np
import pytest

from mdtbx.utils import skill

TRANSITION = np.array([[0.97, 0.03, 0.0], [0.02, 0.96, 0.02], [0.0, 0.05, 0.95]])
STATIONARY = np.array([10, 15, 6]) / 31


@pytest.fixture(scope="module")
def guide():
    body = skill.read_skill(skill.available()["md-msm"])[1]
    namespace = {}
    for block in re.findall(r"```python\n(.*?)```", body, re.S):
        exec(block, namespace)  # noqa: S102
    return namespace


@pytest.fixture(scope="module")
def trajectories():
    rng = np.random.default_rng(0)
    cumulative = TRANSITION.cumsum(axis=1)
    items = []
    for start in range(20):
        states = [start % 3]
        for value in rng.random(4999):
            states.append(int(np.searchsorted(cumulative[states[-1]], value)))
        items.append(np.array(states))
    return items


def test_clustering_labels_each_trajectory(guide, trajectories):
    rng = np.random.default_rng(1)
    features = [t[:, None] + rng.normal(0, 0.05, (len(t), 1)) for t in trajectories]
    labels, centers = guide["assign"](features, 3, 0)
    assert [len(item) for item in labels] == [5000] * 20
    assert sorted(centers.ravel()) == pytest.approx([0, 1, 2], abs=0.02)
    states = np.rint(centers.ravel()).astype(int)
    assert (
        np.mean(states[np.concatenate(labels)] == np.concatenate(trajectories)) > 0.99
    )


def test_timescales_and_populations(guide, trajectories):
    eigenvalues = np.sort(np.linalg.eigvals(TRANSITION).real)[::-1][1:]
    expected = -1 / np.log(eigenvalues)
    found = guide["implied_timescales"](trajectories, [1, 5, 10], 2)
    assert found == pytest.approx(np.tile(expected, (3, 1)), rel=0.12)

    posterior, symbols = guide["bayesian_msm"](trajectories, 5)
    samples = np.array([m.stationary_distribution for m in posterior.samples])
    assert symbols.tolist() == [0, 1, 2]
    mean, error = samples.mean(axis=0), samples.std(axis=0)
    assert mean == pytest.approx(STATIONARY, abs=0.03)
    # The posterior width must cover the real deviation, unlike std / sqrt(n).
    assert np.all(np.abs(mean - STATIONARY) < 4 * error)

    fundamental = np.linalg.solve(np.eye(2) - TRANSITION[:2, :2], np.ones(2))
    assert posterior.prior.mfpt([0], [2]) == pytest.approx(fundamental[0], rel=0.12)
