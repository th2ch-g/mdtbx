import pytest

from mdtbx.utils.convergence import convergence_ranges


def _xvg(path, times):
    path.write_text('@ title "test"\n' + "".join(f"{time} 0\n" for time in times))
    return path


def test_convergence_ranges_use_common_equal_duration_interval(tmp_path):
    first = _xvg(tmp_path / "first.xvg", [index / 2 for index in range(9)])
    second = _xvg(tmp_path / "second.xvg", [1 + index / 2 for index in range(9)])

    ranges = convergence_ranges([first, second], 0.0, None, 3)

    assert ranges["effective_begin_ps"] == 1.0
    assert ranges["effective_end_ps"] == 4.0
    assert ranges["blocks"] == [(1.0, 1.995), (2.0, 2.995), (3.0, 4.0)]


def test_convergence_ranges_require_two_samples_per_block(tmp_path):
    sparse = _xvg(tmp_path / "sparse.xvg", [0, 20])

    with pytest.raises(ValueError, match="at least 2 samples"):
        convergence_ranges([sparse], 0.0, None, 2)


def test_sampling_respects_initial_step_and_time_origin(tmp_path):
    from mdtbx.utils.convergence import sample_range

    path = _xvg(tmp_path / "off-grid.xvg", [2.31 + i / 100 for i in range(30)])
    status = {
        "window": 0,
        "log_finished": True,
        "nstdhdl": 10,
        "dt_ps": 0.001,
        "init_step": 303,
        "last_step": 606,
        "tinit_ps": 2.0,
        "complete": True,
    }
    times = sample_range([status], [(0, path)], 0, None, allow_partial=False)
    assert times == pytest.approx((2.31, 2.60, False))
    with pytest.raises(ValueError, match="--end"):
        sample_range([status], [(0, path)], 0, 1000, allow_partial=False)


def test_rerun_selects_rounded_trr_endpoints(tmp_path):
    from mdtbx.utils.convergence import sample_range

    status = {
        "window": 0,
        "log_finished": True,
        "nstxout": 1,
        "dt_ps": 0.1,
        "init_step": 10000,
        "last_step": 10003,
        "tinit_ps": 0,
        "complete": True,
    }
    path = _xvg(
        tmp_path / "rounded.xvg", [1000.0, 1000.099976, 1000.200012, 1000.299988]
    )
    start, stop, partial = sample_range(
        [status], [(0, path)], 1000.1, 1000.3, allow_partial=False, rerun=True
    )
    assert (start, stop, partial) == (1000.099976, 1000.299988, False)
    with pytest.raises(ValueError, match="two samples"):
        sample_range(
            [status], [(0, path)], 1000.25, None, allow_partial=False, rerun=True
        )


def test_partial_samples_can_lead_an_open_log_but_not_the_target(tmp_path):
    from mdtbx.utils.convergence import sample_range

    status = {
        "window": 0,
        "log_finished": False,
        "nstdhdl": 1,
        "dt_ps": 1.0,
        "init_step": 0,
        "last_step": 5,
        "target_step": 10,
        "tinit_ps": 0,
        "complete": False,
    }
    path = _xvg(tmp_path / "running.xvg", range(7))
    assert sample_range([status], [(0, path)], 0, None, allow_partial=True) == (
        0,
        6,
        True,
    )
    _xvg(path, range(12))
    with pytest.raises(ValueError, match="beyond"):
        sample_range([status], [(0, path)], 0, None, allow_partial=True)
    path.write_text("0 0\n1 0\n2 0.5")
    with pytest.raises(ValueError, match="Unterminated"):
        sample_range([status], [(0, path)], 0, None, allow_partial=True)
