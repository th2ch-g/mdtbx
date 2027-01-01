import math
import re
from pathlib import Path

from .gmx_log import IncompleteRunError


def xvg_times(path, *, window=None):
    times = []
    columns = None
    with Path(path).open() as handle:
        for number, line in enumerate(handle, 1):
            stripped = line.strip()
            if not stripped or stripped[0] in {"#", "@"}:
                if window is not None and stripped.startswith("@"):
                    state = re.search(r"\bsubtitle\b.*?\bstate\s+(\d+):", stripped)
                    if state and int(state[1]) != window:
                        raise ValueError(
                            f"Wrong lambda state in {path} for window {window}"
                        )
                continue
            if not line.endswith("\n"):
                raise ValueError(f"Unterminated XVG sample at {path}:{number}")
            try:
                row = list(map(float, stripped.split()))
            except ValueError as exc:
                raise ValueError(f"Invalid XVG sample at {path}:{number}") from exc
            if columns is None:
                columns = len(row)
            if len(row) != columns or columns < 2 or not all(map(math.isfinite, row)):
                raise ValueError(
                    f"Malformed or non-finite XVG sample at {path}:{number}"
                )
            if times and row[0] <= times[-1]:
                raise ValueError(f"Repeated or decreasing time at {path}:{number}")
            times.append(row[0])
    if not times:
        raise ValueError(f"No time samples found in {path}")
    return times


def _window_span(status, path, begin, end, rerun, allow_partial):
    stride = status["nstxout" if rerun else "nstdhdl"]
    dt = status["dt_ps"]
    origin = status["tinit_ps"]
    if stride <= 0 or not math.isfinite(dt) or dt <= 0 or not math.isfinite(origin):
        raise ValueError(f"Invalid TPR sampling interval for {path}")
    initial = status["init_step"]
    first = initial + (-initial % stride)
    # Before mdrun closes the log, nstlog can lag behind the trajectory.
    limit = status["last_step"] if status["log_finished"] else status["target_step"]
    count = (limit - first) // stride + 1
    times = xvg_times(path, window=None if rerun else status["window"])
    if len(times) > count:
        raise ValueError(f"Samples beyond the run endpoint in {path}")
    selected = 0
    for i, time in enumerate(times):
        expected = origin + (first + i * stride) * dt
        # Delta H uses four decimals. Rerun timestamps can come from float32 TRR.
        precision = (5e-7 + abs(expected) * 2**-24) if rerun else 5e-5
        if abs(time - expected) > min(precision + math.ulp(expected), stride * dt / 2):
            raise ValueError(
                f"Unexpected sample time in {path}: expected {expected:g} ps, got {time:g} ps"
            )
        if expected + math.ulp(expected) < begin or (
            end is not None and expected - math.ulp(expected) > end
        ):
            continue
        if not selected:
            start = time
        stop = time
        selected += 1
    truncated = len(times) < count
    if truncated and not allow_partial:
        raise IncompleteRunError(
            f"Incomplete XVG in {path}: expected {count} samples, found {len(times)}"
        )
    last = origin + (first + (len(times) - 1) * stride) * dt
    if end is not None and end > last + math.ulp(last):
        raise ValueError(f"--end exceeds the last sample at {last:g} ps in {path}")
    if selected < 2:
        raise ValueError(f"Fewer than two samples in the requested interval in {path}")
    return start, stop, truncated


def sample_range(statuses, files, begin, end, *, allow_partial, rerun=False):
    """Check every scheduled sample before applying analysis time filters."""
    if not math.isfinite(begin) or (end is not None and not math.isfinite(end)):
        raise ValueError("Analysis times must be finite")
    spans = [
        _window_span(statuses[index], path, begin, end, rerun, allow_partial)
        for index, path in files
    ]
    partial = (
        any(not s["complete"] for s in statuses)
        or len({s["last_step"] for s in statuses}) > 1
        or any(truncated for _, _, truncated in spans)
    )
    start = max(a for a, _, _ in spans)
    stop = min(b for _, b, _ in spans)
    if stop <= start:
        raise ValueError("No common analysis time interval")
    return start, stop, partial


def convergence_ranges(paths, begin, end, block_count):
    if block_count < 2:
        raise ValueError("--convergence-blocks must be at least 2")
    samples = [xvg_times(path) for path in dict.fromkeys(Path(path) for path in paths)]
    effective_begin = max(float(begin), *(values[0] for values in samples))
    effective_end = min(
        *(values[-1] for values in samples),
        float(end) if end is not None else math.inf,
    )
    if effective_end <= effective_begin:
        raise ValueError("FEP inputs have no common convergence-analysis time range")
    edges = [
        effective_begin + (effective_end - effective_begin) * index / block_count
        for index in range(block_count + 1)
    ]
    # gmx bar includes both ends, so stop short of the next block's first sample.
    spacing = min(
        following - current
        for values in samples
        for current, following in zip(values, values[1:])
        if following > current
    )
    blocks = [
        (left, right if right == edges[-1] else right - 0.01 * spacing)
        for left, right in zip(edges, edges[1:])
    ]
    for block_begin, block_end in blocks:
        for values in samples:
            count = sum(block_begin <= value <= block_end for value in values)
            if count < 2:
                raise ValueError(
                    "Each convergence block requires at least 2 samples in every input"
                )
    return {
        "effective_begin_ps": effective_begin,
        "effective_end_ps": effective_end,
        "blocks": blocks,
        "cumulative": [(effective_begin, block_end) for block_end in edges[1:]],
    }
