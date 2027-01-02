"""Trace transformed GROMACS files to the original MD segments."""

import hashlib
import json
import re
import subprocess
import sys
import tempfile
from contextlib import contextmanager
from pathlib import Path

from .gmx import gmx_group, gmx_groups
from .paths import fingerprint


def _inputs(command, flag, *, many=False):
    if command.count(flag) != 1:
        raise ValueError(f"Expected exactly one {flag} option")
    files = []
    for item in command[command.index(flag) + 1 :]:
        if item.startswith("-"):
            break
        files.append(item)
    if not files or not many and len(files) != 1:
        raise ValueError(f"Invalid file list after {flag}")
    return files


def _append_step(history, step):
    path = Path(history)
    steps = json.loads(path.read_text()) if path.exists() else []
    if not isinstance(steps, list):
        raise ValueError(f"Invalid analysis history: {history}")
    steps.append(step)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(steps, indent=2) + "\n")
    temporary.replace(path)


def record_pacs(history, args, cycles, reference, topology, trajectory):
    _append_step(
        history,
        {
            "command": ["mdtbx", "pacs_trjcat"],
            "trajectories": [
                fingerprint(f) for files in cycles.values() for f in files
            ],
            "tpr": fingerprint(reference),
            "index": fingerprint(args.index) if args.index else None,
            "selections": [
                args.fit_selection,
                args.centering_selection,
                args.keep_selection,
            ],
            "skip": args.skip,
            "pbc": args.pbc,
            "output_tpr": fingerprint(topology),
            "output": fingerprint(trajectory),
        },
    )


def _times(path):
    import numpy as np
    from MDAnalysis.coordinates.core import reader

    with reader(str(path)) as frames:
        times = np.fromiter((frame.time for frame in frames), dtype=float)
    if not times.size or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
        raise ValueError(f"Expected strictly increasing finite times in {path}")
    return times


def _joined_times(command, inputs, selections):
    import numpy as np

    if {"-b", "-e", "-dt"} & set(command):
        raise ValueError("Join full segments first and select frames with trjconv")
    parts = [_times(path) for path in inputs]
    if "-settime" in command:
        if len(selections) != len(parts):
            raise ValueError("Pipe one -settime answer per segment")
        unit = _inputs(command, "-tu")[0] if "-tu" in command else "ps"
        factors = {"fs": 0.001, "ps": 1, "ns": 1e3, "us": 1e6, "ms": 1e9, "s": 1e12}
        if unit not in factors:
            raise ValueError(f"Unsupported trjcat time unit: {unit}")
        shift = end = 0.0
        for times, answer in zip(parts, selections, strict=True):
            if answer.lower() != "l":
                start = end if answer.lower() == "c" else float(answer) * factors[unit]
                if not np.isfinite(start):
                    raise ValueError("Expected a finite trjcat start time")
                shift = start - times[0]
            times += shift
            end = times[-1]
    elif "-nosort" not in command:
        parts.sort(key=lambda times: times[0])
    retained = [parts[0]]
    for previous, times in zip(parts, parts[1:]):
        start, last = np.float32(times[0]), np.float32(previous[-1])
        if start < last or (start == last and min(len(previous), len(times)) == 1):
            raise ValueError(
                "Overlapping trjcat segments would discard frames. Check -settime"
            )
        retained.append(times[1:] if start == last else times)
    return np.concatenate(retained)


def _check_join(expected, output):
    import numpy as np

    actual = _times(output)
    if actual.shape != expected.shape or not np.allclose(
        actual, expected, rtol=0, atol=np.abs(np.spacing(expected.astype(np.float32)))
    ):
        raise ValueError(
            f"Joined trajectory does not retain the input frame times: {output}"
        )
    return {"frames": len(actual), "first_ps": actual[0], "last_ps": actual[-1]}


def _groups(tpr, index):
    if index:
        return gmx_groups(index)
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "groups.ndx"
        subprocess.run(
            ["gmx", "make_ndx", "-f", tpr, "-o", path],
            input="q\n",
            text=True,
            stdout=subprocess.DEVNULL,
            check=True,
        )
        return gmx_groups(path)


def _selection_count(command):
    if command[1] == "convert-tpr":
        if {"-extend", "-until", "-nsteps", "-zeroq"} & set(command):
            raise ValueError("Record convert-tpr only for group selection")
        return 1
    count = 1 + ("-center" in command)
    if "-fit" in command and _inputs(command, "-fit")[0] != "none":
        count += 1
    if "-pbc" in command and _inputs(command, "-pbc")[0] == "cluster":
        count += 1
    return count


@contextmanager
def _record_groups(step, tpr, index):
    answers = step["selections"]
    expected = _selection_count(step["command"])
    if len(answers) != expected:
        raise ValueError(f"Expected {expected} group selections, got {len(answers)}")
    groups = _groups(tpr, index)
    numbers = []
    for answer in answers:
        number, atoms = gmx_group(groups, answer)
        numbers.append(number)
    if len(set(atoms)) != len(atoms):
        raise ValueError("Repeated atoms in output selection")
    with tempfile.TemporaryFile(mode="w+", encoding="utf-8") as output:
        try:
            yield {"input": "".join(f"{i}\n" for i in numbers), "stdout": output}
        finally:
            output.seek(0)
            text = output.read()
            sys.stdout.write(text)
    selected = [int(n) for n in re.findall(r"(?m)^Selected\s+(\d+):", text)]
    # GROMACS automatically selects a single available group.
    if selected != numbers and (selected or len(groups) != 1):
        raise ValueError(f"GROMACS selected groups {selected}, expected {numbers}")
    step["group_number"] = number
    step["group_name"] = groups[number][0]
    step["atom_count"] = len(atoms)
    step["atom_order"] = hashlib.sha256(atoms.astype("<i8").tobytes()).hexdigest()
    if all(i == atom for i, atom in enumerate(atoms)):
        step["ordered_count"] = len(atoms)


@contextmanager
def record_analysis(history, command):
    if not history:
        yield {}
        return
    if (
        len(command) < 2
        or command[0] != "gmx"
        or command[1] not in {"trjcat", "trjconv", "convert-tpr"}
    ):
        raise ValueError("Record only gmx trjcat, trjconv or convert-tpr")
    tool = command[1]
    output = Path(_inputs(command, "-o")[0])
    inputs = (
        [] if tool == "convert-tpr" else _inputs(command, "-f", many=tool == "trjcat")
    )
    tpr = _inputs(command, "-s")[0] if tool != "trjcat" else None
    index = _inputs(command, "-n")[0] if "-n" in command else None
    if tool == "trjcat" and ("-demux" in command or index):
        raise ValueError("Record trjcat with full segments and a single output")
    path = Path(history)
    if path.resolve() == output.resolve() or output.exists():
        raise ValueError(f"Use a new output file distinct from the history: {output}")
    options = {}
    if tool != "trjcat" or "-settime" in command:
        if sys.stdin.isatty():
            raise ValueError(
                "Pipe the group selections or times to the recorded command"
            )
        options["input"] = sys.stdin.read()
    step = {
        "command": command,
        "trajectories": [fingerprint(f) for f in inputs],
        "tpr": fingerprint(tpr) if tpr else None,
        "index": fingerprint(index) if index else None,
        "selections": [
            s.strip() for s in options.get("input", "").splitlines() if s.strip()
        ],
    }
    if tool == "trjcat":
        expected = _joined_times(command, inputs, step["selections"])
        yield options
        step["join"] = _check_join(expected, output)
    else:
        with _record_groups(step, tpr, index) as options:
            yield options
    step["output"] = fingerprint(output)
    _append_step(path, step)


def analysis_parents(facts, runs):
    """Propagate source TPRs and output selections through the recorded steps."""
    try:
        return _trace(facts, runs)
    except (KeyError, TypeError, AttributeError, IndexError) as error:
        raise ValueError("Invalid analysis history or run record") from error


def _trace(facts, runs):
    topologies = {key: (key, None) for key in runs}
    counts = {key: run.get("atoms") for key, run in runs.items()}
    trajectories = {}
    for key, run in runs.items():
        for digest in run["trajectories"]:
            trajectories.setdefault(digest, (set(), None))[0].add(key)
    for step in facts.get("history", []):
        tool = step["command"][1]
        if tool == "trjcat" and not step.get("join"):
            raise ValueError(
                "Recreate the recorded trjcat join with frame-time verification"
            )
        inputs = [trajectories.get(digest) for digest in step["trajectories"]]
        ref = topologies.get(step["tpr"])
        groups = step["selections"]
        group = None
        if tool in {"trjconv", "convert-tpr"}:
            if not step.get("atom_order") or not step.get("atom_count"):
                raise ValueError(
                    "Recreate the analysis history with verified group selections"
                )
            if len(groups) != _selection_count(step["command"]):
                return set()
            answer = groups[-1]
            if answer.isdigit():
                if int(answer) != step["group_number"]:
                    return set()
            elif answer.casefold() != step["group_name"].casefold():
                return set()
            count = counts.get(step["tpr"])
            if not count and step["index"] is None and step["group_number"] == 0:
                count = step["atom_count"]
            if not count or step.get("ordered_count") != count:
                group = (ref[1] if ref else None, step["atom_order"])
        elif tool == "pacs_trjcat":
            group = (groups[-1].strip().casefold(), step["index"])
        output = step["output"]
        if tool == "convert-tpr":
            if ref and groups:
                topologies[output] = (ref[0], group or ref[1])
                counts[output] = step["atom_count"]
        elif inputs and all(inputs):
            parents = set.union(*(i[0] for i in inputs))
            selection = inputs[0][1]
            if tool == "trjcat" and all(i[1] == selection for i in inputs):
                trajectories[output] = (parents, selection)
            elif (
                tool in {"trjconv", "pacs_trjcat"}
                and ref
                and ref[0] in parents
                and ref[1] == selection
                and all(i[1] == selection for i in inputs)
                and groups
            ):
                trajectories[output] = (parents, group or selection)
                if tool == "pacs_trjcat":
                    topologies[step["output_tpr"]] = (ref[0], group or selection)
    ref = topologies.get(facts.get("tpr_sha256"))
    data = trajectories.get(facts.get("trajectory_sha256"))
    if not ref or not data or ref[0] not in data[0] or ref[1] != data[1]:
        return set()
    return data[0]
