"""Combine umbrella windows from GROMACS into a free-energy profile with MBAR.

Read temperatures from the TPRs and harmonic restraints from GROMACS pull
settings or PLUMED distance windows. Use nm for distances and degrees for angles.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
from pymbar import MBAR
from pymbar.timeseries import statistical_inefficiency

GAS_CONSTANT = 0.00831446261815324  # kJ/mol/K
MINIMUM_OVERLAP = 0.03
ANGULAR = frozenset({"angle", "dihedral", "angle-axis"})


def read_temperature(dump):
    match = re.search(r"^\s*ref-t:(.*)", dump, re.MULTILINE)
    if not match or not match[1].split():
        raise ValueError("No reference temperature in TPR")
    temperatures = set(map(float, match[1].split()))
    if len(temperatures) != 1:
        raise ValueError(f"The temperature groups differ: {sorted(temperatures)}")
    value = temperatures.pop()
    if not np.isfinite(value) or value <= 0:
        raise ValueError("The reference temperature must be positive and finite")
    return value


def read_window(dump, coordinate):
    """Return centre, force constant, temperature, and geometry of one TPR."""
    sections = re.split(r"\n\s+pull-coord (\d+):", dump)
    number = str(coordinate - 1)
    if number not in sections[1::2]:
        raise ValueError(f"No pull coordinate {coordinate}")
    bodies = {
        int(index) + 1: re.split(r"\n\s+kB\s+=\s+\S+", text)[0]
        for index, text in zip(sections[1::2], sections[2::2])
    }
    body = bodies.pop(coordinate)

    def field(name):
        return re.search(rf"\n\s+{name}\s+=\s+(\S+)", body)[1]

    if field("type") != "umbrella":
        raise ValueError(f"The coordinate is '{field('type')}', not an umbrella")
    if float(field("rate")) != 0:
        raise ValueError("The centre moves; this is a pulling run, not a window")
    groups = re.search(r"\n\s*pull-group 0:.*?(?=\n\s*pull-ncoords\s*=)", dump, re.S)
    members = re.findall(r"\bgroup\[\s*\d+\]\s*=\s*(\d+)", body)
    if not groups or not members or not re.search(r"\batom\[\s*\d+\]\s*=", groups[0]):
        raise ValueError("Cannot verify pull group membership in TPR")
    definition = re.sub(r"(?m)^[ \t]*(?:init|k)\s*=.*$", "", body)
    return {
        "definitions": [
            hashlib.sha256(" ".join(groups[0].split()).encode()).hexdigest(),
            " ".join(definition.split()),
        ],
        "center": float(field("init")),
        "k": float(field("k")),
        "temperature": read_temperature(dump),
        "geometry": field("geometry"),
        "dim": re.findall(r"dim\[\d\]=(\d)", body),
        "other_coordinates": {
            number: " ".join(text.split()) for number, text in bodies.items()
        },
    }


def read_plumed(path, dump):
    """Read the single, static distance restraint in the REUS example."""
    if re.search(r"\bpull-coord \d+:|\bawh\s*=\s*(true|yes)\b", dump, re.I):
        raise ValueError("PLUMED REUS requires an unbiased TPR")
    path = Path(path)
    definitions = []
    distance = restraint = None
    for raw in path.read_text().splitlines():
        line = raw.partition("#")[0].strip()
        if not line:
            continue
        if line.startswith("PRINT ") or line == "RESTART":
            continue
        label, sep, action = line.partition(":")
        words = action.split()
        if not sep or not words or not re.fullmatch(r"\w+", label):
            raise ValueError(f"Unsupported PLUMED line in {path}: {line}")
        kind, *options = words
        if kind == "RESTRAINT" and restraint is None:
            fields = dict(option.split("=", 1) for option in options)
            if len(options) != 3 or set(fields) != {"ARG", "AT", "KAPPA"}:
                raise ValueError("RESTRAINT needs only ARG, AT and KAPPA")
            restraint = label
            continue
        if kind not in {"GROUP", "COM", "DISTANCE"}:
            raise ValueError(f"Unsupported PLUMED action: {kind}")
        if kind == "DISTANCE":
            if distance or len(options) != 1 or not options[0].startswith("ATOMS="):
                raise ValueError("Expected a single scalar DISTANCE ATOMS=...")
            distance = label
        definitions.append(" ".join(line.split()))
        for option in options:
            if option.startswith("NDX_FILE="):
                index = path.parent / option.split("=", 1)[1]
                definitions.append(hashlib.sha256(index.read_bytes()).hexdigest())
    if not distance or not restraint or fields["ARG"] != distance:
        raise ValueError(f"Expected one RESTRAINT on a DISTANCE in {path}")
    center, k = float(fields["AT"]), float(fields["KAPPA"])
    if not np.isfinite([center, k]).all() or center < 0 or k <= 0:
        raise ValueError("REUS requires finite AT >= 0 and KAPPA > 0")
    return {
        "center": center,
        "k": k,
        "temperature": read_temperature(dump),
        "geometry": "distance",
        "dim": ["1", "1", "1"],
        "other_coordinates": {},
        "definitions": definitions,
        "column": distance,
        "bias": restraint + ".bias",
    }


def read_colvar(path, window, begin):
    """Match the printed bias to the requested window at PLUMED's default precision."""
    columns = None
    rows = []
    with open(path) as handle:
        for line in handle:
            if line.startswith("#! FIELDS"):
                fields = line.split()[2:]
                if columns is not None and fields != columns:
                    raise ValueError(f"COLVAR fields changed in {path}")
                columns = fields
            elif line.strip() and not line.startswith("#"):
                if not columns or len(line.split()) != len(columns):
                    raise ValueError(f"Malformed COLVAR row in {path}")
                rows.append(line.split())
    names = ["time", window["column"], window["bias"]]
    if not columns or any(columns.count(name) != 1 for name in names):
        raise ValueError(f"{path} must contain fields {names}")
    if not rows:
        raise ValueError(f"No COLVAR samples in {path}")
    time, values, bias = np.asarray(rows, dtype=float)[
        :, [columns.index(n) for n in names]
    ].T
    if not np.isfinite([time, values, bias]).all() or np.any(np.diff(time) <= 0):
        raise ValueError(f"Non-finite or unordered COLVAR samples in {path}")
    delta = values - window["center"]
    k = window["k"]
    rounding = 0.5e-6
    error = rounding + k * rounding * (np.abs(delta) + rounding / 2)
    if np.any(np.abs(bias - 0.5 * k * delta**2) > error):
        raise ValueError(f"COLVAR bias does not match AT and KAPPA in {path}")
    samples = values[time >= begin]
    if len(samples) < 10:
        raise ValueError(f"{path} has only {len(samples)} samples after {begin} ps")
    return samples


def read_pullx(path, coordinate, begin):
    """Return the coordinate column, chosen by its legend."""
    legends = {}
    rows = []
    with open(path) as handle:
        for line in handle:
            if match := re.match(r'@\s+s(\d+)\s+legend\s+"([^"]*)"', line):
                legends[match[2]] = int(match[1]) + 1
            elif line.strip() and line[0] not in "#@":
                rows.append(line.split())
    column = legends.get(str(coordinate))
    if not legends and coordinate == 1 and rows and len(rows[0]) == 2:
        column = 1
    if column is None:
        raise ValueError(f"{path} has no column for coordinate {coordinate}")
    # An interrupted run can end in the middle of a line.
    if len(rows) > 1 and len(rows[-1]) < len(rows[0]):
        rows.pop()
    if any(len(row) != len(rows[0]) for row in rows):
        raise ValueError(f"Malformed pullx row in {path}")
    if not rows or len(rows[0]) <= column:
        raise ValueError(
            f"No complete pull samples for coordinate {coordinate} in {path}"
        )
    data = np.array(rows, dtype=float)
    if not np.isfinite(data).all() or np.any(np.diff(data[:, 0]) <= 0):
        raise ValueError(f"Non-finite or unordered pull samples in {path}")
    values = data[data[:, 0] >= begin, column]
    if len(values) < 10:
        raise ValueError(f"{path} has only {len(values)} samples after {begin} ps")
    return values


def offset(values, center, periodic):
    difference = values - center
    return (difference + 180) % 360 - 180 if periodic else difference


def profile(samples, windows, edges, *, angular, periodic, jacobian=False):
    """Return bin centres, free energy and its error (kJ/mol), and overlap."""
    kt = GAS_CONSTANT * windows[0]["temperature"]
    unit = np.pi / 180 if angular else 1.0
    thinned = []
    for values, window in zip(samples, windows):
        deviation = offset(values, window["center"], periodic)
        thinned.append(values[:: int(np.ceil(statistical_inefficiency(deviation)))])
    counts = np.array([len(item) for item in thinned])
    pooled = np.concatenate(thinned)
    if periodic:
        pooled = offset(pooled, 0, True)
    bias = np.array(
        [
            0.5 * w["k"] * (offset(pooled, w["center"], periodic) * unit) ** 2 / kt
            for w in windows
        ]
    )
    mbar = MBAR(bias, counts)
    overlap = mbar.compute_overlap()["matrix"]
    bins = np.digitize(pooled, edges) - 1
    inside = [index for index in range(len(edges) - 1) if np.any(bins == index)]
    if len(inside) < 2:
        raise ValueError("Fewer than two bins contain samples")
    centers = 0.5 * (edges[:-1] + edges[1:])[inside]
    # Each bin is a state whose potential is zero inside and infinite outside.
    states = np.array([np.where(bins == index, 0.0, 1e6) for index in inside])
    result = mbar.compute_perturbed_free_energies(states)
    energy = result["Delta_f"][0] * kt
    if jacobian:
        energy = energy + 2 * kt * np.log(centers)
    lowest = int(np.argmin(energy))
    error = result["dDelta_f"][lowest] * kt
    return centers, energy - energy[lowest], error, overlap, counts


def window_order(windows, periodic, scan):
    def center(i):
        value = windows[i]["center"]
        return offset(value, 0, True) if periodic else value

    order = sorted(range(len(windows)), key=lambda i: (center(i), windows[i]["k"]))
    if not periodic:
        return order, False
    angles = [center(i) for i in order]
    gaps = np.diff([*angles, angles[0] + 360])
    cut = int(np.argmax(gaps))
    if scan == "arc" or (
        scan == "auto" and gaps[cut] > 1.5 * np.partition(gaps, -2)[-2]
    ):
        if np.count_nonzero(gaps == gaps[cut]) > 1:
            raise ValueError("Cannot determine the open arc from tied largest gaps")
        return order[cut + 1 :] + order[: cut + 1], False
    return order, True


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tpr", nargs="+", required=True, help="one per window")
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--pullx", nargs="+", help="GROMACS pullx files in TPR order")
    inputs.add_argument("--colvar", nargs="+", help="PLUMED COLVAR files in TPR order")
    parser.add_argument("--plumed", nargs="+", help="PLUMED inputs in TPR order")
    parser.add_argument("-b", "--begin", type=float, required=True, help="ps")
    parser.add_argument("--coordinate", type=int, default=1, help="pull coordinate")
    parser.add_argument("--bins", type=int, default=50)
    parser.add_argument(
        "--dihedral-scan",
        choices=("auto", "arc", "cycle"),
        default="auto",
        help="Auto checks an arc if the largest gap exceeds 1.5 times the next largest",
    )
    parser.add_argument(
        "--jacobian", action="store_true", help="add 2kT ln r to a distance profile"
    )
    parser.add_argument("--gmx", default="gmx")
    parser.add_argument("-o", "--output", default="pmf.csv")
    args = parser.parse_args(argv)
    paths = args.pullx or args.colvar
    if len(args.tpr) != len(paths) or len(paths) < 2:
        parser.error("give one sample file per TPR and at least two windows")
    if args.colvar:
        if len(args.plumed or []) != len(paths) or args.coordinate != 1:
            parser.error("give one --plumed input per COLVAR and a single distance")
    elif args.plumed:
        parser.error("--plumed requires --colvar")
    if len({Path(path).resolve() for path in paths}) != len(paths):
        raise ValueError("Repeated sample file")
    windows, samples = [], []
    for i, (tpr, path) in enumerate(zip(args.tpr, paths)):
        dump = subprocess.run(
            [args.gmx, "dump", "-s", tpr], capture_output=True, text=True, check=True
        ).stdout
        if args.colvar:
            window = read_plumed(args.plumed[i], dump)
            samples.append(read_colvar(path, window, args.begin))
            windows.append(window)
        else:
            windows.append(read_window(dump, args.coordinate))
            samples.append(read_pullx(path, args.coordinate, args.begin))
    if len({hashlib.sha256(values.tobytes()).digest() for values in samples}) != len(
        samples
    ):
        raise ValueError("Identical sample series in different windows")
    if any(w["definitions"] != windows[0]["definitions"] for w in windows):
        if args.colvar:
            sys.exit("PLUMED distance definitions or index files differ")
        sys.exit("The windows differ in pull groups or coordinate definitions")
    if args.colvar:
        if len({(w["center"], w["k"]) for w in windows}) != len(windows):
            sys.exit("Repeated PLUMED restraint center and spring constant")
    # Equal biases on other coordinates cancel between the windows.
    for name in ("temperature", "geometry", "dim", "other_coordinates"):
        if any(window[name] != windows[0][name] for window in windows):
            sys.exit(f"The windows differ in {name}")
    others = windows[0]["other_coordinates"]
    if any("type = external-potential" in text for text in others.values()):
        sys.exit("Cannot verify an external bias on another pull coordinate")
    if any(float(re.search(r"rate = (\S+)", text)[1]) for text in others.values()):
        sys.exit("Another pull coordinate moves; this is not an equilibrium window")
    for window in windows:
        del window["other_coordinates"]
    geometry = windows[0]["geometry"]
    if args.jacobian and geometry != "distance":
        parser.error("--jacobian applies to a distance")
    if args.jacobian and windows[0]["dim"] != ["1", "1", "1"]:
        parser.error("--jacobian needs a distance in three dimensions (dim = Y Y Y)")
    periodic = geometry == "dihedral"
    if not periodic and args.dihedral_scan != "auto":
        parser.error("--dihedral-scan requires a dihedral coordinate")
    order, cycle = window_order(windows, periodic, args.dihedral_scan)
    windows = [windows[index] for index in order]
    samples = [samples[index] for index in order]
    everything = np.concatenate(samples)
    limits = (-180, 180) if periodic else (everything.min(), everything.max())
    edges = np.linspace(*limits, args.bins + 1)
    edges[-1] = np.nextafter(edges[-1], np.inf)
    centers, energy, error, overlap, counts = profile(
        samples,
        windows,
        edges,
        angular=geometry in ANGULAR,
        periodic=periodic,
        jacobian=args.jacobian,
    )
    neighbours = np.diag(overlap, 1)
    if cycle:
        neighbours = np.append(neighbours, overlap[-1, 0])
    if not np.isfinite(neighbours).all() or np.any(neighbours < MINIMUM_OVERLAP):
        print(
            "Neighbouring windows share too few independent samples: "
            f"{neighbours.tolist()}. Check the scan range, add windows or time.",
            file=sys.stderr,
        )
        return 1
    unit = "degree" if geometry in ANGULAR else "nm"
    with open(args.output, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow([f"{geometry}_{unit}", "kj_mol", "error_kj_mol"])
        writer.writerows(zip(centers, energy, error))
    print(
        json.dumps(
            {
                "output": args.output,
                "windows": windows,
                "closed_cycle": cycle,
                "other_biased_coordinates": others,
                "independent_samples": counts.tolist(),
                "neighbour_overlap": [round(float(value), 4) for value in neighbours],
                "zero": "lowest bin",
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError) as error:
        sys.exit(str(error))
