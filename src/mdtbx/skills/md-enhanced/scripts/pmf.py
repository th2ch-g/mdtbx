"""Combine umbrella windows from GROMACS into a free-energy profile with MBAR.

Centres, force constants, and the temperature are read from each TPR. Distances
are in nm; angles and dihedrals are in degrees, as in the pullx files.
"""

import argparse
import csv
import json
import re
import subprocess
import sys

import numpy as np
from pymbar import MBAR
from pymbar.timeseries import statistical_inefficiency

GAS_CONSTANT = 0.00831446261815324  # kJ/mol/K
MINIMUM_OVERLAP = 0.03
ANGULAR = frozenset({"angle", "dihedral", "angle-axis"})


def read_window(dump, coordinate):
    """Return centre, force constant, temperature, and geometry of one TPR."""
    temperatures = set(re.search(r"\n\s+ref-t:(.*)", dump)[1].split())
    if len(temperatures) != 1:
        raise ValueError(f"The temperature groups differ: {sorted(temperatures)}")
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
    return {
        "center": float(field("init")),
        "k": float(field("k")),
        "temperature": float(temperatures.pop()),
        "geometry": field("geometry"),
        "dim": re.findall(r"dim\[\d\]=(\d)", body),
        "other_coordinates": {
            number: " ".join(text.split()) for number, text in bodies.items()
        },
    }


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
    complete = [row for row in rows if len(row) == len(rows[0])]
    data = np.array(complete, dtype=float)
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


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tpr", nargs="+", required=True, help="one per window")
    parser.add_argument("--pullx", nargs="+", required=True, help="in the same order")
    parser.add_argument("-b", "--begin", type=float, required=True, help="ps")
    parser.add_argument("--coordinate", type=int, default=1, help="pull coordinate")
    parser.add_argument("--bins", type=int, default=50)
    parser.add_argument(
        "--jacobian", action="store_true", help="add 2kT ln r to a distance profile"
    )
    parser.add_argument("--gmx", default="gmx")
    parser.add_argument("-o", "--output", default="pmf.csv")
    args = parser.parse_args(argv)
    if len(args.tpr) != len(args.pullx) or len(args.tpr) < 2:
        parser.error("give the same number (at least two) of --tpr and --pullx files")
    windows, samples = [], []
    for tpr, pullx in zip(args.tpr, args.pullx):
        dump = subprocess.run(
            [args.gmx, "dump", "-s", tpr], capture_output=True, text=True, check=True
        ).stdout
        windows.append(read_window(dump, args.coordinate))
        samples.append(read_pullx(pullx, args.coordinate, args.begin))
    # Equal biases on other coordinates cancel between the windows.
    for name in ("temperature", "geometry", "dim", "other_coordinates"):
        if any(window[name] != windows[0][name] for window in windows):
            sys.exit(f"The windows differ in {name}")
    others = {
        number: text
        for number, text in windows[0]["other_coordinates"].items()
        if "type = external-potential" not in text
    }
    if any(float(re.search(r"rate = (\S+)", text)[1]) for text in others.values()):
        sys.exit("Another pull coordinate moves; this is not an equilibrium window")
    for window in windows:
        del window["other_coordinates"]
    geometry = windows[0]["geometry"]
    if args.jacobian and geometry != "distance":
        parser.error("--jacobian applies to a distance")
    if args.jacobian and windows[0]["dim"] != ["1", "1", "1"]:
        parser.error("--jacobian needs a distance in three dimensions (dim = Y Y Y)")
    order = np.argsort([window["center"] for window in windows])
    windows = [windows[index] for index in order]
    samples = [samples[index] for index in order]
    periodic = geometry == "dihedral"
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
    centres = [window["center"] for window in windows]
    if periodic and centres[0] + 360 - centres[-1] <= 1.5 * np.diff(centres).max():
        neighbours = np.append(neighbours, overlap[-1, 0])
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
                "other_biased_coordinates": others,
                "independent_samples": counts.tolist(),
                "neighbour_overlap": [round(float(value), 4) for value in neighbours],
                "zero": "lowest bin",
            },
            indent=2,
        )
    )
    if np.any(neighbours < MINIMUM_OVERLAP):
        print(
            "Neighbouring windows share too few independent samples; "
            "add windows or time",
            file=sys.stderr,
        )
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
