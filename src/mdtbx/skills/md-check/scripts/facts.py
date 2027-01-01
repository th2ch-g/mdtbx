"""Extract what a system, run, or trajectory actually contains as JSON.

Every value is read from the files GROMACS uses or writes, never from the
inputs that requested it. Requires MDAnalysis and a gmx binary.
"""

import argparse
import hashlib
import json
import re
import subprocess
import sys
import tempfile
import warnings
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

LIPID21 = {
    *("PA", "ST", "OL", "MY", "LAL", "AR", "DHA", "SA", "PC", "PE", "PS", "PGR"),
    *("PH-", "SPM", "CHL"),
}
CHARMM_LIPID = re.compile(r"[DPSLO][OPSLMAY](PC|PE|PS|PG|PA|PI)$|CHL1$|[PS]SM$|CHOL$")
HEAD_ATOMS = {"P", "P31", "O1", "O3"}
MAX_LISTED = 20


def _run(command, **options):
    return subprocess.run(
        command, capture_output=True, text=True, check=True, **options
    ).stdout


def _number(text):
    text = text.strip()
    try:
        value = float(text)
    except ValueError:
        return text
    return int(value) if re.fullmatch(r"[+-]?\d+", text) else value


BLOCK_FIELDS = {
    *("type", "potential-provider", "geometry", "expression", "dx", "start"),
    *("init", "rate", "k", "kB", "pbcatom", "coord-provider", "coord-index", "end"),
    *("period", "force-constant", "diffusion", "cover-diameter"),
}


def read_run_parameters(dump):
    """Return the parameters stored in the TPR, keyed by their mdp names."""
    parameters = {}
    header = dump.partition("\nheader:")[0]
    section = ""
    for line in header.splitlines():
        # Repeated blocks get the names of their mdp options.
        if match := re.match(r"\s+pull-(group|coord) (\d+):", line):
            number = int(match[2]) + (match[1] == "coord")
            section = f"pull-{match[1]}{number}-"
            continue
        if match := re.match(r"\s+(awh\d+-dim\d+):", line):
            section = f"{match[1]}-"
            continue
        if section:
            if match := re.match(r"\s+(\w+)\[([\d,.]+)\]\s*=\s*(.*)$", line):
                parameters[f"{section}{match[1]}[{match[2]}]"] = _number(match[3])
                continue
            if re.match(r"\s+(?:\w+ \(\d+\):|\w+: not available)$", line):
                continue
            match = re.match(r"\s+([\w-]+)\s+= (.*)$", line)
            if match and match[1] in BLOCK_FIELDS:
                parameters[section + match[1]] = _number(match[2].strip())
                continue
            section = ""
        if match := re.match(r"\s+([\w-]+)\[\s*\d+\]=\{(.*)\}", line):
            row = [_number(item) for item in match[2].split(",")]
            parameters.setdefault(match[1], []).append(row)
        elif match := re.match(r"\s+([\w-]+)\s+= (.*)$", line):
            values = match[2].split()
            parameters[match[1]] = (
                _number(match[2]) if len(values) < 2 else match[2].strip()
            )
        elif match := re.match(r"\s*(nrdf|ref-t|tau-t|annealing):\s+(.*)$", line):
            parameters[match[1]] = [_number(item) for item in match[2].split()]
        elif match := re.match(r"\s+([\w-]+-lambdas)\s*[=:]\s*(.*)$", line):
            parameters[match[1]] = [_number(item) for item in match[2].split()]
    if "nsteps" in parameters and "dt" in parameters:
        parameters["time_ns"] = round(parameters["nsteps"] * parameters["dt"] / 1000, 9)
    return parameters


def read_restraints(dump):
    """Return restrained atoms and force constants for each molecule block."""
    constants = {
        int(index): tuple(float(value) for value in values.split(","))
        for index, values in re.findall(
            r"functype\[(\d+)\]=POSRES,.*?fcA=\(([^)]*)\)", dump
        )
    }
    types = {}
    for section in re.split(r"\n\s+moltype \(", dump)[1:]:
        number = int(section.partition(")")[0])
        entries = re.findall(r"type=(\d+) \(POSRES\)\s+(\d+)", section)
        types[number] = [(int(atom), constants[int(kind)]) for kind, atom in entries]
    blocks = []
    first_atom = 0
    sizes = {
        int(number): int(size)
        for number, size in re.findall(
            r"\n\s+moltype \((\d+)\):.*?\n\s+atom \((\d+)\):", dump, re.DOTALL
        )
    }
    for kind, name, count in re.findall(
        r'molblock \(\d+\):\s+moltype\s+= (\d+) "([^"]*)"\s+#molecules\s+= (\d+)', dump
    ):
        kind, count = int(kind), int(count)
        blocks.append((name, count, first_atom, types.get(kind, [])))
        first_atom += sizes[kind] * count
    return blocks


def _is_water(residue):
    names = [name.lstrip("0123456789")[:1] for name in residue.atoms.names]
    return (
        3 <= len(names) <= 5
        and names.count("O") == 1
        and names.count("H") == 2
        and all(
            mass < 0.1
            for name, mass in zip(names, residue.atoms.masses)
            if name in "ML"
        )
        and abs(residue.atoms.charges.sum()) < 1e-3
        and set(names) <= {"O", "H", "E", "M", "L"}
    )


def _is_lipid(names):
    return names <= LIPID21 or all(CHARMM_LIPID.search(name) for name in names)


def _leaflets(fragments, height):
    """Require head position and orientation to agree across a periodic bilayer."""
    counts = defaultdict(Counter)
    unknown = []
    positions = []
    for fragment, label in fragments:
        names = fragment.names
        heads = np.flatnonzero(np.isin(names, ["P", "P31"]))
        if not len(heads):
            heads = np.flatnonzero(np.isin(names, list(HEAD_ATOMS)))
        if not len(heads):
            counts["unknown"][label] += 1
            unknown.append(int(fragment.indices[0]) + 1)
            continue
        z = fragment.positions[:, 2]
        head = float(z[heads[0]])
        offsets = z - head
        offsets -= height * np.round(offsets / height)
        positions.append((fragment, label, head, float(offsets.mean())))
    if positions:
        centers = np.array([head + offset for _, _, head, offset in positions])
        moment = np.mean(np.exp(2j * np.pi * centers / height))
        midplane = height * np.angle(moment) / (2 * np.pi)
        for fragment, label, head, offset in positions:
            side = head - midplane
            side -= height * round(side / height)
            if np.isclose(abs(moment), 0) or side * offset >= 0:
                counts["unknown"][label] += 1
                unknown.append(int(fragment.indices[0]) + 1)
            else:
                counts["upper" if side > 0 else "lower"][label] += 1
    return {key: dict(value) for key, value in counts.items()}, unknown


def _atom_identity(atoms, dump):
    digest = hashlib.sha256()
    for field in (
        atoms.resindices,
        atoms.resnames,
        atoms.names,
        atoms.types,
        atoms.masses,
        atoms.charges,
        atoms.bonds.indices,
    ):
        array = np.asarray(field)
        if array.dtype.kind == "O":
            array = array.astype(str)
        digest.update(array.tobytes())
    # Constraint and restraint changes can renumber the force-field entries.
    for term in re.findall(
        r"functype\[\s*\d+\]=((?:LJ_SR|LJ14|ANGLES|PDIHS|PIDIHS),[^\n]*)", dump
    ):
        digest.update(" ".join(term.split()).encode())
    return digest.hexdigest()


def describe_system(universe, dump):
    atoms = universe.atoms
    charge = float(atoms.total_charge())
    waters = [residue for residue in universe.residues if _is_water(residue)]
    water_residues = np.array([residue.resindex for residue in waters], dtype=int)
    water_atoms = atoms[np.isin(atoms.resindices, water_residues)]
    rest = atoms - water_atoms
    ions, others = Counter(), []
    for fragment in rest.fragments:
        if len(fragment) == 1:
            ion = fragment[0]
            ions[f"{ion.resname}({ion.charge:+.3g})"] += 1
        else:
            others.append(fragment)

    lipids, fragments, molecules = Counter(), [], []
    for fragment in others:
        names = fragment.residues.resnames
        if _is_lipid(set(names)):
            label = "-".join(sorted(names))
            lipids[label] += 1
            fragments.append((fragment, label))
        else:
            molecules.append(fragment)

    leaflets, ambiguous = _leaflets(fragments, universe.dimensions[2])
    volume = float(np.prod(universe.dimensions[:3])) * _box_factor(universe.dimensions)
    solutes = Counter(
        (
            len(item.residues),
            len(item),
            round(float(item.charges.sum()), 3) + 0.0,
            "-".join(item.residues.resnames[:3]),
        )
        for item in molecules
    )
    sulfur = atoms.select_atoms("name SG")
    disulfides = [
        [f"{atom.resname}{atom.resid}" for atom in bond.atoms]
        for bond in sulfur.bonds
        if all(atom.name == "SG" for atom in bond.atoms)
    ]
    return {
        "atoms": len(atoms),
        "atom_identity": _atom_identity(atoms, dump),
        "charge": round(charge, 4) + 0.0,
        "box_angstrom": [round(float(value), 3) for value in universe.dimensions],
        "volume_nm3": round(volume / 1000, 4),
        "water": len(waters),
        "ions": dict(ions),
        "ion_molar": {
            name: {
                # The two conventions differ because solute occupies volume.
                "per_box_volume": round(count / (volume * 6.02214076e-4), 4),
                "per_water": round(count / len(waters) * 55.5, 4) if waters else None,
            }
            for name, count in ions.items()
        },
        "lipids": dict(lipids),
        "leaflets": leaflets,
        "unknown_leaflet_first_atoms": ambiguous,
        "solutes": [
            {
                "count": count,
                "residues": residues,
                "atoms": size,
                "charge": net,
                "starts_with": start,
            }
            for (residues, size, net, start), count in sorted(
                solutes.items(), key=lambda item: -item[0][1]
            )
        ],
        "disulfides": disulfides,
        "residues": dict(Counter(rest.residues.resnames.tolist())),
        "restraints": describe_restraints(universe, dump),
    }


def _box_factor(dimensions):
    alpha, beta, gamma = np.cos(np.radians(dimensions[3:]))
    return float(np.sqrt(1 - alpha**2 - beta**2 - gamma**2 + 2 * alpha * beta * gamma))


def describe_restraints(universe, dump):
    result = {"atoms": 0, "groups": []}
    for name, count, first, entries in read_restraints(dump):
        active = [(atom, constant) for atom, constant in entries if any(constant)]
        if not active:
            continue
        atoms = universe.atoms[[first + atom for atom, _constant in active]]
        result["atoms"] += len(active) * count
        result["groups"].append(
            {
                "molecule": name,
                "molecules": count,
                "atoms_per_molecule": len(active),
                "force_constants": sorted({constant for _atom, constant in active}),
                "atom_names": dict(
                    Counter(atoms.names.tolist()).most_common(MAX_LISTED)
                ),
                "residue_names": dict(
                    Counter(atoms.residues.resnames.tolist()).most_common(MAX_LISTED)
                ),
            }
        )
    return result


def describe_trajectory(universe, path):
    universe.load_new(str(path))
    times = np.array([frame.time for frame in universe.trajectory])
    steps = np.diff(times)
    result = {
        "atoms": len(universe.atoms),
        "frames": len(times),
        "first_ps": round(float(times[0]), 4),
        "last_ps": round(float(times[-1]), 4),
    }
    if len(steps):
        interval = float(np.median(steps))
        tolerance = 1e-3 * abs(interval) + 1e-6 * abs(float(times[-1]))
        result |= {
            "interval_ps": round(interval, 4),
            "repeated_or_backward": int((steps <= tolerance).sum()),
            "gaps": int((steps > interval + tolerance).sum()),
        }
    return result


def describe_log(path, mdrun_log=None):
    text = Path(path).read_text(errors="replace")
    # Infinite reaction-field permittivity is a valid input parameter.
    diagnostics = [re.sub(r"(?m)^[ \t]*epsilon-rf\s*=.*$", "", text)]
    if mdrun_log:
        diagnostics.append(Path(mdrun_log).read_text(errors="replace"))
    steps = re.findall(r"^\s+Step\s+Time\s*\n\s*(\d+)\s+(\S+)", text, re.MULTILINE)
    version = re.search(r"GROMACS version:\s+(\S+)", text)
    force = re.search(r"Maximum force\s*=\s*(\S+)", text)
    header = text.partition("Input Parameters:")[2].partition("\n\n")[0]
    parameters = read_run_parameters(header)
    result = {
        "parameters": {
            key: parameters[key]
            for key in (
                "integrator",
                "tinit",
                "init-step",
                "dt",
                "ld-seed",
                "ref-t",
                "init-lambda-state",
            )
            if key in parameters
        },
        "finished": "Finished mdrun" in text,
        "version": version[1] if version else None,
        "last_step": int(steps[-1][0]) if steps else None,
        "last_ps": float(steps[-1][1]) if steps else None,
        "lincs_warnings": max(log.count("LINCS WARNING") for log in diagnostics),
        "constraint_failures": max(
            log.count("constraint failure") for log in diagnostics
        ),
        "not_finite": any(
            re.search(
                r"not finite|(?:^|\s)[+-]?(?:nan|inf(?:inity)?)(?=\s|$)", log, re.I
            )
            for log in diagnostics
        ),
    }
    if force:
        result["maximum_force"] = float(force[1])
    return result


def describe_grompp(path):
    text = Path(path).read_text(errors="replace")
    pattern = r"^(NOTE|WARNING|ERROR) \d+[^\n]*\n(.*?)(?=\n\s*\n|\Z)"
    found = re.findall(pattern, text, re.MULTILINE | re.DOTALL)
    messages = defaultdict(list)
    for kind, body in found:
        messages[kind.lower() + "s"].append(" ".join(body.split()))
    for failure in re.finditer(
        r"^(?:Fatal error:|Error in user input:|Inconsistency in user input:|"
        r"Invalid command-line options|File input/output error:|"
        r".*Command failed with exit code \d+)[^\n]*(?:\n[^\n]+)?",
        text,
        re.MULTILINE,
    ):
        messages["errors"].append(" ".join(failure[0].split()))
    if not messages["errors"] and not re.search(
        r"GROMACS reminds you:|This run will generate roughly|Command finished successfully\.",
        text,
    ):
        messages["errors"].append("No indication that grompp completed")
    return {key: messages.get(key, []) for key in ("notes", "warnings", "errors")}


def describe_energy(gmx, path, terms, begin):
    """Average the requested terms with gmx energy, which knows the units."""
    result = {}
    with tempfile.TemporaryDirectory() as directory:
        for term in terms:
            command = [gmx, "energy", "-f", str(path), "-o", f"{directory}/e.xvg"]
            if begin is not None:
                command += ["-b", str(begin)]
            process = subprocess.run(
                command, input=f"{term}\n\n", capture_output=True, text=True
            )
            row = re.search(
                rf"^{re.escape(term)}\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+\((.*)\)",
                process.stdout,
                re.MULTILINE,
            )
            result[term] = (
                {
                    "average": _number(row[1]),
                    "error": _number(row[2]),
                    "rmsd": _number(row[3]),
                    "drift": _number(row[4]),
                    "unit": row[5],
                }
                if row
                else None
            )
    return result


def energy_times(gmx, path):
    process = subprocess.run(
        [gmx, "check", "-e", str(path)], capture_output=True, text=True, check=True
    )
    text = process.stdout + "\n" + process.stderr
    first = re.search(r"Reading energy frame\s+0\s+time\s+(\S+)", text)
    last = re.search(r"Last energy frame read\s+\d+\s+time\s+(\S+)", text)
    return {
        "first_ps": float(first[1]) if first else None,
        "last_ps": float(last[1]) if last else None,
    }


def fingerprint(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _sources(paths):
    return [
        {"path": str(Path(path).resolve()), "fingerprint": fingerprint(path)}
        for path in paths
    ]


def runner_inputs(args):
    if not args.tpr:
        return None
    base = Path(args.tpr).resolve()
    if not any(
        base.with_suffix(f".{kind}.sha256").exists()
        for kind in ("prepared", "outputs", "inputs")
    ):
        return None
    groups = {"prepared": {"tpr": args.tpr}, "outputs": {}}
    if args.log:
        groups["outputs"]["log"] = args.log
        for attr, suffix, key in (
            ("grompp_log", "grompp.log", "prepared"),
            ("mdrun_log", "mdrun.log", "outputs"),
        ):
            path = base.with_suffix("." + suffix)
            if not getattr(args, attr) and path.is_file():
                setattr(args, attr, str(path))
            groups[key][suffix] = getattr(args, attr)
    if args.energy:
        groups["outputs"]["edr"] = args.energy
    if args.trajectory:
        trajectory = Path(args.trajectory)
        if (
            trajectory.stem == base.stem
            or trajectory.with_suffix(".outputs.sha256").exists()
        ):
            groups["outputs"][trajectory.suffix.lstrip(".")] = args.trajectory
    return groups if groups["outputs"] else None


def verify_run_files(tpr, groups, sources):
    """Check the supplied files against the runner's recorded paths and hashes."""
    base = Path(tpr).resolve()
    manifests = {key: base.with_suffix(f".{key}.sha256") for key in groups}
    hashes = {item["path"]: item["fingerprint"] for item in sources}
    problems = []
    for key, path in manifests.items():
        if not path.is_file():
            problems.append(f"missing {path.name}")
            continue
        sources.extend(_sources([path]))
        entries = {}
        for line in path.read_text().splitlines():
            digest, _, name = line.partition("  ")
            if not re.fullmatch("[0-9a-f]{64}", digest) or not name or name in entries:
                problems.append(f"invalid {path.name}")
                break
            entries[name] = digest
        for suffix, supplied in groups[key].items():
            expected = base.with_suffix("." + suffix)
            if not supplied:
                problems.append(f"missing {expected.name}")
                continue
            actual = Path(supplied).resolve()
            if actual != expected or entries.get(expected.name) != hashes[str(actual)]:
                problems.append(
                    f"{actual.name} does not match {expected.name} in {path.name}"
                )
    return problems


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-s", "--tpr", help="run input file")
    parser.add_argument("-f", "--trajectory")
    parser.add_argument("-g", "--log", help="mdrun log")
    parser.add_argument("--mdrun-log", help="captured mdrun stdout and stderr")
    parser.add_argument("-e", "--energy", help="edr file")
    parser.add_argument("--grompp-log", help="captured grompp output")
    parser.add_argument(
        "--terms",
        nargs="+",
        default=["Temperature", "Pressure", "Density", "Potential"],
        help="energy terms to average",
    )
    parser.add_argument("-b", "--begin", type=float, help="first time to average (ps)")
    parser.add_argument("--gmx", default="gmx")
    parser.add_argument("-o", "--output", help="also write the JSON here")
    args = parser.parse_args()

    if args.trajectory and not args.tpr:
        parser.error("--trajectory needs --tpr")
    if args.mdrun_log and not args.log:
        parser.error("--mdrun-log needs --log")
    groups = runner_inputs(args)
    facts = {}
    if args.tpr:
        import MDAnalysis

        dump = _run([args.gmx, "dump", "-s", args.tpr])
        with tempfile.TemporaryDirectory() as directory:
            coordinates = f"{directory}/system.gro"
            _run([args.gmx, "editconf", "-f", args.tpr, "-o", coordinates])
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                universe = MDAnalysis.Universe(args.tpr, coordinates)
                facts["mdp"] = read_run_parameters(dump)
                facts["system"] = describe_system(universe, dump)
                if args.trajectory:
                    facts["trajectory"] = describe_trajectory(universe, args.trajectory)
    if args.log:
        facts["log"] = describe_log(args.log, args.mdrun_log)
    if args.grompp_log:
        facts["grompp"] = describe_grompp(args.grompp_log)
    if args.energy:
        facts["energy"] = describe_energy(args.gmx, args.energy, args.terms, args.begin)
        facts["energy_times"] = energy_times(args.gmx, args.energy)
    inputs = [
        args.tpr,
        args.trajectory,
        args.log,
        args.mdrun_log,
        args.grompp_log,
        args.energy,
    ]
    inputs = [path for path in inputs if path]
    if not inputs:
        parser.error("nothing to inspect")
    facts["sources"] = _sources(inputs)
    if groups:
        facts["runner_errors"] = verify_run_files(args.tpr, groups, facts["sources"])

    text = json.dumps(facts, indent=2, ensure_ascii=False)
    if args.output:
        Path(args.output).write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as error:
        sys.exit(f"{error.cmd[:2]} failed: {error.stderr[-2000:]}")
