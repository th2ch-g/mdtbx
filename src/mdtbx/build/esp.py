"""Backend-independent electrostatic potentials for RESP fitting."""

from pathlib import Path

import numpy as np

from ..config import GAUSSIAN_CMD, SINGLE_POINT_CALCULATION, STRUCTURE_OPTIMIZATION
from ..logger import generate_logger
from ..utils.proc import run_cmd
from .gaussian import (
    configure_gaussian_input,
    convert_to_gaussian_input,
    run_gaussian,
)
from .pyscf_esp import BOHR_PER_ANGSTROM, calculate_pyscf_esp

LOGGER = generate_logger(__name__)

ESP_FILE = "single_point_calculation.esp"


def add_qm_args(parser):
    parser.add_argument(
        "--qm",
        choices=("gaussian", "pyscf"),
        default="gaussian",
        help="Quantum chemistry program for the electrostatic potential",
    )
    parser.add_argument(
        "--memory", default=60, type=int, help="Memory(GB) for the QM program"
    )
    parser.add_argument(
        "--threads", default=16, type=int, help="Number of threads for the QM program"
    )


def antechamber_format(structure):
    """Return the antechamber format flag of a .mol or .mol2 file."""
    suffix = Path(structure).suffix.lower()
    try:
        return {".mol": "mdl", ".mol2": "mol2"}[suffix]
    except KeyError:
        raise ValueError(f"Expected a .mol or .mol2 structure: {structure}") from None


def write_esp(path, coordinates, points, potential):
    """Write the espgen format, which stores everything in atomic units."""
    lines = [f"{len(coordinates):5d}{len(points):5d}{0:5d}"]
    lines += [
        " " * 16 + "".join(f"{value:16.7E}" for value in row)
        for row in np.asarray(coordinates) * BOHR_PER_ANGSTROM
    ]
    lines += [
        "".join(f"{value:16.7E}" for value in (value_at_point, *row))
        for value_at_point, row in zip(
            potential, np.asarray(points) * BOHR_PER_ANGSTROM
        )
    ]
    Path(path).write_text("\n".join(lines) + "\n")


def read_esp_coordinates(path):
    """Return the atom coordinates of an espgen file in angstrom."""
    with Path(path).open() as handle:
        count = int(handle.readline()[:5])
        rows = [handle.readline().split() for _ in range(count)]
    return np.array(rows, dtype=float) / BOHR_PER_ANGSTROM


def _read_structure(structure):
    result = run_cmd(
        ["obabel", str(structure), "-oxyz"], capture_output=True, text=True
    )
    rows = [line.split() for line in result.stdout.splitlines()[2:] if line.strip()]
    symbols = [row[0] for row in rows]
    if not symbols or not all(symbol.isalpha() for symbol in symbols):
        raise ValueError(
            f"Open Babel could not identify every element in {structure}; "
            "use Sybyl atom types in MOL2 files"
        )
    return symbols, np.array([row[1:4] for row in rows], dtype=float)


def _gaussian_step(args, source, filetype, name, route):
    convert_to_gaussian_input(source, filetype, f"{name}.gjf")
    configure_gaussian_input(
        f"{name}.gjf",
        checkpoint=f"{name}.chk",
        memory_gb=args.memory,
        threads=args.threads,
        route=route,
        charge=args.charge,
        multiplicity=args.multiplicity,
    )
    run_gaussian(GAUSSIAN_CMD, f"{name}.gjf", f"{name}.log")
    LOGGER.info(f"{name}.log generated")


def calculate_esp(args, *, optimize):
    """Run the selected QM program and return the ESP file."""
    symbols, coordinates = _read_structure(args.structure)
    if args.qm == "pyscf":
        result = calculate_pyscf_esp(
            symbols,
            coordinates,
            charge=args.charge,
            multiplicity=args.multiplicity,
            memory_gb=args.memory,
            threads=args.threads,
            optimize=optimize,
        )
        write_esp(ESP_FILE, *result)
    else:
        source, filetype = args.structure, Path(args.structure).suffix[1:].lower()
        if optimize:
            _gaussian_step(
                args,
                source,
                filetype,
                "structure_optimization",
                STRUCTURE_OPTIMIZATION,
            )
            source, filetype = "structure_optimization.log", "g16"
        _gaussian_step(
            args,
            source,
            filetype,
            "single_point_calculation",
            SINGLE_POINT_CALCULATION,
        )
        run_cmd(["espgen", "-i", "single_point_calculation.log", "-o", ESP_FILE])
    if len(read_esp_coordinates(ESP_FILE)) != len(symbols):
        raise RuntimeError(f"{ESP_FILE} does not contain every atom")
    LOGGER.info(f"{ESP_FILE} generated")
    return ESP_FILE
