"""Electrostatic potentials from PySCF, matching the Gaussian RESP protocol."""

import numpy as np

BOHR_PER_ANGSTROM = 1.0 / 0.529177210903
OPTIMIZATION_BASIS = "6-31+g(d,p)"
ESP_BASIS = "6-31g(d)"
SHELL_FACTORS = (1.4, 1.6, 1.8, 2.0)
POINTS_PER_SQUARE_ANGSTROM = 6.0
# Merz-Kollman radii in angstrom; Br uses its Bondi radius.
MK_RADII = {
    "H": 1.20,
    "B": 1.45,
    "C": 1.50,
    "N": 1.50,
    "O": 1.40,
    "F": 1.35,
    "Na": 1.57,
    "Mg": 1.36,
    "P": 1.80,
    "S": 1.75,
    "Cl": 1.70,
    "Br": 1.85,
}
# Gaussian opt=tight criteria in hartree, hartree/bohr, and angstrom.
TIGHT_CONVERGENCE = {
    "convergence_energy": 1.0e-6,
    "convergence_grms": 1.0e-5,
    "convergence_gmax": 1.5e-5,
    "convergence_drms": 4.0e-5,
    "convergence_dmax": 6.0e-5,
}


def _molecule(symbols, coordinates, charge, multiplicity, basis, memory_gb):
    from pyscf import gto

    return gto.M(
        atom=list(zip(symbols, np.asarray(coordinates).tolist())),
        unit="Angstrom",
        basis=basis,
        charge=charge,
        spin=multiplicity - 1,
        # People basis sets use Cartesian d functions, as in Gaussian.
        cart=True,
        max_memory=memory_gb * 1000,
        verbose=3,
    )


def optimize_geometry(symbols, coordinates, *, charge, multiplicity, memory_gb):
    """Optimize at B3LYP/6-31+G(d,p) and return angstrom coordinates."""
    from pyscf import dft
    from pyscf.geomopt import geometric_solver

    mol = _molecule(
        symbols, coordinates, charge, multiplicity, OPTIMIZATION_BASIS, memory_gb
    )
    # b3lypg is the Gaussian definition of B3LYP (VWN3 correlation).
    method = dft.KS(mol, xc="b3lypg")
    method.grids.level = 5
    method.conv_tol = 1.0e-10
    converged, optimized = geometric_solver.kernel(
        method, maxsteps=200, **TIGHT_CONVERGENCE
    )
    if not converged:
        raise RuntimeError("PySCF geometry optimization did not converge")
    return optimized.atom_coords(unit="Angstrom")


def merz_kollman_grid(symbols, coordinates):
    """Return points on the four Merz-Kollman shells in angstrom."""
    missing = sorted(set(symbols) - set(MK_RADII))
    if missing:
        raise ValueError(f"No Merz-Kollman radius for elements: {', '.join(missing)}")
    coordinates = np.asarray(coordinates, dtype=float)
    radii = np.array([MK_RADII[symbol] for symbol in symbols])
    golden_angle = np.pi * (3.0 - np.sqrt(5.0))
    points = []
    for factor in SHELL_FACTORS:
        shell = radii * factor
        for atom, radius in enumerate(shell):
            count = int(round(POINTS_PER_SQUARE_ANGSTROM * 4.0 * np.pi * radius**2))
            order = np.arange(count) + 0.5
            z = 1.0 - 2.0 * order / count
            ring = np.sqrt(1.0 - z**2)
            sphere = np.column_stack(
                (
                    ring * np.cos(golden_angle * order),
                    ring * np.sin(golden_angle * order),
                    z,
                )
            )
            candidates = coordinates[atom] + radius * sphere
            distances = np.linalg.norm(
                candidates[:, None, :] - coordinates[None, :, :], axis=2
            )
            points.append(candidates[(distances >= shell - 1.0e-6).all(axis=1)])
    return np.concatenate(points)


def electrostatic_potential(
    symbols, coordinates, points, *, charge, multiplicity, memory_gb
):
    """Return the HF/6-31G(d) potential in atomic units at angstrom points."""
    from pyscf import scf

    mol = _molecule(symbols, coordinates, charge, multiplicity, ESP_BASIS, memory_gb)
    method = scf.HF(mol)
    method.conv_tol = 1.0e-10
    method.kernel()
    if not method.converged:
        raise RuntimeError("PySCF Hartree-Fock calculation did not converge")
    density = np.asarray(method.make_rdm1())
    if density.ndim == 3:
        density = density.sum(axis=0)

    grid = np.asarray(points) * BOHR_PER_ANGSTROM
    distances = np.linalg.norm(grid[:, None, :] - mol.atom_coords()[None, :, :], axis=2)
    potential = (mol.atom_charges() / distances).sum(axis=1)
    for start in range(0, len(grid), 500):
        block = slice(start, start + 500)
        integrals = mol.intor("int1e_grids", grids=grid[block])
        potential[block] -= np.einsum("gij,ij->g", integrals, density)
    return potential


def calculate_pyscf_esp(
    symbols,
    coordinates,
    *,
    charge,
    multiplicity,
    memory_gb,
    threads,
    optimize,
):
    """Return coordinates and grid points in angstrom, and the potential."""
    from pyscf import lib

    lib.num_threads(threads)
    settings = {
        "charge": charge,
        "multiplicity": multiplicity,
        "memory_gb": memory_gb,
    }
    if optimize:
        coordinates = optimize_geometry(symbols, coordinates, **settings)
    points = merz_kollman_grid(symbols, coordinates)
    potential = electrostatic_potential(symbols, coordinates, points, **settings)
    return coordinates, points, potential
