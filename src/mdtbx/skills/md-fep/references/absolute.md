# Absolute binding free energy

Double decoupling with Boresch restraints, five legs: ligand charges and van
der Waals removed in solvent, the same in the restrained complex, and the
restraint released in the coupled complex. The standard-state term (1 mol/L) is
analytical. The result is the binding free energy; negative means binding.

```bash
mdtbx setup_abfe -f prd.mdp --complex-topology complex.top \
    --complex-structure complex.gro --complex-checkpoint complex.cpt \
    --solvent-topology ligand.top --solvent-structure ligand.gro \
    --solvent-checkpoint ligand.cpt --moltype LIG \
    --ligand-selection 'resname LIG' --anchor-trajectory complex.xtc \
    --gmx GMX -o abfe
mdtbx run_abfe --path abfe --ntmpi 1 --ntomp 8 --gmx GMX
mdtbx analyze_abfe --path abfe -b 2000 --symmetry-number 1
```

- Both topologies must use the same ligand molecule type.
- Keep the complete cycle together. The cycle checksum binds all five leg
  manifests to their roles, anchors, geometry and restraint constants.
  Changing a leg or a correction input requires a new setup. Use the
  original release for older cycles without this checksum.
- Restraint anchors decide whether the calculation works. Give
  `--anchor-trajectory` so that they are ranked by fluctuation, or choose them
  with `--anchors` (atom numbers from 1: three of the receptor, three of the
  ligand). Reject anchors in flexible loops and angles near 0° or 180°. Show the
  user the chosen atoms and geometry from `abfe_manifest.json`.
- Long-range dispersion: the default is LJ-PME in all legs, for which mdtbx accepts
  only **GROMACS 2023 and 2024**. Tested releases from 2025.1 to 2026.3 give
  energies wrong by tens of kJ/mol. So does 2025.6, although its notes list a fix
  (issue 5716). 2022.5 crashes at intermediate van der Waals states. Before
  allowing a newer release, compare the energy of one frame with a calculation
  that does not use free-energy code.
- The alternative is `--dispersion correction` (cut-off with
  `DispCorr = EnerPres`), which runs on the GPU and is much faster but assumes a
  uniform medium around the ligand. Ask the user to choose.
- `--lj-pme-comb-rule Geometric` only for OPLS-type force fields.
- `--symmetry-number` is that of the ligand orientations the restraint
  excludes; ask when it is not obvious.
- A charged ligand needs `--correction NAME VALUE ERROR` (kJ/mol, signed) from an
  external finite-size calculation.
- `Distance between pull groups ... is larger than 0.49 times the box size` in the
  restraint leg: find out which atoms the two groups are. Protein and ligand: the
  ligand left the site once it was released, so look at the pose and at whether
  it binds in this model. Two anchors of the protein: choose closer ones.
- Compare each leg between repeats, not only the total. A large error in the
  van der Waals leg of the complex usually means water or a side chain has not
  filled the site.
