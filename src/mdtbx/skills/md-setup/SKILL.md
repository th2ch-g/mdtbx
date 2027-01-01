---
name: md-setup
description: Build a simulation system for GROMACS from a structure - protonation, caps, disulfides, ligand and modified-residue parameters, solvation, ions, membranes, restraints, and mdp files. Use when preparing or rebuilding inputs for an MD calculation.
---

# Set up a system

Needs an approved `protocol.yaml` (`md-plan`). Work in a new directory and keep
intermediates until the checks pass. Look up arguments with
`mdtbx COMMAND --help`; other programs run as `mdtbx cmd PROGRAM ...`.

## Soluble system

1. **Protein.** Set protonation with `mdtbx cmd reduce` or `pdb2pqr`, using
   Amber names (HID/HIE/HIP, ASH, GLH, LYN). Then
   `mdtbx addace`, `mdtbx addnme` for termini that are not native, and
   `mdtbx find_bond -s in.pdb -o bonds.txt -op out.pdb` for disulfides
   (renames CYS to CYX; pass `bonds.txt` lines to `--addpostcmd`).
   Point mutations: `mdtbx mutate` (least strained rotamer unless `--rotamer N`);
   mutate before capping, because the wizard deletes a cap bonded to the residue.
2. **Ligand or modified residue.** See `references/parameters.md`.
3. **Solvate** (Å, mol/L; see `md-plan` for how ions are counted):

   ```bash
   mdtbx build_solution -i prepared.pdb -o amber --boxsize 100 100 100 \
       --ion_conc 0.15 --ligparam LIG.frcmod:LIG.lib --keepfiles
   ```

   `--keepfiles` keeps `amber/tleap.in` and `amber/leap.log`, which record the
   force fields for `md-check` and `md-cite`. Read the log for warnings.

4. **Convert**: `mdtbx amb2gro -p amber/leap.parm7 -x amber/leap.rst7 -o run`.
5. **Index**: `mdtbx cmd gmx make_ndx -f run/gmx.gro -o run/index.ndx`. Name
   custom groups explicitly and confirm their atom counts.
6. **Restrain**: `mdtbx gen_posres -p run/gmx.top -s "protein and backbone" -o run/posres`.
   This is mdtbx selection syntax. It fails on an empty selection. Terminal caps
   count as protein, and atoms of ACE and NME with backbone names are included;
   agree on whether they should be. The protein list excludes unrecognized
   modified residues. If the command reports a peptide-like residue, check
   its identity and include it explicitly, for example with
   `(protein and backbone) or (resname XXX and name N CA C O)`.
   To exclude it deliberately use `protein and backbone and not resname XXX`.
   Check both the atom count and residue coverage.
7. **Copy the mdp files** from `mdp/solution` in this skill and set the approved
   values. GROMACS treats `ref_t` and `ref-t` as one option: edit the existing
   line, never add a second.
8. Run `grompp` for the first restrained stage without `-maxwarn`, then
   `md-check` with `--stage setup`. Write outside `run/`: the run script refuses
   stage files that it did not make.

   ```bash
   mkdir -p check
   mdtbx cmd gmx grompp -f run/eq1.mdp -c run/gmx.gro -r run/gmx.gro \
       -p run/gmx.top -n run/index.ndx -o check/eq1.tpr -po check/eq1.mdout.mdp \
       > check/eq1.grompp.log 2>&1
   ```

## Membrane

See `references/membrane.md`.

## Other needs

- For buried waters, `mdtbx place_solvent` uses rism3d.snglpnt.
  Without AMBERHOME it locates solvent models from rism1d. For Sander
  use `--use-sander --sander EXECUTABLE` with a working AmberTools build.
  The conda-forge Sander can fail when printing RISM settings.
- Distance restraints: `mdtbx gen_distres`; its result states the mdp options
  that activate them
- Transfer coordinates between mol2 files: `mdtbx mv_crds_mol2`

## Mistakes that do not raise an error

- Selection languages differ: PyMOL for `addace`/`find_bond`/`mutate`, mdtbx
  for `gen_posres`, MDTraj for `gen_distres` and `pca`, index-group names for
  `gmx`. Check the number and names of the selected atoms every time.
- Residue numbers restart per chain in PDB files but not in tleap.
- An alternate location or a leftover crystallographic hydrogen can survive
  into tleap. Compare the residue list before and after.

Next: `md-check`, then `md-run`.
