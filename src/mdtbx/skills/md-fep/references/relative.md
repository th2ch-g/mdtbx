# Relative binding free energy

ΔΔG(A→B) = ΔG(A→B, complex) − ΔG(A→B, solvent). Negative: B binds better.

## 1. Hybrid ligand

Needs `pmx` in an environment of its own; pass it with `--pmx`.

```bash
mdtbx gen_am1bcc -s a.mol2 -r LGA -c CHARGE -o parm_a     # .mol or .mol2; same for B
mdtbx pmx_ligand_hybrid --source-a a.sdf --source-b b.sdf \
    --parameterized-a parm_a/LGA.mol2 --parameterized-b parm_b/LGB.mol2 \
    --structure-a parm_a/LGA.pdb --structure-b parm_b/LGB.pdb \
    --topology-a gmx_a/gmx.top --topology-b gmx_b/gmx.top \
    --mapping mapping.yaml --edge NAME --charge-a CHARGE --charge-b CHARGE -o hybrid
```

- A and B must already be superposed in the binding pose.
- The topologies come from `amb2gro` of each ligand alone.
- The mapping counts atoms from zero in the order of the source SDF files:

  ```yaml
  edges:
    NAME:
      ligand_a: A
      ligand_b: B
      atom mapping: { 0: 0, 1: 1 }
  ```

- Do not map atoms whose hybridisation, ring membership, or element changes,
  nor a stereocentre that inverts. Show the user the mapping before continuing.

## 2. Both systems

Build the complex and the solvated ligand with ligand A, then exchange it:

```bash
mdtbx assemble_hybrid_system -p gmx.top -c gmx.gro --ligand-moltype LGA \
    --ligand-resname LGA --hybrid-topology hybrid/hybrid.itp \
    --hybrid-atomtypes hybrid/hybrid_atomtypes.itp \
    --hybrid-structure hybrid/hybrid_a.pdb -o dual
mdtbx equilibrate_fep -p dual/dual.top -c dual/dual.gro -f mini.mdp nvt.mdp npt.mdp \
    --lambda-state 0 --gmx GMX -o eq0
```

`equilibrate_fep` needs `--ntmpi 1` with a GROMACS without MPI. Equilibrate
state B too (`--lambda-state 1`) when the end states differ in shape.

Check once per hybrid: at lambda 0 the van der Waals and Coulomb energies of one
frame equal those of ligand A alone in the same coordinates (step 0, no
constraints). Only bonded terms of the dummy atoms may differ.

## 3. Run

For both routes, set `--rbfe-leg complex` or `--rbfe-leg solvent` at setup.
Use the same ordered `--ligand-a A --ligand-b B` as in the mapping and
combination. With the assembled PMX files, setup can read both identifiers
from the mapping via `assembly_manifest.json`. Keep both hybrid includes
and the assembly manifest with `dual.top`. For other dual-state topologies,
supply both names and verify the mapping yourself. Inspect the structures
to confirm the declared roles. Standalone transformations without a leg
can be analyzed individually.

`setup_fep --mode transform` with `run_fep` and `analyze_fep` is the plain
route. FEP/REST also heats the region around the change:

```bash
mdtbx setup_fep_rest -f prd.mdp -p dual/dual.top -c eq0/02_npt/stage.gro --replicas 32 \
    --rbfe-leg complex --ligand-a A --ligand-b B --max-temperature 1200 --hot-distance 0.4 --gmx gmx_mpi -o fep_rest
mdtbx run_fep --path fep_rest --multidir --replex 1000 --ntomp 1
mdtbx analyze_fep_rest --path fep_rest -b 2000 --convergence-blocks 4
```

- Needs PLUMED and a GROMACS patched with it (`md-install`). Before
  `-hrex`, `run_fep` runs a control with equal Hamiltonians with two ranks.
  Use `{ntmpi}` in a custom launcher so the rank count can change.
- Check setup for every scaled replica with its own TPR and preprocessing
  log (`lambda_NNN/fep_rest.grompp.log`). The charges and LJ tables change
  its system identity. Get explicit approval for any non-neutral
  intermediate and record the measured
  difference for that replica before running the production checks.
- Keep the generated `plumed.dat`. It records the first atom's x coordinate
  in nm without bias at the `--nstdhdl` interval. An empty action list can
  stall the second exchange. Test several exchanges before production.
  The file must remain unchanged in the calculation directory. Older
  manifests without its checksum require the original release or a fresh
  setup and run. Never add a checksum retrospectively.
- Rerun energies require a matching trajectory, TPR, GROMACS build,
  thread count, GPU offload setting and energy checksum. Use `--force`
  after changing external libraries or wrapper settings.
- The path removes the charges of vanishing atoms, changes van der Waals, then
  adds the charges of appearing atoms. The states in between carry a small net
  charge, and so does a scaled charged group. `grompp` warns about it. Confirm
  that it is the only warning and that both end states are neutral, tell the
  user, and pass `--maxwarn 1` only after approval.
- If a constrained bond changes its length between A and B, setup stops, because
  the analysis reruns could not be done. After approval,
  `--unify-constraint-lengths` keeps the state-A length (typically a change below
  0.0001 nm for X–H bonds, equal in both legs); it is listed in the manifest.
- `--b-structure` and `--b-checkpoint` start the second half from state B.
- Not possible with CMAP, intermolecular interactions, explicit B-state pairs,
  or a hot region that contains only some copies of a molecule type.
- Look at the hot region in `fep_manifest.json` before running.

## 4. Combine

```bash
mdtbx analyze_rbfe --complex fep_complex/bar.json --solvent fep_solvent/bar.json \
    --ligand-a A --ligand-b B --ki-a 10 --ki-a-error 1 --ki-b 100 --ki-b-error 10 --ki-unit nM
```

For FEP/REST, use each leg's `fep_rest_result.json` in place of `bar.json`.
Use separate result files for the two legs at the same temperature. An
experimental value measured as IC50 is not a Ki.
Keep `bar.json.verified` or `fep_rest_result.json.verified` with each
result. Combination checks both results against the current run records,
including their sample files. Repeat a failed analysis before combining.
