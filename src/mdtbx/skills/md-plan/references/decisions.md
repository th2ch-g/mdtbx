# Decisions to settle

Ask about **bold** items; propose the others with a reason.

## Structure

- **Source structure and which chains, ligands, waters, and ions to keep**
- **Protonation states** of titratable residues at the stated pH, and His tautomers
- Missing loops and termini: model, cap (ACE/NME), or leave charged
- Disulfides, metal coordination, covalent ligands, post-translational changes
- Mutations

## Force field

- Protein ff14SB, lipid Lipid21, small molecules GAFF2, sugars GLYCAM06j, water
  TIP3P or OPC. **Any other combination is a user decision.**
- Ligand net charge and multiplicity: **confirm**; a wrong charge is not
  detectable later
- Ligand charges: AM1-BCC (minutes) or RESP (QM; `--qm gaussian` or `pyscf`)

## Environment

- Box size: solute extent plus at least 10 Å on every side; larger when the
  solute can unfold or rotate
- **Salt and concentration.** `build_solution` adds N = floor(C × V × N*A)
  cations from the \_box* volume, then neutralises with anions. A solute of
  charge +q gives N cations and N + q anions; a solute of charge −q gives
  max(N, q) cations and max(N − q, 0) anions, so its salt is reduced by q pairs.
  Write the resulting integer counts and confirm the convention.
- **Lipid composition per leaflet**, and the orientation of the protein

## Run

- **Temperature** (templates: 310 K), pressure 1 bar
- Equilibration: six restrained stages in the templates
- **Production length, number of independent replicas**, output interval
- Membrane minimization keeps position restraints and uses `constraints = none`.
- Constrain bonds to hydrogen during dynamics with a 2 fs step. A longer
  step needs hydrogen mass repartitioning and approval.

## Analysis

- **Observables**, and the atoms, reference structure, and fit used for each
- Equilibration to discard, and how convergence will be judged (block averages,
  replicas, autocorrelation)
- What result would answer the question, and what would not

## Cost

- Estimate ns/day from a short test or `mdtbx opt_perf`, then the total time
  and storage. Agree on the partition and the number of simultaneous jobs.
