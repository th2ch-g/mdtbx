---
name: md-fep
description: Calculate free energies with GROMACS and mdtbx - solvation or decoupling FEP, FEP/REST, relative (RBFE) and absolute (ABFE) binding free energies - including lambda schedules, replica exchange, BAR analysis, and convergence. Use for any alchemical free-energy calculation.
---

# Alchemical free energy

Agree with `md-plan` first on: the thermodynamic cycle and its sign, the net
charge change, temperature, windows, time per window, discarded time, and the
number of independent repeats.

| question                                | commands                                                                                                                          |
| --------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------- |
| solvation, or one decoupling leg        | `setup_fep`, `run_fep`, `analyze_fep`                                                                                             |
| relative binding of two similar ligands | `pmx_ligand_hybrid`, `assemble_hybrid_system`, `equilibrate_fep`, `setup_fep_rest`, `run_fep`, `analyze_fep_rest`, `analyze_rbfe` |
| absolute binding                        | `setup_abfe`, `run_abfe`, `analyze_abfe`                                                                                          |
| poor exchange between neighbours        | `optimize_fep_schedule`                                                                                                           |

Details: `references/relative.md` and `references/absolute.md`.

## Solvation or decoupling

```bash
mdtbx setup_fep -f prd.mdp -p gmx.top -c equilibrated.gro --checkpoint equilibrated.cpt \
    --mode decouple --moltype LIG --gmx GMX -o fep
mdtbx run_fep --path fep --ntmpi 1 --ntomp 8 --gmx GMX
mdtbx analyze_fep --path fep -b 200 --convergence-blocks 4
```

- The structure must be equilibrated. The MDP sets everything except lambdas.
- `--no-grompp` and `--no-tpr` generate inputs for inspection only. Run setup
  with preprocessing in a new directory before launching windows. Each window
  needs the TPR and grompp log created together at setup.
- `decouple` removes charges, then van der Waals. ΔG is for _removing_ the
  molecule from the solvent; ΔG of solvation is its negative.
- `-b` is in ps, per window.
- `run_fep --nsteps` after a checkpoint means additional steps. The TPR
  defines the minimum duration. A shorter override or wall-time stop
  returns exit 3 and stops the sequence at the incomplete window.
  Resume from that window with `--start-window` and keep the checkpoint.
  To finish an interrupted extension, specify the remaining steps.
- Keep the manifest, TPR, `*.grompp.log`, `*.log`, `*.mdrun.log`, EDR,
  checkpoint, sample files and `*.run.json` together. Each run record binds that
  window to its preparation, diagnostics and XVG (TRR for FEP/REST).
  Checkpoint continuations append diagnostics. Changed completed files stop
  continuation and analysis. Keep the original release for older runs
  without these checksums or repeat them in a fresh directory. A running or
  killed window has no final checksum and can only yield a partial estimate.
  `analyze_fep` and `analyze_fep_rest` require complete, equal-length runs.
  Keep the same time step, start step, time origin and output interval
  in every window. Check every scheduled Delta H sample, or the rerun
  energies at the TRR output interval for FEP/REST.
- Restore a missing checkpoint or EDR before continuing. If a fresh start is
  intended, isolate the affected window with `--start-window K --end-window K`
  and the ABFE leg with `--legs LEG` before using `--no-continue`. This replaces
  every selected run. Restart exchange replicas together. A rejected launcher
  can leave a `*.launch-failed.log` while preserving the prior verified run.
  Check the exit status before assuming an extension completed.
- Use `--allow-partial` only for exploratory analysis of complete rows
  from the start through a common cutoff. Missing tails set `partial`
  to true. Gaps, repeated times, malformed rows and incompatible time
  grids stop the analysis even with this option. Copy running files only
  at a complete record boundary. The reported times are the first and
  last included samples. At least two samples per window must remain.
  Partial results cannot be combined with `analyze_rbfe`.
- For RBFE keep each result JSON and its `.verified` file beside each other.
  Keep their relative path to the manifest and the original windows intact.
  Reanalysis of that result revokes its verification until a complete
  analysis succeeds. The two legs must have distinct TPRs. Reanalyze older
  results only if the original preparation and run records are verifiable.
- `--multidir --replex 1000` needs a GROMACS with MPI and one rank per window:
  add `--mpi-launcher 'mpirun -np {ntmpi}'` or the `srun` equivalent.

## Checks, besides md-check

1. Windows differ only in lambda. Any other difference stops the work:

   ```bash
   mdtbx cmd python SKILL(md-check)/scripts/compare.py fep/lambda_*/fep.tpr --expect init-lambda-state
   ```

   For replica directories of `setup_fep_rest` add nothing else: REST scaling is
   in the topology, not in the parameters.

2. Check each window with
   `facts.py -s TPR -g LOG -e EDR --grompp-log GROMPP_LOG` and `check.py run`
   for the production phase. Include `--mdrun-log` if available.
   Compare the final step against the target and discard the same time
   in every window. A finished process can have stopped early.
3. Check neighbouring windows. For standard FEP, inspect the per-pair ΔG,
   its error and the histograms in `bar_histogram.xvg`. For FEP/REST, read
   `pairs[].overlap` and the accepted exchange counts. If BAR and two-state
   MBAR disagree, analysis stops and identifies the pair and time interval.
   Inspect the rerun energies for both directions. Do not report a binding
   estimate from a failed pair or a failed convergence block.
4. Forward and block estimates agree (`--convergence-blocks`).
5. Independent repeats agree. The BAR error of one run is a lower bound.
6. A cycle that must close, closes.

Too little overlap: add windows there, or feed the exchange probabilities to
`optimize_fep_schedule` and pass its JSON to `--schedule`. Replica exchange does
not repair missing overlap.

## Known traps

- Combine `vdwtype = PME` with free energy only in GROMACS 2023 or 2024; see
  `references/absolute.md`. Results from 2025 or later must be recalculated.
- GROMACS 2025.0 to 2026.4 give a slightly wrong pressure when atoms are perturbed
  (issue 5730); it matters when many atoms are.
- A net charge change needs a finite-size correction (or a co-alchemical ion);
  mdtbx does not calculate one. Ask the user.
- For `setup_fep`, set the temperature in the MDP. Only `setup_abfe`,
  `setup_fep_rest` and `equilibrate_fep` accept a setup-time `--temperature`
  override. For `analyze_fep` this flag supplies a missing temperature or
  checks the recorded value. A conflicting temperature stops the analysis.
- Restrain or keep the ligand in place in the decoupled state; an unrestrained
  ligand leaves the site and the result has no defined standard state.

Then `md-cite`. mdtbx has reproduced the hydration free energy of methane
(10.2 ± 0.3 kJ/mol against 10.3 published for this kind of model); binding
free energies have been tested for correct setup and arithmetic only.
