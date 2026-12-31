---
name: md-run
description: Minimize, equilibrate, and run production MD with GROMACS on Slurm, monitor it, and restart it safely after an interruption. Use to launch, follow, extend, or recover a simulation.
---

# Run a simulation

Needs a system that passed `md-check --stage setup`.

## GROMACS binary

Production uses an installed GROMACS with GPU support, given by explicit path.
The one inside the mdtbx environment has no CUDA support and is only for
preprocessing and analysis. If none is installed, use `md-install`.

## Steps

1. Copy `scripts/run_slurm.sh` from this skill into the run directory with
   `gmx.gro`, `gmx.top`, `*.itp`, `index.ndx`, and the mdp files. Edit the
   `#SBATCH` lines, `GROMACS_BIN`, and `PRODUCTION_SEGMENTS`. Total time =
   segments (default 10) × `nsteps` × `dt` of `prd.mdp`.
2. `bash run_slurm.sh --check` lists what will run and the total time. It cannot
   test a GROMACS that starts only on a compute node, and says so.
3. Look at the target nodes (`sinfo`, `scontrol show node`) and match cores and
   GPUs. Do not compute on a login node. For a long run, measure first:

   ```bash
   mdtbx opt_perf --mdrun-command "/path/to/gmx mdrun -deffnm prd1 -nsteps 20000" \
       --ntomp 4 8 16 --n-gpu 1
   ```

4. Submit only with the user's authorization, within the agreed number of
   simultaneous jobs.
5. After each stage, run `md-check --stage run`. Check temperature, pressure,
   density, and box size over time before starting production; reaching the last
   step does not mean the system is equilibrated.

Report finished, running, pending, and failed stages separately.

## Restart

Resubmit the same script. It verifies checksums of inputs and outputs, resumes
from `STAGE.cpt` with `-append`, and refuses to continue when an input changed.
Never delete `.cpt`, `.tpr`, or `*.sha256`, and never continue from a `.gro`
alone. To change a condition, get approval and use a new directory.

## Failure

Read the first error in `STAGE.mdrun.log`, then the last energies.

| symptom                            | usual cause                                                  |
| ---------------------------------- | ------------------------------------------------------------ |
| LINCS warnings, non-finite force   | clash, wrong parameter, too short minimization               |
| minimization stops above `emtol`   | try the double-precision binary (`MINIMIZATION_GROMACS_BIN`) |
| box shrinks below twice the cutoff | too few waters or a packing void                             |
| no GPU detected                    | the environment's GROMACS was used, or no GPU was allocated  |

Fix the cause. Reducing the time step, adding `-maxwarn`, or skipping a stage
changes the protocol and needs approval.

Next: `md-analyze`, or `md-check` and `md-cite` if finished.
