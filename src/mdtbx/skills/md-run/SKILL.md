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
2. `bash run_slurm.sh --check` prints the resolved system directory, stages
   and total time. Run the local copy or set `SYSTEM_DIR` explicitly. Submit
   with sbatch from the run directory. The check cannot
   test a GROMACS that starts only on a compute node, and says so.
3. Look at the target nodes (`sinfo`, `scontrol show node`) and match cores and
   GPUs. Do not compute on a login node. Keep `MAXWARN=0`.
4. Submit only with the user's authorization, within the agreed number of
   simultaneous jobs. Use `sbatch --export=ALL,STOP_AFTER=eq6 run_slurm.sh`
   to stop for review before production. To review earlier stages individually,
   set `STOP_AFTER` to `mini` or the relevant `eq1` through `eq5` instead.
5. Follow `md-check` for each finished stage with `--stage run` and its
   `--phase`. Include the stage's `--grompp-log`, `--mdrun-log` and EDR.
   Each equilibration stage uses the preceding structure as its restraint
   reference. Check temperature, pressure, density, and box size over time.
   Once equilibrated, submit the same script without `STOP_AFTER` for
   production. Without this variable the script runs all stages in one job.

Report finished, running, pending, and failed stages separately.

## Benchmark before long production

Stop after `eq6` and check equilibration first. From the run directory in
an authorized compute allocation, set `GROMACS_BIN` to the production binary.
Use a fresh sibling directory so trial files never enter the restart record.
Choose thread counts within the allocation and unset conflicting thread limits.

```bash
mkdir ../benchmark
"$GROMACS_BIN" grompp -f prd.mdp -p gmx.top -c eq6.gro -r eq6.gro \
    -t eq6.cpt -n index.ndx -o ../benchmark/trial.tpr -po ../benchmark/mdout.mdp
(
    cd ../benchmark
    mdtbx opt_perf --mdrun-command "$GROMACS_BIN mdrun -deffnm trial -nsteps 20000" \
        --ntomp 4 8 --n-gpu 1
)
```

## Restart

For thread-MPI builds, apply a benchmark result through
`--cpus-per-task` and the `MDRUN_NTMPI` environment variable.
The CPU count must divide evenly among ranks. Changing the script's
mdrun options invalidates completed stages.

Only one runner can own a directory. After a forced kill, confirm that
the job and all its steps are gone before removing an empty
`.mdtbx.lock` directory with `rmdir`.

Resubmit the same script. It verifies checksums of inputs and outputs, resumes
from `STAGE.cpt` with `-append`, and refuses to continue when an input changed.
Keep topology includes local and readable, including nested and conditional
files. The runner resolves literal includes relative to their parent and
then the run directory. Vendor any includes that require a library search.
Never delete `.cpt`, `.tpr`, or `*.sha256`, and never continue from a `.gro`
alone. A minimization interrupted before writing its final structure and
without a checkpoint restarts from the verified TPR. Completed stages also
verify energy and trajectory files. Keep the original runner for existing
runs. Scheduler directives may change. Extend an approved run by setting
`PRODUCTION_SEGMENTS` to the new total on submission. To change a physical
condition, get approval and use a new directory.

## Failure

Read the first error in `STAGE.mdrun.log`, then the last energies.
A SETTLE failure requires inspection of water contacts and packing,
even when minimization later reaches the requested force.

| symptom                            | usual cause                                                  |
| ---------------------------------- | ------------------------------------------------------------ |
| LINCS warnings, non-finite force   | clash, wrong parameter, too short minimization               |
| minimization stops above `emtol`   | try the double-precision binary (`MINIMIZATION_GROMACS_BIN`) |
| box shrinks below twice the cutoff | too few waters or a packing void                             |
| no GPU detected                    | the environment's GROMACS was used, or no GPU was allocated  |

Fix the cause. Reducing the time step, adding `-maxwarn`, or skipping a stage
changes the protocol and needs approval.

Next: `md-analyze`, or `md-check` and `md-cite` if finished.
