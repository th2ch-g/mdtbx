# Replica exchange

Needs a GROMACS with MPI and one rank per replica. Layout: one directory per
replica, `rep1/` … `repN/`, each with a TPR of the same name.

## Temperature

```bash
mdtbx gen_temperatures --pdes 0.25 --tlow 300 --thigh 400 --nw WATERS --np PROTEIN_ATOMS \
    --pc 1 --wc 3
```

`--nw` counts water molecules, `--np` protein atoms. `--pc 1`: bonds to hydrogen
constrained; `--wc 3`: rigid water. Set `ref_t` of every temperature group,
and equilibrate each replica at its temperature. For production at constant volume
every replica must have the same box: equilibrate the density once, then only NVT.
With pressure coupling, use the same barostat and pressure everywhere.

## REST2 (heating only part of the system)

1. `gmx_mpi grompp -pp processed.top` with the production MDP.
2. Mark the hot atoms, and check how many were marked:

   ```bash
   mdtbx partial_tempering -s "protein and (resid 10 to 20)" -p processed.top \
       -o hot.top --require-update
   ```

3. Number replicas i = 1 through N, with N ≥ 2. Use λ_i = T_min / T_i
   and T_i = T_min (T_max / T_min)^((i−1)/(N−1)).
   Run `plumed partial_tempering "$lambda" < hot.top > "rep${i}/gmx.top"`
   with that scale. Check that rep1 uses λ = 1 and repN uses T_min / T_max.
4. `gmx_mpi grompp` with the same MDP for all: every replica runs at T_min.
   A charged hot region gives a net-charge warning for λ < 1; report it.

Run the HREX control from `md-install` before REST2 or PLUMED REUS.
Verify setup for each REST2 TPR separately with `md-check`. The scaled
charges and LJ parameters change the system identity. Record approved
charge deviations separately for each replica.

The replica with λ = 1 is the physical ensemble. At λ = 1 the scaled topology
must give the same energies as the original one; test this once per system.

## Run

```bash
mpirun -np N gmx_mpi mdrun -deffnm run -multidir rep{1..N} -replex 1000 -ntomp 1
# REST2, patched GROMACS only
mpirun -np N gmx_mpi mdrun -deffnm run -multidir rep{1..N} -replex 1000 -plumed plumed.dat -hrex
```

For REST2 put the following in each replica's `plumed.dat`. It records one
coordinate in nm without applying a bias. An empty file can stall the second
exchange. Check several exchanges before starting a long run.

```text
p: POSITION ATOM=1 NOPBC
PRINT ARG=p.x STRIDE=100 FILE=hrex-position.dat
```

PLUMED built into GROMACS 2025.0 to 2026.4 (`mdrun -plumed` without the patch) treats
each replica of `-multidir` as if it were alone (issue 5684): use a patched
version, or 2025.6, 2026.5, or later.

Keep every `.cpt`; continue all replicas together from checkpoints of the same
step, with `-cpi run.cpt`.

## Check

- `Repl  average probabilities` in the first log: 0.1–0.4 between all neighbours.
  One low value divides the ladder in two.
- Replicas travel from end to end, several times. Follow them with
  `demux.pl rep1/run.log` (in the `bin` directory of an installer GROMACS); then
  `gmx trjcat -f rep{1..N}/run.xtc -demux replica_index.xvg` gives continuous
  trajectories. When frames are saved more often than exchanges are tried, give
  `demux.pl` the second argument replex / nstxout-compressed − 1. Write `rep{1..N}`
  as in the run: `rep*` puts `rep10` before `rep2` and mixes the replicas.
- `rep1/run.xtc` is a trajectory at one _condition_, with jumps between
  structures. Use it for averages, never for kinetics.
