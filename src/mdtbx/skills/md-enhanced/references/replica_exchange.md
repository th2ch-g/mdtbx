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
equilibrate each replica at its temperature (NVT, or NPT without exchange), and
run production at constant volume or with the same barostat everywhere.

## REST2 (heating only part of the system)

1. `gmx_mpi grompp -pp processed.top` with the production MDP.
2. Mark the hot atoms, and check how many were marked:

   ```bash
   mdtbx partial_tempering -s "protein and (resid 10 to 20)" -p processed.top \
       -o hot.top --require-update
   ```

3. For replica i of N, λ_i = T_min / T_i with
   T_i = T_min (T_max / T_min)^(i/(N−1)):
   `plumed partial_tempering LAMBDA < hot.top > rep_i/gmx.top`.
4. `gmx_mpi grompp` with the same MDP for all: every replica runs at T_min.
   A charged hot region gives a net-charge warning for λ < 1; report it.

The replica with λ = 1 is the physical ensemble. At λ = 1 the scaled topology
must give the same energies as the original one; test this once per system.

## Run

```bash
mpirun -np N gmx_mpi mdrun -deffnm run -multidir rep{1..N} -replex 1000 -ntomp 1
# REST2, patched GROMACS only; plumed.dat may be empty but must exist in every directory
mpirun -np N gmx_mpi mdrun -deffnm run -multidir rep{1..N} -replex 1000 -plumed plumed.dat -hrex
```

Keep every `.cpt`; continue all replicas together from checkpoints of the same
step, with `-cpi run.cpt`.

## Check

- `Repl  average probabilities` in the first log: 0.1–0.4 between all neighbours.
  One low value divides the ladder in two.
- Replicas travel from end to end, several times. Follow them with
  `demux.pl rep1/run.log EXTRA`, where EXTRA = replex / nstxout-compressed − 1
  when frames are saved more rarely than exchanges are tried (the script is in the
  `bin` directory of an installer GROMACS); then
  `gmx trjcat -f rep*/run.xtc -demux replica_index.xvg` gives continuous
  trajectories.
- `rep1/run.xtc` is a trajectory at one _condition_, with jumps between
  structures. Use it for averages, never for kinetics.
