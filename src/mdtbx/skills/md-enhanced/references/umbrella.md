# Umbrella sampling and AWH

## Windows

- Index groups must exist for every pull group, and `pbcatom` must be a central
  atom of its own group; a group larger than half the box is measured wrongly
  otherwise.
- Take starting structures from a slow pull or existing MD, one per window near
  its centre. `pull_coord1_start = no` uses `init` as the centre.
  Compare the starting value and reference in the grompp log before mdrun.
  Use the shortest periodic displacement for dihedrals. Stop if the start
  is far from the centre and choose a closer frame. Starting near −20°
  with a 155° target caused intermittent crashes on GROMACS 2025.1.
- Units: distance in nm with k in kJ/mol/nm²; angles and dihedrals in degrees
  with k in kJ/mol/rad². PLUMED uses radians for angles.
- Neighbouring histograms must overlap; spacing about 2·sqrt(kT/k).

## PLUMED distance REUS

Use one directory per window, the same unbiased MDP and index file,
and a PLUMED `RESTRAINT` with a different `AT`. Use the patched MPI
GROMACS exchange command from `replica_exchange.md` with `-plumed`
and `-hrex`. Each window needs its own `plumed.dat`.

```text
group1: GROUP NDX_FILE=index.ndx NDX_GROUP=TARGET1
group2: GROUP NDX_FILE=index.ndx NDX_GROUP=TARGET2
a: COM ATOMS=group1
b: COM ATOMS=group2
d: DISTANCE ATOMS=a,b
r: RESTRAINT ARG=d AT=1.5 KAPPA=1000
PRINT ARG=d,r.bias STRIDE=1000 FILE=COLVAR
```

Use the one-line actions above with default PLUMED units and print
precision. Verify group membership, AT in nm and KAPPA in kJ/mol/nm².
Keep samples grouped by window condition. Give the TPR, PLUMED input
and COLVAR files in matching order. Check the actual replica suffixes.

```bash
mdtbx cmd python SKILL(md-check)/scripts/compare.py win1/run.tpr win2/run.tpr
mdtbx cmd python SKILL/scripts/pmf.py --tpr win1/run.tpr win2/run.tpr \
    --plumed win1/plumed.dat win2/plumed.dat --colvar win1/COLVAR.0 win2/COLVAR.1 \
    -b 200 -o pmf.csv
```

For a restart, `RESTART` is supported. Check the appended times and resolve
any overlap against the checkpoints before analysis. The script rejects
duplicate or decreasing times. AT and KAPPA together must identify a window.
The script checks the printed bias against each harmonic restraint and
uses MBAR to remove the distance bias. It supports one static scalar
distance and the GROUP, COM, DISTANCE, RESTRAINT and PRINT actions above.
Other biases or units require a separate analysis.

## GROMACS pull profile

`scripts/pmf.py` reads the centre, force constant, and temperature from every
TPR and combines the windows with MBAR, with periodic distances for dihedrals.

The GROMACS pull group definitions, including ordered members, weights and
PBC reference atoms, and the coordinate geometry must agree across windows.
Run `compare.py` first to check the remaining settings.

```bash
mdtbx cmd python SKILL/scripts/pmf.py --tpr win*/us.tpr --pullx win*/us_pullx.xvg -b 200 -o pmf.csv
```

Other pull coordinates must have the same static bias in every window.
The profile includes that bias, and the output lists those coordinates.
Windows that restrain two coordinates at varying centres need a
two-dimensional analysis.

Each window needs its own sample series with finite values and strictly
increasing times, including the portion before `-b`. Repair restart overlaps
against the checkpoints. The script rejects duplicate files and identical
series across windows. It stops when neighbouring windows do not overlap.
For a dihedral, `--dihedral-scan cycle` checks every neighbouring pair,
including the wraparound. Use `--dihedral-scan arc` for an open scan whose
unsampled sector is the unique largest gap. The default selects an arc
when that gap exceeds 1.5 times the second largest. Check the reported
order and `closed_cycle`. Specify `cycle` for a full but uneven ladder.
An overlap failure leaves any existing CSV unchanged.
Compare once with

```bash
mdtbx cmd gmx wham -it tpr.dat -ix pullx.dat -b 200 -temp 310 -unit kJ -nBootstrap 100
```

(`-cycl -min -180 -max 180` for a dihedral). The two must agree within the
error.

## Both methods

For a distance r between groups that rotate freely, the profile contains the
growth of the shell; `--jacobian` adds 2kT ln r.

## AWH

One simulation covers the range. Check in the log that the initial stage ended
("out of the initial stage") and that the coordinate crossed the range several
times, then extract the profile with `gmx awh -s run.tpr -f run.edr -more -kt`.
Repeat from other starting structures; one crossing proves nothing.
