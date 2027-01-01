# Umbrella sampling and AWH

## Windows

- Index groups must exist for every pull group, and `pbcatom` must be a central
  atom of its own group; a group larger than half the box is measured wrongly
  otherwise.
- Take starting structures from a slow pull or existing MD, one per window near
  its centre. `pull_coord1_start = no` uses `init` as the centre.
- Units: distance in nm with k in kJ/mol/nm²; angles and dihedrals in degrees
  with k in kJ/mol/rad². PLUMED uses radians for angles.
- Neighbouring histograms must overlap; spacing about 2·sqrt(kT/k).
- With exchange between windows (REUS), use one directory per window, the same
  MDP, and a PLUMED `RESTRAINT` with a different `AT`:

  ```text
  group1: GROUP NDX_FILE=index.ndx NDX_GROUP=TARGET1
  group2: GROUP NDX_FILE=index.ndx NDX_GROUP=TARGET2
  a: COM ATOMS=group1
  b: COM ATOMS=group2
  d: DISTANCE ATOMS=a,b
  r: RESTRAINT ARG=d AT=1.5 KAPPA=1000
  PRINT ARG=d,r.bias STRIDE=1000 FILE=COLVAR
  ```

## Profile

`scripts/pmf.py` reads the centre, force constant, and temperature from every
TPR and combines the windows with MBAR, with periodic distances for dihedrals:

```bash
mdtbx cmd python SKILL/scripts/pmf.py --tpr win*/us.tpr --pullx win*/us_pullx.xvg -b 200 -o pmf.csv
```

Other pull coordinates must have the same bias in every window; the profile then
describes the system with that bias, and the output lists them. Windows that
restrain two coordinates at varying centres need a two-dimensional analysis.

It stops when neighbouring windows do not overlap. Compare once with

```bash
mdtbx cmd gmx wham -it tpr.dat -ix pullx.dat -b 200 -temp 310 -unit kJ -nBootstrap 100
```

(`-cycl -min -180 -max 180` for a dihedral). The two must agree within the
error.

For a distance r between groups that rotate freely, the profile contains the
growth of the shell; `--jacobian` adds 2kT ln r.

## AWH

One simulation covers the range. Check in the log that the initial stage ended
("out of the initial stage") and that the coordinate crossed the range several
times, then extract the profile with `gmx awh -s run.tpr -f run.edr -more -kt`.
Repeat from other starting structures; one crossing proves nothing.
