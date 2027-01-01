# Membrane MDP templates

These files provide the minimization, six-stage equilibration, and production
defaults of the `md-setup` skill.

Minimization keeps the position restraints but does not convert bonds to
hydrogen into constraints. Explicit topology constraints such as rigid water
still apply. The first equilibration stage enables `constraints = h-bonds`.

Packmol-Memgen systems can require gentler restraints and more equilibration
than systems prepared by other membrane builders. In particular, inspect the
packing, box dimensions, pressure-coupling behavior, and all restraint include
files before production. Do not assume that settings from a CHARMM-GUI system
transfer unchanged.

Some GROMACS/topology combinations have failed during `grompp` when multiple
position-restraint blocks were applied to an ACPYPE-converted topology. Prefer
the ParmEd conversion used by this skill, keep separate
`moleculetype` sections where appropriate, and validate every equilibration
stage before removing restraints.

The equilibration templates define separate `POSRES`/`POSRES_FC` and
`POSRES_LIPID`/`POSRES_LIPID_FC` macros. `references/membrane.md` creates
both include sets. If the lipid selection produces no include file, correct
the selection before running `grompp`.
