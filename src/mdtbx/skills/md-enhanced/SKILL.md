---
name: md-enhanced
description: Set up, run, and analyse enhanced sampling with GROMACS and PLUMED - temperature replica exchange, REST2, umbrella sampling, distance replica-exchange umbrella sampling, AWH, and PaCS-MD - and turn it into free-energy profiles with MBAR or WHAM. Use when ordinary MD cannot sample the motion of interest.
---

# Enhanced sampling

First ask what is slow. A known coordinate suggests umbrella sampling or AWH; an
unknown one suggests REST2 or temperature replica exchange; a rare transition
path without rates suggests PaCS-MD followed by `md-msm`.

MDP templates are in `mdp/solution` and `mdp/membrane` of `md-setup`. Values that
belong to one system are marked there; replace all of them:

| method                | template          | replace                                   |
| --------------------- | ----------------- | ----------------------------------------- |
| temperature REMD      | `tremd.mdp`       | `ref_t` per replica                       |
| REST2                 | `prd.mdp`         | nothing; the topology is scaled           |
| distance umbrella     | `us_dist.mdp`     | `TARGET_DISTANCE` (nm), index groups, `k` |
| dihedral umbrella     | `us_dih.mdp`      | groups, `pbcatom`, `TARGET_DIHEDRAL`, `k` |
| AWH                   | `awh_dist.mdp`    | groups, range (nm), diffusion constant    |
| PaCS-MD               | `pacsmd.mdp`      | cycle length                              |
| flat-bottom restraint | `prd_fltbtmr.mdp` | groups, `pbcatom`, radius                 |

Setting up one method in detail: `references/replica_exchange.md`,
`references/umbrella.md`, `references/pacs.md`.

## Checks, besides md-check

- Replicas or windows differ only in what defines them:
  `compare.py rep*/run.tpr --expect ref-t` (temperature),
  `--expect pull-coord1-init` for GROMACS umbrellas (add `pull-coord1-k` if
  it varies), no `--expect` for REST2 or PLUMED REUS. Check PLUMED restraints
  against COLVAR as described in `references/umbrella.md`.
- Each replica starts from an equilibrated structure for its own condition.
- The same time is discarded everywhere; state how it was chosen.
- The profile from the first and second half agree within the error, and so do
  independent repeats.

## Known traps

- `gmx wham` and MBAR results differ in reference: say where the zero is, and add
  the Jacobian 2kT ln r before reading a distance profile as an energy.
- A biased trajectory is not an equilibrium ensemble. Reweight before
  averaging anything.
- `-maxwarn` hides exactly the mistakes that windows tend to contain.

Then `md-cite`.
