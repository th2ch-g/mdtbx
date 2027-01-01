# Facts and further checks

## Paths available to `check: {code: PATH}`

| path                                                      | meaning                                                                             |
| --------------------------------------------------------- | ----------------------------------------------------------------------------------- |
| `mdp/KEY`                                                 | value stored in the TPR, by its mdp name with hyphens (`mdp/rcoulomb`, `mdp/ref-t`) |
| `mdp/time_ns`                                             | `nsteps × dt`                                                                       |
| `system/atoms`, `system/charge`, `system/water`           | totals                                                                              |
| `system/ions/NAME(CHARGE)`                                | count, for example `system/ions/Na+(+1)`                                            |
| `system/ion_molar/.../per_box_volume`, `per_water`        | two concentration conventions                                                       |
| `system/lipids/LABEL`                                     | lipid molecules; Lipid21 labels join residues, `OL-PA-PC` is POPC                   |
| `system/leaflets/upper/LABEL`                             | per leaflet, from the head-to-tail direction                                        |
| `system/solutes/N/...`                                    | remaining molecules, largest first                                                  |
| `system/disulfides`, `system/residues/NAME`               | SG–SG bonds, non-water residues                                                     |
| `system/restraints/atoms`, `.../groups/N/force_constants` | position restraints that are active in this TPR                                     |
| `trajectory/frames`, `first_ps`, `last_ps`, `interval_ps` | the trajectory read                                                                 |
| `log/version`, `log/last_ps`                              | the run                                                                             |
| `energy/Temperature/average`                              | from `gmx energy`; `null` when the term does not exist                              |

Averages never equal the target exactly. Give such items a criterion,
`expected: {min: 309, max: 311}`, and have the user approve it.

Use the exact ion labels from the TPR. An absent label counts as zero only
when the inventory contains no ions of that charge. Otherwise check the names
for aliases before recording a count.

## Checks to propose by system

- **Ligand**: net charge, chirality and bond orders against the source, no
  parameter with an `ATTN` note in the frcmod, pose kept after minimization
- **Membrane**: composition and count per leaflet after clash removal, no lipid
  through a ring, thickness and area per lipid against published values,
  protein orientation, water absent from the core
- **Metal site**: coordinating atoms and distances before and after equilibration
- **Disulfides**: the exact residue pairs, not only their number
- **Restraints**: force constants of every stage, released in production
- **Free energy**: identical parameters in all windows except lambda, same
  temperature and cutoffs in complex and solvent, overlap of neighbouring windows
- **Analysis**: equal atom count and order in reference and trajectory, fit
  group, periodic-image handling, discarded time, units

A check that recurs across projects belongs in `facts.py`; suggest adding it.
