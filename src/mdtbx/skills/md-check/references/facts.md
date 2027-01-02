# Facts and further checks

## Paths available to `check: {code: PATH}`

| path                                                      | meaning                                                                             |
| --------------------------------------------------------- | ----------------------------------------------------------------------------------- |
| `mdp/KEY`                                                 | value stored in the TPR, by its mdp name with hyphens (`mdp/rcoulomb`, `mdp/ref-t`) |
| `mdp/time_ns`                                             | planned duration in the TPR, `nsteps × dt`                                          |
| `log/time_ns`                                             | actual dynamics duration from the initial step through the last logged step         |
| `system/atoms`, `system/charge`, `system/water`           | totals                                                                              |
| `system/ions/NAME(CHARGE)`                                | count, for example `system/ions/Na+(+1)`                                            |
| `system/ion_molar/.../per_box_volume`, `per_water`        | two concentration conventions                                                       |
| `system/lipids/LABEL`                                     | lipid molecules; Lipid21 labels join residues, `OL-PA-PC` is POPC                   |
| `system/leaflets/upper/LABEL`                             | per leaflet, requiring position and orientation to agree                            |
| `system/unknown_leaflet_first_atoms`                      | one-based first atom of each lipid requiring inspection                             |
| `system/atom_identity`                                    | digest of the atom inventory, connectivity and selected parameter tables            |
| `system/solutes/N/...`                                    | remaining molecules, largest first                                                  |
| `system/disulfides`, `system/residues/NAME`               | SG–SG bonds, non-water residues                                                     |
| `system/restraints/atoms`, `.../groups/N/force_constants` | position restraints that are active in this TPR                                     |
| `trajectory/frames`, `first_ps`, `last_ps`, `interval_ps` | the trajectory read                                                                 |
| `trajectory/short_intervals`, `trajectory/gaps`           | positive intervals shorter or longer than the median beyond time precision          |
| `log/version`, `log/last_ps`                              | the run                                                                             |
| `energy_times/first_ps`, `energy_times/last_ps`           | full EDR range reported by GROMACS, in ps                                           |
| `energy/Temperature/average`                              | from `gmx energy`; `null` when the term does not exist                              |

For a run length, use `log/time_ns`. The start time and initial step of a
later segment do not count towards its duration. Legacy `run` items using
`mdp/time_ns` check this same elapsed duration. The TPR field itself stays
unchanged. Regenerate facts before rechecking a run.

`system/restraints/atoms` counts each atom once across active harmonic and
flat-bottom position restraints. Each group lists harmonic `force_constants`
and the flat-bottom parameters under `flat_bottom` (geometry code, signed
radius in nm and spring constant in kJ/mol/nm²).

The TPR's infinite reaction-field permittivity appears as the string
`"inf"`. The `system/bond_constraints` and `system/settles` flags identify
actual constraint records. Regenerate older facts for citation detection.

Write finite numeric range bounds in YAML, for example `1.0e-3` or
`0.001`. Quote text such as `"No"` that YAML can interpret as a boolean.
The first scheduled energy frame can follow the segment start.
For a logged extension, check the checkpoint step plus the additional
steps. The stored TPR duration remains the minimum required length.

Averages never equal the target exactly. Give such items a criterion,
`expected: {min: 309, max: 311}`, and have the user approve it.

For a single planar bilayer normal to z, the periodic mean of the lipid
centres estimates the midplane. Inspect `system/leaflets/unknown` whenever
head position conflicts with orientation or the head cannot be identified.
Inspect curved and multiple bilayers independently.

For run times, the fixed checks allow half a printed unit, 0.000005 ps for
the log and 0.0005 ps for `gmx check -e`. The identity includes ordered
atom names, types, residues, masses, charges, bonds and the LJ, angle
and proper and improper periodic torsion tables. It excludes box,
coordinates, bond force constants, restraint strengths and constraint
settings. Use the run directory checksums to detect topology file edits.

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
