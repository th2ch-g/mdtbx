# Observables

Load only the needed atoms: `md.load(xtc, top=top, atom_indices=...)` or
`md.iterload`.

| quantity                          | tool                                                                  | watch for                                                                                      |
| --------------------------------- | --------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------- |
| RMSD                              | `md.rmsd` after `superpose`, or `md.rmsd` alone (fits the same atoms) | to fit on one group and measure another, superpose first, then compute it without a second fit |
| RMSF                              | `md.rmsf(traj, None, ...)` after superposing                          | the trajectory must be fitted; unfitted values contain tumbling. Fit to the average structure  |
| Atom distance                     | `md.compute_distances`                                                | periodic by default; needs whole molecules for long vectors                                    |
| Minimum or contact distance       | `md.compute_contacts`                                                 | returns nm; state scheme and cutoff                                                            |
| Centre-of-mass distance or vector | `md.compute_center_of_mass`                                           | difference is not minimum-imaged; keep both groups in one image                                |
| Dihedrals                         | `md.compute_dihedrals`                                                | radians and periodic: use circular statistics                                                  |
| Hydrogen bonds                    | `md.baker_hubbard`, `gmx hbond`                                       | criteria differ between tools                                                                  |
| Density map                       | `gmx spatial`, MDAnalysis `DensityAnalysis`                           | fit on the reference first; normalisation                                                      |
| Area per lipid, thickness         | MDAnalysis or `gmx density`                                           | per leaflet; count the lipids actually present                                                 |
| Secondary structure               | `md.compute_dssp`                                                     | chain breaks                                                                                   |
| PCA                               | `mdtbx pca`                                                           | same fit group for all systems compared; project onto one common basis                         |
| Average structure                 | mean of fitted coordinates                                            | not physical: use the frame closest to it                                                      |

For two states or systems, use identical selections, reference, and discarded
time, and compare the difference with the spread between replicas.
