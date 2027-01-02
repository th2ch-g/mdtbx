---
name: md-analyze
description: Process MD trajectories and compute observables such as RMSD, RMSF, distances, contacts, densities, and PCA with correct periodic-boundary handling, fitting, and convergence checks. Use for any analysis or plotting of a finished or running simulation.
---

# Analyse trajectories

Use the observables, selections, and reference agreed in `protocol.yaml`. An
additional analysis is welcome but must be labelled as such.

## Prepare the trajectory

Check every parent run first when the protocol includes setup or run
items. Keep the same history file for all transformations of one analysis.
Use new output files, pipe the selections, and use the same group name and
index for both the final trajectory and reduced TPR. Keep the original
segments and the history for verification. For an unchanged TPR and
trajectory, omit the history.

Use one full-system output for recorded `trjcat` calls. Apply selections
later with `trjconv`. For external transformations such as demultiplexing,
use an analysis-only protocol and report the unverified parentage.

1. Join segments. `trjcat` replaces overlapping times, so segments whose clocks
   all start at zero silently overwrite each other. `run_slurm.sh` continues the
   clock; for other runs, read the first and last time of every file and use
   `-settime` when they restart:

   ```bash
   mdtbx cmd --record-analysis history.json gmx trjcat -f prd1.xtc prd2.xtc -o joined.xtc
   ```

   The joined duration must equal the sum of the segments. Check
   `trajectory/first_ps` and set `trajectory/last_ps` to the starting
   time plus that duration.
   Recorded joins verify the complete sequence of frame times. Only one
   shared boundary frame is allowed. For `-settime`, pipe one answer per
   segment. For example, `printf '0\nc\n'` starts the second segment at
   the end of the first. Apply time filters afterwards with `trjconv`.
   Recreate earlier joins that lack the frame-time check.

   PaCS-MD cycles restart their clocks. Use
   `mdtbx pacs_trjcat --record-analysis history.json` with a verified
   reference TPR and checked source trajectories.

2. Make molecules whole, then centre, then fit. The order matters:

   ```bash
   echo System | mdtbx cmd --record-analysis history.json gmx trjconv -s prd1.tpr -f joined.xtc -o whole.xtc -pbc whole
   printf 'Protein\nSystem\n' | mdtbx cmd --record-analysis history.json gmx trjconv -s prd1.tpr -f whole.xtc \
       -o centred.xtc -center -pbc mol -ur compact
   printf 'Backbone\nProtein\n' | mdtbx cmd --record-analysis history.json gmx trjconv -s prd1.tpr -f centred.xtc \
       -o fitted.xtc -fit rot+trans
   ```

   The groups are read from standard input in the order: centre or fit, then
   output. Add `-n index.ndx` for groups of your own.
   Use one exact group name or number per prompt. A clustering group comes
   before the output group with `-pbc cluster`. Remove unused answers when
   changing options. Recording checks the GROMACS selections and preserves
   the order of the output atoms. Recreate older transformations without
   verified selections before using them as evidence.

   A complex can still be split between images; put all its chains in the
   centring group or use `-pbc cluster`, and look at the result.
   Never fit before computing diffusion, densities, or box properties.

3. Write a matching topology with the same output group and compare atom
   counts, names, and order:

   ```bash
   echo Protein | mdtbx cmd --record-analysis history.json gmx convert-tpr -s prd1.tpr -o fitted.tpr
   mdtbx cmd gmx editconf -f fitted.tpr -o fitted.gro
   ```

   Use `fitted.tpr` for `md-check --stage analysis` and `fitted.gro` for
   MDTraj. For MDTraj PCA, `-sct` and `-scr` must select the same ordered
   atom and residue names. Check chain and residue correspondence yourself
   when numbering differs. Fit selections must have matching atom names
   in order. With `--gmx`, omit `-r`, `-scr` and `-sfr` and pass GROMACS
   exact group names or numbers to `-sct` and `-sft`. For example, for MDTraj
   with the fitted TPR coordinates as reference, run

   ```bash
   mdtbx pca -p fitted.gro -r fitted.gro -t fitted.xtc \
       -sct protein -scr protein -sft backbone -n 3 -o pca.npy
   ```

## Compute

Use MDTraj, MDAnalysis, or a `gmx` tool; see `references/observables.md` for the
pitfalls of each quantity. PCA: `mdtbx pca`.

Report units with every number. MDTraj uses nm and ps, MDAnalysis Å and ps.

## Convergence

- Discard equilibration by a stated criterion, not by appearance.
- Give an uncertainty from independent replicas, or from block averages longer
  than the autocorrelation time. Frames are not independent samples.
- Compare halves of the trajectory and replicas with each other.
- If it has not converged, say so. A plateau in RMSD is not proof.

## Output

Save the numbers (`.npy` or `.csv`), the script, and the figure together.
Label axes with units, show uncertainty, and plot replicas separately before
averaging. Record the frames, stride, selection, and reference used.

Finish with `md-check`, then `md-cite`.
