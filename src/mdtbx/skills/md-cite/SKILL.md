---
name: md-cite
description: Determine which papers an MD calculation must cite from its run files, force fields, tools, and analysis libraries, and write CITATIONS.md and citations.bib. Use when a calculation or analysis is finished, or when the user asks what to cite.
---

# Collect citations

1. Run, with every tpr type, log, and input that was used:

   ```bash
   mdtbx cmd python SKILL/scripts/cite.py \
       --facts facts-*.json --log *.log \
       --input amber/tleap.in plumed.dat \
       --record protocol.record.json \
       --used build_solution amb2gro gen_resp pyscf mdtraj -o .
   ```

   `--facts` files come from `md-check`. `--used` takes the mdtbx commands and
   the libraries that contributed to a result, from your own command history.
   Commands with no separate citation, such as `gen_posres` and `pca`, can
   stay in the list. Include the actual estimator. The FEP and ABFE analysis
   commands use BAR. For MBAR profiles list `mbar`. Combining results with
   `analyze_rbfe` alone does not identify a free-energy estimator.

   Supply the actual tleap input for each system. The script matches
   phosphorylated residues and monovalent ions to the parameter sources.
   For GAFF2, include the charge command in `--used` and retain the
   `loadamberparams` and `loadoff` or `loadmol2` lines. When library and
   parameter filenames differ, also pass the Amber library to `--input`
   so the residue name can be read from its entries. Confirm any custom
   parameters or overrides against the LEaP log.

2. Resolve everything under **To confirm** in `CITATIONS.md`. The script exits
   non-zero while any remains. Common cases: a force field the inputs do not
   name, structures from a prediction server, a starting PDB entry.
   For GROMACS references without DOIs the script looks for a unique
   matching title and year. Check unresolved entries against the log.
3. For a missing paper, find its DOI, fetch the BibTeX from
   `https://doi.org/DOI` with `Accept: application/x-bibtex`, and check title and
   authors. Never write a reference from memory.
4. Give the user the list, the evidence for each entry, and software versions
   as read from the logs. Include Gaussian logs when citing Gaussian 16.
   The script puts the detected revision in the generated BibTeX. Resolve
   mixed revisions separately and check the software citation before use.

`methods.yaml` maps methods to keys of `reference.bib`; add new methods there.
