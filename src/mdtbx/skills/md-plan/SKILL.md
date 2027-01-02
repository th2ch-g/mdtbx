---
name: md-plan
description: Agree on the conditions and analysis of a molecular dynamics calculation with the user before anything is built, and record them in protocol.yaml. Use at the start of any new MD, membrane, ligand, free-energy, or enhanced-sampling calculation, and whenever an approved condition has to change.
---

# Plan an MD calculation

Produce `protocol.yaml` in the calculation directory and obtain the user's
approval. Build nothing before that.

`SKILL` below is the directory of the named skill (`mdtbx skill md-check --path`).

## Steps

1. Establish the question the calculation must answer, then what will be
   measured, and only then the system and run length that can measure it.
2. Inspect the supplied files yourself: chains, missing residues, ligands,
   metals, unusual residues, resolution, oligomeric state. Do not ask what the
   files already say.
3. Go through `references/decisions.md`. Ask the user about choices that change
   the result; propose a value and its reason for the rest.
4. Copy `assets/protocol.yaml` and fill it in. Give each item
   - `expected`: the value that must be found in the finished system or run.
     Convert ratios and concentrations into integer counts.
   - `source`: `user`, `default` (mdtbx template), or `agent` (your choice).
   - For a `run` item, set `phase` to `minimization`, `equilibration`, or
     `production` when the target applies only to that phase. Unscoped items
     are checked in every phase, including minimization.
   - `check`: `{code: PATH}` when md-check can read it, `{agent: METHOD}` when
     you will measure it, or `user` for a judgement only the user can make.
5. Add checks specific to this system from `SKILL(md-check)/references/facts.md`.
6. Show the user every item, `agent` and `default` choices first, and the
   estimated cost.
7. After an explicit yes, record it:

   ```bash
   mdtbx cmd python SKILL(md-check)/scripts/check.py approve protocol.yaml
   ```

## Changing an approved protocol

Never edit an approved value quietly; `check.py run` refuses a protocol that
differs from its approval. State the old value, the new value, and the reason,
wait for the answer, edit, and approve again. Earlier approvals stay in
`protocol.record.json`. Recheck changed items after approval. Previous
evidence and decisions for them are kept only in the approval history.

## Tools, in order of preference

1. An `mdtbx` command named in a skill.
2. A tool or library in the mdtbx environment (GROMACS, AmberTools, MDTraj,
   MDAnalysis, pymbar, deeptime), run through `mdtbx cmd`.
3. Your own code, only when neither can do it. Save it in the calculation
   directory and note why. Never reimplement distances, RMSD, or free-energy
   estimators.

Do not install packages without approval.

Next: `md-setup`.
