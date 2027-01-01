---
name: md-check
description: Verify that an MD system, run, or analysis matches the approved protocol by reading the actual values (atom and lipid counts, ions, net charge, restraints, run parameters, trajectory continuity) from the output files. Use after every setup, run, and analysis stage, when inspecting an unfamiliar TPR or trajectory, and before reporting results.
---

# Check what was actually made

Requested and actual values are different things. Read the actual ones with
the scripts; never pass an item by eye or mental arithmetic.

Run the scripts with `mdtbx cmd python SKILL/scripts/NAME.py`, where `SKILL` is
this directory (`mdtbx skill md-check --path`).

## Steps

1. Extract facts for the stage:

   ```bash
   # setup: the TPR of the first restrained stage and its grompp output
   facts.py -s eq1.tpr --grompp-log eq1.grompp.log -o facts-setup.json
   # run: each finished stage
   facts.py -s prd1.tpr -g prd1.log --mdrun-log prd1.mdrun.log -e prd1.edr -o facts-prd1.json
   # analysis: the trajectory that was analysed
   facts.py -s fitted.tpr -f fitted.xtc -o facts-analysis.json
   ```

   The TPR and the trajectory must contain the same atoms; for a reduced
   trajectory use the reduced TPR written in `md-analyze`.
   Check the exit status of `grompp` first. Use the TPR and complete combined
   log from that invocation. If the captured mdrun output is unavailable,
   omit `--mdrun-log` and report that stderr was not checked.

   The `system` and `mdp` facts describe the TPR. For anything not covered,
   see `references/facts.md`.

2. Measure every `agent` item and record the evidence:

   ```bash
   check.py evidence protocol.yaml ID --actual VALUE --command "..." --file OUTPUT
   ```

   For run items, add the same `--facts` and `--phase` to `evidence`
   and `decide` as to `run`. A measurement or decision for one segment
   does not transfer to another. Re-record run evidence from older records.

3. Compare:

   ```bash
   check.py run protocol.yaml --stage setup --facts facts-setup.json -o check-setup.json
   check.py run protocol.yaml --stage run --phase production --facts facts-prd1.json
   ```

   For `mini` use `--phase minimization`, for `eq1` through `eq6` use
   `--phase equilibration`, and for each production segment use
   `--phase production`. Fixed checks run in every phase.

## When it stops

`check.py run` exits non-zero for unresolved differences and unverified
items. Integer counts are exact. Real values are compared at the printed
precision of `gmx dump` (relative tolerance 1e-5). When a check stops

1. find out why (rounding to whole molecules, lipids removed near rings, a
   wrong selection, a failed stage),
2. show the user the expected value, the actual value, the cause, and the
   choices: accept it, rebuild, or change the protocol,
3. wait for the answer. If the user accepts, record their reason:

   ```bash
   check.py decide protocol.yaml ID --actual VALUE --reason "..."
   ```

   A decision covers only that exact actual value. `fixed/` checks also need
   `--expected`. Missing values must be measured before a decision can apply.

Never call `approve` or `decide` on your own judgement, and never pass
`-maxwarn` to silence `grompp`: report the warning.

## A run without a protocol

For an existing or unfamiliar run, extract the facts and report them as they
are. Nothing was requested, so there is no verdict. Propose a protocol for the
analysis if the user wants the result verified.

## Fixed checks

Always applied, whether or not the protocol lists them: zero net charge, no
`grompp` warnings or errors, every lipid assigned to a leaflet; finished
`mdrun`, finite forces, no LINCS warnings, last step reached or minimization
converged; no gaps or repeated frames in the analysed trajectory.

## Reporting

Start the final report with the differences, the values you chose yourself,
and what remains unverified. Label each item as checked by code, checked by
agent, decided by the user, or unverified.
