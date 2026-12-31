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
   facts.py -s prd1.tpr -g prd1.log -e prd1.edr -o facts-prd1.json
   # analysis: the trajectory that was analysed
   facts.py -s prd1.tpr -f fitted.xtc -o facts-analysis.json
   ```

   The TPR and the trajectory must contain the same atoms; for a reduced
   trajectory use the reduced TPR written in `md-analyze`.

   The `system` and `mdp` facts describe the TPR. For anything not covered,
   see `references/facts.md`.

2. Measure every `agent` item and record the evidence:

   ```bash
   check.py evidence protocol.yaml ID --actual VALUE --command "..." --file OUTPUT
   ```

3. Compare:

   ```bash
   check.py run protocol.yaml --stage setup --facts facts-setup.json -o check-setup.json
   ```

## When it stops

`check.py run` exits non-zero for any difference, however small, and for any
item that could not be verified. There is no tolerance to adjust. Then

1. find out why (rounding to whole molecules, lipids removed near rings, a
   wrong selection, a failed stage),
2. show the user the expected value, the actual value, the cause, and the
   choices: accept it, rebuild, or change the protocol,
3. wait for the answer. If the user accepts, record their reason:

   ```bash
   check.py decide protocol.yaml ID --actual VALUE --reason "..."
   ```

   A decision covers only that exact actual value. `fixed/` checks also need
   `--expected`.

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
