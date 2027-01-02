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
   facts.py -s prd1.tpr -g prd1.log --mdrun-log prd1.mdrun.log \
       --grompp-log prd1.grompp.log -e prd1.edr -o facts-prd1.json
   # analysis: the trajectory that was analysed
   facts.py -s fitted.tpr -f fitted.xtc --history history.json -o facts-analysis.json
   ```

   The TPR and the trajectory must contain the same atoms; for a reduced
   trajectory use the reduced TPR written in `md-analyze`.
   For protocols covering setup or runs, check each source segment with
   `--stage run` before analysis. The runner records trajectory hashes.
   For other engines also give the original trajectory to `facts.py -f`
   with the run log. Use `--phase production` for production data.
   An analysis of unchanged files can omit `--history`. For a derived
   trajectory, pass the history from `md-analyze`. Use
   `--analysis-phase equilibration` when inspecting equilibration data.
   An analysis-only protocol checks the files as supplied and cannot
   establish their parent runs.
   Check the exit status of `grompp` first. Use the TPR and complete combined
   log from that invocation. The log must identify grompp and show completion.
   A banner from another GROMACS tool cannot establish preprocessing.
   If the captured mdrun output is unavailable,
   omit `--mdrun-log` and report that stderr was not checked.
   Keep the runner's prepared and output checksum files next to the TPR.
   When given a runner TPR and log, the script also reads the matching
   preprocessing and captured mdrun logs. Missing or mismatched records
   stop verification. A setup check in a runner directory checks the TPR
   and supplied preprocessing log against the preparation record.
   Without runner records,
   matching parameters and times alone cannot prove file identity.

   The `system` and `mdp` facts describe the TPR. For anything not covered,
   see `references/facts.md`. Use `log/time_ns` for the actual duration
   including any extension. `-b` must leave energy samples. Inspect missing
   energy terms and any unavailable uncertainty before reporting a value.

2. Measure every `agent` item and record the evidence:

   ```bash
   check.py evidence protocol.yaml ID --facts facts-setup.json --actual VALUE --command "..." --file OUTPUT
   ```

   Always pass the same `--facts` to `evidence`, `decide` and `run`.
   For run items also pass the same `--phase`. Each record applies only
   to that stage and its exact facts. Regenerate facts and recheck older
   evidence before using it with the new file fingerprints.

3. Compare:

   ```bash
   check.py run protocol.yaml --stage setup --facts facts-setup.json -o check-setup.json
   check.py run protocol.yaml --stage run --phase production --facts facts-prd1.json
   check.py run protocol.yaml --stage analysis --facts facts-analysis.json
   ```

   For `mini` use `--phase minimization`, for `eq1` through `eq6` use
   `--phase equilibration`, and for each production segment use
   `--phase production`. Fixed checks run in every phase.
   An external run with a TPR always needs an explicit phase, even if
   the protocol has no phase-specific items. Recheck older external runs
   with their actual phase before using them as analysis parents.
   If the protocol has setup items, pass setup first. A successful setup
   records the system identity and source fingerprints. Each run must match
   a verified system. A failed setup check revokes that system's previous
   pass. Repeat setup verification after reapproval or a change
   to setup evidence. Keep the source files available.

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
   check.py decide protocol.yaml ID --facts facts-setup.json --actual VALUE --reason "..."
   ```

   A decision covers only that exact actual value. `fixed/` checks also need
   `--expected`. Missing values must be measured before a decision can apply.
   A user judgement must match its approved target. Resolve file or system
   identity failures by supplying the correct files and repeating checks.

Never call `approve` or `decide` on your own judgement, and never pass
`-maxwarn` to silence `grompp`: report the warning.

## A run without a protocol

For an existing or unfamiliar run, extract the facts and report them as they
are. Nothing was requested, so there is no verdict. Propose a protocol for the
analysis if the user wants the result verified.

## Fixed checks

Setup checks charge, lipid assignments and preprocessing diagnostics.
Run checks include supplied preprocessing logs, completion, finite forces,
LINCS warnings and minimization convergence or the final dynamics step and
time. The TPR is compared with logged parameters and the full supplied
energy time range, even when averages use `-b`. Analysis checks trajectory
gaps, short intervals and repeated or backward frames. Regenerate trajectory
facts that predate the short-interval check. Check each uniform segment
separately if the sampling rate changes.

## Reporting

Start the final report with the differences, the values you chose yourself,
and what remains unverified. Label each item as checked by code, checked by
agent, decided by the user, or unverified.
