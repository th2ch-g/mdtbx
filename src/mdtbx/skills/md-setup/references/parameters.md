# Ligands and modified residues

## Small molecule

Start from a mol2 or mol with explicit hydrogens and correct bond orders.
Confirm the net charge with the user.

| charges           | command                                                | cost                          |
| ----------------- | ------------------------------------------------------ | ----------------------------- |
| AM1-BCC           | `mdtbx gen_am1bcc -s lig.mol2 -r LIG -c 0 -o ligparam` | minutes                       |
| RESP, Gaussian 16 | `mdtbx gen_resp -s lig.mol2 -r LIG -c 0`               | compute node, `g16` on `PATH` |
| RESP, PySCF       | `mdtbx gen_resp -s lig.mol2 -r LIG -c 0 --qm pyscf`    | compute node, no licence      |

Both RESP routes use HF/6-31G\* and the same fit; for ethanol the charges
differed by at most 0.018 e. Do not mix them within one series of ligands.

Check that the charges sum to the net charge, that equivalent atoms agree, and
that the frcmod has no `ATTN` line. A missing parameter needs a decision.

The residue name must match the PDB and must not collide with an Amber residue
or ion (`CL`, `NA`, `CA`).

## Modified amino acid

Cap the residue as ACE-X-NME in the mol2, then

```bash
mdtbx gen_modres_resp -s XXX.mol2 -r XXX -c 0 --sepbond1 N1 C2 --sepbond2 C7 N2
```

(`gen_modres_am1bcc` takes `--headname`, `--tailname`, `--mainchain`, and
`--omitname` instead.) Each `--sepbond` names the residue atom and
the cap atom of a peptide bond. The second frcmod holds only the GAFF2 terms that
parm10 lacks. `missing_parameters` in the result lists terms found in neither;
stop and ask the user when it is not empty. `default_parameters` lists
terms filled with a generic default; report them. Load the prep and both frcmod files,
build `sequence { ACE ALA XXX ALA NME }`, and confirm an integer charge and both
peptide bonds before using it.

## Glycans

GLYCAM_06j-1 is loaded by the default tleap template. Residues must carry
GLYCAM names, and glycosidic and protein–glycan bonds need explicit `bond`
commands.

## Metals and covalent ligands

No default exists. Agree with the user on a bonded or nonbonded model and its
source.
