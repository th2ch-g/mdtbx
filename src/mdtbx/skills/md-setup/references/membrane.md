# Membrane systems

The input PDB must already be protonated, named, and oriented with the membrane
normal along z.

```bash
mdtbx cmd packmol-memgen --pdb system.pdb --preoriented \
    --lipids POPC:CHL1 --ratio 4:1 --salt --salt_c Na+ --salt_a Cl- --saltcon 0.15 \
    --dims 120 120 200 --ffwat tip3p --ffprot ff14SB --fflip lipid21 \
    --keepligs --notprotonate --movebadrandom --short_penalty --nloop 40 --parametrize
```

- `mdtbx cmd` runs the installed Packmol-Memgen unchanged, then checks
  its logs for incomplete packing and failed lipid piercing checks.
  These diagnostics return exit 3 even if Packmol-Memgen returned zero.
  When an existing packed PDB is reused, the previous packing log is
  checked again. Keep the matching log with the PDB. If the log is
  missing, verify the packing separately before proceeding.
  Read the logs for other packing and postprocessing failures.
  Inspect `packmol.log` for `ENDED WITHOUT PERFECT PACKING`. This means the
  packing targets were missed. Inspect the reported violations and the
  shortest contacts across periodic boundaries before accepting a structure.
  Inspect sterol clashes and lipid penetration through rings. Stop on
  `Lipid piercing finder failed` or `Lipid piercing removal failed`.
  Compare the packed sterol names with those checked by the installed
  version. In 2026.3.25, a CHL1 request can produce CHL residues that
  the ring check misses. If names differ, report the check as unverified
  and inspect the structure independently before proceeding.
  For systems above 99,999 atoms, verify PDB serials and column alignment.
- Drop `--preoriented` only to let MEMEMBED orient the protein, then inspect it.
- Ligand: add `--gaff2 --ligand_param LIG.frcmod:LIG.lib`. Extra bonds or a
  leaprc: `--leapline "..."`. Glycans: `--leapline "source leaprc.GLYCAM_06j-1"`.
- Different leaflets: separate them with `//` in `--lipids` and `--ratio`.
- Use the `bilayer_*_lipid.top` and matching `.crd`; there must be exactly one
  pair, possibly named `_noclash`.

Removal of whole lipids can change the ratio. Check both leaflet counts with
`md-check`. Inspect any ambiguous lipid in the coordinates and compare with
the packing log before accepting the composition.

Then convert with `amb2gro` (ParmEd; ACPYPE topologies have failed with several
restraint blocks) and write two restraint sets:

```bash
mdtbx gen_posres -p run/gmx.top -s "protein and backbone" -o run/posres
mdtbx gen_posres -p run/gmx.top -s "resname PA or resname PC or resname OL or resname CHL" -o run/posres_lipid
```

The macros `POSRES_FC` and `POSRES_LIPID_FC` come from the mdp files in
`mdp/membrane`. Lipid force constants fall 100, 40, 40, 20, 4, 0
kJ mol⁻¹ nm⁻² over the six stages; those of the protein are in the files.
Adapt the lipid selection to the residues actually present.

The membrane template uses `constraints = none` for minimization only.
Keep the position restraints. Stop on any LINCS warning and inspect the
reported atoms and the packing before retrying.

Packmol packing is looser than CHARMM-GUI's: expect the box to shrink, and
extend equilibration until area per lipid is stable.
