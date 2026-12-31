System preparation
==================

``mdtbx skill md-setup`` is the full guide, with MDP templates and the choices to
make for proteins, ligands, modified residues, metals, and membranes. This page
summarizes the commands.

Protein and ligand preparation
------------------------------

Decide protonation states first, for example with ``pdb2pqr`` or ``reduce``. Then
add terminal caps:

.. code-block:: console

   $ pixi run mdtbx addace -s protein_h.pdb -o protein_ace
   $ pixi run mdtbx addnme -s protein_ace.pdb -o protein_capped

``mutate`` replaces one residue, and ``find_bond`` finds disulfide bonds and
prepares the matching tleap commands.

For a small molecule, ``gen_am1bcc`` creates GAFF2 parameters with AM1-BCC
charges, and ``gen_resp`` with RESP charges from Gaussian or PySCF.
``gen_modres_am1bcc`` and ``gen_modres_resp`` do the same for a modified residue.

Build a solvated system
-----------------------

``build_solution`` prepares a solvated all-atom system. Input structures must
already have the intended protonation, residue names, chain identifiers, and
ligand parameters:

.. code-block:: console

   $ pixi run mdtbx build_solution \
       --input protein_capped.pdb \
       --ligparam ligand.frcmod:ligand.lib \
       --boxsize 100 100 100 \
       --water-seed 42 \
       --outdir solution

Set ``--water-seed`` when reproducible Packmol water placement is required.

Place water molecules
---------------------

``place_solvent`` uses 3D-RISM solvent distributions. It requires compatible
Amber topology and coordinate files and can retain the generated
susceptibility file:

.. code-block:: console

   $ pixi run mdtbx place_solvent \
       -p leap.parm7 \
       -x leap.rst7 \
       --solvent-model cSPCE \
       --xvv-output cSPCE_300.xvv \
       -o placed_water.pdb

Supporting operations
---------------------

Use the remaining build commands for targeted transformations:

* ``gen_posres`` and ``gen_distres`` generate GROMACS inputs.
* ``amb2gro`` converts Amber files to GROMACS files.
* ``mv_crds_mol2`` replaces MOL2 coordinates while retaining reference data.
* ``gen_temperatures`` generates temperature ladders for replica exchange.

Run the system with the ``md-run`` skill, which contains a Slurm script for
minimization, equilibration, segmented production, and restarts.
