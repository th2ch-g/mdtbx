mdtbx
=====

``mdtbx`` is a command-line toolbox for molecular dynamics workflows. It
combines small, focused commands for system preparation, simulation support,
trajectory processing, collective-variable analysis, and free-energy
calculations.

The project works with established molecular-simulation tools rather than
replacing them. Common integrations include GROMACS, AMBER Tools, PyMOL,
Open Babel, Gaussian, and PLUMED.

Start here
----------

* :doc:`getting_started` explains installation and the command-line model.
* :doc:`workflows/system_building` covers common system-preparation steps.
* :doc:`workflows/trajectory_analysis` shows trajectory and CV pipelines.
* :doc:`workflows/free_energy` covers FEP, FEP/REST, and ABFE.
* :doc:`reference/index` lists every available command and option.

Design principle
----------------

Skills describe how a study is done; commands do the parts where a mistake is
easy and hard to notice. A coding agent reads the skills, combines the commands
with GROMACS and the Python libraries of the environment, and compares every
result with the approved conditions:

.. code-block:: console

   $ pixi run mdtbx skill
   $ pixi run mdtbx build_solution --input protein.pdb --outdir solution
   $ pixi run mdtbx amb2gro -p solution/leap.parm7 -x solution/leap.rst7 -o run

.. toctree::
   :maxdepth: 2
   :hidden:

   getting_started
   workflows/system_building
   workflows/trajectory_analysis
   workflows/free_energy
   pymol_ai
   pymol_cuemol
   pymol_molstar
   pymol_chimerax
   pymol_blender
   troubleshooting
   reference/index
   development
   documentation
