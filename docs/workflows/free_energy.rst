Free-energy workflows
=====================

The ``md-fep`` skill is the full guide, including the checks and known traps:
``mdtbx skill md-fep``. This page summarizes the commands.

Standard FEP
------------

The standard GROMACS alchemical workflow has three stages:

1. ``setup_fep`` creates lambda directories, MDP files, TPR files, and a
   manifest.
2. ``run_fep`` runs all or selected lambda windows.
3. ``analyze_fep`` combines the generated derivative files with ``gmx bar``.

The input structure must already be equilibrated. The base MDP defines the
simulation protocol.

``run_fep --nsteps`` follows ``gmx mdrun`` semantics. For a checkpoint
continuation it specifies the additional number of steps in that invocation,
not the absolute final step number.

.. code-block:: console

   $ pixi run mdtbx setup_fep \
       -f prd.mdp \
       -p gmx.top \
       -c equilibrated.gro \
       --moltype LIG \
       -o fep
   $ pixi run mdtbx run_fep --path fep
   $ pixi run mdtbx analyze_fep --path fep -b 2000

Retain each window's GROMACS preprocessing log and ``*.run.json`` with
the manifest, TPR, checkpoint, EDR, logs and samples. Analysis and
continuation verify these records. Older runs without the required
checksums need their original release or a fresh calculation.

Use ``--no-grompp`` or ``--no-tpr`` only to inspect inputs. Repeat setup
with preprocessing in a new directory to run them. Restore missing restart
files before continuing. Use ``--no-continue`` only to replace every selected
window. Limit a fresh start to the affected windows and ABFE legs.

For replica-exchange calculations, ``optimize_fep_schedule`` reads the final
complete exchange-probability table and writes a damped schedule without
changing the existing setup. Pass the generated JSON to ``setup_fep
--schedule`` for the next iteration. Add ``--convergence-blocks N`` to
``analyze_fep`` to report equal-duration block and cumulative BAR estimates.

The default decoupling schedule removes electrostatics and then van der Waals
interactions. Use transformation mode only with a topology that already
contains valid A-state and B-state parameters. ``setup_fep`` writes GROMACS
soft-core defaults for every alchemical transformation, including dual-state
transformation mode.

FEP/REST
--------

``setup_fep_rest`` prepares a PLUMED FEP/REST Hamiltonian
replica-exchange calculation. It requires PLUMED ``partial_tempering``, a
PLUMED-patched ``gmx_mpi``, MPI, and a compatible dual-state topology.

.. code-block:: console

   $ pixi run mdtbx setup_fep_rest \
       -f run.mdp \
       -p hybrid.top \
       -c equilibrated.gro \
       --replicas 32 \
       --max-temperature 1200 \
       --hot-distance 0.4 \
       -o fep_rest
   $ pixi run mdtbx run_fep \
       --path fep_rest \
       --multidir \
       --replex 1000 \
       --ntomp 1
   $ pixi run mdtbx analyze_fep_rest --path fep_rest -b 2000

Use ``optimize_fep_schedule --path fep_rest`` followed by ``setup_fep_rest
--schedule optimized_schedule.json`` to reuse an optimized three-phase ladder.
The charge/vdW phase boundaries remain fixed. ``analyze_fep_rest`` accepts the
same ``--convergence-blocks`` option and reuses cached cross-Hamiltonian
energies for every estimate.

Keep the original ``plumed.dat`` with the manifest. FEP/REST checks its
contents before launching, resuming and analyzing runs. Older manifests
without a PLUMED checksum require their original release or a fresh run.
Energy reuse requires matching trajectory, TPR, engine, execution options
and energy checksums.

The physical temperature is taken from the MDP. Setup stops when a constrained
bond changes its length between the states, because the reruns of the analysis
would be refused; ``--unify-constraint-lengths`` keeps the state-A length.
Review the generated manifest and hot-region
selection before production. ``setup_fep_rest`` stages charge and van der
Waals changes separately and writes soft-core van der Waals settings with
``sc-coul = no``. For a transformation with substantially different endpoint
geometries, pass the equilibrated B endpoint through ``--b-structure`` and
``--b-checkpoint`` so each replica starts from its nearest endpoint. Cached
cross-Hamiltonian energies are regenerated automatically after a trajectory or
TPR update; use ``--force`` to regenerate them unconditionally. Temporary
trajectories produced by GROMACS reruns are removed after potential-energy
extraction.

Relative binding free energy
----------------------------

Prepare atom-order-preserving endpoint structures and GAFF2 topology files,
then build a PMX single-topology ligand with ``pmx_ligand_hybrid``. Replace
the physical ligand in the complex and solvent endpoint systems with that
hybrid by using ``assemble_hybrid_system``.

Pass ``--rbfe-leg complex`` and ``--rbfe-leg solvent`` to the corresponding
``setup_fep --mode transform`` or ``setup_fep_rest`` calls. Keep the PMX assembly
manifest with the topology or supply ``--ligand-a`` and ``--ligand-b`` explicitly.
Both results must describe the same ordered ligand pair.

Keep each leg's ``.json.verified`` file next to its JSON result and preserve
the relative path to the manifest. Combination verifies the result and
current window files. The legs must have distinct TPRs. Repeat a failed or
partial analysis before combining.

Equilibrate both end states with ``equilibrate_fep``. Use
``setup_fep_rest``, ``run_fep``, and ``analyze_fep_rest`` independently for
the complex and solvent legs. Finally, ``analyze_rbfe`` calculates

.. math::

   \Delta\Delta G_{bind} = \Delta G_{complex} - \Delta G_{solvent}

and compares the result with the value derived from two experimental
inhibition constants.

Absolute binding free energy
----------------------------

``setup_abfe`` creates a Boresch-restraint double-decoupling cycle from an
equilibrated receptor-ligand complex and an equilibrated solvated ligand.
Explicit one-based anchor atoms are recommended:

.. code-block:: console

   $ pixi run mdtbx setup_abfe \
       -f run.mdp \
       --complex-topology complex.top \
       --complex-structure complex_equilibrated.gro \
       --solvent-topology ligand_solvent.top \
       --solvent-structure ligand_solvent_equilibrated.gro \
       --moltype LIG \
       --anchors 125 128 131 4201 4204 4207 \
       --anchor-trajectory complex_equilibrated.xtc \
       -o abfe
   $ pixi run mdtbx run_abfe --path abfe --ntomp 1
   $ pixi run mdtbx analyze_abfe --path abfe -b 2000

GROMACS 2025.1 to 2026.3 give wrong energies when LJ-PME, the default of
``setup_abfe``, is combined with free energy, so mdtbx refuses GROMACS 2025 and
later in that case. Use GROMACS 2024 or earlier, or ``--dispersion correction``.

Keep the five leg manifests and ``abfe_manifest.json`` together. The cycle
checksum binds each leg to its role and the original restraint settings.

Inspect ``abfe_manifest.json`` before running production. Charged-ligand
finite-size corrections are not calculated automatically; supply externally
calculated corrections to ``analyze_abfe``.
When ``--anchor-trajectory`` is provided, explicit anchors are averaged over
the sampled frames; automatic anchors are ranked by restraint-weighted distance,
angle, and circular dihedral variance. Optimized schedules can be supplied per
ABFE leg. ``analyze_abfe --convergence-blocks N`` reports sign-adjusted
convergence estimates for each leg without constructing an aggregate time
series across legs.

Reproducibility
---------------

Keep the following with each calculation:

* the exact MDP and topology inputs;
* the generated JSON manifest;
* the ``mdtbx`` version and ``pixi.lock`` revision;
* scheduler, MPI, and thread settings;
* analysis begin time and any correction terms.
