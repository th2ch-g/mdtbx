Trajectory and collective-variable analysis
===========================================

``mdtbx skill md-analyze`` is the full guide. Distances, RMSD, contacts, and
similar observables are calculated with GROMACS, MDTraj, or MDAnalysis, which
are part of the environment; the skill explains periodic boundaries, fitting,
units, and convergence.

For checked analyses of simulated data, verify the parent runs first.
Record each transformation with ``mdtbx cmd --record-analysis history.json``
or ``mdtbx pacs_trjcat --record-analysis history.json``. Supply
``--history history.json`` to ``facts.py`` with the final TPR and trajectory.
See ``mdtbx skill md-analyze`` for the complete sequence.

Specify ``--phase`` when checking external runs. Recorded ``trjcat`` joins
check input and output frame times, allowing a single shared boundary
frame. Use ``-settime`` for segments whose clocks restart. Apply time
filters later with ``trjconv``.

Give one exact group name or number per prompt. Recreate older transformations
without verified selections. The output trajectory and its TPR must use the
same atom order. Regenerate trajectory facts to check for both short and long
sampling intervals.

.. code-block:: console

   $ pixi run mdtbx cmd gmx trjconv -s prd1.tpr -f prd.xtc -pbc mol -center -o whole.xtc
   $ pixi run mdtbx cmd python analysis.py

Commands
--------

* ``pca`` performs principal-component analysis with GROMACS or MDTraj.
* ``pacs_trjcat`` joins the cycles of a PaCS-MD trial.
* ``opt_perf`` compares ``mdrun`` settings with Optuna. The result depends on the
  GROMACS build, hardware, and MPI layout, so repeat it on the target machine.

Kinetics and enhanced sampling
------------------------------

``mdtbx skill md-msm`` covers tICA, clustering, and Markov state models with
deeptime. ``mdtbx skill md-enhanced`` covers replica exchange, umbrella sampling,
and AWH, and contains a script that calculates a profile with MBAR.
