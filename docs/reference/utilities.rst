Utility commands
================

cmd
---

.. autoprogram:: mdtbx.cli:create_parser()
   :prog: mdtbx
   :start_command: cmd
   :groups:

partial_tempering
-----------------

.. autoprogram:: mdtbx.cli:create_parser()
   :prog: mdtbx
   :start_command: partial_tempering
   :groups:

run_abfe
--------

.. autoprogram:: mdtbx.cli:create_parser()
   :prog: mdtbx
   :start_command: run_abfe
   :groups:

run_fep
-------

.. autoprogram:: mdtbx.cli:create_parser()
   :prog: mdtbx
   :start_command: run_fep
   :groups:

equilibrate_fep
---------------

.. autoprogram:: mdtbx.cli:create_parser()
   :prog: mdtbx
   :start_command: equilibrate_fep
   :groups:

skill
-----

List the skills for coding agents, print one, or link them where Claude Code and
Codex look for them.

.. code-block:: console

   $ pixi run mdtbx skill
   $ pixi run mdtbx skill md-setup
   $ pixi run mdtbx skill install

.. autoprogram:: mdtbx.cli:create_parser()
   :prog: mdtbx
   :start_command: skill
   :groups:
