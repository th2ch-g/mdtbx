Getting started
===============

Requirements
------------

``mdtbx`` supports Linux x86-64, macOS on Apple silicon, and macOS on Intel.
Pixi selects a compatible Python version for each platform. Pixi installs most
Python packages and simulation tools from the lock file.

Some commands require software that is not supplied by the default
environment:

* Gaussian 16 for RESP charges with ``--qm gaussian``; ``--qm pyscf`` works
  without it.
* PLUMED and a PLUMED-patched GROMACS MPI build for FEP/REST.
* Scheduler commands such as ``srun`` when running on a cluster.

The relevant command reference and workflow page states when an external tool
is required.

Install with Pixi
-----------------

Clone the repository, install the locked environment, and configure the PyMOL
plugin path:

.. code-block:: console

   $ git clone https://github.com/th2ch-g/mdtbx.git
   $ cd mdtbx
   $ pixi install
   $ pixi run pymolrc

Run commands through Pixi:

.. code-block:: console

   $ pixi run mdtbx --help
   $ pixi run mdtbx --version
   $ pixi run mdtbx build_solution --help

Pixi runs gmx_MMPBSA in the separate ``mmpbsa`` environment to support its
Python and NumPy requirements. Use ``pixi run gmx_MMPBSA --version`` or
``mdtbx cmd gmx_MMPBSA --version`` from a checkout. To run its Python API,
use ``pixi run -e mmpbsa python``. For MPI, select that environment
explicitly with ``pixi run -e mmpbsa mpirun -np N gmx_MMPBSA ...``.

Set ``PIXI_FROZEN=false`` only when intentionally updating the environment.
Normal reproducible installation should use the committed ``pixi.lock``.

Use Docker
----------

Build the local image:

.. code-block:: console

   $ docker build -t mdtbx .

Run ``mdtbx`` or an installed tool in the container:

.. code-block:: console

   $ docker run --rm -it -v "$PWD:/work" -w /work mdtbx mdtbx --help
   $ docker run --rm -it -v "$PWD:/work" -w /work mdtbx gmx --version

Mount the working directory explicitly so that input and output files persist
after the container exits.

Understand the CLI
------------------

Commands are grouped by purpose in the :doc:`reference/index`. Use ``--help``
at both levels:

.. code-block:: console

   $ pixi run mdtbx --help
   $ pixi run mdtbx build_solution --help

Most structure and trajectory commands accept explicit input and output paths.
Run commands from a dedicated calculation directory so generated files do not
mix with source files or other studies.

Results are written to the files named by the options. Add ``--json`` before the
command to receive the output paths, units, and warnings as JSON, and
``--debug`` to see a traceback. The exit code is 0 for success, 2 for invalid
input, 3 for a failed external program, and 1 for an unexpected error.

Work with a coding agent
------------------------

The skills shipped with ``mdtbx`` guide an agent through a whole study:

.. code-block:: console

   $ pixi run mdtbx skill
   $ pixi run mdtbx skill md-setup
   $ pixi run mdtbx skill install

``skill install`` links them for Claude Code and Codex, so that they are
available in every calculation directory. Start with ``md-plan``.
