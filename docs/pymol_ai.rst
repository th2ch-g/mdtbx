PyMOL AI assistant
===================

After running ``pixi run pymolrc``, the PyMOL plugin exposes ``claude`` and
``codex`` commands. Each command captures a temporary screenshot and compact
scene metadata, requests PyMOL code, validates it, and applies it to the live
session.

.. code-block:: text

   PyMOL> claude color the ligand red
   PyMOL> codex show it as sticks and zoom to it
   PyMOL> ai_status
   PyMOL> ai_history
   PyMOL> ai_clear

Conversation behavior
---------------------

Completed turns are stored only in process memory. Claude and Codex share the
same history, so a request sent to one backend can refer to a result produced
by the other. The history is limited to 10 turns and 24 KiB and disappears when
PyMOL exits. Screenshots and scene metadata are not retained in history.

All requests use one worker queue and execute in submission order. The default
is asynchronous. Pass ``0`` as the second PyMOL argument to wait synchronously:

.. code-block:: text

   PyMOL> claude color chain A blue, 0

``ai_status`` shows queued, running, retrying, executing, completed, and failed
jobs. ``ai_history`` prints retained completed turns; an integer argument limits
the output. ``ai_clear`` clears conversation history without changing the
scene or deleting job status.

Safety boundary
---------------

Generated code is still auto-applied, but only commands on an explicit list
run: display, selection, measurement, simple editing, and the plugin's own
styles and selectors. PyMOL's command parser, which falls back to Python, is
not used. Generated Python is limited to plain control flow and ``cmd.*``
calls. Expressions for ``alter``, ``iterate``, and ``label`` may only do
arithmetic and assignments on atom properties. Session files cannot be loaded,
and ``save`` and ``png`` refuse to overwrite a file. A failed generated
response is returned to the backend for correction, up to the configured
attempt limit.

Claude runs without tools or interactive permission prompts. Codex runs with
an ephemeral session, a read-only sandbox, and approvals disabled. These
controls constrain the AI CLI; they do not replace review of the resulting
live molecular visualization.
