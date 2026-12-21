GUI process lifecycle
=====================

Purpose
-------

The GUI runtime launches workflow commands and detached background-task hosts.
Both must isolate their process trees so cancellation or a stop request does not
leave solver, mesher, or helper processes running after the owning task ends.

Shared process-control boundary
-------------------------------

``tools.oneflow_gui.process_control`` owns platform-specific process creation
and process-tree termination. Callers must not duplicate platform branches or
invoke taskkill, killpg, or direct process-kill fallbacks themselves.

``process_group_options()`` provides the Popen options. Windows always creates
a new process group. ``detached=True`` additionally uses DETACHED_PROCESS for
a host launched independently of the GUI. ``no_console=True`` additionally
uses CREATE_NO_WINDOW for a child command. POSIX uses
``start_new_session=True`` in either mode.

Both streaming execution and the background-task host attempt to attach a Windows Job Object and retain a structured result describing whether ownership was established. A successful attachment enables kill-on-close handling for remaining descendants. A failed attachment is recorded with its failing stage, Win32 error code when available, and temporary-handle close outcome; it does not imply descendant ownership. Without an attached Job Object, Windows termination is limited to the direct child and cleanup remains incomplete. POSIX uses the isolated process group created for the child. Platforms where neither mechanism is available are reported as direct-child-only.

Ownership
---------

* ``workflow_process.py`` owns output streaming and workflow result
  classification; it delegates spawn options, Job Object lifetime, and
  cancellation to ``process_control.py``.
* ``background_task_manager.py`` owns detached-host startup and registry
  acknowledgement; it delegates detached spawn options to
  ``process_control.py``.
* ``background_task_host.py`` owns task-state persistence and stop-file
  polling; it delegates command isolation, Job Object lifetime, and stop/reap
  behavior to ``process_control.py``.

This centralizes platform mechanics without merging the independent workflow
and background-task state machines. Direct child processes are waited/reaped.

Verification
------------

The ``test_process_control`` suite checks Windows and POSIX option selection,
task-tree termination fallbacks, and real descendant cleanup on the host
platform. Background-task host/manager tests cover detached launch, task
acknowledgement, output capture, and stop requests.
