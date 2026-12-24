GUI runtime platform services
==============================

Purpose
-------

The Workbench supports Windows, Linux and macOS. Platform differences belong
in small runtime service boundaries; workflow, task-registry and UI code should
depend on those contracts rather than repeat operating-system branches.

Service ownership
-----------------

* ``process_control.py`` owns process-group creation, Windows Job Objects,
  process-tree termination and direct-child reaping. See
  :doc:`gui_process_lifecycle`.
* ``file_lock.py`` owns exclusive inter-process file locking. It uses the
  Windows ``msvcrt`` byte-range lock and POSIX ``fcntl.flock`` backend.
  Callers use ``exclusive_file_lock(path)`` and do not import either backend.
* ``runtime_platform.py`` owns host identification and immutable platform
  profiles. The profiles describe executable suffixes, build layouts and
  conventional Gmsh locations; consumers do not inspect ``os.name`` or
  ``sys.platform`` themselves.
* ``executable_discovery.py`` applies those profiles to OneFLOW, the shared
  Geometry CLI and Gmsh. Geometry case runners delegate to this service rather
  than maintaining parallel discovery code. It avoids recursive disk scans
  and never builds executables.
* ``user_data_paths.py`` owns the platform-independent OneFLOW data layout
  under ``ONEFLOW_HOME`` or ``~/.oneflow``. The default is the user's home
  directory plus ``.oneflow`` on every supported platform: for example
  ``C:\Users\<user>\.oneflow`` on Windows and
  ``/home/<user>/.oneflow`` (or ``/Users/<user>/.oneflow``) on Linux/macOS.
  This is an intentional application convention, not the OS-specific AppData
  or XDG data-directory convention. An incompatible ``ONEFLOW_HOME`` override
  falls back to ``~/.oneflow`` and remains visible as a configuration warning;
  strict callers can request an exception. Python bytecode cache conventions
  are data in ``runtime_platform.py`` profiles; ``__main__.py`` only applies
  the resolved cache root.
* ``path_utils.py`` owns path identity, normalization and containment. It
  accounts for filesystem aliases without embedding Windows-specific path
  comparisons in workflow code.

Background-task registry
------------------------

The registry uses atomic JSON replacement for records and the shared file-lock
service for read-modify-write serialization. The lock file is persistent by
design: deleting and recreating a lock file while another process holds its
old inode or handle can split participants across different lock objects.

The lock is advisory. Every process that mutates a registry must use the same
lock path and service. The registry's existing multi-process increment test
verifies that concurrent updates are not lost; backend tests verify Windows and
POSIX lock/unlock calls and release after exceptions.

Executable discovery
--------------------

The main solver and shared Geometry CLI are discovered independently because
they are different runtime capabilities. Explicit executable settings take
precedence where supported, followed by repository build outputs, conventional
installation locations and PATH. Discovery reports searched candidates and
never triggers an implicit build.

Verification boundary
---------------------

The Windows and POSIX lock backends are unit-tested through an injectable
platform seam. Real multi-process registry updates run on Windows and Linux CI.
The same GUI/runtime contract suite runs on macOS; macOS uses the POSIX lock
backend. The macOS job also instantiates the Qt Workbench offscreen and asserts
that startup does not trigger native capability probes. These checks validate
GUI construction and service behavior, not availability of the full
Gmsh/OpenCASCADE/CGNS runtime dependency chain on macOS.


Executable discovery reuse
--------------------------

The Qt Workbench, Tkinter Workbench, and geometry-case command-line adapter
consume the same discovery service. Front ends must not append their own
platform-specific executable candidates after discovery: doing so can expose
nonexistent or wrong-platform binaries and create different defaults between
interfaces. The solver override is ``ONEFLOW_EXECUTABLE``; the Geometry CLI
override is ``ONEFLOW_GEOMETRY_EXECUTABLE``. They are separate capabilities
and are resolved independently. An explicit solver override is preferred
only when it names an existing file; otherwise normal build/install/PATH
fallbacks remain available.


Runtime environment service
---------------------------

``runtime_environment.py`` owns the single process probe and schema validator
for ``OneFLOW --environment --format json``. The Runtime Environment dialog
and persisted run evidence both consume this service; neither reimplements
subprocess invocation or JSON validation.

``runtime_capabilities.py`` owns the immutable, thread-safe cached runtime
capability snapshot consumed by Workbench windows. Constructing the service is lazy and
never launches a process during GUI startup. The first consumer captures the
selected OneFLOW environment, verifies the Geometry CLI with its read-only
``list`` command, probes Gmsh with ``-version``, and resolves the persistent
user-data root. Later consumers reuse the same snapshot; an explicit refresh
repeats the probes. A discovered file is not described as runnable until its
safe probe succeeds, and each probe retains a distinct unavailable/error state.

The shared ``gmsh_runtime.py`` service owns the Gmsh version contract. Its
``GmshProbe.version`` and the Workbench ``RuntimeProbe.version`` both use
the canonical numeric ``major.minor.patch`` form (for example
``4.15.2``), independent of whether the executable prints ``Gmsh 4.15.2``
or ``4.15.2`` and independent of the host platform. Product names and
other display labels are added only by presentation code; consumers must
not encode them into version values.

The probe establishes that the selected file exists, the informational
command launches and exits successfully, and its JSON response matches the
supported schema. The Workbench-owned snapshot caches this evidence alongside
Geometry CLI and Gmsh probe results, avoiding repeated process launches across
runtime dialogs. Dependency readiness is evaluated separately against
requirements declared by a workflow or tool. ``available`` is positive
evidence, ``disabled`` is explicit negative build evidence, and states such
as ``not_detected`` or ``query_failed`` remain unknown. An unobserved library
must not be presented as missing from the machine.

Capability assessment has four outcomes: ``ready``, ``degraded``,
``blocked`` and ``unknown``; a capability with no declared dependency
requirements is ``not_assessed``. Required dependencies can block a workflow,
while optional dependencies only degrade its readiness. Requirements belong
to the capability contract, not to a global hard-coded dependency list.


User-data and temporary-path ownership
--------------------------------------

Persistent Workbench and mesh outputs resolve through
``UserDataPaths.discover()``. This includes the STL-to-Gmsh staging root,
mesh-generation outputs, mesh-stage generator outputs, and the oblique-cut
cylinder default. The command-line STL-to-Gmsh runner also uses the shared
solver discovery service, including ``ONEFLOW_EXECUTABLE``.

``ONEFLOW_HOME`` relocates the entire persistent OneFLOW data tree; callers
must not reconstruct ``~/.oneflow`` independently. Temporary scratch files
remain in the operating system's temporary directory through Python's
``tempfile`` facilities, and bytecode caches remain in the platform cache
location. These are intentionally separate lifetimes and should not be
redirected into the persistent project-data tree.

Path syntax is classified before host resolution. A Windows drive/UNC path
provided to a POSIX host, or a POSIX absolute path provided to Windows, is
rejected rather than silently resolved relative to the current working
directory. Relative overrides remain host-relative. When moving settings
between operating systems, update an explicit ``ONEFLOW_HOME`` override to a
valid destination-host path; the default ``~/.oneflow`` layout remains portable.
