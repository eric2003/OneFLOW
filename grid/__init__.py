"""OneFLOW package bootstrap for the shared external Python runtime cache."""

import sys as _sys

# The import machinery compiles this package before executing __init__.py.
# Suppress a bytecode write for the bootstrap helper itself; the process must
# receive PYTHONPYCACHEPREFIX before startup to redirect this package's first
# cache write.
_previous_dont_write_bytecode = _sys.dont_write_bytecode
_sys.dont_write_bytecode = True
try:
    from oneflow_python_runtime import configure_python_runtime as _configure_python_runtime

    _configure_python_runtime()
finally:
    _sys.dont_write_bytecode = _previous_dont_write_bytecode

del _sys, _previous_dont_write_bytecode, _configure_python_runtime
