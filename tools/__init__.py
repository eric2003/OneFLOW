"""Tools package bootstrap: keep Python runtime artifacts outside the source tree."""

from oneflow_python_runtime import configure_python_runtime, remove_source_bytecode

configure_python_runtime()
remove_source_bytecode(globals().get("__cached__"), __file__)

del configure_python_runtime, remove_source_bytecode
