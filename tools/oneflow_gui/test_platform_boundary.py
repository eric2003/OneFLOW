"""Ratchet direct platform-specific APIs out of GUI business modules."""

from __future__ import annotations

import ast
import unittest
from pathlib import Path


_PACKAGE_ROOT = Path(__file__).resolve().parent

# Exact legacy exceptions. Each token is reviewed; adding a path or token is
# an architectural change and must be explained in platform_boundary.md.
_PLATFORM_ACCESS_BASELINE: dict[str, set[str]] = {
    "process_identity.py": {"import:ctypes", "ctypes.WinDLL"},
    "runtime_platform.py": {"sys.platform", "os.name"},
    # Execution evidence uses portable standard-library host descriptors; it
    # does not branch behavior by platform or select platform capabilities.
    "execution_capture.py": {
        "platform.system",
        "platform.release",
        "platform.machine",
    },
    "process_control.py": {
        "import:ctypes",
        "ctypes.WinDLL",
        "os.name",
        "os.killpg",
        "option:creationflags",
        "option:start_new_session",
        "subprocess.CREATE_NEW_PROCESS_GROUP",
        "subprocess.DETACHED_PROCESS",
        "subprocess.CREATE_NO_WINDOW",
    },
    "file_lock.py": {"os.name", "import:msvcrt", "import:fcntl"},
    "path_utils.py": {"os.path.normcase"},
    "executable_discovery.py": {"os.path.normcase"},
    "test_runner.py": {"os.name", "subprocess.list2cmdline"},
    "command_line.py": {"os.name", "subprocess.list2cmdline"},
    "source_editor.py": {
        "os.name",
        "keyword:creationflags",
        "subprocess.CREATE_NO_WINDOW",
    },
    "desktop_integration.py": {"sys.platform", "os.startfile", "keyword:start_new_session"},
}


def _attribute_path(node: ast.AST) -> str | None:
    parts: list[str] = []
    current = node
    while isinstance(current, ast.Attribute):
        parts.append(current.attr)
        current = current.value
    if isinstance(current, ast.Name):
        parts.append(current.id)
        return ".".join(reversed(parts))
    return None


def _platform_accesses(source: str) -> set[str]:
    tree = ast.parse(source)
    accesses: set[str] = set()
    exact_paths = {
        "os.name",
        "os.killpg",
        "os.startfile",
        "os.path.normcase",
        "sys.platform",
        "subprocess.list2cmdline",
        "ctypes.WinDLL",
        "ctypes.windll",
        "platform.system",
        "platform.release",
        "platform.machine",
    }

    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name in {"ctypes", "msvcrt", "fcntl"}:
                    accesses.add(f"import:{alias.name}")
        elif isinstance(node, ast.ImportFrom):
            if node.module in {"ctypes", "msvcrt", "fcntl"}:
                accesses.add(f"import:{node.module}")

        if isinstance(node, ast.Attribute):
            path = _attribute_path(node)
            if path in exact_paths:
                accesses.add(path)
            elif path and path.startswith("subprocess.CREATE_"):
                accesses.add(path)
            elif path == "subprocess.DETACHED_PROCESS":
                accesses.add(path)

        # Windows flags are often accessed through getattr so the module can
        # still import on POSIX. Detect the string-based form as well.
        if (
            isinstance(node, ast.Call)
            and _attribute_path(node.func) == "getattr"
            and len(node.args) >= 2
            and isinstance(node.args[0], ast.Name)
            and node.args[0].id == "subprocess"
            and isinstance(node.args[1], ast.Constant)
            and isinstance(node.args[1].value, str)
        ):
            flag = node.args[1].value
            if flag.startswith("CREATE_") or flag == "DETACHED_PROCESS":
                accesses.add(f"subprocess.{flag}")

        # Popen options may be represented as dict keys or later assignments,
        # not only as keyword arguments.
        if isinstance(node, ast.keyword) and node.arg in {
            "creationflags",
            "start_new_session",
        }:
            accesses.add(f"keyword:{node.arg}")
        elif isinstance(node, ast.Dict):
            for key in node.keys:
                if isinstance(key, ast.Constant) and key.value in {
                    "creationflags",
                    "start_new_session",
                }:
                    accesses.add(f"option:{key.value}")
        elif isinstance(node, ast.Subscript):
            key = node.slice
            if isinstance(key, ast.Constant) and key.value in {
                "creationflags",
                "start_new_session",
            }:
                accesses.add(f"option:{key.value}")

    return accesses


def _is_test_module(source_path: Path) -> bool:
    """Identify test modules without excluding production services by filename."""
    return (
        source_path.name.startswith("test_")
        and source_path.name != "test_runner.py"
    )


def _production_findings() -> dict[str, set[str]]:
    findings: dict[str, set[str]] = {}
    for source_path in sorted(_PACKAGE_ROOT.rglob("*.py")):
        if _is_test_module(source_path):
            continue
        relative = source_path.relative_to(_PACKAGE_ROOT).as_posix()
        accesses = _platform_accesses(source_path.read_text(encoding="utf-8"))
        if accesses:
            findings[relative] = accesses
    return findings


class RuntimePlatformBoundaryTest(unittest.TestCase):
    def test_production_test_runner_is_scanned_despite_legacy_test_prefix(self) -> None:
        runner_path = _PACKAGE_ROOT / "test_runner.py"
        self.assertFalse(_is_test_module(runner_path))
        self.assertEqual(
            _platform_accesses(runner_path.read_text(encoding="utf-8")),
            {"os.name", "subprocess.list2cmdline"},
        )

    def test_platform_specific_apis_match_the_reviewed_baseline(self) -> None:
        observed = _production_findings()
        unexpected = {
            path: sorted(tokens - _PLATFORM_ACCESS_BASELINE.get(path, set()))
            for path, tokens in observed.items()
            if tokens - _PLATFORM_ACCESS_BASELINE.get(path, set())
        }
        stale = {
            path: sorted(tokens - observed.get(path, set()))
            for path, tokens in _PLATFORM_ACCESS_BASELINE.items()
            if tokens - observed.get(path, set())
        }
        stale = {path: tokens for path, tokens in stale.items() if tokens}

        self.assertFalse(
            unexpected,
            "New direct platform-specific APIs must move behind a capability "
            f"module or be explicitly reviewed: {unexpected}",
        )
        self.assertFalse(
            stale,
            "Remove migrated APIs from the exception baseline and update "
            f"platform_boundary.md: {stale}",
        )


if __name__ == "__main__":
    unittest.main()
