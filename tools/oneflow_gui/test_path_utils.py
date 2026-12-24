"""Tests for cross-platform filesystem path helpers."""

from __future__ import annotations

import ctypes
import os
import tempfile
import unittest
from pathlib import Path

from tools.oneflow_gui.path_utils import (
    PathResolutionError,
    PathStyle,
    PathSyntaxPolicy,
    HostPathResolver,
    classify_path_style,
    resolve_host_path,
    is_path_within,
    normalize_path,
    paths_equal,
    relative_path_within,
)


class PathUtilsTest(unittest.TestCase):
    def test_path_syntax_policy_is_independent_of_host_filesystem(self) -> None:
        self.assertEqual(PathSyntaxPolicy.classify(r"C:\data\mesh.msh"), PathStyle.WINDOWS)
        self.assertEqual(PathSyntaxPolicy.classify("/data/mesh.msh"), PathStyle.POSIX)
        self.assertEqual(PathSyntaxPolicy.classify("data/mesh.msh"), PathStyle.RELATIVE)
        self.assertEqual(PathSyntaxPolicy.validate_for_platform(r"C:\data\mesh.msh", platform_name="windows"), PathStyle.WINDOWS)
        with self.assertRaisesRegex(PathResolutionError, "Windows path"):
            PathSyntaxPolicy.validate_for_platform(r"C:\data\mesh.msh", platform_name="linux")

    def test_host_path_resolver_uses_real_host_filesystem(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            expected = (root / "cases" / "duct").resolve()
            self.assertEqual(HostPathResolver.resolve("cases/duct", base=root), expected)
            foreign = r"C:\cases\duct" if os.name != "nt" else "/cases/duct"
            with self.assertRaises(PathResolutionError):
                HostPathResolver.resolve(foreign)


    def test_host_path_resolver_validates_base_path_syntax(self) -> None:
        foreign_base = "/home/runner" if os.name == "nt" else r"C:\\runner\\workspace"
        with self.assertRaises(PathResolutionError):
            HostPathResolver.resolve("cases/duct", base=foreign_base)

    def test_path_style_classification_is_host_independent(self) -> None:
        self.assertEqual(classify_path_style(r"C:\Users\runner\.oneflow"), PathStyle.WINDOWS)
        self.assertEqual(classify_path_style(r"\\server\share\oneflow"), PathStyle.WINDOWS)
        self.assertEqual(classify_path_style("/home/runner/.oneflow"), PathStyle.POSIX)
        self.assertEqual(classify_path_style("relative/data"), PathStyle.RELATIVE)

    def test_foreign_absolute_paths_are_rejected(self) -> None:
        with self.assertRaisesRegex(PathResolutionError, "Windows path"):
            resolve_host_path(r"C:\Users\eric\.oneflow", platform_name="linux")
        with self.assertRaisesRegex(PathResolutionError, "POSIX absolute path"):
            resolve_host_path("/home/eric/.oneflow", platform_name="windows")

    def test_relative_path_can_be_anchored_explicitly(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self.assertEqual(resolve_host_path("data/oneflow", base=root), (root / "data/oneflow").resolve())

    def test_normalize_path_expands_and_resolves(self) -> None:
        # Exercise relative-path resolution without creating anything in the
        # checkout. Temporary test data belongs in the system temp directory.
        self.assertEqual(normalize_path(Path(".")), Path.cwd().resolve())
        self.assertEqual(normalize_path(Path("~")), Path.home().resolve())

    def test_paths_equal_for_same_existing_path(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary)
            self.assertTrue(paths_equal(path, path / "."))

    def test_paths_equal_handles_resolved_filesystem_aliases(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            original = Path(temporary)
            resolved = original.resolve()
            self.assertTrue(paths_equal(original, resolved))

    def test_paths_equal_for_nonexistent_descendants(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary).resolve()
            left = root / "not-created" / "mesh.msh"
            right = root / "." / "not-created" / "mesh.msh"
            self.assertFalse(left.exists())
            self.assertTrue(paths_equal(left, right))

    @unittest.skipUnless(os.name == "nt", "Windows path case-folding only")
    def test_paths_equal_ignores_windows_case(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary)
            self.assertTrue(paths_equal(path, Path(str(path).swapcase())))

    @unittest.skipUnless(os.name == "nt", "Windows 8.3 aliases only")
    def test_paths_equal_handles_windows_short_path_alias(self) -> None:
        with tempfile.TemporaryDirectory(prefix="oneflow-long-path-alias-", dir=str(Path.home())) as temporary:
            long_directory = Path(temporary)
            buffer = ctypes.create_unicode_buffer(32768)
            get_short_path = ctypes.windll.kernel32.GetShortPathNameW
            get_short_path.argtypes = [ctypes.c_wchar_p, ctypes.c_wchar_p, ctypes.c_uint]
            get_short_path.restype = ctypes.c_uint
            length = get_short_path(str(long_directory), buffer, len(buffer))
            if not length or length >= len(buffer):
                self.skipTest("Windows did not provide an 8.3 short path")
            short_directory = Path(buffer.value)
            if os.path.normcase(str(short_directory)) == os.path.normcase(str(long_directory)):
                self.skipTest("8.3 short names are disabled for this temporary directory")

            child = long_directory / "mesh.msh"
            child.write_text("mesh", encoding="utf-8")
            self.assertTrue(paths_equal(child, short_directory / child.name))
            missing_mesh = short_directory / "not-created" / "mesh.msh"
            self.assertTrue(
                paths_equal(
                    long_directory / "not-created" / "mesh.msh",
                    missing_mesh,
                )
            )
            self.assertTrue(is_path_within(missing_mesh, long_directory))
            self.assertEqual(
                relative_path_within(missing_mesh, long_directory),
                Path("not-created/mesh.msh"),
            )

    def test_paths_equal_handles_symlink_alias(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            target = root / "target"
            target.mkdir()
            alias = root / "alias"
            try:
                alias.symlink_to(target, target_is_directory=True)
            except (OSError, NotImplementedError) as error:
                self.skipTest(f"Directory symlinks are unavailable: {error}")
            self.assertTrue(paths_equal(target, alias))

    def test_is_path_within_accepts_root_and_descendants(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self.assertTrue(is_path_within(root, root))
            self.assertTrue(is_path_within(root / "stage" / "mesh.msh", root))

    def test_is_path_within_rejects_sibling_and_parent(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary) / "workspace"
            sibling = Path(temporary) / "workspace-other"
            self.assertFalse(is_path_within(sibling / "mesh.msh", root))
            self.assertFalse(is_path_within(root.parent, root))


    def test_relative_path_within_rejects_escape(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            with self.assertRaises(ValueError):
                relative_path_within(base / "outside" / "mesh.msh", base / "workspace")

    def test_is_path_within_rejects_symlink_escape(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            root = base / "workspace"
            outside = base / "outside"
            root.mkdir()
            outside.mkdir()
            link = root / "external"
            try:
                link.symlink_to(outside, target_is_directory=True)
            except (OSError, NotImplementedError) as error:
                self.skipTest(f"Directory symlinks are unavailable: {error}")
            self.assertFalse(is_path_within(link / "mesh.msh", root))


if __name__ == "__main__":
    unittest.main()
