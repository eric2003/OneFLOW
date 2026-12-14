"""Tests for stable process identity and conservative task recovery."""

from __future__ import annotations

import json
import os
import signal
import subprocess
import tempfile
import time
import unittest
from dataclasses import asdict, replace
from pathlib import Path
from unittest.mock import patch

from tools.oneflow_gui.background_task_manager import reconcile_background_tasks
from tools.oneflow_gui.background_task_registry import BackgroundTask, BackgroundTaskRegistry
from tools.oneflow_gui.runtime_platform import platform_key
from tools.oneflow_gui.process_identity import (
    _linux_process_details, _linux_process_state, get_process_identity, identity_supported,
    process_identity_matches,
)


class ProcessIdentityTest(unittest.TestCase):
    def test_runtime_platform_selector_normalizes_supported_platforms(self) -> None:
        self.assertEqual(platform_key('darwin', 'posix'), 'darwin')
        self.assertEqual(platform_key('linux', 'posix'), 'linux')
        self.assertEqual(platform_key('win32', 'nt'), 'windows')
        self.assertEqual(platform_key('freebsd14', 'posix'), 'freebsd14')

    def test_linux_proc_stat_parser_extracts_state_and_start_ticks(self) -> None:
        suffix = "S 1 1 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 987654"
        self.assertEqual(
            _linux_process_details("42 (worker (nested) name) " + suffix),
            ("S", "987654"),
        )

    def test_linux_proc_stat_parser_handles_parentheses_in_command_name(self) -> None:
        # Fields after the final ')' begin with state (field 3); field 22
        # therefore appears at offset 19 in this suffix.
        suffix = "S 1 1 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 987654"
        stat_contents = "42 (worker (nested) name) " + suffix
        self.assertEqual(_linux_process_state(stat_contents), "S")

    def test_linux_proc_stat_parser_rejects_malformed_input(self) -> None:
        self.assertIsNone(_linux_process_state("malformed"))
        self.assertIsNone(_linux_process_state("42 (worker)"))

    @unittest.skipUnless(os.name == "posix" and Path("/proc/self/stat").exists(), "Requires Linux procfs")
    def test_linux_zombie_process_is_not_reported_as_live(self) -> None:
        process = subprocess.Popen(
            [os.sys.executable, "-c", "import time; time.sleep(0.15)"]
        )
        identity = None
        try:
            identity = get_process_identity(process.pid, platform_name="linux")
            self.assertIsNotNone(identity)
            deadline = time.monotonic() + 5.0
            state = None
            while time.monotonic() < deadline:
                try:
                    stat_contents = Path(f"/proc/{process.pid}/stat").read_text(encoding="ascii")
                except OSError:
                    break
                state = _linux_process_state(stat_contents)
                if state == "Z":
                    break
                time.sleep(0.01)
            self.assertEqual(state, "Z", "Child did not remain observable as a zombie")
            self.assertIs(
                process_identity_matches(process.pid, identity, platform_name="linux"),
                False,
            )
        finally:
            process.wait(timeout=5.0)

    def test_current_process_has_stable_identity_on_linux(self) -> None:
        if not Path("/proc/self/stat").exists():
            self.skipTest("Linux procfs is unavailable")
        identity = get_process_identity(os.getpid(), platform_name="linux")
        self.assertIsNotNone(identity)
        self.assertTrue(identity.startswith("linux:"))

    def test_missing_process_has_no_identity(self) -> None:
        if not Path("/proc/self/stat").exists():
            self.skipTest("Linux procfs is unavailable")
        self.assertIsNone(get_process_identity(2**30, platform_name="linux"))

    def test_live_process_identity_matches(self) -> None:
        if not Path("/proc/self/stat").exists():
            self.skipTest("Linux procfs is unavailable")
        identity = get_process_identity(os.getpid(), platform_name="linux")
        self.assertIs(process_identity_matches(os.getpid(), identity, platform_name="linux"), True)

    def test_macos_proc_bsd_info_layout_matches_public_abi(self) -> None:
        import ctypes
        from tools.oneflow_gui.process_identity import _ProcBsdInfo

        self.assertEqual(ctypes.sizeof(_ProcBsdInfo), 136)

    def test_macos_identity_support_tracks_native_provider(self) -> None:
        with patch(
            "tools.oneflow_gui.process_identity._get_macos_process_identity",
            return_value="darwin:123:456",
        ):
            self.assertTrue(identity_supported("darwin"))
        with patch(
            "tools.oneflow_gui.process_identity._get_macos_process_identity",
            return_value=None,
        ):
            self.assertFalse(identity_supported("darwin"))

    def test_macos_identity_provider_is_enabled(self) -> None:
        if os.sys.platform != "darwin":
            return
        self.assertTrue(identity_supported())
        identity = get_process_identity(os.getpid())
        self.assertIsNotNone(identity)
        self.assertTrue(identity.startswith("darwin:"))
        self.assertIs(
            process_identity_matches(os.getpid(), identity),
            True,
        )

    def test_default_platform_identity_provider_is_available(self) -> None:
        identity = get_process_identity(os.getpid())
        self.assertIsNotNone(identity)
        self.assertTrue(identity_supported())

    def test_unknown_platform_fails_closed(self) -> None:
        self.assertFalse(identity_supported("plan9"))
        self.assertIsNone(get_process_identity(os.getpid(), platform_name="plan9"))
        self.assertIsNone(process_identity_matches(os.getpid(), "token", platform_name="plan9"))


class BackgroundTaskRecoveryTest(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.registry = BackgroundTaskRegistry(self.root)
        self.task = BackgroundTask.create(
            task_id="recovery-1",
            project_directory=self.root,
            executable=Path(os.sys.executable),
            execution_mode="source",
            log_file=self.root / "task.log",
        )

    def save(self, **changes) -> None:
        self.registry.save(replace(self.task, **changes))

    def test_legacy_record_without_identity_fields_remains_readable(self) -> None:
        payload = {"schema_version": 1, "task": asdict(self.task)}
        payload["task"].pop("host_identity")
        payload["task"].pop("process_identity")
        record = self.registry.records_directory / "recovery-1.json"
        record.write_text(json.dumps(payload), encoding="utf-8")
        loaded = self.registry.load("recovery-1")
        self.assertIsNone(loaded.host_identity)
        self.assertIsNone(loaded.process_identity)

    def test_matching_host_is_left_running(self) -> None:
        self.save(status="running", host_pid=123, host_identity="host-token")
        with patch("tools.oneflow_gui.background_task_manager.identity_supported", return_value=True), patch(
            "tools.oneflow_gui.background_task_manager.process_identity_matches",
            return_value=True,
        ):
            report = reconcile_background_tasks(self.root, force=True)
        self.assertEqual(report["unchanged"], 1)
        self.assertEqual(self.registry.load("recovery-1").status, "running")

    def test_missing_legacy_identity_is_unresolved_not_killed(self) -> None:
        self.save(status="running", host_pid=123)
        with patch("tools.oneflow_gui.background_task_manager.identity_supported", return_value=True):
            report = reconcile_background_tasks(self.root, force=True)
        self.assertEqual(len(report["unresolved"]), 1)
        self.assertEqual(self.registry.load("recovery-1").status, "running")

    def test_dead_host_and_child_without_identity_is_unresolved(self) -> None:
        self.save(status="running", host_pid=123, host_identity="old-host",
                  process_pid=456)
        with patch("tools.oneflow_gui.background_task_manager.identity_supported", return_value=True), patch(
            "tools.oneflow_gui.background_task_manager.process_identity_matches",
            side_effect=[False, None],
        ):
            report = reconcile_background_tasks(self.root, force=True)
        self.assertEqual(len(report["unresolved"]), 1)
        self.assertEqual(self.registry.load("recovery-1").status, "running")

    def test_dead_host_and_child_identity_mismatch_marks_lost(self) -> None:
        self.save(status="running", host_pid=123, host_identity="old-host",
                  process_pid=456, process_identity="old-child")
        with patch("tools.oneflow_gui.background_task_manager.identity_supported", return_value=True), patch(
            "tools.oneflow_gui.background_task_manager.process_identity_matches",
            side_effect=[False, False],
        ):
            report = reconcile_background_tasks(self.root, force=True)
        self.assertEqual(report["lost"], ["recovery-1"])
        self.assertEqual(self.registry.load("recovery-1").status, "lost")

    @unittest.skipUnless(os.name == "nt", "Requires Windows process handles")
    def test_terminated_windows_process_does_not_match_its_creation_identity(self) -> None:
        process = subprocess.Popen(
            [os.sys.executable, "-S", "-c", "import time; time.sleep(60)"]
        )
        try:
            identity = get_process_identity(process.pid)
            self.assertIsNotNone(identity)
            process.terminate()
            process.wait(timeout=5.0)
            self.assertIs(
                process_identity_matches(process.pid, identity),
                False,
                "An exited process must not match merely because its handle remains queryable",
            )
        finally:
            if process.poll() is None:
                process.kill()
                process.wait(timeout=5.0)

    @unittest.skipUnless(os.name == "nt", "Requires Windows Job Objects")
    def test_windows_host_crash_closes_job_and_terminates_child(self) -> None:
        if not identity_supported():
            self.skipTest("Native process identity provider is unavailable")

        repository_root = Path(__file__).resolve().parents[2]
        host_code = (
            "import sys; from pathlib import Path; "
            "from tools.oneflow_gui.background_task_host import run_host; "
            f"raise SystemExit(run_host(root=Path({str(self.root)!r}), "
            "task_id='recovery-1', "
            "command=[sys.executable, '-c', 'import time; time.sleep(60)'], "
            f"cwd=Path({str(repository_root)!r}), poll_interval=0.02))"
        )
        self.save(status="starting")
        self.save(status="starting")
        host = subprocess.Popen([os.sys.executable, "-c", host_code], cwd=repository_root)
        child_pid = None
        child_identity = None
        try:
            deadline = time.monotonic() + 10.0
            while time.monotonic() < deadline:
                try:
                    task = self.registry.load("recovery-1")
                except FileNotFoundError:
                    task = None
                if task is not None and task.process_pid is not None and task.process_identity:
                    child_pid = task.process_pid
                    child_identity = task.process_identity
                    break
                if host.poll() is not None:
                    self.fail(f"Background host exited early with {host.returncode}")
                time.sleep(0.02)
            self.assertIsNotNone(child_pid, "Host did not record its child process")

            host.kill()
            host.wait(timeout=5.0)
            deadline = time.monotonic() + 10.0
            while time.monotonic() < deadline:
                if process_identity_matches(child_pid, child_identity) is False:
                    break
                time.sleep(0.02)
            self.assertIs(
                process_identity_matches(child_pid, child_identity),
                False,
                "Closing the host's Job Object handle must terminate its child",
            )

            report = reconcile_background_tasks(self.root, force=True)
            self.assertEqual(report["lost"], ["recovery-1"])
            self.assertEqual(self.registry.load("recovery-1").status, "lost")
        finally:
            if host.poll() is None:
                host.kill()
                host.wait(timeout=5.0)
            if child_pid is not None and child_identity:
                if process_identity_matches(child_pid, child_identity) is True:
                    os.kill(child_pid, signal.SIGTERM)

    @unittest.skipUnless(os.name == "posix", "Requires POSIX process sessions")
    def test_host_crash_leaves_live_child_unresolved_without_killing_it(self) -> None:
        if not identity_supported():
            self.skipTest("Native process identity provider is unavailable")

        repository_root = Path(__file__).resolve().parents[2]
        host_code = (
            "import sys; from pathlib import Path; "
            "from tools.oneflow_gui.background_task_host import run_host; "
            f"raise SystemExit(run_host(root=Path({str(self.root)!r}), "
            "task_id='recovery-1', "
            "command=[sys.executable, '-c', 'import time; time.sleep(60)'], "
            f"cwd=Path({str(repository_root)!r}), poll_interval=0.02))"
        )
        self.save(status="starting")
        host = subprocess.Popen([os.sys.executable, "-c", host_code], cwd=repository_root)
        child_pid = None
        child_identity = None
        try:
            deadline = time.monotonic() + 10.0
            while time.monotonic() < deadline:
                try:
                    task = self.registry.load("recovery-1")
                except FileNotFoundError:
                    task = None
                if task is not None and task.process_pid is not None and task.process_identity:
                    child_pid = task.process_pid
                    child_identity = task.process_identity
                    break
                if host.poll() is not None:
                    self.fail(f"Background host exited early with {host.returncode}")
                time.sleep(0.02)
            self.assertIsNotNone(child_pid, "Host did not record its child process")

            host.terminate()
            host.wait(timeout=5.0)

            report = reconcile_background_tasks(self.root, force=True)
            self.assertEqual(len(report["unresolved"]), 1)
            self.assertEqual(self.registry.load("recovery-1").status, "running")
            self.assertIs(
                process_identity_matches(child_pid, child_identity),
                True,
                "Recovery must leave the verified orphan alive rather than kill by PID",
            )
        finally:
            if host.poll() is None:
                host.kill()
                host.wait(timeout=5.0)
            if child_pid is not None and child_identity:
                if process_identity_matches(child_pid, child_identity) is True:
                    os.kill(child_pid, signal.SIGKILL)
                    deadline = time.monotonic() + 5.0
                    while time.monotonic() < deadline:
                        if process_identity_matches(child_pid, child_identity) is False:
                            break
                        time.sleep(0.02)

    def test_dead_host_with_live_child_is_unresolved(self) -> None:
        self.save(status="running", host_pid=123, host_identity="old-host",
                  process_pid=456, process_identity="child-token")
        with patch("tools.oneflow_gui.background_task_manager.identity_supported", return_value=True), patch(
            "tools.oneflow_gui.background_task_manager.process_identity_matches",
            side_effect=[False, True],
        ):
            report = reconcile_background_tasks(self.root, force=True)
        self.assertEqual(len(report["unresolved"]), 1)
        self.assertEqual(report["unresolved"][0]["kind"], "orphan_child_alive")
        self.assertEqual(self.registry.load("recovery-1").status, "running")


if __name__ == "__main__":
    unittest.main()
