"""Lazy, cached runtime capability snapshots for Workbench consumers."""

from __future__ import annotations

import os
import subprocess
from dataclasses import dataclass
from threading import RLock
from types import MappingProxyType
from pathlib import Path
from typing import Any, Callable, Mapping

from .executable_discovery import default_executable_path, discover_geometry_executable, discover_gmsh_executable
from .runtime_environment import query_runtime_environment
from .runtime_platform import normalize_platform_key
from .user_data_paths import UserDataPaths


@dataclass(frozen=True, slots=True)
class RuntimeProbe:
    """Evidence for one independently discoverable runtime capability."""

    name: str
    status: str
    path: Path | None = None
    version: str | None = None
    detail: str | None = None


@dataclass(frozen=True, slots=True)
class RuntimeCapabilitySnapshot:
    """Point-in-time immutable summary shared by all Workbench consumers."""

    platform_key: str
    repository_root: Path
    user_data_root: Path | None
    user_data_status: str
    user_data_detail: str | None
    oneflow: RuntimeProbe
    geometry_cli: RuntimeProbe
    gmsh: RuntimeProbe
    environment_document: Mapping[str, Any] | None = None


def _freeze(value: Any) -> Any:
    """Recursively freeze JSON-like evidence before publishing a snapshot."""
    if isinstance(value, Mapping):
        return MappingProxyType({key: _freeze(item) for key, item in value.items()})
    if isinstance(value, list):
        return tuple(_freeze(item) for item in value)
    if isinstance(value, tuple):
        return tuple(_freeze(item) for item in value)
    return value


class RuntimeCapabilityService:
    """Capture runtime evidence on demand and reuse it until explicitly refreshed.

    Dependencies are injectable so the service can be tested without launching
    real applications or requiring a particular native toolchain.
    """

    def __init__(
        self,
        repository_root: Path,
        *,
        executable_provider: Callable[[], str | Path | None] | None = None,
        environ: Mapping[str, str] | None = None,
        platform_name: str | None = None,
        runtime_query: Callable[[Path], Mapping[str, Any]] = query_runtime_environment,
        geometry_discoverer: Callable[..., Path] = discover_geometry_executable,
        gmsh_discoverer: Callable[..., Path | None] = discover_gmsh_executable,
        process_runner: Callable[..., subprocess.CompletedProcess] = subprocess.run,
        probe_timeout: float = 5.0,
    ) -> None:
        self._repository_root = Path(repository_root).expanduser().resolve()
        self._executable_provider = executable_provider
        self._environ = environ
        self._platform_name = platform_name
        self._runtime_query = runtime_query
        self._geometry_discoverer = geometry_discoverer
        self._gmsh_discoverer = gmsh_discoverer
        self._process_runner = process_runner
        self._probe_timeout = probe_timeout
        self._snapshot: RuntimeCapabilitySnapshot | None = None
        self._lock = RLock()

    def _environment(self) -> Mapping[str, str]:
        return os.environ if self._environ is None else self._environ

    @property
    def has_snapshot(self) -> bool:
        """Whether a probe result is cached without triggering any probe."""
        with self._lock:
            return self._snapshot is not None

    def snapshot(self) -> RuntimeCapabilitySnapshot:
        """Return the cached snapshot, capturing it only for the first consumer."""
        with self._lock:
            if self._snapshot is None:
                return self._capture()
            return self._snapshot

    def refresh(self) -> RuntimeCapabilitySnapshot:
        """Re-run all probes and atomically replace the cached snapshot."""
        with self._lock:
            return self._capture()

    def _capture(self) -> RuntimeCapabilitySnapshot:
        """Build one complete snapshot while holding the service lock."""
        environment = self._environment()
        platform = normalize_platform_key(self._platform_name)
        user_data_root: Path | None = None
        user_data_status = "resolved"
        user_data_detail: str | None = None
        try:
            user_paths = UserDataPaths.discover(
                environ=dict(environment), platform_name=self._platform_name
            )
            user_data_root = user_paths.root
            if user_paths.configuration_error:
                user_data_status = "invalid_configuration"
                user_data_detail = user_paths.configuration_error
        except (OSError, ValueError) as error:
            user_data_status = "invalid_configuration"
            user_data_detail = str(error)

        try:
            selected = self._executable_provider() if self._executable_provider else None
            executable = (
                Path(selected).expanduser().resolve()
                if selected
                else default_executable_path(
                    self._repository_root,
                    environ=environment,
                    platform_name=self._platform_name,
                )
            )
        except (OSError, RuntimeError, ValueError) as error:
            oneflow = RuntimeProbe("OneFLOW", "failed", detail=str(error))
            document = None
        else:
            if not executable.is_file():
                oneflow = RuntimeProbe(
                    "OneFLOW", "not_found", path=executable,
                    detail="Selected OneFLOW executable does not exist.",
                )
                document = None
            else:
                try:
                    document = _freeze(self._runtime_query(executable))
                except FileNotFoundError as error:
                    oneflow = RuntimeProbe("OneFLOW", "not_found", path=executable, detail=str(error))
                    document = None
                except (OSError, RuntimeError, ValueError) as error:
                    oneflow = RuntimeProbe("OneFLOW", "failed", path=executable, detail=str(error))
                    document = None
                else:
                    oneflow = RuntimeProbe("OneFLOW", "available", path=executable)

        geometry = self._probe_geometry(environment)
        gmsh = self._probe_gmsh(environment)
        self._snapshot = RuntimeCapabilitySnapshot(
            platform_key=platform,
            repository_root=self._repository_root,
            user_data_root=user_data_root,
            user_data_status=user_data_status,
            user_data_detail=user_data_detail,
            oneflow=oneflow,
            geometry_cli=geometry,
            gmsh=gmsh,
            environment_document=document,
        )
        return self._snapshot

    def _probe_command(self, name: str, path: Path, arguments: tuple[str, ...]) -> RuntimeProbe:
        try:
            result = self._process_runner(
                [str(path), *arguments], cwd=path.parent, capture_output=True,
                text=True, encoding="utf-8", errors="replace",
                timeout=self._probe_timeout, check=False,
            )
        except (OSError, subprocess.SubprocessError) as error:
            return RuntimeProbe(name, "failed", path=path, detail=str(error))
        if result.returncode != 0:
            detail = (result.stderr or result.stdout or "").strip()
            return RuntimeProbe(
                name, "failed", path=path,
                detail=f"Probe exited with code {result.returncode}: {detail}",
            )
        output = (result.stdout or result.stderr or "").strip()
        version = output.splitlines()[0] if name == "Gmsh" and output else None
        return RuntimeProbe(name, "available", path=path, version=version)

    def _probe_geometry(self, environment: Mapping[str, str]) -> RuntimeProbe:
        try:
            path = self._geometry_discoverer(
                self._repository_root, environment, platform_name=self._platform_name
            )
        except FileNotFoundError as error:
            return RuntimeProbe("Geometry CLI", "not_found", detail=str(error))
        except (OSError, RuntimeError, ValueError) as error:
            return RuntimeProbe("Geometry CLI", "failed", detail=str(error))
        return self._probe_command("Geometry CLI", path, ("list",))

    def _probe_gmsh(self, environment: Mapping[str, str]) -> RuntimeProbe:
        from .gmsh_runtime import probe_gmsh

        result = probe_gmsh(
            environ=environment,
            platform_name=self._platform_name,
            discoverer=self._gmsh_discoverer,
            process_runner=self._process_runner,
            timeout=self._probe_timeout,
        )
        if result.status == "UNAVAILABLE":
            return RuntimeProbe("Gmsh", "not_found", detail=result.detail)
        if result.status == "FAIL":
            return RuntimeProbe(
                "Gmsh", "failed", path=result.path,
                version=result.version, detail=result.detail,
            )
        # RuntimeProbe.version is a user-facing legacy field. Keep its
        # established "Gmsh x.y.z" display contract while GmshProbe.version
        # remains the normalized numeric value used for validation.
        display_version = f"Gmsh {result.version}" if result.version else None
        return RuntimeProbe(
            "Gmsh", "available", path=result.path, version=display_version,
            detail="Verified required Gmsh version 4.15.2.",
        )


__all__ = ["RuntimeCapabilityService", "RuntimeCapabilitySnapshot", "RuntimeProbe"]
