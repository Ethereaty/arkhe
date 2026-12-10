"""Project-boundary checks and one-workflow-at-a-time locking.

Core functions in this module are non-interactive.  They never scan a project
parent or sibling directory.
"""

from __future__ import annotations

import json
import os
import socket
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping

from .project import now_iso


class ProjectScopeError(RuntimeError):
    """Raised when a path escapes the selected project."""


class ProjectLockError(RuntimeError):
    """Raised when another workflow already owns the project lock."""


@dataclass(frozen=True)
class ProjectScope:
    project_root: Path

    def __post_init__(self) -> None:
        object.__setattr__(self, "project_root", Path(self.project_root).expanduser().resolve())

    def contains(self, path: str | Path) -> bool:
        candidate = Path(path).expanduser()
        if not candidate.is_absolute():
            candidate = self.project_root / candidate
        try:
            candidate.resolve().relative_to(self.project_root)
        except ValueError:
            return False
        return True

    def require(self, path: str | Path, *, purpose: str = "project access") -> Path:
        candidate = Path(path).expanduser()
        if not candidate.is_absolute():
            candidate = self.project_root / candidate
        resolved = candidate.resolve()
        if not self.contains(resolved):
            raise ProjectScopeError(
                f"Refused {purpose} outside selected project: {resolved}"
            )
        return resolved

    def relative(self, path: str | Path) -> str:
        return self.require(path).relative_to(self.project_root).as_posix()


class ProjectWorkflowLock:
    """Atomic project lock with conservative same-host stale-PID recovery."""

    def __init__(self, project_root: str | Path, run_id: str, mode: str) -> None:
        self.scope = ProjectScope(Path(project_root))
        self.path = self.scope.require("logs/workflow.lock", purpose="workflow lock")
        self.run_id = str(run_id)
        self.mode = str(mode)
        self.owner_token = uuid.uuid4().hex
        self._owned = False

    @property
    def owned(self) -> bool:
        return self._owned

    @staticmethod
    def _pid_is_alive(pid: int) -> bool:
        if pid <= 0:
            return False
        try:
            os.kill(pid, 0)
        except ProcessLookupError:
            return False
        except PermissionError:
            return True
        return True

    def _recover_stale_same_host_lock(self, existing: Mapping[str, Any]) -> bool:
        """Remove only a lock whose same-host owner PID is provably gone."""
        if str(existing.get("hostname") or "") != socket.gethostname():
            return False
        try:
            pid = int(existing.get("pid"))
        except (TypeError, ValueError):
            return False
        if self._pid_is_alive(pid):
            return False
        owner_token = str(existing.get("owner_token") or "")
        if not owner_token:
            return False
        try:
            latest = json.loads(self.path.read_text(encoding="utf-8"))
        except (OSError, ValueError, TypeError):
            return False
        if str(latest.get("owner_token") or "") != owner_token:
            return False
        try:
            self.path.unlink()
        except FileNotFoundError:
            pass
        return True

    def acquire(self) -> "ProjectWorkflowLock":
        self.path.parent.mkdir(parents=True, exist_ok=True)
        payload: dict[str, Any] = {
            "schema_version": 1,
            "owner_token": self.owner_token,
            "project_root": ".",
            "run_id": self.run_id,
            "mode": self.mode,
            "pid": os.getpid(),
            "hostname": socket.gethostname(),
            "started_at": now_iso(),
        }
        flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL
        descriptor: int | None = None
        for attempt in range(2):
            try:
                descriptor = os.open(self.path, flags, 0o600)
                break
            except FileExistsError as error:
                owner = "unknown"
                existing: Mapping[str, Any] = {}
                try:
                    value = json.loads(self.path.read_text(encoding="utf-8"))
                    if isinstance(value, dict):
                        existing = value
                    owner = f"run={existing.get('run_id') or 'unknown'}, pid={existing.get('pid') or 'unknown'}"
                except (OSError, ValueError, TypeError):
                    pass
                if attempt == 0 and self._recover_stale_same_host_lock(existing):
                    continue
                raise ProjectLockError(
                    "This project already has an active workflow lock "
                    f"({owner})."
                ) from error
        if descriptor is None:
            raise ProjectLockError("Could not acquire the project workflow lock")
        try:
            with os.fdopen(descriptor, "w", encoding="utf-8", newline="\n") as handle:
                json.dump(payload, handle, indent=2, ensure_ascii=False, sort_keys=True)
                handle.write("\n")
                handle.flush()
                os.fsync(handle.fileno())
        except Exception:
            self.path.unlink(missing_ok=True)
            raise
        self._owned = True
        return self

    def release(self) -> None:
        if not self._owned:
            return
        try:
            existing = json.loads(self.path.read_text(encoding="utf-8"))
        except (OSError, ValueError, TypeError):
            existing = {}
        if existing.get("owner_token") != self.owner_token:
            raise ProjectLockError("Refused to release a workflow lock owned by another process")
        self.path.unlink(missing_ok=True)
        self._owned = False

    def __enter__(self) -> "ProjectWorkflowLock":
        return self.acquire()

    def __exit__(self, exc_type: object, exc: object, traceback: object) -> None:
        self.release()
