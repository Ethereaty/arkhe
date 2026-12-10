"""Independent external-process execution for ML/BI tasks."""

from __future__ import annotations

import subprocess
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Iterable, Mapping

@dataclass(frozen=True)
class CommandTask:
    task_id: str
    command: tuple[str, ...]
    cwd: Path
    stdout_path: Path
    stderr_path: Path
    expected_outputs: tuple[Path, ...] = ()
    expected_globs: tuple[str, ...] = ()
    completion_log_paths: tuple[Path, ...] = ()
    completion_markers: tuple[str, ...] = ()


@dataclass(frozen=True)
class CommandResult:
    task_id: str
    command: tuple[str, ...]
    cwd: Path
    stdout_path: Path
    stderr_path: Path
    returncode: int
    started_at: str
    ended_at: str
    expected_outputs_present: bool
    completion_marker_found: bool
    succeeded: bool
    warnings: tuple[str, ...]


def run_command_task(task: CommandTask) -> CommandResult:
    task.cwd.mkdir(parents=True, exist_ok=True)
    task.stdout_path.parent.mkdir(parents=True, exist_ok=True)
    task.stderr_path.parent.mkdir(parents=True, exist_ok=True)
    started = datetime.now().astimezone().isoformat(timespec="milliseconds")
    with task.stdout_path.open("w", encoding="utf-8", newline="\n") as stdout_handle, task.stderr_path.open(
        "w", encoding="utf-8", newline="\n"
    ) as stderr_handle:
        completed = subprocess.run(
            list(task.command),
            cwd=task.cwd,
            stdin=subprocess.DEVNULL,
            stdout=stdout_handle,
            stderr=stderr_handle,
            check=False,
            text=True,
        )
    ended = datetime.now().astimezone().isoformat(timespec="milliseconds")
    warnings: list[str] = []
    outputs_ok = True
    for path in task.expected_outputs:
        if not path.is_file() or path.stat().st_size == 0:
            outputs_ok = False
            warnings.append(f"missing or empty expected output: {path}")
    for pattern in task.expected_globs:
        matches = tuple(path for path in task.cwd.glob(pattern) if path.is_file() and path.stat().st_size > 0)
        if not matches:
            outputs_ok = False
            warnings.append(f"missing or empty expected output glob: {pattern}")
    log_text = ""
    for path in (task.stdout_path, task.stderr_path, *task.completion_log_paths):
        if path.is_file():
            log_text += path.read_text(encoding="utf-8", errors="replace") + "\n"
    marker_ok = (
        True
        if not task.completion_markers
        else any(marker.lower() in log_text.lower() for marker in task.completion_markers)
    )
    if not marker_ok:
        warnings.append("normal completion marker not found")
    if completed.returncode != 0:
        warnings.append(f"non-zero exit code: {completed.returncode}")
    succeeded = completed.returncode == 0 and outputs_ok and marker_ok
    return CommandResult(
        task_id=task.task_id,
        command=task.command,
        cwd=task.cwd,
        stdout_path=task.stdout_path,
        stderr_path=task.stderr_path,
        returncode=completed.returncode,
        started_at=started,
        ended_at=ended,
        expected_outputs_present=outputs_ok,
        completion_marker_found=marker_ok,
        succeeded=succeeded,
        warnings=tuple(warnings),
    )


def run_parallel_commands(
    tasks: Iterable[CommandTask],
) -> Mapping[str, CommandResult]:
    values = tuple(tasks)
    if len({task.task_id for task in values}) != len(values):
        raise ValueError("parallel task IDs must be unique")
    with ThreadPoolExecutor(max_workers=max(1, len(values))) as executor:
        futures = {executor.submit(run_command_task, task): task.task_id for task in values}
        return {task_id: future.result() for future, task_id in futures.items()}
