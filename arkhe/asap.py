"""Local, provenance-preserving adapter for the official ASAP executable."""

from __future__ import annotations

import json
import shutil
import subprocess
from dataclasses import asdict, dataclass
from datetime import datetime
from pathlib import Path


ASAP_DISTANCE_MODELS = {
    "K2P": 0,
    "JC69": 1,
    "TN93": 2,
    "P_DISTANCE": 3,
}


@dataclass(frozen=True)
class AsapResult:
    state: str
    command: tuple[str, ...]
    executable: str
    executable_version: str
    distance_model: str
    started_at: str
    ended_at: str
    exit_code: int | None
    output_files: tuple[str, ...]
    stdout_path: str
    stderr_path: str
    message: str
    scientific_scope: str = (
        "Exploratory single-locus candidate partitions; not a taxonomic conclusion."
    )

    def to_dict(self) -> dict[str, object]:
        return {"schema_version": 1, **asdict(self)}


def find_asap_executable(configured: str = "") -> str | None:
    if configured:
        candidate = Path(configured).expanduser()
        if candidate.is_file() and candidate.stat().st_mode & 0o111:
            return str(candidate.resolve())
        return None
    return shutil.which("asap")


def _version(executable: str) -> str:
    for flag in ("--version", "-h"):
        try:
            completed = subprocess.run(
                [executable, flag],
                text=True,
                capture_output=True,
                check=False,
                timeout=8,
            )
        except (OSError, subprocess.TimeoutExpired):
            continue
        text = (completed.stdout or completed.stderr).strip()
        if text:
            return text.splitlines()[0][:300]
    return "unknown"


def run_asap(
    aligned_fasta: str | Path,
    output_dir: str | Path,
    *,
    executable: str = "",
    distance_model: str = "K2P",
) -> tuple[AsapResult, Path]:
    """Run official local ASAP; never submits sequences to a web service."""
    source = Path(aligned_fasta).expanduser().resolve()
    if not source.is_file() or source.stat().st_size == 0:
        raise FileNotFoundError(f"ASAP input alignment is missing or empty: {source}")
    destination = Path(output_dir).expanduser().resolve()
    destination.mkdir(parents=True, exist_ok=True)
    stdout_path = destination / "asap.stdout.log"
    stderr_path = destination / "asap.stderr.log"
    manifest_path = destination / "asap_result.json"
    selected = find_asap_executable(executable)
    if distance_model not in ASAP_DISTANCE_MODELS:
        raise ValueError(f"Unsupported ASAP distance model: {distance_model}")
    started = datetime.now().astimezone().isoformat(timespec="milliseconds")
    if selected is None:
        result = AsapResult(
            "BLOCKED_TOOL_MISSING", (), executable or "asap", "not_found",
            distance_model, started, started, None, (), str(stdout_path),
            str(stderr_path), "Local ASAP executable was not found",
        )
    else:
        command = (
            selected,
            "-d",
            str(ASAP_DISTANCE_MODELS[distance_model]),
            "-a",
            "-o",
            str(destination),
            str(source),
        )
        completed = subprocess.run(command, text=True, capture_output=True, check=False)
        stdout_path.write_text(completed.stdout, encoding="utf-8")
        stderr_path.write_text(completed.stderr, encoding="utf-8")
        outputs = tuple(
            str(path)
            for path in sorted(destination.iterdir())
            if path.is_file() and path not in {manifest_path}
        )
        ended = datetime.now().astimezone().isoformat(timespec="milliseconds")
        result = AsapResult(
            "COMPLETED" if completed.returncode == 0 else "FAILED",
            command,
            selected,
            _version(selected),
            distance_model,
            started,
            ended,
            completed.returncode,
            outputs,
            str(stdout_path),
            str(stderr_path),
            "ASAP completed" if completed.returncode == 0 else "ASAP returned a non-zero exit code",
        )
    manifest_path.write_text(
        json.dumps(result.to_dict(), ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return result, manifest_path
