"""Local, provenance-preserving adapter for the official ASAP executable."""

from __future__ import annotations

import csv
import hashlib
import json
import re
import shutil
import subprocess
from dataclasses import asdict, dataclass
from datetime import datetime
from pathlib import Path

from .marker_qc import read_fasta
from .provider_attempt import new_attempt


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
            for line in text.splitlines():
                if re.search(r"\b(?:ASAP|version)\b.*?\d+\.\d+", line, re.I):
                    return line.strip()[:300]
    return "unknown"


def _partition_files(directory: Path, source: Path, ids: tuple[str, ...]) -> tuple[str, ...]:
    """ASAP -a emits headerless 'identifier , group' rows for each ranked partition."""
    if not ids or len(set(ids)) != len(ids):
        raise ValueError("ASAP input must contain unique IDs")
    pattern = re.compile(re.escape(source.name) + r"\.Partition_([1-9][0-9]*)\.csv")
    ranked = {int(match[1]): p for p in directory.iterdir() if (match := pattern.fullmatch(p.name))}
    if 1 not in ranked or sorted(ranked) != list(range(1, len(ranked) + 1)):
        raise ValueError("Missing or incomplete ranked ASAP partition CSV files")
    for path in ranked.values():
        if path.is_symlink() or not path.is_file():
            raise ValueError("Invalid ASAP partition file")
        seen = set()
        with path.open(encoding="utf-8-sig", newline="") as handle:
            for row in csv.reader(handle, strict=True):
                if len(row) != 2 or not re.fullmatch(r"[1-9][0-9]*", row[1].strip()):
                    raise ValueError("Invalid ASAP partition row")
                identifier = row[0].strip()
                if not identifier or identifier in seen:
                    raise ValueError("Empty or duplicate ASAP identifier")
                seen.add(identifier)
        if seen != set(ids):
            raise ValueError("ASAP partition does not match alignment identifiers")
    return tuple(str(ranked[k]) for k in sorted(ranked))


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
    before = hashlib.sha256(source.read_bytes()).hexdigest()
    ids = tuple(record.identifier for record in read_fasta(source))
    destination = new_attempt(output_dir)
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
        completed = subprocess.run(command, cwd=destination, text=True, capture_output=True, check=False)
        stdout_path.write_text(completed.stdout, encoding="utf-8")
        stderr_path.write_text(completed.stderr, encoding="utf-8")
        outputs = ()
        message = "ASAP returned a non-zero exit code"
        if completed.returncode == 0:
            try:
                if hashlib.sha256(source.read_bytes()).hexdigest() != before:
                    raise ValueError("ASAP alignment changed during execution")
                outputs = _partition_files(destination, source, ids)
                message = "Validated ranked ASAP partitions"
            except (OSError, ValueError, csv.Error) as error:
                message = f"ASAP output failed the partition contract: {error}"
        ended = datetime.now().astimezone().isoformat(timespec="milliseconds")
        result = AsapResult(
            "COMPLETED" if outputs else "FAILED",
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
            message,
        )
    manifest_path.write_text(
        json.dumps({
            **result.to_dict(), "alignment_sha256": before,
            "executable_sha256": hashlib.sha256(Path(selected).read_bytes()).hexdigest() if selected else None,
        }, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return result, manifest_path
