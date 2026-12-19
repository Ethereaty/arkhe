"""Strict local IQ-TREE adapter for one COI AnalysisInstance.

The adapter deliberately accepts an alignment artifact identifier and a
DatasetSnapshot tip set.  These values are persisted beside the tree so that a
downstream tree-based delimitation node does not silently consume an imported
or unrelated tree.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import shutil
import subprocess
from dataclasses import asdict, dataclass
from datetime import datetime
from pathlib import Path

from .provider_attempt import new_attempt, reported_seed
from typing import Iterable

from Bio import Phylo

from .configuration import resolve_tool
from .marker_qc import read_fasta


COI_TREE_MANIFEST = "coi_tree_result.json"
COI_TREE_SCIENTIFIC_SCOPE = (
    "Single-locus COI maximum-likelihood tree generated for exploratory "
    "species-delimitation hypotheses; not a taxonomic conclusion."
)


def _now() -> str:
    return datetime.now().astimezone().isoformat(timespec="milliseconds")


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


@dataclass(frozen=True)
class TreeValidation:
    tree_format: str
    tip_ids: tuple[str, ...]
    expected_tip_ids: tuple[str, ...]
    branch_length_count: int
    branch_length_unit: str
    passed: bool
    message: str

    def to_dict(self) -> dict[str, object]:
        return asdict(self)


@dataclass(frozen=True)
class CoiTreeResult:
    state: str
    analysis_id: str
    dataset_id: str
    alignment_artifact_id: str
    alignment_path: str
    alignment_sha256: str
    expected_sequence_ids: tuple[str, ...]
    command: tuple[str, ...]
    executable: str
    executable_version: str
    model: str
    seed: int
    threads: str
    ufboot: int
    started_at: str
    ended_at: str
    exit_code: int | None
    tree_path: str
    tree_sha256: str
    tree_format: str
    tip_ids: tuple[str, ...]
    branch_length_unit: str
    output_files: tuple[str, ...]
    stdout_path: str
    stderr_path: str
    message: str
    requested_threads: str = ""
    reported_seed: int | None = None
    scientific_scope: str = COI_TREE_SCIENTIFIC_SCOPE
    producer: str = "arkhe.coi_tree.run_coi_ml_tree"

    def to_dict(self) -> dict[str, object]:
        return {"schema_version": 1, **asdict(self)}


def _validated_identifiers(values: Iterable[str], *, field: str) -> tuple[str, ...]:
    identifiers = tuple(str(value).strip() for value in values)
    if not identifiers or any(not value for value in identifiers):
        raise ValueError(f"{field} must contain non-empty identifiers")
    if len(identifiers) != len(set(identifiers)):
        raise ValueError(f"{field} must contain unique identifiers")
    return identifiers


def validate_coi_tree(
    tree_path: str | Path,
    expected_sequence_ids: Iterable[str],
    *,
    tree_format: str = "newick",
) -> TreeValidation:
    """Require exact tips and finite, non-negative lengths on every tree edge."""
    path = Path(tree_path).expanduser().resolve()
    expected = _validated_identifiers(
        expected_sequence_ids,
        field="expected_sequence_ids",
    )
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"COI tree is missing or empty: {path}")
    try:
        tree = Phylo.read(str(path), tree_format)
    except Exception as error:
        raise ValueError(f"Could not parse COI tree as {tree_format}: {path}") from error
    terminals = tree.get_terminals()
    tips = tuple(str(terminal.name or "").strip() for terminal in terminals)
    if not tips or any(not value for value in tips):
        raise ValueError("COI tree contains an unnamed tip")
    if len(tips) != len(set(tips)):
        raise ValueError("COI tree tip identifiers must be unique")
    if set(tips) != set(expected):
        missing = sorted(set(expected) - set(tips))
        extra = sorted(set(tips) - set(expected))
        raise ValueError(
            "COI tree tips do not match DatasetSnapshot "
            f"(missing={missing}, extra={extra})"
        )
    branches = [clade for clade in tree.find_clades() if clade is not tree.root]
    if not branches:
        raise ValueError("COI tree does not contain any branches")
    missing_lengths = [
        str(clade.name or "<internal>")
        for clade in branches
        if clade.branch_length is None
    ]
    if missing_lengths:
        raise ValueError(
            "COI tree is topology-only; branch lengths are missing for "
            + ", ".join(missing_lengths[:10])
        )
    invalid_lengths = [
        str(clade.name or "<internal>")
        for clade in branches
        if clade.branch_length is not None
        and (
            not math.isfinite(float(clade.branch_length))
            or float(clade.branch_length) < 0
        )
    ]
    if invalid_lengths:
        raise ValueError(
            "COI tree contains invalid branch lengths for "
            + ", ".join(invalid_lengths[:10])
        )
    return TreeValidation(
        tree_format=tree_format,
        tip_ids=tips,
        expected_tip_ids=expected,
        branch_length_count=len(branches),
        branch_length_unit="expected_substitutions_per_site",
        passed=True,
        message="Tree tips and branch lengths satisfy the COI tree contract",
    )


def find_iqtree_executable(configured: str = "") -> str | None:
    """Resolve a configured executable or the existing ARKHE IQ-TREE config."""
    if configured:
        candidate = Path(configured).expanduser()
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return str(candidate.resolve())
        found = shutil.which(configured)
        return str(Path(found).resolve()) if found else None
    selected = resolve_tool("iqtree")
    return str(selected) if selected is not None else None


def _tool_version(executable: str) -> str:
    for flag in ("--version", "-version", "-h"):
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


def _write_result(path: Path, result: CoiTreeResult) -> Path:
    path.write_text(
        json.dumps(result.to_dict(), ensure_ascii=False, indent=2, sort_keys=True)
        + "\n",
        encoding="utf-8",
    )
    return path


def run_coi_ml_tree(
    aligned_fasta: str | Path,
    output_dir: str | Path,
    *,
    analysis_id: str,
    dataset_id: str,
    alignment_artifact_id: str,
    expected_sequence_ids: Iterable[str],
    executable: str = "",
    model: str = "MFP",
    seed: int = 12345,
    threads: str | int = "AUTO",
    ufboot: int = 1000,
) -> tuple[CoiTreeResult, Path]:
    """Generate and validate the current analysis' COI ML tree locally."""
    if not str(analysis_id).strip():
        raise ValueError("analysis_id cannot be empty")
    if not str(dataset_id).strip():
        raise ValueError("dataset_id cannot be empty")
    if not str(alignment_artifact_id).strip():
        raise ValueError("alignment_artifact_id cannot be empty")
    expected = _validated_identifiers(
        expected_sequence_ids,
        field="expected_sequence_ids",
    )
    source = Path(aligned_fasta).expanduser().resolve()
    if not source.is_file() or source.stat().st_size == 0:
        raise FileNotFoundError(f"COI alignment is missing or empty: {source}")
    records = read_fasta(source)
    identifiers = _validated_identifiers(
        (record.identifier for record in records),
        field="alignment identifiers",
    )
    if set(identifiers) != set(expected):
        missing = sorted(set(expected) - set(identifiers))
        extra = sorted(set(identifiers) - set(expected))
        raise ValueError(
            "COI alignment does not match DatasetSnapshot "
            f"(missing={missing}, extra={extra})"
        )
    if len({len(record.sequence) for record in records}) != 1:
        raise ValueError("COI ML tree input must be an equal-length alignment")
    if not str(model).strip():
        raise ValueError("IQ-TREE model cannot be empty")
    try:
        selected_seed = int(seed)
    except (TypeError, ValueError) as error:
        raise ValueError("IQ-TREE seed must be an integer") from error
    selected_threads = str(threads).strip()
    if not selected_threads:
        raise ValueError("IQ-TREE threads cannot be empty")
    try:
        selected_ufboot = int(ufboot)
    except (TypeError, ValueError) as error:
        raise ValueError("IQ-TREE ultrafast-bootstrap count must be an integer") from error
    if selected_ufboot != 0 and selected_ufboot < 1000:
        raise ValueError(
            "IQ-TREE ultrafast-bootstrap count must be 0 (disabled) or at least 1000"
        )

    destination = new_attempt(output_dir)
    manifest_path = destination / COI_TREE_MANIFEST
    stdout_path = destination / "coi_tree.stdout.log"
    stderr_path = destination / "coi_tree.stderr.log"
    prefix = destination / "coi_ml"
    tree_path = Path(f"{prefix}.treefile")
    alignment_hash = _sha256(source)
    started = _now()
    selected = find_iqtree_executable(executable)
    if selected is None:
        stdout_path.write_text("", encoding="utf-8")
        stderr_path.write_text(
            "IQ-TREE was not executed because no local executable was found.\n",
            encoding="utf-8",
        )
        result = CoiTreeResult(
            state="BLOCKED_TOOL_MISSING",
            analysis_id=str(analysis_id),
            dataset_id=str(dataset_id),
            alignment_artifact_id=str(alignment_artifact_id),
            alignment_path=str(source),
            alignment_sha256=alignment_hash,
            expected_sequence_ids=expected,
            command=(),
            executable=executable or "iqtree3/iqtree2/iqtree",
            executable_version="not_found",
            model=str(model),
            seed=selected_seed,
            threads=selected_threads,
            ufboot=selected_ufboot,
            started_at=started,
            ended_at=started,
            exit_code=None,
            tree_path=str(tree_path),
            tree_sha256="",
            tree_format="newick",
            tip_ids=(),
            branch_length_unit="expected_substitutions_per_site",
            output_files=(str(stdout_path), str(stderr_path)),
            stdout_path=str(stdout_path),
            stderr_path=str(stderr_path),
            message="Local IQ-TREE executable was not found",
        )
        return result, _write_result(manifest_path, result)

    version = _tool_version(selected)
    if selected_threads == "AUTO" and any(
        marker in version.casefold() for marker in ("single-core", "sequential version")
    ):
        selected_threads = "1"
    command_values = [
        selected,
        "-s",
        str(source),
        "-m",
        str(model),
        "-T",
        selected_threads,
        "--seed",
        str(selected_seed),
    ]
    if selected_ufboot:
        command_values.extend(("-B", str(selected_ufboot)))
    command_values.extend(
        (
            "--prefix",
            str(prefix),
            "--redo",
        )
    )
    command = tuple(command_values)
    completed = subprocess.run(command, cwd=destination, text=True, capture_output=True, check=False)
    stdout_path.write_text(completed.stdout, encoding="utf-8")
    stderr_path.write_text(completed.stderr, encoding="utf-8")
    state = "FAILED"
    message = "IQ-TREE returned a non-zero exit code"
    tree_hash = ""
    tips: tuple[str, ...] = ()
    if completed.returncode == 0:
        try:
            if tree_path.is_symlink() or _sha256(source) != alignment_hash:
                raise ValueError("Unexpected tree link or input changed during IQ-TREE execution")
            validation = validate_coi_tree(tree_path, expected)
        except (FileNotFoundError, ValueError) as error:
            message = f"IQ-TREE output failed the COI tree contract: {error}"
        else:
            state = "COMPLETED"
            message = validation.message
            tree_hash = _sha256(tree_path)
            tips = validation.tip_ids
    outputs = tuple(
        str(path)
        for path in sorted(destination.iterdir())
        if path.is_file() and path != manifest_path
    )
    result = CoiTreeResult(
        state=state,
        analysis_id=str(analysis_id),
        dataset_id=str(dataset_id),
        alignment_artifact_id=str(alignment_artifact_id),
        alignment_path=str(source),
        alignment_sha256=alignment_hash,
        expected_sequence_ids=expected,
        command=command,
        executable=selected,
        executable_version=version,
        requested_threads=str(threads),
        reported_seed=reported_seed(completed.stdout + "\n" + completed.stderr),
        model=str(model),
        seed=selected_seed,
        threads=selected_threads,
        ufboot=selected_ufboot,
        started_at=started,
        ended_at=_now(),
        exit_code=completed.returncode,
        tree_path=str(tree_path),
        tree_sha256=tree_hash,
        tree_format="newick",
        tip_ids=tips,
        branch_length_unit="expected_substitutions_per_site",
        output_files=outputs,
        stdout_path=str(stdout_path),
        stderr_path=str(stderr_path),
        message=message,
    )
    return result, _write_result(manifest_path, result)
