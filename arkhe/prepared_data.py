"""Verified prepared-data packages, run reuse, and explicit project cloning."""

from __future__ import annotations

import hashlib
import json
import shutil
from dataclasses import replace
from pathlib import Path
from typing import Mapping

from .artifact_registry import sha256_file
from .project import ProjectRun, ProjectStore, make_project_id, now_iso, write_json_atomic
from .project_scope import ProjectScope


class PreparedDataError(RuntimeError):
    pass


ALLOWED_FILES = {
    "concatenated_matrix",
    "partition_file",
    "taxa",
    "rooting_metadata",
    "gene_coverage",
    "missingness",
}


def export_prepared_dataset(
    store: ProjectStore,
    output_dir: str | Path,
    files: Mapping[str, str | Path],
    *,
    source_run_id: str,
    dataset_label: str,
) -> Path:
    scope = ProjectScope(store.project_root)
    destination = scope.require(
        output_dir, purpose="prepared dataset export"
    )
    unexpected = set(files) - ALLOWED_FILES
    required = {"concatenated_matrix", "partition_file", "taxa", "rooting_metadata"}
    if unexpected or required - set(files):
        raise PreparedDataError(
            f"Invalid prepared dataset file set; unexpected={sorted(unexpected)}, "
            f"missing={sorted(required - set(files))}"
        )
    prepared_files: dict[str, tuple[Path, Path]] = {}
    for role, raw_path in files.items():
        source = scope.require(
            raw_path,
            purpose=f"prepared dataset source {role}",
        )
        if not source.is_file() or source.stat().st_size == 0:
            raise PreparedDataError(f"Prepared dataset source is missing or empty: {source}")
        target = scope.require(
            destination / source.name,
            purpose=f"prepared dataset export {role}",
        )
        prepared_files[role] = (source, target)
    manifest_path = scope.require(
        destination / "prepared_dataset_manifest.json",
        purpose="prepared dataset manifest",
    )
    source_hashes = {
        role: sha256_file(source)
        for role, (source, _target) in prepared_files.items()
    }

    def existing_export_matches(path: Path) -> bool:
        if not path.is_file():
            return False
        try:
            document = validate_prepared_dataset(path)
        except (OSError, PreparedDataError):
            return False
        entries = document.get("files", {})
        return (
            document.get("project_id") == store.load().project_id
            and document.get("source_run_id") == source_run_id
            and document.get("dataset_label") == dataset_label
            and isinstance(entries, dict)
            and set(entries) == set(source_hashes)
            and all(
                isinstance(entries.get(role), dict)
                and entries[role].get("source_sha256") == digest
                for role, digest in source_hashes.items()
            )
        )

    if destination.exists():
        if existing_export_matches(manifest_path):
            return manifest_path
        revision_digest = hashlib.sha256(
            json.dumps(
                {
                    "source_run_id": source_run_id,
                    "dataset_label": dataset_label,
                    "files": source_hashes,
                },
                sort_keys=True,
                separators=(",", ":"),
            ).encode("utf-8")
        ).hexdigest()[:12]
        destination = scope.require(
            destination.with_name(
                f"{destination.name}_revision_{revision_digest}"
            ),
            purpose="prepared dataset revision export",
        )
        manifest_path = scope.require(
            destination / "prepared_dataset_manifest.json",
            purpose="prepared dataset revision manifest",
        )
        prepared_files = {
            role: (
                source,
                scope.require(
                    destination / source.name,
                    purpose=f"prepared dataset revision export {role}",
                ),
            )
            for role, (source, _target) in prepared_files.items()
        }
        if destination.exists():
            if existing_export_matches(manifest_path):
                return manifest_path
            raise PreparedDataError(
                "Prepared dataset revision path already exists but does not "
                f"match its content hash: {destination}"
            )

    destination.mkdir(parents=True, exist_ok=False)
    entries: dict[str, dict[str, str]] = {}
    for role, (source, target) in prepared_files.items():
        target = scope.require(target, purpose=f"prepared dataset export {role}")
        shutil.copy2(source, target)
        entries[role] = {
            "path": target.name,
            "sha256": sha256_file(target),
            "source_path": source.relative_to(store.project_root).as_posix(),
            "source_sha256": source_hashes[role],
        }
    manifest = {
        "schema_version": 1,
        "project_id": store.load().project_id,
        "source_run_id": source_run_id,
        "dataset_label": dataset_label,
        "created_at": now_iso(),
        "files": entries,
        "contains_tree_results": False,
    }
    return write_json_atomic(manifest_path, manifest)


def validate_prepared_dataset(manifest_path: str | Path) -> dict[str, object]:
    from .project import read_json_object

    path = Path(manifest_path).expanduser().resolve()
    if path.name != "prepared_dataset_manifest.json" or not path.is_file():
        raise PreparedDataError("Only an ARKHE/legacy TreeWeaver prepared_dataset_manifest.json may be imported")
    document = read_json_object(path)
    if int(document.get("schema_version", 0)) != 1:
        raise PreparedDataError("Unsupported prepared dataset schema")
    if document.get("contains_tree_results") is not False:
        raise PreparedDataError("Prepared dataset package must not contain tree results")
    files = document.get("files")
    if not isinstance(files, dict):
        raise PreparedDataError("Prepared dataset manifest files must be an object")
    required = {"concatenated_matrix", "partition_file", "taxa", "rooting_metadata"}
    if required - set(files) or set(files) - ALLOWED_FILES:
        raise PreparedDataError("Prepared dataset manifest has missing or unsupported roles")
    for role, value in files.items():
        if not isinstance(value, dict):
            raise PreparedDataError(f"Invalid manifest entry: {role}")
        candidate = (path.parent / str(value.get("path") or "")).resolve()
        try:
            candidate.relative_to(path.parent)
        except ValueError as error:
            raise PreparedDataError(f"Prepared dataset path escapes package: {role}") from error
        expected = str(value.get("sha256") or "")
        if not candidate.is_file() or not expected or sha256_file(candidate) != expected:
            raise PreparedDataError(f"Prepared dataset hash verification failed: {role}")
    return document


def create_run_from_prepared_dataset(
    store: ProjectStore,
    manifest_path: str | Path,
    *,
    result_label: str,
    source_run_id: str = "",
) -> ProjectRun:
    manifest = validate_prepared_dataset(manifest_path)
    if str(manifest.get("project_id")) != store.load().project_id:
        raise PreparedDataError("Prepared dataset belongs to another project")
    run = store.create_run(
        overrides={
            "task_source": "reuse_prepared",
            "result_label": result_label,
            "prepared_dataset_manifest": str(Path(manifest_path).resolve()),
            "prepared_source_run_id": source_run_id or str(manifest.get("source_run_id") or ""),
            "tree_results_reused": False,
        }
    )
    scope = ProjectScope(store.project_root)
    selection_path = scope.require(
        scope.require(run.run_dir, purpose="prepared-data run directory")
        / "prepared_data_selection.json",
        purpose="prepared-data selection record",
    )
    write_json_atomic(
        selection_path,
        {
            "schema_version": 1,
            "manifest": str(Path(manifest_path).resolve()),
            "manifest_hash": sha256_file(Path(manifest_path).resolve()),
            "result_label": result_label,
            "tree_results_reused": False,
        },
    )
    return run


def register_independent_project_clone(
    clone_root: str | Path,
    *,
    expected_original_project_id: str,
    source_path: str | Path,
) -> str:
    """Assign an explicit new identity to an already copied project directory."""
    store = ProjectStore(clone_root)
    project = store.load()
    if project.project_id != expected_original_project_id:
        raise PreparedDataError("Copied project identity does not match the expected original")
    new_id = make_project_id()
    scope = ProjectScope(store.project_root)
    old_runs = scope.require(store.runs_dir, purpose="cloned project runs directory")
    archived_runs = scope.require(
        "logs/clone_source_runs",
        purpose="clone source-run archive",
    )
    clone_origin = scope.require(
        "logs/clone_origin.json",
        purpose="clone origin record",
    )
    if old_runs.is_dir() and any(old_runs.iterdir()):
        if archived_runs.exists():
            raise PreparedDataError("Clone source-run archive already exists")
        archived_runs.parent.mkdir(parents=True, exist_ok=True)
        old_runs = scope.require(old_runs, purpose="cloned project runs directory")
        archived_runs = scope.require(
            archived_runs,
            purpose="clone source-run archive",
        )
        shutil.move(str(old_runs), str(archived_runs))
    old_runs = scope.require(old_runs, purpose="new cloned project runs directory")
    old_runs.mkdir(parents=True, exist_ok=True)
    cloned = replace(
        project,
        project_id=new_id,
        last_run_id=None,
        updated_at=now_iso(),
    )
    store.save(cloned)
    write_json_atomic(
        clone_origin,
        {
            "schema_version": 1,
            "source_project_id": expected_original_project_id,
            "source_path": str(Path(source_path).expanduser().resolve()),
            "new_project_id": new_id,
            "registered_at": now_iso(),
            "historical_runs_archived": archived_runs.is_dir(),
        },
    )
    return new_id
