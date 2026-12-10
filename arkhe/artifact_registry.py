"""Persistent artifact registry, discovery, validation, and invalidation rules."""

from __future__ import annotations

import csv
import hashlib
import json
import re
import shutil
from dataclasses import replace
from datetime import datetime
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from .artifacts import (
    ARTIFACT_SCHEMA_VERSION,
    SEQUENCE_ARTIFACT_TYPES,
    Artifact,
    ArtifactClass,
    ArtifactCounts,
    ArtifactQuery,
    ArtifactSelection,
    ArtifactStatus,
    TaxonScope,
    artifact_counts,
)
from .project import ProjectConfig, ProjectStore, now_iso, read_json_object, write_json_atomic
from .project_scope import ProjectScope, ProjectScopeError


REGISTRY_SCHEMA_VERSION = 1
REGISTRY_FILE_NAME = "artifact_registry.json"
INDEX_TSV_NAME = "artifact_index.tsv"
INDEX_MD_NAME = "artifact_index.md"
STABLE_TAXON_ID_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")
DNA_SYMBOLS = frozenset("ACGTURYSWKMBDHVN?-")


class ArtifactRegistryError(RuntimeError):
    pass


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def successful_artifact_parameters(
    parameters: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Attach fresh, explicit success provenance to a produced artifact.

    A microsecond timestamp is intentional: a retry can invalidate and
    reproduce byte-identical output within the same millisecond.  The registry
    uses this value to distinguish that fresh successful production event from
    merely rediscovering an older stale file.
    """
    return {
        **dict(parameters or {}),
        "provenance_verified": True,
        "producer_succeeded_at": datetime.now().astimezone().isoformat(
            timespec="microseconds"
        ),
    }


def project_identifier(project: ProjectConfig) -> str:
    return project.project_id


def stable_artifact_id(
    project_id: str,
    run_id: str,
    artifact_type: str,
    gene: str,
    path: str,
    output_hash: str,
) -> str:
    value = "\0".join((project_id, run_id, artifact_type, gene, path, output_hash))
    return "art_" + hashlib.sha256(value.encode("utf-8")).hexdigest()[:24]


def project_path_value(path: Path, project_root: Path) -> str:
    resolved = path.expanduser().resolve()
    try:
        return resolved.relative_to(project_root.resolve()).as_posix()
    except ValueError:
        return str(resolved)


def resolve_artifact_path(path_value: str, project_root: Path) -> Path:
    path = Path(path_value).expanduser()
    return path.resolve() if path.is_absolute() else (project_root / path).resolve()


def _json_safe(value: Any) -> Any:
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, Mapping):
        return {str(key): _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [_json_safe(item) for item in value]
    return value


class ArtifactRegistry:
    """One run-owned index that may reference immutable artifacts from older runs."""

    def __init__(
        self,
        project_root: str | Path,
        run_id: str,
        registry_path: str | Path | None = None,
        project_id: str = "",
    ) -> None:
        self.scope = ProjectScope(Path(project_root))
        self.project_root = self.scope.project_root
        self.run_id = str(run_id)
        requested_registry_path = (
            Path(registry_path).expanduser()
            if registry_path
            else self.project_root / "runs" / self.run_id / REGISTRY_FILE_NAME
        )
        self.registry_path = self._require_project_path(
            requested_registry_path,
            purpose="artifact registry",
        )
        self.project_id = project_id
        self._artifacts: dict[str, Artifact] = {}

    def _require_project_path(
        self,
        path: str | Path,
        *,
        purpose: str,
    ) -> Path:
        try:
            return self.scope.require(path, purpose=purpose)
        except ProjectScopeError as error:
            raise ArtifactRegistryError(str(error)) from error

    @property
    def artifacts(self) -> tuple[Artifact, ...]:
        return tuple(self._artifacts.values())

    @property
    def counts(self) -> ArtifactCounts:
        return artifact_counts(self.artifacts)

    def resolve_path(self, artifact: Artifact) -> Path:
        return resolve_artifact_path(artifact.path, self.project_root)

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": REGISTRY_SCHEMA_VERSION,
            "artifact_schema_version": ARTIFACT_SCHEMA_VERSION,
            "project_id": self.project_id,
            "run_id": self.run_id,
            "generated_at": now_iso(),
            "artifacts": [
                artifact.to_dict()
                for artifact in sorted(self.artifacts, key=lambda item: item.artifact_id)
            ],
        }

    def save(self) -> Path:
        path = self._require_project_path(
            self.registry_path,
            purpose="artifact registry write",
        )
        return write_json_atomic(path, self.to_dict())

    @classmethod
    def load(
        cls,
        project_root: str | Path,
        run_id: str,
        registry_path: str | Path | None = None,
        project_id: str = "",
    ) -> "ArtifactRegistry":
        registry = cls(project_root, run_id, registry_path, project_id)
        if not registry.registry_path.is_file():
            return registry
        value = read_json_object(registry.registry_path)
        if int(value.get("schema_version", 0)) != REGISTRY_SCHEMA_VERSION:
            raise ArtifactRegistryError(
                f"Unsupported artifact registry schema: {value.get('schema_version')}"
            )
        stored_project = str(value.get("project_id") or "")
        if registry.project_id and stored_project and stored_project != registry.project_id:
            raise ArtifactRegistryError("Artifact registry belongs to a different project")
        registry.project_id = registry.project_id or stored_project
        raw_artifacts = value.get("artifacts", [])
        if not isinstance(raw_artifacts, list):
            raise ArtifactRegistryError("artifact_registry.json artifacts must be a list")
        for raw in raw_artifacts:
            if isinstance(raw, dict):
                artifact = Artifact.from_dict(raw)
                if registry.project_id and artifact.project_id != registry.project_id:
                    raise ArtifactRegistryError(
                        f"Artifact {artifact.artifact_id} belongs to another project"
                    )
                registry._artifacts[artifact.artifact_id] = artifact
        return registry

    def merge_registry(self, other: "ArtifactRegistry") -> None:
        if self.project_id and other.project_id and self.project_id != other.project_id:
            raise ArtifactRegistryError("Cannot merge artifacts from different projects")
        for artifact in other.artifacts:
            if artifact.run_id not in {other.run_id, "project"}:
                continue
            if not self.project_id or artifact.project_id == self.project_id:
                self._artifacts.setdefault(artifact.artifact_id, artifact)

    def register_file(
        self,
        path: str | Path,
        artifact_type: str,
        artifact_class: ArtifactClass,
        producer_step: str,
        gene: str = "",
        taxon_scope: TaxonScope = TaxonScope.NOT_APPLICABLE,
        source_artifact_ids: Iterable[str] = (),
        input_hashes: Mapping[str, str] | None = None,
        parameters: Mapping[str, Any] | None = None,
        software_name: str = "ARKHE",
        software_version: str = "",
        run_id: str | None = None,
        status: ArtifactStatus = ArtifactStatus.VALID,
        stale_reason: str = "",
        human_description: str = "",
        recommended_for_steps: Iterable[str] = (),
        source: str = "arkhe",
        original_path: str = "",
        validation: Mapping[str, Any] | None = None,
        created_at: str | None = None,
    ) -> Artifact:
        resolved = Path(path).expanduser().resolve()
        try:
            ProjectScope(self.project_root).require(
                resolved,
                purpose=f"register {artifact_type} artifact",
            )
        except ProjectScopeError as error:
            raise ArtifactRegistryError(str(error)) from error
        output_hash = sha256_file(resolved) if resolved.is_file() else ""
        effective_status = status
        reason = stale_reason
        if not resolved.is_file() and status is ArtifactStatus.VALID:
            effective_status = ArtifactStatus.MISSING
            reason = reason or "file does not exist"
        stored_path = project_path_value(resolved, self.project_root)
        selected_run = run_id if run_id is not None else self.run_id
        artifact_id = stable_artifact_id(
            self.project_id,
            selected_run,
            artifact_type,
            gene,
            stored_path,
            output_hash,
        )
        if artifact_class is ArtifactClass.AUDIT:
            superseded_ids = [
                existing.artifact_id
                for existing in self.artifacts
                if existing.artifact_id != artifact_id
                and existing.artifact_class is ArtifactClass.AUDIT
                and existing.artifact_type == artifact_type
                and existing.gene == gene
                and existing.path == stored_path
                and existing.run_id == selected_run
            ]
            for superseded_id in superseded_ids:
                del self._artifacts[superseded_id]
        previous = self._artifacts.get(artifact_id)
        supplied_parameters = _json_safe(dict(parameters or {}))
        if supplied_parameters.get("discovered") and effective_status is ArtifactStatus.VALID:
            superseded_discovered_ids = [
                existing.artifact_id
                for existing in self.artifacts
                if existing.artifact_id != artifact_id
                and existing.artifact_type == artifact_type
                and existing.gene == gene
                and existing.path == stored_path
                and existing.run_id == selected_run
                and existing.parameters.get("discovered")
            ]
            for superseded_id in superseded_discovered_ids:
                del self._artifacts[superseded_id]
        producer_succeeded_at = str(supplied_parameters.get("producer_succeeded_at") or "")
        rerun_after_stale = (
            previous is not None
            and previous.status is ArtifactStatus.STALE
            and effective_status is ArtifactStatus.VALID
            and (
                previous.stale_reason.endswith("fingerprint changed")
                or previous.stale_reason == "file content hash changed after registration"
                or previous.stale_reason.startswith("upstream artifact ")
                or previous.stale_reason.startswith("invalidated by ")
            )
            and (
                (
                    previous.stale_reason
                    == "file content hash changed after registration"
                    and bool(supplied_parameters.get("provenance_verified"))
                )
                or (
                    bool(producer_succeeded_at)
                    and producer_succeeded_at > previous.updated_at
                )
            )
        )
        if (
            previous is not None
            and previous.status is ArtifactStatus.STALE
            and effective_status is ArtifactStatus.VALID
            and not rerun_after_stale
            and not previous.stale_reason.startswith(
                "output exists but lacks matching successful status and manifest hash"
            )
        ):
            effective_status = previous.status
            reason = previous.stale_reason
        timestamp = (
            previous.created_at
            if previous is not None
            else (created_at or now_iso())
        )
        artifact = Artifact(
            artifact_id=artifact_id,
            artifact_type=artifact_type,
            artifact_class=artifact_class,
            gene=gene,
            taxon_scope=taxon_scope,
            path=stored_path,
            producer_step=producer_step,
            source_artifact_ids=(
                previous.source_artifact_ids
                if previous is not None and previous.source_artifact_ids
                else tuple(dict.fromkeys(source_artifact_ids))
            ),
            input_hashes=(
                dict(previous.input_hashes)
                if previous is not None and previous.input_hashes
                else dict(input_hashes or {})
            ),
            output_hash=output_hash,
            parameters=(
                {
                    **{
                        key: value
                        for key, value in previous.parameters.items()
                        if key != "step_fingerprint"
                    },
                    **supplied_parameters,
                }
                if rerun_after_stale and previous is not None
                else dict(previous.parameters)
                if previous is not None and previous.parameters
                else supplied_parameters
            ),
            software_name=software_name,
            software_version=software_version,
            project_id=self.project_id,
            run_id=selected_run,
            created_at=timestamp,
            updated_at=now_iso() if previous is not None else timestamp,
            status=effective_status,
            stale_reason=reason,
            human_description=human_description,
            recommended_for_steps=tuple(dict.fromkeys(recommended_for_steps)),
            source=(
                previous.source
                if previous is not None and previous.source
                else source
            ),
            original_path=original_path,
            validation=_json_safe(
                {
                    **(
                        dict(previous.validation)
                        if (
                            previous is not None
                            and bool(supplied_parameters.get("discovered"))
                            and bool(
                                previous.parameters.get(
                                    "provenance_verified"
                                )
                            )
                        )
                        else {}
                    ),
                    **dict(validation or {}),
                }
            ),
        )
        self._artifacts[artifact.artifact_id] = artifact
        return artifact

    def get(self, artifact_id: str) -> Artifact:
        try:
            return self._artifacts[artifact_id]
        except KeyError as error:
            raise ArtifactRegistryError(f"Unknown artifact_id: {artifact_id}") from error

    def query(self, query: ArtifactQuery) -> tuple[Artifact, ...]:
        values = []
        for artifact in self.artifacts:
            if self.project_id and artifact.project_id != self.project_id:
                continue
            if artifact.artifact_type not in query.artifact_types:
                continue
            if query.gene and artifact.gene != query.gene:
                continue
            if query.taxon_scope is not None and artifact.taxon_scope is not query.taxon_scope:
                continue
            if artifact.status not in query.statuses:
                continue
            if query.producer_steps and artifact.producer_step not in query.producer_steps:
                continue
            if query.recommended_for_step and query.recommended_for_step not in artifact.recommended_for_steps:
                continue
            if query.artifact_class is not None and artifact.artifact_class is not query.artifact_class:
                continue
            values.append(artifact)
        return tuple(values)

    def _lineage_is_valid(
        self,
        artifact: Artifact,
        visiting: set[str] | None = None,
    ) -> bool:
        active = set() if visiting is None else set(visiting)
        if artifact.artifact_id in active:
            return False
        active.add(artifact.artifact_id)
        for source_id in artifact.source_artifact_ids:
            source = self._artifacts.get(source_id)
            if source is None or source.status is not ArtifactStatus.VALID:
                return False
            if not self._lineage_is_valid(source, active):
                return False
        return True

    def select(self, query: ArtifactQuery) -> ArtifactSelection:
        queried = list(self.query(query))
        invalid_lineage = [
            item for item in queried if not self._lineage_is_valid(item)
        ]
        for item in invalid_lineage:
            self.mark_stale(
                (item.artifact_id,),
                "artifact lineage contains a stale, missing, failed, or unregistered source",
                cascade=True,
            )
        candidates = [item for item in queried if item not in invalid_lineage]
        candidates.sort(
            key=lambda item: (
                item.run_id == self.run_id,
                self._lineage_is_valid(item),
                bool(item.parameters.get("step_fingerprint")),
                item.created_at,
                item.artifact_id,
            ),
            reverse=True,
        )
        recommended = candidates[0] if candidates else None
        if not candidates:
            reason = "no valid artifact matches the required project/type/gene/scope"
        elif len(candidates) == 1:
            reason = "unique valid artifact"
        else:
            reason = (
                "ranked by current run, valid lineage, provenance fingerprint, "
                "creation record, and stable artifact_id"
            )
        return ArtifactSelection(query, recommended, tuple(candidates), reason)

    def lineage(self, artifact_id: str) -> tuple[Artifact, ...]:
        ordered: list[Artifact] = []
        seen: set[str] = set()

        def visit(current_id: str) -> None:
            if current_id in seen:
                return
            seen.add(current_id)
            artifact = self.get(current_id)
            for source_id in artifact.source_artifact_ids:
                visit(source_id)
            ordered.append(artifact)

        visit(artifact_id)
        return tuple(ordered)

    def mark_stale(
        self,
        artifact_ids: Iterable[str],
        reason: str,
        cascade: bool = True,
    ) -> tuple[str, ...]:
        pending = list(dict.fromkeys(artifact_ids))
        changed: list[str] = []
        while pending:
            artifact_id = pending.pop(0)
            artifact = self._artifacts.get(artifact_id)
            if artifact is None or artifact.status in {ArtifactStatus.ARCHIVED, ArtifactStatus.MISSING}:
                continue
            if artifact.status is not ArtifactStatus.STALE or artifact.stale_reason != reason:
                self._artifacts[artifact_id] = replace(
                    artifact,
                    status=ArtifactStatus.STALE,
                    stale_reason=reason,
                    updated_at=now_iso(),
                )
                changed.append(artifact_id)
            if cascade:
                pending.extend(
                    candidate.artifact_id
                    for candidate in self.artifacts
                    if artifact_id in candidate.source_artifact_ids
                    and candidate.artifact_id not in changed
                )
        return tuple(changed)

    def refresh_file_statuses(self) -> tuple[str, ...]:
        changed: list[str] = []
        for artifact in tuple(self.artifacts):
            path = self.resolve_path(artifact)
            if not path.is_file():
                if artifact.status is not ArtifactStatus.MISSING:
                    self._artifacts[artifact.artifact_id] = replace(
                        artifact,
                        status=ArtifactStatus.MISSING,
                        stale_reason="registered file was deleted or moved",
                        updated_at=now_iso(),
                    )
                    changed.append(artifact.artifact_id)
                continue
            current_hash = sha256_file(path)
            if artifact.output_hash and current_hash != artifact.output_hash:
                if artifact.status is not ArtifactStatus.STALE:
                    self._artifacts[artifact.artifact_id] = replace(
                        artifact,
                        status=ArtifactStatus.STALE,
                        stale_reason="file content hash changed after registration",
                        updated_at=now_iso(),
                    )
                    changed.append(artifact.artifact_id)
        for artifact_id in tuple(changed):
            artifact = self._artifacts[artifact_id]
            if artifact.status in {ArtifactStatus.MISSING, ArtifactStatus.STALE}:
                self.mark_stale(
                    [
                        item.artifact_id
                        for item in self.artifacts
                        if artifact_id in item.source_artifact_ids
                    ],
                    f"upstream artifact {artifact_id} is {artifact.status.value}",
                    cascade=True,
                )
        return tuple(changed)

    def invalidate_for_change(
        self,
        change: str,
        gene: str = "",
        *,
        excluded_run_ids: Iterable[str] = (),
    ) -> tuple[str, ...]:
        """Apply scientific dependency rules without deleting historical files."""
        change = change.strip().lower()
        type_sets: dict[str, set[str]] = {
            "sequence": {
                "clean_fasta", "validated_marker_fasta", "marker_qc_report",
                "aligned_fasta", "trimmed_alignment", "codon_alignment",
                "coi123_alignment", "coi12_alignment", "coi3_alignment", "concatenated_matrix",
                "partition_file", "missing_data_table", "taxon_gene_matrix", "iqtree_tree",
                "iqtree_log", "iqtree_model", "iqtree_checkpoint", "mrbayes_nexus",
                "mrbayes_checked_nexus", "mrbayes_tree", "mrbayes_parameter_file",
                "mrbayes_checkpoint", "mrbayes_convergence_report", "rooted_tree",
                "shared_clades_tree", "rooting_report", "tree_comparison_report", "report",
                "methods_draft", "distance_matrix", "distance_pairs",
                "distance_summary", "asap_result", "delimitation_result",
                "p_distance_matrix", "p_distance_pairs", "p_distance_summary",
                "coi_ml_tree", "coi_tree_manifest", "bptp_result",
                "species_partition", "barcode_report", "barcode_report_json",
            },
            "taxon_id": set(),
            "role": {
                "clean_fasta", "ingroup_taxon_list", "outgroup_taxon_list", "rooted_tree", "rooting_report",
                "tree_comparison_report", "itol_labels", "itol_colors", "report", "methods_draft",
            },
            "display_name": {"display_name_tree", "itol_labels", "report", "methods_draft"},
            "focal": {"focal_taxon_list", "itol_colors", "report", "methods_draft"},
            "mafft_parameters": {
                "aligned_fasta", "trimmed_alignment", "codon_alignment", "coi123_alignment",
                "coi12_alignment", "coi3_alignment", "concatenated_matrix", "partition_file",
                "missing_data_table", "iqtree_tree", "iqtree_log", "iqtree_model",
                "iqtree_checkpoint", "mrbayes_nexus", "mrbayes_checked_nexus", "mrbayes_tree",
                "mrbayes_parameter_file", "mrbayes_checkpoint", "mrbayes_convergence_report",
                "rooted_tree", "shared_clades_tree", "rooting_report", "tree_comparison_report",
                "report", "methods_draft", "distance_matrix", "distance_pairs",
                "distance_summary", "asap_result", "delimitation_result",
                "p_distance_matrix", "p_distance_pairs", "p_distance_summary",
                "coi_ml_tree", "coi_tree_manifest", "bptp_result",
                "species_partition", "barcode_report", "barcode_report_json",
            },
            "clipkit_parameters": {
                "trimmed_alignment", "concatenated_matrix", "partition_file", "missing_data_table",
                "iqtree_tree", "iqtree_log", "iqtree_model", "iqtree_checkpoint", "mrbayes_nexus",
                "mrbayes_checked_nexus", "mrbayes_tree", "mrbayes_parameter_file",
                "mrbayes_checkpoint", "mrbayes_convergence_report", "rooted_tree",
                "shared_clades_tree", "rooting_report", "tree_comparison_report", "report",
                "methods_draft",
            },
            "concatenation": {
                "concatenated_matrix", "partition_file", "missing_data_table", "iqtree_tree",
                "iqtree_log", "iqtree_model", "iqtree_checkpoint", "mrbayes_nexus",
                "mrbayes_checked_nexus", "mrbayes_tree", "mrbayes_parameter_file",
                "mrbayes_checkpoint", "mrbayes_convergence_report", "rooted_tree",
                "shared_clades_tree", "rooting_report", "tree_comparison_report", "report",
                "methods_draft",
            },
            "iqtree_parameters": {
                "iqtree_tree", "iqtree_log", "iqtree_model", "iqtree_checkpoint", "rooted_tree",
                "rooting_report", "tree_comparison_report", "shared_clades_tree", "report",
                "methods_draft",
            },
            "mrbayes_parameters": {
                "mrbayes_nexus", "mrbayes_checked_nexus", "mrbayes_tree",
                "mrbayes_parameter_file", "mrbayes_checkpoint", "mrbayes_convergence_report",
                "rooted_tree", "rooting_report", "tree_comparison_report", "shared_clades_tree",
                "report", "methods_draft",
            },
        }
        if change == "taxon_id":
            type_sets["taxon_id"] = set(type_sets["sequence"]) | {
                "ingroup_taxon_list", "outgroup_taxon_list", "focal_taxon_list",
                "unassigned_taxon_list", "validation_report",
            }
        if change not in type_sets:
            raise ValueError(f"Unsupported invalidation change: {change}")
        excluded_runs = set(excluded_run_ids)
        selected = []
        for artifact in self.artifacts:
            if artifact.run_id in excluded_runs:
                continue
            if artifact.artifact_type not in type_sets[change]:
                continue
            if change == "role" and artifact.artifact_type == "clean_fasta":
                if artifact.artifact_class is not ArtifactClass.DERIVED or artifact.taxon_scope not in {
                    TaxonScope.INGROUP,
                    TaxonScope.OUTGROUP,
                }:
                    continue
            if gene and artifact.gene and artifact.gene != gene:
                if artifact.artifact_type not in {
                    "concatenated_matrix", "partition_file", "missing_data_table", "iqtree_tree",
                    "iqtree_log", "iqtree_model", "iqtree_checkpoint", "mrbayes_nexus",
                    "mrbayes_checked_nexus", "mrbayes_tree", "mrbayes_parameter_file",
                    "mrbayes_checkpoint", "mrbayes_convergence_report", "rooted_tree",
                    "rooting_report", "tree_comparison_report", "shared_clades_tree", "report",
                    "methods_draft",
                }:
                    continue
            if change == "iqtree_parameters" and artifact.artifact_type == "rooted_tree":
                if artifact.parameters.get("tree_source") == "mrbayes":
                    continue
            if change == "mrbayes_parameters" and artifact.artifact_type == "rooted_tree":
                if artifact.parameters.get("tree_source") == "iqtree":
                    continue
            selected.append(artifact.artifact_id)
        return self.mark_stale(selected, f"invalidated by {change} change", cascade=False)

    def write_indexes(
        self,
        tsv_path: str | Path | None = None,
        markdown_path: str | Path | None = None,
    ) -> tuple[Path, Path]:
        tsv = self._require_project_path(
            Path(tsv_path).expanduser()
            if tsv_path
            else self.registry_path.with_name(INDEX_TSV_NAME),
            purpose="artifact TSV index",
        )
        markdown = self._require_project_path(
            Path(markdown_path).expanduser()
            if markdown_path
            else self.registry_path.with_name(INDEX_MD_NAME),
            purpose="artifact Markdown index",
        )
        tsv.parent.mkdir(parents=True, exist_ok=True)
        markdown.parent.mkdir(parents=True, exist_ok=True)
        fieldnames = [
            "schema_version", "artifact_id", "artifact_class", "artifact_type", "gene",
            "taxon_scope", "path", "status", "producer_step", "source_artifact_ids",
            "recommended", "recommended_for_steps", "stale_reason", "created_at", "run_id",
        ]
        rows = []
        for artifact in sorted(self.artifacts, key=lambda item: (item.artifact_class.value, item.artifact_type, item.gene, item.artifact_id)):
            rows.append(
                {
                    "schema_version": REGISTRY_SCHEMA_VERSION,
                    "artifact_id": artifact.artifact_id,
                    "artifact_class": artifact.artifact_class.value,
                    "artifact_type": artifact.artifact_type,
                    "gene": artifact.gene,
                    "taxon_scope": artifact.taxon_scope.value,
                    "path": artifact.path,
                    "status": artifact.status.value,
                    "producer_step": artifact.producer_step,
                    "source_artifact_ids": ",".join(artifact.source_artifact_ids),
                    "recommended": "yes" if artifact.status is ArtifactStatus.VALID and bool(artifact.recommended_for_steps) else "no",
                    "recommended_for_steps": ",".join(artifact.recommended_for_steps),
                    "stale_reason": artifact.stale_reason,
                    "created_at": artifact.created_at,
                    "run_id": artifact.run_id,
                }
            )
        with tsv.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        lines = [
            "# ARKHE artifact index",
            "",
            f"schema_version: {REGISTRY_SCHEMA_VERSION}",
            "",
            "| artifact_id | class | type | gene | scope | status | producer | path | recommended for | stale reason |",
            "|---|---|---|---|---|---|---|---|---|---|",
        ]
        for row in rows:
            escaped = {key: str(value).replace("|", "\\|") for key, value in row.items()}
            lines.append(
                f"| {escaped['artifact_id']} | {escaped['artifact_class']} | {escaped['artifact_type']} | "
                f"{escaped['gene']} | {escaped['taxon_scope']} | {escaped['status']} | "
                f"{escaped['producer_step']} | {escaped['path']} | {escaped['recommended_for_steps']} | "
                f"{escaped['stale_reason']} |"
            )
        markdown.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return tsv, markdown


def validate_external_artifact(
    path: Path,
    artifact_type: str,
    allowed_taxa: Iterable[str] | None = None,
) -> dict[str, Any]:
    errors: list[str] = []
    details: dict[str, Any] = {}
    if not path.is_file():
        return {"passed": False, "errors": ["file does not exist"]}
    if path.stat().st_size == 0:
        return {"passed": False, "errors": ["file is empty"]}
    if artifact_type not in SEQUENCE_ARTIFACT_TYPES:
        return {"passed": True, "errors": [], "format_check": "non-empty file"}
    headers: list[str] = []
    sequences: list[str] = []
    current_header: str | None = None
    current_sequence: list[str] = []
    for raw_line in path.read_text(encoding="utf-8-sig", errors="replace").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_header is not None:
                headers.append(current_header)
                sequences.append("".join(current_sequence).upper())
            current_header = line[1:].strip()
            current_sequence = []
        elif current_header is None:
            errors.append("sequence text appears before the first FASTA header")
        else:
            current_sequence.append(line)
    if current_header is not None:
        headers.append(current_header)
        sequences.append("".join(current_sequence).upper())
    if not headers:
        errors.append("no FASTA records found")
    duplicates = sorted(name for name in set(headers) if headers.count(name) > 1)
    if duplicates:
        errors.append("duplicate taxon IDs: " + ", ".join(duplicates))
    invalid_headers = [name for name in headers if not STABLE_TAXON_ID_RE.fullmatch(name)]
    if invalid_headers:
        errors.append("invalid taxon IDs: " + ", ".join(invalid_headers))
    if allowed_taxa is not None:
        registered = {str(item) for item in allowed_taxa}
        unregistered = sorted(set(headers) - registered)
        if unregistered:
            errors.append("taxon IDs not registered in taxa.tsv: " + ", ".join(unregistered))
    for header, sequence in zip(headers, sequences):
        if not sequence:
            errors.append(f"empty sequence: {header}")
        illegal = sorted(set(sequence) - DNA_SYMBOLS)
        if illegal:
            errors.append(f"illegal characters for {header}: {''.join(illegal)}")
    if artifact_type in {"aligned_fasta", "trimmed_alignment", "codon_alignment", "coi123_alignment", "coi12_alignment", "coi3_alignment"}:
        if len({len(sequence) for sequence in sequences}) > 1:
            errors.append("aligned FASTA sequences are not equal length")
    details.update(
        {
            "passed": not errors,
            "errors": errors,
            "record_count": len(headers),
            "taxon_ids": headers,
            "sequence_lengths": [len(sequence) for sequence in sequences],
        }
    )
    return details


def register_external_file(
    registry: ArtifactRegistry,
    path: str | Path,
    artifact_type: str,
    artifact_class: ArtifactClass,
    gene: str = "",
    taxon_scope: TaxonScope = TaxonScope.NOT_APPLICABLE,
    description: str = "",
    copy_into: str | Path | None = None,
    allowed_taxa: Iterable[str] | None = None,
) -> Artifact:
    original = Path(path).expanduser().resolve()
    selected = original
    scope = ProjectScope(registry.project_root)
    if not scope.contains(original) and copy_into is None:
        raise ArtifactRegistryError(
            "External files must be copied into input/original or another selected-project "
            "directory before registration"
        )
    if copy_into is not None and original.is_file():
        destination_dir = scope.require(copy_into, purpose="external import destination")
        selected = scope.require(
            destination_dir / original.name,
            purpose="external imported artifact",
        )
        destination_dir.mkdir(parents=True, exist_ok=True)
        if selected.resolve() != original.resolve():
            selected = scope.require(selected, purpose="external imported artifact")
            shutil.copy2(original, selected)
    validation = validate_external_artifact(selected, artifact_type, allowed_taxa)
    validation["copied_into_project"] = selected.resolve() != original.resolve()
    status = ArtifactStatus.VALID if validation.get("passed") else ArtifactStatus.FAILED
    return registry.register_file(
        selected,
        artifact_type,
        artifact_class,
        producer_step="external_import",
        gene=gene,
        taxon_scope=taxon_scope,
        status=status,
        stale_reason="" if status is ArtifactStatus.VALID else "; ".join(validation.get("errors", [])),
        human_description=description or f"Externally imported {artifact_type}",
        source="external",
        original_path=str(original),
        validation=validation,
    )


DISCOVERY_RULES: tuple[tuple[str, str, ArtifactClass, str, tuple[str, ...]], ...] = (
    ("01_cleaned/*_clean.fasta", "clean_fasta", ArtifactClass.PRIMARY, "fasta_qc", ("mafft",)),
    ("01_cleaned/header_cleaning_map.tsv", "header_mapping", ArtifactClass.AUDIT, "fasta_qc", ()),
    ("01_cleaned/fasta_qc_report.tsv", "validation_report", ArtifactClass.AUDIT, "fasta_qc", ()),
    ("marker_qc/*/*_validated.fasta", "validated_marker_fasta", ArtifactClass.PRIMARY, "marker_qc", ("mafft", "k2p_distance")),
    ("marker_qc/*/marker_qc.json", "marker_qc_report", ArtifactClass.AUDIT, "marker_qc", ()),
    ("marker_qc/*/marker_qc.tsv", "marker_qc_report", ArtifactClass.AUDIT, "marker_qc", ()),
    ("marker_qc/marker_qc_summary.json", "marker_qc_report", ArtifactClass.AUDIT, "marker_qc", ()),
    ("01_cleaned/taxon_gene_matrix.tsv", "taxon_gene_matrix", ArtifactClass.DERIVED, "taxon_overlap", ("concatenation",)),
    ("01_cleaned/ingroup_taxa.txt", "ingroup_taxon_list", ArtifactClass.DERIVED, "taxon_overlap", ("rooting_comparison",)),
    ("01_cleaned/outgroup_taxa.txt", "outgroup_taxon_list", ArtifactClass.DERIVED, "taxon_overlap", ("rooting_comparison",)),
    ("01_cleaned/focal_taxa.txt", "focal_taxon_list", ArtifactClass.DERIVED, "taxon_overlap", ("final_report",)),
    ("01_cleaned/unassigned_taxa.txt", "unassigned_taxon_list", ArtifactClass.DERIVED, "taxon_overlap", ()),
    ("01_cleaned/taxon_metadata_validation_report.tsv", "validation_report", ArtifactClass.AUDIT, "taxon_overlap", ()),
    ("02_mafft/*_mafft.fasta", "aligned_fasta", ArtifactClass.PRIMARY, "mafft", ("clipkit",)),
    ("02_mafft/*_codon_aligned.fasta", "codon_alignment", ArtifactClass.PRIMARY, "mafft", ("clipkit",)),
    ("03_clipkit/*_trimmed.fasta", "trimmed_alignment", ArtifactClass.PRIMARY, "clipkit", ("concatenation",)),
    ("05_codon_processing/*_COI123.fasta", "coi123_alignment", ArtifactClass.DERIVED, "codon_optional", ()),
    ("05_codon_processing/*_COI12.fasta", "coi12_alignment", ArtifactClass.DERIVED, "codon_optional", ()),
    ("05_codon_processing/*_COI3.fasta", "coi3_alignment", ArtifactClass.DERIVED, "codon_optional", ()),
    ("coi_exploration/k2p/k2p_matrix.tsv", "distance_matrix", ArtifactClass.PRIMARY, "k2p_distance", ("asap", "barcode_report")),
    ("coi_exploration/k2p/k2p_pairs.tsv", "distance_pairs", ArtifactClass.DERIVED, "k2p_distance", ("barcode_report",)),
    ("coi_exploration/k2p/k2p_summary.json", "distance_summary", ArtifactClass.AUDIT, "k2p_distance", ("barcode_report",)),
    ("coi_exploration/asap/asap_result.json", "asap_result", ArtifactClass.AUDIT, "asap", ("barcode_report",)),
    ("coi_exploration/asap/*Partition*", "delimitation_result", ArtifactClass.DERIVED, "asap", ("barcode_report",)),
    ("coi_exploration/barcode_report.md", "barcode_report", ArtifactClass.PRIMARY, "barcode_report", ()),
    ("06_concat/combined_multigene.fasta", "concatenated_matrix", ArtifactClass.PRIMARY, "concatenation", ("iqtree", "mrbayes")),
    ("06_concat/combined_multigene_partitions.txt", "partition_file", ArtifactClass.PRIMARY, "concatenation", ("iqtree", "mrbayes")),
    ("06_concat/combined_multigene_info.txt", "concatenation_info", ArtifactClass.DERIVED, "concatenation", ("mrbayes", "final_report")),
    ("06_concat/missing_data.tsv", "missing_data_table", ArtifactClass.DERIVED, "concatenation", ("final_report",)),
    ("06_concat/taxon_missingness.tsv", "taxon_missingness_table", ArtifactClass.DERIVED, "concatenation", ("final_report",)),
    ("06_concat/gene_coverage.tsv", "gene_coverage_table", ArtifactClass.DERIVED, "concatenation", ("final_report",)),
    ("07_iqtree/*.treefile", "iqtree_tree", ArtifactClass.PRIMARY, "iqtree", ("ml_rooting", "rooting_comparison")),
    ("07_iqtree/*.iqtree", "iqtree_model", ArtifactClass.PRIMARY, "iqtree", ("final_report",)),
    ("07_iqtree/*.ckp.gz", "iqtree_checkpoint", ArtifactClass.DERIVED, "iqtree", ("iqtree",)),
    ("07_iqtree/*.log", "iqtree_log", ArtifactClass.AUDIT, "iqtree", ()),
    ("08_mrbayes/*_checked.nex", "mrbayes_checked_nexus", ArtifactClass.PRIMARY, "mrbayes_nexus", ("mrbayes",)),
    ("08_mrbayes/*.nex", "mrbayes_nexus", ArtifactClass.PRIMARY, "mrbayes_nexus", ("mrbayes",)),
    ("08_mrbayes/*.con.tre", "mrbayes_tree", ArtifactClass.PRIMARY, "mrbayes", ("bi_rooting", "rooting_comparison")),
    ("08_mrbayes/*.p", "mrbayes_parameter_file", ArtifactClass.DERIVED, "mrbayes", ("final_report",)),
    ("08_mrbayes/*.mcmc", "mrbayes_convergence_report", ArtifactClass.PRIMARY, "mrbayes", ("final_report",)),
    ("08_mrbayes/*.ckp", "mrbayes_checkpoint", ArtifactClass.DERIVED, "mrbayes", ("mrbayes",)),
    ("09_final_tree/ML_independent_rooted.treefile", "rooted_tree", ArtifactClass.PRIMARY, "ml_rooting", ("final_report",)),
    ("09_final_tree/BI_independent_rooted.treefile", "rooted_tree", ArtifactClass.PRIMARY, "bi_rooting", ("final_report",)),
    ("09_final_tree/ML_BI_combined_support_rooted.treefile", "rooted_tree", ArtifactClass.PRIMARY, "rooting_comparison", ("final_report",)),
    ("09_final_tree/ML_BI_shared_clades_rooted.treefile", "rooted_tree", ArtifactClass.PRIMARY, "rooting_comparison", ("final_report",)),
    ("09_final_tree/ML_BI_shared_clades.treefile", "shared_clades_tree", ArtifactClass.DERIVED, "rooting_comparison", ("final_report",)),
    ("09_final_tree/*matching_table.tsv", "tree_comparison_report", ArtifactClass.DERIVED, "rooting_comparison", ("final_report",)),
    ("09_final_tree/method_summary.txt", "report", ArtifactClass.PRIMARY, "final_report", ()),
    ("09_final_tree/methods_summary.md", "report", ArtifactClass.PRIMARY, "final_report", ()),
    ("09_final_tree/methods_draft_*.txt", "methods_draft", ArtifactClass.DERIVED, "final_report", ()),
    ("logs/*.log", "log", ArtifactClass.AUDIT, "runtime", ()),
    ("manifest.json", "manifest", ArtifactClass.AUDIT, "runtime", ()),
    ("status.json", "status_file", ArtifactClass.AUDIT, "runtime", ()),
)


LEGACY_STEP_NAMES = {
    "fasta_qc": "FASTA QC and header cleaning",
    "marker_qc": "marker_qc",
    "taxon_overlap": "Taxon overlap check",
    "mafft": "MAFFT alignment",
    "clipkit": "ClipKIT trimming",
    "codon_optional": "COI third codon position removal",
    "concatenation": "Concatenate gene matrices",
    "iqtree": "Run IQ-TREE",
    "mrbayes_nexus": "Generate MrBayes NEXUS file",
    "mrbayes": "Run MrBayes",
    "ml_rooting": "Merge ML/BI support values",
    "bi_rooting": "Merge ML/BI support values",
    "rooting_comparison": "Merge ML/BI support values",
    "final_report": "Generate method summary",
    "k2p_distance": "k2p_distance",
    "asap": "asap",
    "barcode_report": "barcode_report",
}


def _status_steps(run_dir: Path) -> dict[str, Any]:
    """Merge legacy display records with the canonical workflow state."""
    result: dict[str, Any] = {}
    path = run_dir / "status.json"
    if path.is_file():
        try:
            status = read_json_object(path)
        except Exception:
            status = {}
        execution = status.get("execution", {})
        if isinstance(execution, dict) and isinstance(execution.get("steps"), dict):
            result.update(execution["steps"])

    canonical_path = run_dir / "workflow_execution_status.json"
    if not canonical_path.is_file():
        return result
    try:
        canonical = read_json_object(canonical_path)
    except Exception:
        return result
    canonical_steps = canonical.get("steps", {})
    if not isinstance(canonical_steps, dict):
        return result
    state_map = {
        "COMPLETED": "succeeded",
        "COMPLETED_WITH_WARNINGS": "warning",
        "FAILED": "failed",
        "INTERRUPTED": "interrupted",
        "BLOCKED": "blocked",
        "RUNNING": "running",
        "PENDING": "pending",
        "SKIPPED": "skipped",
    }
    for step, record in canonical_steps.items():
        if not isinstance(record, dict):
            continue
        legacy_name = LEGACY_STEP_NAMES.get(str(step))
        if not legacy_name:
            continue
        result[legacy_name] = {
            **record,
            "state": state_map.get(
                str(record.get("state") or ""),
                str(record.get("state") or "").casefold(),
            ),
        }
    return result


def _manifest_hashes(run_dir: Path) -> dict[str, str]:
    path = run_dir / "manifest.json"
    if not path.is_file():
        return {}
    try:
        manifest = read_json_object(path)
    except Exception:
        return {}
    outputs = manifest.get("output_files", {})
    result: dict[str, str] = {}

    def register_manifest_path(raw_path: object, digest: str) -> None:
        text = str(raw_path or "").strip()
        if not text:
            return
        candidate = Path(text).expanduser()
        if candidate.is_absolute():
            result[str(candidate.resolve())] = digest
        else:
            result[str((run_dir / candidate).resolve())] = digest

        # Manifests intentionally retain the original absolute path for audit
        # purposes.  A copied/moved project must still be verifiable, so also
        # map the portion below runs/<run_id>/ onto the current run directory.
        parts = candidate.parts
        for index in range(len(parts) - 1):
            if parts[index] == "runs" and parts[index + 1] == run_dir.name:
                relocated = run_dir.joinpath(*parts[index + 2 :]).resolve()
                result[str(relocated)] = digest
                break

    if isinstance(outputs, dict):
        for key, value in outputs.items():
            if isinstance(value, dict) and value.get("sha256"):
                digest = str(value["sha256"])
                register_manifest_path(key, digest)
                register_manifest_path(value.get("path"), digest)
    return result


def _gene_from_filename(path: Path, genes: Sequence[str]) -> str:
    lower = path.name.lower()
    for gene in genes:
        if lower.startswith(gene.lower() + "_") or lower.startswith(gene.lower() + "."):
            return gene
    return ""


def discover_project_artifacts(
    store: ProjectStore,
    current_run_id: str,
    include_historical_runs: bool = True,
) -> ArtifactRegistry:
    """Discover known current outputs while requiring status+manifest provenance."""
    project = store.load()
    project_id = project_identifier(project)
    current_path = store.runs_dir / current_run_id / REGISTRY_FILE_NAME
    registry = ArtifactRegistry.load(
        store.project_root,
        current_run_id,
        current_path,
        project_id,
    )
    run_ids = [current_run_id]
    if include_historical_runs:
        run_ids.extend(
            summary.run_id for summary in store.list_runs() if summary.run_id != current_run_id
        )
    for summary in store.list_runs():
        if summary.run_id not in run_ids:
            continue
        historical_path = summary.run_dir / REGISTRY_FILE_NAME
        if historical_path.is_file() and historical_path != current_path:
            registry.merge_registry(
                ArtifactRegistry.load(
                    store.project_root,
                    summary.run_id,
                    historical_path,
                    project_id,
                )
            )

    native_run_ids: set[str] = set()
    for run_id in {current_run_id} | {summary.run_id for summary in store.list_runs()}:
        try:
            configuration = read_json_object(store.runs_dir / run_id / "run_config.json")
            is_native = int(configuration.get("schema_version", 1)) == 2
        except (OSError, TypeError, ValueError):
            continue
        if is_native:
            native_run_ids.add(run_id)
    # Refresh actual registered dependencies before mutable source records are
    # replaced. A native snapshot is independent of later project edits, but an
    # artifact that really references a changed source must still become stale.
    registry.refresh_file_statuses()

    metadata_path = store.taxon_metadata_path(project)
    if metadata_path.is_file():
        previous_metadata = [
            item
            for item in registry.artifacts
            if item.artifact_type == "taxon_metadata"
            and resolve_artifact_path(item.path, store.project_root) == metadata_path.resolve()
        ]
        metadata_validation: dict[str, Any]
        metadata_status = ArtifactStatus.VALID
        metadata_reason = ""
        try:
            from .taxa import read_taxa_tsv

            metadata = read_taxa_tsv(metadata_path)
            metadata_validation = {
                "passed": not metadata.definition_issues,
                "record_count": len(metadata.records),
                "errors": [issue.message for issue in metadata.definition_issues],
                "records": [
                    {
                        "taxon_id": record.taxon_id,
                        "display_name": record.display_name,
                        "role": record.role,
                        "focal": record.focal,
                    }
                    for record in metadata.records
                ],
            }
        except Exception as error:
            metadata_validation = {"passed": False, "errors": [str(error)]}
        if not metadata_validation["passed"]:
            metadata_status = ArtifactStatus.FAILED
            metadata_reason = "; ".join(metadata_validation.get("errors", []))
        current_metadata = registry.register_file(
            metadata_path,
            "taxon_metadata",
            ArtifactClass.PRIMARY,
            "input_validation",
            taxon_scope=TaxonScope.ALL,
            recommended_for_steps=("input_validation", "taxon_overlap", "rooting_comparison", "final_report"),
            human_description="Project taxa.tsv source of truth",
            run_id="project",
            status=metadata_status,
            stale_reason=metadata_reason,
            validation=metadata_validation,
        )
        comparable = next(
            (
                item for item in sorted(previous_metadata, key=lambda value: value.updated_at, reverse=True)
                if item.output_hash != current_metadata.output_hash
                and isinstance(item.validation.get("records"), list)
            ),
            None,
        )
        if comparable is not None and metadata_validation.get("passed"):
            old_records = {
                str(record.get("taxon_id")): record
                for record in comparable.validation.get("records", [])
                if isinstance(record, dict) and record.get("taxon_id")
            }
            new_records = {
                str(record.get("taxon_id")): record
                for record in metadata_validation.get("records", [])
                if isinstance(record, dict) and record.get("taxon_id")
            }
            if set(old_records) != set(new_records):
                registry.invalidate_for_change("taxon_id", excluded_run_ids=native_run_ids)
            else:
                for field in ("role", "display_name", "focal"):
                    if any(
                        old_records[taxon_id].get(field) != new_records[taxon_id].get(field)
                        for taxon_id in old_records
                    ):
                        registry.invalidate_for_change(field, excluded_run_ids=native_run_ids)
    raw_by_gene: dict[str, Artifact] = {}
    for gene in project.genes:
        path = (store.project_root / gene.input_file).resolve() if not Path(gene.input_file).is_absolute() else Path(gene.input_file).resolve()
        previous_raw = [
            item
            for item in registry.artifacts
            if item.artifact_type == "raw_fasta"
            and item.gene == gene.gene_name
            and item.run_id == "project"
            and resolve_artifact_path(item.path, store.project_root) == path
        ]
        raw_validation = validate_external_artifact(path, "raw_fasta")
        raw_status = (
            ArtifactStatus.MISSING
            if not path.is_file()
            else ArtifactStatus.VALID
            if raw_validation.get("passed")
            else ArtifactStatus.FAILED
        )
        artifact = registry.register_file(
            path,
            "raw_fasta",
            ArtifactClass.PRIMARY,
            "input_validation",
            gene=gene.gene_name,
            taxon_scope=TaxonScope.ALL,
            recommended_for_steps=("fasta_qc",),
            human_description=f"Configured {gene.gene_name} all-taxa FASTA",
            run_id="project",
            status=raw_status,
            stale_reason="; ".join(raw_validation.get("errors", [])),
            validation=raw_validation,
        )
        if any(
            previous.output_hash != artifact.output_hash
            for previous in previous_raw
            if previous.artifact_id != artifact.artifact_id
        ):
            registry.invalidate_for_change(
                "sequence",
                gene=gene.gene_name,
                excluded_run_ids=native_run_ids,
            )
        for previous in previous_raw:
            if previous.artifact_id != artifact.artifact_id:
                registry._artifacts.pop(previous.artifact_id, None)
        raw_by_gene[gene.gene_name] = artifact

    genes = tuple(gene.gene_name for gene in project.genes)
    for run_id in run_ids:
        run_dir = store.runs_dir / run_id
        if not run_dir.is_dir():
            continue
        steps = _status_steps(run_dir)
        manifest_hashes = _manifest_hashes(run_dir)
        native_analysis = run_id in native_run_ids
        expected_types_by_path: dict[Path, set[str]] = {}
        for pattern, artifact_type, _artifact_class, _producer_step, _recommended in DISCOVERY_RULES:
            for candidate in run_dir.glob(pattern):
                if candidate.is_file():
                    expected_types_by_path.setdefault(candidate.resolve(), set()).add(artifact_type)
        for existing in tuple(registry.artifacts):
            existing_path = resolve_artifact_path(existing.path, store.project_root)
            expected_types = expected_types_by_path.get(existing_path)
            if (
                existing.run_id == run_id
                and existing.parameters.get("discovered")
                and expected_types is not None
                and existing.artifact_type not in expected_types
            ):
                del registry._artifacts[existing.artifact_id]
        discovered: list[Artifact] = []
        for pattern, artifact_type, artifact_class, producer_step, recommended in DISCOVERY_RULES:
            for path in sorted(run_dir.glob(pattern)):
                if not path.is_file():
                    continue
                gene = _gene_from_filename(path, genes)
                if not gene and artifact_type in {
                    "distance_matrix",
                    "distance_pairs",
                    "distance_summary",
                    "asap_result",
                    "delimitation_result",
                    "barcode_report",
                }:
                    gene = "COI"
                actual_hash = sha256_file(path)
                # Native v2 producers explicitly register the identity, source
                # hashes, and successful execution. Legacy filename inference
                # must not relabel a COI-aware alignment as the legacy MAFFT
                # node or replace its provenance with guessed dependencies.
                if native_analysis and any(
                    item.run_id == run_id
                    and item.artifact_type == artifact_type
                    and registry.resolve_path(item) == path.resolve()
                    and item.output_hash == actual_hash
                    and item.parameters.get("provenance_verified")
                    and not item.parameters.get("discovered")
                    for item in registry.artifacts
                ):
                    continue
                expected_hash = manifest_hashes.get(str(path.resolve()))
                legacy_name = LEGACY_STEP_NAMES.get(producer_step)
                step_record = steps.get(legacy_name, {}) if legacy_name else {}
                step_state = step_record.get("state") if isinstance(step_record, dict) else None
                step_succeeded = step_state in {
                    "succeeded",
                    "warning",
                    "COMPLETED",
                    "COMPLETED_WITH_WARNINGS",
                }
                provenance_ok = producer_step == "runtime" or (
                    step_succeeded and expected_hash == actual_hash
                )
                if step_state in {"failed", "FAILED"}:
                    status = ArtifactStatus.FAILED
                    reason = "producer step failed"
                else:
                    status = ArtifactStatus.VALID if provenance_ok else ArtifactStatus.STALE
                    reason = "" if provenance_ok else "output exists but lacks matching successful status and manifest hash"
                if path.name.endswith(".runner.log"):
                    try:
                        runner_text = path.read_text(encoding="utf-8", errors="replace")
                    except OSError:
                        runner_text = ""
                    exit_match = re.search(r"(?im)^return code:\s*(-?\d+)\s*$", runner_text)
                    if exit_match and int(exit_match.group(1)) != 0:
                        status = ArtifactStatus.FAILED
                        reason = f"producer command returned exit code {exit_match.group(1)}"
                validation = (
                    validate_external_artifact(path, artifact_type)
                    if artifact_type in SEQUENCE_ARTIFACT_TYPES
                    else {"passed": True, "errors": [], "format_check": "provenance record"}
                )
                if artifact_type == "codon_alignment":
                    validation_path = path.with_name(
                        path.name.removesuffix("_codon_aligned.fasta")
                        + "_codon_validation.json"
                    )
                    if validation_path.is_file():
                        try:
                            reported_validation = json.loads(
                                validation_path.read_text(encoding="utf-8")
                            )
                        except (OSError, json.JSONDecodeError):
                            reported_validation = None
                        if isinstance(reported_validation, dict):
                            format_validation = validation
                            combined_errors = [
                                *[str(item) for item in format_validation.get("errors", [])],
                                *[str(item) for item in reported_validation.get("errors", [])],
                            ]
                            validation = {
                                **reported_validation,
                                "passed": bool(format_validation.get("passed"))
                                and bool(reported_validation.get("passed")),
                                "errors": combined_errors,
                                "format_validation": format_validation,
                            }
                if not validation.get("passed"):
                    status = ArtifactStatus.FAILED
                    reason = "; ".join(validation.get("errors", []))
                source_ids: list[str] = []
                if artifact_type == "clean_fasta" and gene in raw_by_gene:
                    source_ids.append(raw_by_gene[gene].artifact_id)
                elif artifact_type in {"validated_marker_fasta", "marker_qc_report"} and gene:
                    choice = registry.select(ArtifactQuery(("clean_fasta",), gene=gene))
                    if choice.recommended is not None:
                        source_ids.append(choice.recommended.artifact_id)
                elif artifact_type in {"distance_matrix", "distance_pairs", "distance_summary"}:
                    choice = registry.select(
                        ArtifactQuery(("codon_alignment", "aligned_fasta"), gene="COI")
                    )
                    if choice.recommended is not None:
                        source_ids.append(choice.recommended.artifact_id)
                elif artifact_type in {"asap_result", "delimitation_result"}:
                    choice = registry.select(ArtifactQuery(("distance_matrix",), gene="COI"))
                    if choice.recommended is not None:
                        source_ids.append(choice.recommended.artifact_id)
                elif artifact_type == "barcode_report":
                    for source_type in ("marker_qc_report", "distance_summary", "asap_result"):
                        choice = registry.select(ArtifactQuery((source_type,)))
                        if choice.recommended is not None:
                            source_ids.append(choice.recommended.artifact_id)
                elif artifact_type in {"coi123_alignment", "coi12_alignment", "coi3_alignment"}:
                    choice = registry.select(ArtifactQuery(("trimmed_alignment",), gene=gene))
                    if choice.recommended is not None:
                        source_ids.append(choice.recommended.artifact_id)
                elif producer_step == "ml_rooting":
                    choice = registry.select(ArtifactQuery(("iqtree_tree",)))
                    if choice.recommended is not None:
                        source_ids.append(choice.recommended.artifact_id)
                elif producer_step == "bi_rooting":
                    choice = registry.select(ArtifactQuery(("mrbayes_tree",)))
                    if choice.recommended is not None:
                        source_ids.append(choice.recommended.artifact_id)
                elif producer_step == "rooting_comparison":
                    for source_type in ("iqtree_tree", "mrbayes_tree"):
                        choice = registry.select(ArtifactQuery((source_type,)))
                        if choice.recommended is not None:
                            source_ids.append(choice.recommended.artifact_id)
                parameters = {"discovered": True, "provenance_verified": provenance_ok}
                if step_succeeded and isinstance(step_record, dict):
                    parameters["producer_succeeded_at"] = str(step_record.get("updated_at") or "")
                if producer_step == "ml_rooting":
                    parameters["tree_source"] = "iqtree"
                elif producer_step == "bi_rooting":
                    parameters["tree_source"] = "mrbayes"
                elif artifact_type == "rooted_tree":
                    parameters["tree_source"] = "shared"
                artifact = registry.register_file(
                    path,
                    artifact_type,
                    artifact_class,
                    producer_step,
                    gene=gene,
                    taxon_scope=TaxonScope.ALL if artifact_type in SEQUENCE_ARTIFACT_TYPES else TaxonScope.NOT_APPLICABLE,
                    source_artifact_ids=source_ids,
                    input_hashes={source_id: registry.get(source_id).output_hash for source_id in source_ids},
                    parameters=parameters,
                    run_id=run_id,
                    status=status,
                    stale_reason=reason,
                    recommended_for_steps=recommended,
                    human_description=f"Discovered {artifact_type} from run {run_id}",
                    validation=validation,
                )
                artifact = replace(
                    artifact,
                    parameters={**artifact.parameters, **parameters},
                )
                registry._artifacts[artifact.artifact_id] = artifact
                discovered.append(artifact)
        # Link common stages after every file is known.
        for artifact in discovered:
            source_candidates: list[Artifact] = []
            if artifact.artifact_type in {"aligned_fasta", "codon_alignment"}:
                source_candidates = list(
                    registry.query(
                        ArtifactQuery(
                            ("validated_marker_fasta", "clean_fasta"),
                            gene=artifact.gene,
                        )
                    )
                )
            elif artifact.artifact_type == "trimmed_alignment":
                coding_choice = registry.select(
                    ArtifactQuery(("codon_alignment",), gene=artifact.gene)
                )
                if coding_choice.recommended is not None:
                    source_candidates = [coding_choice.recommended]
                else:
                    source_candidates = list(
                        registry.query(ArtifactQuery(("aligned_fasta",), gene=artifact.gene))
                    )
            elif artifact.artifact_type in {"concatenated_matrix", "partition_file", "concatenation_info", "missing_data_table"}:
                for gene in genes:
                    choice = registry.select(ArtifactQuery(("trimmed_alignment",), gene=gene))
                    if choice.recommended is not None:
                        source_candidates.append(choice.recommended)
            elif artifact.artifact_type.startswith("iqtree_") or artifact.artifact_type.startswith("mrbayes_"):
                for artifact_type in ("concatenated_matrix", "partition_file"):
                    choice = registry.select(ArtifactQuery((artifact_type,)))
                    if choice.recommended is not None:
                        source_candidates.append(choice.recommended)
            if source_candidates and (
                not artifact.source_artifact_ids
                or artifact.parameters.get("provenance_verified")
            ):
                source_candidates.sort(key=lambda item: (item.run_id == run_id, item.created_at), reverse=True)
                selected_values = [item for item in source_candidates if not item.gene or item.gene in genes]
                selected_ids = tuple(item.artifact_id for item in selected_values)
                registry._artifacts[artifact.artifact_id] = replace(
                    artifact,
                    source_artifact_ids=selected_ids,
                    input_hashes={item.artifact_id: item.output_hash for item in selected_values},
                )
    registry.refresh_file_statuses()
    registry.save()
    registry.write_indexes()
    return registry
