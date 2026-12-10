"""Analysis-first domain records with explicit, reproducible data lineage.

This module is deliberately independent of the interactive application and the
workflow executor.  It defines the immutable records that a new
``AnalysisInstance`` persists while retaining a read-only adapter for schema-1
``RunConfig`` documents.
"""

from __future__ import annotations

import hashlib
import re
import uuid
from copy import deepcopy
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any, Iterable, Mapping

from .project import (
    ProjectSchemaError,
    canonical_json_bytes,
    now_iso,
    sha256_json,
    validate_run_id,
    write_json_atomic,
)

if TYPE_CHECKING:
    from .project import RunConfig


ANALYSIS_CONFIG_SCHEMA_VERSION = 2
DATASET_SNAPSHOT_SCHEMA_VERSION = 1
REPOSITORY_SCHEMA_VERSION = 1
DATASET_SNAPSHOT_FILE_NAME = "dataset_snapshot.json"

NATIVE_ANALYSIS_TYPES = frozenset({"multilocus_phylogeny", "coi_barcode"})
DATASET_INPUT_MODES = frozenset(
    {"sequence_records", "prepared_artifacts", "legacy_unresolved"}
)
PROVENANCE_STATES = frozenset({"exact", "partial", "unresolved"})
ANALYSIS_STATES = frozenset(
    {
        "DRAFT",
        "READY",
        "RUNNING",
        "WAITING_FOR_USER",
        "BLOCKED",
        "INTERRUPTED",
        "FAILED",
        "PARTIAL",
        "COMPLETED",
        "COMPLETED_WITH_WARNINGS",
        "STALE",
        "CANCELLED",
        "UNKNOWN",
    }
)
IDENTITY_STATES = frozenset(
    {"verified", "provisional", "legacy_unresolved"}
)
HEX_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")


def make_dataset_id() -> str:
    return "arkheds_" + uuid.uuid4().hex


def _nonempty(value: object, field_name: str) -> str:
    text = str(value or "").strip()
    if not text:
        raise ValueError(f"{field_name} cannot be empty")
    return text


def _unique_strings(values: Iterable[object], field_name: str) -> tuple[str, ...]:
    materialized = tuple(_nonempty(value, field_name) for value in values)
    if len(materialized) != len(set(materialized)):
        raise ValueError(f"{field_name} must contain unique values")
    return materialized


def _string_mapping(
    value: Mapping[object, object],
    field_name: str,
) -> dict[str, str]:
    result: dict[str, str] = {}
    for raw_key, raw_value in value.items():
        key = _nonempty(raw_key, f"{field_name} key")
        result[key] = _nonempty(raw_value, f"{field_name}[{key}]")
    return result


def _require_sha256(value: str, field_name: str) -> str:
    digest = str(value).strip().lower()
    if not HEX_SHA256_RE.fullmatch(digest):
        raise ValueError(f"{field_name} must be a lowercase SHA-256 digest")
    return digest


def _dataset_scientific_payload(
    *,
    input_mode: str,
    included_sequence_ids: tuple[str, ...],
    input_hashes: Mapping[str, str],
    markers: tuple[str, ...],
    specimen_ids: tuple[str, ...],
    taxon_ids: tuple[str, ...],
    selection_rules: Mapping[str, Any],
    included_artifact_ids: tuple[str, ...],
    input_artifact_hashes: Mapping[str, str],
    metadata_fingerprints: Mapping[str, str],
) -> dict[str, Any]:
    role_assignments = selection_rules.get("role_assignments", {})
    if not isinstance(role_assignments, Mapping):
        role_assignments = {}
    return {
        "input_mode": input_mode,
        "included_sequence_ids": list(included_sequence_ids),
        "input_hashes": dict(input_hashes),
        "markers": list(markers),
        "specimen_ids": list(specimen_ids),
        "taxon_ids": list(taxon_ids),
        "role_assignments": deepcopy(dict(role_assignments)),
        "included_artifact_ids": list(included_artifact_ids),
        "input_artifact_hashes": dict(input_artifact_hashes),
        "metadata_fingerprints": dict(metadata_fingerprints),
    }


def _dataset_integrity_payload(value: Mapping[str, Any]) -> dict[str, Any]:
    ignored = {
        "dataset_id",
        "dataset_hash",
        "snapshot_integrity_hash",
        "created_at",
    }
    return {
        str(key): deepcopy(item)
        for key, item in value.items()
        if key not in ignored
    }


@dataclass(frozen=True)
class SpecimenRecord:
    """One project-level specimen identity.

    Analysis-relative roles such as focal, ingroup, and outgroup intentionally
    do not belong here.
    """

    specimen_id: str
    taxon_id: str | None
    display_name: str
    voucher: str = ""
    collection_metadata: dict[str, Any] = field(default_factory=dict)
    source: str = ""
    identity_status: str = "provisional"

    def __post_init__(self) -> None:
        _nonempty(self.specimen_id, "specimen_id")
        _nonempty(self.display_name, "display_name")
        if self.identity_status not in IDENTITY_STATES:
            raise ValueError(f"Unsupported identity_status: {self.identity_status}")
        if self.taxon_id is not None and not str(self.taxon_id).strip():
            raise ValueError("taxon_id must be non-empty or null")

    def to_dict(self) -> dict[str, Any]:
        return {
            "specimen_id": self.specimen_id,
            "taxon_id": self.taxon_id,
            "display_name": self.display_name,
            "voucher": self.voucher,
            "collection_metadata": deepcopy(self.collection_metadata),
            "source": self.source,
            "identity_status": self.identity_status,
        }

    @classmethod
    def from_dict(cls, value: Mapping[str, Any]) -> "SpecimenRecord":
        metadata = value.get("collection_metadata", {})
        if not isinstance(metadata, Mapping):
            raise ProjectSchemaError("Specimen collection_metadata must be an object")
        taxon_id = value.get("taxon_id")
        return cls(
            specimen_id=str(value.get("specimen_id") or ""),
            taxon_id=(
                str(taxon_id).strip()
                if taxon_id not in {None, ""}
                else None
            ),
            display_name=str(value.get("display_name") or ""),
            voucher=str(value.get("voucher") or ""),
            collection_metadata=deepcopy(dict(metadata)),
            source=str(value.get("source") or ""),
            identity_status=str(value.get("identity_status") or "provisional"),
        )


@dataclass(frozen=True)
class SequenceRecord:
    """One immutable sequence identity and its content-addressed payload."""

    sequence_id: str
    specimen_id: str | None
    taxon_id: str | None
    marker: str
    sequence_hash: str
    payload_path: str
    length: int
    accession: str = ""
    source_uri: str = ""
    source_path: str = ""
    original_header: str = ""
    source_file_hash: str = ""
    provenance: dict[str, Any] = field(default_factory=dict)
    identity_status: str = "provisional"

    def __post_init__(self) -> None:
        _nonempty(self.sequence_id, "sequence_id")
        _nonempty(self.marker, "marker")
        _nonempty(self.payload_path, "payload_path")
        _require_sha256(self.sequence_hash, "sequence_hash")
        if self.source_file_hash:
            _require_sha256(self.source_file_hash, "source_file_hash")
        if self.length <= 0:
            raise ValueError("length must be positive")
        if self.identity_status not in IDENTITY_STATES:
            raise ValueError(f"Unsupported identity_status: {self.identity_status}")
        for field_name, value in (
            ("specimen_id", self.specimen_id),
            ("taxon_id", self.taxon_id),
        ):
            if value is not None and not str(value).strip():
                raise ValueError(f"{field_name} must be non-empty or null")

    def to_dict(self) -> dict[str, Any]:
        return {
            "sequence_id": self.sequence_id,
            "specimen_id": self.specimen_id,
            "taxon_id": self.taxon_id,
            "marker": self.marker,
            "sequence_hash": self.sequence_hash,
            "payload_path": self.payload_path,
            "length": self.length,
            "accession": self.accession,
            "source_uri": self.source_uri,
            "source_path": self.source_path,
            "original_header": self.original_header,
            "source_file_hash": self.source_file_hash,
            "provenance": deepcopy(self.provenance),
            "identity_status": self.identity_status,
        }

    @classmethod
    def from_dict(cls, value: Mapping[str, Any]) -> "SequenceRecord":
        provenance = value.get("provenance", {})
        if not isinstance(provenance, Mapping):
            raise ProjectSchemaError("Sequence provenance must be an object")
        specimen_id = value.get("specimen_id")
        taxon_id = value.get("taxon_id")
        try:
            length = int(value.get("length"))
        except (TypeError, ValueError) as error:
            raise ProjectSchemaError("Sequence length must be an integer") from error
        return cls(
            sequence_id=str(value.get("sequence_id") or ""),
            specimen_id=(
                str(specimen_id).strip()
                if specimen_id not in {None, ""}
                else None
            ),
            taxon_id=(
                str(taxon_id).strip()
                if taxon_id not in {None, ""}
                else None
            ),
            marker=str(value.get("marker") or ""),
            sequence_hash=str(value.get("sequence_hash") or ""),
            payload_path=str(value.get("payload_path") or ""),
            length=length,
            accession=str(value.get("accession") or ""),
            source_uri=str(value.get("source_uri") or ""),
            source_path=str(value.get("source_path") or ""),
            original_header=str(value.get("original_header") or ""),
            source_file_hash=str(value.get("source_file_hash") or ""),
            provenance=deepcopy(dict(provenance)),
            identity_status=str(value.get("identity_status") or "provisional"),
        )


@dataclass(frozen=True)
class RepositoryReference:
    """Project pointer to one repository revision and its immutable indexes."""

    schema_version: int
    revision: str
    specimen_index: str
    sequence_index: str
    objects_dir: str
    specimen_index_hash: str
    sequence_index_hash: str

    def __post_init__(self) -> None:
        if self.schema_version != REPOSITORY_SCHEMA_VERSION:
            raise ProjectSchemaError(
                f"Unsupported repository schema_version: {self.schema_version}"
            )
        _nonempty(self.revision, "repository revision")
        _nonempty(self.specimen_index, "specimen_index")
        _nonempty(self.sequence_index, "sequence_index")
        _nonempty(self.objects_dir, "objects_dir")
        _require_sha256(self.specimen_index_hash, "specimen_index_hash")
        _require_sha256(self.sequence_index_hash, "sequence_index_hash")

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "revision": self.revision,
            "specimen_index": self.specimen_index,
            "sequence_index": self.sequence_index,
            "objects_dir": self.objects_dir,
            "specimen_index_hash": self.specimen_index_hash,
            "sequence_index_hash": self.sequence_index_hash,
        }

    @classmethod
    def from_dict(cls, value: Mapping[str, Any]) -> "RepositoryReference":
        try:
            schema_version = int(value.get("schema_version"))
        except (TypeError, ValueError) as error:
            raise ProjectSchemaError("Repository reference has no schema_version") from error
        return cls(
            schema_version=schema_version,
            revision=str(value.get("revision") or ""),
            specimen_index=str(value.get("specimen_index") or ""),
            sequence_index=str(value.get("sequence_index") or ""),
            objects_dir=str(value.get("objects_dir") or ""),
            specimen_index_hash=str(value.get("specimen_index_hash") or ""),
            sequence_index_hash=str(value.get("sequence_index_hash") or ""),
        )


@dataclass(frozen=True)
class DatasetSnapshot:
    """Immutable selection record for exactly one AnalysisInstance."""

    schema_version: int
    dataset_id: str
    analysis_id: str
    project_id: str
    input_mode: str
    included_sequence_ids: tuple[str, ...]
    excluded_sequence_ids: tuple[str, ...]
    exclusion_reasons: dict[str, str]
    selection_rules: dict[str, Any]
    input_hashes: dict[str, str]
    payload_references: dict[str, str]
    markers: tuple[str, ...]
    specimen_ids: tuple[str, ...]
    taxon_ids: tuple[str, ...]
    repository_revision: str
    dataset_hash: str
    snapshot_integrity_hash: str
    created_at: str
    provenance_status: str = "exact"
    included_artifact_ids: tuple[str, ...] = ()
    input_artifact_hashes: dict[str, str] = field(default_factory=dict)
    metadata_fingerprints: dict[str, str] = field(default_factory=dict)
    excluded_specimen_ids: dict[str, str] = field(default_factory=dict)
    excluded_taxon_ids: dict[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.schema_version != DATASET_SNAPSHOT_SCHEMA_VERSION:
            raise ProjectSchemaError(
                f"Unsupported DatasetSnapshot schema_version: {self.schema_version}"
            )
        _nonempty(self.dataset_id, "dataset_id")
        validate_run_id(self.analysis_id)
        _nonempty(self.project_id, "project_id")
        if self.input_mode not in DATASET_INPUT_MODES:
            raise ValueError(f"Unsupported DatasetSnapshot input_mode: {self.input_mode}")
        if self.provenance_status not in PROVENANCE_STATES:
            raise ValueError(
                f"Unsupported DatasetSnapshot provenance_status: {self.provenance_status}"
            )
        included = _unique_strings(
            self.included_sequence_ids,
            "included_sequence_ids",
        )
        excluded = _unique_strings(
            self.excluded_sequence_ids,
            "excluded_sequence_ids",
        )
        if set(included) & set(excluded):
            raise ValueError("Included and excluded sequence IDs must be disjoint")
        if set(self.input_hashes) != set(included):
            raise ValueError(
                "input_hashes must contain exactly the included sequence IDs"
            )
        for sequence_id, digest in self.input_hashes.items():
            _require_sha256(digest, f"input_hashes[{sequence_id}]")
        if self.input_mode == "sequence_records":
            if not included:
                raise ValueError(
                    "sequence_records DatasetSnapshot requires included sequences"
                )
            if set(self.payload_references) != set(included):
                raise ValueError(
                    "payload_references must contain exactly the included sequence IDs"
                )
        if self.input_mode == "prepared_artifacts" and not self.included_artifact_ids:
            raise ValueError(
                "prepared_artifacts DatasetSnapshot requires included artifacts"
            )
        if set(self.input_artifact_hashes) != set(self.included_artifact_ids):
            raise ValueError(
                "input_artifact_hashes must contain exactly the included artifact IDs"
            )
        for artifact_id, digest in self.input_artifact_hashes.items():
            _require_sha256(digest, f"input_artifact_hashes[{artifact_id}]")
        missing_reasons = set(excluded) - set(self.exclusion_reasons)
        if missing_reasons:
            raise ValueError(
                "Every excluded sequence requires an exclusion reason: "
                + ", ".join(sorted(missing_reasons))
            )
        if not self.created_at:
            raise ValueError("DatasetSnapshot created_at cannot be empty")

        scientific_payload = _dataset_scientific_payload(
            input_mode=self.input_mode,
            included_sequence_ids=included,
            input_hashes=self.input_hashes,
            markers=self.markers,
            specimen_ids=self.specimen_ids,
            taxon_ids=self.taxon_ids,
            selection_rules=self.selection_rules,
            included_artifact_ids=self.included_artifact_ids,
            input_artifact_hashes=self.input_artifact_hashes,
            metadata_fingerprints=self.metadata_fingerprints,
        )
        if self.dataset_hash != sha256_json(scientific_payload):
            raise ProjectSchemaError("DatasetSnapshot dataset_hash mismatch")
        if self.snapshot_integrity_hash != sha256_json(
            _dataset_integrity_payload(self._document_without_validation())
        ):
            raise ProjectSchemaError(
                "DatasetSnapshot snapshot_integrity_hash mismatch"
            )

    def _document_without_validation(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "dataset_id": self.dataset_id,
            "analysis_id": self.analysis_id,
            "project_id": self.project_id,
            "input_mode": self.input_mode,
            "included_sequence_ids": list(self.included_sequence_ids),
            "excluded_sequence_ids": list(self.excluded_sequence_ids),
            "exclusion_reasons": dict(self.exclusion_reasons),
            "selection_rules": deepcopy(self.selection_rules),
            "input_hashes": dict(self.input_hashes),
            "payload_references": dict(self.payload_references),
            "markers": list(self.markers),
            "specimen_ids": list(self.specimen_ids),
            "taxon_ids": list(self.taxon_ids),
            "repository_revision": self.repository_revision,
            "dataset_hash": self.dataset_hash,
            "snapshot_integrity_hash": self.snapshot_integrity_hash,
            "created_at": self.created_at,
            "provenance_status": self.provenance_status,
            "included_artifact_ids": list(self.included_artifact_ids),
            "input_artifact_hashes": dict(self.input_artifact_hashes),
            "metadata_fingerprints": dict(self.metadata_fingerprints),
            "excluded_specimen_ids": dict(self.excluded_specimen_ids),
            "excluded_taxon_ids": dict(self.excluded_taxon_ids),
        }

    def to_dict(self) -> dict[str, Any]:
        return self._document_without_validation()

    @classmethod
    def create(
        cls,
        *,
        analysis_id: str,
        project_id: str,
        included_sequence_ids: Iterable[str] = (),
        excluded_sequence_ids: Iterable[str] = (),
        exclusion_reasons: Mapping[str, str] | None = None,
        selection_rules: Mapping[str, Any] | None = None,
        input_hashes: Mapping[str, str] | None = None,
        payload_references: Mapping[str, str] | None = None,
        markers: Iterable[str] = (),
        specimen_ids: Iterable[str] = (),
        taxon_ids: Iterable[str] = (),
        repository_revision: str = "",
        provenance_status: str = "exact",
        input_mode: str = "sequence_records",
        included_artifact_ids: Iterable[str] = (),
        input_artifact_hashes: Mapping[str, str] | None = None,
        metadata_fingerprints: Mapping[str, str] | None = None,
        excluded_specimen_ids: Mapping[str, str] | None = None,
        excluded_taxon_ids: Mapping[str, str] | None = None,
        dataset_id: str | None = None,
    ) -> "DatasetSnapshot":
        included = _unique_strings(included_sequence_ids, "included_sequence_ids")
        excluded = _unique_strings(excluded_sequence_ids, "excluded_sequence_ids")
        artifacts = _unique_strings(included_artifact_ids, "included_artifact_ids")
        hashes = _string_mapping(input_hashes or {}, "input_hashes")
        artifact_hashes = _string_mapping(
            input_artifact_hashes or {},
            "input_artifact_hashes",
        )
        rules = deepcopy(dict(selection_rules or {}))
        marker_values = _unique_strings(markers, "markers")
        specimen_values = _unique_strings(specimen_ids, "specimen_ids")
        taxon_values = _unique_strings(taxon_ids, "taxon_ids")
        metadata_hashes = _string_mapping(
            metadata_fingerprints or {},
            "metadata_fingerprints",
        )
        scientific_payload = _dataset_scientific_payload(
            input_mode=input_mode,
            included_sequence_ids=included,
            input_hashes=hashes,
            markers=marker_values,
            specimen_ids=specimen_values,
            taxon_ids=taxon_values,
            selection_rules=rules,
            included_artifact_ids=artifacts,
            input_artifact_hashes=artifact_hashes,
            metadata_fingerprints=metadata_hashes,
        )
        created_at = now_iso()
        preliminary = {
            "schema_version": DATASET_SNAPSHOT_SCHEMA_VERSION,
            "dataset_id": dataset_id or make_dataset_id(),
            "analysis_id": validate_run_id(analysis_id),
            "project_id": _nonempty(project_id, "project_id"),
            "input_mode": input_mode,
            "included_sequence_ids": list(included),
            "excluded_sequence_ids": list(excluded),
            "exclusion_reasons": _string_mapping(
                exclusion_reasons or {},
                "exclusion_reasons",
            ),
            "selection_rules": rules,
            "input_hashes": hashes,
            "payload_references": _string_mapping(
                payload_references or {},
                "payload_references",
            ),
            "markers": list(marker_values),
            "specimen_ids": list(specimen_values),
            "taxon_ids": list(taxon_values),
            "repository_revision": str(repository_revision),
            "dataset_hash": sha256_json(scientific_payload),
            "snapshot_integrity_hash": "",
            "created_at": created_at,
            "provenance_status": provenance_status,
            "included_artifact_ids": list(artifacts),
            "input_artifact_hashes": artifact_hashes,
            "metadata_fingerprints": metadata_hashes,
            "excluded_specimen_ids": _string_mapping(
                excluded_specimen_ids or {},
                "excluded_specimen_ids",
            ),
            "excluded_taxon_ids": _string_mapping(
                excluded_taxon_ids or {},
                "excluded_taxon_ids",
            ),
        }
        preliminary["snapshot_integrity_hash"] = sha256_json(
            _dataset_integrity_payload(preliminary)
        )
        return cls.from_dict(preliminary)

    @classmethod
    def from_dict(cls, value: Mapping[str, Any]) -> "DatasetSnapshot":
        def object_value(key: str) -> dict[str, Any]:
            raw = value.get(key, {})
            if not isinstance(raw, Mapping):
                raise ProjectSchemaError(f"DatasetSnapshot {key} must be an object")
            return deepcopy(dict(raw))

        try:
            schema_version = int(value.get("schema_version"))
        except (TypeError, ValueError) as error:
            raise ProjectSchemaError(
                "DatasetSnapshot has no valid schema_version"
            ) from error
        return cls(
            schema_version=schema_version,
            dataset_id=str(value.get("dataset_id") or ""),
            analysis_id=str(value.get("analysis_id") or ""),
            project_id=str(value.get("project_id") or ""),
            input_mode=str(value.get("input_mode") or ""),
            included_sequence_ids=tuple(
                str(item) for item in value.get("included_sequence_ids", [])
            ),
            excluded_sequence_ids=tuple(
                str(item) for item in value.get("excluded_sequence_ids", [])
            ),
            exclusion_reasons={
                str(key): str(item)
                for key, item in object_value("exclusion_reasons").items()
            },
            selection_rules=object_value("selection_rules"),
            input_hashes={
                str(key): str(item)
                for key, item in object_value("input_hashes").items()
            },
            payload_references={
                str(key): str(item)
                for key, item in object_value("payload_references").items()
            },
            markers=tuple(str(item) for item in value.get("markers", [])),
            specimen_ids=tuple(
                str(item) for item in value.get("specimen_ids", [])
            ),
            taxon_ids=tuple(str(item) for item in value.get("taxon_ids", [])),
            repository_revision=str(value.get("repository_revision") or ""),
            dataset_hash=str(value.get("dataset_hash") or ""),
            snapshot_integrity_hash=str(
                value.get("snapshot_integrity_hash") or ""
            ),
            created_at=str(value.get("created_at") or ""),
            provenance_status=str(value.get("provenance_status") or "unresolved"),
            included_artifact_ids=tuple(
                str(item) for item in value.get("included_artifact_ids", [])
            ),
            input_artifact_hashes={
                str(key): str(item)
                for key, item in object_value("input_artifact_hashes").items()
            },
            metadata_fingerprints={
                str(key): str(item)
                for key, item in object_value("metadata_fingerprints").items()
            },
            excluded_specimen_ids={
                str(key): str(item)
                for key, item in object_value("excluded_specimen_ids").items()
            },
            excluded_taxon_ids={
                str(key): str(item)
                for key, item in object_value("excluded_taxon_ids").items()
            },
        )


@dataclass(frozen=True)
class AnalysisInstanceConfig:
    """Schema-2 ``run_config.json``.

    The legacy snapshot fields remain present as a compatibility superset.  The
    authoritative scientific input is ``dataset_snapshot.json``.
    """

    schema_version: int
    analysis_id: str
    run_id: str
    project_id: str
    project_schema_version: int
    project_name: str
    project_snapshot: dict[str, Any]
    project_fingerprint: str
    analysis_type: str
    analysis_goal: str
    dataset_id: str
    dataset_hash: str
    workflow_id: str
    parameters: dict[str, Any]
    requested_parameters_hash: str
    status: str
    input_dir: str
    overrides: dict[str, Any]
    created_at: str
    source: str = "analysis_first"
    artifacts: dict[str, Any] = field(
        default_factory=lambda: {"registry": "artifact_registry.json"}
    )
    logs: dict[str, Any] = field(
        default_factory=lambda: {"directory": "logs"}
    )
    provenance: dict[str, Any] = field(
        default_factory=lambda: {
            "manifest": "manifest.json",
            "workflow_status": "workflow_execution_status.json",
        }
    )

    def __post_init__(self) -> None:
        if self.schema_version != ANALYSIS_CONFIG_SCHEMA_VERSION:
            raise ProjectSchemaError(
                f"Unsupported AnalysisInstance schema_version: {self.schema_version}"
            )
        validate_run_id(self.analysis_id)
        if self.run_id != self.analysis_id:
            raise ProjectSchemaError("analysis_id and run_id must be identical")
        _nonempty(self.project_id, "project_id")
        _nonempty(self.project_name, "project_name")
        if self.analysis_type not in NATIVE_ANALYSIS_TYPES:
            raise ProjectSchemaError(
                f"Unsupported native analysis_type: {self.analysis_type}"
            )
        _nonempty(self.analysis_goal, "analysis_goal")
        _nonempty(self.dataset_id, "dataset_id")
        _require_sha256(self.dataset_hash, "dataset_hash")
        _nonempty(self.workflow_id, "workflow_id")
        if self.status not in ANALYSIS_STATES:
            raise ProjectSchemaError(
                f"Unsupported AnalysisInstance status: {self.status}"
            )
        if self.project_fingerprint != sha256_json(self.project_snapshot):
            raise ProjectSchemaError(
                f"AnalysisInstance project snapshot fingerprint mismatch for "
                f"{self.analysis_id}"
            )
        if self.requested_parameters_hash != sha256_json(self.parameters):
            raise ProjectSchemaError(
                f"AnalysisInstance parameters fingerprint mismatch for "
                f"{self.analysis_id}"
            )

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "analysis_id": self.analysis_id,
            "run_id": self.run_id,
            "project_id": self.project_id,
            "project_schema_version": self.project_schema_version,
            "project_name": self.project_name,
            "project_snapshot": deepcopy(self.project_snapshot),
            "project_fingerprint": self.project_fingerprint,
            "analysis_type": self.analysis_type,
            "analysis_goal": self.analysis_goal,
            "dataset_id": self.dataset_id,
            "dataset_hash": self.dataset_hash,
            "workflow_id": self.workflow_id,
            "parameters": deepcopy(self.parameters),
            "requested_parameters_hash": self.requested_parameters_hash,
            "status": self.status,
            "input_dir": self.input_dir,
            "overrides": deepcopy(self.overrides),
            "created_at": self.created_at,
            "source": self.source,
            "artifacts": deepcopy(self.artifacts),
            "logs": deepcopy(self.logs),
            "provenance": deepcopy(self.provenance),
        }

    @classmethod
    def create(
        cls,
        *,
        analysis_id: str,
        project_id: str,
        project_schema_version: int,
        project_name: str,
        project_snapshot: Mapping[str, Any],
        analysis_type: str,
        analysis_goal: str,
        dataset: DatasetSnapshot,
        workflow_id: str,
        parameters: Mapping[str, Any],
        input_dir: str,
        overrides: Mapping[str, Any] | None = None,
        status: str = "READY",
    ) -> "AnalysisInstanceConfig":
        selected_id = validate_run_id(analysis_id)
        if dataset.analysis_id != selected_id:
            raise ValueError(
                "DatasetSnapshot analysis_id does not match AnalysisInstance"
            )
        if dataset.project_id != project_id:
            raise ValueError(
                "DatasetSnapshot project_id does not match AnalysisInstance"
            )
        snapshot = deepcopy(dict(project_snapshot))
        requested = deepcopy(dict(parameters))
        return cls(
            schema_version=ANALYSIS_CONFIG_SCHEMA_VERSION,
            analysis_id=selected_id,
            run_id=selected_id,
            project_id=project_id,
            project_schema_version=project_schema_version,
            project_name=project_name,
            project_snapshot=snapshot,
            project_fingerprint=sha256_json(snapshot),
            analysis_type=analysis_type,
            analysis_goal=analysis_goal,
            dataset_id=dataset.dataset_id,
            dataset_hash=dataset.dataset_hash,
            workflow_id=workflow_id,
            parameters=requested,
            requested_parameters_hash=sha256_json(requested),
            status=status,
            input_dir=input_dir,
            overrides=deepcopy(dict(overrides or {})),
            created_at=now_iso(),
        )

    @classmethod
    def from_dict(cls, value: Mapping[str, Any]) -> "AnalysisInstanceConfig":
        object_fields: dict[str, dict[str, Any]] = {}
        for key in (
            "project_snapshot",
            "parameters",
            "overrides",
            "artifacts",
            "logs",
            "provenance",
        ):
            raw = value.get(key, {})
            if not isinstance(raw, Mapping):
                raise ProjectSchemaError(
                    f"AnalysisInstance {key} must be an object"
                )
            object_fields[key] = deepcopy(dict(raw))
        try:
            schema_version = int(value.get("schema_version"))
            project_schema_version = int(value.get("project_schema_version"))
        except (TypeError, ValueError) as error:
            raise ProjectSchemaError(
                "AnalysisInstance has invalid schema versions"
            ) from error
        return cls(
            schema_version=schema_version,
            analysis_id=str(value.get("analysis_id") or ""),
            run_id=str(value.get("run_id") or ""),
            project_id=str(value.get("project_id") or ""),
            project_schema_version=project_schema_version,
            project_name=str(value.get("project_name") or ""),
            project_snapshot=object_fields["project_snapshot"],
            project_fingerprint=str(value.get("project_fingerprint") or ""),
            analysis_type=str(value.get("analysis_type") or ""),
            analysis_goal=str(value.get("analysis_goal") or ""),
            dataset_id=str(value.get("dataset_id") or ""),
            dataset_hash=str(value.get("dataset_hash") or ""),
            workflow_id=str(value.get("workflow_id") or ""),
            parameters=object_fields["parameters"],
            requested_parameters_hash=str(
                value.get("requested_parameters_hash") or ""
            ),
            status=str(value.get("status") or "UNKNOWN"),
            input_dir=str(value.get("input_dir") or "input"),
            overrides=object_fields["overrides"],
            created_at=str(value.get("created_at") or ""),
            source=str(value.get("source") or "analysis_first"),
            artifacts=object_fields["artifacts"],
            logs=object_fields["logs"],
            provenance=object_fields["provenance"],
        )


LEGACY_TARGET_MAP = {
    "coi_exploration": ("coi_barcode", "full"),
    "iqtree_only": ("multilocus_phylogeny", "maximum_likelihood"),
    "mrbayes_only": ("multilocus_phylogeny", "bayesian_inference"),
    "both_parallel": ("multilocus_phylogeny", "ml_bi"),
    "both_sequential": ("multilocus_phylogeny", "ml_bi"),
    "prepared_data": ("multilocus_phylogeny", "prepared_matrix"),
    "saturation": ("multilocus_phylogeny", "coi_saturation_assessment"),
    "custom": ("legacy_custom", "custom"),
}


@dataclass(frozen=True)
class LegacyAnalysisConfigAdapter:
    """Read-only AnalysisInstance view over an unchanged schema-1 RunConfig."""

    raw: "RunConfig"
    analysis_id: str
    run_id: str
    project_id: str
    analysis_type: str
    analysis_goal: str
    dataset_id: str
    workflow_id: str
    parameters: dict[str, Any]
    status: str = "UNKNOWN"
    artifacts: dict[str, Any] = field(
        default_factory=lambda: {"registry": "artifact_registry.json"}
    )
    logs: dict[str, Any] = field(
        default_factory=lambda: {"directory": "logs"}
    )
    provenance: dict[str, Any] = field(
        default_factory=lambda: {
            "manifest": "manifest.json",
            "workflow_status": "workflow_execution_status.json",
            "migration": "in_memory_only",
        }
    )
    legacy_origin: dict[str, Any] = field(
        default_factory=lambda: {
            "run_config_schema_version": 1,
            "dataset_provenance": "unresolved",
            "persisted": False,
        }
    )

    @classmethod
    def from_run_config(
        cls,
        run_config: "RunConfig",
    ) -> "LegacyAnalysisConfigAdapter":
        workflow_source = run_config.overrides.get("workflow_source", {})
        if not isinstance(workflow_source, Mapping):
            workflow_source = {}
        target = str(
            workflow_source.get("analysis_target")
            or run_config.overrides.get("analysis_target")
            or ""
        ).strip()
        analysis_type, analysis_goal = LEGACY_TARGET_MAP.get(
            target,
            ("legacy_unknown", "unknown"),
        )
        project_id = str(
            run_config.project_snapshot.get("project_id") or ""
        ).strip()
        if not project_id:
            project_id = "legacy_project_" + hashlib.sha256(
                canonical_json_bytes(run_config.project_snapshot)
            ).hexdigest()[:24]
        dataset_id = "legacyds_" + hashlib.sha256(
            (
                run_config.run_id
                + "\0"
                + run_config.project_fingerprint
                + "\0"
                + run_config.input_dir
            ).encode("utf-8")
        ).hexdigest()[:24]
        workflow_id = "legacywf_" + hashlib.sha256(
            canonical_json_bytes(
                dict(workflow_source)
                if workflow_source
                else {"run_id": run_config.run_id}
            )
        ).hexdigest()[:24]
        return cls(
            raw=run_config,
            analysis_id=run_config.run_id,
            run_id=run_config.run_id,
            project_id=project_id,
            analysis_type=analysis_type,
            analysis_goal=analysis_goal,
            dataset_id=dataset_id,
            workflow_id=workflow_id,
            parameters=deepcopy(run_config.overrides),
        )


def write_dataset_snapshot(path: str | Path, snapshot: DatasetSnapshot) -> Path:
    return write_json_atomic(Path(path), snapshot.to_dict())

