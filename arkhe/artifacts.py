"""Structured artifact records shared by workflow planning and CLI adapters.

This module contains no terminal input/output and no imports from the legacy
application runner.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from enum import Enum
from typing import Any, Iterable, Mapping


ARTIFACT_SCHEMA_VERSION = 1


class ArtifactStatus(str, Enum):
    VALID = "valid"
    STALE = "stale"
    FAILED = "failed"
    MISSING = "missing"
    ARCHIVED = "archived"


class ArtifactClass(str, Enum):
    PRIMARY = "primary"
    DERIVED = "derived"
    AUDIT = "audit"


class TaxonScope(str, Enum):
    ALL = "all"
    INGROUP = "ingroup"
    OUTGROUP = "outgroup"
    MIXED = "mixed"
    NOT_APPLICABLE = "not_applicable"


SEQUENCE_ARTIFACT_TYPES = frozenset(
    {
        "raw_fasta",
        "external_fasta",
        "clean_fasta",
        "validated_marker_fasta",
        "aligned_fasta",
        "trimmed_alignment",
        "codon_alignment",
        "coi123_alignment",
        "coi12_alignment",
        "coi3_alignment",
    }
)

ARTIFACT_TYPES = frozenset(
    {
        *SEQUENCE_ARTIFACT_TYPES,
        "raw_genbank",
        "accession_metadata",
        "failed_accessions",
        "concatenated_matrix",
        "partition_file",
        "concatenation_info",
        "missing_data_table",
        "taxon_gene_matrix",
        "gene_coverage_table",
        "taxon_missingness_table",
        "iqtree_tree",
        "iqtree_log",
        "iqtree_model",
        "iqtree_checkpoint",
        "mrbayes_nexus",
        "mrbayes_checked_nexus",
        "mrbayes_tree",
        "mrbayes_parameter_file",
        "mrbayes_checkpoint",
        "mrbayes_convergence_report",
        "unrooted_tree",
        "rooted_tree",
        "display_name_tree",
        "shared_clades_tree",
        "rooting_report",
        "tree_comparison_report",
        "taxon_metadata",
        "ingroup_taxon_list",
        "outgroup_taxon_list",
        "focal_taxon_list",
        "unassigned_taxon_list",
        "itol_labels",
        "itol_colors",
        "report",
        "methods_draft",
        "log",
        "stdout",
        "stderr",
        "manifest",
        "status_file",
        "header_mapping",
        "validation_report",
        "marker_qc_report",
        "distance_matrix",
        "distance_pairs",
        "distance_summary",
        "p_distance_matrix",
        "p_distance_pairs",
        "p_distance_summary",
        "asap_result",
        "delimitation_result",
        "coi_ml_tree",
        "coi_tree_manifest",
        "bptp_result",
        "species_partition",
        "barcode_report",
        "barcode_report_json",
        "workflow_plan",
        "workflow_status",
        "artifact_index",
    }
)


@dataclass(frozen=True)
class Artifact:
    artifact_id: str
    artifact_type: str
    artifact_class: ArtifactClass
    gene: str
    taxon_scope: TaxonScope
    path: str
    producer_step: str
    source_artifact_ids: tuple[str, ...]
    input_hashes: dict[str, str]
    output_hash: str
    parameters: dict[str, Any]
    software_name: str
    software_version: str
    project_id: str
    run_id: str
    created_at: str
    updated_at: str
    status: ArtifactStatus
    stale_reason: str
    human_description: str
    recommended_for_steps: tuple[str, ...]
    schema_version: int = ARTIFACT_SCHEMA_VERSION
    source: str = "arkhe"
    original_path: str = ""
    validation: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.schema_version != ARTIFACT_SCHEMA_VERSION:
            raise ValueError(f"Unsupported artifact schema: {self.schema_version}")
        if not self.artifact_id.strip():
            raise ValueError("artifact_id cannot be empty")
        if self.artifact_type not in ARTIFACT_TYPES:
            raise ValueError(f"Unsupported artifact_type: {self.artifact_type}")
        if not self.path.strip():
            raise ValueError("artifact path cannot be empty")
        if len(self.source_artifact_ids) != len(set(self.source_artifact_ids)):
            raise ValueError("source_artifact_ids must be unique")

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "artifact_id": self.artifact_id,
            "artifact_type": self.artifact_type,
            "artifact_class": self.artifact_class.value,
            "gene": self.gene,
            "taxon_scope": self.taxon_scope.value,
            "path": self.path,
            "producer_step": self.producer_step,
            "source_artifact_ids": list(self.source_artifact_ids),
            "input_hashes": dict(self.input_hashes),
            "output_hash": self.output_hash,
            "parameters": dict(self.parameters),
            "software_name": self.software_name,
            "software_version": self.software_version,
            "project_id": self.project_id,
            "run_id": self.run_id,
            "created_at": self.created_at,
            "updated_at": self.updated_at,
            "status": self.status.value,
            "stale_reason": self.stale_reason,
            "human_description": self.human_description,
            "recommended_for_steps": list(self.recommended_for_steps),
            "source": self.source,
            "original_path": self.original_path,
            "validation": dict(self.validation),
        }

    @classmethod
    def from_dict(cls, value: Mapping[str, Any]) -> "Artifact":
        return cls(
            schema_version=int(value.get("schema_version", ARTIFACT_SCHEMA_VERSION)),
            artifact_id=str(value.get("artifact_id") or ""),
            artifact_type=str(value.get("artifact_type") or ""),
            artifact_class=ArtifactClass(str(value.get("artifact_class") or "audit")),
            gene=str(value.get("gene") or ""),
            taxon_scope=TaxonScope(str(value.get("taxon_scope") or "not_applicable")),
            path=str(value.get("path") or ""),
            producer_step=str(value.get("producer_step") or ""),
            source_artifact_ids=tuple(str(item) for item in value.get("source_artifact_ids", [])),
            input_hashes={str(key): str(item) for key, item in dict(value.get("input_hashes", {})).items()},
            output_hash=str(value.get("output_hash") or ""),
            parameters=dict(value.get("parameters", {})),
            software_name=str(value.get("software_name") or ""),
            software_version=str(value.get("software_version") or ""),
            project_id=str(value.get("project_id") or ""),
            run_id=str(value.get("run_id") or ""),
            created_at=str(value.get("created_at") or ""),
            updated_at=str(value.get("updated_at") or ""),
            status=ArtifactStatus(str(value.get("status") or "missing")),
            stale_reason=str(value.get("stale_reason") or ""),
            human_description=str(value.get("human_description") or ""),
            recommended_for_steps=tuple(str(item) for item in value.get("recommended_for_steps", [])),
            source=str(value.get("source") or "treeweaver"),
            original_path=str(value.get("original_path") or ""),
            validation=dict(value.get("validation", {})),
        )

    def updated(self, **changes: Any) -> "Artifact":
        return replace(self, **changes)


@dataclass(frozen=True)
class ArtifactQuery:
    artifact_types: tuple[str, ...]
    gene: str = ""
    taxon_scope: TaxonScope | None = None
    statuses: tuple[ArtifactStatus, ...] = (ArtifactStatus.VALID,)
    producer_steps: tuple[str, ...] = ()
    recommended_for_step: str = ""
    artifact_class: ArtifactClass | None = None

    def __post_init__(self) -> None:
        unknown = sorted(set(self.artifact_types) - ARTIFACT_TYPES)
        if unknown:
            raise ValueError(f"Unsupported artifact query type(s): {', '.join(unknown)}")


@dataclass(frozen=True)
class ArtifactSelection:
    query: ArtifactQuery
    recommended: Artifact | None
    candidates: tuple[Artifact, ...]
    reason: str

    @property
    def requires_user_choice(self) -> bool:
        return len(self.candidates) > 1


@dataclass(frozen=True)
class ArtifactCounts:
    primary: int
    derived: int
    audit: int
    stale: int
    missing: int


def artifact_counts(artifacts: Iterable[Artifact]) -> ArtifactCounts:
    values = tuple(artifacts)
    return ArtifactCounts(
        primary=sum(item.artifact_class is ArtifactClass.PRIMARY for item in values),
        derived=sum(item.artifact_class is ArtifactClass.DERIVED for item in values),
        audit=sum(item.artifact_class is ArtifactClass.AUDIT for item in values),
        stale=sum(item.status is ArtifactStatus.STALE for item in values),
        missing=sum(item.status is ArtifactStatus.MISSING for item in values),
    )
