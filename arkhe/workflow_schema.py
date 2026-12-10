"""Immutable source and resolved schemas for phase 5 full-auto workflows."""

from __future__ import annotations

import uuid
import re
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Any, Mapping

from .project import now_iso, write_json_atomic
from .project_scope import ProjectScope


WORKFLOW_SCHEMA_VERSION = 1
LEGACY_WORKFLOW_SEMANTICS_VERSION = 1
CURRENT_WORKFLOW_SEMANTICS_VERSION = 2
SUPPORTED_WORKFLOW_SEMANTICS_VERSIONS = frozenset(
    {
        LEGACY_WORKFLOW_SEMANTICS_VERSION,
        CURRENT_WORKFLOW_SEMANTICS_VERSION,
    }
)


class WorkflowSchemaError(ValueError):
    pass


class AnalysisTarget(str, Enum):
    PREPARED_DATA = "prepared_data"
    SATURATION = "saturation"
    COI_EXPLORATION = "coi_exploration"
    COI_BARCODE = "coi_barcode"
    IQTREE_ONLY = "iqtree_only"
    MRBAYES_ONLY = "mrbayes_only"
    BOTH_PARALLEL = "both_parallel"
    BOTH_SEQUENTIAL = "both_sequential"
    CUSTOM = "custom"


@dataclass(frozen=True)
class WorkflowSource:
    workflow_id: str
    project_id: str
    analysis_target: AnalysisTarget
    execution_order: tuple[str, ...]
    saturation_enabled: bool
    custom_steps: tuple[str, ...]
    presets: Mapping[str, str]
    custom_parameters: Mapping[str, Any]
    resource_preset: str
    pause_points: tuple[str, ...]
    created_at: str
    workflow_name: str = ""
    execution_mode: str = "full_auto"
    input_source: str = "project"
    genes: tuple[str, ...] = ("COI", "16S", "18S", "28S")
    focal_taxa: tuple[str, ...] = ()
    biological_outgroups: tuple[str, ...] = ()
    rooting_reference: str = ""
    selected_artifact_ids: tuple[str, ...] = ()
    coi_dataset: str = "COI123"
    error_policy: str = "stop_dependents"
    result_label: str = "TEST"
    notes: str = ""
    created_by: str = "ARKHE"
    revision: int = 1
    schema_version: int = WORKFLOW_SCHEMA_VERSION
    workflow_semantics_version: int = LEGACY_WORKFLOW_SEMANTICS_VERSION

    def __post_init__(self) -> None:
        if self.schema_version != WORKFLOW_SCHEMA_VERSION:
            raise WorkflowSchemaError("Unsupported workflow schema")
        if self.workflow_semantics_version not in SUPPORTED_WORKFLOW_SEMANTICS_VERSIONS:
            raise WorkflowSchemaError("Unsupported workflow semantics")
        if not self.workflow_id or not self.project_id:
            raise WorkflowSchemaError("workflow_id and project_id are required")
        if self.analysis_target is AnalysisTarget.CUSTOM and not self.custom_steps:
            raise WorkflowSchemaError("Custom analysis requires at least one selected step")
        if self.analysis_target is not AnalysisTarget.CUSTOM and self.custom_steps:
            raise WorkflowSchemaError("custom_steps are only valid for custom analysis")
        if self.analysis_target is AnalysisTarget.BOTH_SEQUENTIAL:
            if self.execution_order not in {("iqtree", "mrbayes"), ("mrbayes", "iqtree")}:
                raise WorkflowSchemaError("Sequential ML/BI order is invalid")
        if (
            self.analysis_target is AnalysisTarget.COI_BARCODE
            and self.workflow_semantics_version
            != CURRENT_WORKFLOW_SEMANTICS_VERSION
        ):
            raise WorkflowSchemaError(
                "coi_barcode requires workflow semantics version 2"
            )
        if self.execution_mode != "full_auto":
            raise WorkflowSchemaError("Persisted phase 5 workflows must use full_auto")
        if self.error_policy != "stop_dependents":
            raise WorkflowSchemaError("Only stop_dependents is supported in phase 5")
        if self.coi_dataset not in {"COI123", "COI12", "BOTH", "UNDECIDED"}:
            raise WorkflowSchemaError("Invalid COI dataset choice")

    @classmethod
    def create(
        cls,
        project_id: str,
        analysis_target: AnalysisTarget,
        *,
        execution_order: tuple[str, ...] = (),
        saturation_enabled: bool = False,
        custom_steps: tuple[str, ...] = (),
        presets: Mapping[str, str] | None = None,
        custom_parameters: Mapping[str, Any] | None = None,
        resource_preset: str = "MAX_12",
        pause_points: tuple[str, ...] = (),
        workflow_name: str = "",
        input_source: str = "project",
        genes: tuple[str, ...] = ("COI", "16S", "18S", "28S"),
        focal_taxa: tuple[str, ...] = (),
        biological_outgroups: tuple[str, ...] = (),
        rooting_reference: str = "",
        selected_artifact_ids: tuple[str, ...] = (),
        coi_dataset: str = "COI123",
        result_label: str = "TEST",
        notes: str = "",
        workflow_semantics_version: int = LEGACY_WORKFLOW_SEMANTICS_VERSION,
    ) -> "WorkflowSource":
        workflow_id = "workflow_" + uuid.uuid4().hex[:16]
        return cls(
            workflow_id=workflow_id,
            project_id=project_id,
            analysis_target=analysis_target,
            execution_order=execution_order,
            saturation_enabled=saturation_enabled,
            custom_steps=custom_steps,
            presets=dict(presets or {}),
            custom_parameters=dict(custom_parameters or {}),
            resource_preset=resource_preset,
            pause_points=pause_points,
            created_at=now_iso(),
            workflow_name=workflow_name or workflow_id,
            input_source=input_source,
            genes=genes,
            focal_taxa=focal_taxa,
            biological_outgroups=biological_outgroups,
            rooting_reference=rooting_reference,
            selected_artifact_ids=selected_artifact_ids,
            coi_dataset=coi_dataset,
            result_label=result_label,
            notes=notes,
            workflow_semantics_version=workflow_semantics_version,
        )

    def to_dict(self) -> dict[str, Any]:
        document = {
            "schema_version": self.schema_version,
            "workflow_id": self.workflow_id,
            "revision": self.revision,
            "project_id": self.project_id,
            "analysis_target": self.analysis_target.value,
            "execution_order": list(self.execution_order),
            "saturation_enabled": self.saturation_enabled,
            "custom_steps": list(self.custom_steps),
            "presets": dict(self.presets),
            "custom_parameters": dict(self.custom_parameters),
            "resource_preset": self.resource_preset,
            "pause_points": list(self.pause_points),
            "created_at": self.created_at,
            "workflow_name": self.workflow_name or self.workflow_id,
            "execution_mode": self.execution_mode,
            "input_source": self.input_source,
            "genes": list(self.genes),
            "focal_taxa": list(self.focal_taxa),
            "biological_outgroups": list(self.biological_outgroups),
            "rooting_reference": self.rooting_reference or None,
            "selected_artifact_ids": list(self.selected_artifact_ids),
            "coi_dataset": self.coi_dataset,
            "error_policy": self.error_policy,
            "result_label": self.result_label,
            "notes": self.notes,
            "created_by": self.created_by,
        }
        # Preserve the exact legacy-v1 document shape.  Absence of this field
        # is itself the frozen signal for semantics v1.
        if self.workflow_semantics_version != LEGACY_WORKFLOW_SEMANTICS_VERSION:
            document["workflow_semantics_version"] = self.workflow_semantics_version
        return document

    @classmethod
    def from_dict(cls, value: Mapping[str, Any]) -> "WorkflowSource":
        try:
            return cls(
                workflow_id=str(value["workflow_id"]),
                project_id=str(value["project_id"]),
                analysis_target=AnalysisTarget(str(value["analysis_target"])),
                execution_order=tuple(str(item) for item in value.get("execution_order", ())),
                saturation_enabled=bool(value.get("saturation_enabled", False)),
                custom_steps=tuple(str(item) for item in value.get("custom_steps", ())),
                presets=dict(value.get("presets", {})),
                custom_parameters=dict(value.get("custom_parameters", {})),
                resource_preset=str(value.get("resource_preset", "LOCAL_4")),
                pause_points=tuple(str(item) for item in value.get("pause_points", ())),
                created_at=str(value["created_at"]),
                workflow_name=str(value.get("workflow_name") or value["workflow_id"]),
                execution_mode=str(value.get("execution_mode", "full_auto")),
                input_source=str(value.get("input_source", "project")),
                genes=tuple(str(item) for item in value.get("genes", ("COI", "16S", "18S", "28S"))),
                focal_taxa=tuple(str(item) for item in value.get("focal_taxa", ())),
                biological_outgroups=tuple(str(item) for item in value.get("biological_outgroups", ())),
                rooting_reference=str(value.get("rooting_reference") or ""),
                selected_artifact_ids=tuple(str(item) for item in value.get("selected_artifact_ids", ())),
                coi_dataset=str(value.get("coi_dataset", "COI123")),
                error_policy=str(value.get("error_policy", "stop_dependents")),
                result_label=str(value.get("result_label", "TEST")),
                notes=str(value.get("notes", "")),
                created_by=str(value.get("created_by") or "TreeWeaver"),
                revision=int(value.get("revision", 1)),
                # A missing version is historical v1 even if a future writer
                # changes its preferred schema version.
                schema_version=int(value.get("schema_version", 1)),
                workflow_semantics_version=int(
                    value.get(
                        "workflow_semantics_version",
                        LEGACY_WORKFLOW_SEMANTICS_VERSION,
                    )
                ),
            )
        except (KeyError, TypeError, ValueError) as error:
            raise WorkflowSchemaError(f"Invalid workflow source: {error}") from error


@dataclass(frozen=True)
class ResolvedWorkflow:
    source: WorkflowSource
    run_id: str
    steps: tuple[str, ...]
    auto_added_steps: tuple[str, ...]
    reusable_artifact_ids: tuple[str, ...]
    parallel_groups: tuple[tuple[str, ...], ...]
    resolved_parameters: Mapping[str, Any]
    warnings: tuple[str, ...]
    generated_at: str = field(default_factory=now_iso)
    workflow_semantics_version: int | None = None
    selected_nodes: tuple[str, ...] = ()
    dependency_edges: tuple[tuple[str, str], ...] = ()
    finalizer_waits_for: Mapping[str, tuple[str, ...]] = field(default_factory=dict)

    def __post_init__(self) -> None:
        semantics = (
            self.source.workflow_semantics_version
            if self.workflow_semantics_version is None
            else int(self.workflow_semantics_version)
        )
        object.__setattr__(self, "workflow_semantics_version", semantics)
        if semantics not in SUPPORTED_WORKFLOW_SEMANTICS_VERSIONS:
            raise WorkflowSchemaError("Unsupported resolved workflow semantics")
        if semantics != self.source.workflow_semantics_version:
            raise WorkflowSchemaError(
                "Resolved workflow semantics do not match source workflow"
            )

        try:
            edges = tuple(
                (str(parent), str(child))
                for parent, child in self.dependency_edges
            )
        except (TypeError, ValueError) as error:
            raise WorkflowSchemaError(
                "Each workflow dependency edge must contain two nodes"
            ) from error
        if not isinstance(self.finalizer_waits_for, Mapping):
            raise WorkflowSchemaError("finalizer_waits_for must be a mapping")
        finalizers: dict[str, tuple[str, ...]] = {}
        for step, waits in self.finalizer_waits_for.items():
            if isinstance(waits, (str, bytes)) or not isinstance(
                waits,
                (list, tuple),
            ):
                raise WorkflowSchemaError(
                    "Each finalizer_waits_for value must be a node sequence"
                )
            finalizers[str(step)] = tuple(str(waited) for waited in waits)
        object.__setattr__(self, "dependency_edges", edges)
        object.__setattr__(self, "finalizer_waits_for", finalizers)

        if semantics == LEGACY_WORKFLOW_SEMANTICS_VERSION:
            if self.selected_nodes or edges or finalizers:
                raise WorkflowSchemaError(
                    "Legacy workflow semantics cannot contain explicit DAG fields"
                )
            return
        self._validate_explicit_dag(edges, finalizers)

    def _validate_explicit_dag(
        self,
        edges: tuple[tuple[str, str], ...],
        finalizers: Mapping[str, tuple[str, ...]],
    ) -> None:
        steps = tuple(self.steps)
        selected = tuple(self.selected_nodes)
        if len(set(steps)) != len(steps):
            raise WorkflowSchemaError("Resolved workflow steps contain duplicates")
        if len(set(selected)) != len(selected):
            raise WorkflowSchemaError("Selected workflow nodes contain duplicates")
        if set(selected) != set(steps):
            raise WorkflowSchemaError(
                "Selected workflow nodes must match resolved workflow steps"
            )
        nodes = set(selected)
        if len(set(edges)) != len(edges):
            raise WorkflowSchemaError("Workflow dependency edges contain duplicates")

        positions = {step: index for index, step in enumerate(steps)}
        dependencies: dict[str, list[str]] = {step: [] for step in steps}
        for parent, child in edges:
            if parent not in nodes or child not in nodes:
                raise WorkflowSchemaError(
                    f"Workflow edge has an unknown endpoint: {parent} -> {child}"
                )
            if parent == child:
                raise WorkflowSchemaError(
                    f"Workflow edge cannot be a self-loop: {parent}"
                )
            if positions[parent] >= positions[child]:
                raise WorkflowSchemaError(
                    "Resolved workflow steps are not in topological order: "
                    f"{parent} -> {child}"
                )
            dependencies[child].append(parent)

        finalizer_nodes = set(finalizers)
        for finalizer, waits in finalizers.items():
            if finalizer not in nodes:
                raise WorkflowSchemaError(
                    f"Unknown workflow finalizer: {finalizer}"
                )
            if len(set(waits)) != len(waits):
                raise WorkflowSchemaError(
                    f"Workflow finalizer waits contain duplicates: {finalizer}"
                )
            unknown = set(waits) - nodes
            if unknown:
                raise WorkflowSchemaError(
                    f"Workflow finalizer waits for unknown nodes: {sorted(unknown)}"
                )
            if finalizer in waits:
                raise WorkflowSchemaError(
                    f"Workflow finalizer cannot wait for itself: {finalizer}"
                )
            if dependencies[finalizer]:
                raise WorkflowSchemaError(
                    "A terminal-state finalizer cannot also have hard dependencies: "
                    + finalizer
                )
            for waited in waits:
                if positions[waited] >= positions[finalizer]:
                    raise WorkflowSchemaError(
                        "Finalizer must follow every node it waits for: "
                        f"{waited} -> {finalizer}"
                    )

        # This is redundant with the persisted topological-order check for
        # ordinary edges, but keeps cycle detection explicit if the order
        # validation is ever relaxed.
        visiting: set[str] = set()
        visited: set[str] = set()

        def visit(step: str) -> None:
            if step in visiting:
                raise WorkflowSchemaError(
                    f"Workflow dependency graph contains a cycle at {step}"
                )
            if step in visited:
                return
            visiting.add(step)
            for parent in dependencies[step]:
                visit(parent)
            visiting.remove(step)
            visited.add(step)

        for step in steps:
            visit(step)

        if finalizer_nodes & {
            parent for parent, _child in edges
        }:
            raise WorkflowSchemaError(
                "A terminal-state finalizer cannot be a dependency of another node"
            )

    def to_dict(self) -> dict[str, Any]:
        document = {
            "schema_version": self.source.schema_version,
            "workflow_id": self.source.workflow_id,
            "workflow_revision": self.source.revision,
            "project_id": self.source.project_id,
            "run_id": self.run_id,
            "analysis_target": self.source.analysis_target.value,
            "steps": list(self.steps),
            "auto_added_steps": list(self.auto_added_steps),
            "reusable_artifact_ids": list(self.reusable_artifact_ids),
            "parallel_groups": [list(group) for group in self.parallel_groups],
            "resolved_parameters": dict(self.resolved_parameters),
            "pause_points": list(self.source.pause_points),
            "warnings": list(self.warnings),
            "generated_at": self.generated_at,
            "workflow_name": self.source.workflow_name or self.source.workflow_id,
            "execution_mode": self.source.execution_mode,
            "input_source": self.source.input_source,
            "genes": list(self.source.genes),
            "focal_taxa": list(self.source.focal_taxa),
            "biological_outgroups": list(self.source.biological_outgroups),
            "rooting_reference": self.source.rooting_reference or None,
            "selected_artifact_ids": list(self.source.selected_artifact_ids),
            "coi_dataset": self.source.coi_dataset,
            "error_policy": self.source.error_policy,
            "result_label": self.source.result_label,
            "notes": self.source.notes,
            "created_by": self.source.created_by,
        }
        if (
            self.workflow_semantics_version
            == CURRENT_WORKFLOW_SEMANTICS_VERSION
        ):
            document.update(
                {
                    "workflow_semantics_version": self.workflow_semantics_version,
                    "selected_nodes": list(self.selected_nodes),
                    "dependency_edges": [
                        [parent, child] for parent, child in self.dependency_edges
                    ],
                    "finalizer_waits_for": {
                        step: list(waits)
                        for step, waits in self.finalizer_waits_for.items()
                    },
                }
            )
        return document

    @classmethod
    def from_dict(cls, value: Mapping[str, Any], source: WorkflowSource) -> "ResolvedWorkflow":
        if str(value.get("workflow_id")) != source.workflow_id:
            raise WorkflowSchemaError("Resolved workflow does not match source workflow")
        try:
            schema_version = int(value.get("schema_version", 1))
            if schema_version != source.schema_version:
                raise WorkflowSchemaError(
                    "Resolved workflow schema does not match source workflow"
                )
            raw_edges = value.get("dependency_edges", ())
            if not isinstance(raw_edges, (list, tuple)):
                raise TypeError("dependency_edges must be a list")
            edges: list[tuple[str, str]] = []
            for edge in raw_edges:
                if not isinstance(edge, (list, tuple)) or len(edge) != 2:
                    raise TypeError("each dependency edge must contain two nodes")
                edges.append((str(edge[0]), str(edge[1])))
            raw_finalizers = value.get("finalizer_waits_for", {})
            if not isinstance(raw_finalizers, Mapping):
                raise TypeError("finalizer_waits_for must be an object")
            finalizers: dict[str, tuple[str, ...]] = {}
            for step, waits in raw_finalizers.items():
                if not isinstance(waits, (list, tuple)):
                    raise TypeError(
                        "each finalizer_waits_for value must be a list"
                    )
                finalizers[str(step)] = tuple(str(item) for item in waits)
            return cls(
                source=source,
                run_id=str(value["run_id"]),
                steps=tuple(str(item) for item in value.get("steps", ())),
                auto_added_steps=tuple(str(item) for item in value.get("auto_added_steps", ())),
                reusable_artifact_ids=tuple(str(item) for item in value.get("reusable_artifact_ids", ())),
                parallel_groups=tuple(tuple(str(item) for item in group) for group in value.get("parallel_groups", ())),
                resolved_parameters=dict(value.get("resolved_parameters", {})),
                warnings=tuple(str(item) for item in value.get("warnings", ())),
                generated_at=str(value.get("generated_at") or now_iso()),
                workflow_semantics_version=int(
                    value.get(
                        "workflow_semantics_version",
                        LEGACY_WORKFLOW_SEMANTICS_VERSION,
                    )
                ),
                selected_nodes=tuple(
                    str(item) for item in value.get("selected_nodes", ())
                ),
                dependency_edges=tuple(edges),
                finalizer_waits_for=finalizers,
            )
        except WorkflowSchemaError:
            raise
        except (KeyError, TypeError, ValueError) as error:
            raise WorkflowSchemaError(f"Invalid resolved workflow: {error}") from error


def write_workflow_documents(
    source: WorkflowSource,
    resolved: ResolvedWorkflow,
    project_root: str | Path,
    run_dir: str | Path,
) -> tuple[Path, Path, Path]:
    scope = ProjectScope(Path(project_root))
    root = scope.project_root
    run = scope.require(run_dir, purpose="workflow run directory")
    safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", source.workflow_name or source.workflow_id).strip("._")
    source_path = scope.require(
        root / "workflows" / f"{safe_name or source.workflow_id}.yaml",
        purpose="workflow source document",
    )
    original_path = scope.require(
        run / "workflow.original.yaml",
        purpose="run workflow source snapshot",
    )
    resolved_path = scope.require(
        run / "workflow.resolved.json",
        purpose="resolved workflow document",
    )
    legacy_resolved_path = scope.require(
        run / "resolved_workflow.json",
        purpose="resolved workflow compatibility document",
    )

    # Check every destination before the first write.  In particular, this
    # rejects project/workflows or project/runs symlinks that resolve outside
    # the selected project.
    if source_path.exists():
        raise WorkflowSchemaError(f"Workflow source is immutable: {source_path}")
    if original_path.exists():
        raise WorkflowSchemaError(f"Run workflow source is immutable: {original_path}")
    if resolved_path.exists():
        raise WorkflowSchemaError(f"Resolved workflow is immutable: {resolved_path}")
    if legacy_resolved_path.exists():
        raise WorkflowSchemaError(f"Resolved workflow compatibility file is immutable: {legacy_resolved_path}")

    # JSON is valid YAML 1.2 and keeps one parser for both persisted formats.
    write_json_atomic(source_path, source.to_dict())
    write_json_atomic(original_path, source.to_dict())
    write_json_atomic(resolved_path, resolved.to_dict())
    # Read-only compatibility alias for phase 5A-C runs and external scripts.
    write_json_atomic(legacy_resolved_path, resolved.to_dict())
    return source_path, original_path, resolved_path


def validate_run_workflow(workflow: ResolvedWorkflow, run_dir: str | Path) -> None:
    """Verify a native v2 workflow against its frozen run, without rewriting it.

    Execution APIs must validate supplied in-memory workflows too; using the
    loader alone is insufficient when callers retain or modify an object.
    Historical v1 workflows retain their original loading contract. Older v2
    runs are checked against their existing source/parameter overrides and
    compatibility document, never rebuilt using today's presets or planner.
    """
    from .analysis import AnalysisInstanceConfig, DatasetSnapshot
    from .project import ProjectSchemaError, canonical_json_bytes, read_json_object

    run = Path(run_dir).expanduser().resolve()

    def read_frozen(name: str) -> dict[str, Any]:
        path = run / name
        if not path.is_file() or path.is_symlink():
            raise WorkflowSchemaError(f"Missing or unsafe frozen workflow file: {path}")
        try:
            return read_json_object(path)
        except (OSError, ProjectSchemaError, ValueError) as error:
            raise WorkflowSchemaError(f"Could not read frozen workflow file: {path}") from error

    def require_equal(actual: Any, expected: Any, field: str) -> None:
        if canonical_json_bytes(actual) != canonical_json_bytes(expected):
            raise WorkflowSchemaError(f"Frozen workflow {field} mismatch")

    if workflow.workflow_semantics_version == LEGACY_WORKFLOW_SEMANTICS_VERSION:
        # A caller cannot opt a native run out of validation by relabelling an
        # in-memory object as v1. Genuine historical v1 runs need no new files.
        for name, version_key in (
            ("run_config.json", "schema_version"),
            ("workflow.original.yaml", "workflow_semantics_version"),
            ("workflow.resolved.json", "workflow_semantics_version"),
        ):
            if (run / name).exists():
                try:
                    persisted_version = int(read_frozen(name).get(version_key, 1))
                except (TypeError, ValueError) as error:
                    raise WorkflowSchemaError(f"Invalid frozen version in {name}") from error
                if persisted_version != LEGACY_WORKFLOW_SEMANTICS_VERSION:
                    raise WorkflowSchemaError("Native v2 run cannot execute with legacy v1 semantics")
        return

    source_document = read_frozen("workflow.original.yaml")
    resolved_document = read_frozen("workflow.resolved.json")
    require_equal(workflow.source.to_dict(), source_document, "source snapshot")
    require_equal(workflow.to_dict(), resolved_document, "resolved snapshot")
    try:
        config = AnalysisInstanceConfig.from_dict(read_frozen("run_config.json"))
        snapshot = DatasetSnapshot.from_dict(read_frozen("dataset_snapshot.json"))
    except (ProjectSchemaError, TypeError, ValueError) as error:
        raise WorkflowSchemaError(f"Invalid frozen analysis configuration: {error}") from error
    if workflow.run_id != run.name or config.analysis_id != run.name:
        raise WorkflowSchemaError("Frozen workflow analysis_id does not match its directory")
    require_equal(workflow.source.workflow_id, config.workflow_id, "workflow_id")
    require_equal(workflow.source.project_id, config.project_id, "project_id")
    require_equal(config.overrides.get("workflow_semantics_version"), 2, "semantics")
    require_equal(source_document, config.overrides.get("workflow_source"), "source configuration")
    require_equal(
        workflow.resolved_parameters,
        config.overrides.get("resolved_parameters"),
        "resolved_parameters",
    )

    frozen_resolved = config.overrides.get("resolved_workflow")
    if frozen_resolved is not None:
        require_equal(resolved_document, frozen_resolved, "resolved graph configuration")
    else:
        # Pre-fix v2 runs already have an independent persisted resolved copy.
        # Require agreement without silently upgrading or replanning the run.
        require_equal(
            resolved_document,
            read_frozen("resolved_workflow.json"),
            "historical resolved graph copy",
        )
    # Source values duplicated in the resolved document must agree as well:
    # execution consumes the source for some decisions and resolved values for
    # others, so a valid DAG by itself is not sufficient.
    for key in source_document.keys() & resolved_document.keys():
        require_equal(resolved_document[key], source_document[key], f"source field {key}")
    require_equal(resolved_document.get("workflow_revision"), workflow.source.revision, "source revision")
    context = {
        "analysis_id": config.analysis_id,
        "analysis_type": config.analysis_type,
        "analysis_goal": config.analysis_goal,
        "dataset_id": config.dataset_id,
        "dataset_hash": config.dataset_hash,
    }
    require_equal(workflow.resolved_parameters.get("analysis_context"), context, "analysis_context")
    require_equal(workflow.source.custom_parameters.get("analysis_context"), context, "source analysis_context")
    require_equal(
        workflow.resolved_parameters.get("dataset"),
        {"dataset_id": config.dataset_id, "dataset_hash": config.dataset_hash, "input_scope": "dataset_snapshot"},
        "dataset binding",
    )
    for key in ("analysis_id", "project_id", "dataset_id", "dataset_hash"):
        require_equal(getattr(snapshot, key), getattr(config, key), f"DatasetSnapshot {key}")
    require_equal(sorted(workflow.source.genes), sorted(snapshot.markers), "DatasetSnapshot markers")


def load_run_workflow(run_dir: str | Path) -> ResolvedWorkflow:
    """Load the immutable source snapshot and resolved values for one run."""
    run = Path(run_dir).expanduser().resolve()
    source_path = run / "workflow.original.yaml"
    resolved_path = run / "workflow.resolved.json"
    if not source_path.is_file() or not resolved_path.is_file():
        raise WorkflowSchemaError(f"Run has no complete phase 5 workflow snapshot: {run}")
    from .project import read_json_object

    source = WorkflowSource.from_dict(read_json_object(source_path))
    resolved = ResolvedWorkflow.from_dict(read_json_object(resolved_path), source)
    if resolved.run_id != run.name:
        raise WorkflowSchemaError("Resolved workflow run_id does not match its directory")
    validate_run_workflow(resolved, run)
    return resolved
