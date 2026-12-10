"""Non-interactive planning for ARKHE's default phylogenetic workflow."""

from __future__ import annotations

import hashlib
import json
from copy import deepcopy
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from .artifact_registry import ArtifactRegistry, project_identifier, validate_external_artifact
from .artifacts import (
    Artifact,
    ArtifactQuery,
    ArtifactSelection,
    ArtifactStatus,
    TaxonScope,
)
from .dependency_graph import (
    BI_ROOTING,
    CLIPKIT,
    CONCATENATION,
    FASTA_QC,
    FINAL_REPORT,
    INPUT_VALIDATION,
    IQTREE,
    MAFFT,
    ML_ROOTING,
    MRBAYES,
    ROOTING_COMPARISON,
    STEP_LABELS,
    TAXON_OVERLAP,
    DependencyGraph,
)
from .project import (
    ProjectConfig,
    ProjectError,
    RunConfig,
    now_iso,
    read_json_object,
    write_json_atomic,
)


WORKFLOW_SCHEMA_VERSION = 1


class StepState(str, Enum):
    NOT_STARTED = "NOT_STARTED"
    READY = "READY"
    RUNNING = "RUNNING"
    COMPLETED = "COMPLETED"
    COMPLETED_WITH_WARNINGS = "COMPLETED_WITH_WARNINGS"
    FAILED = "FAILED"
    INTERRUPTED = "INTERRUPTED"
    STALE = "STALE"
    BLOCKED = "BLOCKED"


@dataclass(frozen=True)
class WorkflowStep:
    step_id: str
    label: str
    dependencies: tuple[str, ...]
    state: StepState
    fingerprint: str
    selected_artifact_ids: tuple[str, ...] = ()
    candidate_artifact_ids: tuple[str, ...] = ()
    warnings: tuple[str, ...] = ()
    blocking_reason_codes: tuple[str, ...] = ()
    partial: bool = False

    def to_dict(self) -> dict[str, Any]:
        return {
            "step_id": self.step_id,
            "label": self.label,
            "dependencies": list(self.dependencies),
            "state": self.state.value,
            "fingerprint": self.fingerprint,
            "selected_artifact_ids": list(self.selected_artifact_ids),
            "candidate_artifact_ids": list(self.candidate_artifact_ids),
            "warnings": list(self.warnings),
            "blocking_reason_codes": list(self.blocking_reason_codes),
            "partial": self.partial,
        }


@dataclass(frozen=True)
class BlockingReason:
    step_id: str
    code: str
    reason: str
    affected_files: tuple[str, ...] = ()
    affected_taxa: tuple[str, ...] = ()
    resolution: str = ""
    menu: str = ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "step_id": self.step_id,
            "code": self.code,
            "reason": self.reason,
            "affected_files": list(self.affected_files),
            "affected_taxa": list(self.affected_taxa),
            "resolution": self.resolution,
            "menu": self.menu,
        }


@dataclass(frozen=True)
class WorkflowPlan:
    project_id: str
    run_id: str
    generated_at: str
    steps: tuple[WorkflowStep, ...]
    recommended_next_step: str | None
    planned_steps: tuple[str, ...]
    reusable_steps: tuple[str, ...]
    blocking_reasons: tuple[BlockingReason, ...]
    warnings: tuple[str, ...]
    selected_artifacts: dict[str, tuple[str, ...]]
    candidate_artifacts: dict[str, tuple[str, ...]]
    artifact_lineage: dict[str, tuple[str, ...]]
    artifact_details: dict[str, dict[str, str]]
    output_dir: str
    formal_complete_report: bool
    schema_version: int = WORKFLOW_SCHEMA_VERSION

    @property
    def step_map(self) -> dict[str, WorkflowStep]:
        return {step.step_id: step for step in self.steps}

    def state_of(self, step_id: str) -> StepState:
        return self.step_map[step_id].state

    def _steps_with(self, *states: StepState) -> tuple[str, ...]:
        selected = set(states)
        return tuple(step.step_id for step in self.steps if step.state in selected)

    @property
    def completed_steps(self) -> tuple[str, ...]:
        return self._steps_with(StepState.COMPLETED, StepState.COMPLETED_WITH_WARNINGS)

    @property
    def ready_steps(self) -> tuple[str, ...]:
        return self._steps_with(StepState.READY)

    @property
    def stale_steps(self) -> tuple[str, ...]:
        return self._steps_with(StepState.STALE)

    @property
    def blocked_steps(self) -> tuple[str, ...]:
        return self._steps_with(StepState.BLOCKED)

    @property
    def failed_steps(self) -> tuple[str, ...]:
        return self._steps_with(StepState.FAILED)

    @property
    def interrupted_steps(self) -> tuple[str, ...]:
        return self._steps_with(StepState.INTERRUPTED)

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "project_id": self.project_id,
            "run_id": self.run_id,
            "generated_at": self.generated_at,
            "steps": [step.to_dict() for step in self.steps],
            "step_fingerprints": {
                step.step_id: step.fingerprint for step in self.steps
            },
            "completed_steps": list(self.completed_steps),
            "reusable_steps": list(self.reusable_steps),
            "ready_steps": list(self.ready_steps),
            "stale_steps": list(self.stale_steps),
            "blocked_steps": list(self.blocked_steps),
            "failed_steps": list(self.failed_steps),
            "interrupted_steps": list(self.interrupted_steps),
            "recommended_next_step": self.recommended_next_step,
            "planned_steps": list(self.planned_steps),
            "blocking_reasons": [reason.to_dict() for reason in self.blocking_reasons],
            "warnings": list(self.warnings),
            "selected_artifacts": {
                key: list(value) for key, value in self.selected_artifacts.items()
            },
            "candidate_artifacts": {
                key: list(value) for key, value in self.candidate_artifacts.items()
            },
            "artifact_lineage": {
                key: list(value) for key, value in self.artifact_lineage.items()
            },
            "artifact_details": self.artifact_details,
            "output_dir": self.output_dir,
            "formal_complete_report": self.formal_complete_report,
        }


def _canonical_hash(value: Mapping[str, Any]) -> str:
    payload = json.dumps(
        value,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
        default=str,
    ).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def _nested(mapping: Mapping[str, Any], key: str) -> dict[str, Any]:
    value = mapping.get(key, {})
    return dict(value) if isinstance(value, Mapping) else {}


def effective_analysis_defaults(
    project: ProjectConfig,
    run_config: RunConfig | None,
) -> dict[str, Any]:
    """Merge run-only overrides without mutating project-level defaults."""
    result = deepcopy(project.analysis_defaults)
    if run_config is None:
        return result
    for section, raw_values in run_config.overrides.items():
        if isinstance(raw_values, Mapping):
            existing = result.get(section, {})
            merged = dict(existing) if isinstance(existing, Mapping) else {}
            merged.update(deepcopy(dict(raw_values)))
            result[str(section)] = merged
        else:
            result[str(section)] = deepcopy(raw_values)
    return result


def _merged_step_config(
    project: ProjectConfig,
    run_config: RunConfig | None,
    step_id: str,
) -> dict[str, Any]:
    defaults = _nested(effective_analysis_defaults(project, run_config), step_id)
    aliases = {
        FASTA_QC: "qc",
        CONCATENATION: "concatenation",
        IQTREE: "iqtree",
        MRBAYES: "mrbayes",
    }
    if not defaults and step_id in aliases:
        defaults = _nested(project.analysis_defaults, aliases[step_id])
    return dict(defaults)


def compute_step_fingerprint(
    step_id: str,
    project: ProjectConfig,
    run_config: RunConfig | None,
    artifacts: Iterable[Artifact],
    tool_versions: Mapping[str, str],
    arkhe_version: str,
) -> str:
    """Hash only inputs and settings that scientifically affect one step."""
    artifact_values = sorted(
        (
            artifact.artifact_id,
            artifact.output_hash,
            artifact.status.value,
        )
        for artifact in artifacts
    )
    project_slice: dict[str, Any] = {
        "genes": [gene.gene_name for gene in project.genes],
    }
    if step_id in {INPUT_VALIDATION, FASTA_QC, TAXON_OVERLAP}:
        project_slice["taxon_metadata_file"] = project.taxon_metadata_file
    if step_id in {CONCATENATION, IQTREE, MRBAYES}:
        project_slice["gene_order"] = [gene.gene_name for gene in project.genes]
    if step_id in {ML_ROOTING, BI_ROOTING, ROOTING_COMPARISON, FINAL_REPORT}:
        project_slice.update(
            {
                "biological_outgroups": list(project.biological_outgroups),
                "rooting_reference": list(project.rooting_reference_taxa),
            }
        )
    relevant_tools = {
        MAFFT: ("mafft",),
        CLIPKIT: ("clipkit",),
        IQTREE: ("iqtree",),
        MRBAYES: ("mrbayes",),
        ML_ROOTING: ("dendropy",),
        BI_ROOTING: ("dendropy",),
        ROOTING_COMPARISON: ("dendropy",),
    }.get(step_id, ())
    return _canonical_hash(
        {
            "schema_version": WORKFLOW_SCHEMA_VERSION,
            "step_id": step_id,
            "project": project_slice,
            "config": _merged_step_config(project, run_config, step_id),
            "artifacts": artifact_values,
            "software_versions": {
                key: tool_versions.get(key, "unknown") for key in relevant_tools
            },
            # Frozen workflow-schema-v1 key. Renaming it would invalidate every
            # existing step fingerprint even when scientific inputs are unchanged.
            "treeweaver_version": arkhe_version,
        }
    )


class WorkflowPlanner:
    """Determine progress, reusable inputs, blockers, and a recommended plan."""

    def __init__(
        self,
        project: ProjectConfig,
        run_config: RunConfig | None,
        registry: ArtifactRegistry,
        tool_versions: Mapping[str, str] | None = None,
        arkhe_version: str = "unknown",
        graph: DependencyGraph | None = None,
        runtime_flags: Mapping[str, Any] | None = None,
        prior_states: Mapping[str, str | StepState] | None = None,
        treeweaver_version: str | None = None,
    ) -> None:
        self.project = project
        self.run_config = run_config
        self.registry = registry
        self.tool_versions = dict(tool_versions or {})
        self.arkhe_version = (
            treeweaver_version
            if treeweaver_version is not None and arkhe_version == "unknown"
            else arkhe_version
        )
        self.graph = graph or DependencyGraph.default()
        self.flags = dict(runtime_flags or {})
        self.prior_states = dict(prior_states or {})
        self.genes = tuple(gene.gene_name for gene in project.genes)

    def _selection(self, artifact_types: Sequence[str], gene: str = "", scope: TaxonScope | None = None) -> ArtifactSelection:
        return self.registry.select(
            ArtifactQuery(tuple(artifact_types), gene=gene, taxon_scope=scope)
        )

    def _select_per_gene(
        self,
        artifact_types: Sequence[str],
        scope: TaxonScope | None = None,
    ) -> tuple[list[Artifact], list[Artifact], list[str]]:
        selected: list[Artifact] = []
        candidates: list[Artifact] = []
        missing: list[str] = []
        for gene in self.genes:
            choice = self._selection(artifact_types, gene, scope)
            candidates.extend(choice.candidates)
            if choice.recommended is None:
                missing.append(gene)
            else:
                selected.append(choice.recommended)
        return selected, candidates, missing

    def _select_clipkit_inputs(self) -> tuple[list[Artifact], list[Artifact], list[str]]:
        """Require codon-preserving inputs only for protein-coding genes."""
        selected: list[Artifact] = []
        candidates: list[Artifact] = []
        missing: list[str] = []
        for gene in self.project.genes:
            artifact_types = (
                ("codon_alignment",)
                if gene.marker_type.casefold() == "protein-coding"
                else ("aligned_fasta",)
            )
            choice = self._selection(
                artifact_types,
                gene.gene_name,
                TaxonScope.ALL,
            )
            candidates.extend(choice.candidates)
            if choice.recommended is None:
                missing.append(gene.gene_name)
            else:
                selected.append(choice.recommended)
        return selected, candidates, missing

    def _inputs_for_step(self, step_id: str) -> tuple[list[Artifact], list[Artifact], list[str]]:
        if step_id == INPUT_VALIDATION:
            selected, candidates, missing = self._select_per_gene(
                ("raw_fasta", "external_fasta"), TaxonScope.ALL
            )
            metadata = self._selection(("taxon_metadata",), scope=TaxonScope.ALL)
            candidates.extend(metadata.candidates)
            if metadata.recommended is None:
                missing.append("taxa.tsv")
            else:
                selected.append(metadata.recommended)
            return selected, candidates, missing
        if step_id == FASTA_QC:
            return self._select_per_gene(("raw_fasta", "external_fasta"), TaxonScope.ALL)
        if step_id == TAXON_OVERLAP:
            return self._select_per_gene(("clean_fasta", "external_fasta"), TaxonScope.ALL)
        if step_id == MAFFT:
            return self._select_per_gene(("clean_fasta",), TaxonScope.ALL)
        if step_id == CLIPKIT:
            return self._select_clipkit_inputs()
        if step_id == CONCATENATION:
            return self._select_per_gene(("trimmed_alignment",), TaxonScope.ALL)
        if step_id in {IQTREE, MRBAYES}:
            selected: list[Artifact] = []
            candidates: list[Artifact] = []
            missing: list[str] = []
            required_types = ["concatenated_matrix", "partition_file"]
            if step_id == MRBAYES:
                required_types.append("concatenation_info")
            for artifact_type in required_types:
                choice = self._selection((artifact_type,))
                candidates.extend(choice.candidates)
                if choice.recommended is None:
                    missing.append(artifact_type)
                else:
                    selected.append(choice.recommended)
            return selected, candidates, missing
        if step_id == ML_ROOTING:
            choice = self._selection(("iqtree_tree", "unrooted_tree"))
            return ([choice.recommended] if choice.recommended else [], list(choice.candidates), [] if choice.recommended else ["ML tree"])
        if step_id == BI_ROOTING:
            choice = self._selection(("mrbayes_tree", "unrooted_tree"))
            return ([choice.recommended] if choice.recommended else [], list(choice.candidates), [] if choice.recommended else ["BI tree"])
        if step_id == ROOTING_COMPARISON:
            selected = []
            candidates = []
            missing = []
            for label, types in (("ML tree", ("iqtree_tree",)), ("BI tree", ("mrbayes_tree",))):
                choice = self._selection(types)
                candidates.extend(choice.candidates)
                if choice.recommended is None:
                    missing.append(label)
                else:
                    selected.append(choice.recommended)
            return selected, candidates, missing
        if step_id == FINAL_REPORT:
            candidates = [
                item for item in self.registry.artifacts
                if item.status is ArtifactStatus.VALID
            ]
            primary = [item for item in candidates if item.artifact_class.value == "primary"]
            return primary, candidates, []
        return [], [], []

    def _outputs_for_step(self, step_id: str) -> tuple[list[Artifact], list[str]]:
        if step_id == INPUT_VALIDATION:
            selected, _, missing = self._inputs_for_step(step_id)
            return selected, missing
        per_gene = {
            FASTA_QC: ("clean_fasta",),
            MAFFT: ("aligned_fasta",),
            CLIPKIT: ("trimmed_alignment",),
        }
        if step_id in per_gene:
            selected, _, missing = self._select_per_gene(per_gene[step_id], TaxonScope.ALL)
            return selected, missing
        required_groups: dict[str, tuple[tuple[str, ...], ...]] = {
            TAXON_OVERLAP: (("taxon_gene_matrix",), ("validation_report",)),
            CONCATENATION: (("concatenated_matrix",), ("partition_file",), ("concatenation_info",)),
            IQTREE: (("iqtree_tree",), ("iqtree_model",), ("iqtree_log",)),
            MRBAYES: (("mrbayes_tree",), ("mrbayes_convergence_report",)),
            ML_ROOTING: (("rooted_tree",),),
            BI_ROOTING: (("rooted_tree",),),
            ROOTING_COMPARISON: (("tree_comparison_report", "shared_clades_tree"),),
            FINAL_REPORT: (("report",),),
        }
        outputs: list[Artifact] = []
        missing: list[str] = []
        for group in required_groups.get(step_id, ()):
            candidates = [
                item
                for item in self.registry.query(ArtifactQuery(group))
                if item.producer_step == step_id
                or (step_id == ROOTING_COMPARISON and item.producer_step == "rooting_comparison")
                or (step_id == FINAL_REPORT and item.producer_step == "final_report")
                or (step_id == TAXON_OVERLAP and item.producer_step == "taxon_overlap")
            ]
            if step_id in {ML_ROOTING, BI_ROOTING}:
                source_name = "iqtree" if step_id == ML_ROOTING else "mrbayes"
                candidates = [
                    item for item in candidates
                    if item.parameters.get("tree_source") in {None, "", source_name}
                ]
            candidates.sort(key=lambda item: (item.run_id == self.registry.run_id, item.created_at, item.artifact_id), reverse=True)
            if candidates:
                outputs.append(candidates[0])
            else:
                missing.append("/".join(group))
        return outputs, missing

    @staticmethod
    def _coerce_prior(value: str | StepState | None) -> StepState | None:
        if value is None:
            return None
        if isinstance(value, StepState):
            return value
        normalized = str(value).strip().upper()
        aliases = {
            "SUCCEEDED": StepState.COMPLETED,
            "WARNING": StepState.COMPLETED_WITH_WARNINGS,
            "DRY_RUN": StepState.INTERRUPTED,
            "SKIPPED": StepState.INTERRUPTED,
        }
        try:
            return StepState(normalized)
        except ValueError:
            return aliases.get(normalized)

    def _historical_outputs_match_current_config(
        self,
        step_id: str,
        outputs: Sequence[Artifact],
    ) -> bool:
        """Allow cross-run reuse when relevant config matches and versions are unknown."""
        historical_run_ids = {
            item.run_id
            for item in outputs
            if item.run_id not in {self.registry.run_id, "project"}
        }
        if not historical_run_ids or any(
            item.run_id in {self.registry.run_id, "project"} for item in outputs
        ):
            return False
        current_config = _merged_step_config(
            self.project,
            self.run_config,
            step_id,
        )
        current_gene_order = tuple(gene.gene_name for gene in self.project.genes)
        for run_id in historical_run_ids:
            path = self.registry.project_root / "runs" / run_id / "run_config.json"
            if not path.is_file():
                return False
            try:
                historical_run = RunConfig.from_dict(read_json_object(path))
                historical_project = ProjectConfig.from_dict(
                    historical_run.project_snapshot
                )
            except (OSError, ValueError, ProjectError):
                return False
            if tuple(gene.gene_name for gene in historical_project.genes) != current_gene_order:
                return False
            if _merged_step_config(
                historical_project,
                historical_run,
                step_id,
            ) != current_config:
                return False
            if step_id in {ML_ROOTING, BI_ROOTING, ROOTING_COMPARISON, FINAL_REPORT}:
                if (
                    historical_project.biological_outgroups
                    != self.project.biological_outgroups
                    or historical_project.rooting_reference_taxa
                    != self.project.rooting_reference_taxa
                ):
                    return False
        relevant_tools = {
            MAFFT: ("mafft",),
            CLIPKIT: ("clipkit",),
            IQTREE: ("iqtree",),
            MRBAYES: ("mrbayes",),
            ML_ROOTING: ("dendropy",),
            BI_ROOTING: ("dendropy",),
            ROOTING_COMPARISON: ("dendropy",),
        }.get(step_id, ())
        return all(
            str(self.tool_versions.get(tool, "unknown")).lower()
            in {"", "unknown", "not_found", "not_recorded"}
            for tool in relevant_tools
        )

    def _special_blockers(
        self,
        step_id: str,
        missing_inputs: Sequence[str],
        selected_inputs: Sequence[Artifact],
    ) -> list[BlockingReason]:
        blockers: list[BlockingReason] = []
        if step_id == INPUT_VALIDATION and missing_inputs:
            blockers.append(
                BlockingReason(
                    step_id,
                    "missing_project_inputs",
                    "Project input validation cannot finish because configured files are missing.",
                    tuple(missing_inputs),
                    resolution="Add the four configured FASTA files and a valid taxa.tsv.",
                    menu="Project settings",
                )
            )
        if step_id != INPUT_VALIDATION and self.flags.get("qc_fatal"):
            blockers.append(
                BlockingReason(
                    step_id,
                    "qc_fatal",
                    "FASTA QC reported a fatal data error.",
                    tuple(str(item) for item in self.flags.get("qc_fatal_files", ())),
                    tuple(str(item) for item in self.flags.get("qc_fatal_taxa", ())),
                    "Resolve fatal QC records and rerun FASTA QC.",
                    "Single-step > FASTA QC",
                )
            )
        if step_id not in {INPUT_VALIDATION, FASTA_QC} and self.flags.get("taxon_conflicts"):
            blockers.append(
                BlockingReason(
                    step_id,
                    "taxon_metadata_conflict",
                    "taxa.tsv and FASTA identifiers contain unresolved conflicts.",
                    affected_taxa=tuple(str(item) for item in self.flags.get("conflicting_taxa", ())),
                    resolution="Resolve taxon_id conflicts and rerun the metadata audit.",
                    menu="Project management > Audit taxa.tsv",
                )
            )
        if step_id not in {INPUT_VALIDATION, FASTA_QC} and self.flags.get("no_ingroup"):
            blockers.append(
                BlockingReason(
                    step_id,
                    "no_ingroup",
                    "No usable ingroup taxon is available.",
                    resolution="Assign at least one sequenced taxon the ingroup role.",
                    menu="Project settings > taxa.tsv",
                )
            )
        concat_mode = str(
            _merged_step_config(self.project, self.run_config, CONCATENATION).get("mode", "allow-missing")
        ).lower()
        alignment_validations = []
        if step_id == CONCATENATION:
            for artifact in selected_inputs:
                validation = dict(artifact.validation)
                if not validation.get("taxon_ids"):
                    validation = validate_external_artifact(
                        self.registry.resolve_path(artifact), artifact.artifact_type
                    )
                alignment_validations.append((artifact, validation))
        taxon_sets = [
            set(str(item) for item in validation.get("taxon_ids", []))
            for _artifact, validation in alignment_validations
            if validation.get("taxon_ids")
        ]
        inferred_taxon_mismatch = len(taxon_sets) > 1 and any(
            taxon_set != taxon_sets[0] for taxon_set in taxon_sets[1:]
        )
        if step_id == CONCATENATION and concat_mode == "strict" and (
            self.flags.get("strict_taxon_mismatch") or inferred_taxon_mismatch
        ):
            difference_taxa = set(str(item) for item in self.flags.get("strict_difference_taxa", ()))
            if inferred_taxon_mismatch:
                union = set().union(*taxon_sets)
                intersection = set.intersection(*taxon_sets)
                difference_taxa.update(union - intersection)
            blockers.append(
                BlockingReason(
                    step_id,
                    "strict_taxon_mismatch",
                    "Strict concatenation requires identical taxon sets across all genes.",
                    tuple(str(item) for item in self.flags.get("strict_difference_files", ())),
                    tuple(sorted(difference_taxa)),
                    "Review the taxon-set difference report or explicitly change project mode.",
                    "Project settings > Analysis defaults",
                )
            )
        inferred_unequal = any(
            any("not equal length" in str(error) for error in validation.get("errors", []))
            for _artifact, validation in alignment_validations
        )
        if step_id == CONCATENATION and (
            self.flags.get("unequal_alignment_lengths") or inferred_unequal
        ):
            blockers.append(
                BlockingReason(
                    step_id,
                    "unequal_alignment_lengths",
                    "At least one selected alignment contains unequal sequence lengths.",
                    tuple(str(item) for item in self.flags.get("unequal_alignment_files", ())),
                    resolution="Repair or re-run the affected alignment before concatenation.",
                    menu="Single-step > MAFFT / ClipKIT",
                )
            )
        if step_id == MRBAYES and self.flags.get("mrbayes_models_incomplete"):
            blockers.append(
                BlockingReason(
                    step_id,
                    "mrbayes_models_incomplete",
                    "MrBayes partition model configuration is incomplete.",
                    resolution="Configure every partition model explicitly.",
                    menu="Project settings > Analysis defaults",
                )
            )
        if step_id in {ML_ROOTING, BI_ROOTING, ROOTING_COMPARISON}:
            if self.flags.get("rooting_required") and not self.project.rooting_reference_taxa:
                blockers.append(
                    BlockingReason(
                        step_id,
                        "missing_rooting_reference",
                        "Automatic rooting is required but no rooting_reference is configured.",
                        resolution="Choose one outgroup taxon or an explicit outgroup clade.",
                        menu="Project settings > rooting_reference",
                    )
                )
            if self.flags.get("outgroup_nonmonophyletic"):
                blockers.append(
                    BlockingReason(
                        step_id,
                        "outgroup_nonmonophyletic",
                        "The configured multi-taxon outgroup is not monophyletic in the selected tree.",
                        affected_taxa=tuple(self.project.rooting_reference_taxa),
                        resolution="Inspect the unrooted tree and select a valid rooting reference.",
                        menu="Single-step > Rooting",
                    )
                )
        if step_id == ROOTING_COMPARISON and self.flags.get("ml_bi_taxon_mismatch"):
            blockers.append(
                BlockingReason(
                    step_id,
                    "ml_bi_taxon_mismatch",
                    "ML and BI trees do not contain identical taxon sets.",
                    affected_taxa=tuple(str(item) for item in self.flags.get("ml_bi_taxon_difference", ())),
                    resolution="Keep the trees separate or regenerate them from matching matrices.",
                    menu="Status and results > Tree comparison report",
                )
            )
        return blockers

    def plan(self) -> WorkflowPlan:
        step_results: list[WorkflowStep] = []
        reasons: list[BlockingReason] = []
        all_warnings: list[str] = []
        selected_map: dict[str, tuple[str, ...]] = {}
        candidate_map: dict[str, tuple[str, ...]] = {}
        state_map: dict[str, StepState] = {}

        for step_id in self.graph.order:
            inputs, candidates, missing_inputs = self._inputs_for_step(step_id)
            selected_map[step_id] = tuple(item.artifact_id for item in inputs)
            candidate_map[step_id] = tuple(dict.fromkeys(item.artifact_id for item in candidates))
            fingerprint = compute_step_fingerprint(
                step_id,
                self.project,
                self.run_config,
                inputs,
                self.tool_versions,
                self.arkhe_version,
            )
            outputs, missing_outputs = self._outputs_for_step(step_id)
            prior = self._coerce_prior(self.prior_states.get(step_id))
            warnings: list[str] = []
            blockers = self._special_blockers(step_id, missing_inputs, inputs)

            if prior in {StepState.RUNNING, StepState.FAILED, StepState.INTERRUPTED}:
                state = prior
            elif outputs and not missing_outputs:
                fingerprint_values = {
                    str(item.parameters.get("step_fingerprint") or "") for item in outputs
                }
                if any(item.status is ArtifactStatus.STALE for item in outputs):
                    state = StepState.STALE
                elif fingerprint_values - {"", fingerprint}:
                    if self._historical_outputs_match_current_config(step_id, outputs):
                        state = StepState.COMPLETED_WITH_WARNINGS
                        warnings.append(
                            "Historical result reused because relevant configuration and lineage "
                            "match; the current run has no tool-version record for exact fingerprint comparison."
                        )
                    else:
                        state = StepState.STALE
                        self.registry.mark_stale(
                            (item.artifact_id for item in outputs),
                            f"{step_id} fingerprint changed",
                            cascade=True,
                        )
                        warnings.append("A result exists but its step fingerprint no longer matches.")
                elif "" in fingerprint_values:
                    state = StepState.COMPLETED_WITH_WARNINGS
                    if all(item.parameters.get("provenance_verified") for item in outputs):
                        for item in outputs:
                            self.registry._artifacts[item.artifact_id] = item.updated(
                                parameters={**item.parameters, "step_fingerprint": fingerprint},
                                updated_at=now_iso(),
                            )
                        warnings.append(
                            "Verified legacy provenance was adopted and assigned a workflow fingerprint."
                        )
                    else:
                        warnings.append(
                            "Reusable result predates workflow fingerprints; provenance should be reviewed."
                        )
                else:
                    state = StepState.COMPLETED
            elif any(
                item.status is ArtifactStatus.STALE
                for item in self.registry.artifacts
                if item.producer_step == step_id
            ):
                state = StepState.STALE
            elif blockers:
                state = StepState.BLOCKED
            else:
                parent_states = [state_map[parent] for parent in self.graph.parents(step_id)]
                parents_available = all(
                    value in {StepState.COMPLETED, StepState.COMPLETED_WITH_WARNINGS}
                    for value in parent_states
                )
                if step_id == INPUT_VALIDATION:
                    state = StepState.READY
                elif step_id == FINAL_REPORT:
                    any_analysis = any(
                        state_map.get(candidate) in {
                            StepState.COMPLETED,
                            StepState.COMPLETED_WITH_WARNINGS,
                        }
                        for candidate in (CONCATENATION, IQTREE, MRBAYES, ML_ROOTING, BI_ROOTING, ROOTING_COMPARISON)
                    )
                    state = StepState.READY if any_analysis else StepState.NOT_STARTED
                elif parents_available and not missing_inputs:
                    state = StepState.READY
                elif parents_available and missing_inputs:
                    failed_external = [
                        item for item in self.registry.artifacts
                        if item.source == "external"
                        and item.status is ArtifactStatus.FAILED
                        and (not item.gene or item.gene in missing_inputs)
                    ]
                    stale_candidates = [
                        item for item in self.registry.artifacts
                        if item.status is ArtifactStatus.STALE
                        and (
                            item.gene in missing_inputs
                            or item.artifact_type in missing_inputs
                        )
                    ]
                    if failed_external:
                        blockers.append(
                            BlockingReason(
                                step_id,
                                "external_artifact_validation_failed",
                                "An imported external artifact failed format or QC validation.",
                                tuple(item.path for item in failed_external),
                                resolution="Inspect validation errors or import a corrected file.",
                                menu="Artifact sources > Import external file",
                            )
                        )
                    if stale_candidates:
                        blockers.append(
                            BlockingReason(
                                step_id,
                                "stale_required_artifact",
                                "Only stale artifacts are available for a required input.",
                                tuple(item.path for item in stale_candidates),
                                resolution="Regenerate the upstream result or select a valid alternative.",
                                menu="Artifact sources > Stale results",
                            )
                        )
                    missing_reason = BlockingReason(
                        step_id,
                        "missing_required_artifact",
                        "Required valid input artifact is unavailable.",
                        tuple(missing_inputs),
                        resolution="Run the upstream step or import and validate a compatible artifact.",
                        menu="Single-step or artifact sources",
                    )
                    blockers.append(missing_reason)
                    state = StepState.BLOCKED
                elif any(
                    value in {StepState.FAILED, StepState.INTERRUPTED, StepState.STALE, StepState.BLOCKED}
                    for value in parent_states
                ):
                    parent_labels = [
                        STEP_LABELS[parent]
                        for parent in self.graph.parents(step_id)
                        if state_map[parent] in {
                            StepState.FAILED,
                            StepState.INTERRUPTED,
                            StepState.STALE,
                            StepState.BLOCKED,
                        }
                    ]
                    blockers.append(
                        BlockingReason(
                            step_id,
                            "upstream_not_valid",
                            "An upstream step is failed, interrupted, stale, or blocked.",
                            tuple(parent_labels),
                            resolution="Resolve or rerun the named upstream step.",
                            menu="Recommended workflow",
                        )
                    )
                    state = StepState.BLOCKED
                else:
                    state = StepState.NOT_STARTED

            if blockers and state not in {
                StepState.COMPLETED,
                StepState.COMPLETED_WITH_WARNINGS,
                StepState.RUNNING,
                StepState.FAILED,
                StepState.INTERRUPTED,
                StepState.STALE,
            }:
                state = StepState.BLOCKED if step_id != INPUT_VALIDATION else StepState.READY
            reasons.extend(blockers)
            all_warnings.extend(warnings)
            state_map[step_id] = state
            step_results.append(
                WorkflowStep(
                    step_id=step_id,
                    label=STEP_LABELS[step_id],
                    dependencies=self.graph.parents(step_id),
                    state=state,
                    fingerprint=fingerprint,
                    selected_artifact_ids=selected_map[step_id],
                    candidate_artifact_ids=candidate_map[step_id],
                    warnings=tuple(warnings),
                    blocking_reason_codes=tuple(reason.code for reason in blockers),
                    partial=step_id == FINAL_REPORT and state is StepState.READY,
                )
            )

        actionable_order = (
            INPUT_VALIDATION, FASTA_QC, TAXON_OVERLAP, MAFFT, CLIPKIT,
            CONCATENATION, IQTREE, MRBAYES, ROOTING_COMPARISON,
            ML_ROOTING, BI_ROOTING, FINAL_REPORT,
        )
        recommended = next(
            (
                step for step in actionable_order
                if state_map[step] in {
                    StepState.READY,
                    StepState.STALE,
                    StepState.FAILED,
                    StepState.INTERRUPTED,
                }
            ),
            None,
        )
        reusable = tuple(
            step.step_id
            for step in step_results
            if step.state in {StepState.COMPLETED, StepState.COMPLETED_WITH_WARNINGS}
        )
        planned = tuple(
            step
            for step in actionable_order
            if state_map[step] in {
                StepState.READY,
                StepState.NOT_STARTED,
                StepState.STALE,
                StepState.FAILED,
                StepState.INTERRUPTED,
            }
            and step not in reusable
        )
        formal_complete = all(
            state_map[step] in {StepState.COMPLETED, StepState.COMPLETED_WITH_WARNINGS}
            for step in (IQTREE, MRBAYES, ROOTING_COMPARISON)
        )
        lineage: dict[str, tuple[str, ...]] = {}
        for artifact_ids in selected_map.values():
            for artifact_id in artifact_ids:
                if artifact_id not in lineage:
                    lineage[artifact_id] = tuple(
                        item.artifact_id for item in self.registry.lineage(artifact_id)
                    )
        involved_ids = {
            artifact_id
            for mapping in (selected_map, candidate_map)
            for values in mapping.values()
            for artifact_id in values
        }
        details = {
            item.artifact_id: {
                "artifact_type": item.artifact_type,
                "gene": item.gene,
                "taxon_scope": item.taxon_scope.value,
                "path": item.path,
                "status": item.status.value,
                "run_id": item.run_id,
                "producer_step": item.producer_step,
            }
            for item in self.registry.artifacts
            if item.artifact_id in involved_ids
        }
        return WorkflowPlan(
            project_id=self.registry.project_id or project_identifier(self.project),
            run_id=self.registry.run_id,
            generated_at=now_iso(),
            steps=tuple(step_results),
            recommended_next_step=recommended,
            planned_steps=planned,
            reusable_steps=reusable,
            blocking_reasons=tuple(reasons),
            warnings=tuple(dict.fromkeys(all_warnings)),
            selected_artifacts=selected_map,
            candidate_artifacts=candidate_map,
            artifact_lineage=lineage,
            artifact_details=details,
            output_dir=str(self.registry.registry_path.parent),
            formal_complete_report=formal_complete,
        )


def attempted_step_requires_stop(plan: WorkflowPlan, step_id: str) -> bool:
    """Stop an approved batch immediately after a failed or blocked attempt."""
    return plan.state_of(step_id) in {
        StepState.FAILED,
        StepState.INTERRUPTED,
        StepState.BLOCKED,
    }


def write_workflow_outputs(plan: WorkflowPlan, run_dir: str | Path) -> tuple[Path, Path]:
    """Persist the planner result and a compact machine-readable status."""
    destination = Path(run_dir).expanduser().resolve()
    plan_path = write_json_atomic(destination / "workflow_plan.json", plan.to_dict())
    status = {
        "schema_version": WORKFLOW_SCHEMA_VERSION,
        "project_id": plan.project_id,
        "run_id": plan.run_id,
        "generated_at": plan.generated_at,
        "steps": {
            step.step_id: {
                "state": step.state.value,
                "fingerprint": step.fingerprint,
                "warnings": list(step.warnings),
                "blocking_reason_codes": list(step.blocking_reason_codes),
            }
            for step in plan.steps
        },
        "recommended_next_step": plan.recommended_next_step,
        "selected_artifacts": {
            key: list(value) for key, value in plan.selected_artifacts.items()
        },
        "candidate_artifacts": {
            key: list(value) for key, value in plan.candidate_artifacts.items()
        },
        "planned_steps": list(plan.planned_steps),
        "reusable_steps": list(plan.reusable_steps),
        "stale_steps": list(plan.stale_steps),
        "blocked_steps": list(plan.blocked_steps),
        "blocking_reasons": [reason.to_dict() for reason in plan.blocking_reasons],
        "warnings": list(plan.warnings),
        "formal_complete_report": plan.formal_complete_report,
    }
    status_path = write_json_atomic(destination / "workflow_status.json", status)
    return plan_path, status_path


def load_prior_workflow_states(run_dir: str | Path) -> dict[str, str]:
    path = Path(run_dir).expanduser().resolve() / "workflow_status.json"
    if not path.is_file():
        return {}
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    steps = value.get("steps", {}) if isinstance(value, dict) else {}
    if not isinstance(steps, dict):
        return {}
    return {
        str(step): str(record.get("state") or "")
        for step, record in steps.items()
        if isinstance(record, dict)
    }
