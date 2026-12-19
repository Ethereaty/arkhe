"""Application service for creating immutable analysis-first work units.

The domain model lives in :mod:`arkhe.analysis`; this module coordinates a
project repository, one DatasetSnapshot, one workflow source/resolution, and
the existing ``runs/<analysis_id>/`` directory without introducing another
Run layer.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
import hashlib
from pathlib import Path
from typing import Any, Iterable, Mapping

from .analysis import DatasetSnapshot
from .coi import SUPPORTED_GENETIC_CODES, genetic_code_table
from .i18n import translate
from .input_standardization import read_fasta
from .analysis_parameters import prepare_analysis_parameters
from .project import ProjectConfig, ProjectRun, ProjectStore, make_run_id
from .repository import MaterializedDataset, SequenceRepository
from .workflow_builder import (
    ProjectCapabilities,
    resolve_workflow,
)
from .workflow_schema import (
    AnalysisTarget,
    ResolvedWorkflow,
    WorkflowSource,
    write_workflow_documents,
)


ANALYSIS_TYPES = frozenset({"multilocus_phylogeny", "coi_barcode"})
PHYLOGENY_GOALS: dict[str, AnalysisTarget] = {
    "maximum_likelihood": AnalysisTarget.IQTREE_ONLY,
    "bayesian_inference": AnalysisTarget.MRBAYES_ONLY,
    "ml_bi": AnalysisTarget.BOTH_PARALLEL,
    "prepared_matrix": AnalysisTarget.PREPARED_DATA,
}


class AnalysisCreationError(RuntimeError):
    """Raised before an invalid AnalysisInstance is persisted."""


class GeneticCodeRequired(AnalysisCreationError):
    """The selected records need a researcher decision."""


@dataclass(frozen=True)
class CreatedAnalysis:
    project_run: ProjectRun
    dataset_snapshot: DatasetSnapshot
    workflow_source: WorkflowSource
    resolved_workflow: ResolvedWorkflow

    @property
    def analysis_id(self) -> str:
        return self.project_run.analysis_id


def _marker_names(
    repository: SequenceRepository,
    requested: Iterable[str] | None,
    *,
    coi_only: bool,
) -> tuple[str, ...]:
    _specimens, sequences = repository.load_records()
    available = tuple(
        dict.fromkeys(record.marker for record in sequences)
    )
    if requested is None:
        selected = (
            tuple(
                marker
                for marker in available
                if marker.strip().upper() in {"COI", "COX1"}
            )
            if coi_only
            else available
        )
    else:
        keys = {str(marker).strip().casefold() for marker in requested}
        if not keys or "" in keys:
            raise AnalysisCreationError(
                "Marker selection cannot contain empty names"
            )
        selected = tuple(
            marker for marker in available if marker.casefold() in keys
        )
        missing = keys - {marker.casefold() for marker in selected}
        if missing:
            raise AnalysisCreationError(
                "Selected markers are absent from the repository: "
                + ", ".join(sorted(missing))
            )
    if not selected:
        label = "COI/COX1" if coi_only else "sequence"
        raise AnalysisCreationError(
            f"The project repository contains no selected {label} marker"
        )
    if coi_only and any(
        marker.strip().upper() not in {"COI", "COX1"}
        for marker in selected
    ):
        raise AnalysisCreationError(
            "COI barcode analysis cannot include non-COI markers"
        )
    return selected


def _coi_settings(project: ProjectConfig, repository: SequenceRepository,
                  snapshot: DatasetSnapshot, requested: Mapping[str, Any]) -> dict[str, Any]:
    evidence = project.analysis_defaults.get("accession_coi", {})
    _, records = repository.load_records(snapshot.repository_revision)
    selected = [(record.sequence_id, (repository.project_root / record.payload_path).read_text(encoding="ascii"),
                 evidence.get(f"{record.taxon_id}:{record.sequence_hash}", {}))
                for record in records if record.sequence_id in snapshot.input_hashes
                and record.marker.upper() in {"COI", "COX1", "CO1"}]
    return _resolve_coi_choice(selected, requested)


def project_coi_settings(store: ProjectStore, markers: Iterable[str], requested: Mapping[str, Any]) -> dict[str, Any]:
    project = store.load()
    evidence = project.analysis_defaults.get("accession_coi", {})
    selected = []
    for gene in project.genes:
        if gene.gene_name not in markers or gene.gene_name.upper() not in {"COI", "COX1", "CO1"}:
            continue
        source = store.project_root / gene.input_file
        if source.is_file():
            for record in read_fasta(source):
                digest = hashlib.sha256(record.sequence.encode("ascii")).hexdigest()
                selected.append((record.taxon_id, record.sequence, evidence.get(f"{record.taxon_id}:{digest}", {})))
    return _resolve_coi_choice(selected, requested)


def _resolve_coi_choice(selected, requested):
    annotations = {table for _, _, item in selected for table in item.get("tables", ())}
    code = requested.get("genetic_code")
    policy = "User-specified genetic code"
    observations = {item.get("accession") or identifier: list(item.get("tables", ()))
                    for identifier, _, item in selected}
    if len(annotations) == 1 and all(observations.values()):
        annotated = next(iter(annotations))
        if not annotated.isdecimal() or int(annotated) not in SUPPORTED_GENETIC_CODES:
            raise AnalysisCreationError(f"Unsupported GenBank transl_table: {annotated}")
        code, policy = int(annotated), "GenBank transl_table"
    if code is None:
        detail = f" GenBank transl_table by record: {observations}" if annotations else ""
        raise GeneticCodeRequired(translate("code_guide") + detail)
    frame = requested.get("reading_frame", 1)
    if type(code) is not int or code not in SUPPORTED_GENETIC_CODES:
        raise AnalysisCreationError(f"Unsupported NCBI genetic code: {code}")
    if type(frame) is not int or frame not in {1, 2, 3}:
        raise AnalysisCreationError("COI reading frame must be 1, 2 or 3")
    counts = dict.fromkeys(SUPPORTED_GENETIC_CODES, 0)
    translations = {table: genetic_code_table(table) for table in counts}
    for identifier, sequence, item in selected:
        offset = item.get("codon_start", frame) - 1
        if offset not in {0, 1, 2}:
            raise AnalysisCreationError(f"Invalid CDS codon_start for {identifier}")
        codons = [sequence[index:index + 3] for index in range(offset, len(sequence) - 3, 3)]
        for table, lookup in translations.items():
            counts[table] += sum(lookup.get(codon) == "*" for codon in codons)
    result = {**requested, "genetic_code": code, "reading_frame": frame, "policy": policy}
    if annotations and (len(annotations) > 1 or not all(observations.values())):
        result["annotation_review"] = observations
    if requested.get("genetic_code", code) != code:
        result["annotation_review"] = f"GenBank transl_table takes precedence over requested table {requested['genetic_code']}"
    if counts[code]:
        result["internal_stop_warning"] = {"internal_stops": counts[code], "zero_stop_tables": [table for table in counts if not counts[table]]}
    return result


def _analysis_context(
    *,
    analysis_id: str,
    analysis_type: str,
    analysis_goal: str,
    snapshot: DatasetSnapshot,
) -> dict[str, str]:
    return {
        "analysis_id": analysis_id,
        "analysis_type": analysis_type,
        "analysis_goal": analysis_goal,
        "dataset_id": snapshot.dataset_id,
        "dataset_hash": snapshot.dataset_hash,
    }


def _role_rules(project, repository: SequenceRepository) -> dict[str, Any]:
    """Freeze legacy project roles into analysis-relative snapshot rules."""
    _specimens, sequences = repository.load_records()
    taxa = {
        record.taxon_id for record in sequences if record.taxon_id is not None
    }
    outgroups = set(project.biological_outgroups)
    focal = set(project.focal_taxa)
    roles = {
        taxon: (
            "outgroup"
            if taxon in outgroups
            else "focal"
            if taxon in focal
            else "ingroup"
        )
        for taxon in sorted(taxa)
    }
    return {
        "role_assignments_by_taxon": roles,
        "rooting_reference": list(project.rooting_reference_taxa),
    }


def _persist_analysis(
    store: ProjectStore,
    repository: SequenceRepository,
    snapshot: DatasetSnapshot,
    source: WorkflowSource,
    resolved: ResolvedWorkflow,
    *,
    analysis_type: str,
    analysis_goal: str,
    requested_parameters: Mapping[str, Any],
) -> CreatedAnalysis:
    """Publish inputs, workflow documents, config, and snapshot as one run dir."""

    def materialize_and_write_workflow(staging_inputs: Path) -> None:
        materialized: MaterializedDataset = repository.materialize_snapshot(
            snapshot,
            staging_inputs,
        )
        if set(materialized.marker_files) != set(snapshot.markers):
            raise AnalysisCreationError(
                "Materialized marker set does not match DatasetSnapshot"
            )
        write_workflow_documents(
            source,
            resolved,
            store.project_root,
            staging_inputs.parent,
        )

    project_run = store.create_analysis(
        snapshot,
        analysis_type=analysis_type,
        analysis_goal=analysis_goal,
        workflow_id=source.workflow_id,
        parameters=dict(requested_parameters),
        overrides={
            "run_mode": "full_auto",
            "task_source": "analysis_first",
            "workflow_source": source.to_dict(),
            "resolved_workflow": resolved.to_dict(),
            "resolved_parameters": dict(resolved.resolved_parameters),
            "workflow_semantics_version": 2,
        },
        input_materializer=materialize_and_write_workflow,
    )
    return CreatedAnalysis(
        project_run=project_run,
        dataset_snapshot=snapshot,
        workflow_source=source,
        resolved_workflow=resolved,
    )


def create_coi_analysis(
    store: ProjectStore,
    *,
    analysis_goal: str = "barcode",
    analysis_id: str | None = None,
    modules: Mapping[str, bool] | None = None,
    taxon_ids: Iterable[str] | None = None,
    sequence_ids: Iterable[str] | None = None,
    excluded_sequence_ids: Mapping[str, str] | Iterable[str] | None = None,
    parameters: Mapping[str, Any] | None = None,
    presets: Mapping[str, str] | None = None,
    resource_preset: str | None = None,
) -> CreatedAnalysis:
    """Create one COI DatasetSnapshot and explicit barcode-analysis DAG."""
    try:
        settings = prepare_analysis_parameters(
            "coi_barcode", analysis_goal, parameters, modules=modules or {},
            presets=presets, resource_preset=resource_preset,
        )
    except ValueError as error:
        raise AnalysisCreationError(str(error)) from error
    project = store.load()
    repository = SequenceRepository(store.project_root)
    repository.bootstrap_project(project)
    selected_analysis_id = analysis_id or make_run_id(project.project_name)
    selected_markers = _marker_names(
        repository,
        None,
        coi_only=True,
    )
    selected_modules = dict(modules or {})
    snapshot = repository.create_snapshot(
        analysis_id=selected_analysis_id,
        project_id=project.project_id,
        markers=selected_markers,
        taxon_ids=taxon_ids,
        sequence_ids=sequence_ids,
        excluded_sequence_ids=excluded_sequence_ids,
        selection_rules={
            "analysis_type": "coi_barcode",
            "analysis_goal": analysis_goal,
            "coi_required": True,
            "materialized_header_mode": "sequence_id",
            "materialized_record_order": "taxon_then_sequence_hash",
            **_role_rules(project, repository),
        },
    )
    downstream_selected = any(
        bool(selected_modules.get(key, default))
        for key, default in {
            "p_distance": True,
            "k2p": True,
            "asap": True,
            "coi_ml_tree": False,
            "bptp": False,
        }.items()
    )
    if downstream_selected and len(snapshot.included_sequence_ids) < 2:
        raise AnalysisCreationError(
            "Selected COI distance/tree nodes require at least two sequences"
        )

    supplied = settings.parameters
    coi_values = _coi_settings(project, repository, snapshot, supplied.get("coi", {}))
    coi_values["modules"] = selected_modules
    custom_parameters = {
        **supplied,
        "coi": coi_values,
        "analysis_context": _analysis_context(
            analysis_id=selected_analysis_id,
            analysis_type="coi_barcode",
            analysis_goal=analysis_goal,
            snapshot=snapshot,
        ),
    }
    source = WorkflowSource.create(
        project.project_id,
        AnalysisTarget.COI_BARCODE,
        presets=settings.presets,
        custom_parameters=custom_parameters,
        resource_preset=settings.resource_preset,
        workflow_name=f"coi_barcode_{selected_analysis_id}",
        input_source="dataset_snapshot",
        genes=selected_markers,
        focal_taxa=tuple(
            taxon
            for taxon in project.focal_taxa
            if taxon in snapshot.taxon_ids
        ),
        biological_outgroups=tuple(
            taxon
            for taxon in project.biological_outgroups
            if taxon in snapshot.taxon_ids
        ),
        rooting_reference="",
        result_label="EXPLORATORY_SINGLE_LOCUS",
        notes=(
            "COI distance and species-delimitation outputs are exploratory "
            "single-locus hypotheses."
        ),
        workflow_semantics_version=2,
    )
    resolved = resolve_workflow(
        source,
        store,
        selected_analysis_id,
        ProjectCapabilities(
            has_input=True,
            concatenated_artifact_ids=(),
            partition_artifact_ids=(),
            coi_partition_artifact_ids=(),
            has_coi_input=True,
        ),
    )
    requested = {
        "analysis_type": "coi_barcode",
        "analysis_goal": analysis_goal,
        "modules": selected_modules,
        "parameters": dict(parameters or {}),
        "presets": dict(presets or {}),
    }
    return _persist_analysis(
        store,
        repository,
        snapshot,
        source,
        resolved,
        analysis_type="coi_barcode",
        analysis_goal=analysis_goal,
        requested_parameters=requested,
    )


def create_multilocus_analysis(
    store: ProjectStore,
    *,
    outgroup: str | None = None,
    analysis_goal: str = "ml_bi",
    analysis_id: str | None = None,
    markers: Iterable[str] | None = None,
    taxon_ids: Iterable[str] | None = None,
    sequence_ids: Iterable[str] | None = None,
    excluded_sequence_ids: Mapping[str, str] | Iterable[str] | None = None,
    parameters: Mapping[str, Any] | None = None,
    presets: Mapping[str, str] | None = None,
    resource_preset: str | None = None,
) -> CreatedAnalysis:
    """Create an analysis-first wrapper around the stable v0.6 phylogeny path."""
    try:
        target = PHYLOGENY_GOALS[analysis_goal]
    except KeyError as error:
        raise AnalysisCreationError(
            "Unsupported multilocus phylogeny goal: " + analysis_goal
        ) from error
    try:
        settings = prepare_analysis_parameters(
            "multilocus_phylogeny", analysis_goal, parameters,
            presets=presets, resource_preset=resource_preset,
        )
    except ValueError as error:
        raise AnalysisCreationError(str(error)) from error
    project = store.load()
    repository = SequenceRepository(store.project_root)
    repository.bootstrap_project(project)
    selected_analysis_id = analysis_id or make_run_id(project.project_name)
    selected_markers = _marker_names(
        repository,
        markers,
        coi_only=False,
    )
    if outgroup:
        if outgroup in project.focal_taxa:
            raise AnalysisCreationError("--outgroup conflicts with a focal taxon")
        project = replace(project, biological_outgroups=tuple(dict.fromkeys((*project.biological_outgroups, outgroup))), rooting_reference=outgroup)
    if "coi" in settings.parameters and not any(
        marker.upper() in {"COI", "COX1", "CO1"}
        for marker in selected_markers
    ):
        raise AnalysisCreationError("COI settings require a selected COI marker")
    snapshot = repository.create_snapshot(
        analysis_id=selected_analysis_id,
        project_id=project.project_id,
        markers=selected_markers,
        taxon_ids=taxon_ids,
        sequence_ids=sequence_ids,
        excluded_sequence_ids=excluded_sequence_ids,
        selection_rules={
            "analysis_type": "multilocus_phylogeny",
            "analysis_goal": analysis_goal,
            "allow_missing_markers_by_taxon": True,
            "materialized_header_mode": "taxon_id",
            "materialized_record_order": "header_then_sequence_id",
            **_role_rules(project, repository),
        },
    )
    supplied = dict(settings.parameters)
    if outgroup and outgroup not in snapshot.taxon_ids:
        raise AnalysisCreationError(f"--outgroup absent from selected dataset: {outgroup}")
    if any(marker.upper() in {"COI", "COX1", "CO1"} for marker in selected_markers):
        supplied["coi"] = _coi_settings(project, repository, snapshot, supplied.get("coi", {}))
    supplied["analysis_context"] = _analysis_context(
        analysis_id=selected_analysis_id,
        analysis_type="multilocus_phylogeny",
        analysis_goal=analysis_goal,
        snapshot=snapshot,
    )
    source = WorkflowSource.create(
        project.project_id,
        target,
        execution_order=(
            ("iqtree", "mrbayes")
            if target is AnalysisTarget.BOTH_SEQUENTIAL
            else ()
        ),
        presets=settings.presets,
        custom_parameters=supplied,
        resource_preset=settings.resource_preset,
        workflow_name=f"multilocus_{selected_analysis_id}",
        input_source="dataset_snapshot",
        genes=selected_markers,
        focal_taxa=tuple(
            taxon
            for taxon in project.focal_taxa
            if taxon in snapshot.taxon_ids
        ),
        biological_outgroups=tuple(
            taxon
            for taxon in project.biological_outgroups
            if taxon in snapshot.taxon_ids
        ),
        rooting_reference=",".join(
            taxon
            for taxon in project.rooting_reference_taxa
            if taxon in snapshot.taxon_ids
        ),
        result_label=settings.result_label,
        workflow_semantics_version=2,
    )
    resolved = resolve_workflow(
        source,
        store,
        selected_analysis_id,
        ProjectCapabilities(
            has_input=True,
            concatenated_artifact_ids=(),
            partition_artifact_ids=(),
            coi_partition_artifact_ids=(),
            has_coi_input=any(
                marker.upper() in {"COI", "COX1"}
                for marker in selected_markers
            ),
        ),
    )
    requested = {
        "analysis_type": "multilocus_phylogeny",
        "analysis_goal": analysis_goal,
        "markers": list(selected_markers),
        **({"outgroup": outgroup} if outgroup is not None else {}),
        "parameters": dict(parameters or {}),
        "presets": dict(presets or {}),
        "resource_preset": resource_preset,
    }
    return _persist_analysis(
        store,
        repository,
        snapshot,
        source,
        resolved,
        analysis_type="multilocus_phylogeny",
        analysis_goal=analysis_goal,
        requested_parameters=requested,
    )


__all__ = [
    "ANALYSIS_TYPES",
    "AnalysisCreationError",
    "CreatedAnalysis",
    "create_coi_analysis",
    "create_multilocus_analysis",
]
