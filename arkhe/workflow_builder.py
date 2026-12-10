"""Resolve user-selected analyses into prerequisite-complete task lists."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
from pathlib import Path
from typing import Any, Iterable

from .artifact_registry import ArtifactRegistry, project_identifier
from .artifacts import Artifact, ArtifactQuery, ArtifactStatus
from .presets import (
    IQTREE_PRESETS,
    MAFFT_PRESETS,
    MRBAYES_PRESETS,
    preset_to_dict,
)
from .project import ProjectStore
from .workflow_schema import AnalysisTarget, ResolvedWorkflow, WorkflowSource
from .workflow_schema import (
    CURRENT_WORKFLOW_SEMANTICS_VERSION,
    LEGACY_WORKFLOW_SEMANTICS_VERSION,
)
from .resource_settings import make_iqtree_resource_setting


class WorkflowBuildError(RuntimeError):
    pass


INPUT_VALIDATION = "input_validation"
FASTA_QC = "fasta_qc"
MARKER_QC = "marker_qc"
TAXON_AUDIT = "taxon_audit"
MAFFT = "mafft"
CLIPKIT = "clipkit"
COI_PARTITIONS = "coi_partitions"
SATURATION = "saturation"
CONCATENATION = "concatenation"
IQTREE_MODEL = "iqtree_model_preparation"
IQTREE = "iqtree"
MRBAYES_MODEL = "mrbayes_model_preparation"
MRBAYES_NEXUS = "mrbayes_nexus"
MRBAYES = "mrbayes"
ML_ROOTING = "ml_rooting"
BI_ROOTING = "bi_rooting"
COMPARISON = "rooting_comparison"
REPORT = "final_report"
K2P_DISTANCE = "k2p_distance"
P_DISTANCE = "p_distance"
ASAP = "asap"
BARCODE_REPORT = "barcode_report"
COI_AWARE_ALIGNMENT = "coi_aware_alignment"
COI_ML_TREE = "coi_ml_tree"
BPTP = "bptp"
ABGD = "abgd"

COI_DELIMITATION_INTERFACES: dict[str, str] = {
    ASAP: "core_distance_based",
    BPTP: "core_tree_based",
    ABGD: "reserved_not_implemented",
}


CURRENT_PHYLOGENY_DEPENDENCIES: dict[str, tuple[str, ...]] = {
    INPUT_VALIDATION: (),
    FASTA_QC: (INPUT_VALIDATION,),
    MARKER_QC: (FASTA_QC,),
    TAXON_AUDIT: (FASTA_QC,),
    MAFFT: (TAXON_AUDIT, MARKER_QC),
    CLIPKIT: (MAFFT,),
    COI_PARTITIONS: (CLIPKIT,),
    SATURATION: (COI_PARTITIONS,),
    CONCATENATION: (CLIPKIT,),
    IQTREE_MODEL: (CONCATENATION,),
    MRBAYES_MODEL: (CONCATENATION,),
    MRBAYES_NEXUS: (MRBAYES_MODEL,),
    IQTREE: (IQTREE_MODEL,),
    MRBAYES: (MRBAYES_NEXUS,),
    ML_ROOTING: (IQTREE,),
    BI_ROOTING: (MRBAYES,),
    COMPARISON: (ML_ROOTING, BI_ROOTING),
    REPORT: (),
}

PREPARATION_STEPS = (
    INPUT_VALIDATION,
    FASTA_QC,
    MARKER_QC,
    TAXON_AUDIT,
    MAFFT,
    CLIPKIT,
    COI_PARTITIONS,
    CONCATENATION,
)


@dataclass(frozen=True)
class ProjectCapabilities:
    has_input: bool
    concatenated_artifact_ids: tuple[str, ...]
    partition_artifact_ids: tuple[str, ...]
    coi_partition_artifact_ids: tuple[str, ...]
    has_coi_input: bool = False

    @property
    def has_prepared_matrix(self) -> bool:
        return bool(self.concatenated_artifact_ids and self.partition_artifact_ids)


def detect_project_capabilities(store: ProjectStore) -> ProjectCapabilities:
    project = store.load()
    has_input = any(
        (store.project_root / gene.input_file).is_file()
        if not Path(gene.input_file).is_absolute()
        else False
        for gene in project.genes
    )
    has_coi_input = any(
        gene.gene_name.upper() in {"COI", "COX1"}
        and (
            (store.project_root / gene.input_file).is_file()
            if not Path(gene.input_file).is_absolute()
            else Path(gene.input_file).is_file()
        )
        for gene in project.genes
    )
    prepared_pairs: list[tuple[Artifact, Artifact]] = []
    coi_artifacts: list[Artifact] = []
    for summary in store.list_runs():
        path = summary.run_dir / "artifact_registry.json"
        if not path.is_file():
            continue
        registry = ArtifactRegistry.load(
            store.project_root,
            summary.run_id,
            path,
            project_identifier(project),
        )
        # Saved ``valid`` status is insufficient: users may edit or truncate a
        # file between runs.  Refresh hashes in memory before considering reuse.
        registry.refresh_file_statuses()
        matrix = registry.select(
            ArtifactQuery(("concatenated_matrix",))
        ).recommended
        partition = registry.select(
            ArtifactQuery(("partition_file",))
        ).recommended
        if matrix is not None and partition is not None:
            same_run = matrix.run_id == partition.run_id == summary.run_id
            same_lineage = (
                bool(matrix.source_artifact_ids)
                and matrix.source_artifact_ids == partition.source_artifact_ids
            )
            if same_run and same_lineage:
                prepared_pairs.append((matrix, partition))
        coi_artifacts.extend(
            artifact
            for artifact in registry.artifacts
            if artifact.project_id == project.project_id
            and artifact.status is ArtifactStatus.VALID
            and artifact.artifact_type
            in {"coi123_alignment", "coi12_alignment", "coi3_alignment"}
            and registry.resolve_path(artifact).is_file()
        )
    prepared_pairs.sort(
        key=lambda pair: (
            pair[0].created_at,
            pair[0].run_id,
            pair[0].artifact_id,
        ),
        reverse=True,
    )
    return ProjectCapabilities(
        has_input=has_input,
        # The two tuples are deliberately built from verified pairs in the
        # same order.  ``resolve_workflow`` therefore cannot combine a matrix
        # from one run with a partition file from another.
        concatenated_artifact_ids=tuple(pair[0].artifact_id for pair in prepared_pairs),
        partition_artifact_ids=tuple(pair[1].artifact_id for pair in prepared_pairs),
        coi_partition_artifact_ids=tuple(
            artifact.artifact_id
            for artifact in sorted(
                coi_artifacts,
                key=lambda item: (item.created_at, item.run_id, item.artifact_id),
                reverse=True,
            )
        ),
        has_coi_input=has_coi_input,
    )


def _terminal_steps(source: WorkflowSource) -> tuple[str, ...]:
    target = source.analysis_target
    if target is AnalysisTarget.PREPARED_DATA:
        return (CONCATENATION,)
    if target is AnalysisTarget.SATURATION:
        return (COI_PARTITIONS, SATURATION)
    if target is AnalysisTarget.COI_EXPLORATION:
        return (K2P_DISTANCE, ASAP, BARCODE_REPORT)
    if target is AnalysisTarget.COI_BARCODE:
        # The selected COI nodes are resolved from the module map rather than
        # this legacy terminal-step mechanism.
        return ()
    if target is AnalysisTarget.IQTREE_ONLY:
        return (IQTREE_MODEL, IQTREE, ML_ROOTING, REPORT)
    if target is AnalysisTarget.MRBAYES_ONLY:
        return (MRBAYES_MODEL, MRBAYES_NEXUS, MRBAYES, BI_ROOTING, REPORT)
    if target in {AnalysisTarget.BOTH_PARALLEL, AnalysisTarget.BOTH_SEQUENTIAL}:
        analysis_steps = (
            IQTREE_MODEL,
            MRBAYES_MODEL,
            MRBAYES_NEXUS,
            IQTREE,
            MRBAYES,
        )
        if target is AnalysisTarget.BOTH_SEQUENTIAL and source.execution_order == ("mrbayes", "iqtree"):
            analysis_steps = (
                MRBAYES_MODEL,
                MRBAYES_NEXUS,
                MRBAYES,
                IQTREE_MODEL,
                IQTREE,
            )
        return (*analysis_steps,
            ML_ROOTING,
            BI_ROOTING,
            COMPARISON,
            REPORT,
        )
    return source.custom_steps


def _analysis_context(
    source: WorkflowSource,
    run_id: str,
    *,
    expected_analysis_type: str,
) -> dict[str, str]:
    raw = source.custom_parameters.get("analysis_context", {})
    if not isinstance(raw, dict):
        raise WorkflowBuildError("analysis_context must be an object")
    context = {
        "analysis_id": str(raw.get("analysis_id") or "").strip(),
        "analysis_type": str(
            raw.get("analysis_type") or expected_analysis_type
        ).strip(),
        "analysis_goal": str(raw.get("analysis_goal") or "barcode").strip(),
        "dataset_id": str(raw.get("dataset_id") or "").strip(),
        "dataset_hash": str(raw.get("dataset_hash") or "").strip().lower(),
    }
    if context["analysis_id"] != run_id:
        raise WorkflowBuildError(
            "analysis_context.analysis_id must match the runs/<analysis_id> directory"
        )
    if context["analysis_type"] != expected_analysis_type:
        raise WorkflowBuildError(
            "Workflow analysis_type does not match its analysis target: "
            f"expected {expected_analysis_type}"
        )
    if not context["dataset_id"]:
        raise WorkflowBuildError("Analysis workflow requires a dataset_id")
    if (
        len(context["dataset_hash"]) != 64
        or any(character not in "0123456789abcdef" for character in context["dataset_hash"])
    ):
        raise WorkflowBuildError(
            "Analysis workflow requires a lowercase SHA-256 dataset_hash"
        )
    return context


def _coi_module_flags(source: WorkflowSource) -> dict[str, bool]:
    raw_coi = source.custom_parameters.get("coi", {})
    if not isinstance(raw_coi, dict):
        raise WorkflowBuildError("coi parameters must be an object")
    raw_modules = raw_coi.get("modules", {})
    if not isinstance(raw_modules, dict):
        raise WorkflowBuildError("coi.modules must be an object")
    if bool(raw_modules.get(ABGD, False)):
        raise WorkflowBuildError(
            "ABGD is a reserved extension interface and is not implemented"
        )
    defaults = {
        "marker_qc": True,
        "coi_aware_alignment": True,
        "p_distance": True,
        "k2p": True,
        "asap": True,
        "coi_ml_tree": False,
        "bptp": False,
    }
    modules = {
        key: bool(raw_modules.get(key, default))
        for key, default in defaults.items()
    }
    if not modules["marker_qc"]:
        raise WorkflowBuildError("COI barcode analysis cannot disable marker_qc")
    downstream = any(
        modules[key]
        for key in ("p_distance", "k2p", "asap", "coi_ml_tree", "bptp")
    )
    if downstream and not modules["coi_aware_alignment"]:
        raise WorkflowBuildError(
            "Selected COI downstream nodes require coi_aware_alignment"
        )
    if modules["bptp"]:
        modules["coi_ml_tree"] = True
    return modules


def _resolve_coi_barcode_workflow(
    source: WorkflowSource,
    run_id: str,
) -> ResolvedWorkflow:
    if (
        source.workflow_semantics_version
        != CURRENT_WORKFLOW_SEMANTICS_VERSION
    ):
        raise WorkflowBuildError(
            "COI barcode analysis requires workflow semantics version 2"
        )
    normalized_markers = {
        gene.strip().upper().replace("COX1", "COI")
        for gene in source.genes
        if gene.strip()
    }
    if normalized_markers != {"COI"}:
        raise WorkflowBuildError(
            "COI barcode DatasetSnapshot must contain only COI/COX1 sequences"
        )
    context = _analysis_context(
        source,
        run_id,
        expected_analysis_type="coi_barcode",
    )
    modules = _coi_module_flags(source)

    steps: list[str] = [INPUT_VALIDATION, MARKER_QC]
    auto_added = [INPUT_VALIDATION, MARKER_QC]
    edges: list[tuple[str, str]] = [(INPUT_VALIDATION, MARKER_QC)]
    if modules["coi_aware_alignment"]:
        steps.append(COI_AWARE_ALIGNMENT)
        auto_added.append(COI_AWARE_ALIGNMENT)
        edges.append((MARKER_QC, COI_AWARE_ALIGNMENT))
        for selected, node in (
            (modules["p_distance"], P_DISTANCE),
            (modules["k2p"], K2P_DISTANCE),
            (modules["asap"], ASAP),
            (modules["coi_ml_tree"], COI_ML_TREE),
        ):
            if selected:
                steps.append(node)
                edges.append((COI_AWARE_ALIGNMENT, node))
    if modules["bptp"]:
        steps.append(BPTP)
        edges.append((COI_ML_TREE, BPTP))
        if not bool(
            dict(
                source.custom_parameters.get("coi", {})
            ).get("modules", {}).get("coi_ml_tree", False)
        ):
            auto_added.append(COI_ML_TREE)
    steps.append(BARCODE_REPORT)
    finalizer_waits = tuple(step for step in steps if step != BARCODE_REPORT)

    raw_coi = dict(source.custom_parameters.get("coi", {}))
    resolved_parameters: dict[str, Any] = {
        "analysis_context": context,
        "dataset": {
            "dataset_id": context["dataset_id"],
            "dataset_hash": context["dataset_hash"],
            "input_scope": "dataset_snapshot",
        },
        "modules": modules,
        "coi": {
            **{key: raw_coi[key] for key in ("internal_stop_warning", "annotation_review") if key in raw_coi},
            "reading_frame": int(raw_coi.get("reading_frame", 1)),
            "genetic_code": raw_coi.get("genetic_code"),
            "policy": str(
                raw_coi.get(
                    "policy",
                    "Explicit COI settings required",
                )
            ),
        },
        "marker_qc": dict(
            source.custom_parameters.get(
                "marker_qc",
                {
                    "require_unique_frame": True,
                    "automatic_exclusion": False,
                },
            )
        ),
        "mafft": preset_to_dict(
            MAFFT_PRESETS[source.presets.get("mafft", "AUTO")]
        ),
        "p_distance": dict(
            source.custom_parameters.get(
                "p_distance",
                {"missing_policy": "pairwise_deletion_non_acgt"},
            )
        ),
        "k2p": dict(
            source.custom_parameters.get(
                "k2p",
                {"missing_policy": "pairwise_deletion_non_acgt"},
            )
        ),
        "asap": dict(
            source.custom_parameters.get(
                "asap",
                {"distance_model": "K2P", "executable": ""},
            )
        ),
        "coi_tree": dict(
            source.custom_parameters.get(
                "coi_tree",
                {
                    "executable": "",
                    "model": "MFP",
                    "ufboot": 1000,
                    "threads": "AUTO",
                },
            )
        ),
        "bptp": dict(
            source.custom_parameters.get(
                "bptp",
                {
                    "executable": "",
                    "mcmc_generations": 100000,
                    "thinning": 100,
                    "burnin": 0.1,
                    "starting_method": "H1",
                },
            )
        ),
        "reportable_nodes": (
            P_DISTANCE,
            K2P_DISTANCE,
            ASAP,
            COI_ML_TREE,
            BPTP,
        ),
        "extension_interfaces": {
            ABGD: {
                "status": "reserved_not_implemented",
                "input_contract": "current AnalysisInstance COI alignment",
                "output_contract": "exploratory species partition plus provenance",
            }
        },
        "random_seed": int(
            hashlib.sha256(source.workflow_id.encode("utf-8")).hexdigest()[:8],
            16,
        ),
    }
    # These are DAG siblings, not a request for concurrent processes.  Keeping
    # them sequential avoids concurrent artifact-registry writes while still
    # guaranteeing that one sibling's failure cannot block another.
    parallel_groups: tuple[tuple[str, ...], ...] = ()
    return ResolvedWorkflow(
        source=source,
        run_id=run_id,
        steps=tuple(steps),
        auto_added_steps=tuple(dict.fromkeys(auto_added)),
        reusable_artifact_ids=(),
        parallel_groups=parallel_groups,
        resolved_parameters=resolved_parameters,
        warnings=(
            "COI distance and delimitation results are exploratory single-locus hypotheses, not formal taxonomic conclusions",
            "bPTP, when selected, consumes only the COI ML tree produced by this AnalysisInstance",
        ),
        workflow_semantics_version=CURRENT_WORKFLOW_SEMANTICS_VERSION,
        selected_nodes=tuple(steps),
        dependency_edges=tuple(edges),
        finalizer_waits_for={BARCODE_REPORT: finalizer_waits},
    )


def _with_persisted_v2_graph(
    source: WorkflowSource,
    *,
    run_id: str,
    steps: tuple[str, ...],
    auto_added_steps: tuple[str, ...],
    reusable_artifact_ids: tuple[str, ...],
    parallel_groups: tuple[tuple[str, ...], ...],
    resolved_parameters: dict[str, Any],
    warnings: tuple[str, ...],
) -> ResolvedWorkflow:
    if (
        source.workflow_semantics_version
        == LEGACY_WORKFLOW_SEMANTICS_VERSION
    ):
        return ResolvedWorkflow(
            source=source,
            run_id=run_id,
            steps=steps,
            auto_added_steps=auto_added_steps,
            reusable_artifact_ids=reusable_artifact_ids,
            parallel_groups=parallel_groups,
            resolved_parameters=resolved_parameters,
            warnings=warnings,
        )
    selected = set(steps)
    finalizers = {step for step in (REPORT, BARCODE_REPORT) if step in selected}
    edges = tuple(
        (parent, child)
        for child in steps
        if child not in finalizers
        for parent in CURRENT_PHYLOGENY_DEPENDENCIES.get(child, ())
        if parent in selected
    )
    finalizer_waits_for = {
        finalizer: tuple(step for step in steps if step != finalizer)
        for finalizer in finalizers
    }
    return ResolvedWorkflow(
        source=source,
        run_id=run_id,
        steps=steps,
        auto_added_steps=auto_added_steps,
        reusable_artifact_ids=reusable_artifact_ids,
        parallel_groups=parallel_groups,
        resolved_parameters=resolved_parameters,
        warnings=warnings,
        workflow_semantics_version=CURRENT_WORKFLOW_SEMANTICS_VERSION,
        selected_nodes=steps,
        dependency_edges=edges,
        finalizer_waits_for=finalizer_waits_for,
    )


def resolve_workflow(
    source: WorkflowSource,
    store: ProjectStore,
    run_id: str,
    capabilities: ProjectCapabilities | None = None,
) -> ResolvedWorkflow:
    project = store.load()
    if source.project_id != project.project_id:
        raise WorkflowBuildError("Workflow source belongs to another project")
    if source.analysis_target is AnalysisTarget.COI_BARCODE:
        return _resolve_coi_barcode_workflow(source, run_id)
    available = capabilities or detect_project_capabilities(store)
    terminals = list(_terminal_steps(source))
    if source.analysis_target is AnalysisTarget.COI_EXPLORATION:
        project_has_coi = available.has_coi_input or (
            available.has_input
            and any(gene.upper() in {"COI", "COX1"} for gene in source.genes)
        )
        if not project_has_coi:
            raise WorkflowBuildError("COI exploration requires a configured COI/COX1 FASTA")
        prerequisite = [
            INPUT_VALIDATION,
            FASTA_QC,
            MARKER_QC,
            TAXON_AUDIT,
            MAFFT,
        ]
        steps = [*prerequisite, *terminals]
        auto_added = list(prerequisite)
        resolved_parameters: dict[str, Any] = {
            "mafft": preset_to_dict(MAFFT_PRESETS[source.presets.get("mafft", "AUTO")]),
            "resource": make_iqtree_resource_setting(source.resource_preset).to_dict(),
            "random_seed": int(hashlib.sha256(source.workflow_id.encode("utf-8")).hexdigest()[:8], 16),
            "coi": dict(
                source.custom_parameters.get(
                    "coi",
                    {
                        "reading_frame": 1,
                        "policy": "Explicit project/taxon configuration required",
                    },
                )
            ),
            "marker_qc": dict(
                source.custom_parameters.get(
                    "marker_qc",
                    {"require_unique_frame": True, "automatic_exclusion": False},
                )
            ),
            "k2p": dict(
                source.custom_parameters.get(
                    "k2p",
                    {"missing_policy": "pairwise_deletion_non_acgt"},
                )
            ),
            "asap": dict(
                source.custom_parameters.get(
                    "asap",
                    {"distance_model": "K2P", "executable": ""},
                )
            ),
        }
        return _with_persisted_v2_graph(
            source,
            run_id=run_id,
            steps=tuple(steps),
            auto_added_steps=tuple(auto_added),
            reusable_artifact_ids=(),
            parallel_groups=(),
            resolved_parameters=resolved_parameters,
            warnings=(
                "ASAP partitions are exploratory single-locus hypotheses, not taxonomic conclusions",
            ),
        )
    needs_matrix = any(
        step in terminals
        for step in (
            CONCATENATION,
            IQTREE_MODEL,
            IQTREE,
            MRBAYES_MODEL,
            MRBAYES_NEXUS,
            MRBAYES,
            ML_ROOTING,
            BI_ROOTING,
            COMPARISON,
        )
    )
    steps: list[str] = []
    auto_added: list[str] = []
    reusable: list[str] = []
    if needs_matrix and available.has_prepared_matrix and not source.saturation_enabled:
        reusable.extend(
            (
                available.concatenated_artifact_ids[0],
                available.partition_artifact_ids[0],
            )
        )
    elif needs_matrix:
        if not available.has_input:
            raise WorkflowBuildError(
                "The selected analysis requires raw FASTA or a valid registered prepared matrix"
            )
        prerequisite = list(PREPARATION_STEPS)
        if source.saturation_enabled:
            prerequisite.insert(prerequisite.index(CONCATENATION), SATURATION)
        steps.extend(prerequisite)
        auto_added.extend(step for step in prerequisite if step not in terminals)
    elif source.analysis_target is AnalysisTarget.SATURATION:
        if not available.has_input and not available.coi_partition_artifact_ids:
            raise WorkflowBuildError("Saturation analysis requires COI input or reusable COI partitions")
        if available.coi_partition_artifact_ids:
            reusable.extend(available.coi_partition_artifact_ids)
        else:
            prerequisite = [INPUT_VALIDATION, FASTA_QC, TAXON_AUDIT, MAFFT, CLIPKIT]
            steps.extend((*prerequisite, COI_PARTITIONS))
            auto_added.extend(prerequisite)
    for step in terminals:
        if step not in steps:
            steps.append(step)
    if source.saturation_enabled and SATURATION not in steps:
        insertion = steps.index(CONCATENATION) if CONCATENATION in steps else 0
        steps[insertion:insertion] = [COI_PARTITIONS, SATURATION]
        auto_added.extend((COI_PARTITIONS, SATURATION))

    parallel_groups: tuple[tuple[str, ...], ...] = ()
    if source.analysis_target is AnalysisTarget.BOTH_PARALLEL:
        parallel_groups = ((IQTREE, MRBAYES),)
    resolved_parameters: dict[str, Any] = {
        "mafft": preset_to_dict(MAFFT_PRESETS[source.presets.get("mafft", "AUTO")]),
        "resource": make_iqtree_resource_setting(source.resource_preset).to_dict(),
        "clipkit": {
            "COI": ["-m", "kpic-gappy", "--codon", "--log"],
            "rDNA": ["-m", "kpic-gappy", "--log"],
        },
        "random_seed": int(source.custom_parameters.get(
            "random_seed", int(hashlib.sha256(source.workflow_id.encode("utf-8")).hexdigest()[:8], 16),
        )),
        "marker_qc": dict(
            source.custom_parameters.get(
                "marker_qc",
                {"require_unique_frame": True, "automatic_exclusion": False},
            )
        ),
    }
    if any(marker.upper() in {"COI", "COX1", "CO1"} for marker in source.genes):
        resolved_parameters["coi"] = dict(
            source.custom_parameters.get(
                "coi",
                {
                    "reading_frame": 1,
                    "policy": "Explicit COI settings required",
                },
            )
        )
    if any(step in steps for step in (IQTREE_MODEL, IQTREE)):
        iqtree_preset = source.presets.get("iqtree", "TEST")
        if iqtree_preset == "CUSTOM" and "iqtree" not in source.custom_parameters:
            raise WorkflowBuildError("CUSTOM IQ-TREE preset is missing validated parameters")
        resolved_parameters["iqtree"] = (
            dict(source.custom_parameters["iqtree"])
            if iqtree_preset == "CUSTOM" and "iqtree" in source.custom_parameters
            else preset_to_dict(IQTREE_PRESETS[iqtree_preset])
        )
    if any(step in steps for step in (MRBAYES_MODEL, MRBAYES_NEXUS, MRBAYES)):
        mrbayes_preset = source.presets.get("mrbayes", "TEST")
        if mrbayes_preset == "CUSTOM" and "mrbayes" not in source.custom_parameters:
            raise WorkflowBuildError("CUSTOM MrBayes preset is missing validated parameters")
        resolved_parameters["mrbayes"] = (
            dict(source.custom_parameters["mrbayes"])
            if mrbayes_preset == "CUSTOM" and "mrbayes" in source.custom_parameters
            else preset_to_dict(MRBAYES_PRESETS[mrbayes_preset])
        )
        mrbayes_resource = source.custom_parameters.get("mrbayes_resource")
        if isinstance(mrbayes_resource, dict):
            resolved_parameters["mrbayes_resource"] = dict(mrbayes_resource)
    warnings = (
        "COI saturation is advisory; ARKHE will not automatically delete third positions",
    ) if source.saturation_enabled else ()
    if (
        source.workflow_semantics_version
        == CURRENT_WORKFLOW_SEMANTICS_VERSION
    ):
        context = _analysis_context(
            source,
            run_id,
            expected_analysis_type=(
                "coi_barcode"
                if source.analysis_target is AnalysisTarget.COI_EXPLORATION
                else "multilocus_phylogeny"
            ),
        )
        resolved_parameters["analysis_context"] = context
        resolved_parameters["dataset"] = {
            "dataset_id": context["dataset_id"],
            "dataset_hash": context["dataset_hash"],
            "input_scope": "dataset_snapshot",
        }
    return _with_persisted_v2_graph(
        source,
        run_id=run_id,
        steps=tuple(steps),
        auto_added_steps=tuple(dict.fromkeys(auto_added)),
        reusable_artifact_ids=tuple(dict.fromkeys(reusable)),
        parallel_groups=parallel_groups,
        resolved_parameters=resolved_parameters,
        warnings=warnings,
    )
