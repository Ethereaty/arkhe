"""ARKHE's public Python package."""

from __future__ import annotations

from typing import Sequence

from .brand import (
    APPLICATION_NAME,
    APPLICATION_NAME_ZH,
    APPLICATION_TAGLINE,
    ARKHE_VERSION,
    PROJECT_FORMAT_VERSION,
    version_text,
)

from .project import (
    ProjectConfig,
    ProjectGeneConfig,
    ProjectRegistry,
    ProjectRun,
    ProjectStore,
    RunConfig,
    RunSummary,
)
from .analysis import (
    AnalysisInstanceConfig,
    DatasetSnapshot,
    LegacyAnalysisConfigAdapter,
    RepositoryReference,
    SequenceRecord,
    SpecimenRecord,
)
from .analysis_service import (
    AnalysisCreationError,
    CreatedAnalysis,
    create_coi_analysis,
    create_multilocus_analysis,
)
from .taxa import (
    GeneTaxonFile,
    MrBayesOutgroupDecision,
    TaxaMetadata,
    TaxonAuditIssue,
    TaxonAuditPaths,
    TaxonAuditResult,
    TaxonRecord,
)
from .artifacts import (
    Artifact,
    ArtifactClass,
    ArtifactQuery,
    ArtifactSelection,
    ArtifactStatus,
    TaxonScope,
)
from .artifact_registry import ArtifactRegistry
from .dependency_graph import DependencyGraph
from .workflow import (
    BlockingReason,
    StepState,
    WorkflowPlan,
    WorkflowPlanner,
    WorkflowStep,
)
from .project_scope import (
    ProjectLockError,
    ProjectScope,
    ProjectScopeError,
    ProjectWorkflowLock,
)
from .accession_input import (
    AccessionCandidate,
    AccessionRequest,
    AccessionStatus,
)
from .input_standardization import StandardizationResult, StandardizedGeneInput
from .ncbi_records import NcbiFeature, NcbiRecord
from .workflow_schema import AnalysisTarget, ResolvedWorkflow, WorkflowSource
from .saturation import (
    DatasetDecision,
    SaturationMeasurement,
    SaturationRecommendation,
    SaturationState,
)
from .marker_qc import (
    MarkerQCPolicy,
    MarkerQCResult,
    MarkerSequence,
    QCIssue,
    QCStatus,
    SequenceQC,
    assess_marker,
)
from .genetic_distance import K2PPair, K2PResult, calculate_k2p
from .asap import AsapResult, run_asap


def application_main(arguments: Sequence[str] | None = None) -> None:
    """Start the ARKHE workflow from the native package."""
    from .application import main

    main(list(arguments or ()))

__version__ = ARKHE_VERSION

__all__ = [
    "APPLICATION_NAME",
    "APPLICATION_NAME_ZH",
    "APPLICATION_TAGLINE",
    "ARKHE_VERSION",
    "__version__",
    "PROJECT_FORMAT_VERSION",
    "application_main",
    "version_text",
    "ProjectConfig",
    "ProjectGeneConfig",
    "ProjectRegistry",
    "ProjectRun",
    "ProjectStore",
    "RunConfig",
    "RunSummary",
    "AnalysisInstanceConfig",
    "DatasetSnapshot",
    "LegacyAnalysisConfigAdapter",
    "RepositoryReference",
    "SequenceRecord",
    "SpecimenRecord",
    "AnalysisCreationError",
    "CreatedAnalysis",
    "create_coi_analysis",
    "create_multilocus_analysis",
    "GeneTaxonFile",
    "MrBayesOutgroupDecision",
    "TaxaMetadata",
    "TaxonAuditIssue",
    "TaxonAuditPaths",
    "TaxonAuditResult",
    "TaxonRecord",
    "Artifact",
    "ArtifactClass",
    "ArtifactQuery",
    "ArtifactSelection",
    "ArtifactStatus",
    "TaxonScope",
    "ArtifactRegistry",
    "DependencyGraph",
    "BlockingReason",
    "StepState",
    "WorkflowPlan",
    "WorkflowPlanner",
    "WorkflowStep",
    "ProjectLockError",
    "ProjectScope",
    "ProjectScopeError",
    "ProjectWorkflowLock",
    "AccessionCandidate",
    "AccessionRequest",
    "AccessionStatus",
    "StandardizationResult",
    "StandardizedGeneInput",
    "NcbiFeature",
    "NcbiRecord",
    "AnalysisTarget",
    "ResolvedWorkflow",
    "WorkflowSource",
    "DatasetDecision",
    "SaturationMeasurement",
    "SaturationRecommendation",
    "SaturationState",
    "MarkerQCPolicy",
    "MarkerQCResult",
    "MarkerSequence",
    "QCIssue",
    "QCStatus",
    "SequenceQC",
    "assess_marker",
    "K2PPair",
    "K2PResult",
    "calculate_k2p",
    "AsapResult",
    "run_asap",
]
