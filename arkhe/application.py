#!/usr/bin/env python3
"""
Command-line runner for the ARKHE multi-gene phylogenetic workflow.

The user layer accepts NCBI accessions, tables, or existing FASTA files while
the established analysis pipeline retains its project-scoped execution model.
"""

from __future__ import annotations

import argparse
import builtins
import csv
import hashlib
import json
import logging
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
import time
import traceback
import uuid
from collections import Counter, defaultdict
from copy import deepcopy
from dataclasses import dataclass, replace
from datetime import datetime
from io import StringIO
from pathlib import Path
from typing import Callable, Iterable, Literal, Mapping

SCRIPT_DIR = Path(__file__).resolve().parent.parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from arkhe import project as project_storage
from arkhe import taxa as taxa_metadata
from arkhe import cli_adapter as launcher_cli
from arkhe.analysis_service import GeneticCodeRequired, project_coi_settings
from arkhe import artifact_registry as workflow_artifacts
from arkhe import workflow as workflow_core
from arkhe import configuration as user_configuration
from arkhe import saturation as phase5_saturation
from arkhe import coi_exploration
from arkhe.analysis_parameters import validate_barcode_settings
from arkhe.repository import (
    RepositoryError,
    RepositoryIntegrityError,
    SequenceRepository,
)
from arkhe.artifacts import ArtifactClass, ArtifactQuery, TaxonScope
from arkhe.project_scope import (
    ProjectLockError,
    ProjectScope,
    ProjectScopeError,
    ProjectWorkflowLock,
)
from arkhe.accession_input import (
    AccessionCandidate,
    AccessionRequest,
    AccessionInputError,
    assess_accessions,
    confirm_accession_candidates,
    parse_accession_text,
    read_accession_file,
    write_accession_audit,
)
from arkhe.input_standardization import (
    InputStandardizationError,
    add_local_focal_sequences,
    read_fasta as read_standard_input_fasta,
    standardize_local_fastas,
)
from arkhe.ncbi_records import FetchResult, fetch_genbank_records
from arkhe.presets import (
    IQTREE_PRESETS,
    MRBAYES_PRESETS,
    preset_to_dict,
    validate_iqtree_custom,
    validate_mrbayes_custom,
)
from arkhe.workflow_builder import (
    BI_ROOTING,
    CLIPKIT,
    COI_PARTITIONS,
    COMPARISON,
    CONCATENATION,
    FASTA_QC,
    MARKER_QC,
    INPUT_VALIDATION,
    IQTREE,
    IQTREE_MODEL,
    MAFFT,
    ML_ROOTING,
    MRBAYES,
    MRBAYES_MODEL,
    MRBAYES_NEXUS,
    REPORT,
    SATURATION,
    TAXON_AUDIT,
    K2P_DISTANCE,
    P_DISTANCE,
    ASAP,
    BARCODE_REPORT,
    BPTP,
    COI_AWARE_ALIGNMENT,
    COI_ML_TREE,
    WorkflowBuildError,
    detect_project_capabilities,
    resolve_workflow as resolve_phase5_workflow,
)
from arkhe.parallel_runner import CommandResult, CommandTask, run_parallel_commands
from arkhe.model_preparation import (
    ModelPreparationError,
    mrbayes_model_selection_command,
    parse_mrbayes_scheme_nexus,
    write_model_preparation_record,
)
from arkhe.provenance_reports import combined_reliability, generate_publication_reports
from arkhe.prepared_data import (
    PreparedDataError,
    export_prepared_dataset,
    register_independent_project_clone,
)
from arkhe.mrbayes_continue import (
    MrBayesContinueError,
    discover_continue_candidate,
    write_continue_nexus,
)
from arkhe.mrbayes_diagnostics import parse_mrbayes_diagnostics
from arkhe.mpi_tools import MpiToolError, resolve_mrbayes_execution
from arkhe.i18n import ENGLISH, SIMPLIFIED_CHINESE, current_language, display_settings, translate
from arkhe.coi import (
    GENETIC_CODE_OVERRIDES,
    STANDARD_GENETIC_CODE,
    SUPPORTED_GENETIC_CODES,
    genetic_code_table,
    translate_codon,
)
from arkhe.brand import (
    APPLICATION_NAME,
    APPLICATION_NAME_ZH,
    APPLICATION_TAGLINE,
    ARKHE_VERSION,
)
from arkhe.workflow_schema import (
    AnalysisTarget,
    ResolvedWorkflow,
    WorkflowSchemaError,
    WorkflowSource,
    load_run_workflow,
    validate_run_workflow,
    write_workflow_documents,
)
from arkhe.workflow_executor import (
    ExecutionState,
    StepOutcome,
    WorkflowExecutor,
    available_pause_points,
)


def _global_user_input(prompt: str = "") -> str:
    """Make q/quit/exit a consistent exit command at every legacy prompt."""
    value = builtins.input(prompt)
    if launcher_cli.is_exit_command(value):
        raise launcher_cli.ApplicationExitRequested(value)
    return value


# Keep the mature workflow's existing prompt logic while applying one global
# exit policy to every direct ``input(...)`` call in this module.
input = _global_user_input


ARKHE_SOFTWARE_VERSION = f"ARKHE-{ARKHE_VERSION}"
# Frozen public alias for legacy integrations importing the old launcher module.
TREEWEAVER_VERSION = ARKHE_SOFTWARE_VERSION
WSL_MOUNT_PATH_RE = re.compile(r"^/mnt/([A-Za-z])(?:/(.*))?$")
WINDOWS_ABSOLUTE_PATH_RE = re.compile(r"^([A-Za-z]):[\\/](.*)$")
RUN_ID_RE = re.compile(r"^[^\W_][\w.-]*$", re.UNICODE)


@dataclass(frozen=True)
class ProjectContext:
    """Resolved paths for one isolated ARKHE analysis run."""

    project_root: Path
    input_dir: Path
    run_id: str
    run_dir: Path
    temp_dir: Path
    output_dir: Path
    log_dir: Path
    session_mode: Literal["new", "resumed"] = "new"

    @classmethod
    def create(
        cls,
        project_root: str | Path,
        input_dir: str | Path | None = None,
        run_id: str | None = None,
        anchor: str | Path | None = None,
    ) -> "ProjectContext":
        anchor_path = Path(anchor).expanduser().resolve() if anchor is not None else SCRIPT_DIR
        resolved_root = project_storage.validate_project_root(
            resolve_context_path(project_root, anchor_path)
        )
        resolved_input = resolve_context_path(input_dir or "00_raw", resolved_root)
        selected_run_id = run_id or make_run_id()
        if not RUN_ID_RE.fullmatch(selected_run_id):
            raise ValueError(
                "run_id must start with a letter or number and contain only "
                "Unicode letters, numbers, underscore, dot, or hyphen."
            )
        run_dir = (resolved_root / "runs" / selected_run_id).resolve()
        return cls(
            project_root=resolved_root,
            input_dir=resolved_input,
            run_id=selected_run_id,
            run_dir=run_dir,
            temp_dir=run_dir / "tmp",
            output_dir=run_dir,
            log_dir=run_dir / "logs",
        )

    @classmethod
    def open_existing(
        cls,
        project_root: str | Path,
        input_dir: str | Path,
        run_id: str,
    ) -> "ProjectContext":
        """Resolve an existing run without recreating or clearing its files."""
        context = cls.create(project_root, input_dir, run_id, anchor=SCRIPT_DIR)
        if not context.run_dir.is_dir():
            raise FileNotFoundError(f"Run directory not found: {context.run_dir}")
        return replace(context, session_mode="resumed")

    def ensure_run_directories(self) -> None:
        """Create only directories owned by this run."""
        project_storage.validate_project_write_access(self.project_root)
        project_storage.project_local_path(
            self.run_dir,
            self.project_root,
            field_name="run_dir",
        )
        project_storage.project_local_path(
            self.temp_dir,
            self.project_root,
            field_name="run_temp_dir",
        )
        project_storage.project_local_path(
            self.log_dir,
            self.project_root,
            field_name="run_log_dir",
        )
        self.run_dir.mkdir(parents=True, exist_ok=False)
        self.temp_dir.mkdir()
        self.log_dir.mkdir()

    def ensure_resume_directories(self) -> None:
        """Restore only required working directories for an explicit resume."""
        project_storage.validate_project_write_access(self.project_root)
        project_storage.project_local_path(
            self.run_dir,
            self.project_root,
            field_name="run_dir",
        )
        project_storage.project_local_path(
            self.temp_dir,
            self.project_root,
            field_name="run_temp_dir",
        )
        project_storage.project_local_path(
            self.log_dir,
            self.project_root,
            field_name="run_log_dir",
        )
        if not self.run_dir.is_dir():
            raise FileNotFoundError(f"Run directory not found: {self.run_dir}")
        self.temp_dir.mkdir(exist_ok=True)
        self.log_dir.mkdir(exist_ok=True)


def make_run_id() -> str:
    """Return a sortable, collision-resistant run identifier."""
    timestamp = datetime.now().strftime("%Y%m%dT%H%M%S")
    return f"{timestamp}_{uuid.uuid4().hex[:8]}"


def _inactive_context_root() -> Path:
    """Return an inert, safe placeholder until a real project is selected."""
    launch_root = Path.cwd().resolve()
    if project_storage.unsafe_project_root_reason(launch_root) is None:
        return launch_root
    fallback = (Path.home() / ".cache" / "arkhe" / "inactive").resolve()
    if project_storage.unsafe_project_root_reason(fallback) is not None:
        raise RuntimeError("ARKHE could not establish a safe inactive context")
    return fallback


_INITIAL_PROJECT_ROOT = _inactive_context_root()
_INITIAL_RUN_DIR = _INITIAL_PROJECT_ROOT / "runs" / "unconfigured"
ACTIVE_CONTEXT = ProjectContext(
    project_root=_INITIAL_PROJECT_ROOT,
    input_dir=_INITIAL_PROJECT_ROOT / "input",
    run_id="unconfigured",
    run_dir=_INITIAL_RUN_DIR,
    temp_dir=_INITIAL_RUN_DIR / "tmp",
    output_dir=_INITIAL_RUN_DIR,
    log_dir=_INITIAL_RUN_DIR / "logs",
)

# Set only while executing a user-approved WorkflowPlan.  Legacy standalone
# menu actions remain interactive and retain their existing safety prompts.
ACTIVE_WORKFLOW_DEFAULTS: dict[str, object] | None = None
ACTIVE_WORKFLOW_ARTIFACT_PATHS: dict[str, Path] = {}
ACTIVE_RESOLVED_WORKFLOW: ResolvedWorkflow | None = None

BASE_DIR = ACTIVE_CONTEXT.output_dir
LOG_DIR = ACTIVE_CONTEXT.log_dir
LOG_FILE = LOG_DIR / "pipeline.log"
LAST_ACTION_FILE = LOG_DIR / "last_action.txt"
STATUS_JSON_FILE = BASE_DIR / "status.json"
STATUS_REPORT_FILE = BASE_DIR / "status_report.txt"
MANIFEST_FILE = BASE_DIR / "manifest.json"
PREFLIGHT_JSON_FILE = BASE_DIR / "preflight.json"
PREFLIGHT_REPORT_FILE = BASE_DIR / "preflight_report.txt"
PROJECT_STATE_FILE = BASE_DIR / "project_state.json"
PHYLO_CONFIG_FILE = user_configuration.config_path()
CLEANED_DIR = BASE_DIR / "01_cleaned"
MAFFT_DIR = BASE_DIR / "02_mafft"
CLIPKIT_DIR = BASE_DIR / "03_clipkit"
SATURATION_DIR = BASE_DIR / "04_saturation_notes"
CODON_PROCESSING_DIR = BASE_DIR / "05_codon_processing"
CONCAT_DIR = BASE_DIR / "06_concat"
IQTREE_DIR = BASE_DIR / "07_iqtree"
IQTREE_KEEP_DIR = IQTREE_DIR / "keep"
IQTREE_INTERMEDIATE_DIR = IQTREE_DIR / "intermediate"
IQTREE_SUMMARY_FILE = IQTREE_DIR / "iqtree_summary.txt"
MRBAYES_DIR = BASE_DIR / "08_mrbayes"
FINAL_TREE_DIR = BASE_DIR / "09_final_tree"
HEADER_MAP_FILE = CLEANED_DIR / "header_cleaning_map.tsv"
QC_REPORT_FILE = CLEANED_DIR / "fasta_qc_report.tsv"
TAXON_OVERLAP_FILE = CLEANED_DIR / "taxon_overlap.tsv"
TAXON_OVERLAP_SUMMARY_FILE = CLEANED_DIR / "taxon_overlap_summary.txt"
CLIPKIT_SUMMARY_FILE = CLIPKIT_DIR / "clipkit_summary.tsv"
SATURATION_NOTES_FILE = SATURATION_DIR / "saturation_notes.tsv"
SATURATION_SUMMARY_FILE = SATURATION_DIR / "saturation_summary.txt"
CODON_PROCESSING_REPORT_FILE = CODON_PROCESSING_DIR / "codon_processing_report.txt"
CONCAT_FASTA_FILE = CONCAT_DIR / "combined_multigene.fasta"
CONCAT_PARTITIONS_TXT_FILE = CONCAT_DIR / "combined_multigene_partitions.txt"
CONCAT_PARTITIONS_NEX_FILE = CONCAT_DIR / "combined_multigene_partitions.nex"
CONCAT_INFO_FILE = CONCAT_DIR / "combined_multigene_info.txt"
CONCAT_MISSING_DATA_FILE = CONCAT_DIR / "missing_data.tsv"
CONCAT_TAXON_MISSINGNESS_FILE = CONCAT_DIR / "taxon_missingness.tsv"
CONCAT_GENE_COVERAGE_FILE = CONCAT_DIR / "gene_coverage.tsv"
STRICT_TAXON_DIFFERENCES_FILE = CONCAT_DIR / "strict_mode_taxon_differences.tsv"
MRBAYES_BLOCK_FILE = MRBAYES_DIR / "combined_multigene_mrbayes_block.nex"
MRBAYES_FULL_NEXUS_FILE = MRBAYES_DIR / "combined_multigene_for_BI.nex"
MRBAYES_SUMMARY_FILE = MRBAYES_DIR / "mrbayes_input_summary.txt"
MRBAYES_TAXON_MAPPING_FILE = MRBAYES_DIR / "taxon_name_mapping.tsv"
MRBAYES_KEEP_DIR = MRBAYES_DIR / "keep"
MRBAYES_RUN_SUMMARY_FILE = MRBAYES_DIR / "mrbayes_summary.txt"
DEFAULT_ML_TREE_FILE = IQTREE_DIR / "ML_multigene_standardBS.treefile"
DEFAULT_BI_CON_TREE_FILE = MRBAYES_DIR / "combined_multigene_for_BI.nex.con.tre"
FALLBACK_BI_CON_TREE_FILE = MRBAYES_DIR / "combined_multigene_for_BI.con.tre"
ML_BI_COMBINED_TREE_FILE = FINAL_TREE_DIR / "ML_BI_combined_support.treefile"
ML_BI_COMBINED_ROOTED_TREE_FILE = FINAL_TREE_DIR / "ML_BI_combined_support_rooted.treefile"
ML_BI_MATCHING_TABLE_FILE = FINAL_TREE_DIR / "ML_BI_support_matching_table.tsv"
ML_INDEPENDENT_TREE_FILE = FINAL_TREE_DIR / "ML_independent.treefile"
BI_INDEPENDENT_TREE_FILE = FINAL_TREE_DIR / "BI_independent.treefile"
SHARED_CLADES_TREE_FILE = FINAL_TREE_DIR / "ML_BI_shared_clades.treefile"
ML_INDEPENDENT_ROOTED_TREE_FILE = FINAL_TREE_DIR / "ML_independent_rooted.treefile"
BI_INDEPENDENT_ROOTED_TREE_FILE = FINAL_TREE_DIR / "BI_independent_rooted.treefile"
SHARED_CLADES_ROOTED_TREE_FILE = FINAL_TREE_DIR / "ML_BI_shared_clades_rooted.treefile"
ML_BI_TAXON_DIFFERENCE_FILE = FINAL_TREE_DIR / "ML_BI_taxon_differences.tsv"
ITOL_LABELS_FILE = FINAL_TREE_DIR / "itol_labels.txt"
ITOL_COLORS_FILE = FINAL_TREE_DIR / "itol_colors.txt"
METHOD_SUMMARY_FILE = FINAL_TREE_DIR / "method_summary.txt"
METHODS_SUMMARY_MD_FILE = FINAL_TREE_DIR / "methods_summary.md"
RUN_SUMMARY_JSON_FILE = FINAL_TREE_DIR / "run_summary.json"
METHODS_DRAFT_CN_FILE = FINAL_TREE_DIR / "methods_draft_cn.txt"
METHODS_DRAFT_EN_FILE = FINAL_TREE_DIR / "methods_draft_en.txt"
FINAL_KEEP_DIR = FINAL_TREE_DIR / "final_keep"


def get_project_context() -> ProjectContext:
    """Return the active run context."""
    return ACTIVE_CONTEXT


def active_base_dir(base_dir: str | Path | None = None) -> Path:
    """Resolve an optional base directory against the active run."""
    return Path(base_dir).expanduser().resolve() if base_dir is not None else ACTIVE_CONTEXT.output_dir


def activate_project_context(context: ProjectContext) -> ProjectContext:
    """Bind legacy path constants to one ProjectContext without using cwd."""
    global ACTIVE_CONTEXT
    global BASE_DIR, LOG_DIR, LOG_FILE, LAST_ACTION_FILE, STATUS_JSON_FILE, STATUS_REPORT_FILE
    global MANIFEST_FILE, PREFLIGHT_JSON_FILE, PREFLIGHT_REPORT_FILE, PROJECT_STATE_FILE
    global CLEANED_DIR, MAFFT_DIR, CLIPKIT_DIR, SATURATION_DIR, CODON_PROCESSING_DIR
    global CONCAT_DIR, IQTREE_DIR, IQTREE_KEEP_DIR, IQTREE_INTERMEDIATE_DIR, IQTREE_SUMMARY_FILE
    global MRBAYES_DIR, MRBAYES_KEEP_DIR, MRBAYES_RUN_SUMMARY_FILE, FINAL_TREE_DIR
    global HEADER_MAP_FILE, QC_REPORT_FILE, TAXON_OVERLAP_FILE, TAXON_OVERLAP_SUMMARY_FILE
    global CLIPKIT_SUMMARY_FILE, SATURATION_NOTES_FILE, SATURATION_SUMMARY_FILE
    global CODON_PROCESSING_REPORT_FILE, CONCAT_FASTA_FILE, CONCAT_PARTITIONS_TXT_FILE
    global CONCAT_PARTITIONS_NEX_FILE, CONCAT_INFO_FILE, CONCAT_MISSING_DATA_FILE
    global CONCAT_TAXON_MISSINGNESS_FILE, CONCAT_GENE_COVERAGE_FILE
    global STRICT_TAXON_DIFFERENCES_FILE, MRBAYES_BLOCK_FILE, MRBAYES_FULL_NEXUS_FILE
    global MRBAYES_SUMMARY_FILE, MRBAYES_TAXON_MAPPING_FILE, DEFAULT_ML_TREE_FILE
    global DEFAULT_BI_CON_TREE_FILE, FALLBACK_BI_CON_TREE_FILE
    global ML_BI_COMBINED_TREE_FILE, ML_BI_COMBINED_ROOTED_TREE_FILE
    global ML_BI_MATCHING_TABLE_FILE, ML_INDEPENDENT_TREE_FILE, BI_INDEPENDENT_TREE_FILE
    global SHARED_CLADES_TREE_FILE, ML_INDEPENDENT_ROOTED_TREE_FILE
    global BI_INDEPENDENT_ROOTED_TREE_FILE, SHARED_CLADES_ROOTED_TREE_FILE
    global ML_BI_TAXON_DIFFERENCE_FILE, ITOL_LABELS_FILE, ITOL_COLORS_FILE
    global METHOD_SUMMARY_FILE, METHODS_SUMMARY_MD_FILE, RUN_SUMMARY_JSON_FILE
    global METHODS_DRAFT_CN_FILE, METHODS_DRAFT_EN_FILE, FINAL_KEEP_DIR

    ACTIVE_CONTEXT = context
    BASE_DIR = context.output_dir
    LOG_DIR = context.log_dir
    LOG_FILE = LOG_DIR / "pipeline.log"
    LAST_ACTION_FILE = LOG_DIR / "last_action.txt"
    STATUS_JSON_FILE = BASE_DIR / "status.json"
    STATUS_REPORT_FILE = BASE_DIR / "status_report.txt"
    MANIFEST_FILE = BASE_DIR / "manifest.json"
    PREFLIGHT_JSON_FILE = BASE_DIR / "preflight.json"
    PREFLIGHT_REPORT_FILE = BASE_DIR / "preflight_report.txt"
    PROJECT_STATE_FILE = BASE_DIR / "project_state.json"
    CLEANED_DIR = BASE_DIR / "01_cleaned"
    MAFFT_DIR = BASE_DIR / "02_mafft"
    CLIPKIT_DIR = BASE_DIR / "03_clipkit"
    SATURATION_DIR = BASE_DIR / "04_saturation_notes"
    CODON_PROCESSING_DIR = BASE_DIR / "05_codon_processing"
    CONCAT_DIR = BASE_DIR / "06_concat"
    IQTREE_DIR = BASE_DIR / "07_iqtree"
    IQTREE_KEEP_DIR = IQTREE_DIR / "keep"
    IQTREE_INTERMEDIATE_DIR = IQTREE_DIR / "intermediate"
    IQTREE_SUMMARY_FILE = IQTREE_DIR / "iqtree_summary.txt"
    MRBAYES_DIR = BASE_DIR / "08_mrbayes"
    MRBAYES_KEEP_DIR = MRBAYES_DIR / "keep"
    MRBAYES_RUN_SUMMARY_FILE = MRBAYES_DIR / "mrbayes_summary.txt"
    FINAL_TREE_DIR = BASE_DIR / "09_final_tree"
    HEADER_MAP_FILE = CLEANED_DIR / "header_cleaning_map.tsv"
    QC_REPORT_FILE = CLEANED_DIR / "fasta_qc_report.tsv"
    TAXON_OVERLAP_FILE = CLEANED_DIR / "taxon_overlap.tsv"
    TAXON_OVERLAP_SUMMARY_FILE = CLEANED_DIR / "taxon_overlap_summary.txt"
    CLIPKIT_SUMMARY_FILE = CLIPKIT_DIR / "clipkit_summary.tsv"
    SATURATION_NOTES_FILE = SATURATION_DIR / "saturation_notes.tsv"
    SATURATION_SUMMARY_FILE = SATURATION_DIR / "saturation_summary.txt"
    CODON_PROCESSING_REPORT_FILE = CODON_PROCESSING_DIR / "codon_processing_report.txt"
    CONCAT_FASTA_FILE = CONCAT_DIR / "combined_multigene.fasta"
    CONCAT_PARTITIONS_TXT_FILE = CONCAT_DIR / "combined_multigene_partitions.txt"
    CONCAT_PARTITIONS_NEX_FILE = CONCAT_DIR / "combined_multigene_partitions.nex"
    CONCAT_INFO_FILE = CONCAT_DIR / "combined_multigene_info.txt"
    CONCAT_MISSING_DATA_FILE = CONCAT_DIR / "missing_data.tsv"
    CONCAT_TAXON_MISSINGNESS_FILE = CONCAT_DIR / "taxon_missingness.tsv"
    CONCAT_GENE_COVERAGE_FILE = CONCAT_DIR / "gene_coverage.tsv"
    STRICT_TAXON_DIFFERENCES_FILE = CONCAT_DIR / "strict_mode_taxon_differences.tsv"
    MRBAYES_BLOCK_FILE = MRBAYES_DIR / "combined_multigene_mrbayes_block.nex"
    MRBAYES_FULL_NEXUS_FILE = MRBAYES_DIR / "combined_multigene_for_BI.nex"
    MRBAYES_SUMMARY_FILE = MRBAYES_DIR / "mrbayes_input_summary.txt"
    MRBAYES_TAXON_MAPPING_FILE = MRBAYES_DIR / "taxon_name_mapping.tsv"
    DEFAULT_ML_TREE_FILE = IQTREE_DIR / "ML_multigene_standardBS.treefile"
    DEFAULT_BI_CON_TREE_FILE = MRBAYES_DIR / "combined_multigene_for_BI.nex.con.tre"
    FALLBACK_BI_CON_TREE_FILE = MRBAYES_DIR / "combined_multigene_for_BI.con.tre"
    ML_BI_COMBINED_TREE_FILE = FINAL_TREE_DIR / "ML_BI_combined_support.treefile"
    ML_BI_COMBINED_ROOTED_TREE_FILE = FINAL_TREE_DIR / "ML_BI_combined_support_rooted.treefile"
    ML_BI_MATCHING_TABLE_FILE = FINAL_TREE_DIR / "ML_BI_support_matching_table.tsv"
    ML_INDEPENDENT_TREE_FILE = FINAL_TREE_DIR / "ML_independent.treefile"
    BI_INDEPENDENT_TREE_FILE = FINAL_TREE_DIR / "BI_independent.treefile"
    SHARED_CLADES_TREE_FILE = FINAL_TREE_DIR / "ML_BI_shared_clades.treefile"
    ML_INDEPENDENT_ROOTED_TREE_FILE = FINAL_TREE_DIR / "ML_independent_rooted.treefile"
    BI_INDEPENDENT_ROOTED_TREE_FILE = FINAL_TREE_DIR / "BI_independent_rooted.treefile"
    SHARED_CLADES_ROOTED_TREE_FILE = FINAL_TREE_DIR / "ML_BI_shared_clades_rooted.treefile"
    ML_BI_TAXON_DIFFERENCE_FILE = FINAL_TREE_DIR / "ML_BI_taxon_differences.tsv"
    ITOL_LABELS_FILE = FINAL_TREE_DIR / "itol_labels.txt"
    ITOL_COLORS_FILE = FINAL_TREE_DIR / "itol_colors.txt"
    METHOD_SUMMARY_FILE = FINAL_TREE_DIR / "method_summary.txt"
    METHODS_SUMMARY_MD_FILE = FINAL_TREE_DIR / "methods_summary.md"
    RUN_SUMMARY_JSON_FILE = FINAL_TREE_DIR / "run_summary.json"
    METHODS_DRAFT_CN_FILE = FINAL_TREE_DIR / "methods_draft_cn.txt"
    METHODS_DRAFT_EN_FILE = FINAL_TREE_DIR / "methods_draft_en.txt"
    FINAL_KEEP_DIR = FINAL_TREE_DIR / "final_keep"
    return context
DRAFT_WARNING = (
    "Draft only. Please manually check all software versions, models, parameters, "
    "and biological interpretations."
)
FASTA_EXTENSIONS = (".fasta", ".fas", ".fa")
PREFERRED_FASTA_INPUT_DIRS = [
    "01_cleaned",
    "02_mafft",
    "03_clipkit",
    "05_codon_processing",
]
GENE_NAME_CHOICES = ("16S", "18S", "28S", "COI", "COX1")
MARKER_TYPE_CHOICES = (
    "rDNA",
    "protein-coding",
    "mitochondrial-rRNA",
    "other",
)
GENE_STATUS_CHOICES = ("raw", "cleaned", "aligned", "trimmed", "codon_processed")
STEP_LABELS = {
    "project_initialized": "Project folders initialized",
    "gene_configuration_updated": "Gene configuration updated",
    "fasta_qc": "FASTA QC completed",
    "taxon_overlap": "Taxon overlap check completed",
    "mafft": "MAFFT alignment completed",
    "clipkit": "ClipKIT trimming completed",
    "dambe_notes": "DAMBE saturation notes recorded",
    "coi12": "COI third codon position removal completed",
    "concat": "Multigene concatenation completed",
    "mrbayes_nexus": "MrBayes NEXUS file generated",
    "iqtree": "IQ-TREE run completed",
    "mrbayes": "MrBayes run completed",
    "support_merge": "ML/BI support merge completed",
    "final_summary": "Final method summary generated",
}
ALLOWED_DNA_CHARS = set("ACGTURYSWKMBDHVN?-")
DANGEROUS_HEADER_RE = re.compile(r"[()\[\]{}:;\\/|,\-]+")
HEADER_TOKEN_DOT_RE = re.compile(r"(?<![A-Za-z0-9])(cf|sp|aff|nr)\.", flags=re.IGNORECASE)
UNDERSCORE_RE = re.compile(r"_+")
NEXUS_SAFE_TOKEN_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_.]*$")
MRBAYES_SAFE_TAXON_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")
PARTITION_TXT_RE = re.compile(r"^\s*(?:DNA\s*,\s*)?(.+?)\s*=\s*(\d+)\s*-\s*(\d+)\s*$", flags=re.IGNORECASE)
FLOAT_VALUE_RE = r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)"
SATURATION_SEQUENCE_TYPES = ("Non-protein Nuc. Seq.", "Protein-coding Nuc. Seq.")
SATURATION_CONCLUSIONS = ("pass", "saturated", "uncertain")
SATURATION_FIELDNAMES = [
    "gene_name",
    "file_tested",
    "sequence_type",
    "genetic_code",
    "part_i_iss",
    "part_i_iss_c",
    "part_i_p",
    "part_ii_iss",
    "part_ii_iss_c",
    "part_ii_p",
    "user_conclusion",
    "notes",
]

PROJECT_DIRS = [
    "01_cleaned",
    "02_mafft",
    "03_clipkit",
    "04_saturation_notes",
    "05_codon_processing",
    "06_concat",
    "07_iqtree",
    "07_iqtree/keep",
    "07_iqtree/intermediate",
    "08_mrbayes",
    "08_mrbayes/keep",
    "08_mrbayes/intermediate",
    "09_final_tree",
    "09_final_tree/final_keep",
    "logs",
]

last_action_summary: dict[str, object] | None = None


@dataclass(frozen=True)
class FastaRecord:
    """A single FASTA record."""

    header: str
    sequence: str


@dataclass(frozen=True)
class GeneInput:
    """User-supplied metadata for one gene FASTA file."""

    gene_name: str
    input_path: Path
    marker_type: str
    file_status: str


@dataclass(frozen=True)
class GeneFastaInput:
    """A named FASTA input used by overlap and concatenation steps."""

    gene_name: str
    input_path: Path


@dataclass(frozen=True)
class ProjectGene:
    """One gene entry persisted in project_state.json."""

    gene_name: str
    marker_type: str
    original_fasta: str = ""
    cleaned_fasta: str = ""
    mafft_fasta: str = ""
    codon_aligned_fasta: str = ""
    trimmed_fasta: str = ""
    coi123_fasta: str = ""
    coi12_fasta: str = ""
    coi3_fasta: str = ""
    codon_map_file: str = ""
    clipkit_log: str = ""
    reading_frame: int | None = None
    genetic_code: int | None = None
    codon_phase_guaranteed: bool = False
    current_status: str = "raw"


@dataclass(frozen=True)
class CodonAlignmentValidation:
    """A structurally validated protein-coding nucleotide alignment."""

    coding_records: list[FastaRecord]
    translations: dict[str, str]
    original_alignment_length: int
    coding_length: int
    source_offset: int
    reading_frame: int
    genetic_code: int


@dataclass(frozen=True)
class CodingSequencePreparation:
    """One source sequence normalized to a complete, stop-free reading frame."""

    header: str
    source_length: int
    reading_frame: int
    leading_bases_removed: int
    trailing_bases_removed: int
    coding_sequence: str
    codons: tuple[str, ...]
    translation: str
    terminal_stop_removed: str = ""


@dataclass(frozen=True)
class CodonAlignmentBuildResult:
    """Files and provenance produced by protein alignment and back-translation."""

    source_fasta: Path
    amino_acid_fasta: Path
    protein_alignment_fasta: Path
    codon_alignment_fasta: Path
    frame_report: Path
    validation_report: Path
    log_path: Path
    source_sha256: str
    mafft_command: tuple[str, ...]
    mafft_version: str
    genetic_code: int
    preparations: tuple[CodingSequencePreparation, ...]
    validation: CodonAlignmentValidation


@dataclass(frozen=True)
class GeneMatrix:
    """An aligned FASTA matrix for one gene."""

    gene_name: str
    input_path: Path
    records_by_taxon: dict[str, str]
    taxon_order: list[str]
    sequence_length: int


@dataclass(frozen=True)
class FastaAlignmentStats:
    """Basic alignment stats for a FASTA file."""

    taxon_count: int
    lengths: list[int]
    equal_length: bool
    alignment_length: int | None


@dataclass(frozen=True)
class Partition:
    """One concatenated alignment partition."""

    gene_name: str
    input_path: Path
    sequence_length: int
    start: int
    end: int


@dataclass(frozen=True)
class AnalysisConfig:
    """Single source of truth for every generated MrBayes command."""

    outgroup: tuple[str, ...]
    partition_models: tuple[str, ...]
    ngen: int
    samplefreq: int
    nchains: int
    nruns: int
    burnin: int
    burnin_mode: str
    log_filename: str
    prset: str = "statefreqpr=dirichlet(1,1,1,1)"
    unlink: tuple[str, ...] = ("statefreq", "revmat", "shape", "pinvar")
    ratepr: str = "variable"
    partition_name: str = "gene"
    partitions: tuple[Partition, ...] = ()
    charset_labels: tuple[str, ...] = ()
    biological_outgroups: tuple[str, ...] = ()
    rooting_reference: tuple[str, ...] = ()
    mrbayes_outgroup_policy: str = ""
    diagnfreq: int | None = None
    checkpoint: bool = False
    checkfreq: int | None = None

    def bind_partitions(self, partitions: list[Partition]) -> "AnalysisConfig":
        """Return a validated config bound to exact charset/partition ranges."""
        if not partitions:
            raise ValueError("At least one partition is required for MrBayes.")
        if len(self.partition_models) != len(partitions) or any(
            not model.strip() for model in self.partition_models
        ):
            raise ValueError(
                "A non-empty partition model is required for every MrBayes partition; "
                "no default model will be substituted."
            )
        labels = tuple(clean_charset_names_with_suffixes(partition.gene_name for partition in partitions))
        return replace(self, partitions=tuple(partitions), charset_labels=labels)

    def with_outgroup(self, outgroup: Iterable[str]) -> "AnalysisConfig":
        """Change only the explicit MrBayes command taxon field."""
        return replace(self, outgroup=tuple(outgroup))

    def with_taxa_metadata(
        self,
        biological_outgroups: Iterable[str],
        rooting_reference: Iterable[str],
        command_outgroup: Iterable[str],
        policy: str,
    ) -> "AnalysisConfig":
        """Attach taxon roles without touching partition or MCMC settings."""
        return replace(
            self,
            outgroup=tuple(command_outgroup),
            biological_outgroups=tuple(biological_outgroups),
            rooting_reference=tuple(rooting_reference),
            mrbayes_outgroup_policy=policy,
        )


@dataclass(frozen=True)
class FrozenAnalysisTaxa:
    """Analysis-local taxon roles frozen by workflow semantics v2."""

    metadata: taxa_metadata.TaxaMetadata
    metadata_path: Path
    rooting_reference: tuple[str, ...]


@dataclass(frozen=True)
class MrBayesRunStats:
    """Convergence and run settings parsed from MrBayes output files."""

    ngen: int | None = None
    samplefreq: int | None = None
    nchains: int | None = None
    nruns: int | None = None
    burnin: int | None = None
    asdsf: float | None = None
    average_psrf: float | None = None
    maximum_psrf: float | None = None
    minimum_ess: float | None = None
    average_ess: float | None = None


@dataclass(frozen=True)
class IqtreeRunSettings:
    """Settings needed to build and summarize one IQ-TREE command."""

    executable: str
    alignment_path: Path
    sequence_type: str
    partition_path: Path | None
    model_args: list[str]
    bootstrap_args: list[str]
    prefix: str
    threads: str
    redo: bool
    preset_name: str = "custom"
    model_description: str = ""
    bootstrap_type: str = "not set"
    bootstrap_count: str = "not set"
    use_bnni: bool = False
    extra_args: list[str] | None = None


@dataclass(frozen=True)
class ExternalRunAssessment:
    """Post-run output assessment for external tools."""

    success: bool
    messages: list[str]


@dataclass(frozen=True)
class FastaQCIssue:
    """One explicitly graded FASTA data-quality issue."""

    severity: Literal["fatal", "warning"]
    code: str
    message: str


@dataclass(frozen=True)
class FastaQCAssessment:
    """Fatal/warning classification for one FASTA dataset."""

    state: Literal["pass", "warning", "fatal"]
    issues: tuple[FastaQCIssue, ...]


@dataclass(frozen=True)
class MCMCConvergenceAssessment:
    """Convergence state kept separate from MrBayes process execution."""

    state: Literal["converged", "not_converged", "indeterminate"]
    reasons: tuple[str, ...]


class PathPromptCancelled(Exception):
    """Raised when the user asks to return to the previous menu while entering a path."""


@dataclass
class TreeNode:
    """A small Newick tree node used for support-value matching."""

    label: str = ""
    length: str = ""
    children: list["TreeNode"] | None = None
    comments: list[str] | None = None

    def __post_init__(self) -> None:
        if self.children is None:
            self.children = []
        if self.comments is None:
            self.comments = []

    @property
    def is_leaf(self) -> bool:
        return not self.children


@dataclass(frozen=True)
class NewickToken:
    """One token from a Newick string."""

    kind: Literal["punct", "label", "comment"]
    value: str


@dataclass(frozen=True)
class SupportMatch:
    """One ML internal-node support match against the BI tree."""

    node_id: str
    split: str
    ml_clade: str
    ml_support: str
    bi_posterior: str
    matched: bool


@dataclass(frozen=True)
class IqtreeMethodSummary:
    """IQ-TREE files and parsed run details for final method reporting."""

    treefile: Path | None
    iqtree_file: Path | None
    log_file: Path | None
    command: str
    model: str
    bootstrap_type: str
    bootstrap_count: str
    preset_name: str = "not found"
    use_bnni: str = "not found"
    threads: str = "not found"


@dataclass(frozen=True)
class FinalArchiveResult:
    """Result of copying final project files into final_keep."""

    keep_dir: Path
    copied_paths: list[Path]
    missing_items: list[str]


@dataclass(frozen=True)
class SaturationRecord:
    """One manually entered DAMBE saturation-test result."""

    gene_name: str
    file_tested: str
    sequence_type: str
    genetic_code: str
    part_i_iss: str
    part_i_iss_c: str
    part_i_p: str
    part_ii_iss: str
    part_ii_iss_c: str
    part_ii_p: str
    user_conclusion: str
    notes: str


def setup_logging() -> None:
    """Create the log directory and configure the pipeline logger."""
    project_storage.validate_project_write_access(ACTIVE_CONTEXT.project_root)
    project_storage.project_local_path(
        LOG_DIR,
        ACTIVE_CONTEXT.project_root,
        field_name="log_dir",
    )
    LOG_DIR.mkdir(exist_ok=True)
    logging.basicConfig(
        filename=LOG_FILE,
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        force=True,
    )
    logging.info("Pipeline started")


def log_event(message: str) -> None:
    """Write a message to the pipeline log."""
    logging.info(message)


def summary_path_text(value: object, base_dir: Path | None = None) -> str:
    """Format paths compactly for last-action summaries."""
    base_dir = active_base_dir(base_dir)
    if isinstance(value, Path):
        try:
            return value.resolve().relative_to(Path(base_dir).resolve()).as_posix()
        except (OSError, ValueError):
            return str(value)
    return str(value)


def summary_list(value: object | Iterable[object] | None, base_dir: Path | None = None) -> list[str]:
    """Normalize last-action list fields."""
    base_dir = active_base_dir(base_dir)
    if value is None:
        return []
    if isinstance(value, (str, Path)):
        return [summary_path_text(value, base_dir)]
    return [summary_path_text(item, base_dir) for item in value if item is not None]


def format_last_action_summary(summary: dict[str, object] | None = None) -> str:
    """Format the most recent action summary for screen and file output."""
    summary = summary if summary is not None else last_action_summary
    if not summary:
        return "Last action: none yet.\n"

    lines = [
        "=" * 30,
        "Last action",
        "=" * 30,
        f"Step: {summary.get('step_name', 'unknown')}",
        f"Status: {summary.get('status', 'unknown')}",
        f"Action: {summary.get('action', '')}",
        "Input:",
    ]
    input_files = summary_list(summary.get("input_files"))
    lines.extend(f"  - {item}" for item in input_files) if input_files else lines.append("  - none")
    lines.append("Output:")
    output_files = summary_list(summary.get("output_files"))
    lines.extend(f"  - {item}" for item in output_files) if output_files else lines.append("  - none")
    lines.append("Notes:")
    notes = summary_list(summary.get("notes"))
    lines.extend(f"  - {item}" for item in notes) if notes else lines.append("  - none")
    lines.append("Suggested next step:")
    suggestions = summary_list(summary.get("next_suggestion"))
    lines.extend(f"  - {item}" for item in suggestions) if suggestions else lines.append("  - none")
    lines.append("=" * 30)
    return "\n".join(lines) + "\n"


def make_run_status_document() -> dict[str, object]:
    """Create separated execution, QC, reliability, and convergence states."""
    return {
        "schema_version": 1,
        "run_id": ACTIVE_CONTEXT.run_id,
        "updated_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "execution": {"state": "not_run", "steps": {}},
        "data_qc": {"state": "not_assessed", "issues": []},
        "analysis_reliability": {"state": "not_assessed", "reasons": []},
        "mcmc_convergence": {"state": "not_assessed", "metrics": {}, "reasons": []},
    }


def load_run_status(path: Path | None = None) -> dict[str, object]:
    """Load status.json or return a fresh schema if absent/invalid."""
    path = path or STATUS_JSON_FILE
    if path.is_file():
        try:
            value = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            value = None
        if isinstance(value, dict) and value.get("schema_version") == 1:
            return value
    return make_run_status_document()


def format_run_status_report(document: dict[str, object]) -> str:
    """Format the machine status as a concise human-readable report."""
    execution = document.get("execution", {})
    data_qc = document.get("data_qc", {})
    reliability = document.get("analysis_reliability", {})
    convergence = document.get("mcmc_convergence", {})
    execution = execution if isinstance(execution, dict) else {}
    data_qc = data_qc if isinstance(data_qc, dict) else {}
    reliability = reliability if isinstance(reliability, dict) else {}
    convergence = convergence if isinstance(convergence, dict) else {}
    lines = [
        "ARKHE run status",
        "",
        f"run_id: {document.get('run_id', 'unknown')}",
        f"updated_at: {document.get('updated_at', 'unknown')}",
        "",
        f"program execution: {execution.get('state', 'not_run')}",
        f"data QC: {data_qc.get('state', 'not_assessed')}",
        f"analysis reliability: {reliability.get('state', 'not_assessed')}",
        f"MCMC convergence: {convergence.get('state', 'not_assessed')}",
    ]
    for title, section, key in [
        ("Data QC issues", data_qc, "issues"),
        ("Reliability reasons", reliability, "reasons"),
        ("MCMC reasons", convergence, "reasons"),
    ]:
        values = section.get(key, [])
        lines.extend(["", f"{title}:"])
        if isinstance(values, list) and values:
            rendered = []
            for value in values:
                if isinstance(value, dict):
                    marker = f"[{value['gene']}] " if value.get("gene") else ""
                    rendered.append(f"- {value.get('severity', 'info')}: {marker}{value.get('message', value)}")
                else:
                    rendered.append(f"- {value}")
            lines.extend(dict.fromkeys(rendered))
        else:
            lines.append("- none")
    metrics = convergence.get("metrics", {})
    lines.extend(["", "MCMC metrics:"])
    if isinstance(metrics, dict) and metrics:
        lines.extend(f"- {key}: {value}" for key, value in metrics.items())
    else:
        lines.append("- none")
    return "\n".join(lines).rstrip() + "\n"


def write_run_status(
    document: dict[str, object],
    json_path: Path | None = None,
    report_path: Path | None = None,
) -> tuple[Path, Path]:
    """Write machine-readable status.json and the human report together."""
    json_path = json_path or STATUS_JSON_FILE
    report_path = report_path or STATUS_REPORT_FILE
    document["updated_at"] = datetime.now().astimezone().isoformat(timespec="seconds")
    json_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    write_text(json_path, json.dumps(document, indent=2, ensure_ascii=False, sort_keys=True) + "\n")
    write_text(report_path, format_run_status_report(document))
    return json_path, report_path


def update_run_status_section(
    section_name: Literal["data_qc", "analysis_reliability", "mcmc_convergence", "support_merge", "bi_assessment"],
    state: str,
    values: dict[str, object] | None = None,
) -> dict[str, object]:
    """Record a component assessment and recompute summary reliability."""
    document = load_run_status()
    section = document.get(section_name)
    if not isinstance(section, dict):
        section = {}
        document[section_name] = section
    section["state"] = state
    if values:
        section.update(values)
    if section_name != "data_qc":
        document["analysis_reliability"] = combined_reliability(
            document, requires_bi=section_name in {"bi_assessment", "support_merge"},
        )
    write_run_status(document)
    return document


def record_execution_status(step_name: str, action_status: str, details: Iterable[str] = ()) -> None:
    """Record program execution independently of scientific validity."""
    state_map = {
        "success": "succeeded",
        "failed": "failed",
        "warning": "warning",
        "skipped": "skipped",
        "dry-run": "dry_run",
    }
    state = state_map.get(action_status, action_status)
    document = load_run_status()
    execution = document.get("execution")
    if not isinstance(execution, dict):
        execution = {"state": "not_run", "steps": {}}
        document["execution"] = execution
    steps = execution.get("steps")
    if not isinstance(steps, dict):
        steps = {}
        execution["steps"] = steps
    steps[step_name] = {
        "state": state,
        "details": list(details),
        "updated_at": datetime.now().astimezone().isoformat(timespec="seconds"),
    }
    step_states = [value.get("state") for value in steps.values() if isinstance(value, dict)]
    if "failed" in step_states:
        execution["state"] = "failed"
    elif "warning" in step_states:
        execution["state"] = "warning"
    elif any(item == "succeeded" for item in step_states):
        execution["state"] = "succeeded"
    elif step_states:
        execution["state"] = step_states[-1]
    write_run_status(document)


def sha256_file(path: Path) -> str:
    """Return a streaming SHA-256 digest for one file."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def current_arkhe_version() -> dict[str, str]:
    """Return the declared version and the current Git revision when available."""
    revision = "not_available"
    try:
        completed = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=SCRIPT_DIR,
            text=True,
            capture_output=True,
            check=False,
            timeout=5,
        )
        if completed.returncode == 0 and completed.stdout.strip():
            revision = completed.stdout.strip()
    except (OSError, subprocess.TimeoutExpired):
        pass
    return {"version": ARKHE_SOFTWARE_VERSION, "git_revision": revision}


def current_treeweaver_version() -> dict[str, str]:
    """Legacy API alias; new manifests use :func:`current_arkhe_version`."""
    return current_arkhe_version()


def manifest_application_record(document: Mapping[str, object]) -> dict[str, object]:
    """Read the ARKHE identity record with a legacy manifest fallback."""
    value = document.get("arkhe")
    if not isinstance(value, dict):
        value = document.get("treeweaver")
    return dict(value) if isinstance(value, dict) else {}


def make_manifest_document(config: dict[str, str] | None = None) -> dict[str, object]:
    """Create a reproducibility manifest for the active isolated run."""
    try:
        import Bio

        biopython_version = Bio.__version__
    except ImportError:
        biopython_version = "not_installed"
    return {
        "schema_version": 1,
        "arkhe": current_arkhe_version(),
        "run_id": ACTIVE_CONTEXT.run_id,
        "project_context": {
            "project_root": str(ACTIVE_CONTEXT.project_root),
            "input_dir": str(ACTIVE_CONTEXT.input_dir),
            "run_dir": str(ACTIVE_CONTEXT.run_dir),
            "temp_dir": str(ACTIVE_CONTEXT.temp_dir),
            "output_dir": str(ACTIVE_CONTEXT.output_dir),
            "log_dir": str(ACTIVE_CONTEXT.log_dir),
        },
        "config": dict(config or load_phylo_config(SCRIPT_DIR)),
        "input_files": {},
        "commands": [],
        "software_versions": {
            "python": platform.python_version(),
            "python_executable": sys.executable,
            "biopython": biopython_version,
        },
        "random_seeds": {},
        "start_time": datetime.now().astimezone().isoformat(timespec="seconds"),
        "end_time": None,
        "exit_codes": [],
        "output_files": {},
    }


def load_manifest(path: Path | None = None) -> dict[str, object]:
    """Load the active manifest or create a new in-memory document."""
    path = path or MANIFEST_FILE
    if path.is_file():
        try:
            value = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            value = None
        if isinstance(value, dict) and value.get("schema_version") == 1:
            return value
    return make_manifest_document()


def write_manifest(document: dict[str, object], path: Path | None = None) -> Path:
    """Write manifest.json without including a self-referential hash."""
    path = path or MANIFEST_FILE
    path.parent.mkdir(parents=True, exist_ok=True)
    write_text(path, json.dumps(document, indent=2, ensure_ascii=False, sort_keys=True) + "\n")
    return path


def manifest_file_entry(path: Path) -> dict[str, object]:
    """Return path, size, and SHA-256 for a non-empty or empty file alike."""
    return {
        "path": str(path.resolve()),
        "size": path.stat().st_size,
        "sha256": sha256_file(path),
    }


def resolve_manifest_file(value: object) -> Path | None:
    """Resolve a reported input/output path against the active run."""
    if isinstance(value, Path):
        candidate = value
    else:
        text = str(value).strip()
        if not text:
            return None
        candidate = Path(text)
    if not candidate.is_absolute():
        candidate = ACTIVE_CONTEXT.run_dir / candidate
    return candidate.resolve()


def record_manifest_files(
    input_files: object | Iterable[object] | None = None,
    output_files: object | Iterable[object] | None = None,
) -> dict[str, object]:
    """Add hashes for files actually observed by a completed action."""
    document = load_manifest()
    for key, values in [("input_files", input_files), ("output_files", output_files)]:
        section = document.get(key)
        if not isinstance(section, dict):
            section = {}
            document[key] = section
        candidates = [values] if isinstance(values, (str, Path)) else list(values or [])
        for value in candidates:
            path = resolve_manifest_file(value)
            if path is None or not path.is_file():
                continue
            section[str(path)] = manifest_file_entry(path)
    state = load_project_state()
    if state is not None:
        document["analysis_config"] = state
    write_manifest(document)
    return document


def extract_command_random_seeds(command: list[str]) -> list[str]:
    """Extract explicitly configured seed values; absence remains explicit."""
    seeds: list[str] = []
    for index, token in enumerate(command):
        if token.lower() in {"-seed", "--seed"} and index + 1 < len(command):
            seeds.append(command[index + 1])
        for match in re.finditer(r"(?i)(?:^|\b)(?:seed|swapseed)\s*=\s*(\d+)", token):
            seeds.append(match.group(1))
    return list(dict.fromkeys(seeds))


def probe_tool_version(command_text: str, version_flag: str = "--version") -> str:
    """Read a tool version without installing or modifying anything."""
    command = split_command_text(command_text)
    if not command or not command_is_available(command_text):
        return "not_found"
    try:
        completed = subprocess.run(
            [*command, version_flag],
            text=True,
            capture_output=True,
            check=False,
            timeout=8,
        )
    except (OSError, subprocess.TimeoutExpired) as error:
        return f"version_probe_failed: {error}"
    text = (completed.stdout or completed.stderr).strip()
    first_line = next((line.strip() for line in text.splitlines() if line.strip()), "")
    return first_line or f"version_probe_exit_{completed.returncode}"


def record_manifest_command(
    tool_name: str,
    command: list[str],
    started_at: str,
    ended_at: str,
    exit_code: int,
    output_files: Iterable[Path] = (),
    software_version: str | None = None,
    *,
    stdout_path: Path | None = None,
    stderr_path: Path | None = None,
    warnings: Iterable[str] = (),
) -> dict[str, object]:
    """Record the complete command, times, seed, exit code, and output hashes."""
    document = load_manifest()
    commands = document.get("commands")
    if not isinstance(commands, list):
        commands = []
        document["commands"] = commands
    seeds = extract_command_random_seeds(command)
    commands.append(
        {
            "tool": tool_name,
            "argv": command,
            "command": format_command(command),
            "random_seed": seeds or None,
            "started_at": started_at,
            "ended_at": ended_at,
            "exit_code": exit_code,
            "stdout_path": str(stdout_path) if stdout_path is not None else None,
            "stderr_path": str(stderr_path) if stderr_path is not None else None,
            "warnings": [str(item) for item in warnings],
        }
    )
    exit_codes = document.get("exit_codes")
    if not isinstance(exit_codes, list):
        exit_codes = []
        document["exit_codes"] = exit_codes
    exit_codes.append({"tool": tool_name, "exit_code": exit_code})
    random_seeds = document.get("random_seeds")
    if not isinstance(random_seeds, dict):
        random_seeds = {}
        document["random_seeds"] = random_seeds
    random_seeds[tool_name] = seeds or None
    versions = document.get("software_versions")
    if not isinstance(versions, dict):
        versions = {}
        document["software_versions"] = versions
    versions[tool_name] = software_version or "not_recorded"
    write_manifest(document)
    record_manifest_files(output_files=output_files)
    return document


def record_manifest_analysis_settings(name: str, settings: dict[str, object]) -> dict[str, object]:
    """Persist an explicit scientific-analysis configuration snapshot."""
    document = load_manifest()
    analysis_settings = document.get("analysis_settings")
    if not isinstance(analysis_settings, dict):
        analysis_settings = {}
        document["analysis_settings"] = analysis_settings
    analysis_settings[name] = settings
    write_manifest(document)
    return document


def initialize_manifest(config: dict[str, str]) -> Path:
    """Write the initial manifest and hash fixed input-directory contents."""
    document = make_manifest_document(config)
    input_section = document["input_files"]
    assert isinstance(input_section, dict)
    if ACTIVE_CONTEXT.input_dir.is_dir():
        for path in sorted(ACTIVE_CONTEXT.input_dir.rglob("*")):
            if path.is_file():
                input_section[str(path.resolve())] = manifest_file_entry(path)
    return write_manifest(document)


def finalize_manifest() -> Path:
    """Finalize end time and hashes for every run-owned output file."""
    document = load_manifest()
    outputs = document.get("output_files")
    if not isinstance(outputs, dict):
        outputs = {}
        document["output_files"] = outputs
    if ACTIVE_CONTEXT.run_dir.is_dir():
        for path in sorted(ACTIVE_CONTEXT.run_dir.rglob("*")):
            if path.is_file() and path.resolve() != MANIFEST_FILE.resolve():
                outputs[str(path.resolve())] = manifest_file_entry(path)
    document["end_time"] = datetime.now().astimezone().isoformat(timespec="seconds")
    return write_manifest(document)


def format_preflight_report(result: dict[str, object]) -> str:
    """Format preflight results without suggesting automatic environment changes."""
    lines = [
        "ARKHE doctor / preflight",
        "",
        f"status: {result.get('status', 'unknown')}",
        f"run_id: {result.get('run_id', 'unknown')}",
        f"checked_at: {result.get('checked_at', 'unknown')}",
        "",
        "Python:",
    ]
    python_result = result.get("python", {})
    if isinstance(python_result, dict):
        for key, value in python_result.items():
            lines.append(f"- {key}: {value}")
    lines.extend(["", "External tools:"])
    tools = result.get("external_tools", {})
    if isinstance(tools, dict):
        for name, value in tools.items():
            if isinstance(value, dict):
                lines.append(
                    f"- {name}: available={value.get('available')}; command={value.get('command')}; "
                    f"version={value.get('version')}"
                )
    lines.extend(["", "Directories:"])
    directories = result.get("directories", {})
    if isinstance(directories, dict):
        for name, value in directories.items():
            if isinstance(value, dict):
                lines.append(
                    f"- {name}: exists={value.get('exists')}; readable={value.get('readable')}; "
                    f"writable={value.get('writable')}; path={value.get('path')}"
                )
    lines.extend(["", "Configuration issues:"])
    issues = result.get("config_issues", [])
    if isinstance(issues, list) and issues:
        lines.extend(f"- {issue}" for issue in issues)
    else:
        lines.append("- none")
    lines.extend(
        [
            "",
            "ARKHE did not install software or modify the user environment during preflight.",
        ]
    )
    return "\n".join(lines).rstrip() + "\n"


def run_preflight(config: dict[str, str] | None = None) -> dict[str, object]:
    """Check runtimes, tools, permissions, and configuration without mutation."""
    config = dict(config or load_phylo_config(SCRIPT_DIR))
    tool_specs = {
        "mafft": (config.get("mafft_command", "mafft"), "--version"),
        "clipkit": (config.get("trim_command", "clipkit"), "--version"),
        "iqtree": (config.get("iqtree_command", detect_default_iqtree_command()), "--version"),
        "mrbayes": (config.get("mrbayes_command", "mb"), "-v"),
    }
    external_tools: dict[str, dict[str, object]] = {}
    software_versions: dict[str, str] = {}
    for name, (command, flag) in tool_specs.items():
        available = command_is_available(command)
        version = probe_tool_version(command, flag) if available else "not_found"
        external_tools[name] = {
            "command": command,
            "available": available,
            "version": version,
        }
        software_versions[name] = version

    directory_values = {
        "project_root": ACTIVE_CONTEXT.project_root,
        "input_dir": ACTIVE_CONTEXT.input_dir,
        "run_dir": ACTIVE_CONTEXT.run_dir,
        "temp_dir": ACTIVE_CONTEXT.temp_dir,
        "output_dir": ACTIVE_CONTEXT.output_dir,
        "log_dir": ACTIVE_CONTEXT.log_dir,
    }
    directories = {
        name: {
            "path": str(path),
            "exists": path.is_dir(),
            "readable": path.is_dir() and os.access(path, os.R_OK),
            "writable": path.is_dir() and os.access(path, os.W_OK),
        }
        for name, path in directory_values.items()
    }
    required_config_keys = {
        "raw_fasta_dir",
        "output_dir",
        "mafft_command",
        "trim_command",
        "iqtree_command",
        "mrbayes_command",
    }
    config_issues = [
        f"Missing or empty configuration value: {key}"
        for key in sorted(required_config_keys)
        if not str(config.get(key, "")).strip()
    ]
    try:
        resolve_context_path(config.get("raw_fasta_dir", ""), SCRIPT_DIR)
        resolve_context_path(config.get("output_dir", ""), SCRIPT_DIR)
    except ValueError as error:
        config_issues.append(str(error))
    python_compatible = sys.version_info >= (3, 9)
    directory_ok = all(
        bool(value["exists"] and value["readable"] and value["writable"])
        for value in directories.values()
    )
    tools_ok = all(bool(value["available"]) for value in external_tools.values())
    status = "pass" if python_compatible and directory_ok and tools_ok and not config_issues else "fail"
    result: dict[str, object] = {
        "schema_version": 1,
        "checked_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "status": status,
        "python": {
            "executable": sys.executable,
            "version": platform.python_version(),
            "compatible": python_compatible,
            "biopython": make_manifest_document(config)["software_versions"]["biopython"],
        },
        "external_tools": external_tools,
        "directories": directories,
        "config": config,
        "config_issues": config_issues,
        "environment_modified": False,
    }
    return result


def update_last_action(
    step_name: str,
    status: str,
    action: str,
    input_files: object | Iterable[object] | None = None,
    output_files: object | Iterable[object] | None = None,
    notes: object | Iterable[object] | None = None,
    next_suggestion: object | Iterable[object] | None = None,
) -> dict[str, object]:
    """Record the previous menu action and write logs/last_action.txt."""
    global last_action_summary
    last_action_summary = {
        "step_name": step_name,
        "status": status,
        "action": action,
        "input_files": summary_list(input_files),
        "output_files": summary_list(output_files),
        "notes": summary_list(notes),
        "next_suggestion": summary_list(next_suggestion),
    }
    LOG_DIR.mkdir(exist_ok=True)
    write_text(LAST_ACTION_FILE, format_last_action_summary(last_action_summary))
    log_event(
        f"Last action updated: step={step_name}; status={status}; "
        f"action={action}; last_action_file={LAST_ACTION_FILE}"
    )
    record_execution_status(step_name, status, summary_list(notes))
    record_manifest_files(input_files=input_files, output_files=output_files)
    return last_action_summary


def print_last_action() -> None:
    """Print the most recent action summary above the main menu."""
    print("\n" + format_last_action_summary(last_action_summary).rstrip())


def strip_surrounding_quotes(text: str) -> str:
    """Remove one or more matching quote pairs around a user-entered path."""
    cleaned = text.strip()
    while len(cleaned) >= 2 and cleaned[0] == cleaned[-1] and cleaned[0] in {"'", '"'}:
        cleaned = cleaned[1:-1].strip()
    return cleaned


def current_platform_kind() -> Literal["windows", "wsl", "posix"]:
    """Classify the current path environment without treating macOS as WSL."""
    if os.name == "nt":
        return "windows"
    release = platform.release().lower()
    if sys.platform.startswith("linux") and (
        "microsoft" in release or os.environ.get("WSL_DISTRO_NAME")
    ):
        return "wsl"
    return "posix"


def normalize_platform_path_text(
    raw_path: str,
    platform_kind: Literal["windows", "wsl", "posix"] | None = None,
) -> str:
    """Normalize a path only when the source style is valid for the target platform."""
    cleaned = strip_surrounding_quotes(raw_path)
    platform_kind = platform_kind or current_platform_kind()
    wsl_match = WSL_MOUNT_PATH_RE.match(cleaned)
    if platform_kind == "windows" and wsl_match:
        drive = wsl_match.group(1).upper()
        remainder = (wsl_match.group(2) or "").replace("/", "\\")
        return f"{drive}:\\" + remainder if remainder else f"{drive}:\\"

    windows_match = WINDOWS_ABSOLUTE_PATH_RE.match(cleaned)
    if platform_kind == "wsl" and windows_match:
        drive = windows_match.group(1).lower()
        remainder = windows_match.group(2).replace("\\", "/")
        return f"/mnt/{drive}/{remainder}"
    if platform_kind == "posix" and windows_match:
        raise ValueError(
            f"Windows path is not valid on this macOS/Linux environment: {cleaned}"
        )

    return cleaned


def resolve_context_path(raw_path: str | Path, anchor: str | Path) -> Path:
    """Resolve a configured path from an explicit anchor, never from cwd."""
    if isinstance(raw_path, Path):
        path = raw_path.expanduser()
    else:
        path = Path(normalize_platform_path_text(raw_path)).expanduser()
    if not path.is_absolute():
        path = Path(anchor).expanduser().resolve() / path
    return path.resolve()


def resolve_input_path(raw_path: str, base_dir: str | Path | None = None) -> Path:
    """Resolve a user-entered path relative to the project directory."""
    base_dir = active_base_dir(base_dir)
    path = Path(normalize_platform_path_text(raw_path)).expanduser()
    if not path.is_absolute():
        path = base_dir / path
    return path.resolve()


def split_command_text(command_text: str) -> list[str]:
    """Split a user-entered executable path or command into subprocess tokens."""
    raw_text = command_text.strip()
    cleaned = strip_surrounding_quotes(raw_text)
    if not cleaned:
        return []
    normalized = normalize_platform_path_text(cleaned)
    candidate_path = Path(normalized).expanduser()
    if candidate_path.is_file():
        return [str(candidate_path)]

    try:
        parts = shlex.split(raw_text)
    except ValueError:
        parts = []
    if len(parts) > 1:
        parts[0] = normalize_platform_path_text(parts[0])
        return parts
    if len(parts) == 1 and parts[0] != raw_text:
        normalized_part = normalize_platform_path_text(parts[0])
        part_path = Path(normalized_part).expanduser()
        return [str(part_path)] if part_path.is_file() else [normalized_part]

    looks_like_path = (
        candidate_path.is_absolute()
        or "/" in cleaned
        or "\\" in cleaned
        or WINDOWS_ABSOLUTE_PATH_RE.match(cleaned) is not None
    )
    if looks_like_path:
        return [str(candidate_path)]
    return [cleaned]


def command_is_available(command_text: str) -> bool:
    """Return whether the first token of a configured external command is available."""
    parts = split_command_text(command_text)
    if not parts:
        return False
    executable = parts[0]
    executable_path = Path(executable).expanduser()
    if executable_path.is_absolute() or "/" in executable or "\\" in executable:
        return executable_path.is_file()
    return shutil.which(executable) is not None


def detect_default_iqtree_command() -> str:
    """Return a detected IQ-TREE command name, falling back to iqtree2 for display."""
    for executable in ("iqtree3", "iqtree2", "iqtree"):
        if shutil.which(executable):
            return executable
    return "iqtree2"


def default_phylo_config(base_dir: Path = SCRIPT_DIR) -> dict[str, str]:
    """Return default path/tool configuration for the interactive workflow."""
    base_dir = Path(base_dir)
    return {
        "raw_fasta_dir": str(base_dir / "00_raw"),
        "output_dir": str(base_dir),
        "mafft_command": "mafft",
        "trim_command": "clipkit",
        "iqtree_command": detect_default_iqtree_command(),
        "mrbayes_command": "mb",
    }


def load_phylo_config(base_dir: Path = SCRIPT_DIR) -> dict[str, str]:
    """Load user configuration, never configuration beside installed code."""
    config = default_phylo_config(base_dir)
    try:
        raw_config = user_configuration.load_config()
    except user_configuration.ConfigurationError:
        return config
    if isinstance(raw_config, dict):
        for key in config:
            value = raw_config.get(key)
            if value is not None and str(value).strip():
                config[key] = str(value).strip()
    return config


def write_phylo_config(config: dict[str, str], base_dir: Path = SCRIPT_DIR) -> Path:
    """Write legacy-compatible values to the user ARKHE configuration."""
    try:
        document = user_configuration.load_config()
    except user_configuration.ConfigurationError:
        document = {"schema_version": 1, "tools": {}}
    document.update(config)
    return user_configuration.save_config(document)


def get_configured_tool_command(tool_key: str, default_command: str, base_dir: Path = SCRIPT_DIR) -> str:
    """Return a configured external tool command, or a conservative default."""
    tool_names = {
        "mafft_command": "mafft",
        "trim_command": "clipkit",
        "iqtree_command": "iqtree",
        "mrbayes_command": "mrbayes",
    }
    tool_name = tool_names.get(tool_key)
    if tool_name:
        try:
            resolved = user_configuration.resolve_tool(tool_name)
        except user_configuration.ConfigurationError:
            resolved = None
        if resolved is not None:
            return str(resolved)
    return default_command


def format_config_path_status(path_text: str, expect_dir: bool = False, base_dir: Path = SCRIPT_DIR) -> str:
    """Format path existence for the configuration confirmation screen."""
    try:
        path = resolve_context_path(path_text, base_dir)
    except ValueError:
        return translate("Unavailable on this platform")
    if expect_dir:
        return translate("Present") if path.is_dir() else translate("Missing")
    return translate("Present") if path.exists() else translate("Missing")


def format_command_status(command_text: str) -> str:
    """Format external command availability for the configuration screen."""
    return translate("Available") if command_is_available(command_text) else translate("Not detected")


def print_phylo_config(config: dict[str, str], base_dir: Path | None = None) -> None:
    """Show the current saved path/tool configuration before the main menu."""
    base_dir = active_base_dir(base_dir)
    print(translate("\nCurrent paths and external tools"))
    print(translate("1. Raw FASTA directory: {} [{}]").format(config['raw_fasta_dir'], format_config_path_status(config['raw_fasta_dir'], True)))
    print(translate("2. Output directory/project root: {} [{}]").format(config['output_dir'], format_config_path_status(config['output_dir'], True)))
    print(translate("3. MAFFT path or command: {} [{}]").format(config['mafft_command'], format_command_status(config['mafft_command'])))
    print(translate("4. Trimming tool path or command: {} [{}]").format(config['trim_command'], format_command_status(config['trim_command'])))
    print(translate("5. IQ-TREE path or command: {} [{}]").format(config['iqtree_command'], format_command_status(config['iqtree_command'])))
    print(translate("6. MrBayes path or command: {} [{}]").format(config['mrbayes_command'], format_command_status(config['mrbayes_command'])))
    print(translate("Other project settings:"))
    print(f"- project_state.json: {Path(base_dir) / PROJECT_STATE_FILE.name}")
    print(translate("- Logs directory: {}").format(Path(base_dir) / 'logs'))
    print(translate("- Concatenation output: {}").format(Path(base_dir) / '06_concat'))
    print(translate("- IQ-TREE output: {}").format(Path(base_dir) / '07_iqtree'))
    print(translate("- MrBayes output: {}").format(Path(base_dir) / '08_mrbayes'))


def prompt_config_directory(
    label: str,
    current_value: str,
    base_dir: Path | None = None,
    allow_create: bool = False,
) -> str:
    """Prompt for a directory path and optionally create it."""
    base_dir = active_base_dir(base_dir)
    while True:
        raw_answer = input(f"{label} [{current_value}]: ").strip()
        candidate_text = strip_surrounding_quotes(raw_answer) or current_value
        if not candidate_text:
            print(translate("Enter a nonempty path."))
            continue
        candidate_path = resolve_input_path(candidate_text, base_dir)
        if candidate_path.is_dir():
            return str(candidate_path)
        if candidate_path.exists() and not candidate_path.is_dir():
            print(translate("This path is not a directory: {}").format(candidate_path))
            continue
        print(translate("Directory missing: {}").format(candidate_path))
        if allow_create and ask_yes_no(translate("Create this output directory?"), default=True):
            try:
                user_configuration.validate_user_write_root(
                    candidate_path,
                    purpose="ARKHE output directory",
                )
            except user_configuration.ConfigurationError as error:
                print(error)
                continue
            candidate_path.mkdir(parents=True, exist_ok=True)
            print(translate("Created: {}").format(candidate_path))
            return str(candidate_path)
        print(translate("Try again or press Enter to keep the current value."))


def prompt_config_command(label: str, current_value: str) -> str:
    """Prompt for an external tool path/command without requiring it to be installed."""
    while True:
        raw_answer = input(f"{label} [{current_value}]: ").strip()
        candidate = strip_surrounding_quotes(raw_answer) or current_value
        if not candidate:
            print(translate("Enter a nonempty command."))
            continue
        if command_is_available(candidate):
            return candidate
        print(translate("Command or path not found: {}").format(candidate))
        print(translate("You can keep the command and install the tool later. ARKHE checks it again before use."))
        if ask_yes_no(translate("Save this command anyway?"), default=True):
            return candidate


def update_single_phylo_config_value(config: dict[str, str], base_dir: Path | None = None) -> dict[str, str]:
    """Let the user update one saved path/tool setting."""
    base_dir = active_base_dir(base_dir)
    editable = {
        "1": ("raw_fasta_dir", translate("Raw FASTA directory"), "dir"),
        "2": ("output_dir", translate("Output directory/project root"), "output_dir"),
        "3": ("mafft_command", translate("MAFFT path or command"), "command"),
        "4": ("trim_command", translate("Trimming tool path or command"), "command"),
        "5": ("iqtree_command", translate("IQ-TREE path or command"), "command"),
        "6": ("mrbayes_command", translate("MrBayes path or command"), "command"),
    }
    print(translate("\nChoose a path or command to edit"))
    for number, (_key, label, _kind) in editable.items():
        print(f"{number}. {label}")
    print(translate("B. Back to confirmation"))
    while True:
        answer = input(translate("Enter number: ")).strip().lower()
        if answer in {"b", "back", ""}:
            return config
        item = editable.get(answer)
        if item is None:
            print(translate("Enter 1-6 or B to return."))
            continue
        key, label, kind = item
        if kind == "command":
            config[key] = prompt_config_command(label, config[key])
        else:
            config[key] = prompt_config_directory(label, config[key], base_dir, allow_create=(kind == "output_dir"))
        write_phylo_config(config, base_dir)
        print(translate("Configuration saved."))
        return config


def refill_all_phylo_config_values(config: dict[str, str], base_dir: Path | None = None) -> dict[str, str]:
    """Ask for all saved paths/tool commands again."""
    base_dir = active_base_dir(base_dir)
    print(translate("\nReconfigure all paths and commands. Press Enter to keep each current value."))
    config["raw_fasta_dir"] = prompt_config_directory(translate("Raw FASTA directory"), config["raw_fasta_dir"], base_dir)
    config["output_dir"] = prompt_config_directory(translate("Output directory/project root"), config["output_dir"], base_dir, allow_create=True)
    config["mafft_command"] = prompt_config_command(translate("MAFFT path or command"), config["mafft_command"])
    config["trim_command"] = prompt_config_command(translate("Trimming tool path or command"), config["trim_command"])
    config["iqtree_command"] = prompt_config_command(translate("IQ-TREE path or command"), config["iqtree_command"])
    config["mrbayes_command"] = prompt_config_command(translate("MrBayes path or command"), config["mrbayes_command"])
    write_phylo_config(config, base_dir)
    print(translate("All settings saved."))
    return config


def update_phylo_config_dialog(config: dict[str, str], base_dir: Path | None = None) -> dict[str, str]:
    """Enter the path update dialog instead of quitting on a no answer."""
    base_dir = active_base_dir(base_dir)
    while True:
        print(translate("\nUpdate paths and commands"))
        print(translate("1. Edit one path or command"))
        print(translate("2. Reconfigure all paths and commands"))
        print(translate("B. Back to configuration review"))
        answer = input(translate("Select [1/2/B]: ")).strip().lower()
        if answer in {"1", "single"}:
            return update_single_phylo_config_value(config, base_dir)
        if answer in {"2", "all"}:
            return refill_all_phylo_config_values(config, base_dir)
        if answer in {"", "b", "back"}:
            return config
        print(translate("Enter 1, 2 or B."))


def confirm_or_update_phylo_config(base_dir: Path | None = None) -> dict[str, str]:
    """Confirm saved paths before the menu; n opens an update loop, q exits."""
    base_dir = active_base_dir(base_dir)
    config = load_phylo_config(base_dir)
    write_phylo_config(config, base_dir)
    while True:
        print_phylo_config(config, base_dir)
        print(translate("\nConfirm these settings and continue?"))
        print(translate("y = confirm and continue"))
        print(translate("n = edit paths"))
        print(translate("q = quit"))
        answer = input(translate("Select [y/n/q]: ")).strip().lower()
        if answer in {"", "y", "yes"}:
            return config
        if answer in {"n", "no"}:
            config = update_phylo_config_dialog(config, base_dir)
            write_phylo_config(config, base_dir)
            continue
        if answer in {"q", "quit", "exit"}:
            print(translate("Exited ARKHE."))
            raise SystemExit(0)
        print(translate("Enter y, n or q."))


def is_fasta_candidate(path: Path) -> bool:
    """Return True when a path is one of the supported FASTA filename types."""
    return path.is_file() and path.suffix.lower() in FASTA_EXTENSIONS


def path_is_relative_to(path: Path, directory: Path) -> bool:
    """Return whether path is inside directory without requiring Python 3.9 callers to care."""
    try:
        path.resolve().relative_to(directory.resolve())
    except (OSError, ValueError):
        return False
    return True


def display_candidate_path(path: Path, base_dir: Path | None = None) -> str:
    """Display project-local paths compactly while preserving absolute external paths."""
    base_dir = active_base_dir(base_dir)
    try:
        return path.resolve().relative_to(Path(base_dir).resolve()).as_posix()
    except (OSError, ValueError):
        return str(path)


def fasta_candidate_sort_key(path: Path, base_dir: Path | None = None) -> tuple[int, int, str]:
    """Sort FASTA candidates by preferred project directories, then name."""
    base_dir = active_base_dir(base_dir)
    resolved = path.resolve()
    input_dir = get_project_context().input_dir
    if path_is_relative_to(resolved, input_dir):
        try:
            depth = len(resolved.relative_to(input_dir.resolve()).parts)
        except ValueError:
            depth = 999
        return (0, depth, display_candidate_path(path, base_dir).lower())
    for index, directory_name in enumerate(PREFERRED_FASTA_INPUT_DIRS):
        directory = Path(base_dir) / directory_name
        if path_is_relative_to(resolved, directory):
            try:
                depth = len(resolved.relative_to(directory.resolve()).parts)
            except ValueError:
                depth = 999
            return (index + 1, depth, display_candidate_path(path, base_dir).lower())
    return (len(PREFERRED_FASTA_INPUT_DIRS) + 1, 999, display_candidate_path(path, base_dir).lower())


def deduplicate_paths(paths: Iterable[Path]) -> list[Path]:
    """Return paths in first-seen order, removing duplicates by resolved path."""
    seen: set[str] = set()
    unique_paths: list[Path] = []
    for path in paths:
        try:
            key = str(path.resolve()).lower()
        except OSError:
            key = str(path).lower()
        if key in seen:
            continue
        seen.add(key)
        unique_paths.append(path)
    return unique_paths


def collect_fasta_candidates(search_root: Path | None = None, base_dir: Path | None = None) -> list[Path]:
    """Find supported FASTA files, preferring standard project input directories."""
    base_dir = active_base_dir(base_dir)
    roots = (
        [search_root]
        if search_root is not None
        else [
            get_project_context().input_dir,
            *(Path(base_dir) / name for name in PREFERRED_FASTA_INPUT_DIRS),
        ]
    )
    candidates: list[Path] = []
    for root in roots:
        if root.is_file():
            if is_fasta_candidate(root):
                candidates.append(root)
            continue
        if not root.is_dir():
            continue
        candidates.extend(path for path in root.rglob("*") if is_fasta_candidate(path))
    return sorted(deduplicate_paths(candidates), key=lambda path: fasta_candidate_sort_key(path, base_dir))


def user_input_is_filename_only(text: str) -> bool:
    """Return True for bare filenames without directory separators."""
    cleaned = strip_surrounding_quotes(text)
    return bool(cleaned) and "/" not in cleaned and "\\" not in cleaned and Path(cleaned).name == cleaned


def find_fasta_candidates_by_filename(filename: str, base_dir: Path | None = None) -> list[Path]:
    """Find candidate FASTA files in preferred directories by exact filename or stem."""
    base_dir = active_base_dir(base_dir)
    cleaned = strip_surrounding_quotes(filename).lower()
    candidates = collect_fasta_candidates(base_dir=base_dir)
    exact_matches = [path for path in candidates if path.name.lower() == cleaned]
    if exact_matches:
        return exact_matches
    if not Path(cleaned).suffix:
        return [path for path in candidates if path.stem.lower() == cleaned]
    return []


def parse_fasta_path_request(raw_text: str) -> tuple[str, str]:
    """Classify a FASTA prompt response as path, list command, or mistaken cd command."""
    cleaned = strip_surrounding_quotes(raw_text)
    list_match = re.match(r"^(?:ls|dir)\b(?:\s+(.*))?$", cleaned, flags=re.IGNORECASE)
    if list_match:
        return ("list", strip_surrounding_quotes(list_match.group(1) or ""))

    cd_match = re.match(r"^(?:cd|chdir)\b(?:\s+/d)?(?:\s+(.*))?$", cleaned, flags=re.IGNORECASE)
    if cd_match:
        return ("cd", strip_surrounding_quotes(cd_match.group(1) or ""))

    return ("path", cleaned)


def resolve_fasta_path_request(raw_text: str, base_dir: Path | None = None) -> tuple[Path | None, list[Path], str]:
    """Resolve one FASTA prompt response or return candidates to show the user."""
    base_dir = active_base_dir(base_dir)
    request_kind, request_value = parse_fasta_path_request(raw_text)

    if request_kind == "list":
        if request_value:
            list_target = resolve_input_path(request_value, base_dir)
            if list_target.is_file() and is_fasta_candidate(list_target):
                return (list_target, [], "")
            if list_target.is_dir():
                return (None, collect_fasta_candidates(list_target, base_dir), f"FASTA files in {list_target}:")
            return (None, collect_fasta_candidates(base_dir=base_dir), f"Path not found for ls: {list_target}")
        return (None, collect_fasta_candidates(base_dir=base_dir), "Candidate FASTA files:")

    if request_kind == "cd" and not request_value:
        return (None, collect_fasta_candidates(base_dir=base_dir), "No folder was provided after cd. Candidate FASTA files:")

    candidate_text = request_value
    candidate_path = resolve_input_path(candidate_text, base_dir)
    if candidate_path.is_file():
        return (candidate_path, [], "")

    if candidate_path.is_dir():
        return (None, collect_fasta_candidates(candidate_path, base_dir), f"FASTA files in {candidate_path}:")

    if user_input_is_filename_only(candidate_text):
        matches = find_fasta_candidates_by_filename(candidate_text, base_dir)
        if len(matches) == 1:
            return (matches[0], [], "")
        if matches:
            return (None, matches, f"Multiple FASTA files match '{candidate_text}':")

    if request_kind == "cd":
        return (
            None,
            collect_fasta_candidates(base_dir=base_dir),
            f"Folder from cd command was not found: {candidate_path}",
        )

    return (None, collect_fasta_candidates(base_dir=base_dir), f"Path not found: {candidate_path}")


def print_fasta_candidates(candidates: list[Path], base_dir: Path | None = None) -> None:
    """Print numbered FASTA candidates for interactive reselection."""
    base_dir = active_base_dir(base_dir)
    if not candidates:
        print("No .fasta/.fas/.fa files were found in the preferred FASTA folders.")
        print("Preferred folders: " + ", ".join(PREFERRED_FASTA_INPUT_DIRS))
        return
    for index, path in enumerate(candidates, start=1):
        print(f"{index}. {display_candidate_path(path, base_dir)}")


def normalize_expected_suffixes(expected_suffix: str | Iterable[str] | None) -> tuple[str, ...]:
    """Normalize expected suffix input into lower-case suffix strings."""
    if expected_suffix is None:
        return ()
    if isinstance(expected_suffix, str):
        suffixes = (expected_suffix,)
    else:
        suffixes = tuple(expected_suffix)
    return tuple(suffix.lower() for suffix in suffixes if suffix)


def path_matches_expected_suffix(path: Path, expected_suffix: str | Iterable[str] | None) -> bool:
    """Return True when a path matches the required suffix, including multi-part suffixes."""
    suffixes = normalize_expected_suffixes(expected_suffix)
    if not suffixes:
        return True
    path_text = str(path).lower()
    return any(path_text.endswith(suffix) for suffix in suffixes)


def format_expected_suffixes(expected_suffix: str | Iterable[str] | None) -> str:
    """Format expected suffixes for prompts."""
    suffixes = normalize_expected_suffixes(expected_suffix)
    if not suffixes:
        return "any file"
    return ", ".join(suffixes)


def collect_candidate_files_for_path(
    attempted_path: Path,
    expected_suffix: str | Iterable[str] | None = None,
    search_dirs: Iterable[Path] | None = None,
) -> tuple[list[Path], list[Path]]:
    """Collect files from useful directories, prioritizing expected suffix matches."""
    directories: list[Path] = []
    parent = attempted_path.parent
    if parent and str(parent) != ".":
        directories.append(parent)
    if search_dirs is not None:
        directories.extend(search_dirs)

    unique_dirs: list[Path] = []
    seen_dirs: set[str] = set()
    for directory in directories:
        try:
            key = str(Path(directory).resolve()).lower()
        except OSError:
            key = str(directory).lower()
        if key in seen_dirs:
            continue
        seen_dirs.add(key)
        unique_dirs.append(Path(directory))

    matching_files: list[Path] = []
    fallback_files: list[Path] = []
    for directory in unique_dirs:
        if not directory.is_dir():
            continue
        files = sorted([path for path in directory.iterdir() if path.is_file()], key=lambda path: path.name.lower())
        matching_files.extend(path for path in files if path_matches_expected_suffix(path, expected_suffix))
        fallback_files.extend(files)

    return deduplicate_paths(matching_files), deduplicate_paths(fallback_files)


def print_path_candidates(candidates: list[Path], base_dir: Path | None = None) -> None:
    """Print numbered path candidates."""
    base_dir = active_base_dir(base_dir)
    if not candidates:
        print("No candidate files were found.")
        return
    for index, path in enumerate(candidates, start=1):
        print(f"{index}. {display_candidate_path(path, base_dir)}")


def prompt_path_recovery_action(
    attempted_path: Path,
    expected_suffix: str | Iterable[str] | None = None,
    search_dirs: Iterable[Path] | None = None,
    base_dir: Path | None = None,
    allow_quit: bool = True,
) -> tuple[str, list[Path]]:
    """Ask how to recover from a missing or invalid path."""
    base_dir = active_base_dir(base_dir)
    print("\nWhat do you want to do?")
    print("A. re-enter path")
    print("B. show files in parent directory")
    print("C. return to previous menu")
    print("Q. quit program")
    while True:
        answer = input("Select option [A/B/C/Q]: ").strip().lower()
        if answer in {"", "a", "re-enter", "reenter"}:
            return "reenter", []
        if answer in {"b", "show", "list"}:
            matching_files, fallback_files = collect_candidate_files_for_path(attempted_path, expected_suffix, search_dirs)
            if matching_files:
                print(f"\nCandidate files matching {format_expected_suffixes(expected_suffix)}:")
                print_path_candidates(matching_files, base_dir)
                return "candidates", matching_files
            if fallback_files:
                print(f"\nNo files matching {format_expected_suffixes(expected_suffix)} were found.")
                print("Files in available parent/search directories:")
                print_path_candidates(fallback_files, base_dir)
                return "candidates", fallback_files
            print("Parent directory not found or no files are available.")
            return "reenter", []
        if answer in {"c", "back", "return"}:
            log_event("Path prompt cancelled by user; returning to previous menu")
            raise PathPromptCancelled("Returned to previous menu.")
        if answer in {"q", "quit", "exit"}:
            if allow_quit:
                print("Exiting ARKHE.")
                log_event("User quit from path prompt")
                raise SystemExit(0)
            log_event("Path prompt quit requested; returning to previous menu because quit is disabled")
            raise PathPromptCancelled("Returned to previous menu.")
        print("Please enter A, B, C, or Q.")


def prompt_existing_path(
    prompt_text: str,
    default_path: Path | str | None = None,
    expected_suffix: str | Iterable[str] | None = None,
    allow_quit: bool = True,
    base_dir: Path | None = None,
    search_dirs: Iterable[Path] | None = None,
) -> Path:
    """Prompt for an existing file path with retry, listing, back, and quit options."""
    base_dir = active_base_dir(base_dir)
    candidates: list[Path] = []
    current_prompt = prompt_text
    had_failed_attempt = False
    while True:
        suffix = f" [{default_path}]" if default_path is not None else ""
        raw_answer = input(f"{current_prompt}{suffix}: ").strip()
        cleaned_answer = strip_surrounding_quotes(raw_answer)

        if candidates and cleaned_answer.isdecimal():
            selected_index = int(cleaned_answer)
            if 1 <= selected_index <= len(candidates):
                selected_path = candidates[selected_index - 1]
                if path_matches_expected_suffix(selected_path, expected_suffix):
                    log_event(f"Updated path after retry: {selected_path}")
                    return selected_path
                print(f"Path does not match expected suffix ({format_expected_suffixes(expected_suffix)}): {selected_path}")
                continue
            print(f"Please enter a number from 1 to {len(candidates)}, or enter another path.")
            continue

        if cleaned_answer.lower() in {"b", "back"}:
            log_event("Path prompt returned to previous menu via back command")
            raise PathPromptCancelled("Returned to previous menu.")
        if cleaned_answer.lower() in {"q", "quit", "exit"}:
            if allow_quit:
                print("Exiting ARKHE.")
                log_event("User quit from path prompt")
                raise SystemExit(0)
            raise PathPromptCancelled("Returned to previous menu.")

        if not cleaned_answer:
            if default_path is None:
                print("Please enter a file path.")
                continue
            candidate_path = resolve_input_path(str(default_path), base_dir)
        else:
            candidate_path = resolve_input_path(cleaned_answer, base_dir)

        if candidate_path.is_file():
            if path_matches_expected_suffix(candidate_path, expected_suffix):
                if had_failed_attempt:
                    log_event(f"Updated path after retry: {candidate_path}")
                return candidate_path
            print(f"Path does not match expected suffix ({format_expected_suffixes(expected_suffix)}): {candidate_path}")
            log_event(f"Attempted path with unexpected suffix: {candidate_path}")
            had_failed_attempt = True
            action, new_candidates = prompt_path_recovery_action(
                candidate_path,
                expected_suffix,
                search_dirs,
                base_dir,
                allow_quit,
            )
            candidates = new_candidates if action == "candidates" else []
            current_prompt = "Select file by number or enter another path" if candidates else prompt_text
            continue

        if candidate_path.is_dir():
            print(translate("Enter a file path instead of a directory."))
            log_event(f"Attempted directory path where file was required: {candidate_path}")
            had_failed_attempt = True
            action, new_candidates = prompt_path_recovery_action(
                candidate_path,
                expected_suffix,
                [candidate_path, *(search_dirs or [])],
                base_dir,
                allow_quit,
            )
            candidates = new_candidates if action == "candidates" else []
            current_prompt = "Select file by number or enter another path" if candidates else prompt_text
            continue

        print("\nFile not found:")
        print(candidate_path)
        log_event(f"Attempted path not found: {candidate_path}")
        had_failed_attempt = True
        action, new_candidates = prompt_path_recovery_action(
            candidate_path,
            expected_suffix,
            search_dirs,
            base_dir,
            allow_quit,
        )
        candidates = new_candidates if action == "candidates" else []
        current_prompt = "Select file by number or enter another path" if candidates else prompt_text


def prompt_fasta_path(prompt: str = "Input FASTA path: ", base_dir: Path | None = None) -> Path:
    """Ask for a FASTA path, supporting ls, cd, folders, quotes, and filename lookup."""
    base_dir = active_base_dir(base_dir)
    candidates: list[Path] = []
    current_prompt = prompt
    while True:
        raw_answer = input(current_prompt).strip()
        cleaned_answer = strip_surrounding_quotes(raw_answer)
        if cleaned_answer.lower() in {"b", "back"}:
            log_event("FASTA path prompt returned to previous menu via back command")
            raise PathPromptCancelled("Returned to previous menu.")
        if cleaned_answer.lower() in {"q", "quit", "exit"}:
            print("Exiting ARKHE.")
            log_event("User quit from FASTA path prompt")
            raise SystemExit(0)
        if not raw_answer:
            print("Please enter a FASTA path, filename, folder, ls, or a candidate number.")
            continue

        if candidates and raw_answer.isdecimal():
            selected_index = int(raw_answer)
            if 1 <= selected_index <= len(candidates):
                return candidates[selected_index - 1]
            print(f"Please enter a number from 1 to {len(candidates)}, or enter another path.")
            continue

        input_path, new_candidates, message = resolve_fasta_path_request(raw_answer, base_dir)
        if input_path is not None:
            if not path_matches_expected_suffix(input_path, FASTA_EXTENSIONS):
                print(f"Path does not match expected suffix ({format_expected_suffixes(FASTA_EXTENSIONS)}): {input_path}")
                log_event(f"Attempted FASTA path with unexpected suffix: {input_path}")
                action, action_candidates = prompt_path_recovery_action(input_path, FASTA_EXTENSIONS, None, base_dir)
                candidates = action_candidates if action == "candidates" else []
                current_prompt = "Select FASTA file by number or enter another path: " if candidates else prompt
                continue
            return input_path

        if "FASTA files in" in message and "Path not found" not in message:
            print(message)
            print(translate("Enter a file path instead of a directory."))
            log_event(f"Attempted directory path where FASTA file was required: {raw_answer}")
        elif "Path not found" in message or "Folder from cd command was not found" in message:
            attempted_path = resolve_input_path(parse_fasta_path_request(raw_answer)[1] or raw_answer, base_dir)
            print("\nFile not found:")
            print(attempted_path)
            log_event(f"Attempted FASTA path not found: {raw_answer}")
            action, action_candidates = prompt_path_recovery_action(
                attempted_path,
                FASTA_EXTENSIONS,
                [Path(base_dir) / directory for directory in PREFERRED_FASTA_INPUT_DIRS],
                base_dir,
            )
            candidates = action_candidates if action == "candidates" else []
            if candidates:
                current_prompt = "Select FASTA file by number or enter another path: "
            else:
                current_prompt = prompt
            continue
        else:
            print(message)
        print_fasta_candidates(new_candidates, base_dir)
        candidates = new_candidates
        current_prompt = "Select FASTA file by number or enter another path: "


def ask_existing_fasta_path(prompt: str, base_dir: Path | None = None) -> Path:
    """Backward-compatible wrapper for the unified FASTA path prompt."""
    base_dir = active_base_dir(base_dir)
    return prompt_fasta_path(prompt, base_dir)


def get_project_state_path(base_dir: Path | None = None) -> Path:
    """Return the project_state.json path for a project directory."""
    base_dir = active_base_dir(base_dir)
    return Path(base_dir) / PROJECT_STATE_FILE.name


def path_to_state_value(path: Path | str | None, base_dir: Path | None = None) -> str:
    """Store project-local paths relative to the project directory."""
    base_dir = active_base_dir(base_dir)
    if path is None:
        return ""
    text = str(path).strip()
    if not text:
        return ""
    resolved_path = resolve_input_path(text, base_dir)
    try:
        return resolved_path.resolve().relative_to(Path(base_dir).resolve()).as_posix()
    except (OSError, ValueError):
        return str(resolved_path)


def state_value_to_path(value: str | Path | None, base_dir: Path | None = None) -> Path | None:
    """Resolve a path stored in project_state.json."""
    base_dir = active_base_dir(base_dir)
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    return resolve_input_path(text, base_dir)


def default_gene_path_values(gene_name: str, base_dir: Path | None = None) -> dict[str, str]:
    """Return the conventional project paths for a gene."""
    base_dir = active_base_dir(base_dir)
    safe_name = safe_filename_component(gene_name)
    return {
        "cleaned_fasta": path_to_state_value(Path(base_dir) / "01_cleaned" / f"{safe_name}_clean.fasta", base_dir),
        "mafft_fasta": path_to_state_value(Path(base_dir) / "02_mafft" / f"{safe_name}_mafft.fasta", base_dir),
        "codon_aligned_fasta": "",
        "trimmed_fasta": path_to_state_value(Path(base_dir) / "03_clipkit" / f"{safe_name}_trimmed.fasta", base_dir),
        "coi123_fasta": "",
        "coi12_fasta": "",
        "coi3_fasta": "",
        "codon_map_file": "",
        "clipkit_log": "",
    }


def project_gene_to_dict(gene: ProjectGene, base_dir: Path | None = None) -> dict[str, object]:
    """Convert a ProjectGene to the JSON schema."""
    base_dir = active_base_dir(base_dir)
    defaults = default_gene_path_values(gene.gene_name, base_dir)
    current_status = gene.current_status if gene.current_status in GENE_STATUS_CHOICES else "raw"
    return {
        "gene_name": gene.gene_name,
        "marker_type": gene.marker_type or infer_marker_type(gene.gene_name),
        "original_fasta": path_to_state_value(gene.original_fasta, base_dir),
        "cleaned_fasta": path_to_state_value(gene.cleaned_fasta or defaults["cleaned_fasta"], base_dir),
        "mafft_fasta": path_to_state_value(gene.mafft_fasta or defaults["mafft_fasta"], base_dir),
        "codon_aligned_fasta": path_to_state_value(gene.codon_aligned_fasta or defaults["codon_aligned_fasta"], base_dir),
        "trimmed_fasta": path_to_state_value(gene.trimmed_fasta or defaults["trimmed_fasta"], base_dir),
        "coi123_fasta": path_to_state_value(gene.coi123_fasta or defaults["coi123_fasta"], base_dir),
        "coi12_fasta": path_to_state_value(gene.coi12_fasta or defaults["coi12_fasta"], base_dir),
        "coi3_fasta": path_to_state_value(gene.coi3_fasta or defaults["coi3_fasta"], base_dir),
        "codon_map_file": path_to_state_value(gene.codon_map_file or defaults["codon_map_file"], base_dir),
        "clipkit_log": path_to_state_value(gene.clipkit_log or defaults["clipkit_log"], base_dir),
        "reading_frame": gene.reading_frame if gene.reading_frame in {1, 2, 3} else "",
        "genetic_code": gene.genetic_code if gene.genetic_code in SUPPORTED_GENETIC_CODES else "",
        "codon_phase_guaranteed": bool(gene.codon_phase_guaranteed),
        "current_status": current_status,
    }


def project_gene_from_dict(raw_gene: dict[str, object], base_dir: Path | None = None) -> ProjectGene:
    """Build a ProjectGene from a JSON object, filling missing conventional paths."""
    base_dir = active_base_dir(base_dir)
    gene_name = str(raw_gene.get("gene_name") or "").strip()
    defaults = default_gene_path_values(gene_name or "gene", base_dir)
    current_status = str(raw_gene.get("current_status") or "raw").strip()
    if current_status not in GENE_STATUS_CHOICES:
        current_status = "raw"
    marker_type = str(raw_gene.get("marker_type") or infer_marker_type(gene_name)).strip()
    reading_frame_raw = raw_gene.get("reading_frame")
    genetic_code_raw = raw_gene.get("genetic_code")
    try:
        reading_frame = int(reading_frame_raw) if reading_frame_raw not in {None, ""} else None
    except (TypeError, ValueError):
        reading_frame = None
    if reading_frame not in {1, 2, 3}:
        reading_frame = None
    try:
        genetic_code = int(genetic_code_raw) if genetic_code_raw not in {None, ""} else None
    except (TypeError, ValueError):
        genetic_code = None
    if genetic_code not in SUPPORTED_GENETIC_CODES:
        genetic_code = None
    phase_value = raw_gene.get("codon_phase_guaranteed", False)
    if isinstance(phase_value, str):
        codon_phase_guaranteed = phase_value.strip().lower() in {"1", "true", "yes"}
    else:
        codon_phase_guaranteed = bool(phase_value)
    return ProjectGene(
        gene_name=gene_name,
        marker_type=marker_type,
        original_fasta=str(raw_gene.get("original_fasta") or ""),
        cleaned_fasta=str(raw_gene.get("cleaned_fasta") or defaults["cleaned_fasta"]),
        mafft_fasta=str(raw_gene.get("mafft_fasta") or defaults["mafft_fasta"]),
        codon_aligned_fasta=str(raw_gene.get("codon_aligned_fasta") or ""),
        trimmed_fasta=str(raw_gene.get("trimmed_fasta") or defaults["trimmed_fasta"]),
        coi123_fasta=str(raw_gene.get("coi123_fasta") or ""),
        coi12_fasta=str(raw_gene.get("coi12_fasta") or ""),
        coi3_fasta=str(raw_gene.get("coi3_fasta") or ""),
        codon_map_file=str(raw_gene.get("codon_map_file") or ""),
        clipkit_log=str(raw_gene.get("clipkit_log") or ""),
        reading_frame=reading_frame,
        genetic_code=genetic_code,
        codon_phase_guaranteed=codon_phase_guaranteed,
        current_status=current_status,
    )


def normalize_project_state(raw_state: dict[str, object] | None, base_dir: Path | None = None) -> dict[str, object]:
    """Return a project_state object with all required top-level keys."""
    base_dir = active_base_dir(base_dir)
    raw_state = raw_state or {}
    genes: list[dict[str, object]] = []
    for raw_gene in raw_state.get("genes", []):
        if not isinstance(raw_gene, dict):
            continue
        gene = project_gene_from_dict(raw_gene, base_dir)
        if not gene.gene_name:
            continue
        genes.append(project_gene_to_dict(gene, base_dir))
    return {
        "project_dir": str(Path(base_dir).resolve()),
        "gene_count": len(genes),
        "genes": genes,
        "outgroup": str(raw_state.get("outgroup") or ""),
        "last_completed_step": str(raw_state.get("last_completed_step") or ""),
    }


def load_project_state(base_dir: Path | None = None) -> dict[str, object] | None:
    """Read project_state.json, returning None when it is absent or invalid."""
    base_dir = active_base_dir(base_dir)
    state_path = get_project_state_path(base_dir)
    if not state_path.is_file():
        return None
    try:
        raw_state = json.loads(state_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    if not isinstance(raw_state, dict):
        return None
    return normalize_project_state(raw_state, base_dir)


def write_project_state(state: dict[str, object], base_dir: Path | None = None) -> Path:
    """Write project_state.json and return its path."""
    base_dir = active_base_dir(base_dir)
    normalized = normalize_project_state(state, base_dir)
    state_path = get_project_state_path(base_dir)
    state_path.parent.mkdir(parents=True, exist_ok=True)
    state_path.write_text(json.dumps(normalized, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return state_path


def ensure_project_state_file(base_dir: Path | None = None) -> Path:
    """Create an empty project_state.json if it does not already exist."""
    base_dir = active_base_dir(base_dir)
    state = load_project_state(base_dir)
    if state is None:
        state = normalize_project_state({}, base_dir)
    return write_project_state(state, base_dir)


def project_state_has_genes(state: dict[str, object] | None) -> bool:
    """Return True when the state contains at least one configured gene."""
    return bool(state and state.get("genes"))


def project_state_genes(state: dict[str, object], base_dir: Path | None = None) -> list[ProjectGene]:
    """Return project genes in their configured order."""
    base_dir = active_base_dir(base_dir)
    genes: list[ProjectGene] = []
    for raw_gene in state.get("genes", []):
        if isinstance(raw_gene, dict):
            genes.append(project_gene_from_dict(raw_gene, base_dir))
    return genes


def print_gene_configuration_summary(state: dict[str, object], base_dir: Path | None = None) -> None:
    """Show the current project gene configuration."""
    base_dir = active_base_dir(base_dir)
    genes = state.get("genes", [])
    print("\nExisting gene configuration")
    print(f"Gene count: {len(genes)}")
    for index, raw_gene in enumerate(genes, start=1):
        if not isinstance(raw_gene, dict):
            continue
        gene = project_gene_from_dict(raw_gene, base_dir)
        print(f"{index}. {gene.gene_name} ({gene.marker_type}, status={gene.current_status})")
        if gene.original_fasta:
            print(f"   original: {gene.original_fasta}")
        if gene.cleaned_fasta:
            print(f"   cleaned: {gene.cleaned_fasta}")
        if gene.mafft_fasta:
            print(f"   mafft: {gene.mafft_fasta}")
        if gene.codon_aligned_fasta:
            print(f"   codon-preserving alignment: {gene.codon_aligned_fasta}")
        if gene.trimmed_fasta:
            print(f"   trimmed: {gene.trimmed_fasta}")
        if gene.marker_type == "protein-coding":
            print(f"   reading frame: {gene.reading_frame or 'not configured'}")
            print(f"   NCBI genetic code: {gene.genetic_code or 'not configured'}")
        if gene.coi12_fasta:
            print(f"   COI12: {gene.coi12_fasta}")


def infer_marker_type(gene_name: str) -> str:
    """Infer a reasonable marker type default from the gene name."""
    normalized = gene_name.upper()
    if normalized in {"16S", "18S", "28S"}:
        return "rDNA"
    if normalized in {"COI", "COX1"} or "COI" in normalized or "COX1" in normalized:
        return "protein-coding"
    return "other"


def ask_gene_name_from_menu(allow_existing_coi12: bool = False) -> str:
    """Ask for a gene name using the standard menu."""
    print("Gene name")
    for index, gene_name in enumerate(GENE_NAME_CHOICES, start=1):
        print(f"{index}. {gene_name}")
    print("6. other/custom")
    if allow_existing_coi12:
        print("7. I already have COI12 processed file")
    while True:
        answer = input("Select gene name: ").strip()
        if answer in {"1", "16s", "16S"}:
            return "16S"
        if answer in {"2", "18s", "18S"}:
            return "18S"
        if answer in {"3", "28s", "28S"}:
            return "28S"
        if answer in {"4", "coi", "COI"}:
            return "COI"
        if answer in {"5", "cox1", "COX1"}:
            return "COX1"
        if answer in {"6", "other", "custom"}:
            return ask_nonempty("Custom gene name: ")
        if allow_existing_coi12 and answer in {"7", "coi12", "COI12"}:
            return "COI12"
        valid_range = "1-7" if allow_existing_coi12 else "1-6"
        print(f"Please select {valid_range}.")


def ask_marker_type_from_menu(default: str = "other") -> str:
    """Ask for marker type using a compact menu."""
    print("Marker type")
    for index, marker_type in enumerate(MARKER_TYPE_CHOICES, start=1):
        default_marker = " (default)" if marker_type == default else ""
        print(f"{index}. {marker_type}{default_marker}")
    while True:
        answer = input(f"Select marker type [default: {default}]: ").strip()
        if not answer:
            return default
        if answer.isdecimal():
            selected = int(answer)
            if 1 <= selected <= len(MARKER_TYPE_CHOICES):
                return MARKER_TYPE_CHOICES[selected - 1]
        for marker_type in MARKER_TYPE_CHOICES:
            if answer.lower() == marker_type.lower():
                return marker_type
        print(f"Please select 1-{len(MARKER_TYPE_CHOICES)} or enter one of the listed marker types.")


def ask_gene_status(default: str = "raw") -> str:
    """Ask for the current status stored in project_state.json."""
    default = default if default in GENE_STATUS_CHOICES else "raw"
    print("Current file status")
    for index, status in enumerate(GENE_STATUS_CHOICES, start=1):
        suffix = " (default)" if status == default else ""
        print(f"{index}. {status}{suffix}")
    while True:
        answer = input(f"Select status [default: {default}]: ").strip().lower()
        if not answer:
            return default
        if answer.isdecimal():
            selected = int(answer)
            if 1 <= selected <= len(GENE_STATUS_CHOICES):
                return GENE_STATUS_CHOICES[selected - 1]
        if answer in GENE_STATUS_CHOICES:
            return answer
        print(f"Please select 1-{len(GENE_STATUS_CHOICES)} or enter a listed status.")


def ask_reading_frame() -> int:
    """Ask for the explicitly configured one-based coding frame."""
    while True:
        answer = input("Reading frame (1, 2, or 3): ").strip()
        if answer in {"1", "2", "3"}:
            return int(answer)
        print("Reading frame is required for protein-coding genes and must be 1, 2, or 3.")


def ask_genetic_code() -> int:
    """Ask for an explicitly selected supported NCBI genetic-code table."""
    print(translate("code_guide"))
    while True:
        answer = input("NCBI genetic-code table: ").strip()
        if answer.isdecimal() and int(answer) in SUPPORTED_GENETIC_CODES:
            return int(answer)
        print(f"Select one of: {SUPPORTED_GENETIC_CODES}")


def collect_project_genes_interactively(base_dir: Path | None = None) -> list[ProjectGene]:
    """Collect the ordered gene configuration for project_state.json."""
    base_dir = active_base_dir(base_dir)
    gene_count = ask_gene_count()
    genes: list[ProjectGene] = []
    for index in range(1, gene_count + 1):
        print(f"\nGene {index} of {gene_count}")
        gene_name = ask_gene_name_from_menu(allow_existing_coi12=False)
        already_have_coi12 = False
        if gene_name_is_coi(gene_name):
            already_have_coi12 = ask_yes_no("I already have COI12 processed file for this gene?", default=False)
            if already_have_coi12:
                gene_name = "COI12"
        marker_type = ask_marker_type_from_menu(infer_marker_type(gene_name))
        reading_frame = None
        genetic_code = None
        if marker_type == "protein-coding":
            reading_frame = ask_reading_frame()
            genetic_code = ask_genetic_code()
        original_fasta = ""
        coi12_fasta = ""
        status_default = "codon_processed" if already_have_coi12 or gene_name.upper() == "COI12" else "raw"

        if already_have_coi12 or gene_name.upper() == "COI12":
            coi12_fasta = path_to_state_value(
                prompt_fasta_path("Existing COI12 FASTA path: ", base_dir),
                base_dir,
            )
            original_fasta = coi12_fasta
        else:
            original_fasta = path_to_state_value(prompt_fasta_path("Original/input FASTA path: ", base_dir), base_dir)

        current_status = ask_gene_status(status_default)
        defaults = default_gene_path_values(gene_name, base_dir)
        genes.append(
            ProjectGene(
                gene_name=gene_name,
                marker_type=marker_type,
                original_fasta=original_fasta,
                cleaned_fasta=defaults["cleaned_fasta"],
                mafft_fasta=defaults["mafft_fasta"],
                trimmed_fasta=defaults["trimmed_fasta"],
                coi12_fasta=coi12_fasta,
                reading_frame=reading_frame,
                genetic_code=genetic_code,
                current_status=current_status,
            )
        )
    validate_unique_gene_names([GeneFastaInput(gene.gene_name, Path(gene.original_fasta or gene.gene_name)) for gene in genes])
    return genes


def make_project_state_from_genes(
    genes: list[ProjectGene],
    base_dir: Path | None = None,
    previous_state: dict[str, object] | None = None,
) -> dict[str, object]:
    """Build a project_state object from ordered genes."""
    base_dir = active_base_dir(base_dir)
    previous_state = previous_state or {}
    return normalize_project_state(
        {
            "project_dir": str(Path(base_dir).resolve()),
            "genes": [project_gene_to_dict(gene, base_dir) for gene in genes],
            "outgroup": str(previous_state.get("outgroup") or ""),
            "last_completed_step": str(previous_state.get("last_completed_step") or ""),
        },
        base_dir,
    )


def edit_gene_configuration(base_dir: Path | None = None, previous_state: dict[str, object] | None = None) -> dict[str, object]:
    """Re-enter the ordered project gene configuration."""
    base_dir = active_base_dir(base_dir)
    print("\nEdit gene configuration")
    genes = collect_project_genes_interactively(base_dir)
    state = make_project_state_from_genes(genes, base_dir, previous_state)
    state["last_completed_step"] = previous_state.get("last_completed_step", "") if previous_state else ""
    path = write_project_state(state, base_dir)
    print(f"Project state written: {path}")
    log_event(f"Project gene configuration written: {path}")
    return state


def get_or_create_project_state(base_dir: Path | None = None) -> dict[str, object]:
    """Load project_state.json, asking once whether to reuse or edit existing genes."""
    base_dir = active_base_dir(base_dir)
    state = load_project_state(base_dir)
    if project_state_has_genes(state):
        assert state is not None
        print_gene_configuration_summary(state, base_dir)
        if ask_yes_no("Use existing gene configuration?", default=True):
            return state
        return edit_gene_configuration(base_dir, state)
    print("\nNo project_state.json gene configuration was found.")
    return edit_gene_configuration(base_dir, state)


def update_project_state_last_completed_step(step_key: str, base_dir: Path | None = None) -> None:
    """Update only last_completed_step in project_state.json."""
    base_dir = active_base_dir(base_dir)
    state = load_project_state(base_dir) or normalize_project_state({}, base_dir)
    state["last_completed_step"] = step_key
    write_project_state(state, base_dir)


def update_project_state_outgroup(outgroup: str, base_dir: Path | None = None) -> None:
    """Persist the outgroup setting when the user provides one."""
    base_dir = active_base_dir(base_dir)
    state = load_project_state(base_dir) or normalize_project_state({}, base_dir)
    state["outgroup"] = outgroup
    write_project_state(state, base_dir)


def update_project_gene_fields(
    gene_name: str,
    fields: dict[str, object],
    base_dir: Path | None = None,
    state: dict[str, object] | None = None,
) -> dict[str, object]:
    """Update one gene entry in project_state.json."""
    base_dir = active_base_dir(base_dir)
    state = state or load_project_state(base_dir) or normalize_project_state({}, base_dir)
    updated_genes: list[dict[str, object]] = []
    changed = False
    for raw_gene in state.get("genes", []):
        if not isinstance(raw_gene, dict):
            continue
        gene_dict = project_gene_to_dict(project_gene_from_dict(raw_gene, base_dir), base_dir)
        if gene_dict["gene_name"] == gene_name:
            for key, value in fields.items():
                if key.endswith("_fasta") or key in {"original_fasta", "clipkit_log", "codon_map_file"}:
                    gene_dict[key] = path_to_state_value(value if isinstance(value, (str, Path)) else str(value), base_dir)
                else:
                    gene_dict[key] = value
            changed = True
        updated_genes.append(gene_dict)
    if changed:
        state["genes"] = updated_genes
        state["gene_count"] = len(updated_genes)
        write_project_state(state, base_dir)
    return state


def set_project_state_genes_status(
    gene_names: Iterable[str],
    status: str,
    base_dir: Path | None = None,
) -> None:
    """Set current_status for selected genes."""
    base_dir = active_base_dir(base_dir)
    state = load_project_state(base_dir)
    if state is None:
        return
    selected = set(gene_names)
    updated: list[dict[str, str]] = []
    for raw_gene in state.get("genes", []):
        if not isinstance(raw_gene, dict):
            continue
        gene_dict = project_gene_to_dict(project_gene_from_dict(raw_gene, base_dir), base_dir)
        if gene_dict["gene_name"] in selected:
            gene_dict["current_status"] = status
        updated.append(gene_dict)
    state["genes"] = updated
    write_project_state(state, base_dir)


def update_project_gene_path_after_output(
    gene_name: str,
    field_name: str,
    output_path: Path,
    status: str,
    base_dir: Path | None = None,
) -> None:
    """Persist an output FASTA path and status for one gene."""
    base_dir = active_base_dir(base_dir)
    update_project_gene_fields(gene_name, {field_name: output_path, "current_status": status}, base_dir)


def previous_step_label(state: dict[str, object] | None) -> str:
    """Return a display label for the last completed project step."""
    if not state:
        return "none"
    step_key = str(state.get("last_completed_step") or "")
    return STEP_LABELS.get(step_key, step_key or "none")


def print_step_banner(
    current_step: str,
    input_files: list[tuple[str, Path | str | None]],
    output_folder: Path | str | None,
    state: dict[str, object] | None = None,
    base_dir: Path | None = None,
) -> None:
    """Print a clear per-step summary before work begins."""
    base_dir = active_base_dir(base_dir)
    print("\n" + "=" * 60)
    if current_language() == SIMPLIFIED_CHINESE:
        print(f"[上一步] {previous_step_label(state)}")
        print(f"[当前步骤] {current_step}")
    else:
        print(f"[Previous step] {previous_step_label(state)}")
        print(f"[Current step] {current_step}")
    print("Input files:")
    if input_files:
        for label, path in input_files:
            if isinstance(path, Path):
                path_text = display_project_path(path, base_dir)
            elif path:
                path_text = str(path)
            else:
                path_text = "not found"
            print(f"  {label}: {path_text}")
    else:
        print("  none")
    print("Output folder:")
    if output_folder:
        if isinstance(output_folder, Path):
            print(f"  {display_project_path(output_folder, base_dir)}/")
        else:
            print(f"  {output_folder}")
    else:
        print("  none")
    print("=" * 60)


def select_gene_path_for_stage(
    gene: ProjectGene,
    preferred_fields: list[str],
    base_dir: Path | None = None,
    prompt_if_missing: bool = True,
) -> tuple[Path | None, str | None]:
    """Choose the best available FASTA path from one configured gene."""
    base_dir = active_base_dir(base_dir)
    for field_name in preferred_fields:
        value = getattr(gene, field_name)
        path = state_value_to_path(value, base_dir)
        if path is not None and path.is_file():
            return path, field_name

    for field_name in preferred_fields:
        value = getattr(gene, field_name)
        path = state_value_to_path(value, base_dir)
        if path is not None:
            return path, field_name

    if not prompt_if_missing:
        return None, None

    print(f"\nNo FASTA path is configured for {gene.gene_name}.")
    path = prompt_fasta_path(f"FASTA path for {gene.gene_name}: ", base_dir)
    return path, preferred_fields[0] if preferred_fields else "original_fasta"


def collect_gene_fasta_inputs_from_state(
    state: dict[str, object],
    preferred_fields: list[str],
    purpose: str,
    base_dir: Path | None = None,
    gene_filter: Callable[[ProjectGene], bool] | None = None,
) -> list[GeneFastaInput]:
    """Build ordered GeneFastaInput objects from project_state.json."""
    base_dir = active_base_dir(base_dir)
    selected_inputs: list[GeneFastaInput] = []
    for gene in project_state_genes(state, base_dir):
        if gene_filter is not None and not gene_filter(gene):
            continue
        input_path, source_field = select_gene_path_for_stage(gene, preferred_fields, base_dir)
        if input_path is None or source_field is None:
            continue
        if not input_path.is_file():
            print(f"\nConfigured {purpose} FASTA was not found for {gene.gene_name}: {input_path}")
            input_path = prompt_fasta_path(f"Select FASTA for {gene.gene_name}: ", base_dir)
            update_project_gene_fields(gene.gene_name, {source_field: input_path}, base_dir, state)
        selected_inputs.append(GeneFastaInput(gene.gene_name, input_path))
    validate_unique_gene_names(selected_inputs)
    return selected_inputs


def collect_gene_inputs_from_state(state: dict[str, object], base_dir: Path | None = None) -> list[GeneInput]:
    """Build ordered GeneInput objects for FASTA QC from project_state.json."""
    base_dir = active_base_dir(base_dir)
    gene_inputs: list[GeneInput] = []
    for gene in project_state_genes(state, base_dir):
        input_path = state_value_to_path(gene.original_fasta, base_dir)
        if input_path is None or not input_path.is_file():
            print(f"\nOriginal/input FASTA was not found for {gene.gene_name}: {input_path or 'not configured'}")
            input_path = prompt_fasta_path(f"Original/input FASTA for {gene.gene_name}: ", base_dir)
            update_project_gene_fields(gene.gene_name, {"original_fasta": input_path}, base_dir, state)
        gene_inputs.append(GeneInput(gene.gene_name, input_path, gene.marker_type, gene.current_status))
    return gene_inputs


def select_clipkit_input_for_gene(
    gene: ProjectGene,
    base_dir: Path | None = None,
    prompt_if_missing: bool = True,
) -> tuple[Path | None, str | None]:
    """Select ClipKIT input without treating nucleotide MAFFT as codon-aware."""
    base_dir = active_base_dir(base_dir)
    if gene.marker_type != "protein-coding":
        return select_gene_path_for_stage(
            gene,
            ["mafft_fasta", "cleaned_fasta", "original_fasta"],
            base_dir,
            prompt_if_missing,
        )
    codon_path = state_value_to_path(gene.codon_aligned_fasta, base_dir)
    if codon_path is not None:
        return codon_path, "codon_aligned_fasta"
    if ACTIVE_WORKFLOW_DEFAULTS is not None:
        raise ValueError(
            f"{gene.gene_name} is protein-coding but no validated codon-preserving "
            "alignment artifact is registered. Import or create one in single-step mode."
        )
    if not prompt_if_missing:
        return None, None
    print(
        f"\n{gene.gene_name} is protein-coding. Ordinary nucleotide MAFFT output is not accepted "
        "as a codon-preserving alignment."
    )
    path = prompt_fasta_path(
        f"Codon-preserving aligned FASTA for {gene.gene_name}: ",
        base_dir,
    )
    return path, "codon_aligned_fasta"


def collect_clipkit_inputs_from_state(
    state: dict[str, object],
    base_dir: Path | None = None,
) -> list[GeneFastaInput]:
    """Collect ClipKIT inputs, requiring an explicit codon alignment for coding genes."""
    base_dir = active_base_dir(base_dir)
    selected_inputs: list[GeneFastaInput] = []
    for gene in project_state_genes(state, base_dir):
        input_path, source_field = select_clipkit_input_for_gene(gene, base_dir)
        if input_path is None or source_field is None:
            continue
        if not input_path.is_file():
            print(f"\nConfigured ClipKIT FASTA was not found for {gene.gene_name}: {input_path}")
            input_path = prompt_fasta_path(f"Select ClipKIT FASTA for {gene.gene_name}: ", base_dir)
        update_project_gene_fields(gene.gene_name, {source_field: input_path}, base_dir, state)
        selected_inputs.append(GeneFastaInput(gene.gene_name, input_path))
    validate_unique_gene_names(selected_inputs)
    return selected_inputs


def banner_inputs_from_gene_fasta_inputs(gene_inputs: list[GeneFastaInput]) -> list[tuple[str, Path]]:
    """Return labeled input files for the step banner."""
    return [(gene_input.gene_name, gene_input.input_path) for gene_input in gene_inputs]


def select_nucleotide_mafft_inputs(
    gene_inputs: list[GeneFastaInput],
    state: dict[str, object],
    base_dir: Path | None = None,
) -> list[GeneFastaInput]:
    """Return only markers that should be aligned directly as nucleotides."""
    configured = {
        gene.gene_name: gene
        for gene in project_state_genes(state, active_base_dir(base_dir))
    }
    missing = [
        item.gene_name
        for item in gene_inputs
        if item.gene_name not in configured
    ]
    if missing:
        raise ValueError(
            "MAFFT input is not present in project state: " + ", ".join(missing)
        )
    return [
        item
        for item in gene_inputs
        if configured[item.gene_name].marker_type != "protein-coding"
    ]


def collect_concatenation_inputs_from_state(
    state: dict[str, object],
    base_dir: Path | None = None,
) -> list[GeneFastaInput]:
    """Collect concatenation inputs in configured gene order, using COI12 when present."""
    base_dir = active_base_dir(base_dir)
    inputs: list[GeneFastaInput] = []
    missing_trimmed: list[str] = []
    for gene in project_state_genes(state, base_dir):
        # A confirmed full-auto workflow has a strict artifact contract:
        # concatenation consumes ClipKIT output, never a convenient earlier
        # file merely because it exists.  The legacy single-step interface
        # retains its explicit fallback/prompt behavior for compatibility.
        preferred_fields = (
            ["trimmed_fasta"]
            if ACTIVE_WORKFLOW_DEFAULTS is not None
            else ["trimmed_fasta", "mafft_fasta", "cleaned_fasta", "original_fasta"]
        )
        if gene.coi12_fasta:
            preferred_fields = ["coi12_fasta", *preferred_fields]
        input_path, source_field = select_gene_path_for_stage(gene, preferred_fields, base_dir)
        if input_path is None or source_field is None:
            if ACTIVE_WORKFLOW_DEFAULTS is not None:
                missing_trimmed.append(gene.gene_name)
            continue
        if not input_path.is_file():
            if ACTIVE_WORKFLOW_DEFAULTS is not None:
                missing_trimmed.append(gene.gene_name)
                continue
            print(f"\nConfigured concatenation FASTA was not found for {gene.gene_name}: {input_path}")
            input_path = prompt_fasta_path(f"Select concatenation FASTA for {gene.gene_name}: ", base_dir)
            update_project_gene_fields(gene.gene_name, {source_field: input_path}, base_dir, state)
        concat_gene_name = gene.gene_name
        if source_field == "coi12_fasta" and gene_name_is_full_coi(gene.gene_name):
            concat_gene_name = "COI12"
        inputs.append(GeneFastaInput(concat_gene_name, input_path))
    if missing_trimmed:
        raise RuntimeError(
            "ARKHE-CONCAT-001: concatenation requires a valid trimmed alignment "
            "for every configured gene; missing: " + ", ".join(missing_trimmed)
        )
    validate_unique_gene_names(inputs)
    return inputs


def safe_filename_component(name: str) -> str:
    """Make a conservative filename component from a user-entered gene name."""
    cleaned = re.sub(r"[^A-Za-z0-9_.]+", "_", name.strip())
    cleaned = UNDERSCORE_RE.sub("_", cleaned).strip("._")
    return cleaned or "gene"


def make_clean_fasta_output_paths(gene_inputs: list[GeneInput]) -> list[Path]:
    """Build unique clean FASTA output paths for the selected genes."""
    seen: defaultdict[str, int] = defaultdict(int)
    output_paths: list[Path] = []

    for gene_input in gene_inputs:
        base_name = safe_filename_component(gene_input.gene_name)
        seen[base_name] += 1
        suffix = "" if seen[base_name] == 1 else f"_{seen[base_name]}"
        output_paths.append(CLEANED_DIR / f"{base_name}{suffix}_clean.fasta")

    return output_paths


def make_gene_output_paths(gene_inputs: list[GeneFastaInput], output_dir: Path, suffix: str) -> list[Path]:
    """Build unique per-gene output paths in a target directory."""
    seen: defaultdict[str, int] = defaultdict(int)
    output_paths: list[Path] = []

    for gene_input in gene_inputs:
        base_name = safe_filename_component(gene_input.gene_name)
        seen[base_name] += 1
        duplicate_suffix = "" if seen[base_name] == 1 else f"_{seen[base_name]}"
        output_paths.append(output_dir / f"{base_name}{duplicate_suffix}{suffix}")

    return output_paths


def parse_fasta(path: Path) -> list[FastaRecord]:
    """Read a FASTA file without modifying it.

    Empty lines are ignored, sequence text is uppercased, and headers are kept
    exactly as written after the leading ">" so QC can report spacing issues.
    """
    records: list[FastaRecord] = []
    current_header: str | None = None
    sequence_parts: list[str] = []

    with path.open("r", encoding="utf-8-sig") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.rstrip("\r\n")
            if not line.strip():
                continue

            if line.startswith(">"):
                if current_header is not None:
                    records.append(FastaRecord(current_header, "".join(sequence_parts).upper()))
                current_header = line[1:]
                sequence_parts = []
                continue

            if current_header is None:
                raise ValueError(f"Sequence found before first FASTA header at line {line_number}: {path}")

            sequence_parts.append(line.strip().upper())

    if current_header is not None:
        records.append(FastaRecord(current_header, "".join(sequence_parts).upper()))

    if not records:
        raise ValueError(f"No FASTA records found: {path}")

    return records


def clean_header(header: str) -> str:
    """Clean one FASTA header into a MrBayes/NEXUS-safe taxon token."""
    original = header.strip()
    cleaned = re.sub(r"[^A-Za-z0-9_]+", "_", original)
    cleaned = UNDERSCORE_RE.sub("_", cleaned)
    cleaned = cleaned.strip("_")
    if not cleaned:
        cleaned = "empty_header"
    if not original or not original[0].isalpha() or not original[0].isascii() or not cleaned[0].isalpha():
        cleaned = f"T_{cleaned}"
    cleaned = UNDERSCORE_RE.sub("_", cleaned).strip("_")
    if not MRBAYES_SAFE_TAXON_RE.fullmatch(cleaned):
        raise ValueError(f"Cleaned FASTA header is not MrBayes/NEXUS safe: {cleaned}")
    return cleaned


def clean_headers_with_suffixes(headers: Iterable[str]) -> list[str]:
    """Clean headers and add _2, _3 suffixes when cleaned names collide."""
    seen: defaultdict[str, int] = defaultdict(int)
    clean_headers: list[str] = []

    for header in headers:
        base_header = clean_header(header)
        seen[base_header] += 1
        suffix_number = seen[base_header]
        if suffix_number == 1:
            clean_headers.append(base_header)
        else:
            clean_headers.append(f"{base_header}_{suffix_number}")

    return clean_headers


def clean_charset_name(name: str) -> str:
    """Clean a gene/charset name into a MrBayes-safe token."""
    cleaned = re.sub(r"[^A-Za-z0-9_]+", "_", name.strip())
    cleaned = UNDERSCORE_RE.sub("_", cleaned).strip("_")
    if not cleaned:
        cleaned = "gene"
    if not cleaned[0].isalpha():
        cleaned = f"G{cleaned}"
    if not MRBAYES_SAFE_TAXON_RE.fullmatch(cleaned):
        raise ValueError(f"Cleaned charset name is not MrBayes/NEXUS safe: {cleaned}")
    return cleaned


def clean_charset_names_with_suffixes(names: Iterable[str]) -> list[str]:
    """Clean charset names and add _2, _3 suffixes when cleaned names collide."""
    seen: defaultdict[str, int] = defaultdict(int)
    clean_names: list[str] = []

    for name in names:
        base_name = clean_charset_name(name)
        seen[base_name] += 1
        suffix_number = seen[base_name]
        if suffix_number == 1:
            clean_names.append(base_name)
        else:
            clean_names.append(f"{base_name}_{suffix_number}")

    return clean_names


def records_with_safe_taxon_headers(records: list[FastaRecord]) -> tuple[list[FastaRecord], list[tuple[str, str]]]:
    """Return records with MrBayes-safe headers plus original-to-safe changes."""
    safe_headers = clean_headers_with_suffixes(record.header for record in records)
    safe_records = [FastaRecord(safe_header, record.sequence) for record, safe_header in zip(records, safe_headers)]
    changes = [
        (record.header, safe_header)
        for record, safe_header in zip(records, safe_headers)
        if record.header != safe_header
    ]
    return safe_records, changes


def get_illegal_sequence_chars(sequence: str) -> str:
    """Return illegal sequence symbols as a sorted, compact string."""
    illegal_chars = sorted({char for char in sequence if char not in ALLOWED_DNA_CHARS})
    return "".join(illegal_chars)


def assess_fasta_data_quality(
    records: list[FastaRecord],
    expect_alignment: bool = False,
) -> FastaQCAssessment:
    """Grade duplicate/empty/illegal/length issues as fatal or warning."""
    issues: list[FastaQCIssue] = []
    if not records:
        issues.append(FastaQCIssue("fatal", "no_sequences", "FASTA contains no sequences."))
    duplicates = get_duplicate_headers(records)
    if duplicates:
        issues.append(
            FastaQCIssue(
                "fatal",
                "duplicate_taxa",
                "Duplicate taxon headers: " + ", ".join(duplicates),
            )
        )
    for record in records:
        if not record.header.strip():
            issues.append(FastaQCIssue("fatal", "empty_taxon", "FASTA contains an empty taxon header."))
        if not record.sequence:
            issues.append(
                FastaQCIssue("fatal", "empty_sequence", f"Taxon {record.header or '<empty>'} has an empty sequence.")
            )
        illegal = get_illegal_sequence_chars(record.sequence)
        if illegal:
            issues.append(
                FastaQCIssue(
                    "fatal",
                    "illegal_characters",
                    f"Taxon {record.header or '<empty>'} has illegal characters: {illegal}",
                )
            )
    lengths = [len(record.sequence) for record in records if record.sequence]
    if expect_alignment and len(set(lengths)) > 1:
        issues.append(
            FastaQCIssue(
                "fatal",
                "unequal_lengths",
                "Aligned sequences have unequal lengths.",
            )
        )
    if len(lengths) >= 3:
        ordered = sorted(lengths)
        median_length = ordered[len(ordered) // 2]
        outliers = [length for length in lengths if length * 2 < median_length or length > median_length * 2]
        if outliers:
            issues.append(
                FastaQCIssue(
                    "warning",
                    "length_outlier",
                    f"Length outlier(s) detected relative to median {median_length}: {sorted(outliers)}",
                )
            )
    if any(issue.severity == "fatal" for issue in issues):
        state: Literal["pass", "warning", "fatal"] = "fatal"
    elif issues:
        state = "warning"
    else:
        state = "pass"
    return FastaQCAssessment(state, tuple(issues))


def make_qc_rows(
    gene_input: GeneInput,
    records: list[FastaRecord],
    clean_headers: list[str],
) -> list[dict[str, object]]:
    """Build one QC report row per FASTA sequence."""
    lengths = [len(record.sequence) for record in records]
    header_counts = Counter(record.header for record in records)
    equal_length = len(set(lengths)) <= 1
    file_has_gap = any("-" in record.sequence for record in records)
    assessment = assess_fasta_data_quality(
        records,
        expect_alignment=gene_input.file_status in {"aligned", "trimmed", "codon_processed"},
    )

    rows: list[dict[str, object]] = []
    for record, clean_name, length in zip(records, clean_headers, lengths):
        illegal_chars = get_illegal_sequence_chars(record.sequence)
        rows.append(
            {
                "gene": gene_input.gene_name,
                "marker_type": gene_input.marker_type,
                "file_status": gene_input.file_status,
                "input_path": str(gene_input.input_path),
                "sequence_count": len(records),
                "all_lengths": ",".join(str(item) for item in lengths),
                "file_equal_length": equal_length,
                "file_has_gap": file_has_gap,
                "old_header": record.header,
                "clean_header": clean_name,
                "sequence_length": length,
                "empty_sequence": not record.sequence,
                "record_has_gap": "-" in record.sequence,
                "duplicate_header": header_counts[record.header] > 1,
                "empty_header": not record.header.strip(),
                "header_has_space": any(char.isspace() for char in record.header),
                "header_has_non_ascii": any(ord(char) > 127 for char in record.header),
                "header_has_dangerous_char": bool(DANGEROUS_HEADER_RE.search(record.header)),
                "sequence_has_illegal_char": bool(illegal_chars),
                "illegal_sequence_chars": illegal_chars,
                "qc_severity": assessment.state,
                "qc_issues": "; ".join(issue.message for issue in assessment.issues),
            }
        )

    return rows


def write_fasta(records: list[FastaRecord], clean_headers: list[str], output_path: Path) -> None:
    """Write cleaned FASTA records using 80-character sequence wrapping."""
    with output_path.open("w", encoding="utf-8", newline="\n") as handle:
        for record, clean_name in zip(records, clean_headers):
            handle.write(f">{clean_name}\n")
            sequence = record.sequence
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    """Write rows as a UTF-8 TSV file."""
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def append_header_cleaning_map(path: Path, gene_name: str, changes: list[tuple[str, str]]) -> None:
    """Append original-to-clean header names to a header_cleaning_map.tsv file."""
    if not changes:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    file_exists = path.is_file()
    with path.open("a", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["gene", "old_header", "clean_header"],
            delimiter="\t",
            lineterminator="\n",
        )
        if not file_exists:
            writer.writeheader()
        for old_header, clean_header in changes:
            writer.writerow({"gene": gene_name, "old_header": old_header, "clean_header": clean_header})


def write_text(path: Path, text: str) -> None:
    """Write UTF-8 text using Unix newlines."""
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)


def saturation_record_to_row(record: SaturationRecord) -> dict[str, object]:
    """Convert a saturation record to the TSV row schema."""
    return {
        "gene_name": record.gene_name,
        "file_tested": record.file_tested,
        "sequence_type": record.sequence_type,
        "genetic_code": record.genetic_code,
        "part_i_iss": record.part_i_iss,
        "part_i_iss_c": record.part_i_iss_c,
        "part_i_p": record.part_i_p,
        "part_ii_iss": record.part_ii_iss,
        "part_ii_iss_c": record.part_ii_iss_c,
        "part_ii_p": record.part_ii_p,
        "user_conclusion": record.user_conclusion,
        "notes": record.notes,
    }


def parse_optional_float(value: str) -> float | None:
    """Parse a float-like user entry, returning None for blank/NA values."""
    cleaned = value.strip()
    if not cleaned or cleaned.lower() in {"na", "n/a", "none", "-", "not available"}:
        return None
    try:
        return float(cleaned)
    except ValueError:
        return None


def saturation_part_hint(iss: str, iss_c: str, p_value: str) -> str:
    """Return a non-binding interpretation hint for one DAMBE result part."""
    iss_float = parse_optional_float(iss)
    iss_c_float = parse_optional_float(iss_c)
    p_float = parse_optional_float(p_value)
    if iss_float is None or iss_c_float is None or p_float is None:
        return "not inferred; one or more numeric fields were blank or not parseable"
    if iss_float < iss_c_float and p_float < 0.05:
        return "usually consistent with no obvious saturation"
    return "manual review needed"


def gene_name_is_full_coi(gene_name: str) -> bool:
    """Return True for COI/COX1 names that do not already look like COI12."""
    normalized = gene_name.upper()
    return gene_name_is_coi(gene_name) and "12" not in normalized


def format_saturation_summary(records: list[SaturationRecord]) -> str:
    """Format a human-readable summary of manually entered DAMBE results."""
    lines = [
        "DAMBE saturation notes summary",
        "",
        "Scope:",
        "- DAMBE was not called by this script.",
        "- These records are manually entered from user-run DAMBE tests.",
        "- Hints are non-binding; final saturation judgments are the user's decision.",
        "",
        "General non-binding hints:",
        "- Usually Iss < Iss.c and P < 0.05 indicates no obvious saturation.",
        "- If full COI is saturated, consider generating COI12 after user confirmation.",
        "",
    ]

    if not records:
        lines.append("No DAMBE saturation records were entered.")
        return "\n".join(lines).rstrip() + "\n"

    conclusion_counts = Counter(record.user_conclusion for record in records)
    lines.append("User conclusion counts:")
    for conclusion in SATURATION_CONCLUSIONS:
        lines.append(f"- {conclusion}: {conclusion_counts.get(conclusion, 0)}")
    lines.append("")

    lines.append("Records:")
    for record in records:
        lines.extend(
            [
                f"- {record.gene_name}: user conclusion={record.user_conclusion}",
                f"  file tested: {record.file_tested}",
                f"  sequence type: {record.sequence_type}",
                f"  genetic code: {record.genetic_code or 'not recorded'}",
                (
                    "  Part I: "
                    f"Iss={record.part_i_iss or 'NA'}, "
                    f"Iss.c={record.part_i_iss_c or 'NA'}, "
                    f"P={record.part_i_p or 'NA'}; "
                    f"hint={saturation_part_hint(record.part_i_iss, record.part_i_iss_c, record.part_i_p)}"
                ),
                (
                    "  Part II: "
                    f"Iss={record.part_ii_iss or 'NA'}, "
                    f"Iss.c={record.part_ii_iss_c or 'NA'}, "
                    f"P={record.part_ii_p or 'NA'}; "
                    f"hint={saturation_part_hint(record.part_ii_iss, record.part_ii_iss_c, record.part_ii_p)}"
                ),
                f"  notes: {record.notes or 'none'}",
            ]
        )
        if gene_name_is_full_coi(record.gene_name) and record.user_conclusion == "saturated":
            lines.append("  COI12 note: full COI was marked saturated; COI12 may be considered by the user.")
    lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def write_saturation_outputs(
    records: list[SaturationRecord],
    notes_path: Path | None = None,
    summary_path: Path | None = None,
) -> tuple[Path, Path]:
    """Write the manually entered DAMBE TSV and text summary."""
    notes_path = notes_path or SATURATION_NOTES_FILE
    summary_path = summary_path or SATURATION_SUMMARY_FILE
    notes_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    write_tsv(notes_path, [saturation_record_to_row(record) for record in records], SATURATION_FIELDNAMES)
    write_text(summary_path, format_saturation_summary(records))
    return notes_path, summary_path


def get_fasta_alignment_stats(records: list[FastaRecord]) -> FastaAlignmentStats:
    """Return taxon count, sequence lengths, and equal-length status."""
    lengths = [len(record.sequence) for record in records]
    unique_lengths = sorted(set(lengths))
    equal_length = len(unique_lengths) == 1
    alignment_length = unique_lengths[0] if equal_length and unique_lengths else None
    return FastaAlignmentStats(
        taxon_count=len(records),
        lengths=lengths,
        equal_length=equal_length,
        alignment_length=alignment_length,
    )


def get_fasta_alignment_stats_from_file(path: Path) -> FastaAlignmentStats:
    """Read a FASTA file and return basic alignment stats."""
    return get_fasta_alignment_stats(parse_fasta(path))


def format_alignment_length(stats: FastaAlignmentStats) -> str:
    """Format alignment length for user-facing summaries."""
    if stats.alignment_length is not None:
        return str(stats.alignment_length)
    return ",".join(str(length) for length in sorted(set(stats.lengths)))


def format_command(command: list[str]) -> str:
    """Format a command list for display in a platform-aware way."""
    return subprocess.list2cmdline(command)


def format_stdout_command(command: list[str], output_path: Path) -> str:
    """Format a stdout-redirecting command without using shell execution."""
    return f"{format_command(command)} > {output_path}"


def split_custom_args(raw_args: str) -> list[str]:
    """Split user-entered command arguments."""
    try:
        return shlex.split(raw_args)
    except ValueError as exc:
        raise ValueError(f"Could not parse custom arguments: {exc}") from exc


def validate_unique_gene_names(gene_inputs: list[GeneFastaInput]) -> None:
    """Require unique gene names so TSV columns and partitions are unambiguous."""
    counts = Counter(gene_input.gene_name for gene_input in gene_inputs)
    duplicates = sorted(gene_name for gene_name, count in counts.items() if count > 1)
    if duplicates:
        raise ValueError(f"Gene names must be unique. Duplicates: {', '.join(duplicates)}")


def get_duplicate_headers(records: list[FastaRecord]) -> list[str]:
    """Return duplicate FASTA headers in first-seen order."""
    counts = Counter(record.header for record in records)
    seen: set[str] = set()
    duplicates: list[str] = []
    for record in records:
        if counts[record.header] > 1 and record.header not in seen:
            duplicates.append(record.header)
            seen.add(record.header)
    return duplicates


def read_gene_matrix(gene_input: GeneFastaInput) -> GeneMatrix:
    """Read one gene FASTA and require an aligned, duplicate-free matrix."""
    records = parse_fasta(gene_input.input_path)
    duplicate_headers = get_duplicate_headers(records)
    if duplicate_headers:
        raise ValueError(
            f"Duplicate taxon headers found in {gene_input.gene_name}: "
            f"{', '.join(duplicate_headers)}"
        )

    lengths = [len(record.sequence) for record in records]
    unique_lengths = sorted(set(lengths))
    if len(unique_lengths) != 1:
        raise ValueError(
            f"Gene {gene_input.gene_name} is not an aligned matrix: "
            f"sequence lengths are {', '.join(str(length) for length in unique_lengths)}"
        )

    records_by_taxon = {record.header: record.sequence for record in records}
    taxon_order = [record.header for record in records]
    return GeneMatrix(
        gene_name=gene_input.gene_name,
        input_path=gene_input.input_path,
        records_by_taxon=records_by_taxon,
        taxon_order=taxon_order,
        sequence_length=unique_lengths[0],
    )


def read_taxon_sets(gene_inputs: list[GeneFastaInput]) -> tuple[list[dict[str, object]], str]:
    """Build taxon overlap rows and a text summary for named FASTA inputs."""
    validate_unique_gene_names(gene_inputs)
    taxa_by_gene: dict[str, set[str]] = {}
    taxon_order: list[str] = []
    seen_taxa: set[str] = set()

    for gene_input in gene_inputs:
        records = parse_fasta(gene_input.input_path)
        duplicate_headers = get_duplicate_headers(records)
        if duplicate_headers:
            raise ValueError(
                f"Duplicate taxon headers found in {gene_input.gene_name}: "
                f"{', '.join(duplicate_headers)}"
            )
        taxa_by_gene[gene_input.gene_name] = {record.header for record in records}
        for record in records:
            if record.header not in seen_taxa:
                taxon_order.append(record.header)
                seen_taxa.add(record.header)

    rows: list[dict[str, object]] = []
    gene_names = [gene_input.gene_name for gene_input in gene_inputs]
    for taxon in taxon_order:
        row: dict[str, object] = {"taxon": taxon}
        for gene_name in gene_names:
            row[gene_name] = "yes" if taxon in taxa_by_gene[gene_name] else "no"
        rows.append(row)

    shared_taxa = set.intersection(*(taxa_by_gene[gene_name] for gene_name in gene_names)) if gene_names else set()
    summary_lines = [
        "Taxon overlap summary",
        "",
        "Gene taxon counts:",
    ]
    for gene_name in gene_names:
        summary_lines.append(f"- {gene_name}: {len(taxa_by_gene[gene_name])}")
    summary_lines.extend(
        [
            "",
            f"Taxa shared by all genes: {len(shared_taxa)}",
            "",
            "Missing genes by taxon:",
        ]
    )
    for taxon in taxon_order:
        missing_genes = [gene_name for gene_name in gene_names if taxon not in taxa_by_gene[gene_name]]
        summary_lines.append(f"- {taxon}: {', '.join(missing_genes) if missing_genes else 'none'}")

    return rows, "\n".join(summary_lines) + "\n"


def write_taxon_overlap_outputs(
    gene_inputs: list[GeneFastaInput],
    overlap_path: Path | None = None,
    summary_path: Path | None = None,
) -> tuple[Path, Path, str]:
    """Write taxon overlap TSV and summary text files."""
    overlap_path = overlap_path or TAXON_OVERLAP_FILE
    summary_path = summary_path or TAXON_OVERLAP_SUMMARY_FILE
    rows, summary_text = read_taxon_sets(gene_inputs)
    fieldnames = ["taxon", *(gene_input.gene_name for gene_input in gene_inputs)]
    overlap_path.parent.mkdir(parents=True, exist_ok=True)
    write_tsv(overlap_path, rows, fieldnames)
    write_text(summary_path, summary_text)
    return overlap_path, summary_path, summary_text


def make_overlap_rows_from_matrices(matrices: list[GeneMatrix]) -> list[dict[str, object]]:
    """Build a yes/no table for taxa across aligned matrices."""
    taxon_order: list[str] = []
    seen_taxa: set[str] = set()
    for matrix in matrices:
        for taxon in matrix.taxon_order:
            if taxon not in seen_taxa:
                taxon_order.append(taxon)
                seen_taxa.add(taxon)

    rows: list[dict[str, object]] = []
    for taxon in taxon_order:
        row: dict[str, object] = {"taxon": taxon}
        missing_genes: list[str] = []
        for matrix in matrices:
            present = taxon in matrix.records_by_taxon
            row[matrix.gene_name] = "yes" if present else "no"
            if not present:
                missing_genes.append(matrix.gene_name)
        row["missing_genes"] = ",".join(missing_genes) if missing_genes else "none"
        rows.append(row)
    return rows


def make_partitions(matrices: list[GeneMatrix]) -> list[Partition]:
    """Calculate one-based inclusive partition ranges in input order."""
    partitions: list[Partition] = []
    next_start = 1
    for matrix in matrices:
        end = next_start + matrix.sequence_length - 1
        partitions.append(
            Partition(
                gene_name=matrix.gene_name,
                input_path=matrix.input_path,
                sequence_length=matrix.sequence_length,
                start=next_start,
                end=end,
            )
        )
        next_start = end + 1
    return partitions


def find_strict_taxon_differences(matrices: list[GeneMatrix]) -> list[dict[str, object]]:
    """Return taxon presence differences that make strict concatenation invalid."""
    if not matrices:
        return []

    first_taxa = set(matrices[0].taxon_order)
    if all(set(matrix.taxon_order) == first_taxa for matrix in matrices[1:]):
        return []

    return make_overlap_rows_from_matrices(matrices)


def get_concat_taxon_order(matrices: list[GeneMatrix], mode: Literal["strict", "allow-missing"]) -> list[str]:
    """Return concatenated output taxon order."""
    if not matrices:
        return []

    if mode == "strict":
        return list(matrices[0].taxon_order)

    taxon_order = list(matrices[0].taxon_order)
    seen_taxa = set(taxon_order)
    for matrix in matrices[1:]:
        for taxon in matrix.taxon_order:
            if taxon not in seen_taxa:
                taxon_order.append(taxon)
                seen_taxa.add(taxon)
    return taxon_order


def build_concatenated_records(
    matrices: list[GeneMatrix],
    mode: Literal["strict", "allow-missing"],
) -> tuple[list[FastaRecord], list[dict[str, object]], list[Partition]]:
    """Build concatenated FASTA records, missing-data rows, and partitions."""
    if not matrices:
        raise ValueError("At least one gene is required for concatenation.")

    partitions = make_partitions(matrices)
    strict_differences = find_strict_taxon_differences(matrices)
    if mode == "strict" and strict_differences:
        raise ValueError("Strict mode requires all genes to contain exactly the same taxa.")

    taxon_order = get_concat_taxon_order(matrices, mode)
    concatenated_records: list[FastaRecord] = []
    missing_rows: list[dict[str, object]] = []

    for taxon in taxon_order:
        sequence_parts: list[str] = []
        for matrix in matrices:
            sequence = matrix.records_by_taxon.get(taxon)
            is_missing = sequence is None
            if is_missing:
                sequence = "N" * matrix.sequence_length
            sequence_parts.append(sequence)
            missing_rows.append(
                {
                    "taxon": taxon,
                    "gene": matrix.gene_name,
                    "status": "missing" if is_missing else "present",
                    "filled_length": matrix.sequence_length if is_missing else 0,
                    "filled_with_N": "yes" if is_missing else "no",
                }
            )

        concatenated_records.append(FastaRecord(taxon, "".join(sequence_parts)))

    return concatenated_records, missing_rows, partitions


def format_partitions_txt(partitions: list[Partition]) -> str:
    """Format RAxML/IQ-TREE style DNA partition ranges."""
    return "\n".join(f"DNA, {partition.gene_name} = {partition.start}-{partition.end}" for partition in partitions) + "\n"


def format_partitions_nexus(partitions: list[Partition]) -> str:
    """Format NEXUS charset ranges for the concatenated alignment."""
    lines = ["#NEXUS", "BEGIN SETS;"]
    charset_names = clean_charset_names_with_suffixes(partition.gene_name for partition in partitions)
    for partition, charset_name in zip(partitions, charset_names):
        lines.append(f"    CHARSET {charset_name} = {partition.start}-{partition.end};")
    lines.append("END;")
    return "\n".join(lines) + "\n"


def format_concat_info(
    matrices: list[GeneMatrix],
    partitions: list[Partition],
    mode: Literal["strict", "allow-missing"],
    taxon_count: int,
    missing_rows: list[dict[str, object]],
) -> str:
    """Format a run summary for concatenated multigene outputs."""
    total_length = partitions[-1].end if partitions else 0
    missing_count = sum(1 for row in missing_rows if row["status"] == "missing")
    lines = [
        "Combined multigene alignment info",
        "",
        f"number of taxa: {taxon_count}",
        f"number of partitions: {len(partitions)}",
        f"total length: {total_length}",
        f"mode: {mode}",
        f"missing partition entries filled with N: {missing_count}",
        "",
        "Genes:",
    ]
    for matrix, partition in zip(matrices, partitions):
        lines.append(f"- {matrix.gene_name}")
        lines.append(f"  input file: {matrix.input_path}")
        lines.append(f"  gene length: {matrix.sequence_length}")
        lines.append(f"  partition range: {partition.start}-{partition.end}")
    return "\n".join(lines) + "\n"


def concatenate_gene_matrices_to_files(
    gene_inputs: list[GeneFastaInput],
    mode: Literal["strict", "allow-missing"],
    output_dir: Path | None = None,
    write_workflow_summaries: bool = False,
) -> dict[str, Path]:
    """Concatenate aligned gene matrices and write all required output files."""
    output_dir = output_dir or CONCAT_DIR
    if mode not in {"strict", "allow-missing"}:
        raise ValueError("Mode must be 'strict' or 'allow-missing'.")

    validate_unique_gene_names(gene_inputs)
    matrices = [read_gene_matrix(gene_input) for gene_input in gene_inputs]
    output_dir.mkdir(parents=True, exist_ok=True)

    strict_differences = find_strict_taxon_differences(matrices)
    if mode == "strict" and strict_differences:
        fieldnames = ["taxon", *(matrix.gene_name for matrix in matrices), "missing_genes"]
        differences_path = output_dir / STRICT_TAXON_DIFFERENCES_FILE.name
        write_tsv(differences_path, strict_differences, fieldnames)
        raise ValueError(f"Strict mode taxon mismatch. Difference list written to: {differences_path}")

    concatenated_records, missing_rows, partitions = build_concatenated_records(matrices, mode)
    clean_headers = clean_headers_with_suffixes(record.header for record in concatenated_records)

    fasta_path = output_dir / CONCAT_FASTA_FILE.name
    partitions_txt_path = output_dir / CONCAT_PARTITIONS_TXT_FILE.name
    partitions_nex_path = output_dir / CONCAT_PARTITIONS_NEX_FILE.name
    info_path = output_dir / CONCAT_INFO_FILE.name
    missing_data_path = output_dir / CONCAT_MISSING_DATA_FILE.name

    write_fasta(concatenated_records, clean_headers, fasta_path)
    write_text(partitions_txt_path, format_partitions_txt(partitions))
    write_text(partitions_nex_path, format_partitions_nexus(partitions))
    write_tsv(
        missing_data_path,
        missing_rows,
        ["taxon", "gene", "status", "filled_length", "filled_with_N"],
    )
    write_text(
        info_path,
        format_concat_info(matrices, partitions, mode, len(concatenated_records), missing_rows),
    )

    outputs = {
        "fasta": fasta_path,
        "partitions_txt": partitions_txt_path,
        "partitions_nex": partitions_nex_path,
        "info": info_path,
        "missing_data": missing_data_path,
    }
    if write_workflow_summaries:
        taxon_missingness_path = output_dir / CONCAT_TAXON_MISSINGNESS_FILE.name
        gene_coverage_path = output_dir / CONCAT_GENE_COVERAGE_FILE.name
        taxa = sorted({str(row["taxon"]) for row in missing_rows})
        genes = [matrix.gene_name for matrix in matrices]
        taxon_rows = []
        for taxon in taxa:
            taxon_values = [row for row in missing_rows if row["taxon"] == taxon]
            missing = sum(row["status"] == "missing" for row in taxon_values)
            taxon_rows.append(
                {
                    "taxon": taxon,
                    "genes_total": len(genes),
                    "genes_present": len(genes) - missing,
                    "genes_missing": missing,
                    "missing_proportion": f"{missing / len(genes):.6f}" if genes else "0.000000",
                }
            )
        gene_rows = []
        for gene in genes:
            gene_values = [row for row in missing_rows if row["gene"] == gene]
            present = sum(row["status"] == "present" for row in gene_values)
            gene_rows.append(
                {
                    "gene": gene,
                    "taxa_total": len(taxa),
                    "taxa_present": present,
                    "taxa_missing": len(taxa) - present,
                    "coverage_proportion": f"{present / len(taxa):.6f}" if taxa else "0.000000",
                }
            )
        write_tsv(
            taxon_missingness_path,
            taxon_rows,
            ["taxon", "genes_total", "genes_present", "genes_missing", "missing_proportion"],
        )
        write_tsv(
            gene_coverage_path,
            gene_rows,
            ["gene", "taxa_total", "taxa_present", "taxa_missing", "coverage_proportion"],
        )
        outputs["taxon_missingness"] = taxon_missingness_path
        outputs["gene_coverage"] = gene_coverage_path
    return outputs


def read_combined_alignment(path: Path) -> tuple[list[FastaRecord], int, int]:
    """Read the concatenated FASTA and return records, ntax, and nchar."""
    records = parse_fasta(path)
    duplicate_headers = get_duplicate_headers(records)
    if duplicate_headers:
        raise ValueError(f"Duplicate taxon headers found in combined matrix: {', '.join(duplicate_headers)}")

    lengths = sorted({len(record.sequence) for record in records})
    if len(lengths) != 1:
        raise ValueError(
            "Combined matrix is not aligned: sequence lengths are "
            f"{', '.join(str(length) for length in lengths)}"
        )

    return records, len(records), lengths[0]


def parse_partitions_txt(path: Path) -> list[Partition]:
    """Read combined_multigene_partitions.txt into partition ranges."""
    partitions: list[Partition] = []
    seen_names: set[str] = set()

    with path.open("r", encoding="utf-8-sig") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue

            match = PARTITION_TXT_RE.match(line)
            if match is None:
                raise ValueError(f"Invalid partition line {line_number} in {path}: {line}")

            gene_name = match.group(1).strip()
            start = int(match.group(2))
            end = int(match.group(3))
            if not gene_name:
                raise ValueError(f"Empty gene name in partition line {line_number}: {path}")
            if gene_name in seen_names:
                raise ValueError(f"Duplicate partition gene name in {path}: {gene_name}")
            if start < 1 or end < start:
                raise ValueError(f"Invalid partition range on line {line_number} in {path}: {start}-{end}")

            seen_names.add(gene_name)
            partitions.append(
                Partition(
                    gene_name=gene_name,
                    input_path=path,
                    sequence_length=end - start + 1,
                    start=start,
                    end=end,
                )
            )

    if not partitions:
        raise ValueError(f"No partitions found in: {path}")
    return partitions


def validate_partitions_against_alignment(partitions: list[Partition], nchar: int) -> None:
    """Ensure partition ranges cover the concatenated alignment exactly once."""
    covered: set[int] = set()
    overlaps: list[str] = []
    for partition in partitions:
        for position in range(partition.start, partition.end + 1):
            if position in covered:
                overlaps.append(f"{partition.gene_name}:{position}")
            covered.add(position)

    if overlaps:
        raise ValueError(f"Partition ranges overlap at: {', '.join(overlaps[:5])}")

    expected = set(range(1, nchar + 1))
    missing = sorted(expected - covered)
    outside = sorted(position for position in covered if position < 1 or position > nchar)
    if missing or outside:
        details: list[str] = []
        if missing:
            details.append(f"missing positions begin at {missing[0]}")
        if outside:
            details.append(f"positions beyond matrix begin at {outside[0]}")
        raise ValueError(f"Partition ranges do not match alignment length {nchar}: {'; '.join(details)}")


def quote_nexus_label(label: str) -> str:
    """Return a NEXUS-safe label, quoting only when needed."""
    if not label:
        raise ValueError("NEXUS labels cannot be empty.")
    if NEXUS_SAFE_TOKEN_RE.fullmatch(label):
        return label
    return "'" + label.replace("'", "''") + "'"


def format_nexus_data_block(records: list[FastaRecord], ntax: int, nchar: int) -> str:
    """Format the complete NEXUS data block for the concatenated matrix."""
    lines = [
        "#NEXUS",
        "begin data;",
        f"    dimensions ntax={ntax} nchar={nchar};",
        "    format datatype=dna missing=? gap=-;",
        "    matrix",
    ]
    for record in records:
        if not NEXUS_SAFE_TOKEN_RE.fullmatch(record.header):
            raise ValueError(f"Taxon name is not MrBayes/NEXUS safe: {record.header}")
        lines.append(f"    {record.header} {record.sequence}")
    lines.extend(["    ;", "end;"])
    return "\n".join(lines) + "\n"


def calculate_auto_burnin(ngen: int, samplefreq: int) -> int:
    """Calculate a 25% burnin from the number of sampled trees."""
    if ngen <= 0:
        raise ValueError("ngen must be a positive integer.")
    if samplefreq <= 0:
        raise ValueError("samplefreq must be a positive integer.")
    sample_count = ngen / samplefreq
    return int(sample_count * 0.25)


def format_mrbayes_block(partitions: list[Partition], settings: AnalysisConfig) -> str:
    """Format the MrBayes command block."""
    settings = settings.bind_partitions(partitions)
    partition_labels = settings.charset_labels
    lines = ["begin mrbayes;"]
    if len(settings.outgroup) == 1:
        lines.append(f"    outgroup {clean_header(settings.outgroup[0])};")

    for partition, partition_label in zip(settings.partitions, partition_labels):
        lines.append(f"    charset {partition_label} = {partition.start}-{partition.end};")

    lines.append(
        f"    partition {settings.partition_name} = {len(settings.partitions)}: "
        f"{', '.join(partition_labels)};"
    )
    lines.append(f"    set partition = {settings.partition_name};")
    for index, model_args in enumerate(settings.partition_models, start=1):
        lines.append(f"    lset applyto=({index}) {model_args};")
    lines.append(f"    prset applyto=(all) {settings.prset};")
    if settings.unlink:
        unlink_args = " ".join(f"{parameter}=(all)" for parameter in settings.unlink)
        lines.append(f"    unlink {unlink_args};")
    lines.append(f"    prset applyto=(all) ratepr={settings.ratepr};")
    lines.append(f"    log start filename={quote_nexus_label(settings.log_filename)} replace;")
    mcmcp_values = (
        "    mcmcp savebrlens=yes "
        f"ngen={settings.ngen} samplefreq={settings.samplefreq} "
        f"nchains={settings.nchains} nruns={settings.nruns}"
    )
    if settings.diagnfreq is not None:
        mcmcp_values += f" diagnfreq={settings.diagnfreq}"
    if settings.checkpoint:
        mcmcp_values += " checkpoint=yes"
        if settings.checkfreq is not None:
            mcmcp_values += f" checkfreq={settings.checkfreq}"
    lines.append(mcmcp_values + ";")
    lines.append("    mcmc;")
    lines.append(f"    sump burnin={settings.burnin};")
    lines.append(f"    sumt contype=allcompat burnin={settings.burnin};")
    lines.append("    log stop;")
    lines.append("end;")
    return "\n".join(lines) + "\n"


def format_mrbayes_summary(
    settings: AnalysisConfig,
    input_matrix: Path,
    partition_file: Path,
    info_file: Path,
    block_file: Path,
    full_nexus_file: Path,
) -> str:
    """Format a summary of MrBayes NEXUS generation settings and paths."""
    lines = [
        "MrBayes input summary",
        "",
        f"ngen: {settings.ngen}",
        f"samplefreq: {settings.samplefreq}",
        f"nchains: {settings.nchains}",
        f"nruns: {settings.nruns}",
        f"burnin: {settings.burnin}",
        f"burnin mode: {settings.burnin_mode}",
        f"outgroup: {' '.join(settings.outgroup) if settings.outgroup else 'none'}",
    ]
    if (
        settings.biological_outgroups
        or settings.rooting_reference
        or settings.mrbayes_outgroup_policy
    ):
        rooting_kind = (
            "taxon"
            if len(settings.rooting_reference) == 1
            else "outgroup_clade"
            if len(settings.rooting_reference) > 1
            else "none"
        )
        lines.extend(
            [
                "biological outgroups: "
                + (" ".join(settings.biological_outgroups) or "none"),
                f"rooting reference kind: {rooting_kind}",
                "rooting reference: "
                + (" ".join(settings.rooting_reference) or "none"),
                "MrBayes outgroup command: "
                + (settings.outgroup[0] if len(settings.outgroup) == 1 else "omitted"),
                f"MrBayes outgroup policy: {settings.mrbayes_outgroup_policy or 'not recorded'}",
            ]
        )
    lines.extend(
        [
            "partition models: " + "; ".join(settings.partition_models),
            f"prset: {settings.prset}",
            f"unlink: {' '.join(settings.unlink) if settings.unlink else 'none'}",
            f"ratepr: {settings.ratepr}",
            f"log filename: {settings.log_filename}",
            f"input matrix: {input_matrix}",
            f"partition file: {partition_file}",
            f"concat info: {info_file}",
            f"output NEXUS: {full_nexus_file}",
            f"output MrBayes block: {block_file}",
            "",
        ]
    )
    return "\n".join(lines)


def make_mrbayes_safe_taxon_name(name: str) -> str:
    """Create a conservative MrBayes/NEXUS taxon token."""
    cleaned = re.sub(r"[^A-Za-z0-9_.]+", "_", name.strip())
    cleaned = UNDERSCORE_RE.sub("_", cleaned).strip("_.")
    if not cleaned:
        cleaned = "Taxon"
    if not re.match(r"^[A-Za-z_]", cleaned):
        cleaned = f"T_{cleaned}"
    if not NEXUS_SAFE_TOKEN_RE.fullmatch(cleaned):
        cleaned = clean_header(cleaned).replace("_", "_")
    return cleaned


def make_unique_taxon_names(names: Iterable[str]) -> dict[str, str]:
    """Map original taxon names to unique safe names."""
    used: set[str] = set()
    mapping: dict[str, str] = {}
    for original in names:
        base = make_mrbayes_safe_taxon_name(original)
        candidate = base
        index = 2
        while candidate in used:
            candidate = f"{base}_{index}"
            index += 1
        used.add(candidate)
        mapping[original] = candidate
    return mapping


def make_checked_nexus_path(input_nexus: Path) -> Path:
    """Return the non-destructive checked NEXUS output path."""
    if input_nexus.stem.endswith("_checked"):
        return input_nexus.with_name(f"{input_nexus.stem}_rerun{input_nexus.suffix}")
    return input_nexus.with_name(f"{input_nexus.stem}_checked{input_nexus.suffix}")


def write_taxon_name_mapping(
    mapping: dict[str, str],
    output_path: Path | None = None,
) -> Path:
    """Write original-to-safe taxon name mapping."""
    output_path = output_path or MRBAYES_TAXON_MAPPING_FILE
    rows = [
        {"old_taxon": original, "safe_taxon": safe_name, "changed": "yes" if original != safe_name else "no"}
        for original, safe_name in mapping.items()
    ]
    output_path.parent.mkdir(parents=True, exist_ok=True)
    write_tsv(output_path, rows, ["old_taxon", "safe_taxon", "changed"])
    return output_path


def find_nexus_data_block(text: str) -> re.Match[str] | None:
    """Find a DATA or CHARACTERS block in a NEXUS file."""
    return re.search(r"(?is)\bbegin\s+(?:data|characters)\s*;(.+?)\bend\s*;", text)


def parse_nexus_dimensions(block_text: str) -> tuple[int | None, int | None]:
    """Parse ntax/nchar from a NEXUS data block."""
    dimensions_match = re.search(
        r"(?is)\bdimensions\b[^;]*\bntax\s*=\s*(\d+)[^;]*\bnchar\s*=\s*(\d+)[^;]*;",
        block_text,
    )
    if dimensions_match:
        return int(dimensions_match.group(1)), int(dimensions_match.group(2))
    return None, None


def split_nexus_matrix_row(line: str) -> tuple[str, str] | None:
    """Split one NEXUS matrix row into taxon and sequence."""
    stripped = line.strip().rstrip(";").strip()
    if not stripped:
        return None
    if stripped.startswith("["):
        return None
    if stripped.startswith("'"):
        index = 1
        label_parts: list[str] = []
        while index < len(stripped):
            char = stripped[index]
            if char == "'":
                if index + 1 < len(stripped) and stripped[index + 1] == "'":
                    label_parts.append("'")
                    index += 2
                    continue
                index += 1
                break
            label_parts.append(char)
            index += 1
        sequence = "".join(stripped[index:].split())
        return ("".join(label_parts), sequence) if sequence else None
    parts = stripped.split(maxsplit=1)
    if len(parts) != 2:
        return None
    return parts[0], "".join(parts[1].split())


def parse_nexus_matrix_records(block_text: str) -> tuple[list[FastaRecord], list[str]]:
    """Parse the matrix block and return records plus non-fatal parsing notes."""
    matrix_match = re.search(r"(?is)\bmatrix\b(.+?);", block_text)
    if matrix_match is None:
        return [], ["No MATRIX section was found in the NEXUS data block."]
    records: list[FastaRecord] = []
    notes: list[str] = []
    for line_number, raw_line in enumerate(matrix_match.group(1).splitlines(), start=1):
        parsed = split_nexus_matrix_row(raw_line)
        if parsed is None:
            if raw_line.strip() and not raw_line.strip().startswith("["):
                notes.append(f"Matrix line {line_number} could not be parsed: {raw_line.strip()}")
            continue
        taxon, sequence = parsed
        records.append(FastaRecord(taxon, sequence.upper()))
    return records, notes


def find_illegal_sequence_positions(sequence: str) -> list[tuple[int, str]]:
    """Return one-based positions of characters outside the DNA ambiguity alphabet."""
    return [
        (index, char)
        for index, char in enumerate(sequence.upper(), start=1)
        if char not in ALLOWED_DNA_CHARS
    ]


def validate_mrbayes_sequences(records: list[FastaRecord]) -> list[str]:
    """Check sequence lengths and DNA symbols for MrBayes."""
    messages: list[str] = []
    lengths = sorted({len(record.sequence) for record in records})
    if len(lengths) > 1:
        messages.append(f"NEXUS matrix sequences are not equal length: {', '.join(str(length) for length in lengths)}")
    for record in records:
        illegal_positions = find_illegal_sequence_positions(record.sequence)
        for position, char in illegal_positions[:10]:
            messages.append(f"Illegal DNA character in taxon {record.header}, position {position}: {char}")
        if len(illegal_positions) > 10:
            messages.append(f"Taxon {record.header} has {len(illegal_positions) - 10} more illegal characters.")
    return messages


def check_nexus_charsets(text: str, nchar: int) -> tuple[list[str], list[str]]:
    """Check charset ranges and applyto indices in a MrBayes NEXUS file."""
    warnings: list[str] = []
    errors: list[str] = []
    charset_matches = list(
        re.finditer(r"(?is)\bcharset\s+([A-Za-z0-9_.]+)\s*=\s*(\d+)\s*-\s*(\d+)\s*;", text)
    )
    covered: dict[int, str] = {}
    for match in charset_matches:
        name = match.group(1)
        start = int(match.group(2))
        end = int(match.group(3))
        if start < 1 or end < start:
            errors.append(f"Invalid CHARSET range for {name}: {start}-{end}")
            continue
        if end > nchar:
            errors.append(f"CHARSET {name} exceeds nchar={nchar}: {start}-{end}")
        for position in range(start, min(end, nchar) + 1):
            if position in covered:
                errors.append(f"CHARSET overlap at position {position}: {covered[position]} and {name}")
                break
            covered[position] = name
    if charset_matches:
        missing = [position for position in range(1, nchar + 1) if position not in covered]
        if missing:
            warnings.append(f"CHARSET ranges are not continuous; first missing position: {missing[0]}")
    applyto_indices = [int(value) for value in re.findall(r"(?is)\bapplyto\s*=\s*\((\d+)\)", text)]
    partition_count = len(charset_matches)
    for index in applyto_indices:
        if partition_count and index > partition_count:
            errors.append(f"applyto=({index}) exceeds partition count {partition_count}.")
    if partition_count and applyto_indices:
        missing_applyto = sorted(set(range(1, partition_count + 1)) - set(applyto_indices))
        if missing_applyto:
            warnings.append(f"No lset/prset applyto entry found for partition(s): {', '.join(map(str, missing_applyto))}")
    return warnings, errors


def check_mrbayes_block(text: str) -> tuple[list[str], list[str]]:
    """Check required MrBayes block commands and their order."""
    warnings: list[str] = []
    errors: list[str] = []
    block_match = re.search(r"(?is)\bbegin\s+mrbayes\s*;(.+?)\bend\s*;", text)
    if block_match is None:
        errors.append("Missing 'begin mrbayes;' block.")
        return warnings, errors
    block = block_match.group(1)
    lower = block.lower()
    required = ["mcmcp", "mcmc", "sump", "sumt"]
    for keyword in required:
        if re.search(rf"\b{keyword}\b", lower) is None:
            if keyword == "sump":
                warnings.append("Missing 'sump'; ARKHE can still run MrBayes, but sump is useful for parameter summaries.")
            else:
                errors.append(f"Missing required MrBayes command: {keyword}")
    mcmcp_index = lower.find("mcmcp")
    mcmc_index = lower.find("mcmc")
    if mcmcp_index >= 0 and mcmc_index >= 0 and mcmcp_index > mcmc_index:
        errors.append("'mcmcp' should appear before 'mcmc'.")
    for outgroup_value in re.findall(r"(?is)\boutgroup\s+([^;]+);", block):
        taxon_tokens = outgroup_value.strip().split()
        if len(taxon_tokens) != 1:
            errors.append(
                "MrBayes 3.2 outgroup accepts exactly one taxon; "
                "multiple biological outgroups must not be joined in this command."
            )
    return warnings, errors


def add_missing_sump_if_possible(text: str) -> str:
    """Add a sump command before sumt when a burnin value can be inferred."""
    if re.search(r"(?is)\bsump\b", text):
        return text
    sumt_match = re.search(r"(?is)(\bsumt\b[^;]*\bburnin\s*=\s*(\d+)[^;]*;)", text)
    if sumt_match is None:
        return text
    burnin = sumt_match.group(2)
    return text[: sumt_match.start()] + f"sump burnin={burnin};\n    " + text[sumt_match.start() :]


def replace_taxon_references(text: str, mapping: dict[str, str]) -> str:
    """Replace taxon labels in non-matrix NEXUS commands when safe names changed."""
    updated = text
    for original, safe_name in sorted(mapping.items(), key=lambda item: len(item[0]), reverse=True):
        if original == safe_name:
            continue
        updated = updated.replace(quote_nexus_label(original), safe_name)
        updated = updated.replace(original, safe_name)
    return updated


def prepare_mrbayes_checked_nexus(
    input_nexus: Path,
    checked_path: Path | None = None,
    mapping_path: Path | None = None,
) -> dict[str, object]:
    """Create a checked MrBayes NEXUS file without overwriting the input."""
    if not input_nexus.is_file():
        raise FileNotFoundError(f"MrBayes NEXUS file not found: {input_nexus}")
    checked_path = checked_path or make_checked_nexus_path(input_nexus)
    mapping_path = mapping_path or input_nexus.parent / MRBAYES_TAXON_MAPPING_FILE.name
    original_text = input_nexus.read_text(encoding="utf-8-sig", errors="replace")
    warnings: list[str] = []
    errors: list[str] = []

    text = original_text
    if not text.lstrip().upper().startswith("#NEXUS"):
        warnings.append("Input did not start with #NEXUS; added #NEXUS to the checked file.")
        text = "#NEXUS\n" + text

    data_match = find_nexus_data_block(text)
    if data_match is None:
        raise ValueError("NEXUS safety check failed: missing begin data; or begin characters; block.")

    block_text = data_match.group(1)
    declared_ntax, declared_nchar = parse_nexus_dimensions(block_text)
    if not re.search(r"(?is)\bformat\b[^;]*\bdatatype\s*=\s*dna\b", block_text):
        warnings.append("FORMAT did not explicitly contain datatype=dna; checked file writes datatype=dna.")

    records, parse_notes = parse_nexus_matrix_records(block_text)
    warnings.extend(parse_notes)
    if not records:
        raise ValueError("NEXUS safety check failed: no matrix records were parsed.")

    sequence_errors = validate_mrbayes_sequences(records)
    if sequence_errors:
        errors.extend(sequence_errors)
    actual_ntax = len(records)
    actual_nchar = len(records[0].sequence) if records else 0
    if declared_ntax is not None and declared_ntax != actual_ntax:
        warnings.append(f"ntax mismatch: declared {declared_ntax}, matrix has {actual_ntax}; checked file uses {actual_ntax}.")
    if declared_nchar is not None and declared_nchar != actual_nchar:
        warnings.append(f"nchar mismatch: declared {declared_nchar}, matrix has {actual_nchar}; checked file uses {actual_nchar}.")

    mapping = make_unique_taxon_names(record.header for record in records)
    safe_records = [FastaRecord(mapping[record.header], record.sequence) for record in records]
    changed_taxa = {old: new for old, new in mapping.items() if old != new}
    if changed_taxa:
        warnings.append(f"Renamed {len(changed_taxa)} unsafe taxon name(s); see {mapping_path}.")
    write_taxon_name_mapping(mapping, mapping_path)

    checked_data_block = format_nexus_data_block(safe_records, actual_ntax, actual_nchar).strip()
    text_before = text[: data_match.start()]
    if text_before.strip():
        checked_data_block = re.sub(r"(?is)^#NEXUS\s*", "", checked_data_block).lstrip()
    text_after = text[data_match.end() :]
    text_after = replace_taxon_references(text_after, mapping)
    rebuilt_text = text_before.rstrip() + "\n" + checked_data_block + "\n" + text_after.lstrip()
    rebuilt_text = add_missing_sump_if_possible(rebuilt_text)

    charset_warnings, charset_errors = check_nexus_charsets(rebuilt_text, actual_nchar)
    block_warnings, block_errors = check_mrbayes_block(rebuilt_text)
    warnings.extend(charset_warnings)
    warnings.extend(block_warnings)
    errors.extend(charset_errors)
    errors.extend(block_errors)

    if errors:
        details = "\n".join(f"- {message}" for message in errors[:20])
        raise ValueError(
            translate("MrBayes NEXUS safety check failed.\nFile: {}\n{}\nCheck taxon names, NEXUS data/matrix, CHARSET partitions, burnin and the order of mcmcp/mcmc/sump/sumt.").format(input_nexus, details)
        )

    checked_path.parent.mkdir(parents=True, exist_ok=True)
    write_text(checked_path, rebuilt_text.rstrip() + "\n")
    return {
        "checked_nexus": checked_path,
        "mapping": mapping_path,
        "warnings": warnings,
        "changed_taxa": changed_taxa,
    }


def generate_mrbayes_nexus_files(
    settings: AnalysisConfig,
    input_matrix: Path | None = None,
    partition_file: Path | None = None,
    info_file: Path | None = None,
    output_dir: Path | None = None,
) -> dict[str, Path]:
    """Generate a MrBayes block, full NEXUS matrix, and run summary."""
    input_matrix = input_matrix or CONCAT_FASTA_FILE
    partition_file = partition_file or CONCAT_PARTITIONS_TXT_FILE
    info_file = info_file or CONCAT_INFO_FILE
    output_dir = output_dir or MRBAYES_DIR
    for input_path in [input_matrix, partition_file, info_file]:
        if not input_path.is_file():
            raise FileNotFoundError(f"Required input file not found: {input_path}")

    if len(settings.outgroup) > 1:
        settings = settings.with_taxa_metadata(
            biological_outgroups=settings.biological_outgroups or settings.outgroup,
            rooting_reference=settings.rooting_reference,
            command_outgroup=(),
            policy=(
                settings.mrbayes_outgroup_policy
                or "multiple biological outgroups require post-inference rooting; "
                "omit MrBayes outgroup command"
            ),
        )

    records, ntax, nchar = read_combined_alignment(input_matrix)
    safe_records, taxon_name_changes = records_with_safe_taxon_headers(records)
    taxon_name_map = {record.header: safe_record.header for record, safe_record in zip(records, safe_records)}
    if taxon_name_changes:
        append_header_cleaning_map(
            output_dir.parent / CLEANED_DIR.name / HEADER_MAP_FILE.name,
            "combined_multigene",
            taxon_name_changes,
        )
    records = safe_records
    if len(settings.outgroup) == 1:
        settings = settings.with_outgroup(
            taxon_name_map.get(outgroup, clean_header(outgroup))
            for outgroup in settings.outgroup
        )
    partitions = parse_partitions_txt(partition_file)
    validate_partitions_against_alignment(partitions, nchar)

    output_dir.mkdir(parents=True, exist_ok=True)
    block_path = output_dir / MRBAYES_BLOCK_FILE.name
    full_nexus_path = output_dir / MRBAYES_FULL_NEXUS_FILE.name
    summary_path = output_dir / MRBAYES_SUMMARY_FILE.name
    mapping_path = output_dir / MRBAYES_TAXON_MAPPING_FILE.name

    mrbayes_block = format_mrbayes_block(partitions, settings)
    full_nexus = format_nexus_data_block(records, ntax, nchar) + "\n" + mrbayes_block

    write_text(block_path, mrbayes_block)
    write_text(full_nexus_path, full_nexus)
    write_taxon_name_mapping(taxon_name_map, mapping_path)
    checked_result = prepare_mrbayes_checked_nexus(full_nexus_path, mapping_path=mapping_path)
    write_taxon_name_mapping(taxon_name_map, mapping_path)
    write_text(
        summary_path,
        format_mrbayes_summary(settings, input_matrix, partition_file, info_file, block_path, full_nexus_path),
    )

    return {
        "block": block_path,
        "nexus": full_nexus_path,
        "checked_nexus": checked_result["checked_nexus"],
        "mapping": mapping_path,
        "summary": summary_path,
    }


def is_mrbayes_archive_file(path: Path, input_filename: str = MRBAYES_FULL_NEXUS_FILE.name) -> bool:
    """Return whether a file should be preserved in the MrBayes keep directory."""
    name = path.name
    if name == input_filename:
        return True
    if name in {"BI_log.txt", "BI log.txt", "log.txt", MRBAYES_TAXON_MAPPING_FILE.name}:
        return True
    if name.endswith("_checked.nex"):
        return True
    if name.endswith(".con.tre") or name.endswith(".mcmc"):
        return True
    return bool(re.search(r"\.run\d+\.[pt]$", name, flags=re.IGNORECASE))


def collect_mrbayes_archive_files(
    run_dir: Path | None = None,
    input_nexus: Path | None = None,
) -> list[Path]:
    """Collect MrBayes input, tree, trace, parameter, and log files for archiving."""
    run_dir = run_dir or MRBAYES_DIR
    input_nexus = input_nexus or MRBAYES_FULL_NEXUS_FILE
    if not run_dir.is_dir():
        return []

    archive_files: list[Path] = []
    for path in run_dir.iterdir():
        if path.is_file() and is_mrbayes_archive_file(path, input_nexus.name):
            archive_files.append(path)

    return sorted(archive_files, key=lambda item: item.name.lower())


def archive_mrbayes_results(
    run_dir: Path | None = None,
    keep_dir: Path | None = None,
    input_nexus: Path | None = None,
) -> list[Path]:
    """Copy important MrBayes files into the keep directory and return destination paths."""
    run_dir = run_dir or MRBAYES_DIR
    keep_dir = keep_dir or MRBAYES_KEEP_DIR
    input_nexus = input_nexus or MRBAYES_FULL_NEXUS_FILE
    keep_dir.mkdir(parents=True, exist_ok=True)
    archived_paths: list[Path] = []
    for source_path in collect_mrbayes_archive_files(run_dir, input_nexus):
        destination_path = keep_dir / source_path.name
        shutil.copy2(source_path, destination_path)
        archived_paths.append(destination_path)
    return archived_paths


def first_int_match(text: str, key: str) -> int | None:
    """Find the first integer value written as key=value, key: value, or key value."""
    patterns = [
        rf"\b{re.escape(key)}\b\s*=\s*(\d+)",
        rf"\b{re.escape(key)}\b\s*:\s*(\d+)",
        rf"\b{re.escape(key)}\b\s+(\d+)",
    ]
    for pattern in patterns:
        match = re.search(pattern, text, flags=re.IGNORECASE)
        if match:
            return int(match.group(1))
    return None


def first_float_match(text: str, patterns: list[str]) -> float | None:
    """Find the first floating-point value for one of the supplied regex patterns."""
    for pattern in patterns:
        match = re.search(pattern, text, flags=re.IGNORECASE)
        if match:
            return float(match.group(1))
    return None


def parse_mrbayes_stats_text(text: str) -> MrBayesRunStats:
    """Parse run settings and convergence values from MrBayes log-like text."""
    return MrBayesRunStats(
        ngen=first_int_match(text, "ngen"),
        samplefreq=first_int_match(text, "samplefreq"),
        nchains=first_int_match(text, "nchains"),
        nruns=first_int_match(text, "nruns"),
        burnin=first_int_match(text, "burnin"),
        asdsf=first_float_match(
            text,
            [
                rf"average\s+standard\s+deviation\s+of\s+split\s+frequencies\b.*?[:=]\s*{FLOAT_VALUE_RE}",
                rf"\bASDSF\b\s*[:=]\s*{FLOAT_VALUE_RE}",
            ],
        ),
        average_psrf=first_float_match(
            text,
            [
                rf"\baverage\s+PSRF\b.*?[:=]\s*{FLOAT_VALUE_RE}",
                rf"\bavg\.?\s+PSRF\b.*?[:=]\s*{FLOAT_VALUE_RE}",
            ],
        ),
        maximum_psrf=first_float_match(
            text,
            [
                rf"\bmaximum\s+PSRF\b.*?[:=]\s*{FLOAT_VALUE_RE}",
                rf"\bmax\.?\s+PSRF\b.*?[:=]\s*{FLOAT_VALUE_RE}",
            ],
        ),
        minimum_ess=first_float_match(
            text,
            [
                rf"\bminimum\s+ESS\b.*?[:=]\s*{FLOAT_VALUE_RE}",
                rf"\bmin\.?\s+ESS\b.*?[:=]\s*{FLOAT_VALUE_RE}",
            ],
        ),
        average_ess=first_float_match(
            text,
            [
                rf"\baverage\s+ESS\b.*?[:=]\s*{FLOAT_VALUE_RE}",
                rf"\bavg\.?\s+ESS\b.*?[:=]\s*{FLOAT_VALUE_RE}",
            ],
        ),
    )


def merge_mrbayes_stats(left: MrBayesRunStats, right: MrBayesRunStats) -> MrBayesRunStats:
    """Merge parsed stats, keeping earlier non-empty values first."""
    return MrBayesRunStats(
        ngen=left.ngen if left.ngen is not None else right.ngen,
        samplefreq=left.samplefreq if left.samplefreq is not None else right.samplefreq,
        nchains=left.nchains if left.nchains is not None else right.nchains,
        nruns=left.nruns if left.nruns is not None else right.nruns,
        burnin=left.burnin if left.burnin is not None else right.burnin,
        asdsf=left.asdsf if left.asdsf is not None else right.asdsf,
        average_psrf=left.average_psrf if left.average_psrf is not None else right.average_psrf,
        maximum_psrf=left.maximum_psrf if left.maximum_psrf is not None else right.maximum_psrf,
        minimum_ess=left.minimum_ess if left.minimum_ess is not None else right.minimum_ess,
        average_ess=left.average_ess if left.average_ess is not None else right.average_ess,
    )


def parse_mrbayes_stats_files(paths: Iterable[Path]) -> MrBayesRunStats:
    """Parse MrBayes settings and convergence values from existing output files."""
    stats = MrBayesRunStats()
    for path in paths:
        if not path.is_file():
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        stats = merge_mrbayes_stats(stats, parse_mrbayes_stats_text(text))
    return stats


def format_optional_value(value: int | float | None) -> str:
    """Format optional numeric values for human-readable summaries."""
    return "not found" if value is None else str(value)


def assess_mcmc_convergence(stats: MrBayesRunStats) -> MCMCConvergenceAssessment:
    """Assess convergence separately from whether MrBayes exited normally."""
    reasons: list[str] = []
    missing: list[str] = []
    if stats.asdsf is None:
        missing.append("ASDSF")
    elif stats.asdsf >= 0.01:
        reasons.append(f"ASDSF {stats.asdsf} is not below 0.01.")
    psrf = stats.maximum_psrf if stats.maximum_psrf is not None else stats.average_psrf
    if psrf is None:
        missing.append("PSRF")
    elif not 0.98 <= psrf <= 1.02:
        reasons.append(f"PSRF {psrf} is outside 0.98-1.02.")
    ess = stats.minimum_ess if stats.minimum_ess is not None else stats.average_ess
    if ess is None:
        missing.append("ESS")
    elif ess < 200:
        reasons.append(f"ESS {ess} is below 200.")
    if reasons:
        return MCMCConvergenceAssessment("not_converged", tuple(reasons + ([f"Missing: {', '.join(missing)}."] if missing else [])))
    if missing:
        return MCMCConvergenceAssessment("indeterminate", (f"Missing convergence metric(s): {', '.join(missing)}.",))
    return MCMCConvergenceAssessment("converged", ())


def format_mrbayes_run_summary(
    input_nexus: Path,
    archived_paths: list[Path],
    stats: MrBayesRunStats,
) -> str:
    """Format the post-run MrBayes convergence and archive summary."""
    tree_files = [path for path in archived_paths if path.name.endswith(".con.tre")]
    tree_text = ", ".join(str(path) for path in tree_files) if tree_files else "not found"
    convergence = assess_mcmc_convergence(stats)

    lines = [
        "MrBayes run summary",
        "",
        f"input file: {input_nexus}",
        f"output tree file: {tree_text}",
        "",
        "Parsed run settings:",
        f"ngen: {format_optional_value(stats.ngen)}",
        f"samplefreq: {format_optional_value(stats.samplefreq)}",
        f"nchains: {format_optional_value(stats.nchains)}",
        f"nruns: {format_optional_value(stats.nruns)}",
        f"burnin: {format_optional_value(stats.burnin)}",
        "",
        "Parsed convergence values:",
        f"ASDSF: {format_optional_value(stats.asdsf)}",
        f"average PSRF: {format_optional_value(stats.average_psrf)}",
        f"maximum PSRF: {format_optional_value(stats.maximum_psrf)}",
        f"minimum ESS: {format_optional_value(stats.minimum_ess)}",
        f"average ESS: {format_optional_value(stats.average_ess)}",
        f"convergence state: {convergence.state}",
        *[f"convergence reason: {reason}" for reason in convergence.reasons],
        "",
        "Convergence notes:",
        "- ASDSF < 0.01 is usually good.",
        "- PSRF close to 1 is usually good.",
        "- Parsed ESS >= 200 is used as a screening threshold when present.",
        "- Check the .p and .t traces in Tracer before interpreting the tree.",
        "- This script does not automatically judge taxonomic conclusions.",
        "",
    ]
    return "\n".join(lines)


def write_mrbayes_run_summary(
    input_nexus: Path,
    archived_paths: list[Path],
    stats: MrBayesRunStats,
    summary_path: Path | None = None,
) -> Path:
    """Write the post-run MrBayes summary file."""
    summary_path = summary_path or MRBAYES_RUN_SUMMARY_FILE
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    write_text(summary_path, format_mrbayes_run_summary(input_nexus, archived_paths, stats))
    return summary_path


MAFFT_STRATEGY_ARGS: dict[str, list[str]] = {
    "auto": ["--auto"],
    "ginsi": ["--globalpair", "--maxiterate", "1000"],
    "linsi": ["--localpair", "--maxiterate", "1000"],
    "einsi": ["--genafpair", "--maxiterate", "1000"],
}


CLIPKIT_MODES = {"kpic-gappy", "gappy", "kpic", "smart-gap"}


def mafft_available() -> bool:
    """Return whether the MAFFT executable is available on PATH."""
    return command_is_available(get_configured_tool_command("mafft_command", "mafft"))


def clipkit_available() -> bool:
    """Return whether the ClipKIT executable is available on PATH."""
    return command_is_available(get_configured_tool_command("trim_command", "clipkit"))


def find_iqtree_executable() -> str | None:
    """Return the preferred IQ-TREE executable name available on PATH."""
    configured = get_configured_tool_command("iqtree_command", detect_default_iqtree_command())
    if command_is_available(configured):
        return configured
    for executable in ("iqtree3", "iqtree2", "iqtree"):
        if shutil.which(executable):
            return executable
    return None


def iqtree_is_single_core(executable: str) -> bool:
    """Detect a sequential IQ-TREE build from its own version banner."""
    version = probe_tool_version(executable).casefold()
    return "single-core" in version or "sequential version" in version


def build_iqtree_command(settings: IqtreeRunSettings) -> list[str]:
    """Build an IQ-TREE command from validated settings."""
    command = [*split_command_text(settings.executable), "-s", str(settings.alignment_path), "-st", settings.sequence_type]
    if settings.partition_path is not None:
        command.extend(["-p", str(settings.partition_path)])
    command.extend(settings.model_args)
    command.extend(settings.bootstrap_args)
    if settings.use_bnni:
        command.append("-bnni")
    if settings.threads:
        command.extend(["-T", settings.threads])
    if settings.extra_args:
        command.extend(settings.extra_args)
    command.extend(["--prefix", settings.prefix])
    if settings.redo:
        command.append("-redo")
    return command


def iqtree_keep_file(path: Path, prefix: str) -> bool:
    """Return True for IQ-TREE outputs that should be copied into keep/."""
    if not path.name.startswith(prefix):
        return False
    keep_suffixes = (
        ".treefile",
        ".contree",
        ".iqtree",
        ".log",
        ".ckp.gz",
        ".model.gz",
        ".best_model.nex",
    )
    return path.name.endswith(keep_suffixes)


def collect_iqtree_output_files(run_dir: Path, prefix: str) -> list[Path]:
    """Collect files produced by an IQ-TREE run prefix."""
    if not run_dir.is_dir():
        return []
    return sorted(
        [path for path in run_dir.iterdir() if path.is_file() and path.name.startswith(prefix)],
        key=lambda path: path.name.lower(),
    )


def archive_iqtree_results(
    run_dir: Path | None = None,
    prefix: str = "ML_multigene",
    keep_dir: Path | None = None,
    intermediate_dir: Path | None = None,
) -> dict[str, list[Path]]:
    """Copy IQ-TREE outputs into keep/ and intermediate/ folders."""
    run_dir = run_dir or IQTREE_DIR
    keep_dir = keep_dir or IQTREE_KEEP_DIR
    intermediate_dir = intermediate_dir or IQTREE_INTERMEDIATE_DIR
    keep_dir.mkdir(parents=True, exist_ok=True)
    intermediate_dir.mkdir(parents=True, exist_ok=True)
    archived = {"keep": [], "intermediate": []}
    for source_path in collect_iqtree_output_files(run_dir, prefix):
        target_group = "keep" if iqtree_keep_file(source_path, prefix) else "intermediate"
        destination_dir = keep_dir if target_group == "keep" else intermediate_dir
        destination_path = destination_dir / source_path.name
        shutil.copy2(source_path, destination_path)
        archived[target_group].append(destination_path)
    return archived


def assess_external_run(
    tool_name: str,
    returncode: int,
    expected_outputs: Iterable[Path],
    log_paths: Iterable[Path],
    completion_markers: Iterable[str],
) -> ExternalRunAssessment:
    """Require exit zero, non-empty outputs, and a normal-completion log marker."""
    messages: list[str] = []
    if returncode != 0:
        messages.append(f"{tool_name} returned non-zero exit code: {returncode}")
    outputs = list(expected_outputs)
    for path in outputs:
        if not path.is_file():
            messages.append(f"Missing expected {tool_name} output: {path}")
        elif path.stat().st_size == 0:
            messages.append(f"Expected {tool_name} output is empty: {path}")
    logs = list(dict.fromkeys(log_paths))
    readable_logs: list[str] = []
    for path in logs:
        if not path.is_file():
            messages.append(f"Missing {tool_name} log: {path}")
        elif path.stat().st_size == 0:
            messages.append(f"{tool_name} log is empty: {path}")
        else:
            readable_logs.append(path.read_text(encoding="utf-8", errors="replace"))
    marker_values = [marker for marker in completion_markers if marker]
    combined_log = "\n".join(readable_logs).lower()
    if not marker_values or not any(marker.lower() in combined_log for marker in marker_values):
        messages.append(
            f"No normal-completion marker was found in the {tool_name} log; expected one of: "
            + ", ".join(marker_values)
        )
    return ExternalRunAssessment(not messages, messages)


def assess_iqtree_outputs(run_dir: Path, prefix: str, returncode: int) -> ExternalRunAssessment:
    """Check whether IQ-TREE appears to have produced the expected outputs."""
    treefile = run_dir / f"{prefix}.treefile"
    iqtree_file = run_dir / f"{prefix}.iqtree"
    log_file = run_dir / f"{prefix}.log"
    return assess_external_run(
        "IQ-TREE",
        returncode,
        [treefile, iqtree_file, log_file],
        [log_file, run_dir / f"{prefix}.runner.log"],
        ["Analysis results written to", "Total wall-clock time used", "Date and Time:"],
    )


def format_iqtree_summary(
    settings: IqtreeRunSettings,
    command: list[str],
    returncode: int | None,
    assessment: ExternalRunAssessment | None,
    archived: dict[str, list[Path]] | None,
) -> str:
    """Format the IQ-TREE run summary."""
    archived = archived or {"keep": [], "intermediate": []}
    lines = [
        "IQ-TREE run summary",
        "",
        f"command: {format_command(command)}",
        f"preset: {settings.preset_name}",
        f"alignment: {settings.alignment_path}",
        f"sequence type: {settings.sequence_type}",
        f"partition/model file: {settings.partition_path if settings.partition_path is not None else 'none'}",
        f"model: {settings.model_description or (' '.join(settings.model_args) if settings.model_args else 'existing/none')}",
        f"model args: {' '.join(settings.model_args) if settings.model_args else 'none'}",
        f"bootstrap type: {settings.bootstrap_type}",
        f"bootstrap count: {settings.bootstrap_count}",
        f"bootstrap args: {' '.join(settings.bootstrap_args) if settings.bootstrap_args else 'none'}",
        f"bnni: {'yes' if settings.use_bnni else 'no'}",
        f"prefix: {settings.prefix}",
        f"threads: {settings.threads or 'not set'}",
        f"extra args: {' '.join(settings.extra_args) if settings.extra_args else 'none'}",
        f"redo: {settings.redo}",
        f"return code: {returncode if returncode is not None else 'dry-run; not executed'}",
        "",
        "Output assessment:",
    ]
    if assessment is None:
        lines.append("- dry-run only; IQ-TREE was not executed")
    elif assessment.success:
        lines.append("- expected IQ-TREE outputs found")
    else:
        lines.extend(f"- {message}" for message in assessment.messages)
        lines.append(f"- Check log for full stdout/stderr: {Path(IQTREE_DIR) / f'{settings.prefix}.runner.log'}")
    lines.extend(["", "Archived keep files:"])
    keep_files = archived.get("keep", [])
    if keep_files:
        lines.extend(f"- {path}" for path in keep_files)
    else:
        lines.append("- none")
    lines.extend(["", "Archived intermediate files:"])
    intermediate_files = archived.get("intermediate", [])
    if intermediate_files:
        lines.extend(f"- {path}" for path in intermediate_files)
    else:
        lines.append("- none")
    return "\n".join(lines).rstrip() + "\n"


def write_iqtree_summary(
    settings: IqtreeRunSettings,
    command: list[str],
    returncode: int | None,
    assessment: ExternalRunAssessment | None,
    archived: dict[str, list[Path]] | None,
    summary_path: Path | None = None,
) -> Path:
    """Write iqtree_summary.txt."""
    summary_path = summary_path or IQTREE_SUMMARY_FILE
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    write_text(summary_path, format_iqtree_summary(settings, command, returncode, assessment, archived))
    return summary_path


def mafft_adjustdirectionaccurately_supported() -> bool:
    """Return whether this MAFFT build advertises --adjustdirectionaccurately."""
    if not mafft_available():
        return False
    command = [*split_command_text(get_configured_tool_command("mafft_command", "mafft")), "--help"]
    try:
        completed = subprocess.run(
            command,
            text=True,
            capture_output=True,
            check=False,
            timeout=15,
        )
    except (OSError, subprocess.TimeoutExpired):
        return False
    help_text = f"{completed.stdout}\n{completed.stderr}"
    return "--adjustdirectionaccurately" in help_text


def build_mafft_command(
    input_path: Path,
    strategy_args: list[str],
    adjust_direction: str | None = None,
    tool_command: str = "mafft",
) -> list[str]:
    """Build a MAFFT command; callers capture stdout into the output FASTA."""
    command = split_command_text(tool_command)
    if adjust_direction:
        command.append(adjust_direction)
    command.extend(strategy_args)
    command.append(str(input_path))
    return command


def build_clipkit_command(
    input_path: Path,
    output_path: Path,
    mode: str = "kpic-gappy",
    custom_args: list[str] | None = None,
    tool_command: str = "clipkit",
    codon_aware: bool = False,
) -> list[str]:
    """Build a ClipKIT command with a fixed output path."""
    command = [*split_command_text(tool_command), str(input_path)]
    if custom_args is None:
        if mode not in CLIPKIT_MODES:
            raise ValueError(f"Unsupported ClipKIT mode: {mode}")
        command.extend(["-m", mode])
    else:
        command.extend(custom_args)
    if codon_aware:
        if "--codon" not in command:
            command.append("--codon")
        if "--log" not in command and "-l" not in command:
            command.append("--log")
    command.extend(["-o", str(output_path)])
    return command


def gene_name_is_coi(gene_name: str) -> bool:
    """Return True for gene names that should be offered COI12 processing."""
    normalized = gene_name.upper()
    return "COI" in normalized or "COX1" in normalized


def validate_codon_alignment(
    records: list[FastaRecord],
    reading_frame: int,
    genetic_code: int,
) -> CodonAlignmentValidation:
    """Validate frame, whole-codon gaps, translation, and internal stops."""
    if not records:
        raise ValueError("Protein-coding alignment is empty.")
    if reading_frame not in {1, 2, 3}:
        raise ValueError("Reading frame must be configured as 1, 2, or 3.")
    table = genetic_code_table(genetic_code)
    lengths = {len(record.sequence) for record in records}
    if len(lengths) != 1:
        raise ValueError("Protein-coding alignment sequences are not equal length.")
    alignment_length = next(iter(lengths))
    source_offset = reading_frame - 1
    coding_length = alignment_length - source_offset
    if coding_length <= 0 or coding_length % 3 != 0:
        raise ValueError(
            f"Coding region has length {coding_length}; complete codons are required after reading-frame offset."
        )

    coding_records: list[FastaRecord] = []
    translations: dict[str, str] = {}
    for record in records:
        coding_sequence = record.sequence[source_offset:].upper().replace("U", "T")
        illegal = sorted(set(coding_sequence) - ALLOWED_DNA_CHARS)
        if illegal:
            raise ValueError(
                f"{record.header}: illegal coding-sequence characters: {''.join(illegal)}"
            )
        amino_acids: list[str] = []
        for start in range(0, coding_length, 3):
            codon = coding_sequence[start:start + 3]
            try:
                amino_acids.append(translate_codon(codon, table))
            except ValueError as error:
                codon_number = start // 3 + 1
                raise ValueError(f"{record.header}: {error} at codon {codon_number}.") from error
        informative = [index for index, amino_acid in enumerate(amino_acids) if amino_acid != "-"]
        if informative:
            terminal_index = informative[-1]
            internal_stops = [
                index + 1
                for index, amino_acid in enumerate(amino_acids)
                if amino_acid == "*" and index != terminal_index
            ]
            if internal_stops:
                raise ValueError(
                    f"{record.header}: internal stop codon(s) at coding codon(s) "
                    + ", ".join(str(index) for index in internal_stops)
                    + f" under genetic code {genetic_code}."
                )
        coding_records.append(FastaRecord(record.header, coding_sequence))
        translations[record.header] = "".join(amino_acids)

    return CodonAlignmentValidation(
        coding_records=coding_records,
        translations=translations,
        original_alignment_length=alignment_length,
        coding_length=coding_length,
        source_offset=source_offset,
        reading_frame=reading_frame,
        genetic_code=genetic_code,
    )


def detect_coding_sequence_frame(
    record: FastaRecord,
    genetic_code: int,
) -> CodingSequencePreparation:
    """Detect the unique forward reading frame without an internal stop codon."""
    sequence = record.sequence.upper().replace("U", "T")
    allowed_source_chars = set("ACGTRYSWKMBDHVN")
    illegal = sorted(set(sequence) - allowed_source_chars)
    if illegal:
        raise ValueError(
            f"{record.header}: illegal coding-sequence characters: {''.join(illegal)}"
        )
    if len(sequence) < 3:
        raise ValueError(f"{record.header}: sequence is shorter than one complete codon.")

    table = genetic_code_table(genetic_code)
    candidates: list[CodingSequencePreparation] = []
    frame_stops: dict[int, list[int]] = {}
    for reading_frame in (1, 2, 3):
        leading = reading_frame - 1
        available = sequence[leading:]
        trailing = len(available) % 3
        coding_sequence = available[:-trailing] if trailing else available
        if not coding_sequence:
            frame_stops[reading_frame] = []
            continue
        codons = tuple(
            coding_sequence[start:start + 3]
            for start in range(0, len(coding_sequence), 3)
        )
        translation = "".join(translate_codon(codon, table) for codon in codons)
        internal_stops = [
            index + 1
            for index, amino_acid in enumerate(translation)
            if amino_acid == "*" and index != len(translation) - 1
        ]
        frame_stops[reading_frame] = internal_stops
        if internal_stops:
            continue
        candidates.append(
            CodingSequencePreparation(
                header=record.header,
                source_length=len(sequence),
                reading_frame=reading_frame,
                leading_bases_removed=leading,
                trailing_bases_removed=trailing,
                coding_sequence=coding_sequence,
                codons=codons,
                translation=translation,
            )
        )

    if not candidates:
        details = "; ".join(
            f"frame {frame}: internal stop codon(s) at {','.join(str(value) for value in stops) or 'undetermined'}"
            for frame, stops in frame_stops.items()
        )
        raise ValueError(
            f"{record.header}: no stop-free forward reading frame under genetic code "
            f"{genetic_code}; {details}."
        )
    if len(candidates) != 1:
        frames = ", ".join(str(candidate.reading_frame) for candidate in candidates)
        raise ValueError(
            f"{record.header}: reading frame is ambiguous under genetic code {genetic_code}; "
            f"stop-free candidates are {frames}."
        )
    return candidates[0]


def prepare_coding_sequences(
    records: list[FastaRecord],
    genetic_code: int,
) -> list[CodingSequencePreparation]:
    """Validate coding FASTA records and detect a reading frame for every taxon."""
    if not records:
        raise ValueError("Protein-coding source FASTA is empty.")
    headers = [record.header for record in records]
    duplicates = sorted(header for header, count in Counter(headers).items() if count > 1)
    if duplicates:
        raise ValueError("Duplicate protein-coding FASTA header(s): " + ", ".join(duplicates))
    prepared = []
    for record in records:
        item = detect_coding_sequence_frame(record, genetic_code)
        # MAFFT discards '*'. Keep source and frame evidence, but align only
        # translated residues and their corresponding non-stop codons.
        if item.translation.endswith("*"):
            item = replace(item, terminal_stop_removed=item.codons[-1],
                           translation=item.translation[:-1], codons=item.codons[:-1],
                           coding_sequence=item.coding_sequence[:-3])
        prepared.append(item)
    return prepared


def back_translate_protein_alignment(
    aligned_proteins: list[FastaRecord],
    preparations: Iterable[CodingSequencePreparation],
) -> list[FastaRecord]:
    """Replace protein gaps with whole-codon gaps and restore source codons."""
    prepared_by_header = {item.header: item for item in preparations}
    aligned_headers = [record.header for record in aligned_proteins]
    if len(aligned_headers) != len(set(aligned_headers)):
        raise ValueError("Protein alignment contains duplicate FASTA headers.")
    if set(aligned_headers) != set(prepared_by_header):
        missing = sorted(set(prepared_by_header) - set(aligned_headers))
        extra = sorted(set(aligned_headers) - set(prepared_by_header))
        raise ValueError(
            "Protein MAFFT output changed the taxon set; "
            f"missing={missing or 'none'}, unexpected={extra or 'none'}."
        )
    lengths = {len(record.sequence) for record in aligned_proteins}
    if len(lengths) != 1:
        raise ValueError("Protein MAFFT output sequences are not equal length.")

    codon_records: list[FastaRecord] = []
    for record in aligned_proteins:
        prepared = prepared_by_header[record.header]
        codon_index = 0
        restored: list[str] = []
        for alignment_column, amino_acid in enumerate(record.sequence.upper(), start=1):
            if amino_acid == "-":
                restored.append("---")
                continue
            if amino_acid not in "ABCDEFGHIJKLMNOPQRSTUVWXYZ*":
                raise ValueError(
                    f"{record.header}: illegal amino-acid character {amino_acid!r} "
                    f"at protein-alignment column {alignment_column}."
                )
            if codon_index >= len(prepared.codons):
                raise ValueError(
                    f"{record.header}: protein alignment consumes more residues than the source coding sequence."
                )
            expected = prepared.translation[codon_index]
            if amino_acid != expected:
                raise ValueError(
                    f"{record.header}: protein MAFFT output changed residue {codon_index + 1} "
                    f"from {expected!r} to {amino_acid!r}."
                )
            restored.append(prepared.codons[codon_index])
            codon_index += 1
        if codon_index != len(prepared.codons):
            raise ValueError(
                f"{record.header}: protein alignment omitted {len(prepared.codons) - codon_index} "
                "source residue(s) during back-translation."
            )
        codon_records.append(FastaRecord(record.header, "".join(restored)))
    return codon_records


def codon_alignment_validation_payload(
    validation: CodonAlignmentValidation,
    preparations: Iterable[CodingSequencePreparation] = (),
) -> dict[str, object]:
    """Return the structured validation record stored in files and artifacts."""
    prepared = list(preparations)
    return {
        "passed": True,
        "record_count": len(validation.coding_records),
        "alignment_length": validation.coding_length,
        "reading_frame": validation.reading_frame,
        "genetic_code": validation.genetic_code,
        "equal_length": True,
        "length_is_multiple_of_three": validation.coding_length % 3 == 0,
        "whole_codon_gaps_only": True,
        "internal_stop_codons": False,
        "source_frame_checks": [
            {
                "taxon": item.header,
                "source_length": item.source_length,
                "source_length_modulo_three": item.source_length % 3,
                "reading_frame": item.reading_frame,
                "leading_bases_removed": item.leading_bases_removed,
                "trailing_bases_removed": item.trailing_bases_removed,
                "terminal_stop_removed": item.terminal_stop_removed,
                "coding_length": len(item.coding_sequence),
            }
            for item in prepared
        ],
    }


def build_codon_preserving_alignment(
    source_fasta: Path,
    output_dir: Path,
    gene_name: str,
    mafft_command: str = "mafft",
    strategy_args: list[str] | None = None,
    genetic_code: int | None = None,
    *,
    record_provenance: bool = True,
) -> CodonAlignmentBuildResult:
    """Translate, protein-align, and back-translate one coding nucleotide FASTA."""
    source_fasta = Path(source_fasta).expanduser().resolve()
    output_dir = Path(output_dir).expanduser().resolve()
    if not source_fasta.is_file():
        raise FileNotFoundError(f"Protein-coding source FASTA was not found: {source_fasta}")
    if not command_is_available(mafft_command):
        raise FileNotFoundError(f"MAFFT executable was not found or not runnable: {mafft_command}")
    strategy = list(strategy_args or MAFFT_STRATEGY_ARGS["auto"])
    safe_gene = safe_filename_component(gene_name)
    output_dir.mkdir(parents=True, exist_ok=True)
    amino_acid_fasta = output_dir / f"{safe_gene}_translated.fasta"
    # Do not end this protein file with ``_mafft.fasta``: that suffix is
    # reserved for nucleotide aligned_fasta discovery.
    protein_alignment_fasta = output_dir / f"{safe_gene}_protein_alignment.fasta"
    codon_alignment_fasta = output_dir / f"{safe_gene}_codon_aligned.fasta"
    frame_report = output_dir / f"{safe_gene}_codon_frames.tsv"
    validation_report = output_dir / f"{safe_gene}_codon_validation.json"
    log_path = output_dir / f"{safe_gene}_protein_mafft.log"

    source_records = parse_fasta(source_fasta)
    if genetic_code is None:
        raise ValueError(translate("code_guide"))
    preparations = prepare_coding_sequences(source_records, genetic_code)
    protein_records = [
        FastaRecord(item.header, item.translation)
        for item in preparations
    ]
    write_fasta(protein_records, [record.header for record in protein_records], amino_acid_fasta)
    write_tsv(
        frame_report,
        [
            {
                "taxon": item.header,
                "source_length": item.source_length,
                "source_length_modulo_three": item.source_length % 3,
                "reading_frame": item.reading_frame,
                "leading_bases_removed": item.leading_bases_removed,
                "trailing_bases_removed": item.trailing_bases_removed,
                "terminal_stop_removed": item.terminal_stop_removed,
                "coding_length": len(item.coding_sequence),
                "amino_acid_length": len(item.translation),
                "validation": "passed",
            }
            for item in preparations
        ],
        [
            "taxon",
            "source_length",
            "source_length_modulo_three",
            "reading_frame",
            "leading_bases_removed",
            "trailing_bases_removed",
            "terminal_stop_removed",
            "coding_length",
            "amino_acid_length",
            "validation",
        ],
    )

    command = build_mafft_command(amino_acid_fasta, strategy, None, mafft_command)
    command_text = format_stdout_command(command, protein_alignment_fasta)
    started_at = datetime.now().astimezone().isoformat(timespec="milliseconds")
    completed = subprocess.run(command, text=True, capture_output=True, check=False)
    ended_at = datetime.now().astimezone().isoformat(timespec="milliseconds")
    normal_marker = (
        "TREEWEAVER_NORMAL_COMPLETION"
        if completed.returncode == 0 and bool(completed.stdout.strip())
        else "TREEWEAVER_INCOMPLETE"
    )
    write_text(
        log_path,
        "\n".join(
            [
                f"command: {command_text}",
                f"return code: {completed.returncode}",
                "",
                "stdout:",
                completed.stdout,
                "",
                "stderr:",
                completed.stderr,
                "",
                normal_marker,
            ]
        ),
    )
    mafft_version = probe_tool_version(mafft_command)
    if completed.returncode != 0 or not completed.stdout.strip():
        if record_provenance:
            record_manifest_command(
                "MAFFT protein alignment",
                command,
                started_at,
                ended_at,
                completed.returncode,
                [amino_acid_fasta, frame_report, log_path],
                mafft_version,
            )
        raise RuntimeError(
            f"Protein MAFFT failed for {gene_name} with return code {completed.returncode}; "
            f"see {log_path}."
        )

    write_text(protein_alignment_fasta, completed.stdout)
    try:
        aligned_proteins = parse_fasta(protein_alignment_fasta)
        codon_records = back_translate_protein_alignment(aligned_proteins, preparations)
        validation = validate_codon_alignment(codon_records, reading_frame=1, genetic_code=genetic_code)
    except Exception as error:
        write_text(
            validation_report,
            json.dumps(
                {"passed": False, "gene": gene_name, "genetic_code": genetic_code, "error": str(error)},
                ensure_ascii=False,
                indent=2,
                sort_keys=True,
            )
            + "\n",
        )
        if record_provenance:
            record_manifest_command(
                "MAFFT protein alignment",
                command,
                started_at,
                ended_at,
                completed.returncode,
                [amino_acid_fasta, protein_alignment_fasta, frame_report, validation_report, log_path],
                mafft_version,
            )
        raise

    write_fasta(codon_records, [record.header for record in codon_records], codon_alignment_fasta)
    validation_payload = codon_alignment_validation_payload(validation, preparations)
    validation_payload.update(
        {
            "gene": gene_name,
            "source_fasta": str(source_fasta),
            "source_fasta_sha256": sha256_file(source_fasta),
            "mafft_command": command,
            "mafft_command_text": command_text,
            "mafft_version": mafft_version,
        }
    )
    write_text(
        validation_report,
        json.dumps(validation_payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
    )
    outputs = [
        amino_acid_fasta,
        protein_alignment_fasta,
        codon_alignment_fasta,
        frame_report,
        validation_report,
        log_path,
    ]
    if record_provenance:
        record_manifest_files(input_files=[source_fasta])
        record_manifest_command(
            "MAFFT protein alignment",
            command,
            started_at,
            ended_at,
            completed.returncode,
            outputs,
            mafft_version,
        )
        record_manifest_analysis_settings(
            f"{gene_name}_codon_alignment",
            {
                "source_fasta": str(source_fasta),
                "source_fasta_sha256": sha256_file(source_fasta),
                "genetic_code": genetic_code,
                "reading_frame": "auto_per_taxon",
                "detected_frames": {item.header: item.reading_frame for item in preparations},
                "mafft_command": command,
                "validation": validation_payload,
            },
        )
    return CodonAlignmentBuildResult(
        source_fasta=source_fasta,
        amino_acid_fasta=amino_acid_fasta,
        protein_alignment_fasta=protein_alignment_fasta,
        codon_alignment_fasta=codon_alignment_fasta,
        frame_report=frame_report,
        validation_report=validation_report,
        log_path=log_path,
        source_sha256=sha256_file(source_fasta),
        mafft_command=tuple(command),
        mafft_version=mafft_version,
        genetic_code=genetic_code,
        preparations=tuple(preparations),
        validation=validation,
    )


def register_codon_alignment_artifact(
    gene_name: str,
    source_fasta: Path,
    result: CodonAlignmentBuildResult,
) -> None:
    """Register a validated codon alignment with complete source provenance."""
    store = project_storage.ProjectStore(ACTIVE_CONTEXT.project_root)
    project = store.load()
    registry_path = ACTIVE_CONTEXT.run_dir / workflow_artifacts.REGISTRY_FILE_NAME
    registry = workflow_artifacts.ArtifactRegistry.load(
        store.project_root,
        ACTIVE_CONTEXT.run_id,
        registry_path,
        workflow_artifacts.project_identifier(project),
    )
    source_choice = registry.select(
        ArtifactQuery(("clean_fasta",), gene=gene_name, taxon_scope=TaxonScope.ALL)
    )
    source_ids = (
        (source_choice.recommended.artifact_id,)
        if source_choice.recommended is not None
        else ()
    )
    input_hashes = (
        {source_choice.recommended.artifact_id: source_choice.recommended.output_hash}
        if source_choice.recommended is not None
        else {str(Path(source_fasta).resolve()): result.source_sha256}
    )
    validation_payload = codon_alignment_validation_payload(
        result.validation,
        result.preparations,
    )
    registry.register_file(
        result.codon_alignment_fasta,
        "codon_alignment",
        ArtifactClass.PRIMARY,
        "mafft",
        gene=gene_name,
        taxon_scope=TaxonScope.ALL,
        source_artifact_ids=source_ids,
        input_hashes=input_hashes,
        parameters={
            "source_fasta": str(Path(source_fasta).resolve()),
            "source_fasta_sha256": result.source_sha256,
            "mafft_command": list(result.mafft_command),
            "genetic_code": result.genetic_code,
            "reading_frame": "auto_per_taxon",
            "detected_frames": {
                item.header: item.reading_frame
                for item in result.preparations
            },
            "codon_phase_guaranteed": True,
            "validation_report": str(result.validation_report),
        },
        software_name="MAFFT + ARKHE codon back-translation",
        software_version=result.mafft_version,
        validation=validation_payload,
        recommended_for_steps=("clipkit",),
        human_description=f"Validated codon-preserving alignment for {gene_name}",
    )
    registry.save()
    registry.write_indexes()


def automatic_codon_genetic_code(gene: ProjectGene) -> int:
    """Use the coding table frozen for this gene or workflow."""
    if gene.genetic_code in SUPPORTED_GENETIC_CODES:
        return int(gene.genetic_code)
    if ACTIVE_WORKFLOW_DEFAULTS is not None:
        coi_settings = dict(ACTIVE_WORKFLOW_DEFAULTS.get("coi", {}))
        value = coi_settings.get("genetic_code")
        if value in SUPPORTED_GENETIC_CODES:
            return value
    raise ValueError(translate("code_guide"))


def automatic_codon_strategy_args() -> list[str]:
    """Reuse the planned MAFFT preset, or use --auto for legacy-run recovery."""
    if ACTIVE_WORKFLOW_DEFAULTS is None:
        return list(MAFFT_STRATEGY_ARGS["auto"])
    settings = dict(ACTIVE_WORKFLOW_DEFAULTS.get("mafft", {}))
    preset = str(settings.get("preset", "auto")).lower()
    if preset not in MAFFT_STRATEGY_ARGS:
        raise ValueError(f"Unsupported planned MAFFT preset: {preset}")
    return [
        *MAFFT_STRATEGY_ARGS[preset],
        *[str(item) for item in settings.get("extra_args", [])],
    ]


def ensure_codon_alignments_for_clipkit(
    state: dict[str, object],
    base_dir: Path | None = None,
) -> dict[str, object]:
    """Reuse or automatically create validated coding inputs before ClipKIT."""
    base_dir = active_base_dir(base_dir)
    mafft_command = get_configured_tool_command("mafft_command", "mafft")
    strategy_args = automatic_codon_strategy_args()
    for gene in project_state_genes(state, base_dir):
        if gene.marker_type != "protein-coding":
            continue
        genetic_code = automatic_codon_genetic_code(gene)
        existing = state_value_to_path(gene.codon_aligned_fasta, base_dir)
        if existing is not None and existing.is_file():
            try:
                validate_codon_alignment(parse_fasta(existing), reading_frame=1, genetic_code=genetic_code)
            except ValueError:
                existing = None
            else:
                state = update_project_gene_fields(
                    gene.gene_name,
                    {
                        "codon_aligned_fasta": existing,
                        "reading_frame": 1,
                        "genetic_code": genetic_code,
                        "codon_phase_guaranteed": True,
                        "current_status": "aligned",
                    },
                    base_dir,
                    state,
                )
                continue

        source_fasta = state_value_to_path(gene.cleaned_fasta, base_dir)
        if source_fasta is None or not source_fasta.is_file():
            raise FileNotFoundError(
                f"{gene.gene_name} is protein-coding but its cleaned nucleotide FASTA "
                "is missing; automatic codon alignment cannot start."
            )
        log_event(
            f"Automatic codon alignment started for gene={gene.gene_name}; "
            f"source={source_fasta}; genetic_code={genetic_code}"
        )
        result = build_codon_preserving_alignment(
            source_fasta,
            Path(base_dir) / "02_mafft",
            gene.gene_name,
            mafft_command,
            strategy_args,
            genetic_code,
            record_provenance=True,
        )
        register_codon_alignment_artifact(gene.gene_name, source_fasta, result)
        state = update_project_gene_fields(
            gene.gene_name,
            {
                "codon_aligned_fasta": result.codon_alignment_fasta,
                "reading_frame": 1,
                "genetic_code": genetic_code,
                "codon_phase_guaranteed": True,
                "current_status": "aligned",
            },
            base_dir,
            state,
        )
        log_event(
            f"Automatic codon alignment completed for gene={gene.gene_name}; "
            f"output={result.codon_alignment_fasta}; taxa={len(result.preparations)}"
        )
    return state


def make_codon_partition_records(
    records: list[FastaRecord],
    validation: CodonAlignmentValidation,
) -> tuple[list[FastaRecord], list[FastaRecord], list[FastaRecord]]:
    """Return COI123, COI12, and COI3 only from a validated coding alignment."""
    if [record.header for record in records] != [record.header for record in validation.coding_records]:
        raise ValueError("Validated records do not match the supplied alignment.")
    coi123 = validation.coding_records
    coi12 = [
        FastaRecord(record.header, "".join(record.sequence[index:index + 2] for index in range(0, len(record.sequence), 3)))
        for record in coi123
    ]
    coi3 = [FastaRecord(record.header, record.sequence[2::3]) for record in coi123]
    return coi123, coi12, coi3


def make_coi12_records(
    records: list[FastaRecord],
    validation: CodonAlignmentValidation,
) -> list[FastaRecord]:
    """Return positions 1+2 from a previously validated codon alignment."""
    return make_codon_partition_records(records, validation)[1]


def parse_clipkit_site_log(path: Path, expected_length: int | None = None) -> list[str]:
    """Parse ClipKIT's per-site log into ordered keep/trim actions."""
    actions_by_position: dict[int, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        fields = re.split(r"[\t, ]+", stripped)
        if len(fields) < 2 or not fields[0].isdigit():
            continue
        action_text = fields[1].lower()
        if action_text in {"keep", "kept"}:
            action = "keep"
        elif action_text in {"trim", "trimmed", "remove", "removed"}:
            action = "trim"
        else:
            raise ValueError(f"Unrecognized ClipKIT action at site {fields[0]}: {fields[1]}")
        actions_by_position[int(fields[0])] = action
    if not actions_by_position:
        raise ValueError(f"ClipKIT log contains no per-site keep/trim records: {path}")
    observed_length = max(actions_by_position)
    required_length = expected_length if expected_length is not None else observed_length
    if set(actions_by_position) != set(range(1, required_length + 1)):
        raise ValueError("ClipKIT log positions are incomplete or do not match the source alignment.")
    return [actions_by_position[position] for position in range(1, required_length + 1)]


def find_clipkit_site_log(
    directory: Path,
    before_mtimes: dict[Path, int],
    expected_length: int,
) -> Path | None:
    """Find the new or changed ClipKIT per-site log and verify it is parseable."""
    candidates = sorted(directory.glob("*.log"))
    changed = [
        path
        for path in candidates
        if not path.name.endswith(".runner.log")
        and (path not in before_mtimes or path.stat().st_mtime_ns != before_mtimes[path])
    ]
    for path in changed:
        try:
            parse_clipkit_site_log(path, expected_length)
        except (OSError, ValueError):
            continue
        return path
    return None


def make_codon_coordinate_rows(
    actions: list[str],
    source_offset: int = 0,
) -> list[dict[str, object]]:
    """Map source columns to codon-aware ClipKIT and COI partition columns."""
    if not actions or len(actions) % 3 != 0:
        raise ValueError("ClipKIT site actions must describe complete codons.")
    normalized = [action.lower() for action in actions]
    if any(action not in {"keep", "trim"} for action in normalized):
        raise ValueError("ClipKIT site actions must be keep or trim.")
    for start in range(0, len(normalized), 3):
        if len(set(normalized[start:start + 3])) != 1:
            raise ValueError("Codon-aware ClipKIT trimming must retain or remove whole codons.")

    rows: list[dict[str, object]] = []
    coi123_column = 0
    coi12_column = 0
    coi3_column = 0
    for index, action in enumerate(normalized):
        position_in_codon = index % 3 + 1
        current_123: int | str = ""
        current_12: int | str = ""
        current_3: int | str = ""
        if action == "keep":
            coi123_column += 1
            current_123 = coi123_column
            if position_in_codon in {1, 2}:
                coi12_column += 1
                current_12 = coi12_column
            else:
                coi3_column += 1
                current_3 = coi3_column
        rows.append(
            {
                "source_alignment_column": source_offset + index + 1,
                "source_coding_column": index + 1,
                "codon_index": index // 3 + 1,
                "position_in_codon": position_in_codon,
                "clipkit_action": action,
                "coi123_column": current_123,
                "coi12_column": current_12,
                "coi3_column": current_3,
            }
        )
    return rows


def expected_coi12_length(original_length: int) -> int:
    """Return the expected length after removing third codon positions."""
    if original_length % 3 != 0:
        raise ValueError("COI/COX1 sequence length must be divisible by 3.")
    return original_length // 3 * 2


def write_codon_processing_report(rows: list[dict[str, object]], path: Path | None = None) -> Path:
    """Write a plain-text report for COI third-position removal."""
    path = path or CODON_PROCESSING_REPORT_FILE
    lines = ["COI codon processing report", ""]
    if not rows:
        lines.append("No COI/COX1 partitions were processed.")
    for row in rows:
        lines.extend(
            [
                f"gene: {row['gene']}",
                f"input file: {row['input_path']}",
                f"COI123 file: {row.get('coi123_path', '')}",
                f"COI12 file: {row['output_path']}",
                f"COI3 file: {row.get('coi3_path', '')}",
                f"column map: {row.get('coordinate_map_path', '')}",
                f"ClipKIT site log: {row.get('clipkit_log', '')}",
                f"COI123 length: {row['original_length']}",
                f"COI12 length: {row['new_length']}",
                f"number of taxa: {row['taxon_count']}",
                f"removed codon position: {row['removed_codon_position']}",
                f"reading frame: {row.get('reading_frame', '')}",
                f"NCBI genetic code: {row.get('genetic_code', '')}",
                "",
            ]
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    write_text(path, "\n".join(lines).rstrip() + "\n")
    return path


def mrbayes_available() -> bool:
    """Return whether the MrBayes executable is available on PATH."""
    return command_is_available(get_configured_tool_command("mrbayes_command", "mb"))


def find_mrbayes_executable() -> str | None:
    """Return the MrBayes executable path/name if available."""
    configured = get_configured_tool_command("mrbayes_command", "mb")
    if command_is_available(configured):
        return configured
    return None


def phase5_mrbayes_command_prefix(fallback: str) -> list[str]:
    """Use only a persisted, resolved MPI/serial command for phase-5 runs."""
    defaults = ACTIVE_WORKFLOW_DEFAULTS or {}
    execution = defaults.get("mrbayes_resource", {})
    if isinstance(execution, dict):
        prefix = execution.get("command_prefix")
        if isinstance(prefix, list) and prefix and all(str(item).strip() for item in prefix):
            return [str(item) for item in prefix]
    return split_command_text(fallback)


def find_mrbayes_input_nexus(base_dir: Path | None = None) -> Path | None:
    """Find the default MrBayes NEXUS input produced by this project."""
    base_dir = active_base_dir(base_dir)
    candidates = [
        Path(base_dir) / "06_concat" / MRBAYES_FULL_NEXUS_FILE.name,
        Path(base_dir) / "08_mrbayes" / MRBAYES_FULL_NEXUS_FILE.name,
        Path(base_dir) / "08_mrbayes" / make_checked_nexus_path(MRBAYES_FULL_NEXUS_FILE).name,
        Path(base_dir) / "08_mrbayes" / "keep" / MRBAYES_FULL_NEXUS_FILE.name,
        Path(base_dir) / "08_mrbayes" / "keep" / make_checked_nexus_path(MRBAYES_FULL_NEXUS_FILE).name,
    ]
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    return None


def run_command_streaming(command: list[str], cwd: Path, log_path: Path) -> int:
    """Run a command while teeing combined stdout/stderr to screen and a log file."""
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("w", encoding="utf-8", newline="\n") as log_handle:
        log_handle.write(f"command: {format_command(command)}\n\n")
        try:
            process = subprocess.Popen(
                command,
                cwd=cwd,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
            )
        except OSError as exc:
            message = f"Failed to start command: {exc}"
            print(message)
            log_handle.write(message + "\n")
            return 127

        assert process.stdout is not None
        for line in process.stdout:
            print(line, end="")
            log_handle.write(line)
        returncode = process.wait()
        log_handle.write(f"\nreturn code: {returncode}\n")
        return returncode


def assess_mrbayes_outputs(
    run_dir: Path,
    elapsed_seconds: float,
    returncode: int,
) -> ExternalRunAssessment:
    """Check whether MrBayes produced the expected run outputs."""
    con_trees = list(run_dir.glob("*.con.tre"))
    mcmc_files = list(run_dir.glob("*.mcmc"))
    run1_p = list(run_dir.glob("*.run1.p"))
    run2_p = list(run_dir.glob("*.run2.p"))
    run1_t = list(run_dir.glob("*.run1.t"))
    run2_t = list(run_dir.glob("*.run2.t"))
    log_files = [path for path in [run_dir / "BI log.txt", run_dir / "BI_log.txt", run_dir / "log.txt"] if path.is_file()]

    expected_groups = [con_trees, mcmc_files, run1_p, run2_p, run1_t, run2_t]
    group_names = [
        "consensus tree (*.con.tre)",
        "MCMC summary (*.mcmc)",
        "run1 parameter file (*.run1.p)",
        "run2 parameter file (*.run2.p)",
        "run1 tree file (*.run1.t)",
        "run2 tree file (*.run2.t)",
    ]
    missing_group_messages = [
        f"Missing MrBayes {name}."
        for name, paths in zip(group_names, expected_groups)
        if not paths
    ]
    expected_outputs = [paths[0] for paths in expected_groups if paths]
    assessment = assess_external_run(
        "MrBayes",
        returncode,
        expected_outputs,
        [*log_files, run_dir / "log.txt"],
        ["Analysis completed"],
    )
    messages = [*missing_group_messages, *assessment.messages]
    if elapsed_seconds < 5 and missing_group_messages:
        messages.append("MrBayes did not actually finish; check error messages or NEXUS file.")
    return ExternalRunAssessment(not messages, messages)


def extract_error_lines(path: Path, keywords: Iterable[str], max_lines: int = 8) -> list[str]:
    """Extract important error-like lines from a log file."""
    if not path.is_file():
        return []
    keyword_list = [keyword.lower() for keyword in keywords]
    matches: list[str] = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        lower = stripped.lower()
        if any(keyword in lower for keyword in keyword_list):
            matches.append(stripped)
        if len(matches) >= max_lines:
            break
    return matches


def tokenize_newick(text: str) -> list[NewickToken]:
    """Tokenize a Newick string, preserving labels, punctuation, and comments."""
    tokens: list[NewickToken] = []
    index = 0
    while index < len(text):
        char = text[index]
        if char.isspace():
            index += 1
            continue
        if char in "(),:;":
            tokens.append(NewickToken("punct", char))
            index += 1
            continue
        if char == "[":
            end = text.find("]", index + 1)
            if end == -1:
                raise ValueError("Unclosed Newick comment.")
            tokens.append(NewickToken("comment", text[index + 1 : end]))
            index = end + 1
            continue
        if char == "'":
            index += 1
            label_parts: list[str] = []
            while index < len(text):
                if text[index] == "'":
                    if index + 1 < len(text) and text[index + 1] == "'":
                        label_parts.append("'")
                        index += 2
                        continue
                    index += 1
                    break
                label_parts.append(text[index])
                index += 1
            else:
                raise ValueError("Unclosed quoted Newick label.")
            tokens.append(NewickToken("label", "".join(label_parts)))
            continue

        start = index
        while index < len(text) and text[index] not in "(),:;[]" and not text[index].isspace():
            index += 1
        tokens.append(NewickToken("label", text[start:index]))

    return tokens


class NewickParser:
    """Recursive-descent parser for the Newick subset used by ML and MrBayes trees."""

    def __init__(self, tokens: list[NewickToken]) -> None:
        self.tokens = tokens
        self.index = 0

    def peek(self) -> NewickToken | None:
        if self.index >= len(self.tokens):
            return None
        return self.tokens[self.index]

    def consume(self, expected_value: str | None = None) -> NewickToken:
        token = self.peek()
        if token is None:
            raise ValueError("Unexpected end of Newick string.")
        if expected_value is not None and token.value != expected_value:
            raise ValueError(f"Expected '{expected_value}' in Newick string, found '{token.value}'.")
        self.index += 1
        return token

    def parse(self) -> TreeNode:
        root = self.parse_subtree()
        if self.peek() is not None and self.peek().value == ";":
            self.consume(";")
        if self.peek() is not None:
            raise ValueError(f"Unexpected token after Newick tree: {self.peek().value}")
        return root

    def parse_subtree(self) -> TreeNode:
        token = self.peek()
        if token is None:
            raise ValueError("Empty Newick subtree.")

        if token.value == "(":
            self.consume("(")
            children = [self.parse_subtree()]
            while self.peek() is not None and self.peek().value == ",":
                self.consume(",")
                children.append(self.parse_subtree())
            self.consume(")")
            node = TreeNode(children=children)
            self.parse_suffix(node)
            return node

        if token.kind != "label":
            raise ValueError(f"Expected taxon label in Newick string, found '{token.value}'.")
        node = TreeNode(label=self.consume().value)
        self.parse_suffix(node)
        return node

    def parse_suffix(self, node: TreeNode) -> None:
        while self.peek() is not None:
            token = self.peek()
            if token.kind == "comment":
                node.comments.append(self.consume().value)
                continue
            if token.value == ":":
                self.consume(":")
                length = self.consume()
                if length.kind != "label":
                    raise ValueError("Expected branch length after ':' in Newick string.")
                node.length = length.value
                continue
            if token.kind == "label" and not node.is_leaf and not node.label:
                node.label = self.consume().value
                continue
            break


def parse_newick(text: str) -> TreeNode:
    """Parse a Newick tree into TreeNode objects."""
    return NewickParser(tokenize_newick(text.strip())).parse()


def quote_newick_label(label: str) -> str:
    """Quote a label only when Newick syntax requires it."""
    if re.fullmatch(r"[A-Za-z0-9_.+/\-]+", label):
        return label
    return "'" + label.replace("'", "''") + "'"


def serialize_newick(node: TreeNode, include_comments: bool = False) -> str:
    """Serialize a TreeNode as Newick text."""
    if node.is_leaf:
        text = quote_newick_label(node.label)
    else:
        text = "(" + ",".join(serialize_newick(child, include_comments) for child in node.children) + ")"
        if include_comments:
            text += "".join(f"[{comment}]" for comment in node.comments)
        if node.label:
            text += quote_newick_label(node.label)
    if node.length:
        text += f":{node.length}"
    return text


def tree_to_newick(node: TreeNode, include_comments: bool = False) -> str:
    """Serialize a tree with the terminal semicolon."""
    return serialize_newick(node, include_comments) + ";\n"


def extract_newick_from_tree_text(text: str) -> str:
    """Extract the first tree Newick from plain Newick or NEXUS tree text."""
    tree_match = re.search(r"(?ims)^\s*tree\s+[^=]+=\s*(.+?;)", text)
    if tree_match:
        newick = tree_match.group(1).strip()
        while newick.startswith("["):
            end = newick.find("]")
            if end == -1:
                break
            newick = newick[end + 1 :].strip()
        return newick

    start = text.find("(")
    end = text.rfind(";")
    if start == -1 or end == -1 or end < start:
        raise ValueError("No Newick tree was found.")
    return text[start : end + 1].strip()


def split_quoted_entries(text: str, separator: str = ",") -> list[str]:
    """Split text on a separator while respecting NEXUS single-quoted labels."""
    entries: list[str] = []
    current: list[str] = []
    in_quote = False
    index = 0
    while index < len(text):
        char = text[index]
        if char == "'":
            current.append(char)
            if in_quote and index + 1 < len(text) and text[index + 1] == "'":
                current.append("'")
                index += 2
                continue
            in_quote = not in_quote
            index += 1
            continue
        if char == separator and not in_quote:
            entries.append("".join(current).strip())
            current = []
            index += 1
            continue
        current.append(char)
        index += 1
    if current:
        entries.append("".join(current).strip())
    return entries


def unquote_nexus_label(label: str) -> str:
    """Unquote a NEXUS/Newick single-quoted label if needed."""
    cleaned = label.strip()
    if len(cleaned) >= 2 and cleaned[0] == "'" and cleaned[-1] == "'":
        return cleaned[1:-1].replace("''", "'")
    return cleaned


def parse_nexus_translate_map(text: str) -> dict[str, str]:
    """Parse a NEXUS translate block, returning an empty map if absent."""
    translate_match = re.search(r"(?is)\btranslate\b(.+?);", text)
    if not translate_match:
        return {}

    translate: dict[str, str] = {}
    for entry in split_quoted_entries(translate_match.group(1)):
        if not entry:
            continue
        parts = entry.strip().split(maxsplit=1)
        if len(parts) != 2:
            continue
        translate[parts[0]] = unquote_nexus_label(parts[1].rstrip(","))
    return translate


def apply_translate_map(node: TreeNode, translate: dict[str, str]) -> None:
    """Replace numeric NEXUS leaf labels with their translated taxon names."""
    if node.is_leaf:
        node.label = translate.get(node.label, node.label)
        return
    for child in node.children:
        apply_translate_map(child, translate)


def parse_tree_file(path: Path) -> TreeNode:
    """Read and parse a plain Newick tree or a NEXUS tree file."""
    text = path.read_text(encoding="utf-8-sig")
    tree = parse_newick(extract_newick_from_tree_text(text))
    translate = parse_nexus_translate_map(text)
    if translate:
        apply_translate_map(tree, translate)
    return tree


def get_leaf_labels(node: TreeNode) -> list[str]:
    """Return leaf labels in tree order."""
    if node.is_leaf:
        return [node.label]
    labels: list[str] = []
    for child in node.children:
        labels.extend(get_leaf_labels(child))
    return labels


def canonical_split(clade: Iterable[str], universe: Iterable[str]) -> tuple[tuple[str, ...], tuple[str, ...]] | None:
    """Return a canonical bipartition, or None for trivial splits."""
    universe_set = set(universe)
    left = set(clade) & universe_set
    right = universe_set - left
    if len(left) == 0 or len(right) == 0:
        return None
    if len(left) > len(right):
        left, right = right, left
    elif len(left) == len(right) and tuple(sorted(left)) > tuple(sorted(right)):
        left, right = right, left
    return tuple(sorted(left)), tuple(sorted(right))


def format_split(split: tuple[tuple[str, ...], tuple[str, ...]]) -> str:
    """Format a canonical split for a TSV table."""
    return f"{','.join(split[0])}|{','.join(split[1])}"


def iter_internal_nodes_with_clades(
    node: TreeNode,
    root: TreeNode | None = None,
) -> Iterable[tuple[TreeNode, set[str]]]:
    """Yield internal nodes with their descendant taxon sets, excluding the root."""
    if root is None:
        root = node
    if node.is_leaf:
        return
    clade: set[str] = set()
    child_clades: list[set[str]] = []
    for child in node.children:
        child_clade = set(get_leaf_labels(child))
        child_clades.append(child_clade)
        clade.update(child_clade)
    if node is not root:
        yield node, clade
    for child in node.children:
        if child.is_leaf:
            continue
        yield from iter_internal_nodes_with_clades(child, root)


def extract_mrbayes_probability(node: TreeNode) -> str | None:
    """Extract a MrBayes posterior probability from node comments or labels."""
    for comment in node.comments:
        match = re.search(r"\bprob\s*=\s*" + FLOAT_VALUE_RE, comment, flags=re.IGNORECASE)
        if match:
            return f"{float(match.group(1)):.2f}"
    if re.fullmatch(FLOAT_VALUE_RE, node.label):
        value = float(node.label)
        if 0 <= value <= 1:
            return f"{value:.2f}"
    return None


def collect_bi_probabilities(
    bi_tree: TreeNode,
    universe: set[str],
) -> tuple[dict[tuple[str, ...], str], dict[tuple[tuple[str, ...], tuple[str, ...]], str]]:
    """Map BI clades and fallback canonical splits to posterior probabilities."""
    clade_probabilities: dict[tuple[str, ...], str] = {}
    split_probabilities: dict[tuple[tuple[str, ...], tuple[str, ...]], str] = {}
    for node, clade in iter_internal_nodes_with_clades(bi_tree):
        projected_clade = set(clade) & universe
        split = canonical_split(clade, universe)
        probability = extract_mrbayes_probability(node)
        if split is not None and probability is not None:
            clade_probabilities[tuple(sorted(projected_clade))] = probability
            split_probabilities.setdefault(split, probability)
    return clade_probabilities, split_probabilities


def combine_ml_bi_supports(ml_tree: TreeNode, bi_tree: TreeNode) -> list[SupportMatch]:
    """Replace ML internal labels with ML/BI support labels and return match rows."""
    ml_taxa = set(get_leaf_labels(ml_tree))
    bi_taxa = set(get_leaf_labels(bi_tree))
    universe = ml_taxa & bi_taxa
    if len(universe) < 2:
        raise ValueError("ML and BI trees must share at least two taxa.")

    bi_clade_probabilities, bi_split_probabilities = collect_bi_probabilities(bi_tree, universe)
    rows: list[SupportMatch] = []
    for index, (node, clade) in enumerate(iter_internal_nodes_with_clades(ml_tree), start=1):
        split = canonical_split(clade, universe)
        if split is None:
            continue
        ml_support = node.label or "-"
        projected_clade = tuple(sorted(set(clade) & universe))
        bi_posterior = bi_clade_probabilities.get(projected_clade) or bi_split_probabilities.get(split, "-")
        node.label = f"{ml_support}/{bi_posterior}"
        rows.append(
            SupportMatch(
                node_id=f"ML_node_{index}",
                split=format_split(split),
                ml_clade=",".join(sorted(set(clade) & universe)),
                ml_support=ml_support,
                bi_posterior=bi_posterior,
                matched=bi_posterior != "-",
            )
        )
    return rows


def write_support_matching_table(rows: list[SupportMatch], path: Path | None = None) -> Path:
    """Write the ML/BI support matching table."""
    path = path or ML_BI_MATCHING_TABLE_FILE
    fieldnames = ["node_id", "split", "ml_clade", "ml_support", "bi_posterior", "matched"]
    table_rows = [
        {
            "node_id": row.node_id,
            "split": row.split,
            "ml_clade": row.ml_clade,
            "ml_support": row.ml_support,
            "bi_posterior": row.bi_posterior,
            "matched": "yes" if row.matched else "no",
        }
        for row in rows
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    write_tsv(path, table_rows, fieldnames)
    return path


def clone_tree_excluding_neighbor(node: TreeNode, neighbor: TreeNode | None, parent_map: dict[int, TreeNode]) -> TreeNode:
    """Clone a tree side while walking an unrooted tree away from one neighbor."""
    clone = TreeNode(label=node.label, length=node.length, comments=list(node.comments))
    adjacent = list(node.children)
    parent = parent_map.get(id(node))
    if parent is not None:
        adjacent.append(parent)
    for child in adjacent:
        if child is neighbor:
            continue
        clone.children.append(clone_tree_excluding_neighbor(child, node, parent_map))
    return clone


def build_parent_map(node: TreeNode, parent: TreeNode | None = None, parent_map: dict[int, TreeNode] | None = None) -> dict[int, TreeNode]:
    """Build an object-identity parent map for a tree."""
    if parent_map is None:
        parent_map = {}
    if parent is not None:
        parent_map[id(node)] = parent
    for child in node.children:
        build_parent_map(child, node, parent_map)
    return parent_map


def find_leaf_with_parent(
    node: TreeNode,
    taxon: str,
    parent: TreeNode | None = None,
) -> tuple[TreeNode, TreeNode | None] | None:
    """Find a leaf and its parent by taxon label."""
    if node.is_leaf and node.label == taxon:
        return node, parent
    for child in node.children:
        found = find_leaf_with_parent(child, taxon, node)
        if found is not None:
            return found
    return None


def root_tree_at_outgroup(tree: TreeNode, outgroup_taxon: str) -> TreeNode:
    """Return a rooted copy with a single outgroup taxon split from the ingroup."""
    found = find_leaf_with_parent(tree, outgroup_taxon)
    if found is None:
        raise ValueError(f"Outgroup taxon was not found in the ML tree: {outgroup_taxon}")
    leaf, parent = found
    if parent is None:
        return tree

    parent_map = build_parent_map(tree)
    outgroup = TreeNode(label=leaf.label, length=leaf.length, comments=list(leaf.comments))
    ingroup = clone_tree_excluding_neighbor(parent, leaf, parent_map)
    ingroup.label = ""
    return TreeNode(children=[outgroup, ingroup])


def require_biophylo():
    """Load Biopython's mature phylogenetic tree implementation."""
    try:
        from Bio import Phylo
    except ImportError as error:
        raise RuntimeError(
            "Biopython is required for taxon-safe support matching and rerooting. "
            "ARKHE will not install it automatically."
        ) from error
    return Phylo


def read_phylo_tree(path: Path):
    """Read Newick or NEXUS and validate exact terminal-taxon identity."""
    phylo = require_biophylo()
    text = path.read_text(encoding="utf-8-sig")
    schema = "nexus" if re.search(r"(?i)^\s*#nexus", text) else "newick"
    try:
        tree = phylo.read(StringIO(text), schema)
    except (AssertionError, ValueError):
        if schema != "nexus":
            raise
        from Bio.Phylo.Newick import Clade, Tree

        def convert(node: TreeNode) -> Clade:
            clade = Clade(
                branch_length=float(node.length) if node.length else None,
                name=node.label or None,
            )
            clade.comment = ";".join(node.comments) if node.comments else None
            clade.clades = [convert(child) for child in node.children]
            return clade

        tree = Tree(root=convert(parse_tree_file(path)), rooted=False)
    labels = [terminal.name or "" for terminal in tree.get_terminals()]
    empty = [index + 1 for index, label in enumerate(labels) if not label]
    duplicates = sorted(label for label, count in Counter(labels).items() if count > 1)
    if empty:
        raise ValueError(f"Tree contains unnamed terminal taxa at positions: {empty}")
    if duplicates:
        raise ValueError(f"Tree contains duplicate terminal taxa: {', '.join(duplicates)}")
    return tree


def phylo_tree_to_newick(tree) -> str:
    """Serialize a Biopython tree as one Newick record."""
    phylo = require_biophylo()
    handle = StringIO()
    phylo.write(
        tree, handle, "newick", format_branch_length="%.15g", format_confidence="%.15g"
    )
    return handle.getvalue()


def write_phylo_tree(tree, path: Path) -> Path:
    """Write a Biopython tree as Newick."""
    path.parent.mkdir(parents=True, exist_ok=True)
    write_text(path, phylo_tree_to_newick(tree))
    return path


def phylo_taxa(tree) -> set[str]:
    """Return the exact terminal taxon namespace of a Biopython tree."""
    return {terminal.name for terminal in tree.get_terminals()}


def canonical_nontrivial_phylo_split(
    clade_taxa: Iterable[str],
    universe: set[str],
) -> tuple[tuple[str, ...], tuple[str, ...]] | None:
    """Return an exact unrooted bipartition, excluding terminal/root splits."""
    split = canonical_split(clade_taxa, universe)
    if split is None or len(split[0]) < 2 or len(split[1]) < 2:
        return None
    return split


def phylo_split_index(tree) -> dict[tuple[tuple[str, ...], tuple[str, ...]], list[object]]:
    """Index every internal clade occurrence by exact non-trivial bipartition."""
    universe = phylo_taxa(tree)
    index: defaultdict[tuple[tuple[str, ...], tuple[str, ...]], list[object]] = defaultdict(list)
    for clade in tree.get_nonterminals(order="preorder"):
        if clade is tree.root:
            continue
        split = canonical_nontrivial_phylo_split(
            (terminal.name for terminal in clade.get_terminals()),
            universe,
        )
        if split is not None:
            index[split].append(clade)
    return dict(index)


def phylo_support_text(clade, posterior: bool = False) -> str:
    """Extract a support value without guessing from unrelated labels."""
    value: float | None = None
    if clade.confidence is not None:
        value = float(clade.confidence)
    elif posterior and getattr(clade, "comment", None):
        match = re.search(r"\bprob\s*=\s*" + FLOAT_VALUE_RE, str(clade.comment), flags=re.IGNORECASE)
        if match:
            value = float(match.group(1))
    elif clade.name and re.fullmatch(FLOAT_VALUE_RE, str(clade.name)):
        value = float(clade.name)
    if value is None:
        return "NA"
    if posterior:
        return f"{value:.2f}" if 0 <= value <= 1 else "NA"
    return f"{value:g}"


def combine_phylo_supports(ml_tree, bi_tree) -> tuple[object, list[SupportMatch], bool, set[tuple[tuple[str, ...], tuple[str, ...]]]]:
    """Annotate ML branches only when one exact BI bipartition matches once."""
    ml_taxa = phylo_taxa(ml_tree)
    bi_taxa = phylo_taxa(bi_tree)
    if ml_taxa != bi_taxa:
        raise ValueError("ML and BI taxon sets differ; support merging is not allowed.")
    ml_index = phylo_split_index(ml_tree)
    bi_index = phylo_split_index(bi_tree)
    shared_splits = set(ml_index) & set(bi_index)
    topology_equal = set(ml_index) == set(bi_index)
    annotated = deepcopy(ml_tree)
    annotated_index = phylo_split_index(annotated)
    rows: list[SupportMatch] = []
    node_number = 0
    for split in sorted(annotated_index):
        source_ml_nodes = ml_index[split]
        annotated_nodes = annotated_index[split]
        bi_nodes = bi_index.get(split, [])
        unique_match = len(source_ml_nodes) == len(annotated_nodes) == len(bi_nodes) == 1
        posterior = phylo_support_text(bi_nodes[0], posterior=True) if unique_match else "NA"
        matched = unique_match and posterior != "NA"
        for source_ml, annotated_clade in zip(source_ml_nodes, annotated_nodes):
            node_number += 1
            ml_support = phylo_support_text(source_ml)
            annotated_clade.confidence = None
            annotated_clade.name = f"{ml_support}/{posterior if matched else 'NA'}"
            ml_clade = sorted(terminal.name for terminal in source_ml.get_terminals())
            rows.append(
                SupportMatch(
                    node_id=f"ML_node_{node_number}",
                    split=format_split(split),
                    ml_clade=",".join(ml_clade),
                    ml_support=ml_support,
                    bi_posterior=posterior if matched else "NA",
                    matched=matched,
                )
            )
    return annotated, rows, topology_equal, shared_splits


def make_shared_clades_tree(annotated_ml_tree, shared_splits: set[tuple[tuple[str, ...], tuple[str, ...]]]):
    """Collapse ML branches not present as exact BI bipartitions."""
    shared_tree = deepcopy(annotated_ml_tree)
    universe = phylo_taxa(shared_tree)
    candidates = []
    for clade in shared_tree.get_nonterminals(order="preorder"):
        if clade is shared_tree.root:
            continue
        split = canonical_nontrivial_phylo_split(
            (terminal.name for terminal in clade.get_terminals()),
            universe,
        )
        if split is not None and split not in shared_splits:
            candidates.append(clade)
    candidates.sort(key=lambda clade: len(shared_tree.get_path(clade)), reverse=True)
    for clade in candidates:
        if clade in shared_tree.get_nonterminals():
            shared_tree.collapse(clade)
    return shared_tree


def phylo_patristic_distances(tree) -> dict[tuple[str, str], float]:
    """Return all pairwise leaf distances under sorted taxon-pair keys."""
    labels = sorted(phylo_taxa(tree))
    return {
        (left, right): float(tree.distance(left, right))
        for index, left in enumerate(labels)
        for right in labels[index + 1:]
    }


def root_phylo_tree_at_outgroup_clade(tree, outgroup_taxa: Iterable[str]):
    """Reroot without moving branch support to a different unrooted split.

    Biopython reverses branches but leaves annotations on their original clade
    objects. Supports must therefore be detached and restored by bipartition.
    Conflicting annotations of one edge are refused, never arbitrarily chosen.
    """
    normalized = tuple(dict.fromkeys(str(taxon).strip() for taxon in outgroup_taxa if str(taxon).strip()))
    if not normalized:
        raise ValueError("At least one outgroup taxon is required for rerooting.")
    rooted = deepcopy(tree)
    terminal_by_name = {terminal.name: terminal for terminal in rooted.get_terminals()}
    missing = [taxon for taxon in normalized if taxon not in terminal_by_name]
    if missing:
        raise ValueError(
            "Outgroup taxon/taxa are absent from the tree: " + ", ".join(missing)
        )
    matches = [terminal_by_name[taxon] for taxon in normalized]
    outgroup_clade = rooted.common_ancestor(*matches)
    observed_clade = {terminal.name for terminal in outgroup_clade.get_terminals()}
    if observed_clade != set(normalized):
        extra = sorted(observed_clade - set(normalized))
        raise ValueError(
            "Configured rooting_reference does not form a monophyletic clade; "
            "rerooting was refused"
            + (": additional descendant taxa are " + ", ".join(extra) if extra else ".")
        )
    before_taxa = phylo_taxa(rooted)
    before_splits = set(phylo_split_index(rooted))
    before_distances = phylo_patristic_distances(rooted)
    support_atom = rf"(?:{FLOAT_VALUE_RE}|NA|-)"
    support_name_pattern = rf"{support_atom}(?:/{support_atom})*"

    def support_annotation(clade):
        name = clade.name if (
            clade.name and re.fullmatch(support_name_pattern, str(clade.name), re.IGNORECASE)
        ) else None
        comment = getattr(clade, "comment", None)
        # Keep the complete posterior-bearing comment intact, including any
        # accompanying MrBayes metadata, rather than editing its nested syntax.
        if not comment or not re.search(r"\bprob\s*=\s*" + FLOAT_VALUE_RE, str(comment), re.IGNORECASE):
            comment = None
        return clade.confidence, name, comment

    def semantic_labels(current_tree):
        return Counter(
            clade.name for clade in current_tree.get_nonterminals()
            if clade.name and support_annotation(clade)[1] is None
        )

    before_labels = semantic_labels(rooted)
    annotations = {}
    preferred_sides = {}
    for clade in rooted.get_nonterminals():
        annotation = support_annotation(clade)
        if clade is not rooted.root and any(value is not None for value in annotation):
            side = frozenset(terminal.name for terminal in clade.get_terminals())
            split = canonical_split(side, before_taxa)
            if split is not None:
                previous = annotations.get(split)
                if previous is not None and previous != annotation:
                    raise ValueError(
                        "Conflicting support annotations for one unrooted split; "
                        "rerooting was refused: " + format_split(split)
                    )
                annotations[split] = annotation
                preferred_sides.setdefault(split, side)
        # Root support has no incoming edge and must not become branch support.
        clade.confidence = None
        if annotation[1] is not None:
            clade.name = None
        if annotation[2] is not None:
            clade.comment = None

    # An explicit stem-edge root also retains a multi-taxon outgroup as a clade;
    # Biopython's default instead makes the outgroup node itself the new root.
    rooted.root_with_outgroup(*matches, outgroup_branch_length=0.0)
    if phylo_taxa(rooted) != before_taxa:
        raise ValueError("Rerooting changed the leaf taxon set.")
    if set(phylo_split_index(rooted)) != before_splits:
        raise ValueError("Rerooting changed the unrooted topology.")
    after_distances = phylo_patristic_distances(rooted)
    for pair, distance in before_distances.items():
        if abs(after_distances[pair] - distance) > 1e-9:
            raise ValueError(f"Rerooting changed patristic distance for {pair}.")
    if semantic_labels(rooted) != before_labels:
        raise ValueError("Rerooting would discard a semantic internal node label.")
    destinations = defaultdict(list)
    for clade in rooted.get_nonterminals():
        if clade is not rooted.root:
            side = frozenset(terminal.name for terminal in clade.get_terminals())
            split = canonical_split(side, before_taxa)
            if split is not None:
                destinations[split].append((clade, side))
    for split, annotation in annotations.items():
        candidates = destinations.get(split, [])
        if not candidates:
            raise ValueError("Rerooting lost an annotated edge: " + format_split(split))
        # A bifurcating root represents one edge twice. Write its annotation
        # once, retaining its original side where possible; do not duplicate it
        # onto the artificial zero-length outgroup stem.
        candidates.sort(key=lambda item: (
            not bool(item[0].branch_length), item[1] != preferred_sides[split],
            tuple(sorted(item[1])),
        ))
        clade = candidates[0][0]
        confidence, name, comment = annotation
        if name is not None and clade.name is not None:
            raise ValueError("Rerooting would overwrite a semantic internal node label.")
        if comment is not None and getattr(clade, "comment", None) is not None:
            raise ValueError("Rerooting would overwrite an internal node comment.")
        clade.confidence = confidence
        if name is not None:
            clade.name = name
        if comment is not None:
            clade.comment = comment
    return rooted


def root_phylo_tree_at_outgroup(tree, outgroup_taxon: str):
    """Backward-compatible single-taxon rerooting wrapper."""
    return root_phylo_tree_at_outgroup_clade(tree, (outgroup_taxon,))


def write_taxon_difference_report(ml_taxa: set[str], bi_taxa: set[str], path: Path) -> Path:
    """Write an explicit ML-only/BI-only taxon difference report."""
    rows = [
        {"taxon": taxon, "status": "ML_only"}
        for taxon in sorted(ml_taxa - bi_taxa)
    ] + [
        {"taxon": taxon, "status": "BI_only"}
        for taxon in sorted(bi_taxa - ml_taxa)
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    write_tsv(path, rows, ["taxon", "status"])
    return path


def merge_ml_bi_support_files(
    ml_tree_path: Path,
    bi_tree_path: Path,
    output_dir: Path | None = None,
    outgroup_taxon: str | Sequence[str] = "",
) -> dict[str, Path]:
    """Merge supports under exact taxa/bipartition rules using Biopython."""
    output_dir = output_dir or FINAL_TREE_DIR
    output_dir.mkdir(parents=True, exist_ok=True)
    ml_tree = read_phylo_tree(ml_tree_path)
    bi_tree = read_phylo_tree(bi_tree_path)
    ml_taxa = phylo_taxa(ml_tree)
    bi_taxa = phylo_taxa(bi_tree)
    if ml_taxa != bi_taxa:
        difference_path = output_dir / ML_BI_TAXON_DIFFERENCE_FILE.name
        write_taxon_difference_report(ml_taxa, bi_taxa, difference_path)
        raise ValueError(
            "ML and BI taxon sets differ; merge stopped without taking an intersection. "
            f"Difference report: {difference_path}"
        )

    annotated_tree, rows, topology_equal, shared_splits = combine_phylo_supports(ml_tree, bi_tree)
    table_path = output_dir / ML_BI_MATCHING_TABLE_FILE.name
    write_support_matching_table(rows, table_path)
    outputs = {"matching_table": table_path}
    output_tree = annotated_tree
    if topology_equal:
        combined_tree_path = output_dir / ML_BI_COMBINED_TREE_FILE.name
        write_phylo_tree(annotated_tree, combined_tree_path)
        outputs["combined_tree"] = combined_tree_path
    else:
        ml_independent_path = output_dir / ML_INDEPENDENT_TREE_FILE.name
        bi_independent_path = output_dir / BI_INDEPENDENT_TREE_FILE.name
        shared_path = output_dir / SHARED_CLADES_TREE_FILE.name
        shutil.copy2(ml_tree_path, ml_independent_path)
        shutil.copy2(bi_tree_path, bi_independent_path)
        output_tree = make_shared_clades_tree(annotated_tree, shared_splits)
        write_phylo_tree(output_tree, shared_path)
        outputs.update(
            {
                "ml_tree": ml_independent_path,
                "bi_tree": bi_independent_path,
                "shared_clades_tree": shared_path,
            }
        )
    rooting_reference = (
        tuple(item for item in re.split(r"[\s,]+", outgroup_taxon.strip()) if item)
        if isinstance(outgroup_taxon, str)
        else tuple(outgroup_taxon)
    )
    if rooting_reference:
        if topology_equal:
            rooted_tree = root_phylo_tree_at_outgroup_clade(output_tree, rooting_reference)
            rooted_tree_path = output_dir / ML_BI_COMBINED_ROOTED_TREE_FILE.name
            write_phylo_tree(rooted_tree, rooted_tree_path)
            outputs["rooted_tree"] = rooted_tree_path
        else:
            rooted_outputs = (
                ("ml_rooted_tree", ml_tree, ML_INDEPENDENT_ROOTED_TREE_FILE.name),
                ("bi_rooted_tree", bi_tree, BI_INDEPENDENT_ROOTED_TREE_FILE.name),
                ("rooted_tree", output_tree, SHARED_CLADES_ROOTED_TREE_FILE.name),
            )
            for key, source_tree, filename in rooted_outputs:
                rooted_path = output_dir / filename
                write_phylo_tree(
                    root_phylo_tree_at_outgroup_clade(source_tree, rooting_reference),
                    rooted_path,
                )
                outputs[key] = rooted_path
    return outputs


def parse_taxon_list(text: str) -> list[str]:
    """Parse comma- or whitespace-separated taxon names."""
    return [item for item in re.split(r"[\s,]+", text.strip()) if item]


def format_itol_labels(focus_taxa: list[str], outgroup_taxa: list[str]) -> str:
    """Format an iTOL LABELS helper file for selected taxa only."""
    taxa = []
    for taxon in [*focus_taxa, *outgroup_taxa]:
        if taxon not in taxa:
            taxa.append(taxon)
    lines = ["LABELS", "SEPARATOR TAB", "DATA"]
    lines.extend(f"{taxon}\t{taxon}" for taxon in taxa)
    return "\n".join(lines) + "\n"


def format_itol_colors(focus_taxa: list[str], outgroup_taxa: list[str]) -> str:
    """Format an iTOL TREE_COLORS helper file for focus and outgroup taxa."""
    lines = ["TREE_COLORS", "SEPARATOR TAB", "DATA"]
    for taxon in focus_taxa:
        lines.append(f"{taxon}\tlabel\t#ff0000\tbold")
    for taxon in outgroup_taxa:
        if taxon not in focus_taxa:
            lines.append(f"{taxon}\tlabel\t#808080\tnormal")
    return "\n".join(lines) + "\n"


def write_itol_helper_files(
    focus_taxa: list[str],
    outgroup_taxa: list[str],
    output_dir: Path | None = None,
) -> dict[str, Path]:
    """Write iTOL LABELS and TREE_COLORS helper files."""
    output_dir = output_dir or FINAL_TREE_DIR
    output_dir.mkdir(parents=True, exist_ok=True)
    labels_path = output_dir / ITOL_LABELS_FILE.name
    colors_path = output_dir / ITOL_COLORS_FILE.name
    write_text(labels_path, format_itol_labels(focus_taxa, outgroup_taxa))
    write_text(colors_path, format_itol_colors(focus_taxa, outgroup_taxa))
    return {"itol_labels": labels_path, "itol_colors": colors_path}


def project_file(base_dir: Path, *parts: str) -> Path:
    """Build a project-relative path from an explicit base directory."""
    return Path(base_dir).joinpath(*parts)


def display_project_path(path: Path | None, base_dir: Path) -> str:
    """Format paths relative to the project when possible."""
    if path is None:
        return "not found"
    try:
        return path.resolve().relative_to(Path(base_dir).resolve()).as_posix()
    except (OSError, ValueError):
        return path.as_posix()


def safe_read_text(path: Path | None) -> str:
    """Read text from an optional file, returning an empty string if absent."""
    if path is None or not path.is_file():
        return ""
    return path.read_text(encoding="utf-8", errors="replace")


def read_tsv_rows(path: Path) -> list[dict[str, str]]:
    """Read a TSV file, returning an empty list when it is absent."""
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def merge_clipkit_summary_rows(
    existing_rows: list[dict[str, object]],
    new_rows: list[dict[str, object]],
) -> list[dict[str, object]]:
    """Merge incremental ClipKIT results without discarding other genes."""
    merged: dict[str, dict[str, object]] = {}
    for row in [*existing_rows, *new_rows]:
        gene = str(row.get("gene", "")).strip()
        if gene:
            merged[gene] = dict(row)
    return [merged[gene] for gene in sorted(merged, key=str.casefold)]


def clipkit_outputs_complete(output_paths: list[Path]) -> bool:
    """Return true only when every expected trimmed alignment is usable."""
    if not output_paths:
        return False
    for path in output_paths:
        if not path.is_file() or path.stat().st_size == 0:
            return False
        try:
            stats = get_fasta_alignment_stats_from_file(path)
        except (OSError, ValueError):
            return False
        if stats.taxon_count == 0 or not stats.equal_length or not stats.alignment_length:
            return False
    return True


def resolve_reported_path(value: str, base_dir: Path) -> Path | None:
    """Resolve a path recorded in a previous output file."""
    cleaned = value.strip()
    if not cleaned or cleaned.lower() in {"not found", "none", "na", "n/a", "-"}:
        return None
    path = Path(cleaned)
    if not path.is_absolute():
        path = Path(base_dir) / path
    return path


def get_value_after_colon(line: str) -> str:
    """Return the value side of a simple key: value line."""
    if ":" not in line:
        return ""
    return line.split(":", maxsplit=1)[1].strip()


def parse_concat_info_file(path: Path) -> dict[str, object]:
    """Parse combined_multigene_info.txt into a loose metadata dictionary."""
    result: dict[str, object] = {
        "taxon_count": None,
        "partition_count": None,
        "total_length": None,
        "mode": None,
        "missing_count": None,
        "genes": {},
    }
    if not path.is_file():
        return result

    current_gene = ""
    genes: dict[str, dict[str, str]] = {}
    for raw_line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.strip()
        lower = line.lower()
        if lower.startswith("number of taxa:"):
            result["taxon_count"] = get_value_after_colon(line)
        elif lower.startswith("number of partitions:"):
            result["partition_count"] = get_value_after_colon(line)
        elif lower.startswith("total length:"):
            result["total_length"] = get_value_after_colon(line)
        elif lower.startswith("mode:"):
            result["mode"] = get_value_after_colon(line)
        elif lower.startswith("missing partition entries filled with n:"):
            result["missing_count"] = get_value_after_colon(line)
        elif line.startswith("- "):
            current_gene = line[2:].strip()
            genes.setdefault(current_gene, {})
        elif current_gene and lower.startswith("input file:"):
            genes[current_gene]["input_file"] = get_value_after_colon(line)
        elif current_gene and lower.startswith("gene length:"):
            genes[current_gene]["gene_length"] = get_value_after_colon(line)
        elif current_gene and lower.startswith("partition range:"):
            genes[current_gene]["partition_range"] = get_value_after_colon(line)

    result["genes"] = genes
    return result


def parse_partitions_if_available(path: Path) -> list[Partition]:
    """Read partition ranges, returning an empty list when absent."""
    if not path.is_file():
        return []
    try:
        return parse_partitions_txt(path)
    except ValueError:
        return []


def parse_combined_alignment_if_available(path: Path) -> tuple[int | None, int | None]:
    """Return ntax and nchar for the combined matrix when it can be parsed."""
    if not path.is_file():
        return None, None
    try:
        _records, ntax, nchar = read_combined_alignment(path)
    except ValueError:
        return None, None
    return ntax, nchar


def read_qc_gene_details(base_dir: Path) -> dict[str, dict[str, str]]:
    """Collect original input paths and cleaned counts from fasta_qc_report.tsv."""
    rows = read_tsv_rows(project_file(base_dir, "01_cleaned", QC_REPORT_FILE.name))
    details: dict[str, dict[str, str]] = {}
    for row in rows:
        gene = row.get("gene", "").strip()
        if not gene or gene in details:
            continue
        details[gene] = {
            "input_file": row.get("input_path", "").strip(),
            "cleaned_taxon_count": row.get("sequence_count", "").strip(),
        }
    return details


def find_gene_file(base_dir: Path, directory_name: str, gene_name: str, suffix: str) -> Path | None:
    """Find a per-gene output file using the pipeline's safe filename rules."""
    directory = project_file(base_dir, directory_name)
    if not directory.is_dir():
        return None

    expected = directory / f"{safe_filename_component(gene_name)}{suffix}"
    if expected.is_file():
        return expected

    expected_name = expected.name.lower()
    for path in sorted(directory.glob(f"*{suffix}"), key=lambda item: item.name.lower()):
        if path.name.lower() == expected_name:
            return path
    return None


def format_taxon_count_from_fasta(path: Path | None) -> str:
    """Return FASTA record count for summaries."""
    if path is None or not path.is_file():
        return "not found"
    try:
        return str(get_fasta_alignment_stats_from_file(path).taxon_count)
    except ValueError:
        return "not parseable"


def format_alignment_length_from_fasta(path: Path | None) -> str:
    """Return equal alignment length, or all observed lengths, for summaries."""
    if path is None or not path.is_file():
        return "not found"
    try:
        return format_alignment_length(get_fasta_alignment_stats_from_file(path))
    except ValueError:
        return "not parseable"


def read_clipkit_lengths(base_dir: Path) -> dict[str, str]:
    """Read ClipKIT per-gene lengths from clipkit_summary.tsv."""
    rows = read_tsv_rows(project_file(base_dir, "03_clipkit", CLIPKIT_SUMMARY_FILE.name))
    lengths: dict[str, str] = {}
    for row in rows:
        gene = row.get("gene", "").strip()
        length = row.get("alignment_length", "").strip()
        if gene and length:
            lengths[gene] = length
    return lengths


def collect_gene_method_rows(
    base_dir: Path,
    concat_info: dict[str, object],
    partitions: list[Partition],
) -> list[dict[str, str]]:
    """Collect per-gene rows for method_summary.txt."""
    qc_details = read_qc_gene_details(base_dir)
    clipkit_lengths = read_clipkit_lengths(base_dir)
    info_genes = concat_info.get("genes", {})
    info_by_gene = info_genes if isinstance(info_genes, dict) else {}
    partition_by_gene = {partition.gene_name: partition for partition in partitions}

    gene_names: list[str] = []
    for gene_name in [*(partition.gene_name for partition in partitions), *info_by_gene.keys(), *qc_details.keys()]:
        if gene_name not in gene_names:
            gene_names.append(gene_name)

    if not gene_names:
        cleaned_dir = project_file(base_dir, "01_cleaned")
        for path in sorted(cleaned_dir.glob("*_clean.fasta"), key=lambda item: item.name.lower()):
            gene_name = path.name[: -len("_clean.fasta")]
            if gene_name not in gene_names:
                gene_names.append(gene_name)

    rows: list[dict[str, str]] = []
    for gene_name in gene_names:
        gene_info = info_by_gene.get(gene_name, {}) if isinstance(info_by_gene.get(gene_name, {}), dict) else {}
        input_file = str(gene_info.get("input_file", "")).strip() or qc_details.get(gene_name, {}).get("input_file", "")
        cleaned_file = find_gene_file(base_dir, "01_cleaned", gene_name, "_clean.fasta")
        cleaned_count = format_taxon_count_from_fasta(cleaned_file)
        if cleaned_count == "not found":
            cleaned_count = qc_details.get(gene_name, {}).get("cleaned_taxon_count", "") or "not found"

        mafft_length = format_alignment_length_from_fasta(find_gene_file(base_dir, "02_mafft", gene_name, "_mafft.fasta"))
        clipkit_length = clipkit_lengths.get(gene_name, "")
        if not clipkit_length:
            clipkit_length = format_alignment_length_from_fasta(
                find_gene_file(base_dir, "03_clipkit", gene_name, "_trimmed.fasta")
            )

        partition = partition_by_gene.get(gene_name)
        partition_range = str(gene_info.get("partition_range", "")).strip()
        if not partition_range and partition is not None:
            partition_range = f"{partition.start}-{partition.end}"

        rows.append(
            {
                "gene_name": gene_name,
                "input_file": input_file or "not found",
                "cleaned_taxon_count": cleaned_count,
                "mafft_length": mafft_length,
                "clipkit_length": clipkit_length,
                "partition_range": partition_range or "not found",
            }
        )
    return rows


def summarize_missing_data(base_dir: Path, concat_info: dict[str, object]) -> str:
    """Summarize concatenation missing data from missing_data.tsv."""
    rows = read_tsv_rows(project_file(base_dir, "06_concat", CONCAT_MISSING_DATA_FILE.name))
    if not rows:
        missing_count = concat_info.get("missing_count")
        if missing_count:
            return f"{missing_count} missing partition entries reported in combined_multigene_info.txt."
        return "not found"

    missing_rows = [row for row in rows if row.get("status", "").strip().lower() == "missing"]
    if not missing_rows:
        return "0 missing partition entries in missing_data.tsv."

    examples = [
        f"{row.get('taxon', 'unknown taxon')}/{row.get('gene', 'unknown gene')} "
        f"filled_length={row.get('filled_length', 'unknown')}"
        for row in missing_rows[:10]
    ]
    suffix = "" if len(missing_rows) <= 10 else f"; plus {len(missing_rows) - 10} more"
    return f"{len(missing_rows)} missing partition entries filled with N: {'; '.join(examples)}{suffix}."


def find_preferred_output_file(directory: Path, suffix: str, preferred_name: str = "") -> Path | None:
    """Find a likely final output file with a given suffix."""
    if not directory.is_dir():
        return None
    if preferred_name:
        preferred = directory / preferred_name
        if preferred.is_file():
            return preferred

    paths = [path for path in directory.rglob(f"*{suffix}") if path.is_file()]
    if not paths:
        return None

    def sort_key(path: Path) -> tuple[int, int, int, str]:
        rel_parts = path.relative_to(directory).parts
        name = path.name.lower()
        preferred_score = 0 if any(token in name for token in ("ml", "multigene", "combined")) else 1
        keep_score = 0 if "keep" in rel_parts else 1
        return (preferred_score, len(rel_parts), keep_score, name)

    return sorted(paths, key=sort_key)[0]


def find_iqtree_companion_file(treefile: Path | None, suffix: str, directory: Path) -> Path | None:
    """Find an IQ-TREE companion report or log for a treefile."""
    if treefile is not None:
        companion = treefile.with_suffix(suffix)
        if companion.is_file():
            return companion
    return find_preferred_output_file(directory, suffix)


def parse_iqtree_command(texts: Iterable[str]) -> str:
    """Parse the IQ-TREE command line from report/log text."""
    patterns = [
        r"^\s*(?:command|command line|iq-tree command)\s*[:=]\s*(.+?)\s*$",
        r"^\s*(iqtree3?\b.+?)\s*$",
        r"^\s*(iqtree2\b.+?)\s*$",
    ]
    for text in texts:
        for pattern in patterns:
            match = re.search(pattern, text, flags=re.IGNORECASE | re.MULTILINE)
            if match:
                return match.group(1).strip()
    return "not found"


def parse_summary_key(texts: Iterable[str], key: str) -> str:
    """Parse a simple key: value line from summary-like text."""
    pattern = rf"^\s*{re.escape(key)}\s*:\s*(.+?)\s*$"
    for text in texts:
        match = re.search(pattern, text, flags=re.IGNORECASE | re.MULTILINE)
        if match:
            return match.group(1).strip()
    return "not found"


def parse_iqtree_model(texts: Iterable[str]) -> str:
    """Parse the ModelFinder best model from IQ-TREE output text."""
    patterns = [
        r"\bbest-fit model(?:\s+according to [^:]+)?\s*:\s*(.+?)\s*$",
        r"\bbest model\s*[:=]\s*(.+?)\s*$",
        r"\bmodel of substitution\s*[:=]\s*(.+?)\s*$",
    ]
    for text in texts:
        for pattern in patterns:
            match = re.search(pattern, text, flags=re.IGNORECASE | re.MULTILINE)
            if match:
                return match.group(1).strip().rstrip(".")
    return "not found"


def parse_ml_bootstrap_details(command: str, texts: Iterable[str]) -> tuple[str, str]:
    """Parse ML bootstrap type and replicate count from IQ-TREE command/output."""
    searchable = "\n".join([command, *texts])
    command_patterns = [
        (r"(?:^|\s)(?:-B|-bb|--ufboot)(?:\s+|=)(\d+)\b", "ultrafast bootstrap"),
        (r"(?:^|\s)(?:-b|--boot)(?:\s+|=)(\d+)\b", "standard bootstrap"),
        (r"(?:^|\s)(?:-alrt|--alrt)(?:\s+|=)(\d+)\b", "SH-aLRT support"),
    ]
    for pattern, bootstrap_type in command_patterns:
        match = re.search(pattern, searchable, flags=re.IGNORECASE)
        if match:
            return bootstrap_type, match.group(1)

    text_patterns = [
        (r"ultrafast\s+bootstrap.*?(\d+)", "ultrafast bootstrap"),
        (r"standard\s+(?:nonparametric\s+)?bootstrap.*?(\d+)", "standard bootstrap"),
        (r"bootstrap\s+replicates\s*[:=]\s*(\d+)", "bootstrap"),
    ]
    for pattern, bootstrap_type in text_patterns:
        match = re.search(pattern, searchable, flags=re.IGNORECASE | re.DOTALL)
        if match:
            return bootstrap_type, match.group(1)

    if "standardbs" in searchable.lower():
        return "standard bootstrap", "not found"
    return "not found", "not found"


def collect_iqtree_method_summary(base_dir: Path) -> IqtreeMethodSummary:
    """Collect IQ-TREE file paths and parsed method details."""
    iqtree_dir = project_file(base_dir, "07_iqtree")
    treefile = find_preferred_output_file(iqtree_dir, ".treefile", DEFAULT_ML_TREE_FILE.name)
    iqtree_file = find_iqtree_companion_file(treefile, ".iqtree", iqtree_dir)
    log_file = find_iqtree_companion_file(treefile, ".log", iqtree_dir)
    summary_file = iqtree_dir / IQTREE_SUMMARY_FILE.name
    texts = [safe_read_text(summary_file), safe_read_text(iqtree_file), safe_read_text(log_file)]
    command = parse_iqtree_command(texts)
    model = parse_summary_key(texts, "model")
    if model == "not found":
        model = parse_iqtree_model(texts)
    bootstrap_type = parse_summary_key(texts, "bootstrap type")
    bootstrap_count = parse_summary_key(texts, "bootstrap count")
    if bootstrap_type == "not found" or bootstrap_count == "not found":
        bootstrap_type, bootstrap_count = parse_ml_bootstrap_details(command, texts)
    preset_name = parse_summary_key(texts, "preset")
    use_bnni = parse_summary_key(texts, "bnni")
    threads = parse_summary_key(texts, "threads")
    return IqtreeMethodSummary(
        treefile,
        iqtree_file,
        log_file,
        command,
        model,
        bootstrap_type,
        bootstrap_count,
        preset_name,
        use_bnni,
        threads,
    )


def find_mrbayes_output_file(
    base_dir: Path,
    names: list[str],
    patterns: list[str],
    prefer_newest: bool = False,
) -> Path | None:
    """Find a MrBayes output in 08_mrbayes or its keep directory."""
    directories = [project_file(base_dir, "08_mrbayes"), project_file(base_dir, "08_mrbayes", "keep")]
    if prefer_newest:
        candidates: list[Path] = []
        for directory in directories:
            if not directory.is_dir():
                continue
            candidates.extend(directory / name for name in names if (directory / name).is_file())
            for pattern in patterns:
                candidates.extend(path for path in directory.glob(pattern) if path.is_file())
        if candidates:
            return max(
                dict.fromkeys(candidates),
                key=lambda item: (item.stat().st_mtime_ns, item.name.lower()),
            )
    for name in names:
        for directory in directories:
            path = directory / name
            if path.is_file():
                return path
    for pattern in patterns:
        for directory in directories:
            if not directory.is_dir():
                continue
            matches = sorted(directory.glob(pattern), key=lambda item: item.name.lower())
            if matches:
                return matches[0]
    return None


def collect_mrbayes_stats_for_methods(base_dir: Path) -> MrBayesRunStats:
    """Collect MrBayes settings/convergence values from generated output files."""
    mrbayes_dir = project_file(base_dir, "08_mrbayes")
    keep_dir = mrbayes_dir / "keep"
    paths = [
        mrbayes_dir / MRBAYES_SUMMARY_FILE.name,
        mrbayes_dir / MRBAYES_RUN_SUMMARY_FILE.name,
        mrbayes_dir / "BI log.txt",
        mrbayes_dir / "BI_log.txt",
        mrbayes_dir / "log.txt",
        keep_dir / MRBAYES_RUN_SUMMARY_FILE.name,
        keep_dir / "BI log.txt",
        keep_dir / "BI_log.txt",
        keep_dir / "log.txt",
    ]
    for directory in [mrbayes_dir, keep_dir]:
        if directory.is_dir():
            paths.extend(sorted(directory.glob("*.mcmc"), key=lambda item: item.name.lower()))
    unique_paths = list(dict.fromkeys(paths))
    stats = parse_mrbayes_stats_files(unique_paths)
    diagnostics = parse_mrbayes_diagnostics(
        [
            *unique_paths,
            *sorted(mrbayes_dir.glob("*.pstat")),
            *sorted(mrbayes_dir.glob("*.vstat")),
        ]
    )
    metrics = diagnostics["metrics"]
    assert isinstance(metrics, dict)
    return replace(
        stats,
        asdsf=metrics.get("ASDSF"),
        average_psrf=metrics.get("average_PSRF"),
        maximum_psrf=metrics.get("maximum_PSRF"),
        minimum_ess=metrics.get("minimum_ESS"),
        average_ess=metrics.get("average_ESS"),
    )


def find_preferred_final_tree_file(base_dir: Path, iqtree_summary: IqtreeMethodSummary) -> Path | None:
    """Find the most likely final tree path for reporting."""
    candidates = [
        project_file(base_dir, "09_final_tree", ML_BI_COMBINED_ROOTED_TREE_FILE.name),
        project_file(base_dir, "09_final_tree", ML_BI_COMBINED_TREE_FILE.name),
        project_file(base_dir, "09_final_tree", SHARED_CLADES_TREE_FILE.name),
        project_file(base_dir, "09_final_tree", ML_INDEPENDENT_TREE_FILE.name),
        iqtree_summary.treefile,
        find_mrbayes_output_file(
            base_dir,
            [DEFAULT_BI_CON_TREE_FILE.name, FALLBACK_BI_CON_TREE_FILE.name],
            ["*.con.tre"],
            prefer_newest=True,
        ),
    ]
    for candidate in candidates:
        if candidate is not None and candidate.is_file():
            return candidate
    return None


def format_indented_block(text: str, prefix: str = "  ") -> list[str]:
    """Indent a multi-line block for inclusion in a text summary."""
    stripped = text.strip()
    if not stripped:
        return [f"{prefix}not found"]
    return [f"{prefix}{line}" if line else "" for line in stripped.splitlines()]


def collect_method_summary_data(base_dir: Path | None = None) -> dict[str, object]:
    """Collect final method-summary data from existing pipeline outputs."""
    base_dir = active_base_dir(base_dir)
    base_dir = Path(base_dir)
    concat_info_path = project_file(base_dir, "06_concat", CONCAT_INFO_FILE.name)
    partition_path = project_file(base_dir, "06_concat", CONCAT_PARTITIONS_TXT_FILE.name)
    concat_fasta_path = project_file(base_dir, "06_concat", CONCAT_FASTA_FILE.name)

    concat_info = parse_concat_info_file(concat_info_path)
    partitions = parse_partitions_if_available(partition_path)
    combined_taxa, combined_length = parse_combined_alignment_if_available(concat_fasta_path)
    genes = collect_gene_method_rows(base_dir, concat_info, partitions)
    iqtree_summary = collect_iqtree_method_summary(base_dir)
    mrbayes_stats = collect_mrbayes_stats_for_methods(base_dir)
    final_tree = find_preferred_final_tree_file(base_dir, iqtree_summary)
    coi12_report_path = project_file(base_dir, "05_codon_processing", CODON_PROCESSING_REPORT_FILE.name)

    manual_checks = [
        "Confirm all software versions, including MAFFT, ClipKIT, IQ-TREE, MrBayes, DAMBE, and Tracer if used.",
        "Confirm ModelFinder model selection and whether per-partition models are required for the manuscript.",
        "Confirm ML bootstrap command, bootstrap type, and replicate count from the original IQ-TREE files.",
        "Confirm MrBayes ASDSF, PSRF, and ESS values in the original outputs; check .p traces in Tracer.",
        "Confirm missing-data handling, taxon sampling, partition ranges, outgroup/rooting, and biological interpretation.",
    ]
    if iqtree_summary.command == "not found":
        manual_checks.append("IQ-TREE command was not found automatically.")
    if iqtree_summary.model == "not found":
        manual_checks.append("ModelFinder best model was not found automatically.")
    if final_tree is None:
        manual_checks.append("Final tree file was not found automatically.")
    if any(row["cleaned_taxon_count"] in {"not found", "not parseable"} for row in genes):
        manual_checks.append("One or more cleaned FASTA taxon counts need manual checking.")

    taxon_count = str(combined_taxa) if combined_taxa is not None else str(concat_info.get("taxon_count") or "not found")
    total_length = (
        str(combined_length) if combined_length is not None else str(concat_info.get("total_length") or "not found")
    )

    return {
        "base_dir": base_dir,
        "genes": genes,
        "concat_mode": str(concat_info.get("mode") or "not found"),
        "taxon_count": taxon_count,
        "total_length": total_length,
        "missing_data": summarize_missing_data(base_dir, concat_info),
        "coi12_report": safe_read_text(coi12_report_path) if coi12_report_path.is_file() else "not found",
        "iqtree": iqtree_summary,
        "mrbayes_stats": mrbayes_stats,
        "final_tree": final_tree,
        "manual_checks": manual_checks,
    }


def format_method_summary(data: dict[str, object]) -> str:
    """Format method_summary.txt."""
    base_dir = data["base_dir"] if isinstance(data["base_dir"], Path) else BASE_DIR
    genes = data["genes"] if isinstance(data["genes"], list) else []
    iqtree = data["iqtree"]
    mrbayes_stats = data["mrbayes_stats"]
    final_tree = data["final_tree"] if isinstance(data["final_tree"], Path) else None
    manual_checks = data["manual_checks"] if isinstance(data["manual_checks"], list) else []

    lines = [
        "Method summary",
        "",
        f"input gene count: {len(genes)}",
        "genes:",
    ]
    if genes:
        for row in genes:
            lines.extend(
                [
                    f"- {row['gene_name']}",
                    f"  input file: {row['input_file']}",
                    f"  cleaned taxon count: {row['cleaned_taxon_count']}",
                    f"  MAFFT alignment length: {row['mafft_length']}",
                    f"  ClipKIT alignment length: {row['clipkit_length']}",
                    f"  partition range: {row['partition_range']}",
                ]
            )
    else:
        lines.append("- not found")

    lines.extend(
        [
            "",
            "COI12 processing record:",
            *format_indented_block(str(data["coi12_report"])),
            "",
            "Concatenation:",
            f"mode: {data['concat_mode']}",
            f"taxon total: {data['taxon_count']}",
            f"concatenated matrix total length: {data['total_length']}",
            f"missing data: {data['missing_data']}",
            "",
            "IQ-TREE:",
        ]
    )

    if isinstance(iqtree, IqtreeMethodSummary):
        lines.extend(
            [
                f"ML treefile: {display_project_path(iqtree.treefile, base_dir)}",
                f"IQ-TREE report: {display_project_path(iqtree.iqtree_file, base_dir)}",
                f"IQ-TREE log: {display_project_path(iqtree.log_file, base_dir)}",
                f"IQ-TREE command: {iqtree.command}",
                f"ModelFinder best model: {iqtree.model}",
                f"ML bootstrap type: {iqtree.bootstrap_type}",
                f"ML bootstrap count: {iqtree.bootstrap_count}",
            ]
        )

    if isinstance(mrbayes_stats, MrBayesRunStats):
        lines.extend(
            [
                "",
                "MrBayes:",
                f"ngen: {format_optional_value(mrbayes_stats.ngen)}",
                f"samplefreq: {format_optional_value(mrbayes_stats.samplefreq)}",
                f"nchains: {format_optional_value(mrbayes_stats.nchains)}",
                f"nruns: {format_optional_value(mrbayes_stats.nruns)}",
                f"burnin: {format_optional_value(mrbayes_stats.burnin)}",
                f"ASDSF: {format_optional_value(mrbayes_stats.asdsf)}",
                f"average PSRF: {format_optional_value(mrbayes_stats.average_psrf)}",
                f"maximum PSRF: {format_optional_value(mrbayes_stats.maximum_psrf)}",
                f"minimum ESS: {format_optional_value(mrbayes_stats.minimum_ess)}",
                f"average ESS: {format_optional_value(mrbayes_stats.average_ess)}",
                "Tracer note: inspect the .p traces in addition to the parsed diagnostics.",
            ]
        )

    lines.extend(
        [
            "",
            f"final tree file path: {display_project_path(final_tree, base_dir)}",
            "",
            "Manual checks needed:",
        ]
    )
    lines.extend(f"- {item}" for item in manual_checks)
    return "\n".join(lines).rstrip() + "\n"


def step_was_executed(path: Path) -> str:
    """Return a localized execution status for summary tables."""
    return translate("Run recorded") if path.exists() else translate("No record found")


def step_glob_was_executed(base_dir: Path, pattern: str) -> str:
    """Return execution status based on matching output files."""
    return translate("Run recorded") if any(Path(base_dir).glob(pattern)) else translate("No record found")


def collect_log_commands(directory: Path, suffix: str = ".log") -> list[str]:
    """Collect command lines recorded in per-step log files."""
    if not directory.is_dir():
        return []
    commands: list[str] = []
    for path in sorted(directory.glob(f"*{suffix}"), key=lambda item: item.name.lower()):
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.lower().startswith("command:"):
                commands.append(line.split(":", maxsplit=1)[1].strip())
                break
    return commands


def collect_retained_key_files(base_dir: Path) -> list[Path]:
    """Collect key process files that should be retained by default."""
    patterns = [
        "07_iqtree/*.iqtree",
        "07_iqtree/*.treefile",
        "07_iqtree/*.contree",
        "07_iqtree/*.log",
        "07_iqtree/keep/*",
        "08_mrbayes/*.nex",
        "08_mrbayes/*_checked.nex",
        "08_mrbayes/*.p",
        "08_mrbayes/*.t",
        "08_mrbayes/*.con.tre",
        "08_mrbayes/*.mcmc",
        "08_mrbayes/*log.txt",
        "08_mrbayes/taxon_name_mapping.tsv",
        "08_mrbayes/keep/*",
        "06_concat/combined_multigene*",
        "06_concat/missing_data.tsv",
        "01_cleaned/header_cleaning_map.tsv",
    ]
    files: list[Path] = []
    for pattern in patterns:
        files.extend(path for path in Path(base_dir).glob(pattern) if path.is_file())
    return sorted(deduplicate_paths(files), key=lambda path: display_project_path(path, base_dir).lower())


def collect_methods_summary_record(base_dir: Path | None = None) -> dict[str, object]:
    """Collect structured data for methods_summary.md and run_summary.json."""
    base_dir = active_base_dir(base_dir)
    base_dir = Path(base_dir)
    data = collect_method_summary_data(base_dir)
    iqtree = data["iqtree"] if isinstance(data["iqtree"], IqtreeMethodSummary) else None
    mrbayes_stats = data["mrbayes_stats"] if isinstance(data["mrbayes_stats"], MrBayesRunStats) else MrBayesRunStats()
    genes = data["genes"] if isinstance(data["genes"], list) else []
    mrbayes_input_text = safe_read_text(project_file(base_dir, "08_mrbayes", MRBAYES_SUMMARY_FILE.name))
    mrbayes_run_log = project_file(base_dir, "08_mrbayes", "log.txt")
    mrbayes_command = parse_summary_key([safe_read_text(mrbayes_run_log)], "command")
    partition_ranges = [
        f"{row['gene_name']}: {row['partition_range']}"
        for row in genes
        if isinstance(row, dict)
    ]
    input_files = [
        row["input_file"]
        for row in genes
        if isinstance(row, dict) and row.get("input_file") and row.get("input_file") != "not found"
    ]
    retained_files = collect_retained_key_files(base_dir)
    return {
        "run_time": datetime.now().isoformat(timespec="seconds"),
        "base_dir": base_dir,
        "input_files": input_files,
        "output_dir": str(base_dir),
        "steps": {
            "FASTA QC / header cleaning": step_was_executed(project_file(base_dir, "01_cleaned", QC_REPORT_FILE.name)),
            "taxon overlap check": step_was_executed(project_file(base_dir, "01_cleaned", TAXON_OVERLAP_FILE.name)),
            "MAFFT alignment": step_glob_was_executed(base_dir, "02_mafft/*_mafft.fasta"),
            "trimming": step_was_executed(project_file(base_dir, "03_clipkit", CLIPKIT_SUMMARY_FILE.name)),
            "DAMBE notes": step_was_executed(project_file(base_dir, "04_saturation_notes", SATURATION_NOTES_FILE.name)),
            "sequence concatenation": step_was_executed(project_file(base_dir, "06_concat", CONCAT_FASTA_FILE.name)),
            "IQ-TREE ML analysis": step_was_executed(project_file(base_dir, "07_iqtree", IQTREE_SUMMARY_FILE.name)),
            "MrBayes BI analysis": step_was_executed(project_file(base_dir, "08_mrbayes", MRBAYES_RUN_SUMMARY_FILE.name)),
        },
        "commands": {
            "MAFFT": collect_log_commands(project_file(base_dir, "02_mafft")),
            "trimming": collect_log_commands(project_file(base_dir, "03_clipkit")),
            "IQ-TREE": iqtree.command if iqtree is not None else "not found",
            "MrBayes": mrbayes_command,
        },
        "mafft_strategy": "; ".join(collect_log_commands(project_file(base_dir, "02_mafft"))) or "not found",
        "trimming": safe_read_text(project_file(base_dir, "03_clipkit", CLIPKIT_SUMMARY_FILE.name)) or "not found",
        "partition_ranges": partition_ranges,
        "missing_data": data["missing_data"],
        "iqtree": iqtree,
        "mrbayes": {
            "ngen": format_optional_value(mrbayes_stats.ngen),
            "samplefreq": format_optional_value(mrbayes_stats.samplefreq),
            "nchains": format_optional_value(mrbayes_stats.nchains),
            "nruns": format_optional_value(mrbayes_stats.nruns),
            "burnin": format_optional_value(mrbayes_stats.burnin),
            "outgroup": parse_summary_key([mrbayes_input_text], "outgroup"),
            "partition_models": parse_summary_key([mrbayes_input_text], "partition models"),
            "ASDSF": format_optional_value(mrbayes_stats.asdsf),
            "average_PSRF": format_optional_value(mrbayes_stats.average_psrf),
            "maximum_PSRF": format_optional_value(mrbayes_stats.maximum_psrf),
            "minimum_ESS": format_optional_value(mrbayes_stats.minimum_ess),
            "average_ESS": format_optional_value(mrbayes_stats.average_ess),
        },
        "manual_items": [
            translate("Verify the saturation assessment against the original DAMBE output."),
            translate("Justify the outgroup choice using taxonomy and the research question."),
            translate("Give biological and data quality reasons for any taxon exclusion."),
            translate("Compare the maximum likelihood and Bayesian topologies manually."),
            translate("Review how weakly supported nodes should be interpreted in the manuscript."),
        ],
        "retained_files": [display_project_path(path, base_dir) for path in retained_files],
    }


def format_methods_summary_md(record: dict[str, object]) -> str:
    """Format a localized Markdown methods/run summary."""
    base_dir = record["base_dir"] if isinstance(record["base_dir"], Path) else BASE_DIR
    iqtree = record["iqtree"] if isinstance(record.get("iqtree"), IqtreeMethodSummary) else None
    mrbayes = record["mrbayes"] if isinstance(record.get("mrbayes"), dict) else {}
    commands = record["commands"] if isinstance(record.get("commands"), dict) else {}
    steps = record["steps"] if isinstance(record.get("steps"), dict) else {}
    lines = [
        "# methods_summary",
        "",
        translate("- Run time: {}").format(record['run_time']),
        translate("- Project/output directory: {}").format(record['output_dir']),
        "",
        translate("## Input files"),
    ]
    input_files = record["input_files"] if isinstance(record.get("input_files"), list) else []
    lines.extend(f"- {item}" for item in input_files) if input_files else lines.append(translate("- Not found"))
    lines.extend(["", translate("## Step records")])
    for step_name, status in steps.items():
        lines.append(f"- {step_name}: {status}")
    lines.extend(["", translate("## Software and full commands")])
    for label, value in commands.items():
        if isinstance(value, list):
            if value:
                lines.append(f"- {label}:")
                lines.extend(f"  - `{command}`" for command in value)
            else:
                lines.append(translate("- {}: not found").format(label))
        else:
            lines.append(f"- {label}: `{value}`" if value and value != "not found" else translate("- {}: not found").format(label))
    lines.extend(
        [
            "",
            translate("## MAFFT and trimming"),
            translate("- MAFFT strategy/command: {}").format(record['mafft_strategy']),
            translate("- See `03_clipkit/clipkit_summary.tsv` for trimming settings and the logs above for complete commands."),
            "",
            translate("## Concatenation and missing data"),
            translate("- Missing data policy: {}").format(record['missing_data']),
            translate("- Gene order and ranges:"),
        ]
    )
    partition_ranges = record["partition_ranges"] if isinstance(record.get("partition_ranges"), list) else []
    lines.extend(f"  - {item}" for item in partition_ranges) if partition_ranges else lines.append(translate("  - Not found"))
    lines.extend(["", translate("## IQ-TREE maximum likelihood analysis")])
    if iqtree is not None:
        lines.extend(
            [
                translate("- Preset: {}").format(iqtree.preset_name),
                translate("- Model: {}").format(iqtree.model),
                translate("- Bootstrap type: {}").format(iqtree.bootstrap_type),
                translate("- Bootstrap replicates: {}").format(iqtree.bootstrap_count),
                translate("- Used -bnni: {}").format(iqtree.use_bnni),
                translate("- Threads: {}").format(iqtree.threads),
                translate("- Tree file: {}").format(display_project_path(iqtree.treefile, base_dir)),
                translate("- `.iqtree` file: {}").format(display_project_path(iqtree.iqtree_file, base_dir)),
                translate("- `.log` file: {}").format(display_project_path(iqtree.log_file, base_dir)),
            ]
        )
    else:
        lines.append(translate("- No IQ-TREE record found"))
    lines.extend(["", translate("## MrBayes Bayesian analysis")])
    for key in ["ngen", "samplefreq", "nchains", "nruns", "burnin", "outgroup", "partition_models", "ASDSF", "average_PSRF", "maximum_PSRF", "minimum_ESS", "average_ESS"]:
        lines.append(f"- {key}: {mrbayes.get(key, 'not found')}")
    lines.extend(
        [
            translate("- Retain .p, .t, .mcmc, .con.tre, BI log.txt/BI_log.txt, checked NEXUS and taxon mapping files."),
            "",
            translate("## Manual review and interpretation"),
        ]
    )
    manual_items = record["manual_items"] if isinstance(record.get("manual_items"), list) else []
    lines.extend(f"- {item}" for item in manual_items)
    lines.extend(["", translate("## Key files retained by default")])
    retained_files = record["retained_files"] if isinstance(record.get("retained_files"), list) else []
    lines.extend(f"- `{path}`" for path in retained_files) if retained_files else lines.append(translate("- Not found"))
    return "\n".join(lines).rstrip() + "\n"


def record_to_jsonable(value: object, base_dir: Path | None = None) -> object:
    """Convert summary data to JSON-safe values."""
    base_dir = active_base_dir(base_dir)
    if isinstance(value, Path):
        return display_project_path(value, base_dir)
    if isinstance(value, IqtreeMethodSummary):
        return {
            "treefile": record_to_jsonable(value.treefile, base_dir),
            "iqtree_file": record_to_jsonable(value.iqtree_file, base_dir),
            "log_file": record_to_jsonable(value.log_file, base_dir),
            "command": value.command,
            "model": value.model,
            "bootstrap_type": value.bootstrap_type,
            "bootstrap_count": value.bootstrap_count,
            "preset_name": value.preset_name,
            "use_bnni": value.use_bnni,
            "threads": value.threads,
        }
    if isinstance(value, dict):
        return {str(key): record_to_jsonable(item, base_dir) for key, item in value.items()}
    if isinstance(value, list):
        return [record_to_jsonable(item, base_dir) for item in value]
    if isinstance(value, tuple):
        return [record_to_jsonable(item, base_dir) for item in value]
    return value


def format_methods_draft_cn(data: dict[str, object]) -> str:
    """Format a Chinese manuscript-methods draft."""
    genes = data["genes"] if isinstance(data["genes"], list) else []
    iqtree = data["iqtree"] if isinstance(data["iqtree"], IqtreeMethodSummary) else None
    mrbayes_stats = data["mrbayes_stats"] if isinstance(data["mrbayes_stats"], MrBayesRunStats) else MrBayesRunStats()
    gene_names = "、".join(row["gene_name"] for row in genes) if genes else "未自动识别"
    partitions = "；".join(f"{row['gene_name']}={row['partition_range']}" for row in genes) if genes else "未自动识别"
    model = iqtree.model if iqtree is not None else "not found"
    bootstrap_type = iqtree.bootstrap_type if iqtree is not None else "not found"
    bootstrap_count = iqtree.bootstrap_count if iqtree is not None else "not found"

    lines = [
        DRAFT_WARNING,
        "",
        "中文方法草稿",
        "",
        (
            f"本研究汇总了 {len(genes)} 个基因片段（{gene_names}）用于系统发育分析。"
            "各基因序列经人工整理和序列名清理后进行比对与后续处理；"
            "具体软件版本、命令参数和生物学解释需根据原始记录逐项核对。"
        ),
        "",
        (
            f"多基因矩阵采用 {data['concat_mode']} 模式拼接，最终包含 "
            f"{data['taxon_count']} 个 taxon，总长度为 {data['total_length']} bp。"
            f"分区范围为：{partitions}。缺失数据记录：{data['missing_data']}"
        ),
        "",
        (
            f"最大似然分析使用 IQ-TREE 进行。ModelFinder 自动识别的最佳模型记录为 {model}。"
            f"ML 支持度类型为 {bootstrap_type}，次数为 {bootstrap_count}。"
            "请以 .iqtree 和 .log 原始文件为准核对模型、分区和 bootstrap 设置。"
        ),
        "",
        (
            "贝叶斯分析使用 MrBayes。自动汇总到的参数为："
            f"ngen={format_optional_value(mrbayes_stats.ngen)}, "
            f"samplefreq={format_optional_value(mrbayes_stats.samplefreq)}, "
            f"nchains={format_optional_value(mrbayes_stats.nchains)}, "
            f"nruns={format_optional_value(mrbayes_stats.nruns)}, "
            f"burnin={format_optional_value(mrbayes_stats.burnin)}。"
            f"收敛记录包括 ASDSF={format_optional_value(mrbayes_stats.asdsf)}, "
            f"average PSRF={format_optional_value(mrbayes_stats.average_psrf)}, "
            f"maximum PSRF={format_optional_value(mrbayes_stats.maximum_psrf)}, "
            f"minimum ESS={format_optional_value(mrbayes_stats.minimum_ess)}, "
            f"average ESS={format_optional_value(mrbayes_stats.average_ess)}。"
            "仍需结合 Tracer 中的参数轨迹进行人工核对。"
        ),
        "",
        f"最终树文件记录为：{display_project_path(data['final_tree'] if isinstance(data['final_tree'], Path) else None, data['base_dir'])}。",
    ]
    return "\n".join(lines).rstrip() + "\n"


def format_methods_draft_en(data: dict[str, object]) -> str:
    """Format an English manuscript-methods draft."""
    genes = data["genes"] if isinstance(data["genes"], list) else []
    iqtree = data["iqtree"] if isinstance(data["iqtree"], IqtreeMethodSummary) else None
    mrbayes_stats = data["mrbayes_stats"] if isinstance(data["mrbayes_stats"], MrBayesRunStats) else MrBayesRunStats()
    gene_names = ", ".join(row["gene_name"] for row in genes) if genes else "not automatically detected"
    partitions = "; ".join(f"{row['gene_name']}={row['partition_range']}" for row in genes) if genes else "not found"
    model = iqtree.model if iqtree is not None else "not found"
    bootstrap_type = iqtree.bootstrap_type if iqtree is not None else "not found"
    bootstrap_count = iqtree.bootstrap_count if iqtree is not None else "not found"

    lines = [
        DRAFT_WARNING,
        "",
        "Methods Draft (English)",
        "",
        (
            f"We compiled {len(genes)} gene partitions ({gene_names}) for phylogenetic analysis. "
            "Sequences were manually prepared, headers were cleaned for downstream compatibility, "
            "and gene matrices were aligned and trimmed where corresponding output files were available. "
            "All software versions, exact settings, and biological interpretations must be checked manually."
        ),
        "",
        (
            f"The multigene matrix was concatenated in {data['concat_mode']} mode and included "
            f"{data['taxon_count']} taxa with a total length of {data['total_length']} bp. "
            f"Partition ranges were: {partitions}. Missing-data record: {data['missing_data']}"
        ),
        "",
        (
            f"Maximum-likelihood analysis was summarized from IQ-TREE outputs. "
            f"The ModelFinder best model was recorded as {model}. "
            f"ML support was recorded as {bootstrap_type} with {bootstrap_count} replicates. "
            "The original .iqtree and .log files should be used to verify model, partition, and bootstrap settings."
        ),
        "",
        (
            "Bayesian inference was summarized from MrBayes outputs with "
            f"ngen={format_optional_value(mrbayes_stats.ngen)}, "
            f"samplefreq={format_optional_value(mrbayes_stats.samplefreq)}, "
            f"nchains={format_optional_value(mrbayes_stats.nchains)}, "
            f"nruns={format_optional_value(mrbayes_stats.nruns)}, and "
            f"burnin={format_optional_value(mrbayes_stats.burnin)}. "
            f"Parsed convergence values were ASDSF={format_optional_value(mrbayes_stats.asdsf)}, "
            f"average PSRF={format_optional_value(mrbayes_stats.average_psrf)}, and "
            f"maximum PSRF={format_optional_value(mrbayes_stats.maximum_psrf)}, "
            f"minimum ESS={format_optional_value(mrbayes_stats.minimum_ess)}, and "
            f"average ESS={format_optional_value(mrbayes_stats.average_ess)}. "
            "The parameter traces should still be inspected in Tracer."
        ),
        "",
        f"Final tree file: {display_project_path(data['final_tree'] if isinstance(data['final_tree'], Path) else None, data['base_dir'])}.",
    ]
    return "\n".join(lines).rstrip() + "\n"


def write_final_method_outputs(base_dir: Path | None = None, output_dir: Path | None = None) -> dict[str, Path]:
    """Write method_summary.txt plus Chinese and English method drafts."""
    base_dir = active_base_dir(base_dir)
    base_dir = Path(base_dir)
    output_dir = output_dir or project_file(base_dir, "09_final_tree")
    output_dir.mkdir(parents=True, exist_ok=True)
    data = collect_method_summary_data(base_dir)
    methods_record = collect_methods_summary_record(base_dir)

    summary_path = output_dir / METHOD_SUMMARY_FILE.name
    methods_md_path = output_dir / METHODS_SUMMARY_MD_FILE.name
    run_json_path = output_dir / RUN_SUMMARY_JSON_FILE.name
    cn_path = output_dir / METHODS_DRAFT_CN_FILE.name
    en_path = output_dir / METHODS_DRAFT_EN_FILE.name
    write_text(summary_path, format_method_summary(data))
    write_text(methods_md_path, format_methods_summary_md(methods_record))
    write_text(
        run_json_path,
        json.dumps(record_to_jsonable(methods_record, base_dir), ensure_ascii=False, indent=2) + "\n",
    )
    write_text(cn_path, format_methods_draft_cn(data))
    write_text(en_path, format_methods_draft_en(data))
    return {
        "summary": summary_path,
        "methods_summary_md": methods_md_path,
        "run_summary_json": run_json_path,
        "methods_cn": cn_path,
        "methods_en": en_path,
    }


def collect_final_archive_source_entries(base_dir: Path | None = None) -> tuple[list[tuple[str, Path]], list[str]]:
    """Collect existing source files requested for the final archive."""
    base_dir = active_base_dir(base_dir)
    base_dir = Path(base_dir)
    sources: list[tuple[str, Path]] = []
    missing: list[str] = []

    def add(label: str, path: Path | None) -> None:
        if path is not None and path.is_file():
            sources.append((label, path))
        else:
            missing.append(label)

    def add_optional(_label: str, path: Path | None) -> None:
        if path is not None and path.is_file():
            sources.append((_label, path))

    add("combined_multigene.fasta", project_file(base_dir, "06_concat", CONCAT_FASTA_FILE.name))
    add("combined_multigene_partitions.txt", project_file(base_dir, "06_concat", CONCAT_PARTITIONS_TXT_FILE.name))
    add("combined_multigene_info.txt", project_file(base_dir, "06_concat", CONCAT_INFO_FILE.name))
    add(
        "combined_multigene_for_BI.nex",
        find_mrbayes_output_file(base_dir, [MRBAYES_FULL_NEXUS_FILE.name], []),
    )
    add_optional(
        "checked MrBayes NEXUS",
        find_mrbayes_output_file(base_dir, [], ["*_checked.nex"], prefer_newest=True),
    )
    add_optional(
        "taxon_name_mapping.tsv",
        find_mrbayes_output_file(base_dir, [MRBAYES_TAXON_MAPPING_FILE.name], []),
    )

    iqtree_summary = collect_iqtree_method_summary(base_dir)
    add("ML .treefile", iqtree_summary.treefile)
    add("ML .iqtree", iqtree_summary.iqtree_file)
    add("ML .log", iqtree_summary.log_file)

    add(
        "BI .con.tre",
        find_mrbayes_output_file(
            base_dir,
            [DEFAULT_BI_CON_TREE_FILE.name, FALLBACK_BI_CON_TREE_FILE.name],
            ["*.con.tre"],
            prefer_newest=True,
        ),
    )
    add(
        "BI .mcmc",
        find_mrbayes_output_file(
            base_dir,
            ["combined_multigene_for_BI.nex.mcmc", "combined_multigene_for_BI.mcmc"],
            ["*.mcmc"],
            prefer_newest=True,
        ),
    )
    add("BI .run1.p", find_mrbayes_output_file(base_dir, [], ["*.run1.p"], prefer_newest=True))
    add("BI .run2.p", find_mrbayes_output_file(base_dir, [], ["*.run2.p"], prefer_newest=True))
    add(
        "BI log.txt",
        find_mrbayes_output_file(
            base_dir,
            ["BI log.txt", "BI_log.txt", "log.txt"],
            ["*.log"],
            prefer_newest=True,
        ),
    )
    add_optional("Support interpretation", project_file(base_dir, "09_final_tree", "support_interpretation.txt"))
    add("ML_BI_combined_support.treefile", project_file(base_dir, "09_final_tree", ML_BI_COMBINED_TREE_FILE.name))
    add("ML_BI_support_matching_table.tsv", project_file(base_dir, "09_final_tree", ML_BI_MATCHING_TABLE_FILE.name))
    add("method_summary.txt", project_file(base_dir, "09_final_tree", METHOD_SUMMARY_FILE.name))
    add("methods_summary.md", project_file(base_dir, "09_final_tree", METHODS_SUMMARY_MD_FILE.name))
    add("run_summary.json", project_file(base_dir, "09_final_tree", RUN_SUMMARY_JSON_FILE.name))
    add("methods_draft_cn.txt", project_file(base_dir, "09_final_tree", METHODS_DRAFT_CN_FILE.name))
    add("methods_draft_en.txt", project_file(base_dir, "09_final_tree", METHODS_DRAFT_EN_FILE.name))
    for filename in (
        ML_INDEPENDENT_TREE_FILE.name,
        BI_INDEPENDENT_TREE_FILE.name,
        SHARED_CLADES_TREE_FILE.name,
        ML_INDEPENDENT_ROOTED_TREE_FILE.name,
        BI_INDEPENDENT_ROOTED_TREE_FILE.name,
        SHARED_CLADES_ROOTED_TREE_FILE.name,
    ):
        add_optional(filename, project_file(base_dir, "09_final_tree", filename))
    return sources, missing


def archive_final_project_outputs(
    base_dir: Path | None = None,
    keep_dir: Path | None = None,
) -> FinalArchiveResult:
    """Copy final analysis files into 09_final_tree/final_keep without deleting originals."""
    base_dir = active_base_dir(base_dir)
    base_dir = Path(base_dir)
    keep_dir = keep_dir or project_file(base_dir, "09_final_tree", FINAL_KEEP_DIR.name)
    keep_dir.mkdir(parents=True, exist_ok=True)
    sources, missing = collect_final_archive_source_entries(base_dir)

    copied_paths: list[Path] = []
    seen_names: set[str] = set()
    for _label, source_path in sources:
        destination_path = keep_dir / source_path.name
        destination_key = destination_path.name.lower()
        if destination_key in seen_names:
            continue
        seen_names.add(destination_key)
        if source_path.resolve() == destination_path.resolve():
            continue
        shutil.copy2(source_path, destination_path)
        copied_paths.append(destination_path)

    return FinalArchiveResult(keep_dir=keep_dir, copied_paths=copied_paths, missing_items=missing)


def print_gene_qc_summary(gene_input: GeneInput, qc_rows: list[dict[str, object]], output_path: Path) -> None:
    """Print a compact QC summary for one processed gene."""
    sequence_count = qc_rows[0]["sequence_count"] if qc_rows else 0
    lengths = qc_rows[0]["all_lengths"] if qc_rows else ""
    equal_length = qc_rows[0]["file_equal_length"] if qc_rows else False
    has_gap = qc_rows[0]["file_has_gap"] if qc_rows else False
    warnings = sum(
        bool(row["duplicate_header"])
        or bool(row["empty_header"])
        or bool(row["header_has_space"])
        or bool(row["header_has_non_ascii"])
        or bool(row["header_has_dangerous_char"])
        or bool(row["sequence_has_illegal_char"])
        for row in qc_rows
    )

    print(f"\nGene: {gene_input.gene_name}")
    print(f"- Input: {gene_input.input_path}")
    print(f"- Clean FASTA: {output_path}")
    print(f"- Sequences: {sequence_count}")
    print(f"- Lengths: {lengths}")
    print(f"- Equal length: {equal_length}")
    print(f"- Contains gap '-': {has_gap}")
    print(f"- Records with QC warnings: {warnings}")


def ask_nonempty(prompt: str) -> str:
    """Ask until the user enters non-empty text."""
    while True:
        answer = input(prompt).strip()
        if answer:
            return answer
        print("Please enter a value.")


def ask_gene_count() -> int:
    """Ask how many genes to process."""
    while True:
        answer = input("How many genes do you want to process? Typical range is 1-4, more is allowed: ").strip()
        if not answer:
            print("Please enter a positive integer.")
            continue
        try:
            count = int(answer)
        except ValueError:
            print("Please enter a positive integer.")
            continue
        if count > 0:
            return count
        print("Please enter a positive integer.")


def ask_file_status() -> str:
    """Ask for the current FASTA state."""
    valid_statuses = set(GENE_STATUS_CHOICES)
    while True:
        answer = input("Current file status (raw / cleaned / aligned / trimmed / codon_processed): ").strip().lower()
        if answer in valid_statuses:
            return answer
        print("Please enter raw, cleaned, aligned, trimmed, or codon_processed.")


def ask_saturation_sequence_type() -> str:
    """Ask for the DAMBE sequence type used in the manual test."""
    print("Sequence type used in DAMBE:")
    print("A. Non-protein Nuc. Seq.")
    print("B. Protein-coding Nuc. Seq.")
    while True:
        answer = input("Select sequence type (A/B): ").strip().lower()
        if answer in {"a", "non-protein", "non-protein nuc", "non-protein nuc. seq."}:
            return SATURATION_SEQUENCE_TYPES[0]
        if answer in {"b", "protein-coding", "protein coding", "protein-coding nuc. seq."}:
            return SATURATION_SEQUENCE_TYPES[1]
        print("Please enter A or B.")


def ask_saturation_conclusion() -> str:
    """Ask for the user's final saturation conclusion."""
    while True:
        answer = input("User conclusion (pass / saturated / uncertain): ").strip().lower()
        if answer in SATURATION_CONCLUSIONS:
            return answer
        print("Please enter pass, saturated, or uncertain.")


def ask_optional_text(prompt: str) -> str:
    """Ask for optional text, preserving a blank value."""
    return input(prompt).strip()


def ask_existing_path_with_default(prompt: str, default_path: Path) -> Path:
    """Ask for an existing input path, using a default for blank input."""
    return prompt_existing_path(prompt, default_path=default_path)


def ask_existing_path(
    prompt: str,
    base_dir: Path | None = None,
    expected_suffix: str | Iterable[str] | None = None,
    default_path: Path | str | None = None,
    search_dirs: Iterable[Path] | None = None,
) -> Path:
    """Ask for any existing file path."""
    base_dir = active_base_dir(base_dir)
    return prompt_existing_path(
        prompt,
        default_path=default_path,
        expected_suffix=expected_suffix,
        base_dir=base_dir,
        search_dirs=search_dirs,
    )


def collect_support_merge_inputs() -> tuple[Path, Path, tuple[str, ...]]:
    """Collect ML tree, BI consensus tree, and optional outgroup settings."""
    print("\nML/BI support merge inputs")
    if ACTIVE_WORKFLOW_DEFAULTS is not None:
        ml_tree_path = find_preferred_output_file(
            IQTREE_DIR,
            ".treefile",
            DEFAULT_ML_TREE_FILE.name,
        )
        bi_tree_path = find_mrbayes_output_file(
            BASE_DIR,
            [DEFAULT_BI_CON_TREE_FILE.name, FALLBACK_BI_CON_TREE_FILE.name],
            ["*.con.tre"],
            prefer_newest=True,
        )
        if ml_tree_path is None:
            raise RuntimeError(
                "ARKHE-TREE-001: no valid IQ-TREE .treefile was found for "
                "the recorded workflow run"
            )
        if bi_tree_path is None:
            raise RuntimeError(
                "ARKHE-TREE-002: no valid MrBayes .con.tre was found for "
                "the recorded workflow run"
            )
        state = load_project_state() or {}
        outgroup_taxa = tuple(
            parse_taxon_list(str(state.get("outgroup") or ""))
        )
        print(f"- ML tree: {ml_tree_path}")
        print(f"- BI consensus tree: {bi_tree_path}")
        print(
            "- Rooting reference: "
            + (", ".join(outgroup_taxa) if outgroup_taxa else "none")
        )
        return ml_tree_path, bi_tree_path, outgroup_taxa

    ml_tree_path = prompt_existing_path(
        "ML treefile",
        default_path=DEFAULT_ML_TREE_FILE,
        expected_suffix=".treefile",
        search_dirs=[IQTREE_KEEP_DIR, IQTREE_DIR],
    )
    bi_default = DEFAULT_BI_CON_TREE_FILE if DEFAULT_BI_CON_TREE_FILE.exists() else FALLBACK_BI_CON_TREE_FILE
    bi_tree_path = prompt_existing_path(
        "BI .con.tre file",
        default_path=bi_default,
        expected_suffix=".con.tre",
        search_dirs=[MRBAYES_KEEP_DIR, MRBAYES_DIR],
    )
    outgroup_taxa = tuple(
        parse_taxon_list(input("Outgroup taxon/taxa for rooted output, comma-separated, optional: ").strip())
    )
    return ml_tree_path, bi_tree_path, outgroup_taxa


def collect_itol_helper_inputs(default_outgroup_taxon: str = "") -> tuple[list[str], list[str]]:
    """Collect focus and outgroup taxa for iTOL helper files."""
    if ACTIVE_WORKFLOW_DEFAULTS is not None:
        return [], parse_taxon_list(default_outgroup_taxon)
    focus_taxa = parse_taxon_list(input("Focus taxon/taxa for iTOL labels/colors: ").strip())
    outgroup_prompt = "Outgroup taxon/taxa for iTOL helper"
    suffix = f" [{default_outgroup_taxon}]" if default_outgroup_taxon else ""
    outgroup_text = input(f"{outgroup_prompt}{suffix}: ").strip()
    outgroup_taxa = parse_taxon_list(outgroup_text or default_outgroup_taxon)
    return focus_taxa, outgroup_taxa


def collect_saturation_records(state: dict[str, object] | None = None, base_dir: Path | None = None) -> list[SaturationRecord]:
    """Collect manually entered DAMBE saturation-test records."""
    base_dir = active_base_dir(base_dir)
    print("\nEnter manually recorded DAMBE saturation-test results.")
    print("This script does not call DAMBE and does not replace the user's DAMBE judgment.")
    print("Non-binding hint: usually Iss < Iss.c and P < 0.05 indicates no obvious saturation.")
    print("Final pass/saturated/uncertain judgment is always the user's decision.")

    records: list[SaturationRecord] = []
    configured_genes = project_state_genes(state, base_dir) if project_state_has_genes(state) else []
    if not configured_genes:
        gene_count = ask_gene_count()
        for index in range(1, gene_count + 1):
            print(f"\nDAMBE record {index} of {gene_count}")
            record = SaturationRecord(
                gene_name=ask_nonempty("Gene name: "),
                file_tested=ask_nonempty("File tested: "),
                sequence_type=ask_saturation_sequence_type(),
                genetic_code=ask_optional_text("Genetic code, if any (for example EchiMtDNA Trans_Table=9): "),
                part_i_iss=ask_optional_text("Part I Iss: "),
                part_i_iss_c=ask_optional_text("Part I Iss.c: "),
                part_i_p=ask_optional_text("Part I P: "),
                part_ii_iss=ask_optional_text("Part II Iss: "),
                part_ii_iss_c=ask_optional_text("Part II Iss.c: "),
                part_ii_p=ask_optional_text("Part II P: "),
                user_conclusion=ask_saturation_conclusion(),
                notes=ask_optional_text("Notes: "),
            )
            print(
                "Non-binding Part I hint:",
                saturation_part_hint(record.part_i_iss, record.part_i_iss_c, record.part_i_p),
            )
            print(
                "Non-binding Part II hint:",
                saturation_part_hint(record.part_ii_iss, record.part_ii_iss_c, record.part_ii_p),
            )
            print("Final judgment recorded from user:", record.user_conclusion)
            records.append(record)
        return records

    for index, gene in enumerate(configured_genes, start=1):
        print(f"\nDAMBE record {index} of {len(configured_genes)}")
        file_tested_path, _source_field = select_gene_path_for_stage(
            gene,
            ["trimmed_fasta", "mafft_fasta", "cleaned_fasta", "original_fasta"],
            base_dir,
            prompt_if_missing=False,
        )
        file_tested_default = display_project_path(file_tested_path, base_dir) if file_tested_path else ""
        file_tested = input(f"File tested [{file_tested_default}]: ").strip() or file_tested_default
        record = SaturationRecord(
            gene_name=gene.gene_name,
            file_tested=file_tested,
            sequence_type=ask_saturation_sequence_type(),
            genetic_code=ask_optional_text("Genetic code, if any (for example EchiMtDNA Trans_Table=9): "),
            part_i_iss=ask_optional_text("Part I Iss: "),
            part_i_iss_c=ask_optional_text("Part I Iss.c: "),
            part_i_p=ask_optional_text("Part I P: "),
            part_ii_iss=ask_optional_text("Part II Iss: "),
            part_ii_iss_c=ask_optional_text("Part II Iss.c: "),
            part_ii_p=ask_optional_text("Part II P: "),
            user_conclusion=ask_saturation_conclusion(),
            notes=ask_optional_text("Notes: "),
        )
        print("Non-binding Part I hint:", saturation_part_hint(record.part_i_iss, record.part_i_iss_c, record.part_i_p))
        print(
            "Non-binding Part II hint:",
            saturation_part_hint(record.part_ii_iss, record.part_ii_iss_c, record.part_ii_p),
        )
        print("Final judgment recorded from user:", record.user_conclusion)
        records.append(record)

    return records


def collect_gene_inputs() -> list[GeneInput]:
    """Collect interactive metadata for one or more user-prepared FASTA files."""
    gene_inputs: list[GeneInput] = []
    gene_count = ask_gene_count()

    for index in range(1, gene_count + 1):
        print(f"\nGene {index} of {gene_count}")
        gene_name = ask_gene_name_from_menu(allow_existing_coi12=False)
        if gene_name_is_coi(gene_name) and ask_yes_no("I already have COI12 processed file for this gene?", default=False):
            gene_name = "COI12"

        input_path = prompt_fasta_path("Input FASTA path: ")

        marker_type = ask_marker_type_from_menu(infer_marker_type(gene_name))
        file_status = ask_gene_status()
        gene_inputs.append(GeneInput(gene_name, input_path, marker_type, file_status))

    return gene_inputs


def collect_gene_fasta_inputs(purpose: str) -> list[GeneFastaInput]:
    """Collect named FASTA paths for overlap or concatenation."""
    print(f"\nEnter gene FASTA files for {purpose}.")
    gene_inputs: list[GeneFastaInput] = []
    gene_count = ask_gene_count()

    for index in range(1, gene_count + 1):
        print(f"\nGene {index} of {gene_count}")
        gene_name = ask_gene_name_from_menu(allow_existing_coi12=False)

        input_path = prompt_fasta_path("Cleaned/aligned FASTA path: ")

        gene_inputs.append(GeneFastaInput(gene_name, input_path))

    validate_unique_gene_names(gene_inputs)
    return gene_inputs


def ask_concat_mode() -> Literal["strict", "allow-missing"]:
    """Ask which concatenation mode to use."""
    if ACTIVE_WORKFLOW_DEFAULTS is not None:
        value = str(
            dict(ACTIVE_WORKFLOW_DEFAULTS.get("concatenation", {})).get(
                "mode", "allow-missing"
            )
        ).lower()
        if value not in {"strict", "allow-missing"}:
            raise ValueError(f"Unsupported planned concatenation mode: {value}")
        return value  # type: ignore[return-value]
    print("\nConcatenation mode")
    print("A. strict mode: all genes must contain exactly the same taxa")
    print("B. allow-missing mode: missing gene partitions are filled with N")
    while True:
        answer = input("Select mode (A/B): ").strip().lower()
        if answer in {"a", "strict", "strict mode"}:
            return "strict"
        if answer in {"b", "allow", "allow-missing", "allow missing", "allow-missing mode"}:
            return "allow-missing"
        print("Please enter A for strict mode or B for allow-missing mode.")


def ask_positive_int_with_default(prompt: str, default: int) -> int:
    """Ask for a positive integer, using a default for blank input."""
    while True:
        answer = input(f"{prompt} [{default}]: ").strip()
        if not answer:
            return default
        try:
            value = int(answer)
        except ValueError:
            print("Please enter a positive integer.")
            continue
        if value > 0:
            return value
        print("Please enter a positive integer.")


def ask_nonnegative_int(prompt: str) -> int:
    """Ask for a zero-or-positive integer."""
    while True:
        answer = input(prompt).strip()
        try:
            value = int(answer)
        except ValueError:
            print("Please enter a non-negative integer.")
            continue
        if value >= 0:
            return value
        print("Please enter a non-negative integer.")


def ask_burnin(ngen: int, samplefreq: int) -> tuple[int, str]:
    """Ask whether to auto-calculate or manually set MrBayes burnin."""
    automatic_burnin = calculate_auto_burnin(ngen, samplefreq)
    print("\nBurnin")
    print(f"A. auto: 25% of sampled trees ({automatic_burnin})")
    print("B. custom")
    while True:
        answer = input("Select burnin mode (A/B): ").strip().lower()
        if answer in {"", "a", "auto", "automatic"}:
            return automatic_burnin, "auto 25% of sampled trees"
        if answer in {"b", "custom", "manual"}:
            return ask_nonnegative_int("Custom burnin: "), "custom"
        print("Please enter A for automatic burnin or B for custom burnin.")


def collect_mrbayes_settings(
    outgroup_override: Iterable[str] | None = None,
) -> AnalysisConfig:
    """Collect interactive MrBayes run settings."""
    if ACTIVE_WORKFLOW_DEFAULTS is not None:
        settings = dict(ACTIVE_WORKFLOW_DEFAULTS.get("mrbayes", {}))
        partitions = parse_partitions_if_available(
            ACTIVE_WORKFLOW_ARTIFACT_PATHS.get(
                "partition_file",
                CONCAT_PARTITIONS_TXT_FILE,
            )
        )
        model_mapping = settings.get("partition_models", {})
        if not isinstance(model_mapping, dict):
            raise ValueError("MrBayes partition_models must be an object keyed by gene")
        missing_models = [
            partition.gene_name
            for partition in partitions
            if not str(model_mapping.get(partition.gene_name) or "").strip()
        ]
        if missing_models:
            raise ValueError(
                "MrBayes partition models are missing for: " + ", ".join(missing_models)
            )
        ngen = int(settings.get("ngen", 3000000))
        samplefreq = int(settings.get("samplefreq", 1000))
        burnin_fraction = float(settings.get("burnin_fraction", 0.25))
        burnin = int((ngen // samplefreq) * burnin_fraction)
        return AnalysisConfig(
            outgroup=tuple(outgroup_override or ()),
            partition_models=tuple(str(model_mapping[p.gene_name]) for p in partitions),
            ngen=ngen,
            samplefreq=samplefreq,
            nchains=int(settings.get("nchains", 4)),
            nruns=int(settings.get("nruns", 2)),
            burnin=burnin,
            burnin_mode=f"configured fraction {burnin_fraction}",
            log_filename=safe_filename_component(
                str(settings.get("log_filename", "BI_log.txt"))
            ),
            prset=str(settings.get("prset", "statefreqpr=dirichlet(1,1,1,1)")),
            unlink=tuple(settings.get("unlink", ("statefreq", "revmat", "shape", "pinvar"))),
            ratepr=str(settings.get("ratepr", "variable")),
            diagnfreq=int(settings.get("diagnfreq", 10000)),
            checkpoint=True,
            checkfreq=int(settings.get("checkfreq", settings.get("diagnfreq", 10000))),
        )
    print(translate("\nMrBayes parameters"))
    if outgroup_override is None:
        print(translate("Choose the outgroup based on biological evidence. ARKHE will not select it automatically."))
        outgroup_text = input("Outgroup taxon name, optional: ").strip()
        outgroup = (outgroup_text,) if outgroup_text else ()
    else:
        outgroup = tuple(outgroup_override)
        print(
            "MrBayes explicit outgroup command: "
            + (outgroup[0] if len(outgroup) == 1 else "omitted")
        )
    ngen = ask_positive_int_with_default("ngen", 3000000)
    samplefreq = ask_positive_int_with_default("samplefreq", 1000)
    nchains = ask_positive_int_with_default("nchains", 4)
    nruns = ask_positive_int_with_default("nruns", 2)
    burnin, burnin_mode = ask_burnin(ngen, samplefreq)
    log_filename = safe_filename_component(
        input("Log filename [BI_log.txt]: ").strip() or "BI_log.txt"
    )
    partitions = parse_partitions_if_available(CONCAT_PARTITIONS_TXT_FILE)
    if not partitions:
        raise ValueError(
            f"No MrBayes partitions were found in {CONCAT_PARTITIONS_TXT_FILE}; "
            "partition models cannot be configured."
        )
    partition_models: list[str] = []
    print(translate("Explicitly supply MrBayes lset parameters for each partition. No model is assumed."))
    for index, partition in enumerate(partitions, start=1):
        while True:
            value = input(translate("Partition {} ({}, {}-{}) lset parameters: ").format(index, partition.gene_name, partition.start, partition.end)).strip()
            if value:
                partition_models.append(value)
                break
            print(translate("A partition model is required. Example: nst=6 rates=invgamma"))
    prset = input(translate("prset parameters [statefreqpr=dirichlet(1,1,1,1)]: ")).strip()
    prset = prset or "statefreqpr=dirichlet(1,1,1,1)"
    unlink_text = input(translate("unlink parameters [statefreq revmat shape pinvar]: ")).strip()
    unlink = tuple(unlink_text.split()) if unlink_text else ("statefreq", "revmat", "shape", "pinvar")
    ratepr = input("ratepr [variable]: ").strip() or "variable"

    return AnalysisConfig(
        outgroup=outgroup,
        partition_models=tuple(partition_models),
        ngen=ngen,
        samplefreq=samplefreq,
        nchains=nchains,
        nruns=nruns,
        burnin=burnin,
        burnin_mode=burnin_mode,
        log_filename=log_filename,
        prset=prset,
        unlink=unlink,
        ratepr=ratepr,
    )


def _phase5_frozen_analysis_taxa(
    store: project_storage.ProjectStore,
    workflow: ResolvedWorkflow | None = None,
) -> FrozenAnalysisTaxa | None:
    """Return the immutable v2 role view, or ``None`` for legacy workflows.

    ProjectConfig and the project-level ``taxa.tsv`` remain editable data
    management views.  They therefore cannot be authoritative after an
    AnalysisInstance has frozen its DatasetSnapshot.
    """
    selected = workflow or ACTIVE_RESOLVED_WORKFLOW
    if (
        selected is None
        or selected.workflow_semantics_version != 2
    ):
        return None
    analysis = store.open_analysis(selected.run_id)
    snapshot = analysis.dataset_snapshot
    if snapshot is None:
        raise project_storage.ProjectSchemaError(
            "Analysis-first workflow is missing DatasetSnapshot"
        )
    if (
        snapshot.analysis_id != selected.run_id
        or snapshot.project_id != selected.source.project_id
    ):
        raise project_storage.ProjectSchemaError(
            "Frozen taxon metadata does not belong to this workflow"
        )

    raw_roles = snapshot.selection_rules.get(
        "role_assignments_by_taxon",
    )
    if not isinstance(raw_roles, Mapping):
        raise project_storage.ProjectSchemaError(
            "DatasetSnapshot is missing role_assignments_by_taxon"
        )
    roles = {
        taxon_id: str(raw_roles.get(taxon_id) or "unassigned")
        .strip()
        .casefold()
        for taxon_id in snapshot.taxon_ids
    }
    unsupported = sorted(
        taxon_id
        for taxon_id, role in roles.items()
        if role not in {"ingroup", "outgroup", "focal", "unassigned"}
    )
    if unsupported:
        raise project_storage.ProjectSchemaError(
            "DatasetSnapshot contains unsupported taxon roles: "
            + ", ".join(unsupported)
        )

    frozen_outgroups = tuple(
        taxon_id
        for taxon_id in snapshot.taxon_ids
        if roles[taxon_id] == "outgroup"
    )
    frozen_focal = tuple(
        taxon_id
        for taxon_id in snapshot.taxon_ids
        if roles[taxon_id] == "focal"
    )
    source_rooting = tuple(
        value.strip()
        for value in selected.source.rooting_reference.split(",")
        if value.strip()
    )
    raw_rooting = snapshot.selection_rules.get("rooting_reference", ())
    if isinstance(raw_rooting, str):
        snapshot_rooting = tuple(
            value.strip()
            for value in raw_rooting.split(",")
            if value.strip()
        )
    elif isinstance(raw_rooting, (list, tuple)):
        snapshot_rooting = tuple(
            str(value).strip()
            for value in raw_rooting
            if str(value).strip()
        )
    else:
        raise project_storage.ProjectSchemaError(
            "DatasetSnapshot rooting_reference must be a string or list"
        )
    if (
        set(selected.source.biological_outgroups) != set(frozen_outgroups)
        or set(selected.source.focal_taxa) != set(frozen_focal)
        or source_rooting != snapshot_rooting
    ):
        raise project_storage.ProjectSchemaError(
            "workflow.source taxon roles conflict with DatasetSnapshot"
        )
    invalid_rooting = sorted(set(snapshot_rooting) - set(frozen_outgroups))
    if invalid_rooting:
        raise project_storage.ProjectSchemaError(
            "Frozen rooting_reference is not a frozen biological outgroup: "
            + ", ".join(invalid_rooting)
        )

    records = tuple(
        taxa_metadata.TaxonRecord(
            taxon_id=taxon_id,
            display_name=taxon_id,
            role=(
                "outgroup"
                if roles[taxon_id] == "outgroup"
                else "unassigned"
                if roles[taxon_id] == "unassigned"
                else "ingroup"
            ),
            focal="yes" if roles[taxon_id] == "focal" else "no",
            notes=(
                "Frozen by DatasetSnapshot "
                + snapshot.dataset_id
            ),
        )
        for taxon_id in snapshot.taxon_ids
    )
    metadata = taxa_metadata.TaxaMetadata(records)
    metadata_path = analysis.run_dir / "inputs" / "taxa.snapshot.tsv"
    if metadata_path.is_file():
        existing = taxa_metadata.read_taxa_tsv(metadata_path)
        if existing != metadata:
            raise project_storage.ProjectSchemaError(
                "Run-local frozen taxa metadata no longer matches DatasetSnapshot"
            )
    else:
        taxa_metadata.write_taxa_tsv(metadata_path, records)
    return FrozenAnalysisTaxa(
        metadata=metadata,
        metadata_path=metadata_path,
        rooting_reference=snapshot_rooting,
    )


def load_mrbayes_taxa_decision(
    input_matrix: Path = CONCAT_FASTA_FILE,
) -> tuple[
    taxa_metadata.MrBayesOutgroupDecision,
    taxa_metadata.TaxaMetadata,
    Path,
]:
    """Resolve legal MrBayes outgroup handling from project taxa metadata."""
    store = project_storage.ProjectStore(ACTIVE_CONTEXT.project_root)
    project = store.ensure()
    frozen = _phase5_frozen_analysis_taxa(store)
    if frozen is None:
        taxa_path = store.taxon_metadata_path(project)
        metadata = taxa_metadata.read_taxa_tsv(taxa_path)
        rooting_reference = project.rooting_reference_taxa
    else:
        taxa_path = frozen.metadata_path
        metadata = frozen.metadata
        rooting_reference = frozen.rooting_reference
    if any(issue.severity == "error" for issue in metadata.definition_issues):
        raise taxa_metadata.TaxaValidationError(
            f"Conflicting or duplicate taxon_id rows in {taxa_path}; run --audit-taxa"
        )
    records = parse_fasta(input_matrix)
    duplicate_headers = get_duplicate_headers(records)
    if duplicate_headers:
        raise taxa_metadata.TaxaValidationError(
            "Combined matrix contains duplicate taxon_id values: "
            + ", ".join(duplicate_headers)
        )
    available_taxa = {
        record.header
        for record in records
        if any(character.upper() in taxa_metadata.USABLE_DNA_SYMBOLS for character in record.sequence)
    }
    unregistered = sorted(available_taxa - set(metadata.records_by_id))
    if unregistered:
        raise taxa_metadata.TaxaValidationError(
            "Combined matrix contains taxon_id values not registered in taxa.tsv: "
            + ", ".join(unregistered)
        )
    if not metadata.biological_outgroups:
        raise taxa_metadata.TaxaValidationError(
            f"No role=outgroup taxon is defined in {taxa_path}; run --audit-taxa"
        )
    if not available_taxa.intersection(metadata.biological_outgroups):
        raise taxa_metadata.TaxaValidationError(
            "No biological outgroup is present in the combined inference matrix"
        )
    invalid_rooting = [
        taxon_id
        for taxon_id in rooting_reference
        if taxon_id not in metadata.biological_outgroups or taxon_id not in available_taxa
    ]
    if invalid_rooting:
        raise taxa_metadata.TaxaValidationError(
            "rooting_reference must contain available biological outgroup taxon IDs: "
            + ", ".join(invalid_rooting)
        )
    if frozen is None:
        project = synchronize_project_taxa_cache(store, project, metadata)
    decision = taxa_metadata.select_mrbayes_outgroup(
        metadata.biological_outgroups,
        rooting_reference,
        available_taxa,
    )
    return decision, metadata, taxa_path


def ask_iqtree_alignment_path(base_dir: Path | None = None) -> Path:
    """Return the default IQ-TREE alignment or prompt for one."""
    selected = ACTIVE_WORKFLOW_ARTIFACT_PATHS.get("concatenated_matrix")
    if selected is not None and selected.is_file():
        return selected
    base_dir = active_base_dir(base_dir)
    default_path = Path(base_dir) / "06_concat" / CONCAT_FASTA_FILE.name
    if default_path.is_file():
        return default_path
    print(f"\nDefault IQ-TREE input was not found: {default_path}")
    return prompt_existing_path(
        "IQ-TREE alignment FASTA path",
        default_path=default_path,
        expected_suffix=FASTA_EXTENSIONS,
        base_dir=base_dir,
        search_dirs=[Path(base_dir) / "06_concat", Path(base_dir) / "03_clipkit", Path(base_dir) / "02_mafft"],
    )


def ask_iqtree_partition_path(base_dir: Path | None = None) -> Path:
    """Return the default partition file or prompt for one."""
    selected = ACTIVE_WORKFLOW_ARTIFACT_PATHS.get("partition_file")
    if selected is not None and selected.is_file():
        return selected
    base_dir = active_base_dir(base_dir)
    default_path = Path(base_dir) / "06_concat" / CONCAT_PARTITIONS_TXT_FILE.name
    if default_path.is_file():
        return default_path
    print(f"\nDefault IQ-TREE partition file was not found: {default_path}")
    return prompt_existing_path(
        "IQ-TREE partition/model file path",
        default_path=default_path,
        expected_suffix=(".txt", ".nex"),
        base_dir=base_dir,
        search_dirs=[Path(base_dir) / "06_concat", IQTREE_DIR, IQTREE_KEEP_DIR],
    )


def describe_iqtree_model_settings(partition_path: Path | None, model_args: list[str]) -> str:
    """Return a compact model description for logs and method summaries."""
    if model_args:
        return " ".join(model_args)
    if partition_path is not None:
        return translate("Reuse model/partition file: {}").format(partition_path)
    return translate("No model parameters set")


def ask_iqtree_model_settings(base_dir: Path | None = None) -> tuple[Path | None, list[str]]:
    """Ask for IQ-TREE model and partition settings."""
    base_dir = active_base_dir(base_dir)
    print(translate("\nIQ-TREE model and partition settings"))
    print(translate("A. Multigene analysis with a partition file and -m MFP+MERGE"))
    print(translate("B. Single gene or unpartitioned analysis with -m MFP"))
    print(translate("C. Reuse a model or partition model file"))
    print(translate("D. Enter the model after -m manually"))
    while True:
        answer = input(translate("Choose model settings (A/B/C/D): ")).strip().lower()
        if answer in {"", "a", "mfp", "mfp+merge"}:
            return ask_iqtree_partition_path(base_dir), ["-m", "MFP+MERGE"]
        if answer in {"b", "single", "single gene", "mfp-only", "mfp only"}:
            return None, ["-m", "MFP"]
        if answer in {"c", "existing", "partition", "model partition"}:
            return prompt_existing_path(
                translate("Existing model or partition file path"),
                expected_suffix=(".txt", ".nex"),
                base_dir=base_dir,
                search_dirs=[Path(base_dir) / "06_concat", IQTREE_DIR, IQTREE_KEEP_DIR],
            ), []
        if answer in {"d", "custom", "manual"}:
            model = ask_nonempty(translate("Model after -m (e.g. GTR+F+I+G4 or MFP): "))
            default_partition = Path(base_dir) / "06_concat" / CONCAT_PARTITIONS_TXT_FILE.name
            partition_path = default_partition if default_partition.is_file() else None
            if partition_path is None and ask_yes_no(translate("Use a partition file?"), default=True):
                partition_path = prompt_existing_path(
                    translate("IQ-TREE partition file path"),
                    default_path=default_partition,
                    expected_suffix=(".txt", ".nex"),
                    base_dir=base_dir,
                    search_dirs=[Path(base_dir) / "06_concat", IQTREE_DIR, IQTREE_KEEP_DIR],
                )
            return partition_path, ["-m", model]
        print(translate("Enter A, B, C or D."))


def ask_iqtree_bootstrap_args() -> list[str]:
    """Ask for IQ-TREE bootstrap settings."""
    print("\nIQ-TREE bootstrap")
    print("A. UFBoot -B")
    print("B. standard bootstrap -b")
    print("C. no bootstrap")
    print("D. both")
    while True:
        answer = input("Select bootstrap option (A/B/C/D): ").strip().lower()
        if answer in {"", "a", "ufboot", "u"}:
            count = ask_positive_int_with_default("UFBoot replicates", 1000)
            return ["-B", str(count)]
        if answer in {"b", "standard", "standard bootstrap"}:
            count = ask_positive_int_with_default("Standard bootstrap replicates", 1000)
            return ["-b", str(count)]
        if answer in {"c", "none", "no"}:
            return []
        if answer in {"d", "both"}:
            ufboot_count = ask_positive_int_with_default("UFBoot replicates", 1000)
            standard_count = ask_positive_int_with_default("Standard bootstrap replicates", 1000)
            return ["-B", str(ufboot_count), "-b", str(standard_count)]
        print("Please enter A, B, C, or D.")


def parse_iqtree_bootstrap_metadata(bootstrap_args: list[str]) -> tuple[str, str]:
    """Return user-facing bootstrap type/count from command args."""
    if "-B" in bootstrap_args:
        index = bootstrap_args.index("-B")
        count = bootstrap_args[index + 1] if index + 1 < len(bootstrap_args) else "not set"
        return "ultrafast bootstrap (-B)", count
    if "-b" in bootstrap_args:
        index = bootstrap_args.index("-b")
        count = bootstrap_args[index + 1] if index + 1 < len(bootstrap_args) else "not set"
        return "standard bootstrap (-b)", count
    return "none", "0"


def ask_iqtree_custom_bootstrap_settings(
    default_flag: str = "-B",
    default_count: int = 1000,
    default_bnni: bool = False,
) -> tuple[list[str], str, str, bool]:
    """Ask for bootstrap type, replicate count, and -bnni."""
    print(translate("\nIQ-TREE bootstrap settings"))
    print("A. ultrafast bootstrap: -B")
    print("B. standard bootstrap: -b")
    print(translate("C. No bootstrap"))
    while True:
        answer_raw = input(translate("Select bootstrap type (A/B/C): ")).strip()
        answer = answer_raw.lower()
        if answer in {"", "a", "ufboot", "ultrafast"} or answer_raw == "-B":
            flag = "-B"
            count = ask_positive_int_with_default(translate("Ultrafast bootstrap replicates"), default_count if default_flag == "-B" else 1000)
            bootstrap_args = [flag, str(count)]
            break
        if answer in {"b", "standard", "standard bootstrap", "-b"}:
            flag = "-b"
            count = ask_positive_int_with_default(translate("Standard bootstrap replicates"), default_count if default_flag == "-b" else 1000)
            bootstrap_args = [flag, str(count)]
            break
        if answer in {"c", "none", "no"}:
            bootstrap_args = []
            break
        print(translate("Enter A, B or C."))
    bootstrap_type, bootstrap_count = parse_iqtree_bootstrap_metadata(bootstrap_args)
    use_bnni = ask_yes_no(translate("Add -bnni to reduce the risk of inflated ultrafast bootstrap support?"), default=default_bnni)
    return bootstrap_args, bootstrap_type, bootstrap_count, use_bnni


def ask_iqtree_preset_settings() -> tuple[str, list[str], str, str, bool]:
    """Ask for one of four IQ-TREE presets or custom bootstrap settings."""
    presets = {
        "1": (translate("Quick test"), "-B", 1000, False, translate("Check workflow execution")),
        "2": (translate("Draft analysis"), "-B", 1000, False, translate("Preview the topology")),
        "3": (translate("Standard analysis"), "-B", 1000, True, translate("Routine pre-publication analysis")),
        "4": (translate("Intensive analysis"), "-B", 5000, True, translate("For complex data or additional replicates, optionally 10000")),
    }
    print(translate("\nIQ-TREE presets"))
    print(translate("1. Quick test, -B 1000 (IQ-TREE minimum), no -bnni by default"))
    print(translate("2. Draft analysis, -B 1000, no -bnni by default"))
    print(translate("3. Standard analysis, -B 1000 -bnni"))
    print(translate("4. Intensive analysis, -B 5000 -bnni, optionally 10000"))
    print(translate("5. Custom bootstrap type (-B/-b), count and -bnni"))
    while True:
        answer = input(translate("Select IQ-TREE preset (1/2/3/4/5): ")).strip().lower()
        if answer in presets:
            preset_name, flag, default_count, default_bnni, note = presets[answer]
            print(translate("\nSelected: {}. {}").format(preset_name, note))
            count = default_count
            if answer == "4":
                count = ask_positive_int_with_default(translate("Bootstrap replicates (10000 allowed)"), 5000)
            bootstrap_args = [flag, str(count)]
            use_bnni = default_bnni
            if ask_yes_no(translate("Adjust bootstrap type, replicates or -bnni for this preset?"), default=False):
                bootstrap_args, bootstrap_type, bootstrap_count, use_bnni = ask_iqtree_custom_bootstrap_settings(
                    flag,
                    count,
                    default_bnni,
                )
                return preset_name, bootstrap_args, bootstrap_type, bootstrap_count, use_bnni
            bootstrap_type, bootstrap_count = parse_iqtree_bootstrap_metadata(bootstrap_args)
            return preset_name, bootstrap_args, bootstrap_type, bootstrap_count, use_bnni
        if answer in {"5", "custom", "自定义"}:
            bootstrap_args, bootstrap_type, bootstrap_count, use_bnni = ask_iqtree_custom_bootstrap_settings()
            return translate("Custom mode"), bootstrap_args, bootstrap_type, bootstrap_count, use_bnni
        print(translate("Enter 1, 2, 3, 4 or 5."))


def ask_iqtree_extra_args() -> list[str]:
    """Ask for optional IQ-TREE arguments appended to the command."""
    raw_args = input(translate("Extra IQ-TREE arguments (optional, omit -s/-p/-m/-B/-b/-T/--prefix): ")).strip()
    return split_custom_args(raw_args) if raw_args else []


def ask_iqtree_threads() -> str:
    """Ask for IQ-TREE thread count."""
    while True:
        answer = input("Threads [AUTO]: ").strip()
        if not answer:
            return "AUTO"
        if answer.upper() == "AUTO":
            return "AUTO"
        try:
            count = int(answer)
        except ValueError:
            print("Please enter a positive integer or AUTO.")
            continue
        if count > 0:
            return str(count)
        print("Please enter a positive integer or AUTO.")


def ask_iqtree_sequence_type() -> str:
    """Ask for IQ-TREE sequence type, defaulting to DNA."""
    valid_types = {"DNA", "AA", "CODON", "BIN", "MORPH"}
    marker_type_values = {marker_type.lower() for marker_type in MARKER_TYPE_CHOICES}
    while True:
        answer = input("IQ-TREE sequence type [-st DNA]: ").strip()
        if not answer:
            return "DNA"
        if answer.lower() in marker_type_values:
            print("That is a marker type, not an IQ-TREE sequence type. Use DNA for DNA FASTA.")
            continue
        normalized = answer.upper()
        if normalized in valid_types:
            return normalized
        print("Please enter DNA, AA, CODON, BIN, or MORPH. Press Enter for DNA.")


def collect_iqtree_run_settings(executable: str, base_dir: Path | None = None) -> IqtreeRunSettings:
    """Collect all IQ-TREE runner settings."""
    base_dir = active_base_dir(base_dir)
    if ACTIVE_WORKFLOW_DEFAULTS is not None:
        settings = dict(ACTIVE_WORKFLOW_DEFAULTS.get("iqtree", {}))
        alignment_path = ask_iqtree_alignment_path(base_dir)
        partition_path = ask_iqtree_partition_path(base_dir) if settings.get("partitioned", True) else None
        model = str(settings.get("model", "MFP+MERGE"))
        bootstrap_flag = str(settings.get("bootstrap_flag", "-B"))
        bootstrap_count = settings.get("bootstrap_replicates", 1000)
        bootstrap_args = (
            [bootstrap_flag, str(int(bootstrap_count))]
            if bootstrap_flag in {"-B", "-b"} and bootstrap_count is not None
            else []
        )
        bootstrap_type, bootstrap_count_text = parse_iqtree_bootstrap_metadata(bootstrap_args)
        return IqtreeRunSettings(
            executable=executable,
            alignment_path=alignment_path,
            sequence_type=str(settings.get("sequence_type", "DNA")),
            partition_path=partition_path,
            model_args=["-m", model] if model else [],
            bootstrap_args=bootstrap_args,
            prefix=str(settings.get("prefix", "ML_multigene")),
            threads=str(dict(ACTIVE_WORKFLOW_DEFAULTS.get("execution", {})).get("threads", "AUTO")),
            redo=bool(settings.get("redo", False)),
            preset_name="project configured workflow",
            model_description=model,
            bootstrap_type=bootstrap_type,
            bootstrap_count=bootstrap_count_text,
            use_bnni=bool(settings.get("bnni", True)),
            extra_args=[str(item) for item in settings.get("extra_args", [])],
        )
    alignment_path = ask_iqtree_alignment_path(base_dir)
    sequence_type = ask_iqtree_sequence_type()
    partition_path, model_args = ask_iqtree_model_settings(base_dir)
    preset_name, bootstrap_args, bootstrap_type, bootstrap_count, use_bnni = ask_iqtree_preset_settings()
    prefix = input("Output prefix [ML_multigene]: ").strip() or "ML_multigene"
    threads = ask_iqtree_threads()
    extra_args = ask_iqtree_extra_args()
    redo = ask_yes_no("Use -redo?", default=False)
    return IqtreeRunSettings(
        executable=executable,
        alignment_path=alignment_path,
        sequence_type=sequence_type,
        partition_path=partition_path,
        model_args=model_args,
        bootstrap_args=bootstrap_args,
        prefix=prefix,
        threads=threads,
        redo=redo,
        preset_name=preset_name,
        model_description=describe_iqtree_model_settings(partition_path, model_args),
        bootstrap_type=bootstrap_type,
        bootstrap_count=bootstrap_count,
        use_bnni=use_bnni,
        extra_args=extra_args,
    )


def ask_mrbayes_run_mode() -> str:
    """Ask whether to print only the MrBayes command or execute it."""
    if ACTIVE_WORKFLOW_DEFAULTS is not None:
        return "run"
    print("\nMrBayes run mode")
    print("A. dry-run only; print command without running")
    print("B. run MrBayes now")
    while True:
        answer = input("Select mode (A/B): ").strip().lower()
        if answer in {"", "a", "dry-run", "dry", "command", "command only"}:
            return "dry-run"
        if answer in {"b", "run", "run now"}:
            return "run"
        print("Please enter A for dry-run or B to run MrBayes.")


def ask_mafft_strategy() -> list[str]:
    """Ask for MAFFT alignment strategy arguments."""
    if ACTIVE_WORKFLOW_DEFAULTS is not None:
        settings = dict(ACTIVE_WORKFLOW_DEFAULTS.get("mafft", {}))
        preset = str(settings.get("preset", "auto")).lower()
        if preset in MAFFT_STRATEGY_ARGS:
            return [*MAFFT_STRATEGY_ARGS[preset], *[str(item) for item in settings.get("extra_args", [])]]
        raise ValueError(f"Unsupported planned MAFFT preset: {preset}")
    print("\nMAFFT strategy")
    print("A. --auto")
    print("B. --globalpair --maxiterate 1000 (approx. G-INS-i)")
    print("C. --localpair --maxiterate 1000 (approx. L-INS-i)")
    print("D. --genafpair --maxiterate 1000 (approx. E-INS-i)")
    print("E. custom arguments")
    while True:
        answer = input("Select strategy (A/B/C/D/E): ").strip().lower()
        if answer in {"", "a", "auto"}:
            return MAFFT_STRATEGY_ARGS["auto"]
        if answer in {"b", "ginsi", "g-ins-i", "globalpair"}:
            return MAFFT_STRATEGY_ARGS["ginsi"]
        if answer in {"c", "linsi", "l-ins-i", "localpair"}:
            return MAFFT_STRATEGY_ARGS["linsi"]
        if answer in {"d", "einsi", "e-ins-i", "genafpair"}:
            return MAFFT_STRATEGY_ARGS["einsi"]
        if answer in {"e", "custom"}:
            raw_args = input("Custom MAFFT arguments, excluding input/output path: ").strip()
            return split_custom_args(raw_args)
        print("Please enter A, B, C, D, or E.")


def ask_mafft_adjust_direction(accurate_supported: bool) -> str | None:
    """Ask whether MAFFT should adjust sequence direction."""
    if ACTIVE_WORKFLOW_DEFAULTS is not None:
        value = dict(ACTIVE_WORKFLOW_DEFAULTS.get("mafft", {})).get("adjustdirection", False)
        if not value:
            return None
        if str(value).lower() in {"accurate", "adjustdirectionaccurately"}:
            return "--adjustdirectionaccurately" if accurate_supported else "--adjustdirection"
        return "--adjustdirection"
    print("\nMAFFT direction adjustment")
    print("A. no direction adjustment")
    print("B. --adjustdirection")
    print("C. --adjustdirectionaccurately")
    while True:
        answer = input("Select direction option (A/B/C): ").strip().lower()
        if answer in {"", "a", "no", "none"}:
            return None
        if answer in {"b", "adjustdirection", "--adjustdirection"}:
            return "--adjustdirection"
        if answer in {"c", "accurate", "adjustdirectionaccurately", "--adjustdirectionaccurately"}:
            if accurate_supported:
                return "--adjustdirectionaccurately"
            print("This MAFFT build did not advertise --adjustdirectionaccurately; falling back to --adjustdirection.")
            return "--adjustdirection"
        print("Please enter A, B, or C.")


def ask_clipkit_mode() -> tuple[str, list[str] | None]:
    """Ask for ClipKIT trimming mode or custom arguments."""
    if ACTIVE_WORKFLOW_DEFAULTS is not None:
        settings = dict(ACTIVE_WORKFLOW_DEFAULTS.get("clipkit", {}))
        mode = settings.get("mode") or "kpic-gappy"
        extra = [str(item) for item in settings.get("extra_args", [])]
        return str(mode), extra or None
    print("\nClipKIT mode")
    print("A. kpic-gappy (default)")
    print("B. gappy")
    print("C. kpic")
    print("D. smart-gap")
    print("E. custom arguments")
    while True:
        answer = input("Select mode (A/B/C/D/E): ").strip().lower()
        if answer in {"", "a", "kpic-gappy"}:
            return "kpic-gappy", None
        if answer in {"b", "gappy"}:
            return "gappy", None
        if answer in {"c", "kpic"}:
            return "kpic", None
        if answer in {"d", "smart-gap", "smart gap"}:
            return "smart-gap", None
        if answer in {"e", "custom"}:
            raw_args = input("Custom ClipKIT arguments, excluding input/output path: ").strip()
            return "custom", split_custom_args(raw_args)
        print("Please enter A, B, C, D, or E.")


def log_cleaning_rules() -> None:
    """Record the active header cleaning rules in the pipeline log."""
    log_event(
        "Header cleaning rules: trim spaces; replace every non-ASCII-letter/digit/underscore character "
        "with underscores; collapse repeated underscores; trim leading/trailing underscores; prefix T_ "
        "when the original name or cleaned token does not start with an English letter; require "
        "^[A-Za-z][A-Za-z0-9_]*$; add _2/_3 suffixes for cleaned duplicate headers."
    )


def print_header() -> None:
    """Print the application header."""
    context = get_project_context()
    print(f"\n{APPLICATION_NAME}")
    print(APPLICATION_TAGLINE)
    if current_language() == SIMPLIFIED_CHINESE:
        print(APPLICATION_NAME_ZH)
    print(f"Project root: {context.project_root}")
    print(f"Input directory: {context.input_dir}")
    print(f"Run ID: {context.run_id}")
    print(f"Run directory: {context.run_dir}")
    print(f"Log file: {LOG_FILE}")


def ask_yes_no(prompt: str, default: bool = False) -> bool:
    """Ask a yes/no question and return True for yes."""
    if ACTIVE_WORKFLOW_DEFAULTS is not None:
        if "Dry-run only" in prompt:
            return False
        if "Use -redo" in prompt:
            return bool(dict(ACTIVE_WORKFLOW_DEFAULTS.get("iqtree", {})).get("redo", False))
        return True
    suffix = " [Y/n]: " if default else " [y/N]: "
    while True:
        answer = input(prompt + suffix).strip().lower()
        if not answer:
            return default
        if answer in {"y", "yes"}:
            return True
        if answer in {"n", "no"}:
            return False
        print("Please enter y or n.")


def confirm_step(operation: str) -> bool:
    """Print the planned operation and ask whether to continue."""
    if ACTIVE_WORKFLOW_DEFAULTS is not None:
        log_event(f"Workflow plan pre-approved step: {operation}")
        return True
    print("\nPlanned operation:")
    print(f"- {operation}")
    log_event(f"User prompted before step: {operation}")
    confirmed = ask_yes_no("Continue?", default=False)
    log_event(f"User response for step '{operation}': {'yes' if confirmed else 'no'}")
    return confirmed


def confirm_overwrite(path: Path) -> bool:
    """Ask before overwriting an existing file."""
    if not path.exists():
        return True

    if ACTIVE_WORKFLOW_DEFAULTS is not None:
        # The executor calls a step only when it is pending, stale, or selected
        # for retry.  Refusing to replace that step's own partial output makes
        # recovery impossible.  Completed steps never reach this branch.
        log_event(
            "Workflow execution approved replacement of a pending/stale step "
            f"output: {path}"
        )
        return True

    print(f"\nOutput already exists: {path}")
    log_event(f"Overwrite confirmation requested for: {path}")
    confirmed = ask_yes_no("Overwrite this file?", default=False)
    log_event(f"Overwrite response for '{path}': {'yes' if confirmed else 'no'}")
    return confirmed


def initialize_project_folders() -> None:
    """Create the standard project directory structure."""
    operation = "Create project folders without deleting or modifying raw files."
    if not confirm_step(operation):
        print("Skipped project folder initialization.")
        update_last_action(
            "Initialize project folders",
            "skipped",
            "User skipped project folder initialization.",
            next_suggestion="Run this step before starting a new project if folders are missing.",
        )
        return
    state = load_project_state()
    print_step_banner("Project folder initialization", [], BASE_DIR, state)

    created_dirs: list[str] = []
    existing_dirs: list[str] = []

    input_dir = get_project_context().input_dir
    if input_dir.exists():
        existing_dirs.append(f"input: {input_dir}")
    else:
        input_dir.mkdir(parents=True)
        created_dirs.append(f"input: {input_dir}")

    for relative_dir in PROJECT_DIRS:
        target_dir = BASE_DIR / relative_dir
        if target_dir.exists():
            existing_dirs.append(relative_dir)
            continue
        target_dir.mkdir(parents=True, exist_ok=True)
        created_dirs.append(relative_dir)

    print("\nProject folder initialization complete.")
    if created_dirs:
        print("Created:")
        for directory in created_dirs:
            print(f"- {directory}")
    if existing_dirs:
        print("Already existed:")
        for directory in existing_dirs:
            print(f"- {directory}")

    log_event(f"Created directories: {created_dirs if created_dirs else 'none'}")
    log_event(f"Existing directories: {existing_dirs if existing_dirs else 'none'}")
    ensure_project_state_file()
    update_project_state_last_completed_step("project_initialized")
    update_last_action(
        "Initialize project folders",
        "success",
        "Created missing project folders and left existing folders unchanged.",
        output_files=[BASE_DIR / directory for directory in created_dirs],
        notes=[
            f"Created folders: {', '.join(created_dirs) if created_dirs else 'none'}",
            f"Already existed: {', '.join(existing_dirs) if existing_dirs else 'none'}",
            f"Project state file: {PROJECT_STATE_FILE.name}",
        ],
        next_suggestion="Run FASTA QC and header cleaning.",
    )


def fasta_qc_and_header_cleaning() -> None:
    """Run FASTA QC and write cleaned FASTA/header map/report outputs."""
    operation = (
        "Run FASTA QC and header cleaning on user-prepared gene FASTA files. "
        "Raw input files will be read only and will not be modified."
    )
    if not confirm_step(operation):
        print("Skipped FASTA QC and header cleaning.")
        update_last_action(
            "FASTA QC and header cleaning",
            "skipped",
            "User skipped FASTA QC and header cleaning.",
            next_suggestion="Run this step before MAFFT so headers are safe for downstream tools.",
        )
        return

    state = get_or_create_project_state()
    gene_inputs = collect_gene_inputs_from_state(state)
    print_step_banner(
        "FASTA QC and header cleaning",
        [(gene_input.gene_name, gene_input.input_path) for gene_input in gene_inputs],
        CLEANED_DIR,
        state,
    )
    CLEANED_DIR.mkdir(parents=True, exist_ok=True)

    clean_fasta_outputs = make_clean_fasta_output_paths(gene_inputs)
    planned_outputs = [*clean_fasta_outputs, HEADER_MAP_FILE, QC_REPORT_FILE]

    for output_path in planned_outputs:
        if not confirm_overwrite(output_path):
            print("Stopped before writing outputs.")
            log_event(f"FASTA QC stopped because overwrite was declined for: {output_path}")
            update_last_action(
                "FASTA QC and header cleaning",
                "skipped",
                "Stopped before writing FASTA QC outputs because overwrite was declined.",
                input_files=[gene_input.input_path for gene_input in gene_inputs],
                output_files=planned_outputs,
                notes=f"Overwrite declined for: {output_path}",
                next_suggestion="Rerun FASTA QC and choose whether to overwrite or move existing files.",
            )
            return

    log_event("FASTA QC and header cleaning started")
    log_event(f"Run timestamp: {datetime.now().isoformat(timespec='seconds')}")
    log_cleaning_rules()

    header_map_rows: list[dict[str, object]] = []
    qc_rows: list[dict[str, object]] = []
    qc_assessments: list[tuple[str, FastaQCAssessment]] = []
    written_clean_fastas: list[Path] = []

    for gene_input, output_path in zip(gene_inputs, clean_fasta_outputs):
        records = parse_fasta(gene_input.input_path)
        clean_headers = clean_headers_with_suffixes(record.header for record in records)
        assessment = assess_fasta_data_quality(
            records,
            expect_alignment=gene_input.file_status in {"aligned", "trimmed", "codon_processed"},
        )
        qc_assessments.append((gene_input.gene_name, assessment))
        gene_qc_rows = make_qc_rows(gene_input, records, clean_headers)
        qc_rows.extend(gene_qc_rows)
        header_map_rows.extend(
            {
                "gene": gene_input.gene_name,
                "old_header": record.header,
                "clean_header": clean_header_name,
            }
            for record, clean_header_name in zip(records, clean_headers)
        )

        print_gene_qc_summary(gene_input, gene_qc_rows, output_path)
        if assessment.state == "fatal":
            print("- Fatal QC errors: cleaned FASTA was not written or accepted for analysis.")
            for issue in assessment.issues:
                if issue.severity == "fatal":
                    print(f"  - {issue.message}")
            log_event(f"Fatal FASTA QC for gene={gene_input.gene_name}; cleaned output withheld")
            continue
        write_fasta(records, clean_headers, output_path)
        written_clean_fastas.append(output_path)
        update_project_gene_path_after_output(gene_input.gene_name, "cleaned_fasta", output_path, "cleaned")
        log_event(
            f"Processed gene={gene_input.gene_name}; marker_type={gene_input.marker_type}; "
            f"file_status={gene_input.file_status}; input={gene_input.input_path}; output={output_path}"
        )

    write_tsv(HEADER_MAP_FILE, header_map_rows, ["gene", "old_header", "clean_header"])
    write_tsv(
        QC_REPORT_FILE,
        qc_rows,
        [
            "gene",
            "marker_type",
            "file_status",
            "input_path",
            "sequence_count",
            "all_lengths",
            "file_equal_length",
            "file_has_gap",
            "old_header",
            "clean_header",
            "sequence_length",
            "empty_sequence",
            "record_has_gap",
            "duplicate_header",
            "empty_header",
            "header_has_space",
            "header_has_non_ascii",
            "header_has_dangerous_char",
            "sequence_has_illegal_char",
            "illegal_sequence_chars",
            "qc_severity",
            "qc_issues",
        ],
    )

    print("\nFASTA QC and header cleaning complete.")
    print(f"Header map: {HEADER_MAP_FILE}")
    print(f"QC report: {QC_REPORT_FILE}")
    log_event(f"Header cleaning map written: {HEADER_MAP_FILE}")
    log_event(f"FASTA QC report written: {QC_REPORT_FILE}")
    log_event("FASTA QC and header cleaning finished")
    update_project_state_last_completed_step("fasta_qc")
    duplicate_count = sum(1 for row in qc_rows if row["duplicate_header"])
    illegal_count = sum(1 for row in qc_rows if row["sequence_has_illegal_char"])
    renamed_count = sum(1 for row in header_map_rows if row["old_header"] != row["clean_header"])
    all_qc_issues = [
        {
            "gene": gene_name,
            "severity": issue.severity,
            "code": issue.code,
            "message": issue.message,
        }
        for gene_name, assessment in qc_assessments
        for issue in assessment.issues
    ]
    overall_qc_state = (
        "fatal"
        if any(assessment.state == "fatal" for _, assessment in qc_assessments)
        else "warning"
        if any(assessment.state == "warning" for _, assessment in qc_assessments)
        else "pass"
    )
    update_run_status_section("data_qc", overall_qc_state, {"issues": all_qc_issues})
    update_last_action(
        "FASTA QC and header cleaning",
        "success",
        "Ran FASTA QC, cleaned headers, and wrote cleaned FASTA files.",
        input_files=[gene_input.input_path for gene_input in gene_inputs],
        output_files=[*written_clean_fastas, HEADER_MAP_FILE, QC_REPORT_FILE, STATUS_JSON_FILE, STATUS_REPORT_FILE],
        notes=[
            f"Headers automatically renamed: {renamed_count}",
            f"Duplicate header records flagged: {duplicate_count}",
            f"Records with illegal sequence characters: {illegal_count}",
            f"Data QC state: {overall_qc_state}",
        ],
        next_suggestion="Run Taxon overlap check or Run MAFFT.",
    )


def taxon_overlap_check() -> None:
    """Write a taxon presence/absence table across cleaned FASTA files."""
    operation = (
        "Check taxon overlap across cleaned FASTA files. "
        "This step reports presence/absence only and will not delete any taxon."
    )
    if not confirm_step(operation):
        print("Skipped taxon overlap check.")
        update_last_action(
            "Taxon overlap check",
            "skipped",
            "User skipped taxon overlap checking.",
            next_suggestion="Run Taxon overlap check before concatenation if taxa differ among genes.",
        )
        return

    state = get_or_create_project_state()
    gene_inputs = collect_gene_fasta_inputs_from_state(
        state,
        ["cleaned_fasta", "original_fasta"],
        "taxon overlap check",
    )
    print_step_banner("Taxon overlap check", banner_inputs_from_gene_fasta_inputs(gene_inputs), CLEANED_DIR, state)
    audit_paths = taxa_metadata.taxon_audit_paths(CLEANED_DIR)
    planned_outputs = [
        TAXON_OVERLAP_FILE,
        TAXON_OVERLAP_SUMMARY_FILE,
        *audit_paths.as_dict().values(),
    ]
    for output_path in planned_outputs:
        if not confirm_overwrite(output_path):
            print("Stopped before writing outputs.")
            log_event(f"Taxon overlap stopped because overwrite was declined for: {output_path}")
            update_last_action(
                "Taxon overlap check",
                "skipped",
                "Stopped before writing taxon overlap outputs because overwrite was declined.",
                input_files=[gene_input.input_path for gene_input in gene_inputs],
                output_files=planned_outputs,
                notes=f"Overwrite declined for: {output_path}",
                next_suggestion="Rerun Taxon overlap check and allow overwrite if appropriate.",
            )
            return

    overlap_path, summary_path, summary_text = write_taxon_overlap_outputs(gene_inputs)
    print("\nTaxon overlap check complete.")
    print(f"Overlap table: {overlap_path}")
    print(f"Summary: {summary_path}")
    print("\n" + summary_text)
    log_event(f"Taxon overlap table written: {overlap_path}")
    log_event(f"Taxon overlap summary written: {summary_path}")
    store = project_storage.ProjectStore(ACTIVE_CONTEXT.project_root)
    _project, metadata_result, metadata_paths, taxa_path = perform_project_taxa_audit(
        store,
        CLEANED_DIR,
        [
            taxa_metadata.GeneTaxonFile(gene_input.gene_name, gene_input.input_path)
            for gene_input in gene_inputs
        ],
    )
    print(f"Taxon metadata: {taxa_path}")
    print(f"Metadata audit: {'PASS' if metadata_result.passed else 'FAIL'}")
    print(f"Metadata validation report: {metadata_paths.validation_report}")
    log_event(
        "Taxon metadata audit completed: "
        f"passed={metadata_result.passed}; errors={metadata_result.error_count}; "
        f"warnings={metadata_result.warning_count}"
    )
    update_project_state_last_completed_step("taxon_overlap")
    gene_names = [gene_input.gene_name for gene_input in gene_inputs]
    complete_taxa = sum(1 for row in read_taxon_sets(gene_inputs)[0] if all(row.get(gene_name) == "yes" for gene_name in gene_names))
    total_taxa = len(read_taxon_sets(gene_inputs)[0])
    update_last_action(
        "Taxon overlap check",
        "success" if metadata_result.passed else "warning",
        "Checked taxon presence and absence across configured gene FASTA files and taxa.tsv.",
        input_files=[taxa_path, *(gene_input.input_path for gene_input in gene_inputs)],
        output_files=[overlap_path, summary_path, *metadata_paths.as_dict().values()],
        notes=[
            f"Taxa present in all genes: {complete_taxa}",
            f"Taxa with at least one missing gene: {total_taxa - complete_taxa}",
            f"Metadata audit errors: {metadata_result.error_count}",
            f"Metadata audit warnings: {metadata_result.warning_count}",
        ],
        next_suggestion=(
            "Run MAFFT or concatenate once matrices are aligned and trimmed."
            if metadata_result.passed
            else f"Fix {taxa_path} and rerun Taxon overlap check before inference."
        ),
    )


def concatenate_gene_matrices() -> None:
    """Interactively concatenate aligned gene matrices."""
    operation = (
        "Concatenate aligned gene FASTA matrices. "
        "Each gene must already be aligned and internally equal length."
    )
    if not confirm_step(operation):
        print("Skipped gene matrix concatenation.")
        update_last_action(
            "Concatenate gene matrices",
            "skipped",
            "User skipped multigene concatenation.",
            next_suggestion="Run this step after MAFFT/ClipKIT and COI12 processing are complete.",
        )
        return

    state = get_or_create_project_state()
    print("\nConcatenation order matters because it defines partition ranges.")
    gene_inputs = collect_concatenation_inputs_from_state(state)
    print_step_banner(
        "Multigene concatenation",
        banner_inputs_from_gene_fasta_inputs(gene_inputs),
        CONCAT_DIR,
        state,
    )
    mode = ask_concat_mode()

    planned_outputs = [
        CONCAT_FASTA_FILE,
        CONCAT_PARTITIONS_TXT_FILE,
        CONCAT_PARTITIONS_NEX_FILE,
        CONCAT_INFO_FILE,
        CONCAT_MISSING_DATA_FILE,
        CONCAT_TAXON_MISSINGNESS_FILE,
        CONCAT_GENE_COVERAGE_FILE,
        STRICT_TAXON_DIFFERENCES_FILE,
    ]
    for output_path in planned_outputs:
        if not confirm_overwrite(output_path):
            print("Stopped before writing outputs.")
            log_event(f"Concatenation stopped because overwrite was declined for: {output_path}")
            update_last_action(
                "Concatenate gene matrices",
                "skipped",
                "Stopped before writing concatenation outputs because overwrite was declined.",
                input_files=[gene_input.input_path for gene_input in gene_inputs],
                output_files=planned_outputs,
                notes=f"Overwrite declined for: {output_path}",
                next_suggestion="Rerun concatenation and allow overwrite if appropriate.",
            )
            return

    try:
        outputs = concatenate_gene_matrices_to_files(
            gene_inputs,
            mode,
            write_workflow_summaries=True,
        )
    except ValueError as error:
        update_last_action(
            "Concatenate gene matrices",
            "failed",
            "Tried to concatenate aligned gene matrices.",
            input_files=[gene_input.input_path for gene_input in gene_inputs],
            output_files=[STRICT_TAXON_DIFFERENCES_FILE],
            notes=str(error),
            next_suggestion="Check strict_mode_taxon_differences.tsv or rerun in allow-missing mode.",
        )
        raise
    print("\nMultigene concatenation complete.")
    for label, path in outputs.items():
        print(f"- {label}: {path}")
    log_event(
        f"Concatenated {len(gene_inputs)} genes in {mode} mode; "
        f"output={outputs['fasta']}"
    )
    update_project_state_last_completed_step("concat")
    partitions = parse_partitions_txt(outputs["partitions_txt"])
    update_last_action(
        "Concatenate gene matrices",
        "success",
        "Concatenated gene matrices in the configured order.",
        input_files=[gene_input.input_path for gene_input in gene_inputs],
        output_files=list(outputs.values()),
        notes=[
            f"Mode: {mode}",
            "Gene order: " + ", ".join(gene_input.gene_name for gene_input in gene_inputs),
            "Gene lengths: " + ", ".join(f"{partition.gene_name}={partition.sequence_length}" for partition in partitions),
            f"Total concatenated length: {partitions[-1].end if partitions else 0}",
        ],
        next_suggestion="Generate MrBayes NEXUS file and/or Run IQ-TREE.",
    )


def generate_mrbayes_nexus_file() -> None:
    """Interactively generate a full MrBayes-ready NEXUS file."""
    operation = (
        "Generate MrBayes NEXUS input from 06_concat/combined_multigene.fasta, "
        "combined_multigene_partitions.txt, and combined_multigene_info.txt. "
        "The original FASTA will be read only and will not be modified."
    )
    if not confirm_step(operation):
        print("Skipped MrBayes NEXUS generation.")
        update_last_action(
            "Generate MrBayes NEXUS file",
            "skipped",
            "User skipped MrBayes NEXUS generation.",
            next_suggestion="Run this step before Run MrBayes.",
        )
        return

    input_matrix = ACTIVE_WORKFLOW_ARTIFACT_PATHS.get(
        "concatenated_matrix",
        CONCAT_FASTA_FILE,
    )
    partition_file = ACTIVE_WORKFLOW_ARTIFACT_PATHS.get(
        "partition_file",
        CONCAT_PARTITIONS_TXT_FILE,
    )
    info_file = ACTIVE_WORKFLOW_ARTIFACT_PATHS.get(
        "concatenation_info",
        CONCAT_INFO_FILE,
    )
    state = load_project_state()
    print_step_banner(
        "Generate MrBayes NEXUS file",
        [
            ("combined matrix", input_matrix),
            ("partition file", partition_file),
            ("concat info", info_file),
        ],
        MRBAYES_DIR,
        state,
    )
    decision, metadata, taxa_path = load_mrbayes_taxa_decision(input_matrix)
    print(f"Taxon metadata: {taxa_path}")
    print(
        "Biological outgroups: "
        + ", ".join(decision.biological_outgroups)
    )
    print(
        "Rooting reference: "
        + (", ".join(decision.rooting_reference) or "not selected")
    )
    print(f"MrBayes policy: {decision.reason}")
    settings = collect_mrbayes_settings(decision.command_outgroup).with_taxa_metadata(
        biological_outgroups=metadata.biological_outgroups,
        rooting_reference=decision.rooting_reference,
        command_outgroup=decision.command_outgroup,
        policy=decision.reason,
    )
    record_manifest_analysis_settings(
        "mrbayes",
        {
            "outgroup": list(settings.outgroup),
            "biological_outgroups": list(settings.biological_outgroups),
            "rooting_reference": list(settings.rooting_reference),
            "mrbayes_outgroup_policy": settings.mrbayes_outgroup_policy,
            "partition_models": list(settings.partition_models),
            "prset": settings.prset,
            "unlink": list(settings.unlink),
            "ratepr": settings.ratepr,
            "partition_name": settings.partition_name,
            "ngen": settings.ngen,
            "samplefreq": settings.samplefreq,
            "nchains": settings.nchains,
            "nruns": settings.nruns,
            "burnin": settings.burnin,
            "burnin_mode": settings.burnin_mode,
            "log_filename": settings.log_filename,
            "random_seed": None,
            "swap_seed": None,
        },
    )
    if settings.biological_outgroups:
        update_project_state_outgroup(" ".join(settings.biological_outgroups))
    planned_outputs = [MRBAYES_BLOCK_FILE, MRBAYES_FULL_NEXUS_FILE, MRBAYES_SUMMARY_FILE]
    for output_path in planned_outputs:
        if not confirm_overwrite(output_path):
            print("Stopped before writing outputs.")
            log_event(f"MrBayes NEXUS generation stopped because overwrite was declined for: {output_path}")
            update_last_action(
                "Generate MrBayes NEXUS file",
                "skipped",
                "Stopped before writing MrBayes NEXUS outputs because overwrite was declined.",
                input_files=[taxa_path, input_matrix, partition_file, info_file],
                output_files=planned_outputs,
                notes=f"Overwrite declined for: {output_path}",
                next_suggestion="Rerun NEXUS generation and allow overwrite if appropriate.",
            )
            return

    outputs = generate_mrbayes_nexus_files(
        settings,
        input_matrix=input_matrix,
        partition_file=partition_file,
        info_file=info_file,
    )
    print("\nMrBayes NEXUS generation complete.")
    for label, path in outputs.items():
        print(f"- {label}: {path}")
    print(f"\nRun with: mb {outputs['nexus']}")
    log_event(f"MrBayes NEXUS written: {outputs['nexus']}")
    update_project_state_last_completed_step("mrbayes_nexus")
    update_last_action(
        "Generate MrBayes NEXUS file",
        "success",
        "Generated MrBayes NEXUS input and MrBayes block.",
        input_files=[taxa_path, input_matrix, partition_file, info_file],
        output_files=list(outputs.values()),
        notes=[
            f"ngen: {settings.ngen}",
            f"samplefreq: {settings.samplefreq}",
            f"nchains: {settings.nchains}",
            f"nruns: {settings.nruns}",
            f"burnin: {settings.burnin}",
            "Biological outgroups: " + ", ".join(settings.biological_outgroups),
            "Rooting reference: " + (", ".join(settings.rooting_reference) or "not selected"),
            f"MrBayes outgroup policy: {settings.mrbayes_outgroup_policy}",
        ],
        next_suggestion="Run MrBayes or dry-run the command first.",
    )


def run_mafft() -> None:
    """Interactively run MAFFT for selected gene FASTA files."""
    operation = (
        "Run MAFFT on selected gene FASTA files. "
        "Inputs will be read only; aligned FASTA files are written to 02_mafft."
    )
    if not confirm_step(operation):
        print("Skipped MAFFT.")
        update_last_action(
            "MAFFT alignment",
            "skipped",
            "User skipped MAFFT alignment.",
            next_suggestion="Run MAFFT after FASTA QC/header cleaning.",
        )
        return

    mafft_command = get_configured_tool_command("mafft_command", "mafft")
    if not mafft_available():
        print(f"\nMAFFT executable was not found or not runnable: {mafft_command}")
        print("Install with:")
        print("conda install -c bioconda mafft -y")
        log_event("MAFFT run stopped because mafft was not found on PATH")
        update_last_action(
            "MAFFT alignment",
            "failed",
            "Tried to run MAFFT, but the mafft executable was not found.",
            notes=f"MAFFT command was not found or not runnable: {mafft_command}",
            next_suggestion="Install MAFFT, then rerun MAFFT alignment.",
        )
        return

    accurate_supported = mafft_adjustdirectionaccurately_supported()
    print(
        "\nMAFFT detected. --adjustdirectionaccurately support: "
        f"{'yes' if accurate_supported else 'not detected'}"
    )

    state = get_or_create_project_state()
    all_gene_inputs = collect_gene_fasta_inputs_from_state(
        state,
        ["cleaned_fasta", "original_fasta"],
        "MAFFT alignment",
    )
    # Protein-coding markers follow exactly one route:
    # nucleotide -> translation -> protein MAFFT -> codon back-translation.
    # Running ordinary nucleotide MAFFT first created a duplicate, scientifically
    # ambiguous artifact and could be selected by downstream code.
    gene_inputs = select_nucleotide_mafft_inputs(all_gene_inputs, state)
    print_step_banner("MAFFT alignment", banner_inputs_from_gene_fasta_inputs(all_gene_inputs), MAFFT_DIR, state)
    MAFFT_DIR.mkdir(parents=True, exist_ok=True)
    output_paths = make_gene_output_paths(gene_inputs, MAFFT_DIR, "_mafft.fasta")
    mafft_outputs: list[Path] = []
    mafft_notes: list[str] = []

    for gene_input, output_path in zip(gene_inputs, output_paths):
        print(f"\nGene: {gene_input.gene_name}")
        if not ask_yes_no("Run MAFFT for this gene?", default=True):
            print("Skipped this gene.")
            log_event(f"MAFFT skipped by user for gene={gene_input.gene_name}")
            mafft_notes.append(f"{gene_input.gene_name}: skipped by user")
            continue

        strategy_args = ask_mafft_strategy()
        adjust_direction = ask_mafft_adjust_direction(accurate_supported)
        if not confirm_overwrite(output_path):
            print("Skipped this gene before overwriting output.")
            log_event(f"MAFFT skipped because overwrite was declined for: {output_path}")
            mafft_notes.append(f"{gene_input.gene_name}: skipped because overwrite was declined for {output_path}")
            continue

        command = build_mafft_command(gene_input.input_path, strategy_args, adjust_direction, mafft_command)
        command_text = format_stdout_command(command, output_path)
        print("\nMAFFT command:")
        print(command_text)
        if not ask_yes_no("Execute this command?", default=False):
            print("Skipped MAFFT execution for this gene.")
            log_event(f"MAFFT execution declined for gene={gene_input.gene_name}: {command_text}")
            mafft_notes.append(f"{gene_input.gene_name}: command not executed: {command_text}")
            continue

        print("Running MAFFT...")
        log_event(f"MAFFT execution started for gene={gene_input.gene_name}: {command_text}")
        started_at = datetime.now().astimezone().isoformat(timespec="milliseconds")
        completed = subprocess.run(command, text=True, capture_output=True, check=False)
        ended_at = datetime.now().astimezone().isoformat(timespec="milliseconds")
        log_path = MAFFT_DIR / f"{output_path.stem}.log"
        normal_marker = (
            "TREEWEAVER_NORMAL_COMPLETION"
            if completed.returncode == 0 and bool(completed.stdout.strip())
            else "TREEWEAVER_INCOMPLETE"
        )
        write_text(
            log_path,
            "\n".join(
                [
                    f"command: {command_text}",
                    f"return code: {completed.returncode}",
                    "",
                    "stdout:",
                    completed.stdout,
                    "",
                    "stderr:",
                    completed.stderr,
                    "",
                    normal_marker,
                ]
            ),
        )
        if completed.returncode != 0:
            record_manifest_command(
                "MAFFT",
                command,
                started_at,
                ended_at,
                completed.returncode,
                [log_path],
                probe_tool_version(mafft_command),
            )
            print(f"MAFFT exited with return code {completed.returncode}. Log: {log_path}")
            log_event(f"MAFFT failed for gene={gene_input.gene_name}; return code={completed.returncode}")
            mafft_notes.append(f"{gene_input.gene_name}: MAFFT failed with return code {completed.returncode}; log={log_path}")
            continue

        write_text(output_path, completed.stdout)
        record_manifest_command(
            "MAFFT",
            command,
            started_at,
            ended_at,
            completed.returncode,
            [output_path, log_path],
            probe_tool_version(mafft_command),
        )
        assessment = assess_external_run(
            "MAFFT",
            completed.returncode,
            [output_path],
            [log_path],
            ["TREEWEAVER_NORMAL_COMPLETION"],
        )
        if not assessment.success:
            print(f"MAFFT output was rejected: {'; '.join(assessment.messages)}")
            mafft_notes.extend(f"{gene_input.gene_name}: {message}" for message in assessment.messages)
            continue
        stats = get_fasta_alignment_stats_from_file(output_path)
        mafft_outputs.extend([output_path, log_path])
        mafft_notes.append(
            f"{gene_input.gene_name}: strategy={' '.join(strategy_args)}; "
            f"direction={adjust_direction or 'none'}; alignment length={format_alignment_length(stats)}"
        )
        if adjust_direction:
            mafft_notes.append(f"{gene_input.gene_name}: direction adjustment used: {adjust_direction}")
        print("MAFFT output written.")
        print(f"- Output: {output_path}")
        print(f"- Taxa: {stats.taxon_count}")
        print(f"- Equal length: {stats.equal_length}")
        print(f"- Alignment length: {format_alignment_length(stats)}")
        update_project_gene_path_after_output(gene_input.gene_name, "mafft_fasta", output_path, "aligned")
        log_event(
            f"MAFFT finished for gene={gene_input.gene_name}; output={output_path}; "
            f"taxa={stats.taxon_count}; equal_length={stats.equal_length}; "
            f"length={format_alignment_length(stats)}"
        )
    refreshed_state = load_project_state() or state
    refreshed_state = ensure_codon_alignments_for_clipkit(refreshed_state)
    for gene in project_state_genes(refreshed_state):
        if gene.marker_type != "protein-coding":
            continue
        codon_path = state_value_to_path(gene.codon_aligned_fasta)
        if codon_path is not None and codon_path.is_file():
            mafft_outputs.append(codon_path)
            mafft_notes.append(
                f"{gene.gene_name}: translated, protein-aligned, and back-translated; "
                f"codon alignment={codon_path}"
            )
    missing_alignments: list[str] = []
    for gene in project_state_genes(refreshed_state):
        expected = (
            state_value_to_path(gene.codon_aligned_fasta)
            if gene.marker_type == "protein-coding"
            else state_value_to_path(gene.mafft_fasta)
        )
        if expected is None or not expected.is_file() or expected.stat().st_size == 0:
            missing_alignments.append(gene.gene_name)
    if ACTIVE_WORKFLOW_DEFAULTS is not None and missing_alignments:
        update_last_action(
            "MAFFT alignment",
            "failed",
            "The full-auto workflow did not produce every required alignment.",
            input_files=[gene_input.input_path for gene_input in all_gene_inputs],
            output_files=mafft_outputs,
            notes=["Missing valid alignment: " + ", ".join(missing_alignments), *mafft_notes],
            next_suggestion="Inspect the per-gene MAFFT logs, then resume this run.",
        )
        raise RuntimeError(
            "ARKHE-ALIGN-001: required gene alignments are incomplete: "
            + ", ".join(missing_alignments)
        )
    update_project_state_last_completed_step("mafft")
    update_last_action(
        "MAFFT alignment",
        "success" if mafft_outputs else "warning",
        "Ran or attempted MAFFT alignment for configured genes.",
        input_files=[gene_input.input_path for gene_input in all_gene_inputs],
        output_files=mafft_outputs,
        notes=mafft_notes or "No MAFFT outputs were generated.",
        next_suggestion="Run ClipKIT trimming after successful alignments.",
    )


def run_clipkit() -> None:
    """Interactively run ClipKIT for selected aligned FASTA files."""
    operation = (
        "Run ClipKIT on selected aligned FASTA files. "
        "Inputs will be read only; trimmed FASTA files are written to 03_clipkit."
    )
    if not confirm_step(operation):
        print("Skipped ClipKIT.")
        update_last_action(
            "ClipKIT trimming",
            "skipped",
            "User skipped ClipKIT trimming.",
            next_suggestion="Run ClipKIT after MAFFT alignment.",
        )
        return

    clipkit_command = get_configured_tool_command("trim_command", "clipkit")
    if not clipkit_available():
        print(f"\nClipKIT executable was not found or not runnable: {clipkit_command}")
        print("Install with:")
        print("conda install -c bioconda clipkit -y")
        log_event("ClipKIT run stopped because clipkit was not found on PATH")
        update_last_action(
            "ClipKIT trimming",
            "failed",
            "Tried to run ClipKIT, but the clipkit executable was not found.",
            notes=f"ClipKIT command was not found or not runnable: {clipkit_command}",
            next_suggestion="Install ClipKIT, then rerun trimming.",
        )
        return

    state = get_or_create_project_state()
    state = ensure_codon_alignments_for_clipkit(state)
    gene_inputs = collect_clipkit_inputs_from_state(state)
    print_step_banner("ClipKIT trimming", banner_inputs_from_gene_fasta_inputs(gene_inputs), CLIPKIT_DIR, state)
    CLIPKIT_DIR.mkdir(parents=True, exist_ok=True)
    output_paths = make_gene_output_paths(gene_inputs, CLIPKIT_DIR, "_trimmed.fasta")
    configured_genes = {gene.gene_name: gene for gene in project_state_genes(state)}
    summary_rows: list[dict[str, object]] = []
    clipkit_outputs: list[Path] = []
    clipkit_notes: list[str] = []

    for gene_input, output_path in zip(gene_inputs, output_paths):
        print(f"\nGene: {gene_input.gene_name}")
        if not ask_yes_no("Run ClipKIT for this aligned FASTA?", default=True):
            print("Skipped this gene.")
            log_event(f"ClipKIT skipped by user for gene={gene_input.gene_name}")
            clipkit_notes.append(f"{gene_input.gene_name}: skipped by user")
            continue

        mode, custom_args = ask_clipkit_mode()
        configured_gene = configured_genes[gene_input.gene_name]
        codon_aware = configured_gene.marker_type == "protein-coding"
        command_input_path = gene_input.input_path
        codon_validation: CodonAlignmentValidation | None = None
        codon_input_path: Path | None = None
        site_log_path = CLIPKIT_DIR / f"{output_path.stem}.clipkit.log"
        if codon_aware:
            if configured_gene.reading_frame is None or configured_gene.genetic_code is None:
                message = (
                    "reading_frame and genetic_code must both be explicitly configured "
                    "before protein-coding trimming"
                )
                print(f"Stopped: {message}.")
                clipkit_notes.append(f"{gene_input.gene_name}: {message}")
                continue
            try:
                codon_validation = validate_codon_alignment(
                    parse_fasta(gene_input.input_path),
                    configured_gene.reading_frame,
                    configured_gene.genetic_code,
                )
            except ValueError as error:
                print(f"Stopped: codon validation failed: {error}")
                clipkit_notes.append(f"{gene_input.gene_name}: codon validation failed: {error}")
                continue
            codon_input_path = CLIPKIT_DIR / f"{safe_filename_component(gene_input.gene_name)}_codon_input.fasta"
            if not confirm_overwrite(codon_input_path) or not confirm_overwrite(site_log_path):
                print("Skipped this gene before overwriting codon-processing files.")
                clipkit_notes.append(f"{gene_input.gene_name}: codon input/log overwrite declined")
                continue
            write_fasta(
                codon_validation.coding_records,
                [record.header for record in codon_validation.coding_records],
                codon_input_path,
            )
            command_input_path = codon_input_path
        if not confirm_overwrite(output_path):
            print("Skipped this gene before overwriting output.")
            log_event(f"ClipKIT skipped because overwrite was declined for: {output_path}")
            clipkit_notes.append(f"{gene_input.gene_name}: skipped because overwrite was declined for {output_path}")
            continue

        command = build_clipkit_command(
            command_input_path,
            output_path,
            mode,
            custom_args,
            clipkit_command,
            codon_aware=codon_aware,
        )
        command_text = format_command(command)
        print("\nClipKIT command:")
        print(command_text)
        if not ask_yes_no("Execute this command?", default=False):
            print("Skipped ClipKIT execution for this gene.")
            log_event(f"ClipKIT execution declined for gene={gene_input.gene_name}: {command_text}")
            clipkit_notes.append(f"{gene_input.gene_name}: command not executed: {command_text}")
            continue

        print("Running ClipKIT...")
        log_event(f"ClipKIT execution started for gene={gene_input.gene_name}: {command_text}")
        before_log_mtimes = {path: path.stat().st_mtime_ns for path in CLIPKIT_DIR.glob("*.log")}
        started_at = datetime.now().astimezone().isoformat(timespec="milliseconds")
        completed = subprocess.run(command, text=True, capture_output=True, check=False, cwd=CLIPKIT_DIR)
        ended_at = datetime.now().astimezone().isoformat(timespec="milliseconds")
        log_path = CLIPKIT_DIR / f"{output_path.stem}.runner.log"
        normal_marker = (
            "TREEWEAVER_NORMAL_COMPLETION"
            if completed.returncode == 0 and output_path.is_file() and output_path.stat().st_size > 0
            else "TREEWEAVER_INCOMPLETE"
        )
        write_text(
            log_path,
            "\n".join(
                [
                    f"command: {command_text}",
                    f"return code: {completed.returncode}",
                    "",
                    "stdout:",
                    completed.stdout,
                    "",
                    "stderr:",
                    completed.stderr,
                    "",
                    normal_marker,
                ]
            ),
        )
        manifest_outputs = [log_path]
        if output_path.is_file():
            manifest_outputs.append(output_path)
        record_manifest_command(
            "ClipKIT",
            command,
            started_at,
            ended_at,
            completed.returncode,
            manifest_outputs,
            probe_tool_version(clipkit_command),
        )
        if completed.returncode != 0:
            print(f"ClipKIT exited with return code {completed.returncode}. Log: {log_path}")
            log_event(f"ClipKIT failed for gene={gene_input.gene_name}; return code={completed.returncode}")
            clipkit_notes.append(f"{gene_input.gene_name}: ClipKIT failed with return code {completed.returncode}; log={log_path}")
            continue
        assessment = assess_external_run(
            "ClipKIT",
            completed.returncode,
            [output_path],
            [log_path],
            ["TREEWEAVER_NORMAL_COMPLETION"],
        )
        if not assessment.success:
            print(f"ClipKIT output was rejected: {'; '.join(assessment.messages)}")
            clipkit_notes.extend(f"{gene_input.gene_name}: {message}" for message in assessment.messages)
            continue

        if codon_aware:
            assert codon_validation is not None
            discovered_site_log = find_clipkit_site_log(
                CLIPKIT_DIR,
                before_log_mtimes,
                codon_validation.coding_length,
            )
            if discovered_site_log is None:
                message = "ClipKIT --codon completed but no valid per-site ClipKIT log was produced"
                print(f"{message}; output is not accepted as phase-guaranteed.")
                clipkit_notes.append(f"{gene_input.gene_name}: {message}")
                continue
            if discovered_site_log != site_log_path:
                shutil.copy2(discovered_site_log, site_log_path)
            try:
                actions = parse_clipkit_site_log(site_log_path, codon_validation.coding_length)
                coordinate_rows = make_codon_coordinate_rows(actions, codon_validation.source_offset)
                output_validation = validate_codon_alignment(
                    parse_fasta(output_path),
                    reading_frame=1,
                    genetic_code=codon_validation.genetic_code,
                )
                kept_columns = sum(1 for action in actions if action == "keep")
                if kept_columns != output_validation.coding_length:
                    raise ValueError(
                        "ClipKIT log kept-column count does not match trimmed alignment length."
                    )
            except ValueError as error:
                print(f"Codon-aware ClipKIT output was rejected: {error}")
                clipkit_notes.append(f"{gene_input.gene_name}: rejected codon-aware output: {error}")
                continue
            clipkit_outputs.extend([site_log_path, codon_input_path] if codon_input_path else [site_log_path])

        stats = get_fasta_alignment_stats_from_file(output_path)
        input_stats = get_fasta_alignment_stats_from_file(gene_input.input_path)
        clipkit_outputs.extend([output_path, log_path])
        clipkit_notes.append(
            f"{gene_input.gene_name}: mode={mode}; before length={format_alignment_length(input_stats)}; "
            f"after length={format_alignment_length(stats)}"
        )
        summary_rows.append(
            {
                "gene": gene_input.gene_name,
                "input_path": str(gene_input.input_path),
                "output_path": str(output_path),
                "mode": mode,
                "taxon_count": stats.taxon_count,
                "alignment_length": format_alignment_length(stats),
                "equal_length": stats.equal_length,
            }
        )
        print("ClipKIT output written.")
        print(f"- Output: {output_path}")
        print(f"- Taxa: {stats.taxon_count}")
        print(f"- Equal length: {stats.equal_length}")
        print(f"- Alignment length: {format_alignment_length(stats)}")
        fields: dict[str, object] = {
            "trimmed_fasta": output_path,
            "current_status": "trimmed",
        }
        if codon_aware:
            fields.update(
                {
                    "clipkit_log": site_log_path,
                    "codon_phase_guaranteed": True,
                }
            )
        update_project_gene_fields(gene_input.gene_name, fields, state=state)
        log_event(
            f"ClipKIT finished for gene={gene_input.gene_name}; output={output_path}; "
            f"taxa={stats.taxon_count}; equal_length={stats.equal_length}; "
            f"length={format_alignment_length(stats)}"
        )

    if summary_rows:
        if confirm_overwrite(CLIPKIT_SUMMARY_FILE):
            merged_summary_rows = merge_clipkit_summary_rows(
                read_tsv_rows(CLIPKIT_SUMMARY_FILE),
                summary_rows,
            )
            write_tsv(
                CLIPKIT_SUMMARY_FILE,
                merged_summary_rows,
                ["gene", "input_path", "output_path", "mode", "taxon_count", "alignment_length", "equal_length"],
            )
            print(f"\nClipKIT summary: {CLIPKIT_SUMMARY_FILE}")
            log_event(f"ClipKIT summary written: {CLIPKIT_SUMMARY_FILE}")
            clipkit_outputs.append(CLIPKIT_SUMMARY_FILE)
        else:
            print("\nClipKIT summary was not overwritten.")
            clipkit_notes.append("ClipKIT summary was not overwritten.")
    all_outputs_complete = clipkit_outputs_complete(output_paths)
    if all_outputs_complete:
        update_project_state_last_completed_step("clipkit")
    else:
        clipkit_notes.append(
            "ClipKIT is incomplete: at least one configured gene lacks a non-empty, equal-length trimmed alignment."
        )
    update_last_action(
        "ClipKIT trimming",
        "success" if all_outputs_complete else "warning",
        "Ran or attempted ClipKIT trimming for configured alignments.",
        input_files=[gene_input.input_path for gene_input in gene_inputs],
        output_files=clipkit_outputs,
        notes=clipkit_notes or "No ClipKIT outputs were generated.",
        next_suggestion="Record DAMBE saturation notes or process COI third codon positions if needed.",
    )
    if ACTIVE_WORKFLOW_DEFAULTS is not None and not all_outputs_complete:
        raise RuntimeError(
            "ARKHE-TRIM-001: full-auto trimming is incomplete; concatenation was not started"
        )


def record_dambe_saturation_notes() -> None:
    """Interactively record manually run DAMBE saturation-test results."""
    operation = (
        "Record user-entered DAMBE saturation-test results and write summary files. "
        "DAMBE will not be called or replaced by this script."
    )
    if not confirm_step(operation):
        print("Skipped DAMBE saturation-note recording.")
        update_last_action(
            "DAMBE saturation notes",
            "skipped",
            "User skipped DAMBE saturation-note recording.",
            next_suggestion="Record DAMBE notes after running saturation tests manually.",
        )
        return

    state = get_or_create_project_state()
    dambe_inputs = collect_gene_fasta_inputs_from_state(
        state,
        ["trimmed_fasta", "mafft_fasta", "cleaned_fasta", "original_fasta"],
        "DAMBE saturation notes",
    )
    print_step_banner(
        "Record DAMBE saturation-test notes",
        banner_inputs_from_gene_fasta_inputs(dambe_inputs),
        SATURATION_DIR,
        state,
    )
    records = collect_saturation_records(state)
    if not records:
        print("No DAMBE saturation records were entered.")
        update_last_action(
            "DAMBE saturation notes",
            "skipped",
            "No DAMBE saturation records were entered.",
            input_files=[gene_input.input_path for gene_input in dambe_inputs],
            next_suggestion="Rerun this step after recording DAMBE output values.",
        )
        return

    if not confirm_overwrite(SATURATION_NOTES_FILE) or not confirm_overwrite(SATURATION_SUMMARY_FILE):
        print("Saturation notes were not overwritten.")
        log_event("DAMBE saturation-note output skipped because overwrite was declined")
        update_last_action(
            "DAMBE saturation notes",
            "skipped",
            "Stopped before writing DAMBE saturation notes because overwrite was declined.",
            input_files=[gene_input.input_path for gene_input in dambe_inputs],
            output_files=[SATURATION_NOTES_FILE, SATURATION_SUMMARY_FILE],
            next_suggestion="Rerun DAMBE saturation notes and allow overwrite if appropriate.",
        )
        return

    notes_path, summary_path = write_saturation_outputs(records)
    print("\nDAMBE saturation notes written.")
    print(f"- TSV: {notes_path}")
    print(f"- Summary: {summary_path}")
    print("Reminder: final saturation conclusions are user decisions recorded from DAMBE.")
    log_event(f"DAMBE saturation notes written: notes={notes_path}; summary={summary_path}; records={len(records)}")
    update_project_state_last_completed_step("dambe_notes")
    update_last_action(
        "DAMBE saturation notes",
        "success",
        "Recorded user-entered DAMBE saturation-test results.",
        input_files=[gene_input.input_path for gene_input in dambe_inputs],
        output_files=[notes_path, summary_path],
        notes=[
            f"{record.gene_name}: Iss={record.part_i_iss}; Iss.c={record.part_i_iss_c}; "
            f"P={record.part_i_p}; conclusion={record.user_conclusion}"
            for record in records
        ],
        next_suggestion="Generate COI12 if full COI/COX1 was saturated, otherwise continue to concatenation.",
    )

    full_coi_saturated = any(
        gene_name_is_full_coi(record.gene_name) and record.user_conclusion == "saturated" for record in records
    )
    if full_coi_saturated:
        print("\nAt least one full COI/COX1 record was marked saturated.")
        print("Non-binding note: if full COI is saturated, you may consider generating COI12.")
        if ask_yes_no("Enter COI12 generation now?", default=False):
            process_coi_third_positions()
        else:
            print("COI12 generation was not started.")


def process_coi_third_positions() -> None:
    """Generate COI123/COI12/COI3 only from phase-guaranteed ClipKIT output."""
    operation = (
        "Generate COI123, COI12, and COI3 from codon-aware ClipKIT output. "
        "COI12 is generated only after explicit per-gene confirmation."
    )
    if not confirm_step(operation):
        print("Skipped COI codon processing.")
        update_last_action(
            "COI third codon position removal",
            "skipped",
            "User skipped COI third codon position removal.",
            next_suggestion="Run this step only if COI/COX1 third positions should be removed.",
        )
        return

    state = get_or_create_project_state()
    configured_genes = [gene for gene in project_state_genes(state) if gene_name_is_full_coi(gene.gene_name)]
    gene_inputs: list[GeneFastaInput] = []
    rejected_configuration: list[str] = []
    for gene in configured_genes:
        trimmed_path = state_value_to_path(gene.trimmed_fasta)
        site_log_path = state_value_to_path(gene.clipkit_log)
        if not gene.codon_phase_guaranteed:
            rejected_configuration.append(
                f"{gene.gene_name}: trimmed alignment is not marked as validated codon-aware ClipKIT output"
            )
            continue
        if gene.reading_frame is None or gene.genetic_code is None:
            rejected_configuration.append(
                f"{gene.gene_name}: reading_frame or genetic_code is missing"
            )
            continue
        if trimmed_path is None or not trimmed_path.is_file():
            rejected_configuration.append(f"{gene.gene_name}: codon-aware trimmed FASTA is missing")
            continue
        if site_log_path is None or not site_log_path.is_file():
            rejected_configuration.append(f"{gene.gene_name}: ClipKIT per-site log is missing")
            continue
        gene_inputs.append(GeneFastaInput(gene.gene_name, trimmed_path))
    for message in rejected_configuration:
        print(f"Stopped for {message}.")
    print_step_banner(
        "COI third codon position removal",
        banner_inputs_from_gene_fasta_inputs(gene_inputs),
        CODON_PROCESSING_DIR,
        state,
    )
    CODON_PROCESSING_DIR.mkdir(parents=True, exist_ok=True)
    report_rows: list[dict[str, object]] = []
    codon_notes: list[str] = list(rejected_configuration)
    configured_by_name = {gene.gene_name: gene for gene in configured_genes}

    for gene_input in gene_inputs:
        if not gene_name_is_coi(gene_input.gene_name):
            print(f"\nGene {gene_input.gene_name} does not contain COI or COX1; skipped.")
            continue

        print(f"\nGene: {gene_input.gene_name}")
        if not ask_yes_no("Generate COI12 by removing every third codon position?", default=False):
            print("Skipped this gene.")
            log_event(f"COI12 processing skipped by user for gene={gene_input.gene_name}")
            codon_notes.append(f"{gene_input.gene_name}: skipped by user")
            continue

        configured_gene = configured_by_name[gene_input.gene_name]
        assert configured_gene.genetic_code is not None
        assert configured_gene.reading_frame is not None
        site_log_path = state_value_to_path(configured_gene.clipkit_log)
        assert site_log_path is not None
        records = parse_fasta(gene_input.input_path)
        try:
            validation = validate_codon_alignment(records, reading_frame=1, genetic_code=configured_gene.genetic_code)
            actions = parse_clipkit_site_log(site_log_path)
            coordinate_rows = make_codon_coordinate_rows(actions, configured_gene.reading_frame - 1)
            kept_columns = sum(1 for action in actions if action == "keep")
            if kept_columns != validation.coding_length:
                raise ValueError("ClipKIT log kept-column count does not match COI123 length.")
            coi123_records, coi12_records, coi3_records = make_codon_partition_records(records, validation)
            if len(coi12_records[0].sequence) != len(coi123_records[0].sequence) * 2 // 3:
                raise ValueError("COI12 length is not exactly two-thirds of COI123.")
        except ValueError as error:
            print(f"Stopped: {error}")
            codon_notes.append(f"{gene_input.gene_name}: codon processing rejected: {error}")
            continue

        safe_gene = safe_filename_component(gene_input.gene_name)
        coi123_path = CODON_PROCESSING_DIR / f"{safe_gene}_COI123.fasta"
        coi12_path = CODON_PROCESSING_DIR / f"{safe_gene}_COI12.fasta"
        coi3_path = CODON_PROCESSING_DIR / f"{safe_gene}_COI3.fasta"
        coordinate_map_path = CODON_PROCESSING_DIR / f"{safe_gene}_codon_column_map.tsv"
        output_paths = [coi123_path, coi12_path, coi3_path, coordinate_map_path]
        if not all(confirm_overwrite(path) for path in output_paths):
            print("Skipped this gene before overwriting outputs.")
            codon_notes.append(f"{gene_input.gene_name}: output overwrite declined")
            continue

        write_fasta(coi123_records, [record.header for record in coi123_records], coi123_path)
        write_fasta(coi12_records, [record.header for record in coi12_records], coi12_path)
        write_fasta(coi3_records, [record.header for record in coi3_records], coi3_path)
        write_tsv(
            coordinate_map_path,
            coordinate_rows,
            [
                "source_alignment_column",
                "source_coding_column",
                "codon_index",
                "position_in_codon",
                "clipkit_action",
                "coi123_column",
                "coi12_column",
                "coi3_column",
            ],
        )
        stats = get_fasta_alignment_stats(coi123_records)
        new_stats = get_fasta_alignment_stats(coi12_records)
        report_rows.append(
            {
                "gene": gene_input.gene_name,
                "input_path": str(gene_input.input_path),
                "output_path": str(coi12_path),
                "coi123_path": str(coi123_path),
                "coi3_path": str(coi3_path),
                "coordinate_map_path": str(coordinate_map_path),
                "clipkit_log": str(site_log_path),
                "original_length": stats.alignment_length,
                "new_length": new_stats.alignment_length,
                "taxon_count": new_stats.taxon_count,
                "removed_codon_position": 3,
                "reading_frame": configured_gene.reading_frame,
                "genetic_code": configured_gene.genetic_code,
            }
        )
        print("COI123, COI12, COI3, and coordinate map written.")
        print(f"- COI123: {coi123_path}")
        print(f"- COI12: {coi12_path}")
        print(f"- COI3: {coi3_path}")
        print(f"- Coordinate map: {coordinate_map_path}")
        print(f"- Original length: {stats.alignment_length}")
        print(f"- New length: {new_stats.alignment_length}")
        print(f"- Taxa: {new_stats.taxon_count}")
        update_project_gene_fields(
            gene_input.gene_name,
            {
                "coi123_fasta": coi123_path,
                "coi12_fasta": coi12_path,
                "coi3_fasta": coi3_path,
                "codon_map_file": coordinate_map_path,
                "current_status": "codon_processed",
            },
            state=state,
        )
        log_event(
            f"COI12 processing finished for gene={gene_input.gene_name}; "
            f"output={coi12_path}; original_length={stats.alignment_length}; "
            f"new_length={new_stats.alignment_length}; taxa={new_stats.taxon_count}"
        )

    if report_rows:
        if confirm_overwrite(CODON_PROCESSING_REPORT_FILE):
            report_path = write_codon_processing_report(report_rows)
            print(f"\nCodon processing report: {report_path}")
            log_event(f"Codon processing report written: {report_path}")
        else:
            print("\nCodon processing report was not overwritten.")
    update_project_state_last_completed_step("coi12")
    processed_rows = [row for row in report_rows if str(row["output_path"]).endswith(".fasta")]
    update_last_action(
        "COI third codon position removal",
        "success" if processed_rows else "warning",
        "Generated or attempted COI12 files by removing every third codon position.",
        input_files=[gene_input.input_path for gene_input in gene_inputs],
        output_files=[
            path
            for row in processed_rows
            for path in (row["coi123_path"], row["output_path"], row["coi3_path"], row["coordinate_map_path"])
        ] + ([CODON_PROCESSING_REPORT_FILE] if report_rows else []),
        notes=[
            f"{row['gene']}: original length={row['original_length']}; new length={row['new_length']}; output={row['output_path']}"
            for row in report_rows
        ] + codon_notes or "No COI/COX1 genes were processed.",
        next_suggestion="Use COI12 for concatenation if appropriate.",
    )


def run_iqtree() -> None:
    """Interactively run IQ-TREE and archive the outputs."""
    operation = (
        "Run IQ-TREE on 06_concat/combined_multigene.fasta using the configured "
        "partition/model settings. Outputs are written to 07_iqtree."
    )
    if not confirm_step(operation):
        print("Skipped IQ-TREE.")
        update_last_action(
            "Run IQ-TREE",
            "skipped",
            "User skipped IQ-TREE ML analysis.",
            next_suggestion="Run IQ-TREE after concatenating gene matrices.",
        )
        return

    state = load_project_state()
    executable = find_iqtree_executable()
    if executable is None:
        configured_iqtree = get_configured_tool_command("iqtree_command", detect_default_iqtree_command())
        print(f"\nIQ-TREE executable was not found or not runnable: {configured_iqtree}")
        print("Also tried: iqtree3, iqtree2, iqtree")
        log_event("IQ-TREE run stopped because no iqtree executable was found on PATH")
        update_last_action(
            "Run IQ-TREE",
            "failed",
            "Tried to run IQ-TREE ML analysis.",
            notes=f"No IQ-TREE executable found or runnable. Configured: {configured_iqtree}; also tried iqtree3, iqtree2, iqtree.",
            next_suggestion="Install IQ-TREE, then rerun Run IQ-TREE.",
        )
        return

    alignment_path = Path(BASE_DIR) / "06_concat" / CONCAT_FASTA_FILE.name
    partition_path = Path(BASE_DIR) / "06_concat" / CONCAT_PARTITIONS_TXT_FILE.name
    print_step_banner(
        "IQ-TREE ML analysis",
        [
            ("combined matrix", alignment_path if alignment_path.is_file() else "not found; will prompt"),
            ("partition file", partition_path if partition_path.is_file() else "not found; will prompt"),
        ],
        IQTREE_DIR,
        state,
    )

    settings = collect_iqtree_run_settings(executable)
    record_manifest_analysis_settings(
        "iqtree",
        {
            "alignment_path": str(settings.alignment_path),
            "sequence_type": settings.sequence_type,
            "partition_path": str(settings.partition_path) if settings.partition_path else None,
            "model_args": settings.model_args,
            "bootstrap_args": settings.bootstrap_args,
            "prefix": settings.prefix,
            "threads": settings.threads,
            "redo": settings.redo,
            "preset_name": settings.preset_name,
            "extra_args": settings.extra_args,
            "random_seed": extract_command_random_seeds(build_iqtree_command(settings)) or None,
        },
    )
    command = build_iqtree_command(settings)
    command_text = format_command(command)
    print("\nIQ-TREE command:")
    print(command_text)

    if ask_yes_no("Dry-run only?", default=False):
        print("\nDry-run only; IQ-TREE was not run.")
        summary_path = write_iqtree_summary(settings, command, None, None, None)
        print(f"Summary: {summary_path}")
        log_event(f"IQ-TREE dry-run command generated: {command_text}")
        update_last_action(
            "Run IQ-TREE",
            "dry-run",
            "Printed the IQ-TREE command without running external software.",
            input_files=[settings.alignment_path, settings.partition_path],
            output_files=[summary_path],
            notes=[
                f"Command: {command_text}",
                f"Sequence type: -st {settings.sequence_type}",
                f"Preset: {settings.preset_name}",
                f"Model: {settings.model_description}",
                f"Bootstrap: {settings.bootstrap_type}, count={settings.bootstrap_count}, bnni={'yes' if settings.use_bnni else 'no'}",
                f"Threads: {settings.threads}",
                "No output tree was generated because this was a dry-run.",
            ],
            next_suggestion="If the command looks correct, rerun IQ-TREE and choose not to dry-run.",
        )
        return

    if not ask_yes_no("Execute this IQ-TREE command?", default=False):
        print("Skipped IQ-TREE execution.")
        log_event(f"IQ-TREE execution declined by user: {command_text}")
        update_last_action(
            "Run IQ-TREE",
            "skipped",
            "Built the IQ-TREE command but did not execute it.",
            input_files=[settings.alignment_path, settings.partition_path],
            notes=f"Command not executed: {command_text}",
            next_suggestion="Rerun IQ-TREE when ready to execute the command.",
        )
        return

    IQTREE_DIR.mkdir(parents=True, exist_ok=True)
    IQTREE_KEEP_DIR.mkdir(parents=True, exist_ok=True)
    IQTREE_INTERMEDIATE_DIR.mkdir(parents=True, exist_ok=True)
    print("\nRunning external command now...")
    log_event(f"IQ-TREE execution started: {command_text}")
    runner_log_path = IQTREE_DIR / f"{settings.prefix}.runner.log"
    started_at = datetime.now().astimezone().isoformat(timespec="milliseconds")
    returncode = run_command_streaming(command, IQTREE_DIR, runner_log_path)
    ended_at = datetime.now().astimezone().isoformat(timespec="milliseconds")
    iqtree_manifest_outputs = [
        path
        for path in [
            IQTREE_DIR / f"{settings.prefix}.treefile",
            IQTREE_DIR / f"{settings.prefix}.iqtree",
            IQTREE_DIR / f"{settings.prefix}.log",
            runner_log_path,
        ]
        if path.is_file()
    ]
    record_manifest_command(
        "IQ-TREE",
        command,
        started_at,
        ended_at,
        returncode,
        iqtree_manifest_outputs,
        probe_tool_version(settings.executable),
        stdout_path=runner_log_path,
        stderr_path=runner_log_path,
    )
    assessment = assess_iqtree_outputs(IQTREE_DIR, settings.prefix, returncode)
    archived = archive_iqtree_results(IQTREE_DIR, settings.prefix)
    summary_path = write_iqtree_summary(settings, command, returncode, assessment, archived)
    shutil.copy2(summary_path, IQTREE_KEEP_DIR / summary_path.name)

    if not assessment.success:
        print("\nIQ-TREE did not complete successfully.")
        for message in assessment.messages:
            print(f"- {message}")
        print(f"Summary: {summary_path}")
        log_event(f"IQ-TREE failed or incomplete: {'; '.join(assessment.messages)}")
        update_last_action(
            "Run IQ-TREE",
            "failed",
            "Tried to run IQ-TREE ML analysis.",
            input_files=[settings.alignment_path, settings.partition_path],
            output_files=[runner_log_path, summary_path, *archived.get("keep", [])],
            notes=[
                f"Command: {command_text}",
                f"Sequence type: -st {settings.sequence_type}",
                f"Preset: {settings.preset_name}",
                f"Model: {settings.model_description}",
                f"Bootstrap: {settings.bootstrap_type}, count={settings.bootstrap_count}, bnni={'yes' if settings.use_bnni else 'no'}",
                f"Threads: {settings.threads}",
                f"Return code: {returncode}",
                *assessment.messages,
            ],
            next_suggestion=f"Check {summary_path} and {runner_log_path}, then rerun IQ-TREE.",
        )
        return

    print("\nIQ-TREE run complete.")
    print(f"Archive directory: {IQTREE_KEEP_DIR}")
    print(f"Intermediate archive: {IQTREE_INTERMEDIATE_DIR}")
    print(f"Summary: {summary_path}")
    log_event(f"IQ-TREE execution finished successfully: summary={summary_path}")
    update_project_state_last_completed_step("iqtree")
    update_last_action(
        "Run IQ-TREE",
        "success",
        "Ran IQ-TREE ML analysis.",
        input_files=[settings.alignment_path, settings.partition_path],
        output_files=[IQTREE_DIR / f"{settings.prefix}.treefile", IQTREE_DIR / f"{settings.prefix}.iqtree", IQTREE_DIR / f"{settings.prefix}.log", summary_path],
        notes=[
            f"Command: {command_text}",
            f"Sequence type: -st {settings.sequence_type}",
            f"Preset: {settings.preset_name}",
            f"Model: {settings.model_description}",
            f"Bootstrap: {settings.bootstrap_type}, count={settings.bootstrap_count}, bnni={'yes' if settings.use_bnni else 'no'}",
            f"Threads: {settings.threads}",
        ],
        next_suggestion="Run MrBayes, then merge ML/BI support values.",
    )


def run_mrbayes() -> None:
    """Run MrBayes or print the exact command, then archive and summarize results."""
    operation = "Run MrBayes with the generated combined_multigene_for_BI.nex file."
    if not confirm_step(operation):
        print("Skipped MrBayes.")
        update_last_action(
            "Run MrBayes",
            "skipped",
            "User skipped MrBayes execution.",
            next_suggestion="Generate MrBayes NEXUS first, then Run MrBayes.",
        )
        return

    state = load_project_state()
    input_nexus = find_mrbayes_input_nexus()
    if input_nexus is None:
        print(f"\nRequired MrBayes input file not found: {MRBAYES_FULL_NEXUS_FILE}")
        print("Generate it first with menu option 9: Generate MrBayes NEXUS file.")
        input_nexus = prompt_existing_path(
            "MrBayes NEXUS input path",
            default_path=MRBAYES_FULL_NEXUS_FILE,
            expected_suffix=".nex",
            search_dirs=[CONCAT_DIR, MRBAYES_DIR, MRBAYES_KEEP_DIR],
        )

    run_dir = input_nexus.parent
    print_step_banner(
        "Run MrBayes",
        [("MrBayes NEXUS", input_nexus)],
        run_dir,
        state,
    )
    try:
        checked_result = prepare_mrbayes_checked_nexus(input_nexus)
    except (OSError, ValueError) as error:
        print(translate("\nMrBayes NEXUS safety check failed. Execution stopped."))
        print(str(error))
        print(translate("\nCommon causes:"))
        print(translate("- Taxon names with spaces, Chinese characters, parentheses, commas, colons, semicolons or hyphens"))
        print(translate("- Incomplete NEXUS data/matrix, CHARSET or MrBayes block"))
        print(translate("- CHARSET beyond nchar, overlapping partitions or incorrect mcmcp/mcmc/sump/sumt order"))
        print(translate("- Invalid burnin relative to ngen/samplefreq"))
        update_last_action(
            "Run MrBayes",
            "failed",
            "Stopped before running MrBayes because NEXUS safety checks failed.",
            input_files=[input_nexus],
            notes=str(error),
            next_suggestion=translate("Check taxon names, NEXUS blocks, charset, burnin and mcmcp/mcmc order before retrying."),
        )
        return

    checked_nexus = checked_result["checked_nexus"]
    mapping_path = checked_result["mapping"]
    run_dir = checked_nexus.parent
    mb_command = get_configured_tool_command("mrbayes_command", "mb")
    command = [*phase5_mrbayes_command_prefix(mb_command), checked_nexus.name]
    command_text = format_command(command)
    print("\nMrBayes checked NEXUS:")
    print(checked_nexus)
    print(f"Taxon mapping: {mapping_path}")
    warnings = checked_result.get("warnings", [])
    if isinstance(warnings, list) and warnings:
        print("Safety-check notes:")
        for warning in warnings:
            print(f"- {warning}")
    print("\nMrBayes command:")
    print(command_text)
    resource = (ACTIVE_WORKFLOW_DEFAULTS or {}).get("mrbayes_resource", {})
    if isinstance(resource, dict) and resource:
        print("MrBayes resource summary:")
        print(f"- Build: {resource.get('build')}")
        print(f"- nruns: {resource.get('nruns')}")
        print(f"- nchains: {resource.get('nchains')}")
        print(f"- Total chains: {resource.get('total_chains')}")
        print(f"- Effective processes: {resource.get('effective_processes')}")
        print(f"- MPI launcher: {resource.get('launcher') or 'not used'}")

    resource_path = str(resource.get("mrbayes_path") or "") if isinstance(resource, dict) else ""
    mb_executable = resource_path if resource_path and Path(resource_path).is_file() else find_mrbayes_executable()
    if mb_executable is None:
        print(f"\nMrBayes executable was not found or not runnable: {mb_command}")
        print("Run 'arkhe tools status' and configure a verified MrBayes build.")

    mode = ask_mrbayes_run_mode()
    if mode == "dry-run":
        print("\nDry-run only; MrBayes was not run.")
        print(command_text)
        log_event(f"MrBayes dry-run command generated: {command_text}")
        update_last_action(
            "Run MrBayes",
            "dry-run",
            "Printed the MrBayes command without running external software.",
            input_files=[input_nexus, checked_nexus],
            output_files=[checked_nexus, mapping_path],
            notes=[
                f"Command: {command_text}",
                "No output tree was generated because this was a dry-run.",
            ],
            next_suggestion="If the NEXUS file is ready, rerun MrBayes and choose run mode.",
        )
        return

    if mb_executable is None:
        print("\nCannot run MrBayes until 'mb' is available.")
        log_event("MrBayes run stopped because mb was not found on PATH")
        update_last_action(
            "Run MrBayes",
            "failed",
            "Tried to run MrBayes, but mb was not available.",
            input_files=[checked_nexus],
            output_files=[checked_nexus, mapping_path],
            notes=f"MrBayes executable was not found or not runnable: {mb_command}",
            next_suggestion="Install MrBayes, then rerun Run MrBayes.",
        )
        return

    if not ask_yes_no(f"Execute this command in {run_dir}?", default=False):
        print("Skipped MrBayes execution.")
        log_event(f"MrBayes execution declined by user: {command_text}")
        update_last_action(
            "Run MrBayes",
            "skipped",
            "Built the MrBayes command but did not execute it.",
            input_files=[checked_nexus],
            output_files=[checked_nexus, mapping_path],
            notes=f"Command not executed: {command_text}",
            next_suggestion="Rerun MrBayes when ready to execute the command.",
        )
        return

    print("\nRunning external command now...")
    log_event(f"MrBayes execution started: {command_text}")
    started_at = time.monotonic()
    manifest_started_at = datetime.now().astimezone().isoformat(timespec="milliseconds")
    log_path = run_dir / "log.txt"
    returncode = run_command_streaming(command, run_dir, log_path)
    elapsed_seconds = time.monotonic() - started_at
    manifest_ended_at = datetime.now().astimezone().isoformat(timespec="milliseconds")
    record_manifest_command(
        "MrBayes",
        command,
        manifest_started_at,
        manifest_ended_at,
        returncode,
        [path for path in run_dir.iterdir() if path.is_file()],
        probe_tool_version(mb_command, "-v"),
        stdout_path=log_path,
        stderr_path=log_path,
    )

    assessment = assess_mrbayes_outputs(run_dir, elapsed_seconds, returncode)
    keep_dir = MRBAYES_KEEP_DIR
    archived_paths = archive_mrbayes_results(run_dir, keep_dir, checked_nexus)
    parse_paths = [
        run_dir / "BI log.txt",
        run_dir / "BI_log.txt",
        log_path,
        *sorted(run_dir.glob("*.mcmc"), key=lambda path: path.name.lower()),
        *sorted(run_dir.glob("*.p"), key=lambda path: path.name.lower()),
    ]
    stats = parse_mrbayes_stats_files(parse_paths)
    convergence = assess_mcmc_convergence(stats)
    convergence_metrics = {
        "ASDSF": stats.asdsf,
        "average_PSRF": stats.average_psrf,
        "maximum_PSRF": stats.maximum_psrf,
        "minimum_ESS": stats.minimum_ess,
        "average_ESS": stats.average_ess,
    }
    update_run_status_section(
        "mcmc_convergence",
        convergence.state,
        {"metrics": convergence_metrics, "reasons": list(convergence.reasons)},
    )
    reliability_state = (
        "reliable"
        if assessment.success and convergence.state == "converged"
        else "unreliable"
        if not assessment.success or convergence.state == "not_converged"
        else "indeterminate"
    )
    update_run_status_section(
        "bi_assessment",
        reliability_state,
        {
            "reasons": [
                *assessment.messages,
                *convergence.reasons,
            ]
        },
    )
    summary_path = write_mrbayes_run_summary(checked_nexus, archived_paths, stats, MRBAYES_RUN_SUMMARY_FILE)
    shutil.copy2(summary_path, keep_dir / summary_path.name)

    print("\nMrBayes run finished." if assessment.success else "\nMrBayes did not complete successfully.")
    print(f"Return code: {returncode}")
    print(f"Elapsed seconds: {elapsed_seconds:.1f}")
    print(f"Archive directory: {keep_dir}")
    print(f"Summary: {summary_path}")
    if not assessment.success:
        for message in assessment.messages:
            print(f"- {message}")
        print(translate("\nTroubleshooting:"))
        print(translate("- Affected file: {}").format(checked_nexus))
        print(translate("- Check taxon mapping, NEXUS data/matrix, CHARSET ranges and overlap"))
        print(translate("- Check for mcmcp, mcmc, sump and sumt in the MrBayes block"))
        print(translate("- Check that burnin corresponds to 25% of samples (ngen / samplefreq)"))
    if archived_paths:
        print("Archived files:")
        for path in archived_paths:
            print(f"- {path}")
    else:
        print("No matching MrBayes result files were found to archive.")

    log_event(
        f"MrBayes execution finished with return code {returncode}; "
        f"summary={summary_path}; archived={len(archived_paths)} files"
    )
    error_lines = extract_error_lines(log_path, ["ERROR", "Instead found", "Expecting"])
    mrbayes_notes = [
        f"Command: {command_text}",
        f"Return code: {returncode}",
        f"Log: {log_path}",
        f"MCMC convergence: {convergence.state}",
        *convergence.reasons,
        *assessment.messages,
        *error_lines,
    ]
    update_last_action(
        "Run MrBayes",
        "success" if assessment.success else "failed",
        "Ran MrBayes on the generated NEXUS file.",
        input_files=[input_nexus, checked_nexus],
        output_files=archived_paths + [summary_path, mapping_path],
        notes=mrbayes_notes,
        next_suggestion=(
            "Merge ML/BI support values."
            if assessment.success and convergence.state == "converged"
            else "Review ASDSF, PSRF, ESS, and traces before support merging."
            if assessment.success
            else f"Check {log_path} and the NEXUS file, then rerun MrBayes."
        ),
    )
    if assessment.success:
        update_project_state_last_completed_step("mrbayes")


def merge_ml_bi_support_values() -> None:
    """Interactively merge ML bootstrap and BI posterior probabilities."""
    operation = (
        "Use the ML topology as the main tree, match BI nodes by taxon split, "
        "and write combined support outputs to 09_final_tree."
    )
    if not confirm_step(operation):
        print("Skipped ML/BI support merge.")
        update_last_action(
            "Merge ML/BI support values",
            "skipped",
            "User skipped ML/BI support merge.",
            next_suggestion="Run this after IQ-TREE and MrBayes both have tree outputs.",
        )
        return

    state = load_project_state()
    print_step_banner(
        "Merge ML/BI support values",
        [
            ("ML tree", DEFAULT_ML_TREE_FILE if DEFAULT_ML_TREE_FILE.is_file() else "will prompt"),
            ("BI consensus tree", DEFAULT_BI_CON_TREE_FILE if DEFAULT_BI_CON_TREE_FILE.is_file() else FALLBACK_BI_CON_TREE_FILE),
        ],
        FINAL_TREE_DIR,
        state,
    )
    ml_tree_path, bi_tree_path, outgroup_taxon = collect_support_merge_inputs()
    outgroup_text = ", ".join(outgroup_taxon)
    if outgroup_taxon:
        update_project_state_outgroup(outgroup_text)
    planned_outputs = [
        ML_BI_COMBINED_TREE_FILE,
        ML_BI_MATCHING_TABLE_FILE,
        ML_INDEPENDENT_TREE_FILE,
        BI_INDEPENDENT_TREE_FILE,
        SHARED_CLADES_TREE_FILE,
        ML_BI_TAXON_DIFFERENCE_FILE,
    ]
    if outgroup_taxon:
        planned_outputs.extend(
            [
                ML_BI_COMBINED_ROOTED_TREE_FILE,
                ML_INDEPENDENT_ROOTED_TREE_FILE,
                BI_INDEPENDENT_ROOTED_TREE_FILE,
                SHARED_CLADES_ROOTED_TREE_FILE,
            ]
        )
    for path in planned_outputs:
        if not confirm_overwrite(path):
            print("Skipped ML/BI support merge because an output file was not approved for overwrite.")
            log_event(f"ML/BI support merge stopped because overwrite was declined for: {path}")
            update_last_action(
                "Merge ML/BI support values",
                "skipped",
                "Stopped before writing ML/BI support merge outputs because overwrite was declined.",
                input_files=[ml_tree_path, bi_tree_path],
                output_files=planned_outputs,
                notes=f"Overwrite declined for: {path}",
                next_suggestion="Rerun support merge and allow overwrite if appropriate.",
            )
            return

    try:
        outputs = merge_ml_bi_support_files(ml_tree_path, bi_tree_path, FINAL_TREE_DIR, outgroup_taxon)
    except (RuntimeError, ValueError) as error:
        print(f"\nML/BI support merge failed: {error}")
        log_event(f"ML/BI support merge failed: {error}")
        update_run_status_section(
            "support_merge",
            "unreliable",
            {"reasons": [str(error)]},
        )
        update_last_action(
            "Merge ML/BI support values",
            "failed",
            "Tried to merge ML bootstrap and BI posterior support values.",
            input_files=[ml_tree_path, bi_tree_path],
            output_files=planned_outputs,
            notes=str(error),
            next_suggestion="Check ML/BI tree files and taxon names, then rerun support merge.",
        )
        return

    print("\nML/BI support merge complete.")
    if "combined_tree" in outputs:
        print(f"- Combined tree: {outputs['combined_tree']}")
    else:
        print("- ML and BI topologies differ; no combined topology was written.")
        print(f"- Preserved ML tree: {outputs['ml_tree']}")
        print(f"- Preserved BI tree: {outputs['bi_tree']}")
        print(f"- Shared-clades tree: {outputs['shared_clades_tree']}")
    print(f"- Matching table: {outputs['matching_table']}")
    if "rooted_tree" in outputs:
        print(f"- Rooted tree: {outputs['rooted_tree']}")
    if "ml_rooted_tree" in outputs:
        print(f"- Rooted ML tree: {outputs['ml_rooted_tree']}")
    if "bi_rooted_tree" in outputs:
        print(f"- Rooted BI tree: {outputs['bi_rooted_tree']}")
    print("No taxonomic conclusions were inferred.")
    log_event(
        f"ML/BI support merge complete: ml={ml_tree_path}; bi={bi_tree_path}; "
        f"outgroup={outgroup_text or 'none'}"
    )
    update_project_state_last_completed_step("support_merge")
    matching_rows = read_tsv_rows(outputs["matching_table"])
    unmatched_count = sum(1 for row in matching_rows if row.get("matched") == "no")
    reliability_reasons: list[str] = []
    if "combined_tree" not in outputs:
        reliability_reasons.append("ML and BI topologies differ; only shared clades are combined.")
    if unmatched_count:
        reliability_reasons.append(f"{unmatched_count} ML branches have BI support marked NA.")
    status = update_run_status_section(
        "support_merge",
        "warning" if reliability_reasons else "reliable",
        {"reasons": reliability_reasons},
    )
    reliability = status["analysis_reliability"]
    write_text(
        FINAL_TREE_DIR / "support_interpretation.txt",
        "Support merge: " + status["support_merge"]["state"] + "\n"
        + "MCMC convergence: " + status.get("mcmc_convergence", {}).get("state", "not_assessed") + "\n"
        + "Analysis reliability: " + reliability["state"] + "\n"
        + "".join(reason + "\n" for reason in reliability["reasons"]),
    )
    update_last_action(
        "Merge ML/BI support values",
        "success",
        "Merged ML bootstrap and BI posterior support values by taxon split.",
        input_files=[ml_tree_path, bi_tree_path],
        output_files=list(outputs.values()),
        notes=[
            f"Outgroup: {outgroup_text or 'none'}",
            f"Unmatched BI nodes: {unmatched_count}",
            f"Check matching table: {outputs['matching_table']}",
        ],
        next_suggestion="Generate final method summary and archive.",
    )

    if not ask_yes_no("Generate iTOL helper files?", default=False):
        return

    focus_taxa, outgroup_taxa = collect_itol_helper_inputs(outgroup_text)
    if not focus_taxa and not outgroup_taxa:
        print("No focus or outgroup taxa were entered; iTOL helper files were not generated.")
        update_last_action(
            "Merge ML/BI support values",
            "success",
            "Merged ML/BI support values; iTOL helper generation was skipped because no taxa were entered.",
            input_files=[ml_tree_path, bi_tree_path],
            output_files=list(outputs.values()),
            notes=f"Unmatched BI nodes: {unmatched_count}",
            next_suggestion="Generate final method summary and archive.",
        )
        return
    for path in [ITOL_LABELS_FILE, ITOL_COLORS_FILE]:
        if not confirm_overwrite(path):
            print("Skipped iTOL helper generation because an output file was not approved for overwrite.")
            log_event(f"iTOL helper generation stopped because overwrite was declined for: {path}")
            update_last_action(
                "Merge ML/BI support values",
                "success",
                "Merged ML/BI support values; iTOL helper generation was skipped before overwrite.",
                input_files=[ml_tree_path, bi_tree_path],
                output_files=list(outputs.values()),
                notes=[f"Overwrite declined for iTOL helper: {path}", f"Unmatched BI nodes: {unmatched_count}"],
                next_suggestion="Generate final method summary and archive.",
            )
            return
    itol_outputs = write_itol_helper_files(focus_taxa, outgroup_taxa, FINAL_TREE_DIR)
    print("\niTOL helper files written.")
    print(f"- Labels: {itol_outputs['itol_labels']}")
    print(f"- Colors: {itol_outputs['itol_colors']}")
    log_event(
        f"iTOL helper files written: focus={','.join(focus_taxa) or 'none'}; "
        f"outgroup={','.join(outgroup_taxa) or 'none'}"
    )
    update_last_action(
        "Merge ML/BI support values",
        "success",
        "Merged ML/BI support values and generated iTOL helper files.",
        input_files=[ml_tree_path, bi_tree_path],
        output_files=[*outputs.values(), *itol_outputs.values()],
        notes=[
            f"Unmatched BI nodes: {unmatched_count}",
            f"Focus taxa: {', '.join(focus_taxa) or 'none'}",
            f"Outgroup helper taxa: {', '.join(outgroup_taxa) or 'none'}",
        ],
        next_suggestion="Generate final method summary and archive.",
    )


def generate_method_summary() -> None:
    """Generate final method summaries, draft methods text, and final archive."""
    operation = (
        "Generate 09_final_tree/method_summary.txt, Chinese/English method drafts, "
        "and copy final project files into 09_final_tree/final_keep. "
        "Original files will not be deleted."
    )
    if not confirm_step(operation):
        print("Skipped final method summary and archive generation.")
        update_last_action(
            "Generate method summary",
            "skipped",
            "User skipped final method summary and archive generation.",
            next_suggestion="Run this step after final trees and support merges are ready.",
        )
        return

    state = load_project_state()
    print_step_banner(
        "Generate final method summary and archive",
        [
            ("combined matrix", CONCAT_FASTA_FILE),
            ("IQ-TREE summary", IQTREE_SUMMARY_FILE),
            ("MrBayes summary", MRBAYES_RUN_SUMMARY_FILE),
            ("combined support tree", ML_BI_COMBINED_TREE_FILE),
        ],
        FINAL_TREE_DIR,
        state,
    )
    planned_outputs = [
        METHOD_SUMMARY_FILE,
        METHODS_SUMMARY_MD_FILE,
        RUN_SUMMARY_JSON_FILE,
        METHODS_DRAFT_CN_FILE,
        METHODS_DRAFT_EN_FILE,
    ]
    for output_path in planned_outputs:
        if not confirm_overwrite(output_path):
            print("Stopped before writing final method outputs.")
            log_event(f"Final method output stopped because overwrite was declined for: {output_path}")
            update_last_action(
                "Generate method summary",
                "skipped",
                "Stopped before writing method outputs because overwrite was declined.",
                output_files=planned_outputs,
                notes=f"Overwrite declined for: {output_path}",
                next_suggestion="Rerun method summary and allow overwrite if appropriate.",
            )
            return

    outputs = write_final_method_outputs(BASE_DIR, FINAL_TREE_DIR)
    print("\nFinal method files written.")
    for label, path in outputs.items():
        print(f"- {label}: {path}")

    if not ask_yes_no("Create or update 09_final_tree/final_keep archive?", default=True):
        print("Final archive was not created.")
        log_event(f"Final method files written without archive: {outputs['summary']}")
        update_last_action(
            "Generate method summary",
            "success",
            "Generated method summary and method drafts without updating final_keep archive.",
            output_files=list(outputs.values()),
            notes="Final archive was not created.",
            next_suggestion="Review method_summary.txt and rerun archive generation if needed.",
        )
        return

    archive_result = archive_final_project_outputs(BASE_DIR, FINAL_KEEP_DIR)
    print(f"\nFinal archive directory: {archive_result.keep_dir}")
    print(f"Copied files: {len(archive_result.copied_paths)}")
    for path in archive_result.copied_paths:
        print(f"- {path}")
    if archive_result.missing_items:
        print("\nFiles not found and not copied:")
        for item in archive_result.missing_items:
            print(f"- {item}")
    print("Original files were not deleted.")
    log_event(
        f"Final method outputs and archive generated: summary={outputs['summary']}; "
        f"copied={len(archive_result.copied_paths)}; missing={len(archive_result.missing_items)}"
    )
    update_project_state_last_completed_step("final_summary")
    update_last_action(
        "Generate method summary",
        "success",
        "Generated method summary, method drafts, and final_keep archive.",
        output_files=[*outputs.values(), archive_result.keep_dir],
        notes=[
            f"Copied files: {len(archive_result.copied_paths)}",
            f"Missing files: {len(archive_result.missing_items)}",
            *archive_result.missing_items[:8],
        ],
        next_suggestion="Review final_keep and manually verify methods text before publication.",
    )


def show_menu() -> None:
    """Display the interactive main menu."""
    print_last_action()
    print("\nMain menu")
    print("1. Initialize project folders")
    print("2. FASTA QC and header cleaning")
    print("3. Taxon overlap check")
    print("4. Run MAFFT")
    print("5. Run ClipKIT")
    print("6. Record DAMBE saturation-test notes")
    print("7. Generate validated COI123 / COI12 / COI3 outputs")
    print("8. Concatenate gene matrices")
    print("9. Generate MrBayes NEXUS file")
    print("10. Run IQ-TREE")
    print("11. Run MrBayes")
    print("12. Merge ML/BI support values")
    print("13. Generate final method summary and archive")
    print("14. Exit")


def get_menu_actions() -> dict[str, Callable[[], None]]:
    """Map menu choices to pipeline functions."""
    return {
        "1": initialize_project_folders,
        "2": fasta_qc_and_header_cleaning,
        "3": taxon_overlap_check,
        "4": run_mafft,
        "5": run_clipkit,
        "6": record_dambe_saturation_notes,
        "7": process_coi_third_positions,
        "8": concatenate_gene_matrices,
        "9": generate_mrbayes_nexus_file,
        "10": run_iqtree,
        "11": run_mrbayes,
        "12": merge_ml_bi_support_values,
        "13": generate_method_summary,
    }


def get_menu_action_names() -> dict[str, str]:
    """Map menu choices to user-facing step names."""
    return {
        "1": "Initialize project folders",
        "2": "FASTA QC and header cleaning",
        "3": "Taxon overlap check",
        "4": "MAFFT alignment",
        "5": "ClipKIT trimming",
        "6": "DAMBE saturation notes",
        "7": "Validated COI codon partition generation",
        "8": "Concatenate gene matrices",
        "9": "Generate MrBayes NEXUS file",
        "10": "Run IQ-TREE",
        "11": "Run MrBayes",
        "12": "Merge ML/BI support values",
        "13": "Generate method summary",
    }


def parse_runtime_arguments(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse project/run location arguments; analysis settings remain interactive."""
    parser = argparse.ArgumentParser(
        prog="arkhe",
        description="ARKHE reproducible phylogenetic workflow",
    )
    parser.add_argument("--version", action="store_true", help="show ARKHE version information")
    parser.add_argument("--project-root", type=str)
    parser.add_argument("--input-dir", type=str)
    parser.add_argument("--run-id", type=str)
    parser.add_argument(
        "--project-name",
        type=str,
        help="project name to use when creating project.json",
    )
    parser.add_argument(
        "--resume",
        nargs="?",
        const="latest",
        metavar="RUN_ID",
        help="continue the latest run, or continue the specified historical run",
    )
    parser.add_argument(
        "--project-info",
        action="store_true",
        help="show the saved project configuration without creating a run",
    )
    parser.add_argument(
        "--list-runs",
        action="store_true",
        help="list saved runs without creating a run",
    )
    parser.add_argument(
        "--run-info",
        metavar="RUN_ID",
        help="show one historical run without resuming or modifying it",
    )
    parser.add_argument(
        "--audit-taxa",
        action="store_true",
        help="validate project taxa.tsv against the configured four-gene FASTA files",
    )
    parser.add_argument(
        "--preflight",
        action="store_true",
        help="check runtimes, tools, permissions, and configuration, then exit",
    )
    arguments = parser.parse_args(argv)
    if arguments.resume and arguments.run_id:
        parser.error("--run-id creates a new run and cannot be used with --resume")
    if arguments.resume and arguments.input_dir:
        parser.error("a resumed run must use the input directory saved in run_config.json")
    if arguments.project_info or arguments.list_runs or arguments.run_info:
        incompatible = [
            arguments.resume,
            arguments.run_id,
            arguments.input_dir,
            arguments.project_name,
            arguments.preflight,
            arguments.audit_taxa,
        ]
        if any(incompatible):
            parser.error(
                "project inspection options are read-only and cannot start or modify a run"
            )
    if arguments.audit_taxa:
        incompatible = [
            arguments.resume,
            arguments.run_id,
            arguments.input_dir,
            arguments.project_name,
            arguments.preflight,
        ]
        if any(incompatible):
            parser.error("--audit-taxa is a project-level action and cannot start or resume a run")
    return arguments


def resolve_saved_project_root(arguments: argparse.Namespace) -> Path:
    """Resolve an explicit project, otherwise use the launch directory."""
    if arguments.project_root:
        return resolve_context_path(arguments.project_root, Path.cwd())
    return Path.cwd().resolve()


def project_default_input_dir(
    project: project_storage.ProjectConfig,
    project_root: Path,
) -> Path:
    """Return the shared gene-input directory, or the project's input folder."""
    parents = {
        project_storage.project_value_to_path(gene.input_file, project_root).parent
        for gene in project.genes
        if gene.input_file
    }
    if len(parents) == 1:
        return next(iter(parents))
    return (project_root / "input").resolve()


def project_gene_taxon_files(
    project: project_storage.ProjectConfig,
    project_root: Path,
) -> list[taxa_metadata.GeneTaxonFile]:
    """Resolve exact project gene FASTA paths for metadata auditing."""
    return [
        taxa_metadata.GeneTaxonFile(
            gene.gene_name,
            project_storage.project_value_to_path(gene.input_file, project_root),
        )
        for gene in project.genes
    ]


def synchronize_project_taxa_cache(
    store: project_storage.ProjectStore,
    project: project_storage.ProjectConfig,
    metadata: taxa_metadata.TaxaMetadata,
) -> project_storage.ProjectConfig:
    """Cache taxa.tsv roles in project.json without making them authoritative."""
    if any(issue.severity == "error" for issue in metadata.definition_issues):
        return project
    if (
        project.focal_taxa == metadata.focal_taxa
        and project.biological_outgroups == metadata.biological_outgroups
    ):
        return project
    return store.update(
        focal_taxa=metadata.focal_taxa,
        biological_outgroups=metadata.biological_outgroups,
    )


def perform_project_taxa_audit(
    store: project_storage.ProjectStore,
    output_dir: Path,
    gene_files: list[taxa_metadata.GeneTaxonFile] | None = None,
) -> tuple[
    project_storage.ProjectConfig,
    taxa_metadata.TaxonAuditResult,
    taxa_metadata.TaxonAuditPaths,
    Path,
]:
    """Read taxa.tsv, audit four genes, synchronize the cache, and write reports."""
    project = store.load()
    report_dir = ProjectScope(store.project_root).require(
        output_dir,
        purpose="taxon audit output",
    )
    frozen = _phase5_frozen_analysis_taxa(store)
    if frozen is None:
        taxa_path = store.taxon_metadata_path(project)
        metadata = taxa_metadata.read_taxa_tsv(taxa_path)
        rooting_reference = project.rooting_reference_taxa
        selected_gene_files = gene_files or project_gene_taxon_files(
            project,
            store.project_root,
        )
    else:
        taxa_path = frozen.metadata_path
        metadata = frozen.metadata
        rooting_reference = frozen.rooting_reference
        if gene_files is not None:
            selected_gene_files = gene_files
        else:
            analysis = store.open_analysis(ACTIVE_RESOLVED_WORKFLOW.run_id)
            snapshot = analysis.dataset_snapshot
            if snapshot is None:
                raise project_storage.ProjectSchemaError(
                    "Analysis-first workflow is missing DatasetSnapshot"
                )
            materialized = SequenceRepository(
                store.project_root
            ).materialize_snapshot(
                snapshot,
                analysis.run_dir / "inputs",
            )
            selected_gene_files = [
                taxa_metadata.GeneTaxonFile(marker, path)
                for marker, path in materialized.marker_files.items()
            ]
    if frozen is None:
        result = taxa_metadata.audit_taxa_files(
            metadata,
            selected_gene_files,
            rooting_reference=rooting_reference,
        )
    else:
        result = taxa_metadata.audit_taxa_files(
            metadata,
            selected_gene_files,
            rooting_reference=rooting_reference,
            expected_gene_names=tuple(
                gene_file.gene_name for gene_file in selected_gene_files
            ),
        )
    if frozen is None:
        project = synchronize_project_taxa_cache(store, project, metadata)
    paths = taxa_metadata.write_taxon_audit_outputs(result, report_dir)
    return project, result, paths, taxa_path


def context_from_saved_run(
    project: project_storage.ProjectConfig,
    run: project_storage.ProjectRun,
) -> ProjectContext:
    """Adapt one persistent run record to the legacy path context."""
    if run.config is not None:
        input_dir = project_storage.project_value_to_path(
            run.config.input_dir,
            run.project_root,
        )
    else:
        input_dir = project_default_input_dir(project, run.project_root)
    context = ProjectContext.open_existing(
        project_root=run.project_root,
        input_dir=input_dir,
        run_id=run.run_id,
    )
    context.ensure_resume_directories()
    return context


def context_from_created_run(
    project: project_storage.ProjectConfig,
    run: project_storage.ProjectRun,
) -> ProjectContext:
    """Adapt a newly created persistent run without recreating its directory."""
    if run.config is not None:
        input_dir = project_storage.project_value_to_path(
            run.config.input_dir,
            run.project_root,
        )
    else:
        input_dir = project_default_input_dir(project, run.project_root)
    context = ProjectContext.create(
        project_root=run.project_root,
        input_dir=input_dir,
        run_id=run.run_id,
        anchor=SCRIPT_DIR,
    )
    if context.run_dir != run.run_dir.resolve():
        raise project_storage.ProjectError(
            f"Run path mismatch between project store and runtime: {run.run_dir}"
        )
    return context


def remember_project_safely(project_root: Path) -> None:
    """Remember a project locally without making registry failure fatal."""
    try:
        project_storage.ProjectRegistry().remember(project_root)
    except (OSError, project_storage.ProjectError) as error:
        print(f"Warning: could not remember recent project: {error}", file=sys.stderr)


def print_project_information(store: project_storage.ProjectStore) -> None:
    """Print a concise, read-only project summary."""
    project = store.load()
    summaries = store.list_runs()
    print("ARKHE project")
    print(f"Project format: {store.project_format_label}")
    print("Current application: ARKHE")
    print("Compatibility: normal")
    print(f"Name: {project.project_name}")
    print(f"Project ID: {project.project_id}")
    print(f"Root: {store.project_root}")
    print(f"Schema: {project.schema_version}")
    print(f"Taxon metadata: {project.taxon_metadata_file}")
    print(
        "Biological outgroups: "
        + (", ".join(project.biological_outgroups) if project.biological_outgroups else "none")
    )
    print(
        "Rooting reference: "
        + (", ".join(project.rooting_reference_taxa) if project.rooting_reference_taxa else "none")
    )
    print(f"Last run: {project.last_run_id or 'none'}")
    print(f"Saved runs: {len(summaries)}")
    print("Genes:")
    if project.genes:
        for gene in project.genes:
            print(f"- {gene.gene_name}: {gene.input_file} ({gene.marker_type})")
    else:
        print("- none")


def print_project_runs(store: project_storage.ProjectStore) -> None:
    """Print saved run state without opening or modifying a run."""
    summaries = store.list_runs()
    print(f"ARKHE runs: {store.project_root}")
    if not summaries:
        print("No saved runs.")
        return
    for summary in summaries:
        kind = "legacy" if summary.legacy else "managed"
        print(
            f"- {summary.run_id} | {summary.execution_state} | {kind} | "
            f"updated {summary.updated_at}"
        )


def print_run_information(store: project_storage.ProjectStore, run_id: str) -> None:
    """Print one immutable run snapshot and its current execution summary."""
    run = store.open_run(run_id)
    summary = next(
        (item for item in store.list_runs() if item.run_id == run.run_id),
        None,
    )
    print("ARKHE run")
    print(f"Run ID: {run.run_id}")
    print(f"Directory: {run.run_dir}")
    print(f"Type: {'legacy' if run.legacy else 'managed'}")
    if summary is not None:
        print(f"Created: {summary.created_at}")
        print(f"Updated: {summary.updated_at}")
        print(f"Execution state: {summary.execution_state}")
        print(f"Status file: {'yes' if summary.has_status else 'no'}")
        print(f"Manifest: {'yes' if summary.has_manifest else 'no'}")
    if run.config is not None:
        print(f"Input directory: {run.config.input_dir}")
        print(f"Project snapshot: {run.config.project_name}")
        print(f"Project fingerprint: {run.config.project_fingerprint}")


def handle_read_only_project_request(arguments: argparse.Namespace) -> bool:
    """Handle project inspection commands before any run is created."""
    if not (arguments.project_info or arguments.list_runs or arguments.run_info):
        return False
    root = resolve_saved_project_root(arguments)
    store = project_storage.ProjectStore(root)
    if arguments.project_info:
        print_project_information(store)
    if arguments.project_info and arguments.list_runs:
        print()
    if arguments.list_runs:
        print_project_runs(store)
    if arguments.run_info:
        if arguments.project_info or arguments.list_runs:
            print()
        print_run_information(store, arguments.run_info)
    return True


def handle_taxa_audit_request(arguments: argparse.Namespace) -> bool:
    """Run project-level taxon validation without creating an analysis run."""
    if not arguments.audit_taxa:
        return False
    root = resolve_saved_project_root(arguments)
    store = project_storage.ProjectStore(root)
    _project, result, paths, taxa_path = perform_project_taxa_audit(
        store,
        store.project_root / "reports",
    )
    print("ARKHE taxon metadata audit")
    print(f"Project: {store.project_root}")
    print(f"Metadata: {taxa_path}")
    print(f"Status: {'PASS' if result.passed else 'FAIL'}")
    print(f"Errors: {result.error_count}")
    print(f"Warnings: {result.warning_count}")
    print(f"Validation report: {paths.validation_report}")
    if not result.passed:
        raise SystemExit(2)
    return True


def prepare_project_context(
    argv: list[str] | None = None,
    arguments: argparse.Namespace | None = None,
) -> ProjectContext:
    """Create a managed run or explicitly reopen an existing managed run."""
    arguments = arguments or parse_runtime_arguments(argv)
    if arguments.resume:
        project_root = resolve_saved_project_root(arguments)
        store = project_storage.ProjectStore(project_root)
        project = store.load()
        run = (
            store.latest_run()
            if arguments.resume == "latest"
            else store.open_run(arguments.resume)
        )
        context = context_from_saved_run(project, run)
        if project.last_run_id != run.run_id:
            store.update(last_run_id=run.run_id)
        remember_project_safely(project_root)
        return activate_project_context(context)

    if arguments.project_root:
        project_root = resolve_context_path(arguments.project_root, Path.cwd())
        store = project_storage.ProjectStore(project_root)
        requested_input = (
            resolve_context_path(arguments.input_dir, project_root)
            if arguments.input_dir
            else None
        )
        project = store.ensure(
            project_name=arguments.project_name,
            input_dir=requested_input or "input",
        )
        input_dir = requested_input or project_default_input_dir(project, project_root)
    else:
        project_root = Path.cwd().resolve()
        input_dir = resolve_context_path(
            arguments.input_dir or "input",
            project_root,
        )
        store = project_storage.ProjectStore(project_root)
        store.ensure(project_name=arguments.project_name, input_dir=input_dir)

    run = store.create_run(run_id=arguments.run_id, input_dir=input_dir)
    context = context_from_created_run(store.load(), run)
    remember_project_safely(project_root)
    return activate_project_context(context)


def initialize_active_run_session() -> dict[str, str]:
    """Initialize logging and provenance for the already selected active run."""
    setup_logging()
    config = load_phylo_config(SCRIPT_DIR)
    config["raw_fasta_dir"] = str(ACTIVE_CONTEXT.input_dir)
    config["output_dir"] = str(ACTIVE_CONTEXT.project_root)
    resumed = ACTIVE_CONTEXT.session_mode == "resumed"
    if not resumed or not STATUS_JSON_FILE.is_file():
        write_run_status(make_run_status_document())
    if not resumed or not MANIFEST_FILE.is_file():
        initialize_manifest(config)
    print_header()
    log_event(f"Session timestamp: {datetime.now().isoformat(timespec='seconds')}")
    log_event(f"Session mode: {ACTIVE_CONTEXT.session_mode}")
    log_event(f"Run ID: {get_project_context().run_id}")
    log_event(f"Run directory: {get_project_context().run_dir}")
    return config


PROJECT_STEP_MENU_ENTRIES = (
    launcher_cli.MenuEntry("1", "Initialize run output directory"),
    launcher_cli.MenuEntry("2", "Check FASTA and clean headers"),
    launcher_cli.MenuEntry("3", "Check taxon overlap"),
    launcher_cli.MenuEntry("4", "Align sequences with MAFFT"),
    launcher_cli.MenuEntry("5", "Trim with ClipKIT"),
    launcher_cli.MenuEntry("8", "Concatenate the four-gene matrix"),
    launcher_cli.MenuEntry("9", "Create a MrBayes NEXUS file"),
    launcher_cli.MenuEntry("10", "Run IQ-TREE"),
    launcher_cli.MenuEntry("11", "Run MrBayes"),
    launcher_cli.MenuEntry("12", "Summarize ML/BI support"),
    launcher_cli.MenuEntry("13", "Generate methods summary and archive"),
)

OPTIONAL_ANALYSIS_MENU_ENTRIES = (
    launcher_cli.MenuEntry("6", "Record DAMBE saturation results"),
    launcher_cli.MenuEntry("7", "Generate COI123 / COI12 / COI3 files"),
)


def execute_pipeline_menu_action(choice: str) -> bool:
    """Run one existing analysis action with the legacy safety handling."""
    actions = get_menu_actions()
    action_names = get_menu_action_names()
    action = actions.get(choice)
    if action is None:
        return False

    log_event(f"Menu option selected: {choice}")
    try:
        action()
    except PathPromptCancelled:
        print("\nReturned to previous menu.")
        log_event(f"Returned to main menu while running option: {choice}")
        update_last_action(
            action_names.get(choice, "Unknown step"),
            "skipped",
            "User returned to the previous menu before completing the step.",
            notes="Path/input prompt was cancelled.",
            next_suggestion="Select the step again when ready.",
        )
    except KeyboardInterrupt:
        print("\nStep interrupted by user.")
        log_event(f"Step interrupted by user after selecting option: {choice}")
        update_last_action(
            action_names.get(choice, "Unknown step"),
            "skipped",
            "Step was interrupted by user.",
            notes="KeyboardInterrupt received.",
            next_suggestion="Select the step again when ready.",
        )
    except Exception as exc:
        trace_text = traceback.format_exc()
        LOG_DIR.mkdir(parents=True, exist_ok=True)
        trace_path = LOG_DIR / (
            "traceback_"
            + datetime.now().strftime("%Y%m%dT%H%M%S_%f")
            + f"_option_{safe_filename_component(choice)}.log"
        )
        write_text(trace_path, trace_text)
        print(f"Error: {exc}")
        logging.exception("Unhandled error while running option %s", choice)
        log_event(
            f"Error while running option {choice}: {exc}; full traceback={trace_path}"
        )
        update_last_action(
            action_names.get(choice, "Unknown step"),
            "failed",
            "Step failed with an unhandled error.",
            notes=[str(exc), f"Full traceback: {trace_path}"],
            next_suggestion=f"Check {LOG_FILE}, fix the issue, then rerun this step.",
        )
    return True


def run_interactive_menu() -> None:
    """Keep the legacy direct-run menu for explicit command-line launches."""

    while True:
        show_menu()
        choice = input("Select an option: ").strip()

        if choice == "14":
            print("Exiting ARKHE.")
            log_event("User exited pipeline")
            break

        if not execute_pipeline_menu_action(choice):
            print("Invalid option. Please select 1-14.")
            log_event(f"Invalid menu option entered: {choice}")


def resolve_launcher_project_path(path: str | Path) -> Path:
    """Resolve launcher paths relative to the directory where it was started."""
    return resolve_context_path(str(path), Path.cwd())


def default_new_project_parent() -> Path:
    """Use the launch directory as the default project root candidate."""
    explicit = os.environ.get("ARKHE_PROJECT_HOME", "").strip()
    if explicit:
        return Path(explicit).expanduser().resolve()
    return Path.cwd().resolve()


def latest_project_run_or_none(
    store: project_storage.ProjectStore,
) -> project_storage.ProjectRun | None:
    """Return the latest run for display, or none for a project without runs."""
    try:
        return store.latest_run()
    except project_storage.RunNotFoundError:
        return None


def open_launcher_project(
    path: str | Path,
    adapter: launcher_cli.ConsoleAdapter | None = None,
) -> project_storage.ProjectStore:
    """Open and remember a project without creating or resuming a run."""
    store = project_storage.ProjectStore(resolve_launcher_project_path(path))
    try:
        project = store.load()
    except project_storage.ProjectNotFoundError:
        if not store.has_recognizable_legacy_project():
            raise
        project = store.adopt_legacy()
        if adapter is not None:
            adapter.write(adapter.text("Registered a legacy project. Existing runs and results are unchanged."))
    registry = project_storage.ProjectRegistry()
    conflict_path: Path | None = None
    for recent in registry.recent_projects():
        if recent == store.project_root:
            continue
        try:
            recent_project = project_storage.ProjectStore(recent).load()
        except project_storage.ProjectError:
            continue
        if recent_project.project_id == project.project_id:
            conflict_path = recent
            break
    if conflict_path is not None:
        if adapter is None:
            raise project_storage.ProjectError(
                "Project ID is already registered at another path; open through the launcher to classify move or clone"
            )
        decision = adapter.project_identity_conflict(project.project_id, conflict_path, store.project_root)
        if decision == "cancel":
            raise project_storage.ProjectError("Project open cancelled because duplicate identity was unresolved")
        if decision == "clone":
            new_id = register_independent_project_clone(
                store.project_root,
                expected_original_project_id=project.project_id,
                source_path=conflict_path,
            )
            adapter.write(adapter.text("Registered this copy as a separate project: {}").format(new_id))
        else:
            registry.replace_moved_path(conflict_path, store.project_root)
    remember_project_safely(store.project_root)
    return store


def choose_launcher_project(
    adapter: launcher_cli.ConsoleAdapter,
    title: str,
) -> project_storage.ProjectStore | None:
    """Select a recent or explicitly entered project and validate it."""
    registry = project_storage.ProjectRegistry()
    selected = adapter.choose_project(
        launcher_cli.recent_project_choices(registry),
        title,
    )
    if selected is None:
        return None
    return open_launcher_project(selected, adapter)


def show_launcher_taxa_audit(
    store: project_storage.ProjectStore,
    adapter: launcher_cli.ConsoleAdapter,
) -> taxa_metadata.TaxonAuditResult:
    """Run the existing project taxon audit and show a compact result."""
    _project, result, paths, taxa_path = perform_project_taxa_audit(
        store,
        store.project_root / "reports",
    )
    adapter.write("\nTaxon metadata audit")
    adapter.write(f"Project: {store.project_root}")
    adapter.write(f"Metadata: {taxa_path}")
    adapter.write(f"Status: {'PASS' if result.passed else 'FAIL'}")
    adapter.write(f"Errors: {result.error_count}")
    adapter.write(f"Warnings: {result.warning_count}")
    adapter.write(f"Validation report: {paths.validation_report}")
    return result


def run_project_settings_menu(
    store: project_storage.ProjectStore,
    adapter: launcher_cli.ConsoleAdapter,
) -> bool:
    """Edit project-level fields while preserving every run snapshot."""
    changed = False
    while True:
        choice = adapter.project_settings_menu()
        project = store.load()
        if choice == "0":
            return changed
        if choice == "1":
            value = adapter.prompt(
                adapter.text("Project name [{}] (Enter to keep, 0 to cancel): ").format(project.project_name)
            )
            if value == "0":
                continue
            if value and value != project.project_name:
                store.update(project_name=value)
                adapter.write(adapter.text("Project name updated. Previous run_config.json files are unchanged."))
                changed = True
            continue
        if choice == "2":
            current_dir = project_default_input_dir(project, store.project_root)
            value = adapter.prompt(
                adapter.text("Sequence directory [{}] (Enter to keep, 0 to cancel): ").format(current_dir)
            )
            if not value or value == "0":
                continue
            candidate = resolve_context_path(
                strip_surrounding_quotes(value),
                store.project_root,
            )
            if not candidate.is_dir():
                adapter.write(adapter.text("Directory missing, no changes made: {}").format(candidate))
                continue
            genes = tuple(
                replace(
                    gene,
                    input_file=project_storage.path_to_project_value(
                        candidate / Path(gene.input_file).name,
                        store.project_root,
                    ),
                )
                for gene in project.genes
            )
            store.update(genes=genes)
            adapter.write(adapter.text("Four-gene paths updated. Previous run_config.json files are unchanged."))
            changed = True
            continue
        if choice == "3":
            metadata = taxa_metadata.read_taxa_tsv(store.taxon_metadata_path(project))
            outgroups = metadata.biological_outgroups
            adapter.write(
                "Biological outgroups: "
                + (", ".join(outgroups) if outgroups else "none")
            )
            current = ", ".join(project.rooting_reference_taxa) or "none"
            value = adapter.prompt(
                adapter.text("rooting_reference [{}] (comma-separated, none to clear, 0 to cancel): ").format(current)
            )
            if not value or value == "0":
                continue
            if value.lower() in {"none", "null", "clear"}:
                store.update(rooting_reference=None)
                adapter.write(adapter.text("Cleared rooting_reference."))
                changed = True
                continue
            taxon_ids = parse_taxon_list(value)
            if not taxon_ids:
                adapter.write(adapter.text("No taxon_id recognized. No change to rooting_reference."))
                continue
            if len(taxon_ids) != len(set(taxon_ids)):
                adapter.write(adapter.text("Duplicate taxon_id in rooting_reference. No changes made."))
                continue
            unavailable = [taxon_id for taxon_id in taxon_ids if taxon_id not in outgroups]
            if unavailable:
                adapter.write(
                    adapter.text("Not biological outgroups in taxa.tsv. No changes made: ")
                    + ", ".join(unavailable)
                )
                continue
            rooting_reference: str | tuple[str, ...] = (
                taxon_ids[0] if len(taxon_ids) == 1 else tuple(taxon_ids)
            )
            store.update(rooting_reference=rooting_reference)
            adapter.write(
                adapter.text("Updated rooting_reference. Partition models and previous runs are unchanged.")
            )
            changed = True
            continue
        if choice == "4":
            adapter.write(adapter.text("\nProject analysis defaults (read only)"))
            adapter.write(
                json.dumps(
                    display_settings(project.analysis_defaults, adapter.language),
                    indent=2,
                    ensure_ascii=False,
                    sort_keys=True,
                )
            )
            continue
        if choice == "5":
            adapter.write(f"taxa.tsv: {store.taxon_metadata_path(project)}")
            continue
        if choice == "6":
            if run_taxa_role_wizard(store, adapter):
                changed = True
            continue


def run_project_management_menu(
    store: project_storage.ProjectStore,
    adapter: launcher_cli.ConsoleAdapter,
) -> None:
    """Run project-level inspection, settings, and metadata audit tools."""
    while True:
        choice = adapter.project_management_menu()
        if choice == "0":
            return
        if choice == "1":
            print_project_information(store)
        elif choice == "2":
            print_project_runs(store)
        elif choice == "3":
            run_project_settings_menu(store, adapter)
        elif choice == "4":
            show_launcher_taxa_audit(store, adapter)


def show_project_status_and_results(
    store: project_storage.ProjectStore,
    current_run_id: str | None,
    adapter: launcher_cli.ConsoleAdapter,
) -> None:
    """Show dashboard and stable project/run result locations."""
    summary = launcher_cli.build_project_menu_summary(store, current_run_id, language=adapter.language)
    adapter.show_project_summary(summary)
    adapter.write(adapter.text("\nFile locations:"))
    adapter.write(adapter.text("Project directory: {}").format(store.project_root))
    adapter.write(adapter.text("Project report: {}").format(store.project_root / 'reports'))
    if summary.current_run_dir is None:
        adapter.write(adapter.text("Analysis has not started"))
    else:
        adapter.write(adapter.text("Analysis directory: {}").format(summary.current_run_dir))
        adapter.write(adapter.text("Status summary: {}").format(summary.current_run_dir / 'status_report.txt'))
        adapter.write(adapter.text("Reproducibility record: {}").format(summary.current_run_dir / 'manifest.json'))
        adapter.write(adapter.text("Workflow plan: {}").format(summary.current_run_dir / 'workflow_plan.json'))
        adapter.write(adapter.text("Results index: {}").format(summary.current_run_dir / 'artifact_index.md'))


def _workflow_tool_versions(run_dir: Path) -> dict[str, str]:
    """Read already-recorded tool versions without probing or installing tools."""
    manifest_path = run_dir / "manifest.json"
    if not manifest_path.is_file():
        return {}
    try:
        manifest = project_storage.read_json_object(manifest_path)
    except project_storage.ProjectError:
        return {}
    result: dict[str, str] = {}
    software = manifest.get("software_versions", {})
    if isinstance(software, dict):
        result.update({str(key).lower(): str(value) for key, value in software.items()})
    commands = manifest.get("commands", [])
    if isinstance(commands, list):
        for record in commands:
            if not isinstance(record, dict):
                continue
            name = str(record.get("software") or record.get("tool") or "").lower()
            version = str(record.get("software_version") or record.get("version") or "")
            if name and version:
                result[name] = version
    return result


def _workflow_runtime_flags(
    project: project_storage.ProjectConfig,
    run_dir: Path,
    run_config: project_storage.RunConfig | None = None,
) -> dict[str, object]:
    """Translate existing structured QC/config state into planner conditions."""
    flags: dict[str, object] = {}
    taxa_path = project_storage.project_value_to_path(
        project.taxon_metadata_file,
        run_dir.parents[1],
    )
    try:
        metadata = taxa_metadata.read_taxa_tsv(taxa_path)
    except taxa_metadata.TaxaError:
        flags["taxon_conflicts"] = True
    else:
        if metadata.definition_issues:
            flags["taxon_conflicts"] = True
            flags["conflicting_taxa"] = tuple(
                issue.taxon_id for issue in metadata.definition_issues if issue.taxon_id
            )
        if not metadata.taxa_for_role("ingroup"):
            flags["no_ingroup"] = True
    status_path = run_dir / "status.json"
    if status_path.is_file():
        try:
            status = project_storage.read_json_object(status_path)
        except project_storage.ProjectError:
            status = {}
        data_qc = status.get("data_qc", {})
        if isinstance(data_qc, dict) and str(data_qc.get("state") or "").lower() == "fatal":
            flags["qc_fatal"] = True
            issues = data_qc.get("issues", [])
            if isinstance(issues, list):
                flags["qc_fatal_taxa"] = tuple(
                    str(issue.get("taxon") or issue.get("header") or "")
                    for issue in issues
                    if isinstance(issue, dict) and (issue.get("taxon") or issue.get("header"))
                )
    effective_defaults = workflow_core.effective_analysis_defaults(
        project,
        run_config,
    )
    mrbayes = effective_defaults.get("mrbayes", {})
    if isinstance(mrbayes, dict):
        partition_models = mrbayes.get("partition_models", {})
        if not isinstance(partition_models, dict) or any(
            gene.gene_name not in partition_models for gene in project.genes
        ):
            flags["mrbayes_models_incomplete"] = True
    return flags


def _workflow_prior_execution_states(run_dir: Path) -> dict[str, str]:
    """Read legacy execution outcomes without treating file existence as success."""
    states = workflow_core.load_prior_workflow_states(run_dir)
    status_path = run_dir / "status.json"
    if not status_path.is_file():
        return states
    try:
        status = project_storage.read_json_object(status_path)
    except project_storage.ProjectError:
        return states
    execution = status.get("execution", {})
    steps = execution.get("steps", {}) if isinstance(execution, dict) else {}
    if not isinstance(steps, dict):
        return states
    reverse_names = {
        legacy_name: step_id
        for step_id, legacy_name in workflow_artifacts.LEGACY_STEP_NAMES.items()
    }
    aliases = {
        "succeeded": workflow_core.StepState.COMPLETED.value,
        "warning": workflow_core.StepState.COMPLETED_WITH_WARNINGS.value,
        "failed": workflow_core.StepState.FAILED.value,
        "interrupted": workflow_core.StepState.INTERRUPTED.value,
        "skipped": workflow_core.StepState.INTERRUPTED.value,
        "dry_run": workflow_core.StepState.INTERRUPTED.value,
        "running": workflow_core.StepState.RUNNING.value,
    }
    for legacy_name, record in steps.items():
        if not isinstance(record, dict) or legacy_name not in reverse_names:
            continue
        value = aliases.get(str(record.get("state") or "").lower())
        if value:
            states[reverse_names[legacy_name]] = value
    return states


def build_and_save_workflow_plan(
    store: project_storage.ProjectStore,
    selected_run: project_storage.ProjectRun,
) -> tuple[workflow_core.WorkflowPlan, workflow_artifacts.ArtifactRegistry]:
    """Discover provenance-backed files, plan the run, and persist its indexes."""
    project = store.load()
    registry = workflow_artifacts.discover_project_artifacts(
        store,
        selected_run.run_id,
        include_historical_runs=True,
    )
    planner = workflow_core.WorkflowPlanner(
        project=project,
        run_config=selected_run.config,
        registry=registry,
        tool_versions=_workflow_tool_versions(selected_run.run_dir),
        arkhe_version=ARKHE_SOFTWARE_VERSION,
        runtime_flags=_workflow_runtime_flags(
            project,
            selected_run.run_dir,
            selected_run.config,
        ),
        prior_states=_workflow_prior_execution_states(selected_run.run_dir),
    )
    plan = planner.plan()
    plan_path, status_path = workflow_core.write_workflow_outputs(
        plan,
        selected_run.run_dir,
    )
    lineage = tuple(
        dict.fromkeys(
            artifact_id
            for values in plan.selected_artifacts.values()
            for artifact_id in values
        )
    )
    input_hashes = {
        artifact_id: registry.get(artifact_id).output_hash
        for artifact_id in lineage
        if artifact_id in {item.artifact_id for item in registry.artifacts}
    }
    for path, artifact_type, description in (
        (plan_path, "workflow_plan", "Current structured recommended workflow plan"),
        (status_path, "workflow_status", "Current machine-readable workflow status"),
    ):
        registry.register_file(
            path,
            artifact_type,
            ArtifactClass.AUDIT,
            "workflow_planner",
            taxon_scope=TaxonScope.NOT_APPLICABLE,
            source_artifact_ids=lineage,
            input_hashes=input_hashes,
            parameters={"workflow_schema_version": plan.schema_version},
            software_name="ARKHE",
            software_version=ARKHE_SOFTWARE_VERSION,
            human_description=description,
        )
    registry.save()
    registry.write_indexes()
    return plan, registry


WORKFLOW_ACTIONS: dict[str, tuple[str, ...]] = {
    workflow_core.FASTA_QC: ("2",),
    workflow_core.TAXON_OVERLAP: ("3",),
    workflow_core.MAFFT: ("4",),
    workflow_core.CLIPKIT: ("5",),
    workflow_core.CONCATENATION: ("8",),
    workflow_core.IQTREE: ("10",),
    workflow_core.MRBAYES: ("9", "11"),
    workflow_core.ROOTING_COMPARISON: ("12",),
    workflow_core.FINAL_REPORT: ("13",),
}


def execute_recommended_workflow_step(
    plan: workflow_core.WorkflowPlan,
    store: project_storage.ProjectStore,
    adapter: launcher_cli.ConsoleAdapter,
) -> None:
    """Delegate one recommended scientific step to the compatible legacy runner."""
    global ACTIVE_WORKFLOW_DEFAULTS, ACTIVE_WORKFLOW_ARTIFACT_PATHS
    step_id = plan.recommended_next_step
    if step_id is None:
        adapter.write(adapter.text("No recommended step is ready to run."))
        return
    if step_id == workflow_core.INPUT_VALIDATION:
        reasons = [reason for reason in plan.blocking_reasons if reason.step_id == step_id]
        if reasons:
            adapter.write(adapter.text("Resolve these input validation issues first:"))
            for reason in reasons:
                adapter.write(f"- {reason.reason} {reason.resolution}")
        else:
            adapter.write(adapter.text("Input files registered. Rebuild the plan to continue with FASTA QC."))
        return
    actions = WORKFLOW_ACTIONS.get(step_id)
    if not actions:
        adapter.write(
            adapter.text("{} is a planning step. Use the guided step menu to run its legacy handler.").format(workflow_core.STEP_LABELS[step_id])
        )
        return
    project = store.load()
    ACTIVE_WORKFLOW_ARTIFACT_PATHS = {
        str(plan.artifact_details[artifact_id]["artifact_type"]):
        workflow_artifacts.resolve_artifact_path(
            str(plan.artifact_details[artifact_id]["path"]),
            store.project_root,
        )
        for artifact_id in plan.selected_artifacts.get(step_id, ())
        if artifact_id in plan.artifact_details
    }
    existing_state = load_project_state() or normalize_project_state({})
    existing_genes = {
        gene.gene_name: gene for gene in project_state_genes(existing_state)
    }
    details = tuple(plan.artifact_details.values())

    def artifact_path(gene_name: str, artifact_types: tuple[str, ...]) -> str:
        candidates = [
            detail
            for detail in details
            if detail.get("gene") == gene_name
            and detail.get("artifact_type") in artifact_types
            and detail.get("status") == "valid"
        ]
        candidates.sort(
            key=lambda detail: (
                detail.get("run_id") == plan.run_id,
                artifact_types.index(str(detail.get("artifact_type"))),
                str(detail.get("path")),
            ),
            reverse=True,
        )
        if not candidates:
            return ""
        value = str(candidates[0]["path"])
        return str(workflow_artifacts.resolve_artifact_path(value, store.project_root))

    genes: list[ProjectGene] = []
    for gene_config in project.genes:
        previous = existing_genes.get(gene_config.gene_name)
        original = artifact_path(gene_config.gene_name, ("raw_fasta", "external_fasta"))
        if not original:
            original = str(
                project_storage.project_value_to_path(
                    gene_config.input_file,
                    store.project_root,
                )
            )
        cleaned = artifact_path(gene_config.gene_name, ("clean_fasta",))
        aligned = artifact_path(gene_config.gene_name, ("aligned_fasta",))
        codon_aligned = artifact_path(gene_config.gene_name, ("codon_alignment",))
        trimmed = artifact_path(gene_config.gene_name, ("trimmed_alignment",))
        status = "trimmed" if trimmed else "aligned" if aligned or codon_aligned else "cleaned" if cleaned else "raw"
        genes.append(
            ProjectGene(
                gene_name=gene_config.gene_name,
                marker_type=gene_config.marker_type,
                original_fasta=original,
                cleaned_fasta=cleaned,
                mafft_fasta=aligned,
                codon_aligned_fasta=codon_aligned,
                trimmed_fasta=trimmed,
                reading_frame=1 if codon_aligned else previous.reading_frame if previous else None,
                genetic_code=previous.genetic_code if previous else None,
                codon_phase_guaranteed=bool(codon_aligned) or (previous.codon_phase_guaranteed if previous else False),
                current_status=status,
            )
        )
    write_project_state(make_project_state_from_genes(genes, previous_state=existing_state))
    ACTIVE_WORKFLOW_DEFAULTS = workflow_core.effective_analysis_defaults(
        project,
        store.open_run(plan.run_id).config,
    )
    try:
        for action_key in actions:
            execute_pipeline_menu_action(action_key)
    finally:
        ACTIVE_WORKFLOW_DEFAULTS = None
        ACTIVE_WORKFLOW_ARTIFACT_PATHS = {}


def execute_confirmed_workflow_plan(
    initial_plan: workflow_core.WorkflowPlan,
    store: project_storage.ProjectStore,
    selected_run: project_storage.ProjectRun,
    adapter: launcher_cli.ConsoleAdapter,
) -> workflow_core.WorkflowPlan:
    """Continue a confirmed plan until completion, a blocker, or no progress."""
    current = initial_plan
    for _iteration in range(len(current.steps)):
        step_id = current.recommended_next_step
        if step_id is None:
            break
        before = (
            step_id,
            current.state_of(step_id).value,
            tuple(current.selected_artifacts.get(step_id, ())),
        )
        execute_recommended_workflow_step(current, store, adapter)
        updated, _registry = build_and_save_workflow_plan(store, selected_run)
        if workflow_core.attempted_step_requires_stop(updated, step_id):
            current = updated
            adapter.write(
                adapter.text("Workflow stopped at {} with status {}. No automatic retry or overwrite.").format(workflow_core.STEP_LABELS.get(step_id, step_id), updated.state_of(step_id).value)
            )
            break
        if updated.recommended_next_step is None:
            current = updated
            break
        after_step = updated.recommended_next_step
        after = (
            after_step,
            updated.state_of(after_step).value,
            tuple(updated.selected_artifacts.get(after_step, ())),
        )
        current = updated
        if after == before:
            adapter.write(
                adapter.text("No new valid artifact from {}. Workflow stopped. Check the step status and logs.").format(workflow_core.STEP_LABELS.get(after_step, after_step))
            )
            break
    return current


def show_project_taxa_table(
    store: project_storage.ProjectStore,
    adapter: launcher_cli.ConsoleAdapter,
) -> None:
    """Show stable IDs and user-controlled biological roles."""
    metadata = taxa_metadata.read_taxa_tsv(store.taxon_metadata_path())
    adapter.write(adapter.local(
        "\nProject taxa.tsv (FASTA/NEXUS/trees use taxon_id)",
        "\n项目 taxa.tsv（FASTA/NEXUS/树使用 taxon_id）",
    ))
    adapter.write("taxon_id | display_name | role | focal | notes")
    for record in metadata.records:
        adapter.write(
            f"{record.taxon_id} | {record.display_name} | {record.role} | "
            f"{record.focal} | {record.notes}"
        )


def run_taxa_role_wizard(
    store: project_storage.ProjectStore,
    adapter: launcher_cli.ConsoleAdapter,
) -> bool:
    """Let ordinary users configure biological roles without editing TSV."""
    metadata_path = store.taxon_metadata_path()
    metadata = taxa_metadata.read_taxa_tsv(metadata_path)
    assignment = adapter.taxa_role_assignment(metadata.records)
    if assignment is None:
        adapter.write(adapter.local(
            "Taxon roles were not changed; continue later from project settings.",
            "样本角色尚未修改；之后可从“修改项目设置”继续。",
        ))
        return False
    outgroups, focals = assignment
    if len(outgroups) >= len(metadata.records):
        adapter.write(adapter.local(
            "Not every taxon can be an outgroup; taxon roles were not changed.",
            "不能将所有样本都设为 outgroup；样本角色未修改。",
        ))
        return False
    updated_records = tuple(
        replace(
            record,
            role="outgroup" if record.taxon_id in outgroups else "ingroup",
            focal="yes" if record.taxon_id in focals else "no",
        )
        for record in metadata.records
    )
    taxa_metadata.write_taxa_tsv(metadata_path, updated_records)
    project = store.load()
    rooting_reference = project.rooting_reference
    if any(
        taxon_id not in outgroups for taxon_id in project.rooting_reference_taxa
    ):
        rooting_reference = None
    store.update(
        focal_taxa=tuple(record.taxon_id for record in updated_records if record.focal == "yes"),
        biological_outgroups=tuple(
            record.taxon_id for record in updated_records if record.role == "outgroup"
        ),
        rooting_reference=rooting_reference,
    )
    adapter.write(adapter.local(
        "Taxon roles were saved; taxa.tsv does not need manual editing.",
        "样本角色已保存；不需要手动编辑 taxa.tsv。",
    ))
    return True


def prepare_accession_candidates(
    adapter: launcher_cli.ConsoleAdapter,
    requests: tuple[AccessionRequest, ...],
    fetched: FetchResult,
    *,
    target_clade: str = "",
) -> tuple[AccessionCandidate, ...] | None:
    """Assess downloaded records and resolve cross-gene IDs without writing files."""
    candidates = assess_accessions(
        requests,
        fetched.records,
        failures=fetched.failures,
        target_clade=target_clade,
    )
    organism_designs: dict[str, set[str]] = {}
    organism_genes: dict[str, set[str]] = {}
    organism_labels: dict[str, str] = {}
    for candidate in candidates:
        if candidate.status.value != "CONFIRMED" or not candidate.gene:
            continue
        organism_key = candidate.organism.strip().casefold()
        if not organism_key:
            continue
        automatic_id = "_".join(
            value
            for value in (
                re.sub(r"[^A-Za-z0-9]+", "_", candidate.organism).strip("_"),
                re.sub(r"[^A-Za-z0-9]+", "_", candidate.accession_version).strip("_"),
            )
            if value
        )
        organism_designs.setdefault(organism_key, set()).add(
            candidate.request.taxon_id or automatic_id
        )
        organism_genes.setdefault(organism_key, set()).add(candidate.gene)
        organism_labels[organism_key] = candidate.organism
    mismatched_keys = tuple(
        key
        for key in sorted(organism_designs)
        if len(organism_genes.get(key, ())) > 1 and len(organism_designs[key]) > 1
    )
    if mismatched_keys and os.environ.get("ARKHE_LEGACY_UI", "").strip() != "1":
        for organism_key in mismatched_keys:
            group = tuple(
                candidate
                for candidate in candidates
                if candidate.status.value == "CONFIRMED"
                and candidate.organism.strip().casefold() == organism_key
            )
            suggested_id = re.sub(
                r"[^A-Za-z0-9]+", "_", organism_labels[organism_key]
            ).strip("_")
            if not suggested_id or not suggested_id[0].isalpha():
                suggested_id = "Taxon_" + (suggested_id or "unknown")
            decision = adapter.cross_gene_taxon_decision(
                organism_labels[organism_key],
                (candidate.gene for candidate in group),
                (candidate.accession_version for candidate in group),
                suggested_id,
            )
            if decision is None:
                adapter.write(adapter.text("Accession import cancelled. No formal FASTA created."))
                return None
            if decision:
                candidates = tuple(
                    replace(
                        candidate,
                        request=replace(candidate.request, taxon_id=decision),
                    )
                    if candidate in group else candidate
                    for candidate in candidates
                )
    elif mismatched_keys:
        adapter.write(
            adapter.text("Genes for the same species have different taxon_id values. Supply a shared taxon_id to concatenate them: ")
            + ", ".join(organism_labels[key] for key in mismatched_keys)
        )
    return tuple(candidates)


def confirm_accession_import_review(
    adapter: launcher_cli.ConsoleAdapter,
    candidates: tuple[AccessionCandidate, ...],
    *,
    audit_retained: bool = False,
) -> bool:
    """Require at least one confirmed candidate and explicit import approval."""
    adapter.show_accession_candidates(candidates)
    if not any(candidate.status.value == "CONFIRMED" for candidate in candidates):
        suffix = adapter.text(". Review files retained.") if audit_retained else adapter.local(".", "。")
        adapter.write(adapter.text("No confirmed target features. No formal FASTA created") + suffix)
        return False
    if not adapter.yes_no(
        adapter.text("Write CONFIRMED candidates to the project inputs?"),
        default=True,
    ):
        suffix = adapter.text(". Review files retained.") if audit_retained else adapter.local(".", "。")
        adapter.write(adapter.text("No formal FASTA created") + suffix)
        return False
    return True


def import_optional_local_focal_sequences(
    store: project_storage.ProjectStore,
    adapter: launcher_cli.ConsoleAdapter,
    *,
    ask_confirmation: bool = True,
) -> dict[str, Path]:
    """Import optional local focal FASTA without leaving the input workflow on error."""
    while True:
        focal_values = adapter.local_focal_input(
            ask_confirmation=ask_confirmation,
        )
        if not focal_values:
            return {}
        try:
            outputs = add_local_focal_sequences(store, focal_values)
        except InputStandardizationError as error:
            adapter.write(adapter.text("Local focal sequence import failed: {}").format(error))
            adapter.write(adapter.text("Downloaded accessions and the current project are preserved. Staying in this project."))
            if adapter.yes_no(adapter.text("Select local focal sequences again?"), default=True):
                continue
            return {}
        adapter.write(adapter.text("Added local focal sequences:"))
        for gene, path in outputs.items():
            adapter.write(f"- {gene}: {path}")
        return outputs


def run_project_input_flow(
    store: project_storage.ProjectStore,
    adapter: launcher_cli.ConsoleAdapter,
    source_kind: str | None = None,
    accession_method: str | None = None,
    local_mapping: Mapping[str, str | Path] | None = None,
    accession_payload: tuple[str, tuple[AccessionRequest, ...]] | None = None,
    ncbi_email: str | None = None,
    prefetched_records: FetchResult | None = None,
    prepared_candidates: tuple[AccessionCandidate, ...] | None = None,
    accession_write_confirmed: bool = False,
    non_interactive: bool = False,
) -> bool:
    """Collect and standardize one explicitly selected input source."""
    selected_source = source_kind
    if selected_source not in {"accession", "local_fasta", "local_focal"}:
        source_choice = adapter.input_source_menu(include_local_focal=True)
        if source_choice == "0":
            adapter.write(adapter.text("Import cancelled. Project unchanged."))
            return False
        selected_source = (
            "local_focal"
            if source_choice == "5"
            else "local_fasta"
            if source_choice == "4"
            else "accession"
        )
        accession_method = source_choice if source_choice in {"1", "2", "3"} else None
    if selected_source == "local_focal":
        outputs = import_optional_local_focal_sequences(
            store,
            adapter,
            ask_confirmation=False,
        )
        if not outputs:
            adapter.write(adapter.text("No local focal sequences added. Project unchanged."))
            return False
        if os.environ.get("ARKHE_LEGACY_UI", "").strip() != "1":
            run_taxa_role_wizard(store, adapter)
        show_project_taxa_table(store, adapter)
        return True
    if selected_source == "local_fasta":
        mapping = dict(local_mapping) if local_mapping is not None else adapter.local_fasta_mapping()
        if mapping is None:
            adapter.write(adapter.text("Local FASTA input cancelled."))
            return False
        resolved_mapping = {
            gene: resolve_launcher_project_path(path) for gene, path in mapping.items()
        }
        result = standardize_local_fastas(store, resolved_mapping)
        adapter.write(adapter.text("\nLocal FASTA files copied and standardized. Originals unchanged."))
        for gene in result.genes:
            adapter.write(
                f"- {gene.gene}: {gene.raw_fasta} | SHA-256 {gene.source_sha256}"
            )
        if result.missing_genes:
            adapter.write(adapter.text("Missing genes: ") + ", ".join(result.missing_genes))
        for warning in result.cross_gene_warnings:
            adapter.write(adapter.text("Cross-gene warning: {}").format(warning))
        if os.environ.get("ARKHE_LEGACY_UI", "").strip() != "1":
            run_taxa_role_wizard(store, adapter)
        show_project_taxa_table(store, adapter)
        if any(
            record.role == "unassigned"
            for record in taxa_metadata.read_taxa_tsv(store.taxon_metadata_path()).records
        ):
            adapter.write(adapter.text("Next: assign sample roles in project settings."))
        return True

    if accession_payload is None:
        method = accession_method or adapter.accession_input_method_menu()
        accession_payload = collect_accession_payload(adapter, method)
    if accession_payload is None:
        return False
    original_text, requests = accession_payload
    target_clade = store.load().target_clade
    email = ncbi_email or resolve_ncbi_contact_email(adapter)
    if email is None:
        return False
    fetched = prefetched_records or fetch_genbank_records(
        (request.accession for request in requests), email=email
    )
    scope = ProjectScope(store.project_root)
    accessions_dir = scope.require(
        "input/accessions",
        purpose="accession archive directory",
    )
    raw_archives: list[tuple[Path, Path, str]] = []
    for record in fetched.records:
        if not record.raw_genbank:
            continue
        safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", record.accession_version)
        payload = record.raw_genbank.rstrip() + "\n"
        digest = hashlib.sha256(payload.encode("utf-8")).hexdigest()[:12]
        archive = scope.require(
            accessions_dir / "records" / f"{safe_name}.{digest}.gb",
            purpose="versioned GenBank archive",
        )
        current = scope.require(
            accessions_dir / f"{safe_name}.gb",
            purpose="GenBank archive",
        )
        raw_archives.append((archive, current, payload))
    accessions_dir.mkdir(parents=True, exist_ok=True)
    for archive, current, payload in raw_archives:
        archive.parent.mkdir(parents=True, exist_ok=True)
        if not archive.exists():
            archive.write_text(payload, encoding="utf-8")
        current.write_text(payload, encoding="utf-8")
    candidates = prepared_candidates
    if candidates is None:
        candidates = prepare_accession_candidates(
            adapter,
            requests,
            fetched,
            target_clade=target_clade,
        )
    if candidates is None:
        return False
    paths = write_accession_audit(store.project_root, original_text, candidates)
    adapter.write(f"{adapter.text('accession_audit')} {paths['lookup']}")
    if not accession_write_confirmed and not confirm_accession_import_review(
        adapter,
        candidates,
        audit_retained=True,
    ):
        return False
    approved = tuple(
        candidate.extraction_id
        for candidate in candidates
        if candidate.status.value == "CONFIRMED"
    )
    outputs = confirm_accession_candidates(store, candidates, approved)
    if not outputs:
        adapter.write(adapter.text("accession_none"))
        return False
    adapter.write(adapter.text("accession_fasta"))
    for gene, path in outputs.items():
        adapter.write(f"- {gene}: {path}")
    if not non_interactive:
        import_optional_local_focal_sequences(store, adapter)
    if (
        not non_interactive
        and os.environ.get("ARKHE_LEGACY_UI", "").strip() != "1"
    ):
        run_taxa_role_wizard(store, adapter)
    if non_interactive:
        metadata = taxa_metadata.read_taxa_tsv(store.taxon_metadata_path())
        outgroups = tuple(
            record.taxon_id
            for record in metadata.records
            if record.role == "outgroup"
        )
        focals = tuple(
            record.taxon_id
            for record in metadata.records
            if record.focal == "yes"
        )
        project = store.load()
        store.update(
            biological_outgroups=outgroups,
            focal_taxa=focals,
            rooting_reference=(
                outgroups[0]
                if len(outgroups) == 1
                else project.rooting_reference
            ),
        )
    show_project_taxa_table(store, adapter)
    if any(
        record.role == "unassigned"
        for record in taxa_metadata.read_taxa_tsv(store.taxon_metadata_path()).records
    ):
        adapter.write(adapter.text("assign_roles"))
    return True


def resolve_ncbi_contact_email(
    adapter: launcher_cli.ConsoleAdapter,
) -> str | None:
    """Resolve or collect a valid NCBI contact email without project writes."""
    environment_email = (
        os.environ.get("ARKHE_NCBI_EMAIL", "").strip()
        or os.environ.get("NCBI_EMAIL", "").strip()
    )
    if environment_email and not user_configuration.valid_email(environment_email):
        adapter.write(adapter.text("Invalid NCBI email in the environment. Enter it again."))
        environment_email = ""
    try:
        saved_email = user_configuration.configured_ncbi_email()
    except user_configuration.ConfigurationError as error:
        raise project_storage.ProjectError(
            adapter.text("Could not read ARKHE user configuration: {}").format(error)
        ) from error
    email = environment_email or saved_email
    if not email:
        while True:
            email = adapter.prompt(adapter.text("NCBI Entrez contact email (saved for future use, 0 to return): "))
            if email == "0":
                return None
            if user_configuration.valid_email(email):
                user_configuration.save_ncbi_email(email)
                adapter.write(adapter.text("Contact email saved in ARKHE user configuration."))
                break
            adapter.write(adapter.text("Invalid email. Try again."))
    return email


def collect_accession_payload(
    adapter: launcher_cli.ConsoleAdapter,
    method: str,
) -> tuple[str, tuple[AccessionRequest, ...]] | None:
    """Collect and validate accession input without creating project files."""
    if method == "0":
        return None
    if method == "1":
        original_text = adapter.pasted_accessions()
        if not original_text:
            return None
        return original_text, parse_accession_text(original_text)
    label = (
        adapter.text("Excel/CSV path")
        if method == "3"
        else adapter.text("Accession file path (txt/tsv/csv/xlsx)")
    )
    value = adapter.prompt(adapter.text("{} (0 to cancel): ").format(label))
    if not value or value == "0":
        return None
    path = resolve_launcher_project_path(value)
    requests = read_accession_file(path)
    original_text = (
        "\n".join(request.accession for request in requests)
        if path.suffix.casefold() == ".xlsx"
        else path.read_text(encoding="utf-8-sig")
    )
    return original_text, requests


def _phase5_runtime_defaults(
    workflow: ResolvedWorkflow,
    store: project_storage.ProjectStore,
) -> dict[str, object]:
    """Translate one resolved task into the legacy wrappers without prompting."""
    project = store.load()
    parameters = dict(workflow.resolved_parameters)
    mafft = dict(parameters.get("mafft", {}))
    mafft_names = {
        "AUTO": "auto",
        "G_INS_I": "ginsi",
        "L_INS_I": "linsi",
        "E_INS_I": "einsi",
    }
    iqtree = dict(parameters.get("iqtree", {}))
    mrbayes = dict(parameters.get("mrbayes", {}))
    mrbayes_resource = dict(parameters.get("mrbayes_resource", {}))
    project_mrbayes = dict(project.analysis_defaults.get("mrbayes", {}))
    partition_models = project_mrbayes.get("partition_models", {})
    if not isinstance(partition_models, dict):
        partition_models = {}
    seed = int(parameters.get("random_seed", 1))
    resource = dict(parameters.get("resource", {}))
    iqtree_executable = find_iqtree_executable()
    single_core_iqtree = bool(
        iqtree_executable
        and iqtree_is_single_core(iqtree_executable)
    )
    runtime_threads = "1" if single_core_iqtree else "AUTO"
    resource["requested_arguments"] = list(resource.get("arguments", ()))
    resource["runtime_threads"] = int(runtime_threads) if runtime_threads.isdigit() else runtime_threads
    resource["runtime_build"] = (
        "single-core" if single_core_iqtree else "parallel-or-unknown"
    )
    if single_core_iqtree:
        resource["runtime_adjustment"] = (
            "Detected an IQ-TREE single-core build; used -T 1 and omitted "
            "-ntmax because the executable rejects automatic/multicore settings"
        )
    sh_alrt = iqtree.get("sh_alrt")
    extra_args = ["--seed", str(seed)]
    if sh_alrt is not None:
        extra_args.extend(("--alrt", str(int(sh_alrt))))
    if (
        not single_core_iqtree
        and resource.get("max_threads") is not None
    ):
        extra_args.extend(("-ntmax", str(int(resource["max_threads"]))))
    return {
        "mafft": {
            "preset": mafft_names.get(str(mafft.get("preset_id", "AUTO")), "auto"),
            "adjustdirection": False,
            "extra_args": [],
        },
        "clipkit": {"mode": "kpic-gappy", "extra_args": []},
        "concatenation": {"mode": "allow-missing"},
        "iqtree": {
            "sequence_type": "DNA",
            "partitioned": True,
            "model": str(iqtree.get("model", "MFP+MERGE")),
            "bootstrap_flag": "-B",
            "bootstrap_replicates": int(iqtree.get("ufboot", 1000)),
            "sh_alrt_replicates": sh_alrt,
            "bnni": bool(iqtree.get("bnni", False)),
            "redo": False,
            "prefix": "ML_multigene_standardBS",
            "extra_args": extra_args,
        },
        "mrbayes": {
            "ngen": int(mrbayes.get("ngen", 100_000)),
            "samplefreq": int(mrbayes.get("samplefreq", 100)),
            "diagnfreq": int(mrbayes.get("diagnfreq", 1_000)),
            "nchains": int(mrbayes.get("nchains", 4)),
            "nruns": int(mrbayes.get("nruns", 2)),
            "burnin_fraction": float(mrbayes.get("burninfrac", 0.25)),
            "partition_models": dict(partition_models),
        },
        "execution": {
            "safe_mode": True,
            "threads": runtime_threads,
            "iqtree_resource": resource,
            "random_seed": seed,
        },
        "mrbayes_resource": mrbayes_resource,
        "coi": dict(parameters.get("coi", {})),
    }


def _phase5_install_project_state(
    workflow: ResolvedWorkflow,
    store: project_storage.ProjectStore,
    *,
    reset_from_raw: bool = False,
) -> None:
    """Create the run-local legacy state from project inputs without scanning elsewhere."""
    project = store.load()
    existing = load_project_state() or normalize_project_state({})
    previous_by_gene = (
        {}
        if reset_from_raw
        else {gene.gene_name: gene for gene in project_state_genes(existing)}
    )
    coi = dict(workflow.resolved_parameters.get("coi", {}))
    if workflow.workflow_semantics_version == 2:
        analysis = store.open_analysis(workflow.run_id)
        snapshot = analysis.dataset_snapshot
        if snapshot is None:
            raise project_storage.ProjectSchemaError(
                "Analysis-first workflow is missing DatasetSnapshot"
            )
        repository = SequenceRepository(store.project_root)
        materialized = repository.materialize_snapshot(
            snapshot,
            analysis.run_dir / "inputs",
        )
        genes: list[ProjectGene] = []
        for marker, path in sorted(
            materialized.marker_files.items(),
            key=lambda item: item[0].casefold(),
        ):
            is_coi = marker.strip().upper() in {"COI", "COX1"}
            gene_name = (
                "COI"
                if (
                    workflow.source.analysis_target
                    is AnalysisTarget.COI_BARCODE
                    and is_coi
                )
                else marker
            )
            previous = previous_by_gene.get(gene_name)
            genes.append(
                replace(
                    previous,
                    original_fasta=str(path),
                    cleaned_fasta="",
                    mafft_fasta="",
                    trimmed_fasta="",
                    codon_aligned_fasta="",
                    reading_frame=(
                        int(coi.get("reading_frame", 1))
                        if is_coi
                        else previous.reading_frame
                    ),
                    genetic_code=(
                        coi.get("genetic_code")
                        if is_coi
                        else previous.genetic_code
                    ),
                    codon_phase_guaranteed=False,
                )
                if previous is not None
                else ProjectGene(
                    gene_name=gene_name,
                    marker_type="protein-coding" if is_coi else "rDNA",
                    original_fasta=str(path),
                    reading_frame=(
                        int(coi.get("reading_frame", 1))
                        if is_coi
                        else None
                    ),
                    genetic_code=(
                        coi.get("genetic_code")
                        if is_coi
                        else None
                    ),
                    codon_phase_guaranteed=False,
                )
            )
        write_project_state(
            make_project_state_from_genes(genes, previous_state=existing)
        )
        return
    selected_gene_names = set(workflow.source.genes)
    genes: list[ProjectGene] = []
    for gene in project.genes:
        if gene.gene_name not in selected_gene_names:
            continue
        previous = previous_by_gene.get(gene.gene_name)
        original = project_storage.project_value_to_path(gene.input_file, store.project_root)
        reusable_codon = (
            ACTIVE_WORKFLOW_ARTIFACT_PATHS.get("codon_alignment")
            if gene.marker_type == "protein-coding"
            else None
        )
        genes.append(
            replace(
                previous,
                original_fasta=str(original),
                codon_aligned_fasta=(str(reusable_codon) if reusable_codon is not None else previous.codon_aligned_fasta),
                reading_frame=(1 if reusable_codon is not None else previous.reading_frame),
                codon_phase_guaranteed=(True if reusable_codon is not None else previous.codon_phase_guaranteed),
            )
            if previous is not None
            else ProjectGene(
                gene_name=gene.gene_name,
                marker_type=gene.marker_type,
                original_fasta=str(original),
                codon_aligned_fasta=(str(reusable_codon) if reusable_codon is not None else ""),
                reading_frame=(1 if reusable_codon is not None else int(coi.get("reading_frame", 1)) if gene.gene_name == "COI" else None),
                genetic_code=(coi.get("genetic_code") if gene.gene_name == "COI" else None),
                codon_phase_guaranteed=reusable_codon is not None,
            )
        )
    write_project_state(make_project_state_from_genes(genes, previous_state=existing))


def _phase5_last_action_outcome(step: str) -> StepOutcome:
    summary = last_action_summary or {}
    status = str(summary.get("status") or "failed").lower()
    message = str(summary.get("action") or summary.get("step_name") or step)
    notes = tuple(str(item) for item in summary.get("notes", []) if str(item))
    if status == "success":
        return StepOutcome.completed(message)
    if status == "warning":
        return StepOutcome(ExecutionState.COMPLETED_WITH_WARNINGS, message, notes)
    return StepOutcome.failed(message, *notes)


def _phase5_prepare_mrbayes_models(
    workflow: ResolvedWorkflow,
) -> StepOutcome:
    """Run ModelFinder constrained to MrBayes models when no explicit map exists."""
    global ACTIVE_WORKFLOW_DEFAULTS
    defaults = ACTIVE_WORKFLOW_DEFAULTS or {}
    mrbayes = dict(defaults.get("mrbayes", {}))
    matrix_path = ACTIVE_WORKFLOW_ARTIFACT_PATHS.get("concatenated_matrix", CONCAT_FASTA_FILE)
    partition_path = ACTIVE_WORKFLOW_ARTIFACT_PATHS.get("partition_file", CONCAT_PARTITIONS_TXT_FILE)
    partitions = parse_partitions_if_available(partition_path)
    if not partitions:
        return StepOutcome.failed("MrBayes model preparation requires a valid partition file")
    existing = mrbayes.get("partition_models", {})
    if isinstance(existing, dict) and all(
        str(existing.get(partition.gene_name) or "").strip() for partition in partitions
    ):
        return StepOutcome.completed("Reused explicit per-partition MrBayes model mapping")
    executable = find_iqtree_executable()
    if executable is None:
        return StepOutcome.failed(
            "MrBayes partition models are missing and IQ-TREE ModelFinder is unavailable"
        )
    model_dir = MRBAYES_DIR / "model_preparation"
    prefix = model_dir / "mrbayes_gene_models"
    command = list(
        mrbayes_model_selection_command(
            partition_path,
            alignment_file=matrix_path,
            threads=(
                int(dict(defaults.get("execution", {})).get("threads", "AUTO"))
                if str(
                    dict(defaults.get("execution", {})).get("threads", "AUTO")
                ).isdigit()
                else "AUTO"
            ),
            max_threads=(
                int(dict(defaults.get("execution", {})).get("iqtree_resource", {}).get("max_threads"))
                if (
                    dict(defaults.get("execution", {})).get("threads", "AUTO") == "AUTO"
                    and dict(defaults.get("execution", {})).get("iqtree_resource", {}).get("max_threads") is not None
                )
                else None
            ),
            seed=int(dict(defaults.get("execution", {})).get("random_seed", 1)),
            prefix=prefix,
        )
    )
    command[0:1] = split_command_text(executable)
    if Path(str(prefix) + ".ckp.gz").is_file():
        command.append("-redo")
    task = CommandTask(
        "mrbayes_model_preparation",
        tuple(command),
        model_dir,
        model_dir / "stdout.log",
        model_dir / "stderr.log",
        expected_outputs=(
            Path(str(prefix) + ".mr_bayes.nex"),
            Path(str(prefix) + ".iqtree"),
            Path(str(prefix) + ".log"),
        ),
        completion_markers=("Analysis results written to", "Total wall-clock time used"),
        completion_log_paths=(Path(str(prefix) + ".log"),),
    )
    result = run_parallel_commands((task,))[task.task_id]
    record_manifest_command(
        "IQ-TREE ModelFinder for MrBayes",
        command,
        result.started_at,
        result.ended_at,
        result.returncode,
        [*task.expected_outputs, result.stdout_path, result.stderr_path],
        probe_tool_version(executable),
        stdout_path=result.stdout_path,
        stderr_path=result.stderr_path,
        warnings=result.warnings,
    )
    if not result.succeeded:
        return StepOutcome.failed("MrBayes model preparation failed", *result.warnings)
    scheme = Path(str(prefix) + ".mr_bayes.nex")
    try:
        models = parse_mrbayes_scheme_nexus(
            scheme,
            tuple(partition.gene_name for partition in partitions),
        )
    except (OSError, ModelPreparationError) as error:
        return StepOutcome.failed(f"MrBayes model scheme could not be parsed: {error}")
    mrbayes["partition_models"] = models
    defaults["mrbayes"] = mrbayes
    ACTIVE_WORKFLOW_DEFAULTS = defaults
    record = write_model_preparation_record(
        model_dir / "mrbayes_model_mapping.json",
        models,
        command=tuple(command),
        source_nexus=scheme,
    )
    return StepOutcome.completed("Prepared explicit per-partition MrBayes models", str(record))


def _phase5_single_tree_root(
    step: str,
    store: project_storage.ProjectStore,
    workflow: ResolvedWorkflow,
) -> StepOutcome:
    frozen = _phase5_frozen_analysis_taxa(store, workflow)
    reference = (
        frozen.rooting_reference
        if frozen is not None
        else store.load().rooting_reference_taxa
    )
    if not reference:
        return StepOutcome(
            ExecutionState.COMPLETED_WITH_WARNINGS,
            "No rooting_reference configured; preserved the unrooted inferred tree",
        )
    if step == ML_ROOTING:
        source = find_preferred_output_file(IQTREE_DIR, ".treefile", DEFAULT_ML_TREE_FILE.name)
        destination = FINAL_TREE_DIR / "ML_rooted.treefile"
    else:
        source = find_mrbayes_output_file(
            BASE_DIR,
            [DEFAULT_BI_CON_TREE_FILE.name, FALLBACK_BI_CON_TREE_FILE.name],
            ["*.con.tre"],
            prefer_newest=True,
        )
        destination = FINAL_TREE_DIR / "BI_rooted.treefile"
    if source is None:
        return StepOutcome.failed(f"No inferred tree was found for {step}")
    try:
        rooted = root_phylo_tree_at_outgroup_clade(read_phylo_tree(source), reference)
        destination.parent.mkdir(parents=True, exist_ok=True)
        write_phylo_tree(rooted, destination)
    except (OSError, RuntimeError, ValueError) as error:
        return StepOutcome.failed(f"Rerooting failed: {error}")
    return StepOutcome.completed("Rerooted tree with invariant checks", str(destination))


def _phase5_write_continue_manifest(workflow: ResolvedWorkflow) -> Path | None:
    """Create continuation metadata only when a real non-empty checkpoint exists."""
    matched_pairs = tuple(
        (nexus, Path(str(nexus) + ".ckp"))
        for nexus in sorted(MRBAYES_DIR.glob("*_checked.nex"))
        if nexus.is_file()
        and Path(str(nexus) + ".ckp").is_file()
        and Path(str(nexus) + ".ckp").stat().st_size > 0
    )
    if not matched_pairs:
        return None
    nexus, checkpoint = matched_pairs[-1]
    snapshot_dir = MRBAYES_DIR / "continue_inputs"
    snapshot_dir.mkdir(parents=True, exist_ok=True)
    matrix_source = ACTIVE_WORKFLOW_ARTIFACT_PATHS.get("concatenated_matrix", CONCAT_FASTA_FILE)
    partition_source = ACTIVE_WORKFLOW_ARTIFACT_PATHS.get("partition_file", CONCAT_PARTITIONS_TXT_FILE)
    if not matrix_source.is_file() or not partition_source.is_file():
        return None
    matrix = snapshot_dir / "matrix.fasta"
    partition = snapshot_dir / "partition.txt"
    shutil.copy2(matrix_source, matrix)
    shutil.copy2(partition_source, partition)
    defaults = ACTIVE_WORKFLOW_DEFAULTS or {}
    mrbayes = dict(defaults.get("mrbayes", {}))
    model_mapping = mrbayes.get("partition_models", {})
    model_text = json.dumps(model_mapping, ensure_ascii=False, sort_keys=True)
    status = load_run_status()
    convergence = status.get("mcmc_convergence", {})
    metrics = convergence.get("metrics", {}) if isinstance(convergence, dict) else {}
    if not isinstance(metrics, dict):
        metrics = {}
    ngen = int(mrbayes.get("ngen", 0))
    document = {
        "schema_version": 1,
        "nexus_path": nexus.relative_to(BASE_DIR).as_posix(),
        "checkpoint_path": checkpoint.relative_to(BASE_DIR).as_posix(),
        "matrix_path": matrix.relative_to(BASE_DIR).as_posix(),
        "partition_path": partition.relative_to(BASE_DIR).as_posix(),
        "hashes": {
            "matrix": workflow_artifacts.sha256_file(matrix),
            "partition": workflow_artifacts.sha256_file(partition),
            "nexus": workflow_artifacts.sha256_file(nexus),
            "checkpoint": workflow_artifacts.sha256_file(checkpoint),
        },
        "random_run_identity": str(dict(defaults.get("execution", {})).get("random_seed", "")),
        "current_generation": ngen,
        "last_saved_generation": ngen,
        "asdsf": metrics.get("ASDSF"),
        "average_psrf": metrics.get("average_PSRF"),
        "minimum_ess": metrics.get("minimum_ESS"),
        "nruns": int(mrbayes.get("nruns", 2)),
        "nchains": int(mrbayes.get("nchains", 4)),
        "model_fingerprint": hashlib.sha256(model_text.encode("utf-8")).hexdigest(),
        "workflow_id": workflow.source.workflow_id,
    }
    path = BASE_DIR / "mrbayes_continue_manifest.json"
    write_text(path, json.dumps(document, ensure_ascii=False, indent=2, sort_keys=True) + "\n")
    return path


def _phase5_analysis_dataset(
    workflow: ResolvedWorkflow,
    store: project_storage.ProjectStore,
):
    """Return and verify the v2 DatasetSnapshot bound to this workflow."""
    analysis = store.open_analysis(workflow.run_id)
    snapshot = analysis.dataset_snapshot
    if snapshot is None:
        raise project_storage.ProjectSchemaError(
            "Analysis-first workflow is missing dataset_snapshot.json"
        )
    context = dict(workflow.resolved_parameters.get("analysis_context", {}))
    if (
        str(context.get("analysis_id") or "") != analysis.analysis_id
        or str(context.get("dataset_id") or "") != snapshot.dataset_id
        or str(context.get("dataset_hash") or "") != snapshot.dataset_hash
    ):
        raise project_storage.ProjectSchemaError(
            "Workflow, AnalysisInstance, and DatasetSnapshot identities disagree"
        )
    repository = SequenceRepository(store.project_root)
    repository.verify_snapshot(snapshot)
    materialized = repository.materialize_snapshot(
        snapshot,
        analysis.run_dir / "inputs",
    )
    return analysis, snapshot, materialized


def _phase5_current_artifact(
    workflow: ResolvedWorkflow,
    store: project_storage.ProjectStore,
    artifact_types: tuple[str, ...],
    *,
    gene: str = "COI",
):
    """Select a valid artifact owned by the current AnalysisInstance only."""
    registry = workflow_artifacts.ArtifactRegistry.load(
        store.project_root,
        workflow.run_id,
        get_project_context().run_dir
        / workflow_artifacts.REGISTRY_FILE_NAME,
        workflow_artifacts.project_identifier(store.load()),
    )
    registry.refresh_file_statuses()
    selection = registry.select(
        ArtifactQuery(
            artifact_types,
            gene=gene,
            taxon_scope=TaxonScope.ALL,
        )
    )
    artifact = selection.recommended
    if (
        artifact is None
        or artifact.run_id != workflow.run_id
        or artifact.status is not workflow_artifacts.ArtifactStatus.VALID
    ):
        raise ValueError(
            "No valid current-analysis artifact was found for "
            + "/".join(artifact_types)
        )
    path = registry.resolve_path(artifact)
    if (
        not path.is_file()
        or workflow_artifacts.sha256_file(path) != artifact.output_hash
    ):
        raise ValueError(
            f"Registered artifact no longer matches its file: {artifact.artifact_id}"
        )
    return registry, artifact, path


def _phase5_run_coi_aware_alignment(
    workflow: ResolvedWorkflow,
    store: project_storage.ProjectStore,
) -> StepOutcome:
    """Translate, protein-align, and back-translate the QC-approved COI FASTA."""
    run_dir = get_project_context().run_dir
    try:
        registry, source_choice, source = _phase5_current_artifact(
            workflow, store, ("validated_marker_fasta",), gene="COI"
        )
    except ValueError:
        try:
            registry, source_choice, source = _phase5_current_artifact(
                workflow, store, ("validated_marker_fasta",), gene="COX1"
            )
        except ValueError as error:
            return StepOutcome.failed(
                f"COI-aware alignment requires an intact registered Marker QC FASTA: {error}"
            )
    if source_choice.output_hash != workflow_artifacts.sha256_file(source):
        return StepOutcome.failed(
            "COI-aware alignment source changed after artifact selection"
        )
    mafft_command = get_configured_tool_command("mafft_command", "mafft")
    if not command_is_available(mafft_command):
        return StepOutcome.tool_missing(
            "MAFFT executable is required for COI-aware alignment",
            "Configure MAFFT and retry only this node",
        )
    settings = dict(workflow.resolved_parameters.get("mafft", {}))
    strategy = [
        str(value)
        for value in settings.get("arguments", ("--auto",))
    ]
    coi = dict(workflow.resolved_parameters.get("coi", {}))
    try:
        result = build_codon_preserving_alignment(
            source,
            run_dir / "02_mafft",
            "COI",
            mafft_command=mafft_command,
            strategy_args=strategy,
            genetic_code=coi.get("genetic_code"),
        )
    except FileNotFoundError as error:
        return StepOutcome.tool_missing(str(error))
    except (OSError, RuntimeError, ValueError) as error:
        return StepOutcome.failed(f"COI-aware alignment failed: {error}")

    if (
        result.source_sha256 != source_choice.output_hash
        or not source.is_file()
        or workflow_artifacts.sha256_file(source) != source_choice.output_hash
    ):
        return StepOutcome.failed(
            "COI-aware alignment source changed during execution; output was not registered"
        )
    source_ids = (source_choice.artifact_id,)
    input_hashes = {source_choice.artifact_id: source_choice.output_hash}
    _analysis, snapshot, _materialized = _phase5_analysis_dataset(
        workflow,
        store,
    )
    artifact = registry.register_file(
        result.codon_alignment_fasta,
        "codon_alignment",
        ArtifactClass.PRIMARY,
        COI_AWARE_ALIGNMENT,
        gene="COI",
        taxon_scope=TaxonScope.ALL,
        source_artifact_ids=source_ids,
        input_hashes=input_hashes,
        parameters=workflow_artifacts.successful_artifact_parameters(
            {
                "analysis_id": workflow.run_id,
                "dataset_id": snapshot.dataset_id,
                "dataset_hash": snapshot.dataset_hash,
                "source_fasta": str(source),
                "source_fasta_sha256": result.source_sha256,
                "mafft_command": list(result.mafft_command),
                "genetic_code": result.genetic_code,
                "reading_frame": "auto_per_sequence",
                "codon_phase_guaranteed": True,
            }
        ),
        software_name="MAFFT + ARKHE codon back-translation",
        software_version=result.mafft_version,
        recommended_for_steps=(
            P_DISTANCE,
            K2P_DISTANCE,
            ASAP,
            COI_ML_TREE,
        ),
        human_description=(
            "DatasetSnapshot-bound COI codon-preserving nucleotide alignment"
        ),
        validation=codon_alignment_validation_payload(
            result.validation,
            result.preparations,
        ),
    )
    registry.save()
    registry.write_indexes()
    ACTIVE_WORKFLOW_ARTIFACT_PATHS["codon_alignment"] = (
        result.codon_alignment_fasta
    )
    outputs = (
        result.amino_acid_fasta,
        result.protein_alignment_fasta,
        result.codon_alignment_fasta,
        result.frame_report,
        result.validation_report,
        result.log_path,
    )
    record_manifest_files(input_files=(source,), output_files=outputs)
    return StepOutcome.completed(
        "COI translation, protein alignment, and codon back-translation completed",
        artifact.artifact_id,
    )


def _phase5_legacy_step_handler(
    step: str,
    workflow: ResolvedWorkflow,
    store: project_storage.ProjectStore,
) -> StepOutcome:
    if step == INPUT_VALIDATION:
        if workflow.workflow_semantics_version == 2:
            try:
                _analysis, snapshot, materialized = _phase5_analysis_dataset(
                    workflow,
                    store,
                )
            except (
                OSError,
                ValueError,
                project_storage.ProjectError,
                RepositoryError,
                RepositoryIntegrityError,
            ) as error:
                return StepOutcome.failed(
                    f"DatasetSnapshot validation failed: {error}"
                )
            if (
                workflow.source.analysis_target is AnalysisTarget.COI_BARCODE
                and {
                    marker.upper().replace("COX1", "COI")
                    for marker in snapshot.markers
                }
                != {"COI"}
            ):
                return StepOutcome.failed(
                    "COI barcode analysis received a non-COI DatasetSnapshot"
                )
            record_manifest_files(
                input_files=tuple(materialized.marker_files.values()),
                output_files=(materialized.manifest_path,),
            )
            return StepOutcome.completed(
                "AnalysisInstance and DatasetSnapshot inputs validated"
            )
        selected_genes = set(workflow.source.genes)
        missing = [
            gene.gene_name
            for gene in store.load().genes
            if gene.gene_name in selected_genes
            if not project_storage.project_value_to_path(gene.input_file, store.project_root).is_file()
        ]
        if missing and not workflow.reusable_artifact_ids:
            return StepOutcome.failed("Missing project FASTA: " + ", ".join(missing))
        return StepOutcome.completed("Project-scoped inputs validated")
    if step == MARKER_QC:
        try:
            status, artifact_ids, paths = coi_exploration.run_marker_qc_step(
                store,
                get_project_context().run_dir,
                workflow,
            )
        except (OSError, ValueError) as error:
            return StepOutcome.failed(f"Marker QC failed: {error}")
        record_manifest_files(output_files=paths)
        record_manifest_analysis_settings(
            "marker_qc",
            dict(workflow.resolved_parameters.get("marker_qc", {})),
        )
        if status.value == "FAIL":
            return StepOutcome.failed(
                "Marker QC found FAIL records; no sequence was silently excluded"
            )
        if status.value == "WARN":
            return StepOutcome(
                ExecutionState.COMPLETED_WITH_WARNINGS,
                "Marker QC completed with warnings; no sequence was excluded",
                ("Review marker_qc/ before interpreting downstream results",),
                artifact_ids,
            )
        return StepOutcome.completed("Marker QC passed", *artifact_ids)
    if step == COI_AWARE_ALIGNMENT:
        return _phase5_run_coi_aware_alignment(workflow, store)
    if step in {P_DISTANCE, K2P_DISTANCE, ASAP, COI_ML_TREE, BPTP}:
        try:
            _analysis, snapshot, _materialized = _phase5_analysis_dataset(
                workflow,
                store,
            )
            _alignment_registry, alignment_artifact, alignment_path = (
                _phase5_current_artifact(
                    workflow,
                    store,
                    ("codon_alignment", "aligned_fasta"),
                )
            )
        except (
            OSError,
            ValueError,
            project_storage.ProjectError,
            RepositoryError,
            RepositoryIntegrityError,
        ) as error:
            return StepOutcome.failed(
                f"Current-analysis COI alignment lineage is invalid: {error}"
            )
        if step == P_DISTANCE:
            try:
                artifact_ids, paths = coi_exploration.run_p_distance_step(
                    store,
                    get_project_context().run_dir,
                    alignment_path=alignment_path,
                    alignment_artifact_id=alignment_artifact.artifact_id,
                )
            except (OSError, ValueError) as error:
                return StepOutcome.failed(
                    f"p-distance calculation failed: {error}"
                )
            record_manifest_files(output_files=paths)
            record_manifest_analysis_settings(
                P_DISTANCE,
                dict(workflow.resolved_parameters.get("p_distance", {})),
            )
            return StepOutcome.completed(
                "Uncorrected p-distance matrix completed",
                *artifact_ids,
            )
        if step == K2P_DISTANCE:
            try:
                artifact_ids, paths = coi_exploration.run_k2p_step(
                    store,
                    get_project_context().run_dir,
                    alignment_path=alignment_path,
                    alignment_artifact_id=alignment_artifact.artifact_id,
                )
            except (OSError, ValueError) as error:
                return StepOutcome.failed(
                    f"K2P distance calculation failed: {error}"
                )
            record_manifest_files(output_files=paths)
            record_manifest_analysis_settings(
                K2P_DISTANCE,
                dict(workflow.resolved_parameters.get("k2p", {})),
            )
            return StepOutcome.completed(
                "K2P distance matrix completed",
                *artifact_ids,
            )
        if step == ASAP:
            try:
                result, artifact_ids, paths = coi_exploration.run_asap_step(
                    store,
                    get_project_context().run_dir,
                    workflow,
                    alignment_path=alignment_path,
                    alignment_artifact_id=alignment_artifact.artifact_id,
                )
            except (OSError, ValueError) as error:
                return StepOutcome.failed(f"ASAP execution failed: {error}")
            record_manifest_files(output_files=paths)
            record_manifest_analysis_settings(
                ASAP,
                {
                    "state": result.state,
                    "distance_model": result.distance_model,
                    "command": list(result.command),
                    "scientific_scope": result.scientific_scope,
                },
            )
            if result.state == "BLOCKED_TOOL_MISSING":
                return StepOutcome.tool_missing(
                    result.message,
                    "Install/configure the official local ASAP executable, then retry only this node",
                )
            if result.state != "COMPLETED":
                return StepOutcome.failed(result.message)
            return StepOutcome.completed(
                "ASAP exploratory partitions completed",
                *artifact_ids,
            )
        if step == COI_ML_TREE:
            settings = dict(
                workflow.resolved_parameters.get("coi_tree", {})
            )
            settings.setdefault(
                "seed",
                int(workflow.resolved_parameters.get("random_seed", 1)),
            )
            try:
                result, artifact_ids, paths = (
                    coi_exploration.run_coi_tree_step(
                        store,
                        get_project_context().run_dir,
                        alignment_path=alignment_path,
                        alignment_artifact_id=alignment_artifact.artifact_id,
                        analysis_id=workflow.run_id,
                        dataset_id=snapshot.dataset_id,
                        expected_sequence_ids=snapshot.included_sequence_ids,
                        settings=settings,
                    )
                )
            except (OSError, ValueError) as error:
                return StepOutcome.failed(
                    f"COI ML tree execution failed: {error}"
                )
            record_manifest_files(output_files=paths)
            record_manifest_analysis_settings(
                COI_ML_TREE,
                {
                    **settings,
                    "state": result.state,
                    "command": list(result.command),
                    "scientific_scope": result.scientific_scope,
                },
            )
            if result.state == "BLOCKED_TOOL_MISSING":
                return StepOutcome.tool_missing(
                    result.message,
                    "Configure a local IQ-TREE executable, then retry only the COI tree node",
                )
            if result.state != "COMPLETED":
                return StepOutcome.failed(result.message)
            return StepOutcome.completed(
                "Current-analysis COI maximum-likelihood tree completed",
                *artifact_ids,
            )
        try:
            _tree_registry, tree_artifact, tree_path = (
                _phase5_current_artifact(
                    workflow,
                    store,
                    ("coi_ml_tree",),
                )
            )
            (
                _tree_manifest_registry,
                tree_manifest_artifact,
                tree_manifest_path,
            ) = _phase5_current_artifact(
                workflow,
                store,
                ("coi_tree_manifest",),
            )
            settings = dict(
                workflow.resolved_parameters.get("bptp", {})
            )
            settings.setdefault(
                "seed",
                int(workflow.resolved_parameters.get("random_seed", 1)),
            )
            result, artifact_ids, paths = coi_exploration.run_bptp_step(
                store,
                get_project_context().run_dir,
                tree_path=tree_path,
                tree_artifact_id=tree_artifact.artifact_id,
                tree_manifest_path=tree_manifest_path,
                tree_manifest_artifact_id=tree_manifest_artifact.artifact_id,
                analysis_id=workflow.run_id,
                dataset_id=snapshot.dataset_id,
                expected_sequence_ids=snapshot.included_sequence_ids,
                settings=settings,
            )
        except (OSError, ValueError) as error:
            return StepOutcome.failed(f"bPTP execution failed: {error}")
        record_manifest_files(output_files=paths)
        record_manifest_analysis_settings(
            BPTP,
            {
                **settings,
                "state": result.state,
                "command": list(result.command),
                "scientific_scope": result.scientific_scope,
                "taxonomic_conclusion": False,
            },
        )
        if result.state == "BLOCKED_TOOL_MISSING":
            return StepOutcome.tool_missing(
                result.message,
                "Install/configure the official local bPTP implementation, then retry only this node",
            )
        if result.state != "COMPLETED":
            return StepOutcome.failed(result.message)
        return StepOutcome.completed(
            "bPTP exploratory single-locus partition completed",
            *artifact_ids,
        )
    if step == K2P_DISTANCE:
        try:
            artifact_ids, paths = coi_exploration.run_k2p_step(
                store,
                get_project_context().run_dir,
            )
        except (OSError, ValueError) as error:
            return StepOutcome.failed(f"K2P distance calculation failed: {error}")
        record_manifest_files(output_files=paths)
        record_manifest_analysis_settings(
            "k2p_distance",
            dict(workflow.resolved_parameters.get("k2p", {})),
        )
        return StepOutcome.completed("K2P distance matrix completed", *artifact_ids)
    if step == ASAP:
        try:
            result, artifact_ids, paths = coi_exploration.run_asap_step(
                store,
                get_project_context().run_dir,
                workflow,
            )
        except (OSError, ValueError) as error:
            return StepOutcome.failed(f"ASAP execution failed: {error}")
        record_manifest_files(output_files=paths)
        record_manifest_analysis_settings(
            "asap",
            {
                "state": result.state,
                "distance_model": result.distance_model,
                "command": list(result.command),
                "scientific_scope": result.scientific_scope,
            },
        )
        if result.state == "BLOCKED_TOOL_MISSING":
            return StepOutcome(
                ExecutionState.BLOCKED,
                result.message,
                ("Install/configure the official local ASAP executable, then retry this step",),
                artifact_ids,
            )
        if result.state != "COMPLETED":
            return StepOutcome.failed(result.message)
        return StepOutcome.completed("ASAP exploratory partitions completed", *artifact_ids)
    if step == BARCODE_REPORT:
        try:
            dataset_snapshot = None
            if workflow.workflow_semantics_version == 2:
                dataset_snapshot = store.open_analysis(
                    workflow.run_id
                ).dataset_snapshot
            artifact_id, path = coi_exploration.write_barcode_report(
                store,
                get_project_context().run_dir,
                dataset_snapshot=dataset_snapshot,
                selected_nodes=(
                    workflow.selected_nodes
                    if workflow.workflow_semantics_version == 2
                    else None
                ),
                reportable_nodes=workflow.resolved_parameters.get(
                    "reportable_nodes"
                ),
                parameters=workflow.resolved_parameters,
            )
        except (OSError, ValueError, KeyError) as error:
            return StepOutcome.failed(f"Barcode report failed: {error}")
        record_manifest_files(output_files=(path,))
        return StepOutcome.completed(
            "Generated exploratory COI barcode report",
            artifact_id,
        )
    if step == IQTREE_MODEL:
        return StepOutcome.completed("IQ-TREE ModelFinder is coupled to the recorded IQ-TREE command")
    if step == MRBAYES_MODEL:
        return _phase5_prepare_mrbayes_models(workflow)
    if step == ML_ROOTING or step == BI_ROOTING:
        if workflow.source.analysis_target in {
            AnalysisTarget.BOTH_PARALLEL,
            AnalysisTarget.BOTH_SEQUENTIAL,
        }:
            return StepOutcome.completed("Deferred to exact ML/BI comparison and joint rooting")
        return _phase5_single_tree_root(step, store, workflow)
    if step == CONCATENATION:
        state = load_project_state()
        coi_dataset = workflow.source.coi_dataset
        saturation_record = SATURATION_DIR / "saturation_record.json"
        if coi_dataset == "UNDECIDED" and saturation_record.is_file():
            try:
                coi_dataset = str(json.loads(saturation_record.read_text()).get("user_decision") or coi_dataset)
            except (OSError, json.JSONDecodeError):
                pass
        if state is not None:
            genes: list[ProjectGene] = []
            for gene in project_state_genes(state):
                if gene_name_is_full_coi(gene.gene_name) and coi_dataset == "COI123":
                    genes.append(replace(gene, coi12_fasta=""))
                else:
                    genes.append(gene)
            write_project_state(make_project_state_from_genes(genes, previous_state=state))
    action_keys = {
        FASTA_QC: ("2",),
        TAXON_AUDIT: ("3",),
        MAFFT: ("4",),
        CLIPKIT: ("5",),
        COI_PARTITIONS: ("7",),
        CONCATENATION: ("8",),
        MRBAYES_NEXUS: ("9",),
        IQTREE: ("10",),
        MRBAYES: ("11",),
        COMPARISON: ("12",),
        REPORT: ("13",),
    }.get(step)
    if not action_keys:
        return StepOutcome.failed(f"No phase 5 handler is registered for {step}")
    for action_key in action_keys:
        if not execute_pipeline_menu_action(action_key):
            return StepOutcome.failed(f"Legacy action {action_key} is unavailable")
        outcome = _phase5_last_action_outcome(step)
        if outcome.state not in {ExecutionState.COMPLETED, ExecutionState.COMPLETED_WITH_WARNINGS}:
            return outcome
    if step == MRBAYES:
        continuation = _phase5_write_continue_manifest(workflow)
        if continuation is not None:
            return StepOutcome.completed(
                "MrBayes completed; validated checkpoint metadata was recorded",
                str(continuation),
            )
    if step == CONCATENATION:
        frozen = _phase5_frozen_analysis_taxa(store, workflow)
        biological_outgroups = (
            frozen.metadata.biological_outgroups
            if frozen is not None
            else store.load().biological_outgroups
        )
        rooting_reference = (
            frozen.rooting_reference
            if frozen is not None
            else store.load().rooting_reference_taxa
        )
        taxa_path = (
            frozen.metadata_path
            if frozen is not None
            else store.taxon_metadata_path()
        )
        rooting_metadata = CONCAT_DIR / "rooting_metadata.json"
        write_text(
            rooting_metadata,
            json.dumps(
                {
                    "schema_version": 1,
                    "biological_outgroups": list(biological_outgroups),
                    "rooting_reference": list(rooting_reference),
                },
                ensure_ascii=False,
                indent=2,
                sort_keys=True,
            )
            + "\n",
        )
        files: dict[str, Path] = {
            "concatenated_matrix": CONCAT_FASTA_FILE,
            "partition_file": CONCAT_PARTITIONS_TXT_FILE,
            "taxa": taxa_path,
            "rooting_metadata": rooting_metadata,
        }
        if CONCAT_GENE_COVERAGE_FILE.is_file():
            files["gene_coverage"] = CONCAT_GENE_COVERAGE_FILE
        if CONCAT_TAXON_MISSINGNESS_FILE.is_file():
            files["missingness"] = CONCAT_TAXON_MISSINGNESS_FILE
        saturation_record = SATURATION_DIR / "saturation_record.json"
        dataset_label = workflow.source.coi_dataset
        if saturation_record.is_file():
            try:
                dataset_label = str(json.loads(saturation_record.read_text()).get("user_decision") or dataset_label)
            except (OSError, json.JSONDecodeError):
                pass
        try:
            manifest_path = export_prepared_dataset(
                store,
                store.project_root / "prepared_data" / f"{workflow.run_id}_{dataset_label}",
                files,
                source_run_id=workflow.run_id,
                dataset_label=dataset_label,
            )
        except (OSError, PreparedDataError) as error:
            return StepOutcome.failed(f"Prepared dataset export failed: {error}")
        return StepOutcome.completed(
            "Concatenated matrix completed and verified prepared dataset was exported",
            str(manifest_path),
        )
    if step == REPORT:
        try:
            report_paths = generate_publication_reports(
                store,
                get_project_context().run_dir,
                workflow,
            )
        except (OSError, ValueError) as error:
            return StepOutcome.failed(f"Publication provenance reports failed: {error}")
        return StepOutcome.completed(
            "Generated legacy archive plus phase 5 publication provenance reports",
            *(str(path) for path in report_paths.values()),
        )
    return _phase5_last_action_outcome(step)


def _phase5_parallel_handler(
    steps: tuple[str, ...],
    workflow: ResolvedWorkflow,
) -> dict[str, StepOutcome]:
    """Launch IQ-TREE and MrBayes as isolated external processes."""
    defaults = ACTIVE_WORKFLOW_DEFAULTS or {}
    tasks: list[CommandTask] = []
    immediate: dict[str, StepOutcome] = {}
    if IQTREE in steps:
        executable = find_iqtree_executable()
        if executable is None:
            immediate[IQTREE] = StepOutcome.failed("IQ-TREE executable was not found")
        else:
            values = dict(defaults.get("iqtree", {}))
            matrix_path = ACTIVE_WORKFLOW_ARTIFACT_PATHS.get("concatenated_matrix", CONCAT_FASTA_FILE)
            partition_path = ACTIVE_WORKFLOW_ARTIFACT_PATHS.get("partition_file", CONCAT_PARTITIONS_TXT_FILE)
            prefix = str(values.get("prefix", "ML_multigene_standardBS"))
            settings = IqtreeRunSettings(
                executable=executable,
                alignment_path=matrix_path,
                sequence_type="DNA",
                partition_path=partition_path,
                model_args=["-m", str(values.get("model", "MFP+MERGE"))],
                bootstrap_args=["-B", str(int(values.get("bootstrap_replicates", 1000)))],
                prefix=prefix,
                threads=str(
                    dict(defaults.get("execution", {})).get(
                        "threads",
                        "AUTO",
                    )
                ),
                redo=Path(
                    str(IQTREE_DIR / prefix) + ".ckp.gz"
                ).is_file(),
                preset_name=workflow.source.presets.get("iqtree", "TEST"),
                model_description=str(values.get("model", "MFP+MERGE")),
                bootstrap_type="ultrafast bootstrap",
                bootstrap_count=str(int(values.get("bootstrap_replicates", 1000))),
                use_bnni=bool(values.get("bnni", False)),
                extra_args=[str(item) for item in values.get("extra_args", ())],
            )
            command = tuple(build_iqtree_command(settings))
            resource = dict(defaults.get("execution", {})).get("iqtree_resource", {})
            if isinstance(resource, dict):
                print("\nIQ-TREE resource summary:")
                print(f"- Setting: {resource.get('label')}")
                print("- Actual threads: selected automatically by IQ-TREE")
                print(f"- Command: {format_command(command)}")
            tasks.append(
                CommandTask(
                    IQTREE,
                    command,
                    IQTREE_DIR,
                    IQTREE_DIR / f"{prefix}.stdout.log",
                    IQTREE_DIR / f"{prefix}.stderr.log",
                    expected_outputs=tuple(
                        IQTREE_DIR / f"{prefix}{suffix}"
                        for suffix in (".treefile", ".iqtree", ".log")
                    ),
                    completion_markers=("Analysis results written to", "Total wall-clock time used"),
                    completion_log_paths=(IQTREE_DIR / f"{prefix}.log",),
                )
            )
    if MRBAYES in steps:
        resource = defaults.get("mrbayes_resource", {})
        resource_path = str(resource.get("mrbayes_path") or "") if isinstance(resource, dict) else ""
        executable = resource_path if resource_path and Path(resource_path).is_file() else find_mrbayes_executable()
        if executable is None:
            immediate[MRBAYES] = StepOutcome.failed("MrBayes executable was not found")
        elif not MRBAYES_FULL_NEXUS_FILE.is_file():
            immediate[MRBAYES] = StepOutcome.failed("MrBayes NEXUS input is missing")
        else:
            checked = prepare_mrbayes_checked_nexus(MRBAYES_FULL_NEXUS_FILE)
            checked_nexus = Path(checked["checked_nexus"])
            command = tuple((*phase5_mrbayes_command_prefix(executable), checked_nexus.name))
            if isinstance(resource, dict):
                print("\nMrBayes resource summary:")
                print(f"- Build: {resource.get('build')}")
                print(f"- nruns/nchains: {resource.get('nruns')} x {resource.get('nchains')}")
                print(f"- Total chains: {resource.get('total_chains')}")
                print(f"- Effective processes: {resource.get('effective_processes')}")
                print(f"- MPI launcher: {resource.get('launcher') or 'not used'}")
                print(f"- Command: {format_command(command)}")
                iqtree_resource = dict(defaults.get("execution", {})).get("iqtree_resource", {})
                maximum = iqtree_resource.get("max_threads") if isinstance(iqtree_resource, dict) else None
                if IQTREE in steps and maximum is not None:
                    print(
                        "- Both tasks may use at most: "
                        f"{int(maximum) + int(resource.get('effective_processes', 1))} CPU execution units"
                    )
            tasks.append(
                CommandTask(
                    MRBAYES,
                    command,
                    MRBAYES_DIR,
                    MRBAYES_DIR / "parallel.stdout.log",
                    MRBAYES_DIR / "parallel.stderr.log",
                    expected_globs=("*.con.tre", "*.mcmc", "*.run1.p", "*.run2.p", "*.run1.t", "*.run2.t"),
                    completion_markers=("Analysis completed",),
                    completion_log_paths=(MRBAYES_DIR / "BI log.txt", MRBAYES_DIR / "log.txt"),
                )
            )
    results = run_parallel_commands(tasks) if tasks else {}
    outcomes = dict(immediate)
    for task in tasks:
        result = results[task.task_id]
        output_files = [
            path for path in task.cwd.iterdir() if path.is_file() and path.stat().st_size > 0
        ]
        record_manifest_command(
            "IQ-TREE" if task.task_id == IQTREE else "MrBayes",
            list(task.command),
            result.started_at,
            result.ended_at,
            result.returncode,
            output_files,
            probe_tool_version(
                str(dict(defaults.get("mrbayes_resource", {})).get("mrbayes_path") or task.command[0]),
                "-v",
            )
            if task.task_id == MRBAYES
            else probe_tool_version(task.command[0]),
            stdout_path=result.stdout_path,
            stderr_path=result.stderr_path,
            warnings=result.warnings,
        )
        if task.task_id == MRBAYES:
            diagnostics = parse_mrbayes_diagnostics(
                [
                    MRBAYES_DIR / "BI_log.txt",
                    result.stdout_path,
                    *sorted(MRBAYES_DIR.glob("*.pstat")),
                    *sorted(MRBAYES_DIR.glob("*.vstat")),
                ]
            )
            update_run_status_section(
                "mcmc_convergence",
                str(diagnostics["state"]),
                {
                    "metrics": diagnostics["metrics"],
                    "reasons": diagnostics["reasons"],
                    "source_files": diagnostics["source_files"],
                },
            )
        outcomes[task.task_id] = (
            StepOutcome.completed(
                f"{task.task_id} completed independently",
                *(str(path) for path in output_files),
            )
            if result.succeeded
            else StepOutcome.failed(
                f"{task.task_id} failed independently",
                *result.warnings,
            )
        )
        if task.task_id == MRBAYES and result.succeeded:
            continuation = _phase5_write_continue_manifest(workflow)
            if continuation is not None:
                outcomes[MRBAYES] = StepOutcome.completed(
                    "mrbayes completed independently; checkpoint metadata recorded",
                    *(str(path) for path in output_files),
                    str(continuation),
                )
    return outcomes


def _phase5_create_saturation_branch_runs(
    store: project_storage.ProjectStore,
    workflow: ResolvedWorkflow,
) -> tuple[str, ...]:
    """Create distinct downstream runs so COI123 and COI12 can never mix."""
    if workflow.source.analysis_target is AnalysisTarget.SATURATION:
        return ()
    project = store.load()
    run_ids: list[str] = []
    for dataset in ("COI123", "COI12"):
        source = WorkflowSource.create(
            project.project_id,
            workflow.source.analysis_target,
            execution_order=workflow.source.execution_order,
            saturation_enabled=False,
            custom_steps=workflow.source.custom_steps,
            presets=workflow.source.presets,
            custom_parameters=workflow.source.custom_parameters,
            resource_preset=workflow.source.resource_preset,
            pause_points=workflow.source.pause_points,
            workflow_name=f"{workflow.source.workflow_name}_{dataset}",
            input_source=workflow.source.input_source,
            genes=workflow.source.genes,
            focal_taxa=workflow.source.focal_taxa,
            biological_outgroups=workflow.source.biological_outgroups,
            rooting_reference=workflow.source.rooting_reference,
            coi_dataset=dataset,
            result_label=workflow.source.result_label,
            notes=f"Created from saturation decision in {workflow.run_id}; isolated {dataset} branch",
        )
        run_id = project_storage.make_run_id(project.project_name)
        resolved = resolve_phase5_workflow(
            source,
            store,
            run_id,
            detect_project_capabilities(store),
        )
        run = store.create_run(
            run_id=run_id,
            input_dir=project_default_input_dir(project, store.project_root),
            overrides={
                "run_mode": "full_auto",
                "task_source": "saturation_branch",
                "parent_run_id": workflow.run_id,
                "coi_dataset": dataset,
                "workflow_source": source.to_dict(),
                "resolved_parameters": dict(resolved.resolved_parameters),
            },
        )
        write_workflow_documents(source, resolved, store.project_root, run.run_dir)
        run_ids.append(run_id)
    return tuple(run_ids)


def _completed_run_invalid_steps(
    store: project_storage.ProjectStore,
    run_id: str,
    completed_steps: set[str] | None = None,
) -> tuple[tuple[str, ...], tuple[str, ...]]:
    """Verify completed work even when the enclosing run was interrupted."""
    registry = workflow_artifacts.discover_project_artifacts(
        store,
        run_id,
        include_historical_runs=True,
    )
    invalid_states = {
        workflow_artifacts.ArtifactStatus.STALE,
        workflow_artifacts.ArtifactStatus.MISSING,
        workflow_artifacts.ArtifactStatus.FAILED,
    }
    selected_config = store.open_run(run_id).config
    native_analysis = selected_config is not None and selected_config.schema_version == 2
    relevant_run_ids = {run_id} if native_analysis else {run_id, "project"}
    invalid_artifacts = [
        artifact
        for artifact in registry.artifacts
        if artifact.run_id in relevant_run_ids
        and artifact.artifact_class is ArtifactClass.PRIMARY
        and artifact.status in invalid_states
        and artifact.producer_step not in {"runtime", "workflow_planner"}
        and (completed_steps is None or artifact.producer_step in completed_steps)
    ]
    steps = tuple(
        dict.fromkeys(
            artifact.producer_step
            for artifact in invalid_artifacts
            if artifact.producer_step
        )
    )
    details = tuple(
        (
            f"{artifact.artifact_type}"
            + (f"[{artifact.gene}]" if artifact.gene else "")
            + f": {artifact.status.value}: {artifact.path}"
        )
        for artifact in invalid_artifacts
    )
    return steps, details


def _refresh_finalized_publication_report(
    store: project_storage.ProjectStore,
    selected_run: project_storage.ProjectRun,
    workflow: ResolvedWorkflow,
    status: Mapping[str, object],
    adapter: launcher_cli.ConsoleAdapter,
) -> None:
    """Rewrite a successful report after the executor records its final state.

    The report step must first write its files before it can return a successful
    outcome.  Its first snapshot therefore necessarily sees itself as RUNNING.
    Rewriting only the publication reports after the executor has persisted the
    outcome makes the durable status and per-step timing truthful without
    rerunning the legacy archive or any scientific analysis.
    """
    steps = status.get("steps")
    if not isinstance(steps, dict):
        return
    report = steps.get(REPORT)
    if not isinstance(report, dict) or report.get("state") not in {
        ExecutionState.COMPLETED.value,
        ExecutionState.COMPLETED_WITH_WARNINGS.value,
    }:
        return
    summary_path = (
        selected_run.run_dir / "reports" / "reproducibility_report.json"
    )
    if summary_path.is_file():
        try:
            summary = project_storage.read_json_object(summary_path)
            timing = summary.get("timing")
            per_step_value = (
                timing.get("per_step") if isinstance(timing, dict) else ()
            )
            per_step = (
                per_step_value if isinstance(per_step_value, list) else ()
            )
            snapshot = next(
                (
                    item
                    for item in per_step
                    if isinstance(item, dict) and item.get("step") == REPORT
                ),
                None,
            )
            expected_attempts = len(report.get("attempt_history") or ()) + 1
            if (
                isinstance(snapshot, dict)
                and snapshot.get("state") == report.get("state")
                and snapshot.get("started_at") == report.get("started_at")
                and snapshot.get("ended_at") == report.get("ended_at")
                and snapshot.get("duration_seconds")
                == report.get("duration_seconds")
                and snapshot.get("attempts") == expected_attempts
            ):
                return
        except (OSError, ValueError):
            pass
    try:
        generate_publication_reports(store, selected_run.run_dir, workflow)
    except (OSError, ValueError) as error:
        adapter.write(
            "ARKHE-REPORT-FINALIZE: the initial report was preserved, but its "
            "post-execution status snapshot could not be refreshed: "
            + str(error)
        )


def execute_resolved_workflow(
    store: project_storage.ProjectStore,
    selected_run: project_storage.ProjectRun,
    workflow: ResolvedWorkflow,
    adapter: launcher_cli.ConsoleAdapter,
    *,
    non_interactive: bool = False,
    retry_failed: bool = False,
) -> dict[str, object]:
    """Execute one immutable workflow for both terminal and batch front ends."""
    global ACTIVE_WORKFLOW_DEFAULTS, ACTIVE_WORKFLOW_ARTIFACT_PATHS
    global ACTIVE_RESOLVED_WORKFLOW
    validate_run_workflow(workflow, selected_run.run_dir)
    if workflow.source.analysis_target is AnalysisTarget.COI_BARCODE:
        validate_barcode_settings(
            workflow.resolved_parameters, workflow.resolved_parameters.get("modules"), frozen=True,
        )
    adapter.write(
        "Loaded immutable workflow.resolved.json; all recorded parameters "
        "will be reused without reinterpretation."
    )
    ACTIVE_WORKFLOW_DEFAULTS = _phase5_runtime_defaults(workflow, store)
    ACTIVE_WORKFLOW_ARTIFACT_PATHS = {}
    ACTIVE_RESOLVED_WORKFLOW = workflow
    selected_ids = set(workflow.reusable_artifact_ids)
    resolved_reuse_ids: set[str] = set()
    for summary in store.list_runs():
        registry_path = summary.run_dir / "artifact_registry.json"
        if not registry_path.is_file():
            continue
        try:
            registry = workflow_artifacts.ArtifactRegistry.load(
                store.project_root,
                summary.run_id,
                registry_path,
                workflow_artifacts.project_identifier(store.load()),
            )
            registry.refresh_file_statuses()
        except (
            ValueError,
            project_storage.ProjectError,
            workflow_artifacts.ArtifactRegistryError,
        ):
            continue
        for artifact in registry.artifacts:
            if (
                artifact.artifact_id in selected_ids
                and artifact.status is workflow_artifacts.ArtifactStatus.VALID
            ):
                resolved_reuse_ids.add(artifact.artifact_id)
                ACTIVE_WORKFLOW_ARTIFACT_PATHS[artifact.artifact_type] = (
                    registry.resolve_path(artifact)
                )
    try:
        missing = sorted(selected_ids - resolved_reuse_ids)
        if missing:
            raise WorkflowBuildError(
                "Reusable artifacts changed or disappeared after planning: "
                + ", ".join(missing)
            )
        executor = WorkflowExecutor(
            workflow,
            selected_run.run_dir,
            lambda step: _phase5_legacy_step_handler(step, workflow, store),
            lambda steps: _phase5_parallel_handler(steps, workflow),
        )
        before = executor.load_status()
        before_state = str(before.get("overall_state") or "")
        reset_from_raw = False
        completed_steps = {
            step for step, record in before.get("steps", {}).items()
            if record.get("state") in {
                ExecutionState.COMPLETED.value,
                ExecutionState.COMPLETED_WITH_WARNINGS.value,
                ExecutionState.SKIPPED.value,
            }
        }
        if completed_steps:
            invalid_steps, invalid_details = _completed_run_invalid_steps(
                store,
                selected_run.run_id,
                completed_steps,
            )
            if (
                invalid_steps
                and non_interactive
                and not retry_failed
                and before_state not in {
                    ExecutionState.COMPLETED.value,
                    ExecutionState.COMPLETED_WITH_WARNINGS.value,
                }
            ):
                adapter.write(
                    "ARKHE-INTEGRITY: completed prerequisites changed. "
                    "Existing failure/pause was preserved; use --retry-failed "
                    "to rebuild affected steps from the frozen inputs."
                )
                return before
            reopened = executor.invalidate_steps(
                invalid_steps,
                reason=(
                    "Reopened after hash/provenance verification found changed, "
                    "missing, or invalid artifacts"
                ),
                details=invalid_details,
            )
            if reopened:
                reset_from_raw = any(
                    step in reopened for step in (INPUT_VALIDATION, FASTA_QC)
                )
                adapter.write(
                    "Integrity check reopened affected workflow steps: "
                    + ", ".join(reopened)
                )
                before = executor.load_status()
                before_state = str(before.get("overall_state") or "")
        _phase5_install_project_state(
            workflow,
            store,
            reset_from_raw=reset_from_raw,
        )
        if before_state == ExecutionState.WAITING_FOR_APPROVAL.value:
            if non_interactive:
                adapter.write(
                    "ARKHE-BATCH-PAUSE: workflow requires explicit approval; "
                    "batch execution stopped without waiting for input."
                )
                return before
            if executor.approve_active_pause():
                adapter.write("Approved the active pause point; continuing.")
        elif before_state == ExecutionState.WAITING_FOR_SATURATION_RESULT.value:
            if non_interactive:
                adapter.write(
                    "ARKHE-BATCH-SATURATION: a researcher decision is required; "
                    "batch execution stopped without waiting for input."
                )
                return before
            saturation_path = SATURATION_DIR / "saturation_record.json"
            if not saturation_path.is_file():
                record = adapter.collect_saturation_record()
                if (
                    record is None
                    or record.user_decision is phase5_saturation.DatasetDecision.STOP
                ):
                    adapter.write(
                        "Saturation task remains paused; no codon position was removed."
                    )
                    return before
                phase5_saturation.write_saturation_outputs(record, SATURATION_DIR)
                adapter.write(
                    "Recorded researcher decision: "
                    + record.user_decision.value
                    + "; ARKHE did not choose or remove third codon positions."
                )
                if record.user_decision is phase5_saturation.DatasetDecision.BOTH:
                    branch_run_ids = _phase5_create_saturation_branch_runs(
                        store, workflow
                    )
                    executor.complete_saturation_with_branches(branch_run_ids)
                    if branch_run_ids:
                        adapter.write(
                            "Created isolated downstream runs: "
                            + ", ".join(branch_run_ids)
                        )
                    return executor.load_status()
            executor.complete_saturation_wait()
        retried_failures: set[str] = set()
        while True:
            current_status = executor.load_status()
            current_state = current_status.get("overall_state")
            retryable_steps = executor.failed_steps(current_status)
            should_offer_retry = current_state in {
                ExecutionState.FAILED.value,
                ExecutionState.INTERRUPTED.value,
            } or (
                current_state == ExecutionState.COMPLETED_WITH_WARNINGS.value
                and bool(retryable_steps)
                and (retry_failed or not non_interactive)
            )
            if should_offer_retry:
                if not retryable_steps:
                    status = current_status
                    break
                failed_step = retryable_steps[0]
                if non_interactive and not retry_failed:
                    adapter.write(
                        "ARKHE-BATCH-FAILED: existing failure was preserved. "
                        "Use --retry-failed after correcting the cause."
                    )
                    status = current_status
                    break
                if non_interactive and failed_step in retried_failures:
                    adapter.write(
                        "ARKHE-BATCH-FAILED: the same corrected step failed "
                        "again; stopped without an automatic retry loop."
                    )
                    status = current_status
                    break
                if non_interactive:
                    retried_step = executor.retry_failed_step(failed_step)
                    retried_failures.add(retried_step)
                else:
                    failed_record = current_status["steps"][failed_step]
                    decision = adapter.failed_workflow_menu(
                        failed_step,
                        str(failed_record.get("message") or ""),
                    )
                    if decision == "dashboard":
                        adapter.write(
                            "Returned to project home; run and failure records were preserved."
                        )
                        status = current_status
                        break
                    retried_step = executor.retry_failed_step(failed_step)
                adapter.write(
                    f"Retrying from {retried_step}; completed prerequisites will not rerun."
                )
            status = executor.run()
            result_state = status.get("overall_state")
            result_retryable = tuple(
                step
                for step in executor.failed_steps(status)
                if step not in retried_failures
            )
            if result_state not in {
                ExecutionState.FAILED.value,
                ExecutionState.INTERRUPTED.value,
                ExecutionState.COMPLETED_WITH_WARNINGS.value,
            } or (
                result_state == ExecutionState.COMPLETED_WITH_WARNINGS.value
                and (
                    not result_retryable
                    or (non_interactive and not retry_failed)
                )
            ):
                break
            if non_interactive:
                if retry_failed and result_retryable:
                    continue
                break
        _refresh_finalized_publication_report(
            store,
            selected_run,
            workflow,
            status,
            adapter,
        )
        try:
            refreshed_registry = workflow_artifacts.discover_project_artifacts(
                store,
                selected_run.run_id,
                include_historical_runs=True,
            )
            refreshed_registry.save()
            refreshed_registry.write_indexes()
        except (
            OSError,
            ValueError,
            workflow_artifacts.ArtifactRegistryError,
        ) as error:
            adapter.write(
                "Artifact registry refresh failed; outputs will not be reusable: "
                + str(error)
            )
        state = str(status.get("overall_state") or "unknown")
        adapter.write(f"Workflow state: {state}")
        return status
    finally:
        ACTIVE_WORKFLOW_DEFAULTS = None
        ACTIVE_WORKFLOW_ARTIFACT_PATHS = {}
        ACTIVE_RESOLVED_WORKFLOW = None
def run_project_menu(
    store: project_storage.ProjectStore,
    adapter: launcher_cli.ConsoleAdapter,
    run_mode: launcher_cli.RunMode = "semi_auto",
    initial_run: project_storage.ProjectRun | None = None,
    resume_immediately: bool = False,
) -> None:
    """Run one project dashboard and dispatch semi/full-auto tasks."""
    selected_run = initial_run
    selected_is_new = False
    session_started = False
    workflow_lock: ProjectWorkflowLock | None = None
    selected_resolved_workflow: ResolvedWorkflow | None = None

    def effective_run_mode() -> launcher_cli.RunMode:
        """Honor the mode stored with an existing run when it is resumed."""
        if selected_run is not None and selected_run.config is not None:
            saved = str(selected_run.config.overrides.get("run_mode", "")).strip()
            if saved == "full_auto":
                return "full_auto"
            if saved == "semi_auto":
                return "semi_auto"
        return run_mode

    def finish_session() -> None:
        nonlocal session_started, workflow_lock
        if not session_started:
            return
        try:
            finalize_manifest()
        finally:
            session_started = False
            if workflow_lock is not None:
                workflow_lock.release()
                workflow_lock = None

    def start_session() -> bool:
        nonlocal session_started, workflow_lock
        if session_started:
            return True
        if selected_run is None:
            adapter.write(adapter.text("Create a run first. No run is available in this project."))
            return False
        project = store.load()
        candidate_lock = ProjectWorkflowLock(
            store.project_root,
            selected_run.run_id,
            effective_run_mode(),
        )
        try:
            candidate_lock.acquire()
        except ProjectLockError as error:
            adapter.write(adapter.text("Project lock prevented a new task: {}").format(error))
            return False
        context = (
            context_from_created_run(project, selected_run)
            if selected_is_new
            else context_from_saved_run(project, selected_run)
        )
        try:
            activate_project_context(context)
            if project.last_run_id != selected_run.run_id:
                store.update(last_run_id=selected_run.run_id)
            remember_project_safely(store.project_root)
            initialize_active_run_session()
        except Exception:
            candidate_lock.release()
            raise
        workflow_lock = candidate_lock
        session_started = True
        return True

    def run_semi_auto_steps(*, create_on_first_action: bool = False) -> None:
        """Expose the user-facing manual steps without a workflow YAML."""
        nonlocal selected_run, selected_is_new, selected_resolved_workflow
        action_map: dict[str, tuple[str, ...]] = {
            "2": ("2",),
            "3": ("3",),
            "4": ("4",),
            "5": ("5",),
            "6": ("6",),
            "7": ("8",),
            "8": ("10",),
            "9": ("9", "11"),
            "10": ("12",),
            "11": ("13",),
        }
        while True:
            step = adapter.semi_auto_step_menu()
            if step == "0":
                return
            if step == "1":
                project = store.load()
                source = project.input_sources[-1] if project.input_sources else None
                run_project_input_flow(store, adapter, source)
                continue
            if create_on_first_action and selected_run is None:
                project = store.load()
                selected_run = store.create_run(
                    input_dir=project_default_input_dir(project, store.project_root),
                    overrides={"run_mode": "semi_auto", "task_source": "manual_steps"},
                )
                selected_is_new = True
                selected_resolved_workflow = None
                adapter.write(adapter.text("Created run: {}").format(selected_run.run_id))
            if not start_session():
                return
            for action_key in action_map[step]:
                if not execute_pipeline_menu_action(action_key):
                    adapter.write(adapter.text("Step handler unavailable: {}").format(action_key))
                    break

    def run_full_auto_task() -> None:
        """Execute the already confirmed immutable phase 5 task list."""
        nonlocal selected_resolved_workflow
        if selected_run is not None and selected_resolved_workflow is None:
            try:
                selected_resolved_workflow = load_run_workflow(selected_run.run_dir)
            except (OSError, WorkflowSchemaError) as error:
                adapter.write(adapter.text("This run is not a resumable phase 5 automatic task: {}").format(error))
                return
        if not start_session() or selected_run is None or selected_resolved_workflow is None:
            return
        adapter.write(adapter.text("frozen_task_loaded"))
        execute_resolved_workflow(
            store,
            selected_run,
            selected_resolved_workflow,
            adapter,
        )

    def run_selected_mode() -> None:
        try:
            if effective_run_mode() == "semi_auto":
                run_semi_auto_steps()
            else:
                run_full_auto_task()
        finally:
            # A dashboard is an idle state, not an active workflow session.
            # Release the project lock as soon as execution returns here.
            finish_session()

    def create_task(**overrides: object) -> None:
        nonlocal selected_run, selected_is_new, selected_resolved_workflow
        finish_session()
        project = store.load()
        if run_mode == "full_auto":
            target = adapter.analysis_target_menu()
            execution_order: tuple[str, ...] = ()
            custom_steps: tuple[str, ...] = ()
            if target is AnalysisTarget.BOTH_SEQUENTIAL:
                execution_order = adapter.sequential_analysis_order()
            if target is AnalysisTarget.CUSTOM:
                custom_steps = adapter.custom_analysis_steps()
            saturation_enabled = (
                True
                if target is AnalysisTarget.SATURATION
                else False
                if target is AnalysisTarget.COI_EXPLORATION
                else adapter.saturation_enabled()
            )
            presets: dict[str, str] = {"mafft": adapter.mafft_preset()}
            custom_parameters: dict[str, object] = {}
            if any(gene.gene_name.upper() in {"COI", "COX1"} for gene in project.genes):
                markers = tuple(gene.gene_name for gene in project.genes)
                try:
                    custom_parameters["coi"] = project_coi_settings(store, markers, {})
                except GeneticCodeRequired as error:
                    adapter.write(str(error))
                    custom_parameters["coi"] = project_coi_settings(store, markers, {"genetic_code": ask_genetic_code()})
            needs_iqtree = target in {
                AnalysisTarget.IQTREE_ONLY,
                AnalysisTarget.BOTH_PARALLEL,
                AnalysisTarget.BOTH_SEQUENTIAL,
            } or "iqtree" in custom_steps
            needs_mrbayes = target in {
                AnalysisTarget.MRBAYES_ONLY,
                AnalysisTarget.BOTH_PARALLEL,
                AnalysisTarget.BOTH_SEQUENTIAL,
            } or "mrbayes" in custom_steps
            if needs_iqtree:
                presets["iqtree"] = adapter.iqtree_preset()
                if presets["iqtree"] == "CUSTOM":
                    custom = validate_iqtree_custom(
                        **adapter.iqtree_custom_parameters()
                    )
                    custom_parameters["iqtree"] = preset_to_dict(custom)
            if needs_mrbayes:
                presets["mrbayes"] = adapter.mrbayes_preset()
                if presets["mrbayes"] == "CUSTOM":
                    custom = validate_mrbayes_custom(
                        **adapter.mrbayes_custom_parameters()
                    )
                    custom_parameters["mrbayes"] = preset_to_dict(custom)
            proposed_run_id = project_storage.make_run_id(project.project_name)
            selected_result_label = "TEST"
            if needs_mrbayes:
                selected_result_label = str(
                    (custom_parameters.get("mrbayes") or {}).get("result_label")
                    if presets.get("mrbayes") == "CUSTOM"
                    else preset_to_dict(MRBAYES_PRESETS[presets["mrbayes"]]).get("result_label")
                )
            elif needs_iqtree:
                selected_result_label = str(
                    (custom_parameters.get("iqtree") or {}).get("result_label")
                    if presets.get("iqtree") == "CUSTOM"
                    else preset_to_dict(IQTREE_PRESETS[presets["iqtree"]]).get("result_label")
                )
            if needs_mrbayes:
                selected_mrbayes = (
                    dict(custom_parameters.get("mrbayes", {}))
                    if presets.get("mrbayes") == "CUSTOM"
                    else preset_to_dict(MRBAYES_PRESETS[presets["mrbayes"]])
                )
                nruns = int(selected_mrbayes.get("nruns", 2))
                nchains = int(selected_mrbayes.get("nchains", 4))
                mrbayes_path = find_mrbayes_executable()
                try:
                    custom_parameters["mrbayes_resource"] = resolve_mrbayes_execution(
                        mrbayes_path,
                        result_label=selected_result_label,
                        nruns=nruns,
                        nchains=nchains,
                    )
                except MpiToolError as error:
                    if selected_result_label == "TEST":
                        adapter.write(adapter.text("MrBayes resource check failed: {}").format(error))
                        adapter.write(adapter.text("Run 'arkhe tools status' first. No run created."))
                        return
                    decision = adapter.mrbayes_serial_fallback()
                    if decision == "repair":
                        adapter.write(adapter.text("Run 'arkhe tools status' or 'arkhe tools configure-mrbayes' first. No run created."))
                        return
                    if decision == "cancel":
                        adapter.write(adapter.text("Cancelled. No run created."))
                        return
                    try:
                        custom_parameters["mrbayes_resource"] = resolve_mrbayes_execution(
                            mrbayes_path,
                            result_label=selected_result_label,
                            nruns=nruns,
                            nchains=nchains,
                            allow_serial=True,
                        )
                    except MpiToolError as serial_error:
                        adapter.write(adapter.text("Serial MrBayes is also unavailable: {}. No run created.").format(serial_error))
                        return
            rooting_reference = ",".join(project.rooting_reference_taxa)
            source = WorkflowSource.create(
                project.project_id,
                target,
                execution_order=execution_order,
                saturation_enabled=saturation_enabled,
                custom_steps=custom_steps,
                presets=presets,
                custom_parameters=custom_parameters,
                resource_preset=(
                    "AUTO"
                    if target is AnalysisTarget.COI_EXPLORATION
                    else adapter.resource_preset()
                ),
                workflow_name=f"{selected_result_label}_{proposed_run_id}",
                input_source=project.input_sources[-1] if project.input_sources else "project",
                genes=(
                    tuple(
                        gene.gene_name
                        for gene in project.genes
                        if gene.gene_name.upper() in {"COI", "COX1"}
                    )
                    if target is AnalysisTarget.COI_EXPLORATION
                    else tuple(gene.gene_name for gene in project.genes)
                ),
                focal_taxa=project.focal_taxa,
                biological_outgroups=project.biological_outgroups,
                rooting_reference=rooting_reference,
                coi_dataset="UNDECIDED" if saturation_enabled else "COI123",
                result_label=selected_result_label,
            )
            resolved = resolve_phase5_workflow(
                source,
                store,
                proposed_run_id,
                detect_project_capabilities(store),
            )
            selected_pauses = adapter.select_pause_points(available_pause_points(resolved))
            source = replace(
                source,
                pause_points=selected_pauses,
                selected_artifact_ids=resolved.reusable_artifact_ids,
            )
            resolved = resolve_phase5_workflow(
                source,
                store,
                proposed_run_id,
                detect_project_capabilities(store),
            )
            adapter.show_resolved_workflow(resolved)
            if not adapter.yes_no(adapter.text("Create and execute this complete workflow?")):
                adapter.write(adapter.text("Cancelled. No run was created."))
                return
            selected_run = store.create_run(
                run_id=proposed_run_id,
                input_dir=project_default_input_dir(project, store.project_root),
                overrides={
                    "run_mode": run_mode,
                    **overrides,
                    "workflow_source": source.to_dict(),
                    "resolved_parameters": dict(resolved.resolved_parameters),
                },
            )
            write_workflow_documents(
                source,
                resolved,
                store.project_root,
                selected_run.run_dir,
            )
            selected_resolved_workflow = resolved
            selected_is_new = True
            adapter.write(adapter.text("Created run: {}").format(selected_run.run_id))
            run_selected_mode()
            return
        selected_run = store.create_run(
            input_dir=project_default_input_dir(project, store.project_root),
            overrides={"run_mode": run_mode, **overrides},
        )
        selected_is_new = True
        selected_resolved_workflow = None
        adapter.write(adapter.text("Created run: {}").format(selected_run.run_id))
        run_selected_mode()

    try:
        if resume_immediately:
            run_selected_mode()
        while True:
            current_run_id = selected_run.run_id if selected_run is not None else None
            summary = launcher_cli.build_project_menu_summary(store, current_run_id, language=adapter.language)
            choice = adapter.project_menu(summary)
            if choice == "0":
                return
            if choice == "1":
                if selected_run is None or selected_run.run_id not in summary.unfinished_run_ids:
                    unfinished = summary.unfinished_run_ids
                    if not unfinished:
                        adapter.write(adapter.text("No unfinished task to resume."))
                        continue
                    selected_run = store.open_run(unfinished[0])
                    selected_is_new = False
                run_selected_mode()
                continue
            if choice == "a":
                previous_mode = run_mode
                run_mode = "full_auto"
                try:
                    create_task(task_source="guided")
                except launcher_cli.WorkflowSetupCancelled:
                    adapter.write(adapter.text("Setup cancelled. No run created."))
                finally:
                    run_mode = previous_mode
                continue
            if choice == "2":
                if run_mode == "full_auto":
                    try:
                        create_task(task_source="new_analysis")
                    except launcher_cli.WorkflowSetupCancelled:
                        adapter.write(adapter.text("Setup cancelled. No run created."))
                    continue
                finish_session()
                selected_run = None
                selected_is_new = False
                selected_resolved_workflow = None
                run_semi_auto_steps(create_on_first_action=True)
                continue
            if choice == "5":
                show_project_status_and_results(store, current_run_id, adapter)
                continue
            if choice == "6":
                run_id = adapter.choose_run(store.list_runs())
                if run_id is None:
                    continue
                print_run_information(store, run_id)
                continue
            if choice == "7":
                finish_session()
                selected_run = None
                selected_is_new = False
                selected_resolved_workflow = None
                run_project_input_flow(store, adapter)
                continue
            if choice == "8":
                finish_session()
                selected_run = None
                selected_is_new = False
                selected_resolved_workflow = None
                run_project_settings_menu(store, adapter)
                continue
            if choice == "9":
                continue_ids = summary.mrbayes_continue_run_ids
                if not continue_ids:
                    adapter.write(adapter.text("No MrBayes task passed the hash, model and checkpoint checks."))
                    continue
                finish_session()
                selected_run = store.open_run(continue_ids[0])
                selected_is_new = False
                candidate = discover_continue_candidate(selected_run.run_dir)
                if candidate is None:
                    adapter.write(adapter.text("Prerequisites changed. This task can no longer resume."))
                    continue
                adapter.show_mrbayes_continue_candidate(candidate)
                additional = adapter.mrbayes_additional_generations()
                if additional is None:
                    continue
                try:
                    continue_nexus = write_continue_nexus(
                        candidate,
                        additional,
                        expected_nruns=candidate.nruns,
                        expected_nchains=candidate.nchains,
                        expected_model_fingerprint=candidate.model_fingerprint,
                    )
                except MrBayesContinueError as error:
                    adapter.write(adapter.text("MrBayes resume rejected: {}").format(error))
                    continue
                if not start_session():
                    continue
                resource = (ACTIVE_WORKFLOW_DEFAULTS or {}).get("mrbayes_resource", {})
                resource_path = str(resource.get("mrbayes_path") or "") if isinstance(resource, dict) else ""
                executable = resource_path if resource_path and Path(resource_path).is_file() else find_mrbayes_executable()
                if executable is None:
                    adapter.write(adapter.text("MrBayes executable unavailable. User environment unchanged."))
                    continue
                command = [*phase5_mrbayes_command_prefix(executable), continue_nexus.name]
                started_at = datetime.now().astimezone().isoformat(timespec="milliseconds")
                returncode = run_command_streaming(
                    command,
                    continue_nexus.parent,
                    continue_nexus.parent / f"continue_{additional}.log",
                )
                ended_at = datetime.now().astimezone().isoformat(timespec="milliseconds")
                outputs = [
                    path for path in continue_nexus.parent.iterdir()
                    if path.is_file() and path.stat().st_size > 0
                ]
                record_manifest_command(
                    "MrBayes continuation",
                    command,
                    started_at,
                    ended_at,
                    returncode,
                    outputs,
                    probe_tool_version(executable, "-v"),
                )
                assessment = assess_mrbayes_outputs(
                    continue_nexus.parent,
                    5.0,
                    returncode,
                )
                adapter.write(
                    adapter.text("Additional MrBayes run completed.")
                    if assessment.success
                    else adapter.text("Additional MrBayes run failed validation. Check its separate log.")
                )
                finish_session()
                continue
    finally:
        finish_session()


def run_project_menu_resilient(
    store: project_storage.ProjectStore,
    adapter: launcher_cli.ConsoleAdapter,
    run_mode: launcher_cli.RunMode = "semi_auto",
    initial_run: project_storage.ProjectRun | None = None,
    resume_immediately: bool = False,
) -> None:
    """Keep unexpected operation errors inside the currently opened project."""
    selected_run = initial_run
    while True:
        try:
            run_project_menu(
                store,
                adapter,
                run_mode=run_mode,
                initial_run=selected_run,
                resume_immediately=resume_immediately,
            )
            return
        except launcher_cli.ApplicationExitRequested:
            raise
        except Exception as error:
            adapter.write(
                adapter.text("Operation failed: {}: {}").format(type(error).__name__, error)
            )
            adapter.write(
                adapter.text("Project and run state preserved. Returning to the current project home.")
            )
            try:
                selected_run = latest_project_run_or_none(store)
            except (OSError, project_storage.ProjectError, ValueError) as reload_error:
                adapter.write(adapter.text("Cannot reload the project: {}").format(reload_error))
                return
            resume_immediately = False


def run_launcher_advanced_tools(adapter: launcher_cli.ConsoleAdapter) -> None:
    """Run project-level tools that do not belong in the main workflow."""
    while True:
        choice = adapter.advanced_tools_menu()
        if choice == "0":
            return
        if choice == "1":
            store = choose_launcher_project(adapter, adapter.text("Choose a project to audit"))
            if store is not None:
                show_launcher_taxa_audit(store, adapter)
            continue
        if choice == "2":
            store = choose_launcher_project(adapter, adapter.text("Choose a project to inspect"))
            if store is not None:
                print_project_information(store)
                print()
                print_project_runs(store)
            continue
        if choice == "3":
            config = load_phylo_config(SCRIPT_DIR)
            print_phylo_config(config, SCRIPT_DIR)
            update_phylo_config_dialog(config, SCRIPT_DIR)


def run_project_launcher(
    adapter: launcher_cli.ConsoleAdapter | None = None,
) -> None:
    """Run the project launcher without unconditional run creation."""
    console = adapter or launcher_cli.ConsoleAdapter(language=current_language())
    # Preserve the Phase-5 launcher only for callers that explicitly retain
    # its deprecated TreeWeaver registry environment. Normal installations
    # always receive the simplified ARKHE home screen below.
    if os.environ.get("ARKHE_LEGACY_UI", "").strip() == "1":
        _run_legacy_project_launcher(console)
        return
    run_mode: launcher_cli.RunMode = "semi_auto"
    while True:
        current = Path.cwd().resolve()
        project_detected = (current / project_storage.PROJECT_FILE_NAME).is_file()
        if not project_detected:
            try:
                project_detected = project_storage.ProjectStore(
                    current
                ).has_recognizable_legacy_project()
            except (project_storage.ProjectError, OSError):
                project_detected = False
        choice = console.home_menu(current, project_detected)
        if choice == "1":
            from arkhe.analysis_cli import analysis_cli
            analysis_cli(["new"])
            return
        if choice == "p":
            choice = "1"
        if (not project_detected and choice == "5") or (project_detected and choice == "6"):
            console.write(console.text("exited"))
            return
        try:
            if choice == "4":
                from arkhe.environment import inspect_environment, print_environment_report

                report, exit_code = inspect_environment()
                print_environment_report(report, exit_code)
                continue
            if project_detected:
                store = open_launcher_project(current, console)
                if choice == "1":
                    run_project_menu_resilient(store, console, run_mode=run_mode)
                    continue
                if choice == "2":
                    run_project_input_flow(store, console)
                    run_project_menu_resilient(store, console, run_mode=run_mode)
                    continue
                if choice == "3":
                    summary = launcher_cli.build_project_menu_summary(store)
                    if not summary.unfinished_run_ids:
                        console.write(console.text("No analysis to resume in this project."))
                        continue
                    latest = store.open_run(summary.unfinished_run_ids[0])
                    saved_mode = (
                        str(latest.config.overrides.get("run_mode", "semi_auto"))
                        if latest.config is not None else "semi_auto"
                    )
                    run_project_menu_resilient(
                        store,
                        console,
                        run_mode="full_auto" if saved_mode == "full_auto" else "semi_auto",
                        initial_run=latest,
                        resume_immediately=True,
                    )
                    continue
                if choice == "5":
                    other = choose_launcher_project(console, console.text("Open another ARKHE project (including legacy formats)"))
                    if other is not None:
                        run_project_menu_resilient(
                            other,
                            console,
                            run_mode=run_mode,
                            initial_run=latest_project_run_or_none(other),
                        )
                    continue
            if choice == "1":
                request = console.new_project_request(current)
                if request is None:
                    continue
                root = resolve_launcher_project_path(request.project_root)
                store = project_storage.ProjectStore(root)
                project_storage.validate_project_write_access(root)
                input_source = console.input_source_menu()
                if input_source == "0":
                    console.write(console.text("Project creation cancelled. No project files written."))
                    continue
                pending_local_mapping = None
                pending_accession_payload = None
                pending_ncbi_email = None
                pending_fetched_records = None
                pending_candidates = None
                if input_source == "4":
                    pending_local_mapping = console.local_fasta_mapping()
                    if pending_local_mapping is None:
                        console.write(console.text("Project creation cancelled. No project files written."))
                        continue
                    # Read and validate every selected FASTA before project
                    # creation so malformed input cannot leave an empty shell.
                    for source in pending_local_mapping.values():
                        read_standard_input_fasta(
                            resolve_launcher_project_path(source)
                        )
                else:
                    pending_accession_payload = collect_accession_payload(
                        console,
                        input_source,
                    )
                    if pending_accession_payload is None:
                        console.write(console.text("Project creation cancelled. No project files written."))
                        continue
                    pending_ncbi_email = resolve_ncbi_contact_email(console)
                    if pending_ncbi_email is None:
                        console.write(console.text("Project creation cancelled. No project files written."))
                        continue
                    pending_fetched_records = fetch_genbank_records(
                        (
                            request.accession
                            for request in pending_accession_payload[1]
                        ),
                        email=pending_ncbi_email,
                    )
                    if not pending_fetched_records.records:
                        details = "; ".join(
                            f"{accession}: {message}"
                            for accession, message in pending_fetched_records.failures.items()
                        ) or console.text("NCBI returned no records")
                        raise AccessionInputError(
                            console.text("NCBI download failed. Project not created: ") + details
                        )
                    pending_candidates = prepare_accession_candidates(
                        console,
                        pending_accession_payload[1],
                        pending_fetched_records,
                    )
                    if pending_candidates is None:
                        console.write(console.text("Project creation cancelled. No project files written."))
                        continue
                    if not confirm_accession_import_review(
                        console,
                        pending_candidates,
                    ):
                        console.write(console.text("Project not created. No project files written."))
                        continue
                project = store.create(request.project_name)
                remember_project_safely(root)
                console.write(console.text("Project created: {}").format(root))
                source_kind = "local_fasta" if input_source == "4" else "accession"
                run_project_input_flow(
                    store,
                    console,
                    source_kind,
                    accession_method=(input_source if source_kind == "accession" else None),
                    local_mapping=pending_local_mapping,
                    accession_payload=pending_accession_payload,
                    ncbi_email=pending_ncbi_email,
                    prefetched_records=pending_fetched_records,
                    prepared_candidates=pending_candidates,
                    accession_write_confirmed=(pending_candidates is not None),
                )
                run_project_menu_resilient(store, console, run_mode=run_mode)
                continue
            if choice == "2":
                if (current / project_storage.PROJECT_FILE_NAME).is_file():
                    store = open_launcher_project(current, console)
                else:
                    store = choose_launcher_project(console, console.text("Open an existing ARKHE project (including legacy formats)"))
                if store is not None:
                    run_project_menu_resilient(
                        store,
                        console,
                        run_mode=run_mode,
                        initial_run=latest_project_run_or_none(store),
                    )
                continue
            if choice == "3":
                registry = project_storage.ProjectRegistry()
                selected = console.choose_recent_project(
                    launcher_cli.recent_project_choices(registry)
                )
                if selected is None:
                    continue
                store = open_launcher_project(selected, console)
                summary = launcher_cli.build_project_menu_summary(store)
                if not summary.unfinished_run_ids:
                    console.write(console.text("This project has no unfinished analyses."))
                    continue
                selected_run = store.open_run(summary.unfinished_run_ids[0])
                run_project_menu_resilient(
                    store,
                    console,
                    initial_run=selected_run,
                    resume_immediately=True,
                )
        except (
            project_storage.ProjectError,
            taxa_metadata.TaxaError,
            AccessionInputError,
            InputStandardizationError,
            WorkflowBuildError,
            ProjectLockError,
            ProjectScopeError,
            OSError,
            ValueError,
        ) as error:
            console.write(console.text("ARKHE project error: {}").format(error))


def _run_legacy_project_launcher(console: launcher_cli.ConsoleAdapter) -> None:
    """Compatibility UI for existing automated/advanced launcher callers."""
    while True:
        selected_mode = console.run_mode_menu()
        if selected_mode == "0":
            console.write(console.text("exited"))
            return
        run_mode: launcher_cli.RunMode = (
            "semi_auto" if selected_mode == "1" else "full_auto"
        )
        while True:
            choice = console.project_entry_menu()
            if choice == "0":
                break
            try:
                if choice == "1":
                    request = console.new_project_request(default_new_project_parent())
                    if request is None:
                        continue
                    root = resolve_launcher_project_path(request.project_root)
                    input_source = console.input_source_menu()
                    if input_source == "0":
                        console.write(console.text("Project creation cancelled. No project files written."))
                        continue
                    pending_local_mapping = None
                    pending_accession_payload = None
                    pending_ncbi_email = None
                    if input_source in {"2", "4"}:
                        pending_local_mapping = console.local_fasta_mapping()
                        if pending_local_mapping is None:
                            console.write(console.text("Project creation cancelled. No project files written."))
                            continue
                    else:
                        pending_accession_payload = collect_accession_payload(
                            console,
                            input_source,
                        )
                        if pending_accession_payload is None:
                            console.write(console.text("Project creation cancelled. No project files written."))
                            continue
                        pending_ncbi_email = resolve_ncbi_contact_email(console)
                        if pending_ncbi_email is None:
                            console.write(console.text("Project creation cancelled. No project files written."))
                            continue
                    store = project_storage.ProjectStore(root)
                    project = store.create(request.project_name)
                    source_kind = "local_fasta" if input_source in {"2", "4"} else "accession"
                    remember_project_safely(root)
                    console.write(console.text("Project created: {}").format(root))
                    console.write(f"Project ID: {project.project_id}")
                    run_project_input_flow(
                        store,
                        console,
                        source_kind,
                        local_mapping=pending_local_mapping,
                        accession_payload=pending_accession_payload,
                        ncbi_email=pending_ncbi_email,
                    )
                    run_project_menu_resilient(store, console, run_mode=run_mode)
                elif choice == "2":
                    store = choose_launcher_project(console, console.text("Open an existing ARKHE project (including legacy formats)"))
                    if store is not None:
                        run_project_menu_resilient(
                            store,
                            console,
                            run_mode=run_mode,
                            initial_run=latest_project_run_or_none(store),
                        )
                elif choice == "3":
                    selected = console.choose_recent_project(
                        launcher_cli.recent_project_choices(project_storage.ProjectRegistry())
                    )
                    if selected is not None:
                        store = open_launcher_project(selected, console)
                        run_project_menu_resilient(
                            store,
                            console,
                            run_mode=run_mode,
                            initial_run=latest_project_run_or_none(store),
                        )
            except (
                project_storage.ProjectError,
                taxa_metadata.TaxaError,
                AccessionInputError,
                InputStandardizationError,
                WorkflowBuildError,
                ProjectLockError,
                ProjectScopeError,
                OSError,
                ValueError,
            ) as error:
                console.write(console.text("ARKHE project error: {}").format(error))


def _require_writable_directory(path: Path) -> None:
    """Reject a non-writable project candidate before ARKHE creates files."""
    candidate = path.resolve()
    existing = candidate
    while not existing.exists() and existing != existing.parent:
        existing = existing.parent
    if not existing.is_dir() or not os.access(existing, os.W_OK):
        raise project_storage.ProjectError(f"Project directory is not writable: {candidate}")


def run_init_command(arguments: list[str] | None = None) -> project_storage.ProjectStore:
    """Create an ARKHE project in the current (or explicitly supplied) directory."""
    values = list(arguments or ())
    root = Path.cwd().resolve()
    project_name: str | None = None
    while values:
        value = values.pop(0)
        if value in {"--project-root", "--path"} and values:
            root = resolve_launcher_project_path(values.pop(0))
        elif value in {"--name", "--project-name"} and values:
            project_name = values.pop(0)
        else:
            raise project_storage.ProjectError(
                "Use: arkhe init [--project-root PATH] [--name NAME]"
            )
    _require_writable_directory(root)
    console = launcher_cli.ConsoleAdapter(language=current_language())
    if project_name is None:
        project_name = console.prompt(console.text("Enter project name (0 to cancel): "))
    if project_name == "0":
        raise launcher_cli.ApplicationExitRequested("0")
    if not project_name:
        raise project_storage.ProjectError("Project name cannot be empty")
    store = project_storage.ProjectStore(root)
    project = store.create(project_name)
    remember_project_safely(root)
    console.write(console.text("ARKHE project created: {}").format(root))
    return store


def run_open_command(arguments: list[str] | None = None) -> None:
    """Open an existing project without creating a run."""
    values = list(arguments or ())
    if len(values) != 1:
        raise project_storage.ProjectError("Use: arkhe open PATH")
    console = launcher_cli.ConsoleAdapter(language=current_language())
    store = open_launcher_project(values[0], console)
    run_project_menu_resilient(
        store,
        console,
        run_mode="semi_auto",
        initial_run=latest_project_run_or_none(store),
    )


def run_accession_command(arguments: list[str] | None = None) -> int | None:
    """Add accession input to the current project using the mature downloader."""
    values = list(arguments or ())
    root = Path.cwd().resolve()
    if "--non-interactive" not in values and "--batch" not in values:
        if values:
            if len(values) == 2 and values[0] == "--project-root":
                root = resolve_launcher_project_path(values[1])
            else:
                raise project_storage.ProjectError(
                    "Use: arkhe add-accessions [--project-root PATH]"
                )
        store = open_launcher_project(root)
        console = launcher_cli.ConsoleAdapter(language=current_language())
        run_project_input_flow(store, console, "accession")
        return None

    parser = argparse.ArgumentParser(prog="arkhe add-accessions", add_help=False)
    parser.add_argument("--project-root", default=str(root))
    parser.add_argument("--file", required=True)
    parser.add_argument("--email")
    parser.add_argument("--accept-confirmed", action="store_true")
    parser.add_argument("--allow-partial", action="store_true")
    parser.add_argument("--focal-taxon", action="append", default=[])
    parser.add_argument("--non-interactive", "--batch", action="store_true")
    try:
        options = parser.parse_args(values)
    except SystemExit:
        raise project_storage.ProjectError(
            "Use: arkhe add-accessions --non-interactive --file FILE "
            "[--project-root PATH] --accept-confirmed [--email EMAIL] "
            "[--allow-partial] [--focal-taxon TAXON_ID]"
        ) from None
    if not options.accept_confirmed:
        raise AccessionInputError(
            "Batch import requires --accept-confirmed; review records remain "
            "unapproved by default"
        )
    root = resolve_launcher_project_path(options.project_root)
    store = open_launcher_project(root)
    console = NonInteractiveConsoleAdapter()
    source = Path(options.file).expanduser().resolve()
    requests = read_accession_file(source)
    original_text = source.read_text(encoding="utf-8-sig")
    requested_focals = tuple(
        dict.fromkeys(
            str(value).strip()
            for value in options.focal_taxon
            if str(value).strip()
        )
    )
    declared_taxa = {
        request.taxon_id: request.role
        for request in requests
        if request.taxon_id
    }
    unknown_focals = tuple(
        taxon_id
        for taxon_id in requested_focals
        if taxon_id not in declared_taxa
    )
    if unknown_focals:
        raise AccessionInputError(
            "--focal-taxon must match an explicit taxon_id in the accession table: "
            + ", ".join(unknown_focals)
        )
    focal_outgroups = tuple(
        taxon_id
        for taxon_id in requested_focals
        if declared_taxa.get(taxon_id) == "outgroup"
    )
    if focal_outgroups:
        raise AccessionInputError(
            "A focal taxon cannot also be an outgroup: "
            + ", ".join(focal_outgroups)
        )
    email = (
        str(options.email or "").strip()
        or os.environ.get("ARKHE_NCBI_EMAIL", "").strip()
        or os.environ.get("NCBI_EMAIL", "").strip()
        or user_configuration.configured_ncbi_email()
    )
    if not user_configuration.valid_email(email):
        raise AccessionInputError(
            "A valid NCBI contact email is required via --email, "
            "ARKHE_NCBI_EMAIL, or 'arkhe config set-email'"
        )
    fetched = fetch_genbank_records(
        (request.accession for request in requests),
        email=email,
    )
    candidates = prepare_accession_candidates(
        console,
        requests,
        fetched,
        target_clade=store.load().target_clade,
    )
    if candidates is None:
        raise AccessionInputError("Accession candidate preparation was cancelled")
    unresolved = tuple(
        candidate
        for candidate in candidates
        if candidate.status.value != "CONFIRMED"
    )
    if unresolved and not options.allow_partial:
        paths = write_accession_audit(
            store.project_root,
            original_text,
            candidates,
        )
        raise AccessionInputError(
            f"{len(unresolved)} accession candidate(s) require review or failed; "
            f"no formal FASTA was written. Audit: {paths['lookup']}"
        )
    completed = run_project_input_flow(
        store,
        console,
        "accession",
        accession_payload=(original_text, requests),
        ncbi_email=email,
        prefetched_records=fetched,
        prepared_candidates=candidates,
        accession_write_confirmed=True,
        non_interactive=True,
    )
    if not completed:
        raise AccessionInputError("No confirmed accession sequence was imported")
    if requested_focals:
        metadata = taxa_metadata.read_taxa_tsv(store.taxon_metadata_path())
        taxa_metadata.write_taxa_tsv(
            store.taxon_metadata_path(),
            (
                replace(
                    record,
                    focal=(
                        "yes"
                        if record.taxon_id in requested_focals
                        else "no"
                    ),
                )
                for record in metadata.records
            ),
        )
        store.update(focal_taxa=requested_focals)
    confirmed = sum(
        candidate.status.value == "CONFIRMED"
        for candidate in candidates
    )
    console.write(
        f"ARKHE accession import completed: {confirmed} confirmed, "
        f"{len(unresolved)} unresolved."
    )
    return 0


def _modern_project_command_arguments(
    arguments: list[str] | None,
    *,
    usage: str,
    allow_run_id: bool = False,
) -> tuple[Path, str | None]:
    """Parse the deliberately small modern project-command surface."""
    values = list(arguments or ())
    root = Path.cwd().resolve()
    run_id: str | None = None
    while values:
        value = values.pop(0)
        if value == "--project-root" and values:
            root = resolve_launcher_project_path(values.pop(0))
            continue
        if allow_run_id and not value.startswith("-") and run_id is None:
            run_id = value
            continue
        raise project_storage.ProjectError(f"Use: {usage}")
    return root, run_id


def run_current_project_command(arguments: list[str] | None = None) -> None:
    """Open the modern project dashboard without creating a run up front."""
    root, _run_id = _modern_project_command_arguments(
        arguments,
        usage="arkhe run [--project-root PATH]",
    )
    console = launcher_cli.ConsoleAdapter(language=current_language())
    store = open_launcher_project(root, console)
    run_project_menu_resilient(
        store,
        console,
        initial_run=latest_project_run_or_none(store),
    )


class NonInteractiveConsoleAdapter(launcher_cli.ConsoleAdapter):
    """Console output adapter that makes accidental prompts a hard failure."""

    def __init__(self) -> None:
        super().__init__(language=current_language())

    def prompt(self, prompt: str) -> str:
        raise RuntimeError(
            "ARKHE-BATCH-PROMPT: non-interactive execution attempted to prompt: "
            + prompt
        )


def _batch_workflow_needs_mrbayes(source: WorkflowSource) -> bool:
    return source.analysis_target in {
        AnalysisTarget.MRBAYES_ONLY,
        AnalysisTarget.BOTH_PARALLEL,
        AnalysisTarget.BOTH_SEQUENTIAL,
    } or MRBAYES in source.custom_steps


def _prepare_batch_workflow_source(
    source: WorkflowSource,
    *,
    allow_serial_mrbayes: bool,
) -> WorkflowSource:
    """Resolve execution resources before freezing a new batch run."""
    if not _batch_workflow_needs_mrbayes(source):
        return source
    custom = dict(source.custom_parameters)
    if isinstance(custom.get("mrbayes_resource"), dict):
        return source
    preset_id = source.presets.get("mrbayes", "TEST")
    parameters = (
        dict(custom.get("mrbayes", {}))
        if preset_id == "CUSTOM"
        else preset_to_dict(MRBAYES_PRESETS[preset_id])
    )
    result_label = str(parameters.get("result_label") or source.result_label)
    custom["mrbayes_resource"] = resolve_mrbayes_execution(
        find_mrbayes_executable(),
        result_label=result_label,
        nruns=int(parameters.get("nruns", 2)),
        nchains=int(parameters.get("nchains", 4)),
        allow_serial=allow_serial_mrbayes,
    )
    return replace(source, custom_parameters=custom)


def run_noninteractive_command(
    arguments: list[str] | None = None,
    *,
    resume_only: bool = False,
    check_tools: bool = False,
) -> int:
    """Create or resume one immutable workflow without reading stdin."""
    parser = argparse.ArgumentParser(
        prog="arkhe resume" if resume_only else "arkhe run",
        add_help=False,
    )
    parser.add_argument("positional_run_id", nargs="?")
    parser.add_argument("--project-root", default=str(Path.cwd()))
    parser.add_argument("--run-id")
    parser.add_argument("--workflow")
    parser.add_argument("--retry-failed", action="store_true")
    parser.add_argument("--allow-serial-mrbayes", action="store_true")
    parser.add_argument("--non-interactive", "--batch", action="store_true")
    try:
        options = parser.parse_args(list(arguments or ()))
    except SystemExit as error:
        if error.code:
            raise project_storage.ProjectError(
                "Use: arkhe "
                + ("resume [RUN_ID]" if resume_only else "run")
                + " --non-interactive [--project-root PATH] [--run-id RUN_ID] "
                "[--workflow FILE] [--retry-failed] [--allow-serial-mrbayes]"
            ) from None
        return 0
    root = resolve_launcher_project_path(options.project_root)
    store = project_storage.ProjectStore(root)
    project = store.load()
    requested_run_id = options.run_id or options.positional_run_id
    selected_is_new = False
    if options.workflow:
        if resume_only or requested_run_id:
            raise project_storage.ProjectError(
                "--workflow creates a new run and cannot be combined with resume or --run-id"
            )
        source_path = Path(options.workflow).expanduser().resolve()
        source = WorkflowSource.from_dict(
            project_storage.read_json_object(source_path)
        )
        if source.project_id != project.project_id:
            raise WorkflowBuildError(
                "Workflow source belongs to a different project"
            )
        if any(marker.upper() in {"COI", "COX1", "CO1"} for marker in source.genes):
            coi = project_coi_settings(store, source.genes, source.custom_parameters.get("coi", {}))
            source = replace(source, custom_parameters={**source.custom_parameters, "coi": coi})
        source = _prepare_batch_workflow_source(
            source,
            allow_serial_mrbayes=bool(options.allow_serial_mrbayes),
        )
        run_id = project_storage.make_run_id(project.project_name)
        resolved = resolve_phase5_workflow(
            source,
            store,
            run_id,
            detect_project_capabilities(store),
        )
        selected = store.create_run(
            run_id=run_id,
            input_dir=project_default_input_dir(project, store.project_root),
            overrides={
                "run_mode": "full_auto",
                "task_source": "non_interactive_workflow",
                "workflow_source": source.to_dict(),
                "resolved_parameters": dict(resolved.resolved_parameters),
            },
        )
        write_workflow_documents(
            source,
            resolved,
            store.project_root,
            selected.run_dir,
        )
        selected_is_new = True
    else:
        if requested_run_id:
            selected = store.open_run(requested_run_id)
        else:
            summary = launcher_cli.build_project_menu_summary(store)
            if not summary.unfinished_run_ids:
                raise project_storage.ProjectError(
                    "No unfinished full-auto run was found; provide --workflow FILE"
                )
            selected = store.open_run(summary.unfinished_run_ids[0])
        resolved = load_run_workflow(selected.run_dir)

    if check_tools:
        steps = set(resolved.steps)
        status_path = selected.run_dir / "workflow_execution_status.json"
        if status_path.is_file():
            records = project_storage.read_json_object(status_path).get("steps", {})
            finished = {step for step, record in records.items()
                        if record.get("state") in {"COMPLETED", "COMPLETED_WITH_WARNINGS", "SKIPPED"}}
            invalid, _ = _completed_run_invalid_steps(store, selected.run_id, finished) if finished else ((), ())
            if not invalid:
                steps.difference_update(finished)
        node_tools = {MAFFT: "mafft", COI_AWARE_ALIGNMENT: "mafft", CLIPKIT: "clipkit", IQTREE: "iqtree", MRBAYES: "mrbayes"}
        required = {tool for step, tool in node_tools.items() if step in steps}
        if MRBAYES_MODEL in steps:
            models = project.analysis_defaults.get("mrbayes", {}).get("partition_models", {})
            if not resolved.source.genes or not all(models.get(marker) for marker in resolved.source.genes):
                required.add("iqtree")
        resource = resolved.resolved_parameters.get("mrbayes_resource", {})
        missing = []
        for tool in sorted(required):
            pinned = resource.get("mrbayes_path") if tool == "mrbayes" else None
            if not (shutil.which(pinned) if pinned else user_configuration.resolve_tool(tool)):
                missing.append(tool)
        if "mrbayes" in required and resource.get("launcher") and not shutil.which(resource["launcher"]):
            missing.append("MPI launcher")
        if missing:
            print("Preflight: missing required tools: " + ", ".join(missing))
            print("Install the missing tools or configure their paths with 'arkhe config set TOOL PATH'.")
            print("Retry: " + shlex.join(["arkhe", "analysis", "resume", selected.run_id, "--project-root", str(store.project_root), "--retry-failed"]))
            return 4
    adapter = NonInteractiveConsoleAdapter()
    lock = ProjectWorkflowLock(store.project_root, selected.run_id, "full_auto")
    lock.acquire()
    try:
        context = (
            context_from_created_run(project, selected)
            if selected_is_new
            else context_from_saved_run(project, selected)
        )
        activate_project_context(context)
        if project.last_run_id != selected.run_id:
            store.update(last_run_id=selected.run_id)
        initialize_active_run_session()
        try:
            status = execute_resolved_workflow(
                store,
                selected,
                resolved,
                adapter,
                non_interactive=True,
                retry_failed=bool(options.retry_failed),
            )
        finally:
            finalize_manifest()
    finally:
        lock.release()
    state = str(status.get("overall_state") or "")
    failed = [(step, record) for step, record in status.get("steps", {}).items()
              if record.get("state") in {"FAILED", "INTERRUPTED", "BLOCKED_TOOL_MISSING"}]
    if failed or state in {ExecutionState.FAILED.value, ExecutionState.INTERRUPTED.value}:
        for step, record in failed:
            reason = record.get("message") or record["state"]
            if record.get("warnings"):
                reason += ": " + str(record["warnings"][0])
            print(f"Failed step: {step}: {reason}")
        print("Retry: " + shlex.join(["arkhe", "analysis", "resume", selected.run_id,
                                     "--project-root", str(store.project_root), "--retry-failed"]))
        return 4
    if state in {
        ExecutionState.COMPLETED.value,
        ExecutionState.COMPLETED_WITH_WARNINGS.value,
    }:
        return 0
    if state in {
        ExecutionState.WAITING_FOR_APPROVAL.value,
        ExecutionState.WAITING_FOR_SATURATION_RESULT.value,
    }:
        return 3
    return 4


def run_resume_command(arguments: list[str] | None = None) -> None:
    """Resume an unfinished managed run without creating project state."""
    root, requested_run_id = _modern_project_command_arguments(
        arguments,
        usage="arkhe resume [RUN_ID] [--project-root PATH]",
        allow_run_id=True,
    )
    console = launcher_cli.ConsoleAdapter(language=current_language())
    store = open_launcher_project(root, console)
    summary = launcher_cli.build_project_menu_summary(store)
    if requested_run_id is not None:
        selected = store.open_run(requested_run_id)
        run_summary = next(
            (item for item in store.list_runs() if item.run_id == requested_run_id),
            None,
        )
        if run_summary is not None and requested_run_id not in summary.unfinished_run_ids:
            console.write(console.text("not_resumable").format(run_id=requested_run_id, state=run_summary.execution_state))
            return
    else:
        if not summary.unfinished_run_ids:
            console.write(console.text("no_unfinished"))
            return
        selected = store.open_run(summary.unfinished_run_ids[0])
    run_project_menu_resilient(
        store,
        console,
        initial_run=selected,
        resume_immediately=True,
    )


def run_status_command(arguments: list[str] | None = None) -> None:
    """Show the readable project dashboard without writing registry or run state."""
    root, _run_id = _modern_project_command_arguments(
        arguments,
        usage="arkhe status [--project-root PATH]",
    )
    store = project_storage.ProjectStore(root)
    store.load()
    console = launcher_cli.ConsoleAdapter(language=current_language())
    console.show_project_summary(launcher_cli.build_project_menu_summary(store, language=console.language))


def arguments_use_project_launcher(arguments: argparse.Namespace) -> bool:
    """Return true only for a genuinely argument-free interactive launch."""
    return not any(vars(arguments).values())


def _main(argv: list[str] | None = None) -> None:
    """Inspect a project, create a run, or resume a run before opening the menu."""
    arguments = parse_runtime_arguments(argv)
    if arguments.version:
        from arkhe.brand import version_text

        print(version_text())
        return
    if arguments.preflight:
        from arkhe.environment import preflight_cli

        raise SystemExit(preflight_cli())
    if arguments_use_project_launcher(arguments):
        run_project_launcher()
        return
    try:
        if handle_taxa_audit_request(arguments):
            return
        if handle_read_only_project_request(arguments):
            return
        prepare_project_context(arguments=arguments)
    except (
        project_storage.ProjectError,
        taxa_metadata.TaxaError,
        OSError,
        ValueError,
    ) as error:
        print(f"ARKHE project error: {error}", file=sys.stderr)
        raise SystemExit(2) from error
    config = initialize_active_run_session()
    try:
        if arguments.preflight:
            result = run_preflight(config)
            print(f"Preflight status: {result['status']}")
            print(f"Machine-readable report: {PREFLIGHT_JSON_FILE}")
            print(f"Human-readable report: {PREFLIGHT_REPORT_FILE}")
            return
        run_interactive_menu()
    finally:
        finalize_manifest()


def main(argv: list[str] | None = None) -> None:
    """Run ARKHE and handle a global interactive exit without a traceback."""
    try:
        _main(argv)
    except launcher_cli.ApplicationExitRequested:
        print(
            "已退出 ARKHE。"
            if current_language() == SIMPLIFIED_CHINESE
            else "Exited ARKHE."
        )


if __name__ == "__main__":
    main()
