#!/usr/bin/env python3
"""
Command-line runner for a multi-gene phylogenetic analysis pipeline.

The workflow starts from user-prepared FASTA files and provides project setup,
stateful gene configuration, logging, safety prompts, and external-tool runners.
"""

from __future__ import annotations

import logging
import csv
import json
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Callable, Iterable, Literal


BASE_DIR = Path.cwd()
LOG_DIR = BASE_DIR / "logs"
LOG_FILE = LOG_DIR / "pipeline.log"
LAST_ACTION_FILE = LOG_DIR / "last_action.txt"
ENVIRONMENT_CHECK_FILE = LOG_DIR / "environment_check.txt"
PROJECT_STATE_FILE = BASE_DIR / "project_state.json"
PHYLO_CONFIG_FILE = BASE_DIR / "phylo_config.json"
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
ITOL_LABELS_FILE = FINAL_TREE_DIR / "itol_labels.txt"
ITOL_COLORS_FILE = FINAL_TREE_DIR / "itol_colors.txt"
METHOD_SUMMARY_FILE = FINAL_TREE_DIR / "method_summary.txt"
METHODS_SUMMARY_MD_FILE = FINAL_TREE_DIR / "methods_summary.md"
RUN_SUMMARY_JSON_FILE = FINAL_TREE_DIR / "run_summary.json"
METHODS_DRAFT_CN_FILE = FINAL_TREE_DIR / "methods_draft_cn.txt"
METHODS_DRAFT_EN_FILE = FINAL_TREE_DIR / "methods_draft_en.txt"
FINAL_KEEP_DIR = FINAL_TREE_DIR / "final_keep"
DRAFT_WARNING = (
    "Draft only. Please manually check all software versions, models, parameters, "
    "and biological interpretations."
)
FASTA_EXTENSIONS = (".fasta", ".fas", ".fa")
PREFERRED_FASTA_INPUT_DIRS = [
    "00_raw",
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
WSL_MOUNT_PATH_RE = re.compile(r"^/mnt/([A-Za-z])(?:/(.*))?$")
WINDOWS_ABSOLUTE_PATH_RE = re.compile(r"^([A-Za-z]):[\\/](.*)$")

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
    "00_raw",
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
    trimmed_fasta: str = ""
    coi12_fasta: str = ""
    current_status: str = "raw"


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
class MrBayesSettings:
    """User-selected MrBayes run settings."""

    outgroups: list[str]
    ngen: int
    samplefreq: int
    nchains: int
    nruns: int
    burnin: int
    burnin_mode: str
    log_filename: str
    partition_models: tuple[str, ...] = ()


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
class ExternalToolCheck:
    """One external software availability/version check."""

    label: str
    config_key: str
    command: str
    available: bool
    resolved_executable: str
    version: str
    install_package: str
    notes: str = ""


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
    LOG_DIR.mkdir(exist_ok=True)
    logging.basicConfig(
        filename=LOG_FILE,
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    logging.info("Pipeline started")


def log_event(message: str) -> None:
    """Write a message to the pipeline log."""
    logging.info(message)


def summary_path_text(value: object, base_dir: Path = BASE_DIR) -> str:
    """Format paths compactly for last-action summaries."""
    if isinstance(value, Path):
        try:
            return value.resolve().relative_to(Path(base_dir).resolve()).as_posix()
        except (OSError, ValueError):
            return str(value)
    return str(value)


def summary_list(value: object | Iterable[object] | None, base_dir: Path = BASE_DIR) -> list[str]:
    """Normalize last-action list fields."""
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
    LAST_ACTION_FILE.write_text(format_last_action_summary(last_action_summary), encoding="utf-8", newline="\n")
    log_event(
        f"Last action updated: step={step_name}; status={status}; "
        f"action={action}; last_action_file={LAST_ACTION_FILE}"
    )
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


def normalize_platform_path_text(raw_path: str) -> str:
    """Normalize quoted, WSL, and Windows path text for the current platform."""
    cleaned = strip_surrounding_quotes(raw_path)
    wsl_match = WSL_MOUNT_PATH_RE.match(cleaned)
    if os.name == "nt" and wsl_match:
        drive = wsl_match.group(1).upper()
        remainder = (wsl_match.group(2) or "").replace("/", "\\")
        return f"{drive}:\\" + remainder if remainder else f"{drive}:\\"

    windows_match = WINDOWS_ABSOLUTE_PATH_RE.match(cleaned)
    if os.name != "nt" and windows_match:
        drive = windows_match.group(1).lower()
        remainder = windows_match.group(2).replace("\\", "/")
        return f"/mnt/{drive}/{remainder}"

    return cleaned


def resolve_input_path(raw_path: str, base_dir: Path = BASE_DIR) -> Path:
    """Resolve a user-entered path relative to the project directory."""
    path = Path(normalize_platform_path_text(raw_path)).expanduser()
    if not path.is_absolute():
        path = Path(base_dir) / path
    return path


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


TOOL_REQUIREMENTS: tuple[dict[str, object], ...] = (
    {
        "label": "MAFFT",
        "config_key": "mafft_command",
        "default_command": "mafft",
        "install_package": "mafft",
        "version_probes": (("--version",), ("--help",)),
    },
    {
        "label": "ClipKIT / trimming",
        "config_key": "trim_command",
        "default_command": "clipkit",
        "install_package": "clipkit",
        "version_probes": (("--version",),),
    },
    {
        "label": "IQ-TREE",
        "config_key": "iqtree_command",
        "default_command": "iqtree2",
        "install_package": "iqtree",
        "version_probes": (("--version",), ("-version",), ("-h",)),
    },
    {
        "label": "MrBayes",
        "config_key": "mrbayes_command",
        "default_command": "mb",
        "install_package": "mrbayes",
        "version_probes": (("--version",), ("-v",), ("-h",)),
    },
)


def resolve_executable_display(command_text: str) -> str:
    """Return the resolved executable path or a not-found marker."""
    parts = split_command_text(command_text)
    if not parts:
        return "not configured"
    executable = parts[0]
    executable_path = Path(executable).expanduser()
    if executable_path.is_absolute() or "/" in executable or "\\" in executable:
        return str(executable_path) if executable_path.is_file() else "not found"
    resolved = shutil.which(executable)
    return resolved or "not found"


def first_nonempty_line(text: str, limit: int = 300) -> str:
    """Return the first useful output line from a version command."""
    for line in text.splitlines():
        stripped = line.strip()
        if stripped:
            return stripped[:limit]
    return "not reported"


def capture_command_output(command: list[str], timeout_seconds: int = 15) -> tuple[int | None, str]:
    """Run a short non-interactive command and capture combined stdout/stderr."""
    try:
        completed = subprocess.run(
            command,
            text=True,
            capture_output=True,
            check=False,
            timeout=timeout_seconds,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        return None, str(exc)
    return completed.returncode, f"{completed.stdout}\n{completed.stderr}".strip()


def detect_tool_version(command_text: str, version_probes: Iterable[Iterable[str]]) -> str:
    """Try several common version/help probes and return a compact version line."""
    if not command_is_available(command_text):
        return "not available"
    base_command = split_command_text(command_text)
    for probe in version_probes:
        command = [*base_command, *probe]
        _returncode, output = capture_command_output(command)
        line = first_nonempty_line(output)
        if line and line != "not reported":
            return line
    return "not reported"


def check_external_tool(requirement: dict[str, object], config: dict[str, str]) -> ExternalToolCheck:
    """Check one configured external software command."""
    label = str(requirement["label"])
    config_key = str(requirement["config_key"])
    default_command = str(requirement["default_command"])
    command = str(config.get(config_key) or default_command)
    available = command_is_available(command)
    version_probes = requirement.get("version_probes", ())
    version = detect_tool_version(command, version_probes)
    notes = ""
    if label == "IQ-TREE" and not available:
        fallback = find_iqtree_executable()
        if fallback:
            command = fallback
            available = True
            version = detect_tool_version(command, version_probes)
            notes = "Using detected fallback IQ-TREE command."
    return ExternalToolCheck(
        label=label,
        config_key=config_key,
        command=command,
        available=available,
        resolved_executable=resolve_executable_display(command),
        version=version,
        install_package=str(requirement["install_package"]),
        notes=notes,
    )


def check_optional_command(command_name: str) -> dict[str, str]:
    """Check optional server/package-manager helper commands."""
    resolved = shutil.which(command_name)
    return {
        "command": command_name,
        "available": "yes" if resolved else "no",
        "path": resolved or "not found",
    }


def check_module_system() -> dict[str, str]:
    """Detect common HPC module-system hints."""
    modulecmd = shutil.which("modulecmd")
    module_home = os.environ.get("MODULESHOME", "")
    available = "yes" if modulecmd or module_home else "unknown"
    path = modulecmd or module_home or "module is often a shell function; try `module avail` on the server"
    return {"command": "module", "available": available, "path": path}


def collect_environment_check_data(base_dir: Path = BASE_DIR) -> dict[str, object]:
    """Collect Python, tool, server, and package-manager checks."""
    config = load_phylo_config(base_dir)
    tool_checks = [check_external_tool(requirement, config) for requirement in TOOL_REQUIREMENTS]
    optional_commands = [
        check_optional_command("mamba"),
        check_optional_command("conda"),
        check_optional_command("sbatch"),
        check_optional_command("srun"),
        check_optional_command("mpirun"),
        check_optional_command("mpiexec"),
        check_module_system(),
    ]
    return {
        "checked_at": datetime.now().isoformat(timespec="seconds"),
        "base_dir": Path(base_dir),
        "python_executable": sys.executable,
        "python_version": platform.python_version(),
        "platform": platform.platform(),
        "os_name": os.name,
        "config_path": Path(base_dir) / PHYLO_CONFIG_FILE.name,
        "config": config,
        "tools": tool_checks,
        "optional_commands": optional_commands,
    }


def format_environment_check_report(data: dict[str, object]) -> str:
    """Format environment check data for screen and logs/environment_check.txt."""
    tools = data.get("tools", [])
    optional_commands = data.get("optional_commands", [])
    config = data.get("config", {})
    lines = [
        "TreeWeaver environment check",
        "",
        f"检查时间: {data.get('checked_at')}",
        f"项目目录: {data.get('base_dir')}",
        f"Python: {data.get('python_version')} ({data.get('python_executable')})",
        f"系统: {data.get('platform')}",
        f"配置文件: {data.get('config_path')}",
        "",
        "路径/命令配置:",
    ]
    if isinstance(config, dict):
        for key, value in config.items():
            lines.append(f"- {key}: {value}")
    lines.extend(["", "必需软件:"])
    if isinstance(tools, list):
        for item in tools:
            if not isinstance(item, ExternalToolCheck):
                continue
            status = "OK" if item.available else "缺失"
            lines.extend(
                [
                    f"- {item.label}: {status}",
                    f"  command: {item.command}",
                    f"  resolved: {item.resolved_executable}",
                    f"  version/help: {item.version}",
                ]
            )
            if item.notes:
                lines.append(f"  note: {item.notes}")
    lines.extend(["", "服务器/安装辅助命令:"])
    if isinstance(optional_commands, list):
        for item in optional_commands:
            if isinstance(item, dict):
                lines.append(f"- {item['command']}: {item['available']} ({item['path']})")
    lines.extend(
        [
            "",
            "提示:",
            "- 在 Linux 学校服务器上，优先使用 module load 或 conda/mamba 用户环境，不要尝试 sudo 安装。",
            "- 不要在 login node 上直接跑 IQ-TREE/MrBayes 长任务；应按学校规则用 sbatch/qsub/srun 等提交。",
            "- 如果要安装，建议先把本报告发给老师、师兄师姐或服务器管理员确认。",
            "",
        ]
    )
    return "\n".join(lines)


def missing_required_tools(data: dict[str, object]) -> list[ExternalToolCheck]:
    """Return missing required external tools from an environment check."""
    tools = data.get("tools", [])
    if not isinstance(tools, list):
        return []
    return [item for item in tools if isinstance(item, ExternalToolCheck) and not item.available]


def find_conda_like_installer() -> str | None:
    """Prefer mamba for speed, then conda."""
    for command_name in ("mamba", "conda"):
        if shutil.which(command_name):
            return command_name
    return None


def unique_install_packages(tool_checks: Iterable[ExternalToolCheck]) -> list[str]:
    """Return package names for missing tools without duplicates."""
    packages: list[str] = []
    for check in tool_checks:
        if check.install_package not in packages:
            packages.append(check.install_package)
    return packages


def build_conda_install_command(
    installer: str,
    packages: list[str],
    mode: Literal["current", "create"],
    env_name: str = "phylo",
) -> list[str]:
    """Build a mamba/conda install command for missing phylogeny tools."""
    if mode == "current":
        return [installer, "install", "-c", "conda-forge", "-c", "bioconda", *packages, "-y"]
    if mode == "create":
        return [installer, "create", "-n", env_name, "-c", "conda-forge", "-c", "bioconda", "python=3.11", *packages, "-y"]
    raise ValueError(f"Unsupported install mode: {mode}")


def print_install_suggestions(packages: list[str], installer: str | None) -> None:
    """Print safe installation suggestions without executing them."""
    package_text = " ".join(packages)
    print("\n可选安装建议")
    print("优先建议：先在服务器上试 `module avail mafft iqtree mrbayes`，有模块就用 module load。")
    print("如果学校允许 conda/mamba，建议装在自己的 home 目录或自己的 conda 环境里。")
    print("\n可复制命令示例:")
    print("module avail mafft")
    print("module avail iqtree")
    print("module avail mrbayes")
    if installer:
        print(format_command(build_conda_install_command(installer, packages, "current")))
        print(format_command(build_conda_install_command(installer, packages, "create")))
    else:
        print(f"conda install -c conda-forge -c bioconda {package_text} -y")
        print(f"conda create -n phylo -c conda-forge -c bioconda python=3.11 {package_text} -y")


def prompt_and_maybe_install_missing_tools(missing_tools: list[ExternalToolCheck]) -> list[Path]:
    """Offer optional installation commands and run only after explicit confirmation."""
    if not missing_tools:
        print("\n必需软件都检测到了，不需要安装。")
        return []

    packages = unique_install_packages(missing_tools)
    installer = find_conda_like_installer()
    print("\n检测到缺失的软件:")
    for check in missing_tools:
        print(f"- {check.label}: {check.command}")
    print_install_suggestions(packages, installer)

    if not ask_yes_no("是否现在尝试用 conda/mamba 安装缺失软件?", default=False):
        print("已跳过安装。")
        return []
    if installer is None:
        print("当前没有检测到 conda 或 mamba。请先安装/加载 conda，或联系服务器管理员。")
        return []

    print("\n安装方式")
    print("A. 安装到当前已激活的 conda/mamba 环境")
    print("B. 新建 conda 环境 phylo 并安装")
    print("C. 取消安装")
    while True:
        answer = input("请选择 [A/B/C]: ").strip().lower()
        if answer in {"", "c", "cancel"}:
            print("已取消安装。")
            return []
        if answer in {"a", "current"}:
            command = build_conda_install_command(installer, packages, "current")
            break
        if answer in {"b", "create", "new"}:
            env_name = input("环境名 [phylo]: ").strip() or "phylo"
            command = build_conda_install_command(installer, packages, "create", env_name)
            break
        print("请输入 A、B 或 C。")

    command_text = format_command(command)
    print("\n即将执行安装命令:")
    print(command_text)
    print("注意：这可能下载软件并修改你的 conda 环境；服务器上请确认这符合实验室/学校规则。")
    if not ask_yes_no("确认执行这个安装命令?", default=False):
        print("未执行安装命令。")
        return []

    LOG_DIR.mkdir(parents=True, exist_ok=True)
    install_log = LOG_DIR / "software_install.log"
    print("\n开始安装，完整输出会写入:")
    print(install_log)
    returncode = run_command_streaming(command, BASE_DIR, install_log)
    print(f"\n安装命令结束，return code: {returncode}")
    return [install_log]


def detect_default_iqtree_command() -> str:
    """Return a detected IQ-TREE command name, falling back to iqtree2 for display."""
    for executable in ("iqtree3", "iqtree2", "iqtree"):
        if shutil.which(executable):
            return executable
    return "iqtree2"


def default_phylo_config(base_dir: Path = BASE_DIR) -> dict[str, str]:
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


def load_phylo_config(base_dir: Path = BASE_DIR) -> dict[str, str]:
    """Load phylo_config.json, merging missing keys with safe defaults."""
    config_path = Path(base_dir) / PHYLO_CONFIG_FILE.name
    config = default_phylo_config(base_dir)
    if not config_path.is_file():
        return config
    try:
        raw_config = json.loads(config_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return config
    if isinstance(raw_config, dict):
        for key in config:
            value = raw_config.get(key)
            if value is not None and str(value).strip():
                config[key] = str(value).strip()
    return config


def write_phylo_config(config: dict[str, str], base_dir: Path = BASE_DIR) -> Path:
    """Write phylo_config.json without changing analysis outputs."""
    config_path = Path(base_dir) / PHYLO_CONFIG_FILE.name
    config_path.write_text(
        json.dumps(config, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    return config_path


def get_configured_tool_command(tool_key: str, default_command: str, base_dir: Path = BASE_DIR) -> str:
    """Return a configured external tool command, or a conservative default."""
    config = load_phylo_config(base_dir)
    value = str(config.get(tool_key, "")).strip()
    return value or default_command


def format_config_path_status(path_text: str, expect_dir: bool = False) -> str:
    """Format path existence for the configuration confirmation screen."""
    path = resolve_input_path(path_text)
    if expect_dir:
        return "存在" if path.is_dir() else "未找到"
    return "存在" if path.exists() else "未找到"


def format_command_status(command_text: str) -> str:
    """Format external command availability for the configuration screen."""
    return "可用" if command_is_available(command_text) else "未检测到"


def print_phylo_config(config: dict[str, str], base_dir: Path = BASE_DIR) -> None:
    """Show the current saved path/tool configuration before the main menu."""
    print("\n当前路径与外部软件配置")
    print(f"1. raw FASTA 文件夹: {config['raw_fasta_dir']} [{format_config_path_status(config['raw_fasta_dir'], True)}]")
    print(f"2. 输出文件夹/项目根目录: {config['output_dir']} [{format_config_path_status(config['output_dir'], True)}]")
    print(f"3. MAFFT 路径或命令: {config['mafft_command']} [{format_command_status(config['mafft_command'])}]")
    print(f"4. trim 工具路径或命令: {config['trim_command']} [{format_command_status(config['trim_command'])}]")
    print(f"5. IQ-TREE 路径或命令: {config['iqtree_command']} [{format_command_status(config['iqtree_command'])}]")
    print(f"6. MrBayes 路径或命令: {config['mrbayes_command']} [{format_command_status(config['mrbayes_command'])}]")
    print("其他项目配置:")
    print(f"- project_state.json: {Path(base_dir) / PROJECT_STATE_FILE.name}")
    print(f"- logs 文件夹: {Path(base_dir) / 'logs'}")
    print(f"- 拼接输出: {Path(base_dir) / '06_concat'}")
    print(f"- IQ-TREE 输出: {Path(base_dir) / '07_iqtree'}")
    print(f"- MrBayes 输出: {Path(base_dir) / '08_mrbayes'}")


def prompt_config_directory(
    label: str,
    current_value: str,
    base_dir: Path = BASE_DIR,
    allow_create: bool = False,
) -> str:
    """Prompt for a directory path and optionally create it."""
    while True:
        raw_answer = input(f"{label} [{current_value}]: ").strip()
        candidate_text = strip_surrounding_quotes(raw_answer) or current_value
        if not candidate_text:
            print("路径不能为空，请重新输入。")
            continue
        candidate_path = resolve_input_path(candidate_text, base_dir)
        if candidate_path.is_dir():
            return str(candidate_path)
        if candidate_path.exists() and not candidate_path.is_dir():
            print(f"这个路径存在，但不是文件夹: {candidate_path}")
            continue
        print(f"文件夹不存在: {candidate_path}")
        if allow_create and ask_yes_no("是否创建这个输出文件夹?", default=True):
            candidate_path.mkdir(parents=True, exist_ok=True)
            print(f"已创建: {candidate_path}")
            return str(candidate_path)
        print("请重新输入，或直接按 Enter 使用当前值。")


def prompt_config_command(label: str, current_value: str) -> str:
    """Prompt for an external tool path/command without requiring it to be installed."""
    while True:
        raw_answer = input(f"{label} [{current_value}]: ").strip()
        candidate = strip_surrounding_quotes(raw_answer) or current_value
        if not candidate:
            print("命令不能为空，请重新输入。")
            continue
        if command_is_available(candidate):
            return candidate
        print(f"未检测到这个命令或路径: {candidate}")
        print("如果你还没有安装该软件，可以先保留这个命令；真正运行该步骤时脚本会再次给出清楚提示。")
        if ask_yes_no("是否仍然保存这个命令?", default=True):
            return candidate


def update_single_phylo_config_value(config: dict[str, str], base_dir: Path = BASE_DIR) -> dict[str, str]:
    """Let the user update one saved path/tool setting."""
    editable = {
        "1": ("raw_fasta_dir", "raw FASTA 文件夹", "dir"),
        "2": ("output_dir", "输出文件夹/项目根目录", "output_dir"),
        "3": ("mafft_command", "MAFFT 路径或命令", "command"),
        "4": ("trim_command", "trim 工具路径或命令", "command"),
        "5": ("iqtree_command", "IQ-TREE 路径或命令", "command"),
        "6": ("mrbayes_command", "MrBayes 路径或命令", "command"),
    }
    print("\n选择要修改的路径/命令")
    for number, (_key, label, _kind) in editable.items():
        print(f"{number}. {label}")
    print("B. 返回确认界面")
    while True:
        answer = input("请输入编号: ").strip().lower()
        if answer in {"b", "back", ""}:
            return config
        item = editable.get(answer)
        if item is None:
            print("请输入 1-6，或 B 返回。")
            continue
        key, label, kind = item
        if kind == "command":
            config[key] = prompt_config_command(label, config[key])
        else:
            config[key] = prompt_config_directory(label, config[key], base_dir, allow_create=(kind == "output_dir"))
        write_phylo_config(config, base_dir)
        print("已保存配置。")
        return config


def refill_all_phylo_config_values(config: dict[str, str], base_dir: Path = BASE_DIR) -> dict[str, str]:
    """Ask for all saved paths/tool commands again."""
    print("\n重新填写全部路径/命令。直接按 Enter 可保留当前值。")
    config["raw_fasta_dir"] = prompt_config_directory("raw FASTA 文件夹", config["raw_fasta_dir"], base_dir)
    config["output_dir"] = prompt_config_directory("输出文件夹/项目根目录", config["output_dir"], base_dir, allow_create=True)
    config["mafft_command"] = prompt_config_command("MAFFT 路径或命令", config["mafft_command"])
    config["trim_command"] = prompt_config_command("trim 工具路径或命令", config["trim_command"])
    config["iqtree_command"] = prompt_config_command("IQ-TREE 路径或命令", config["iqtree_command"])
    config["mrbayes_command"] = prompt_config_command("MrBayes 路径或命令", config["mrbayes_command"])
    write_phylo_config(config, base_dir)
    print("全部配置已保存。")
    return config


def update_phylo_config_dialog(config: dict[str, str], base_dir: Path = BASE_DIR) -> dict[str, str]:
    """Enter the path update dialog instead of quitting on a no answer."""
    while True:
        print("\n更新文件路径/外部命令")
        print("1. 修改单个路径或命令")
        print("2. 重新填写全部路径和命令")
        print("B. 返回配置确认")
        answer = input("请选择 [1/2/B]: ").strip().lower()
        if answer in {"1", "single"}:
            return update_single_phylo_config_value(config, base_dir)
        if answer in {"2", "all"}:
            return refill_all_phylo_config_values(config, base_dir)
        if answer in {"", "b", "back"}:
            return config
        print("请输入 1、2 或 B。")


def confirm_or_update_phylo_config(base_dir: Path = BASE_DIR) -> dict[str, str]:
    """Confirm saved paths before the menu; n opens an update loop, q exits."""
    config = load_phylo_config(base_dir)
    write_phylo_config(config, base_dir)
    while True:
        print_phylo_config(config, base_dir)
        print("\n是否确认以上配置并继续?")
        print("y = 确认并继续")
        print("n = 修改路径")
        print("q = 退出程序")
        answer = input("请选择 [y/n/q]: ").strip().lower()
        if answer in {"", "y", "yes"}:
            return config
        if answer in {"n", "no"}:
            config = update_phylo_config_dialog(config, base_dir)
            write_phylo_config(config, base_dir)
            continue
        if answer in {"q", "quit", "exit"}:
            print("已退出 TreeWeaver。")
            raise SystemExit(0)
        print("请输入 y、n 或 q。")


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


def display_candidate_path(path: Path, base_dir: Path = BASE_DIR) -> str:
    """Display project-local paths compactly while preserving absolute external paths."""
    try:
        return path.resolve().relative_to(Path(base_dir).resolve()).as_posix()
    except (OSError, ValueError):
        return str(path)


def fasta_candidate_sort_key(path: Path, base_dir: Path = BASE_DIR) -> tuple[int, int, str]:
    """Sort FASTA candidates by preferred project directories, then name."""
    resolved = path.resolve()
    for index, directory_name in enumerate(PREFERRED_FASTA_INPUT_DIRS):
        directory = Path(base_dir) / directory_name
        if path_is_relative_to(resolved, directory):
            try:
                depth = len(resolved.relative_to(directory.resolve()).parts)
            except ValueError:
                depth = 999
            return (index, depth, display_candidate_path(path, base_dir).lower())
    return (len(PREFERRED_FASTA_INPUT_DIRS), 999, display_candidate_path(path, base_dir).lower())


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


def collect_fasta_candidates(search_root: Path | None = None, base_dir: Path = BASE_DIR) -> list[Path]:
    """Find supported FASTA files, preferring standard project input directories."""
    roots = [search_root] if search_root is not None else [Path(base_dir) / name for name in PREFERRED_FASTA_INPUT_DIRS]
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


def find_fasta_candidates_by_filename(filename: str, base_dir: Path = BASE_DIR) -> list[Path]:
    """Find candidate FASTA files in preferred directories by exact filename or stem."""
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


def resolve_fasta_path_request(raw_text: str, base_dir: Path = BASE_DIR) -> tuple[Path | None, list[Path], str]:
    """Resolve one FASTA prompt response or return candidates to show the user."""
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


def print_fasta_candidates(candidates: list[Path], base_dir: Path = BASE_DIR) -> None:
    """Print numbered FASTA candidates for interactive reselection."""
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


def print_path_candidates(candidates: list[Path], base_dir: Path = BASE_DIR) -> None:
    """Print numbered path candidates."""
    if not candidates:
        print("No candidate files were found.")
        return
    for index, path in enumerate(candidates, start=1):
        print(f"{index}. {display_candidate_path(path, base_dir)}")


def prompt_path_recovery_action(
    attempted_path: Path,
    expected_suffix: str | Iterable[str] | None = None,
    search_dirs: Iterable[Path] | None = None,
    base_dir: Path = BASE_DIR,
    allow_quit: bool = True,
) -> tuple[str, list[Path]]:
    """Ask how to recover from a missing or invalid path."""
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
                print("Exiting TreeWeaver.")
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
    base_dir: Path = BASE_DIR,
    search_dirs: Iterable[Path] | None = None,
) -> Path:
    """Prompt for an existing file path with retry, listing, back, and quit options."""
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
                print("Exiting TreeWeaver.")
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
            print("你输入的是文件夹路径，请输入具体文件路径。")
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


def prompt_fasta_path(prompt: str = "Input FASTA path: ", base_dir: Path = BASE_DIR) -> Path:
    """Ask for a FASTA path, supporting ls, cd, folders, quotes, and filename lookup."""
    candidates: list[Path] = []
    current_prompt = prompt
    while True:
        raw_answer = input(current_prompt).strip()
        cleaned_answer = strip_surrounding_quotes(raw_answer)
        if cleaned_answer.lower() in {"b", "back"}:
            log_event("FASTA path prompt returned to previous menu via back command")
            raise PathPromptCancelled("Returned to previous menu.")
        if cleaned_answer.lower() in {"q", "quit", "exit"}:
            print("Exiting TreeWeaver.")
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
            print("你输入的是文件夹路径，请输入具体文件路径。")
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


def ask_existing_fasta_path(prompt: str, base_dir: Path = BASE_DIR) -> Path:
    """Backward-compatible wrapper for the unified FASTA path prompt."""
    return prompt_fasta_path(prompt, base_dir)


def get_project_state_path(base_dir: Path = BASE_DIR) -> Path:
    """Return the project_state.json path for a project directory."""
    return Path(base_dir) / PROJECT_STATE_FILE.name


def path_to_state_value(path: Path | str | None, base_dir: Path = BASE_DIR) -> str:
    """Store project-local paths relative to the project directory."""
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


def state_value_to_path(value: str | Path | None, base_dir: Path = BASE_DIR) -> Path | None:
    """Resolve a path stored in project_state.json."""
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    return resolve_input_path(text, base_dir)


def default_gene_path_values(gene_name: str, base_dir: Path = BASE_DIR) -> dict[str, str]:
    """Return the conventional project paths for a gene."""
    safe_name = safe_filename_component(gene_name)
    return {
        "cleaned_fasta": path_to_state_value(Path(base_dir) / "01_cleaned" / f"{safe_name}_clean.fasta", base_dir),
        "mafft_fasta": path_to_state_value(Path(base_dir) / "02_mafft" / f"{safe_name}_mafft.fasta", base_dir),
        "trimmed_fasta": path_to_state_value(Path(base_dir) / "03_clipkit" / f"{safe_name}_trimmed.fasta", base_dir),
        "coi12_fasta": "",
    }


def project_gene_to_dict(gene: ProjectGene, base_dir: Path = BASE_DIR) -> dict[str, str]:
    """Convert a ProjectGene to the JSON schema."""
    defaults = default_gene_path_values(gene.gene_name, base_dir)
    current_status = gene.current_status if gene.current_status in GENE_STATUS_CHOICES else "raw"
    return {
        "gene_name": gene.gene_name,
        "marker_type": gene.marker_type or infer_marker_type(gene.gene_name),
        "original_fasta": path_to_state_value(gene.original_fasta, base_dir),
        "cleaned_fasta": path_to_state_value(gene.cleaned_fasta or defaults["cleaned_fasta"], base_dir),
        "mafft_fasta": path_to_state_value(gene.mafft_fasta or defaults["mafft_fasta"], base_dir),
        "trimmed_fasta": path_to_state_value(gene.trimmed_fasta or defaults["trimmed_fasta"], base_dir),
        "coi12_fasta": path_to_state_value(gene.coi12_fasta or defaults["coi12_fasta"], base_dir),
        "current_status": current_status,
    }


def project_gene_from_dict(raw_gene: dict[str, object], base_dir: Path = BASE_DIR) -> ProjectGene:
    """Build a ProjectGene from a JSON object, filling missing conventional paths."""
    gene_name = str(raw_gene.get("gene_name") or "").strip()
    defaults = default_gene_path_values(gene_name or "gene", base_dir)
    current_status = str(raw_gene.get("current_status") or "raw").strip()
    if current_status not in GENE_STATUS_CHOICES:
        current_status = "raw"
    marker_type = str(raw_gene.get("marker_type") or infer_marker_type(gene_name)).strip()
    return ProjectGene(
        gene_name=gene_name,
        marker_type=marker_type,
        original_fasta=str(raw_gene.get("original_fasta") or ""),
        cleaned_fasta=str(raw_gene.get("cleaned_fasta") or defaults["cleaned_fasta"]),
        mafft_fasta=str(raw_gene.get("mafft_fasta") or defaults["mafft_fasta"]),
        trimmed_fasta=str(raw_gene.get("trimmed_fasta") or defaults["trimmed_fasta"]),
        coi12_fasta=str(raw_gene.get("coi12_fasta") or ""),
        current_status=current_status,
    )


def normalize_project_state(raw_state: dict[str, object] | None, base_dir: Path = BASE_DIR) -> dict[str, object]:
    """Return a project_state object with all required top-level keys."""
    raw_state = raw_state or {}
    genes: list[dict[str, str]] = []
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


def load_project_state(base_dir: Path = BASE_DIR) -> dict[str, object] | None:
    """Read project_state.json, returning None when it is absent or invalid."""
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


def write_project_state(state: dict[str, object], base_dir: Path = BASE_DIR) -> Path:
    """Write project_state.json and return its path."""
    normalized = normalize_project_state(state, base_dir)
    state_path = get_project_state_path(base_dir)
    state_path.parent.mkdir(parents=True, exist_ok=True)
    state_path.write_text(json.dumps(normalized, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return state_path


def ensure_project_state_file(base_dir: Path = BASE_DIR) -> Path:
    """Create an empty project_state.json if it does not already exist."""
    state = load_project_state(base_dir)
    if state is None:
        state = normalize_project_state({}, base_dir)
    return write_project_state(state, base_dir)


def project_state_has_genes(state: dict[str, object] | None) -> bool:
    """Return True when the state contains at least one configured gene."""
    return bool(state and state.get("genes"))


def project_state_genes(state: dict[str, object], base_dir: Path = BASE_DIR) -> list[ProjectGene]:
    """Return project genes in their configured order."""
    genes: list[ProjectGene] = []
    for raw_gene in state.get("genes", []):
        if isinstance(raw_gene, dict):
            genes.append(project_gene_from_dict(raw_gene, base_dir))
    return genes


def print_gene_configuration_summary(state: dict[str, object], base_dir: Path = BASE_DIR) -> None:
    """Show the current project gene configuration."""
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
        if gene.trimmed_fasta:
            print(f"   trimmed: {gene.trimmed_fasta}")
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


def collect_project_genes_interactively(base_dir: Path = BASE_DIR) -> list[ProjectGene]:
    """Collect the ordered gene configuration for project_state.json."""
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
                current_status=current_status,
            )
        )
    validate_unique_gene_names([GeneFastaInput(gene.gene_name, Path(gene.original_fasta or gene.gene_name)) for gene in genes])
    return genes


def make_project_state_from_genes(
    genes: list[ProjectGene],
    base_dir: Path = BASE_DIR,
    previous_state: dict[str, object] | None = None,
) -> dict[str, object]:
    """Build a project_state object from ordered genes."""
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


def edit_gene_configuration(base_dir: Path = BASE_DIR, previous_state: dict[str, object] | None = None) -> dict[str, object]:
    """Re-enter the ordered project gene configuration."""
    print("\nEdit gene configuration")
    genes = collect_project_genes_interactively(base_dir)
    state = make_project_state_from_genes(genes, base_dir, previous_state)
    state["last_completed_step"] = previous_state.get("last_completed_step", "") if previous_state else ""
    path = write_project_state(state, base_dir)
    print(f"Project state written: {path}")
    log_event(f"Project gene configuration written: {path}")
    return state


def get_or_create_project_state(base_dir: Path = BASE_DIR) -> dict[str, object]:
    """Load project_state.json, asking once whether to reuse or edit existing genes."""
    state = load_project_state(base_dir)
    if project_state_has_genes(state):
        assert state is not None
        print_gene_configuration_summary(state, base_dir)
        if ask_yes_no("Use existing gene configuration?", default=True):
            return state
        return edit_gene_configuration(base_dir, state)
    print("\nNo project_state.json gene configuration was found.")
    return edit_gene_configuration(base_dir, state)


def update_project_state_last_completed_step(step_key: str, base_dir: Path = BASE_DIR) -> None:
    """Update only last_completed_step in project_state.json."""
    state = load_project_state(base_dir) or normalize_project_state({}, base_dir)
    state["last_completed_step"] = step_key
    write_project_state(state, base_dir)


def update_project_state_outgroup(outgroup: str, base_dir: Path = BASE_DIR) -> None:
    """Persist the outgroup setting when the user provides one."""
    state = load_project_state(base_dir) or normalize_project_state({}, base_dir)
    state["outgroup"] = outgroup
    write_project_state(state, base_dir)


def update_project_gene_fields(
    gene_name: str,
    fields: dict[str, str | Path],
    base_dir: Path = BASE_DIR,
    state: dict[str, object] | None = None,
) -> dict[str, object]:
    """Update one gene entry in project_state.json."""
    state = state or load_project_state(base_dir) or normalize_project_state({}, base_dir)
    updated_genes: list[dict[str, str]] = []
    changed = False
    for raw_gene in state.get("genes", []):
        if not isinstance(raw_gene, dict):
            continue
        gene_dict = project_gene_to_dict(project_gene_from_dict(raw_gene, base_dir), base_dir)
        if gene_dict["gene_name"] == gene_name:
            for key, value in fields.items():
                if key.endswith("_fasta") or key == "original_fasta":
                    gene_dict[key] = path_to_state_value(value, base_dir)
                else:
                    gene_dict[key] = str(value)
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
    base_dir: Path = BASE_DIR,
) -> None:
    """Set current_status for selected genes."""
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
    base_dir: Path = BASE_DIR,
) -> None:
    """Persist an output FASTA path and status for one gene."""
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
    base_dir: Path = BASE_DIR,
) -> None:
    """Print a clear per-step summary before work begins."""
    print("\n" + "=" * 60)
    print(f"[上一步] {previous_step_label(state)}")
    print(f"[当前步骤] {current_step}")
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
    base_dir: Path = BASE_DIR,
    prompt_if_missing: bool = True,
) -> tuple[Path | None, str | None]:
    """Choose the best available FASTA path from one configured gene."""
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
    base_dir: Path = BASE_DIR,
    gene_filter: Callable[[ProjectGene], bool] | None = None,
) -> list[GeneFastaInput]:
    """Build ordered GeneFastaInput objects from project_state.json."""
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


def collect_gene_inputs_from_state(state: dict[str, object], base_dir: Path = BASE_DIR) -> list[GeneInput]:
    """Build ordered GeneInput objects for FASTA QC from project_state.json."""
    gene_inputs: list[GeneInput] = []
    for gene in project_state_genes(state, base_dir):
        input_path = state_value_to_path(gene.original_fasta, base_dir)
        if input_path is None or not input_path.is_file():
            print(f"\nOriginal/input FASTA was not found for {gene.gene_name}: {input_path or 'not configured'}")
            input_path = prompt_fasta_path(f"Original/input FASTA for {gene.gene_name}: ", base_dir)
            update_project_gene_fields(gene.gene_name, {"original_fasta": input_path}, base_dir, state)
        gene_inputs.append(GeneInput(gene.gene_name, input_path, gene.marker_type, gene.current_status))
    return gene_inputs


def banner_inputs_from_gene_fasta_inputs(gene_inputs: list[GeneFastaInput]) -> list[tuple[str, Path]]:
    """Return labeled input files for the step banner."""
    return [(gene_input.gene_name, gene_input.input_path) for gene_input in gene_inputs]


def collect_concatenation_inputs_from_state(
    state: dict[str, object],
    base_dir: Path = BASE_DIR,
) -> list[GeneFastaInput]:
    """Collect concatenation inputs in configured gene order, using COI12 when present."""
    inputs: list[GeneFastaInput] = []
    for gene in project_state_genes(state, base_dir):
        preferred_fields = ["trimmed_fasta", "mafft_fasta", "cleaned_fasta", "original_fasta"]
        if gene.coi12_fasta:
            preferred_fields = ["coi12_fasta", *preferred_fields]
        input_path, source_field = select_gene_path_for_stage(gene, preferred_fields, base_dir)
        if input_path is None or source_field is None:
            continue
        if not input_path.is_file():
            print(f"\nConfigured concatenation FASTA was not found for {gene.gene_name}: {input_path}")
            input_path = prompt_fasta_path(f"Select concatenation FASTA for {gene.gene_name}: ", base_dir)
            update_project_gene_fields(gene.gene_name, {source_field: input_path}, base_dir, state)
        concat_gene_name = gene.gene_name
        if source_field == "coi12_fasta" and gene_name_is_full_coi(gene.gene_name):
            concat_gene_name = "COI12"
        inputs.append(GeneFastaInput(concat_gene_name, input_path))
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
                "record_has_gap": "-" in record.sequence,
                "duplicate_header": header_counts[record.header] > 1,
                "empty_header": not record.header.strip(),
                "header_has_space": any(char.isspace() for char in record.header),
                "header_has_non_ascii": any(ord(char) > 127 for char in record.header),
                "header_has_dangerous_char": bool(DANGEROUS_HEADER_RE.search(record.header)),
                "sequence_has_illegal_char": bool(illegal_chars),
                "illegal_sequence_chars": illegal_chars,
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
    notes_path: Path = SATURATION_NOTES_FILE,
    summary_path: Path = SATURATION_SUMMARY_FILE,
) -> tuple[Path, Path]:
    """Write the manually entered DAMBE TSV and text summary."""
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
    overlap_path: Path = TAXON_OVERLAP_FILE,
    summary_path: Path = TAXON_OVERLAP_SUMMARY_FILE,
) -> tuple[Path, Path, str]:
    """Write taxon overlap TSV and summary text files."""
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
    output_dir: Path = CONCAT_DIR,
) -> dict[str, Path]:
    """Concatenate aligned gene matrices and write all required output files."""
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

    return {
        "fasta": fasta_path,
        "partitions_txt": partitions_txt_path,
        "partitions_nex": partitions_nex_path,
        "info": info_path,
        "missing_data": missing_data_path,
    }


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


def format_mrbayes_block(partitions: list[Partition], settings: MrBayesSettings) -> str:
    """Format the MrBayes command block."""
    if not partitions:
        raise ValueError("At least one partition is required for MrBayes.")

    partition_labels = clean_charset_names_with_suffixes(partition.gene_name for partition in partitions)
    lines = ["begin mrbayes;"]
    if settings.outgroups:
        lines.append(f"    outgroup {' '.join(clean_header(taxon) for taxon in settings.outgroups)};")

    for partition, partition_label in zip(partitions, partition_labels):
        lines.append(f"    charset {partition_label} = {partition.start}-{partition.end};")

    lines.append(f"    partition gene = {len(partitions)}: {', '.join(partition_labels)};")
    lines.append("    set partition = gene;")
    partition_models = list(settings.partition_models)
    for index in range(1, len(partitions) + 1):
        model_args = partition_models[index - 1] if index <= len(partition_models) and partition_models[index - 1] else "nst=6 rates=invgamma"
        lines.append(f"    lset applyto=({index}) {model_args};")
    lines.append("    prset applyto=(all) statefreqpr=dirichlet(1,1,1,1);")
    lines.append(f"    log start filename={quote_nexus_label(settings.log_filename)} replace;")
    lines.append(
        "    mcmcp savebrlens=yes "
        f"ngen={settings.ngen} samplefreq={settings.samplefreq} "
        f"nchains={settings.nchains} nruns={settings.nruns};"
    )
    lines.append("    mcmc;")
    lines.append(f"    sump burnin={settings.burnin};")
    lines.append(f"    sumt contype=allcompat burnin={settings.burnin};")
    lines.append("    log stop;")
    lines.append("end;")
    return "\n".join(lines) + "\n"


def format_mrbayes_summary(
    settings: MrBayesSettings,
    input_matrix: Path,
    partition_file: Path,
    info_file: Path,
    block_file: Path,
    full_nexus_file: Path,
) -> str:
    """Format a summary of MrBayes NEXUS generation settings and paths."""
    return "\n".join(
        [
            "MrBayes input summary",
            "",
            f"ngen: {settings.ngen}",
            f"samplefreq: {settings.samplefreq}",
            f"nchains: {settings.nchains}",
            f"nruns: {settings.nruns}",
            f"burnin: {settings.burnin}",
            f"burnin mode: {settings.burnin_mode}",
            f"outgroup: {' '.join(settings.outgroups) if settings.outgroups else 'none'}",
            "partition models: "
            + ("; ".join(settings.partition_models) if settings.partition_models else "default nst=6 rates=invgamma"),
            f"log filename: {settings.log_filename}",
            f"input matrix: {input_matrix}",
            f"partition file: {partition_file}",
            f"concat info: {info_file}",
            f"output NEXUS: {full_nexus_file}",
            f"output MrBayes block: {block_file}",
            "",
        ]
    )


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
    output_path: Path = MRBAYES_TAXON_MAPPING_FILE,
) -> Path:
    """Write original-to-safe taxon name mapping."""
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
                warnings.append("Missing 'sump'; TreeWeaver can still run MrBayes, but sump is useful for parameter summaries.")
            else:
                errors.append(f"Missing required MrBayes command: {keyword}")
    mcmcp_index = lower.find("mcmcp")
    mcmc_index = lower.find("mcmc")
    if mcmcp_index >= 0 and mcmc_index >= 0 and mcmcp_index > mcmc_index:
        errors.append("'mcmcp' should appear before 'mcmc'.")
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
            "MrBayes NEXUS safety check failed.\n"
            f"File: {input_nexus}\n"
            f"{details}\n"
            "请检查 taxon 名、NEXUS data/matrix、CHARSET 分区、burnin，以及 mcmcp/mcmc/sump/sumt 顺序。"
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
    settings: MrBayesSettings,
    input_matrix: Path = CONCAT_FASTA_FILE,
    partition_file: Path = CONCAT_PARTITIONS_TXT_FILE,
    info_file: Path = CONCAT_INFO_FILE,
    output_dir: Path = MRBAYES_DIR,
) -> dict[str, Path]:
    """Generate a MrBayes block, full NEXUS matrix, and run summary."""
    for input_path in [input_matrix, partition_file, info_file]:
        if not input_path.is_file():
            raise FileNotFoundError(f"Required input file not found: {input_path}")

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
    if settings.outgroups:
        settings = MrBayesSettings(
            outgroups=[taxon_name_map.get(outgroup, clean_header(outgroup)) for outgroup in settings.outgroups],
            ngen=settings.ngen,
            samplefreq=settings.samplefreq,
            nchains=settings.nchains,
            nruns=settings.nruns,
            burnin=settings.burnin,
            burnin_mode=settings.burnin_mode,
            log_filename=settings.log_filename,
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
    run_dir: Path = MRBAYES_DIR,
    input_nexus: Path = MRBAYES_FULL_NEXUS_FILE,
) -> list[Path]:
    """Collect MrBayes input, tree, trace, parameter, and log files for archiving."""
    if not run_dir.is_dir():
        return []

    archive_files: list[Path] = []
    for path in run_dir.iterdir():
        if path.is_file() and is_mrbayes_archive_file(path, input_nexus.name):
            archive_files.append(path)

    return sorted(archive_files, key=lambda item: item.name.lower())


def archive_mrbayes_results(
    run_dir: Path = MRBAYES_DIR,
    keep_dir: Path = MRBAYES_KEEP_DIR,
    input_nexus: Path = MRBAYES_FULL_NEXUS_FILE,
) -> list[Path]:
    """Copy important MrBayes files into the keep directory and return destination paths."""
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


def format_mrbayes_run_summary(
    input_nexus: Path,
    archived_paths: list[Path],
    stats: MrBayesRunStats,
) -> str:
    """Format the post-run MrBayes convergence and archive summary."""
    tree_files = [path for path in archived_paths if path.name.endswith(".con.tre")]
    tree_text = ", ".join(str(path) for path in tree_files) if tree_files else "not found"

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
        "",
        "Convergence notes:",
        "- ASDSF < 0.01 is usually good.",
        "- PSRF close to 1 is usually good.",
        "- ESS must be checked with Tracer; ESS > 200 is commonly used.",
        "- Check the .p and .t traces in Tracer before interpreting the tree.",
        "- This script does not automatically judge taxonomic conclusions.",
        "",
    ]
    return "\n".join(lines)


def write_mrbayes_run_summary(
    input_nexus: Path,
    archived_paths: list[Path],
    stats: MrBayesRunStats,
    summary_path: Path = MRBAYES_RUN_SUMMARY_FILE,
) -> Path:
    """Write the post-run MrBayes summary file."""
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
    run_dir: Path = IQTREE_DIR,
    prefix: str = "ML_multigene",
    keep_dir: Path = IQTREE_KEEP_DIR,
    intermediate_dir: Path = IQTREE_INTERMEDIATE_DIR,
) -> dict[str, list[Path]]:
    """Copy IQ-TREE outputs into keep/ and intermediate/ folders."""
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


def assess_iqtree_outputs(run_dir: Path, prefix: str, returncode: int) -> ExternalRunAssessment:
    """Check whether IQ-TREE appears to have produced the expected outputs."""
    messages: list[str] = []
    treefile = run_dir / f"{prefix}.treefile"
    iqtree_file = run_dir / f"{prefix}.iqtree"
    log_file = run_dir / f"{prefix}.log"
    if returncode != 0:
        messages.append(f"IQ-TREE returned non-zero exit code: {returncode}")
        messages.append(f"Check full IQ-TREE runner log: {run_dir / f'{prefix}.runner.log'}")
    if not treefile.is_file():
        messages.append(f"Missing IQ-TREE treefile: {treefile}")
    if not iqtree_file.is_file():
        messages.append(f"Missing IQ-TREE report: {iqtree_file}")
    if not log_file.is_file():
        messages.append(f"Missing IQ-TREE log: {log_file}")
    return ExternalRunAssessment(not messages, messages)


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
    summary_path: Path = IQTREE_SUMMARY_FILE,
) -> Path:
    """Write iqtree_summary.txt."""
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
) -> list[str]:
    """Build a ClipKIT command with a fixed output path."""
    command = [*split_command_text(tool_command), str(input_path)]
    if custom_args is None:
        if mode not in CLIPKIT_MODES:
            raise ValueError(f"Unsupported ClipKIT mode: {mode}")
        command.extend(["-m", mode])
    else:
        command.extend(custom_args)
    command.extend(["-o", str(output_path)])
    return command


def gene_name_is_coi(gene_name: str) -> bool:
    """Return True for gene names that should be offered COI12 processing."""
    normalized = gene_name.upper()
    return "COI" in normalized or "COX1" in normalized


def make_coi12_records(records: list[FastaRecord]) -> list[FastaRecord]:
    """Remove every third codon position, preserving positions 1 and 2."""
    return [
        FastaRecord(
            record.header,
            "".join(base for index, base in enumerate(record.sequence) if index % 3 != 2),
        )
        for record in records
    ]


def expected_coi12_length(original_length: int) -> int:
    """Return the expected length after removing third codon positions."""
    if original_length % 3 != 0:
        raise ValueError("COI/COX1 sequence length must be divisible by 3.")
    return original_length // 3 * 2


def write_codon_processing_report(rows: list[dict[str, object]], path: Path = CODON_PROCESSING_REPORT_FILE) -> Path:
    """Write a plain-text report for COI third-position removal."""
    lines = ["COI codon processing report", ""]
    if not rows:
        lines.append("No COI/COX1 partitions were processed.")
    for row in rows:
        lines.extend(
            [
                f"gene: {row['gene']}",
                f"input file: {row['input_path']}",
                f"output file: {row['output_path']}",
                f"original length: {row['original_length']}",
                f"new length: {row['new_length']}",
                f"number of taxa: {row['taxon_count']}",
                f"removed codon position: {row['removed_codon_position']}",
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


def find_mrbayes_input_nexus(base_dir: Path = BASE_DIR) -> Path | None:
    """Find the default MrBayes NEXUS input produced by this project."""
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
    messages: list[str] = []
    con_trees = list(run_dir.glob("*.con.tre"))
    mcmc_files = list(run_dir.glob("*.mcmc"))
    run1_p = list(run_dir.glob("*.run1.p"))
    run2_p = list(run_dir.glob("*.run2.p"))
    run1_t = list(run_dir.glob("*.run1.t"))
    run2_t = list(run_dir.glob("*.run2.t"))
    log_files = [path for path in [run_dir / "BI log.txt", run_dir / "BI_log.txt", run_dir / "log.txt"] if path.is_file()]

    if returncode != 0:
        messages.append(f"MrBayes returned non-zero exit code: {returncode}")
    if not con_trees:
        messages.append("Missing MrBayes consensus tree (*.con.tre).")
    if not mcmc_files:
        messages.append("Missing MrBayes MCMC summary (*.mcmc).")
    if not run1_p:
        messages.append("Missing MrBayes run1 parameter file (*.run1.p).")
    if not run2_p:
        messages.append("Missing MrBayes run2 parameter file (*.run2.p).")
    if not run1_t:
        messages.append("Missing MrBayes run1 tree file (*.run1.t).")
    if not run2_t:
        messages.append("Missing MrBayes run2 tree file (*.run2.t).")
    if not log_files:
        messages.append("Missing MrBayes log file (BI_log.txt or log.txt).")
    if elapsed_seconds < 5 and (not con_trees or not (run1_p and run2_p)):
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


def write_support_matching_table(rows: list[SupportMatch], path: Path = ML_BI_MATCHING_TABLE_FILE) -> Path:
    """Write the ML/BI support matching table."""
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


def merge_ml_bi_support_files(
    ml_tree_path: Path,
    bi_tree_path: Path,
    output_dir: Path = FINAL_TREE_DIR,
    outgroup_taxon: str = "",
) -> dict[str, Path]:
    """Merge ML bootstrap and BI posterior probabilities into ML topology outputs."""
    ml_tree = parse_tree_file(ml_tree_path)
    bi_tree = parse_tree_file(bi_tree_path)
    rows = combine_ml_bi_supports(ml_tree, bi_tree)

    output_dir.mkdir(parents=True, exist_ok=True)
    combined_tree_path = output_dir / ML_BI_COMBINED_TREE_FILE.name
    table_path = output_dir / ML_BI_MATCHING_TABLE_FILE.name
    write_text(combined_tree_path, tree_to_newick(ml_tree))
    write_support_matching_table(rows, table_path)

    outputs = {"combined_tree": combined_tree_path, "matching_table": table_path}
    if outgroup_taxon:
        rooted_tree = root_tree_at_outgroup(ml_tree, outgroup_taxon)
        rooted_tree_path = output_dir / ML_BI_COMBINED_ROOTED_TREE_FILE.name
        write_text(rooted_tree_path, tree_to_newick(rooted_tree))
        outputs["rooted_tree"] = rooted_tree_path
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
    output_dir: Path = FINAL_TREE_DIR,
) -> dict[str, Path]:
    """Write iTOL LABELS and TREE_COLORS helper files."""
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


def find_mrbayes_output_file(base_dir: Path, names: list[str], patterns: list[str]) -> Path | None:
    """Find a MrBayes output in 08_mrbayes or its keep directory."""
    directories = [project_file(base_dir, "08_mrbayes"), project_file(base_dir, "08_mrbayes", "keep")]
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
    return parse_mrbayes_stats_files(unique_paths)


def find_preferred_final_tree_file(base_dir: Path, iqtree_summary: IqtreeMethodSummary) -> Path | None:
    """Find the most likely final tree path for reporting."""
    candidates = [
        project_file(base_dir, "09_final_tree", ML_BI_COMBINED_ROOTED_TREE_FILE.name),
        project_file(base_dir, "09_final_tree", ML_BI_COMBINED_TREE_FILE.name),
        iqtree_summary.treefile,
        find_mrbayes_output_file(
            base_dir,
            [DEFAULT_BI_CON_TREE_FILE.name, FALLBACK_BI_CON_TREE_FILE.name],
            ["*.con.tre"],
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


def collect_method_summary_data(base_dir: Path = BASE_DIR) -> dict[str, object]:
    """Collect final method-summary data from existing pipeline outputs."""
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
                "Tracer ESS note: check the .p traces in Tracer; ESS > 200 is commonly used.",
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
    """Return a Chinese yes/no/not-found status for summary tables."""
    return "已执行/有记录" if path.exists() else "未找到记录"


def step_glob_was_executed(base_dir: Path, pattern: str) -> str:
    """Return execution status based on matching output files."""
    return "已执行/有记录" if any(Path(base_dir).glob(pattern)) else "未找到记录"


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


def collect_methods_summary_record(base_dir: Path = BASE_DIR) -> dict[str, object]:
    """Collect structured data for methods_summary.md and run_summary.json."""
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
        },
        "manual_items": [
            "DAMBE 饱和度结论需要用户根据 DAMBE 原始输出确认。",
            "外群选择依据需要用户根据分类学和研究问题说明。",
            "是否删除 taxon 需要用户给出生物学和数据质量依据。",
            "ML 和 BI 拓扑是否一致需要人工比较。",
            "论文中如何解释支持率较低节点需要人工判断。",
        ],
        "retained_files": [display_project_path(path, base_dir) for path in retained_files],
    }


def format_methods_summary_md(record: dict[str, object]) -> str:
    """Format a Chinese Markdown methods/run summary."""
    base_dir = record["base_dir"] if isinstance(record["base_dir"], Path) else BASE_DIR
    iqtree = record["iqtree"] if isinstance(record.get("iqtree"), IqtreeMethodSummary) else None
    mrbayes = record["mrbayes"] if isinstance(record.get("mrbayes"), dict) else {}
    commands = record["commands"] if isinstance(record.get("commands"), dict) else {}
    steps = record["steps"] if isinstance(record.get("steps"), dict) else {}
    lines = [
        "# methods_summary",
        "",
        f"- 运行时间: {record['run_time']}",
        f"- 项目/输出文件夹: {record['output_dir']}",
        "",
        "## 输入文件",
    ]
    input_files = record["input_files"] if isinstance(record.get("input_files"), list) else []
    lines.extend(f"- {item}" for item in input_files) if input_files else lines.append("- 未找到")
    lines.extend(["", "## 步骤记录"])
    for step_name, status in steps.items():
        lines.append(f"- {step_name}: {status}")
    lines.extend(["", "## 软件与完整命令"])
    for label, value in commands.items():
        if isinstance(value, list):
            if value:
                lines.append(f"- {label}:")
                lines.extend(f"  - `{command}`" for command in value)
            else:
                lines.append(f"- {label}: 未找到")
        else:
            lines.append(f"- {label}: `{value}`" if value and value != "not found" else f"- {label}: 未找到")
    lines.extend(
        [
            "",
            "## MAFFT 与 trimming",
            f"- MAFFT 策略/命令记录: {record['mafft_strategy']}",
            "- trimming 工具与参数记录见 `03_clipkit/clipkit_summary.tsv`；完整命令见上方日志命令。",
            "",
            "## 拼接与缺失数据",
            f"- 缺失数据处理: {record['missing_data']}",
            "- 基因顺序和范围:",
        ]
    )
    partition_ranges = record["partition_ranges"] if isinstance(record.get("partition_ranges"), list) else []
    lines.extend(f"  - {item}" for item in partition_ranges) if partition_ranges else lines.append("  - 未找到")
    lines.extend(["", "## IQ-TREE 最大似然分析"])
    if iqtree is not None:
        lines.extend(
            [
                f"- 档位: {iqtree.preset_name}",
                f"- 模型: {iqtree.model}",
                f"- bootstrap 类型: {iqtree.bootstrap_type}",
                f"- bootstrap 次数: {iqtree.bootstrap_count}",
                f"- 是否使用 -bnni: {iqtree.use_bnni}",
                f"- 线程: {iqtree.threads}",
                f"- 输出树文件: {display_project_path(iqtree.treefile, base_dir)}",
                f"- `.iqtree` 文件: {display_project_path(iqtree.iqtree_file, base_dir)}",
                f"- `.log` 文件: {display_project_path(iqtree.log_file, base_dir)}",
            ]
        )
    else:
        lines.append("- 未找到 IQ-TREE 记录")
    lines.extend(["", "## MrBayes 贝叶斯分析"])
    for key in ["ngen", "samplefreq", "nchains", "nruns", "burnin", "outgroup", "partition_models", "ASDSF", "average_PSRF", "maximum_PSRF"]:
        lines.append(f"- {key}: {mrbayes.get(key, 'not found')}")
    lines.extend(
        [
            "- 输出文件: 请保留 `.p`、`.t`、`.mcmc`、`.con.tre`、`BI log.txt`/`BI_log.txt`、checked NEXUS 和 taxon mapping。",
            "",
            "## 需要用户手动完成或解释",
        ]
    )
    manual_items = record["manual_items"] if isinstance(record.get("manual_items"), list) else []
    lines.extend(f"- {item}" for item in manual_items)
    lines.extend(["", "## 默认保留的关键过程文件"])
    retained_files = record["retained_files"] if isinstance(record.get("retained_files"), list) else []
    lines.extend(f"- `{path}`" for path in retained_files) if retained_files else lines.append("- 未找到")
    return "\n".join(lines).rstrip() + "\n"


def record_to_jsonable(value: object, base_dir: Path = BASE_DIR) -> object:
    """Convert summary data to JSON-safe values."""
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
            f"maximum PSRF={format_optional_value(mrbayes_stats.maximum_psrf)}。"
            "ESS 需要在 Tracer 中人工检查，通常以 ESS > 200 作为常用参考。"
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
            f"maximum PSRF={format_optional_value(mrbayes_stats.maximum_psrf)}. "
            "ESS values must be checked manually in Tracer, with ESS > 200 commonly used as a reference."
        ),
        "",
        f"Final tree file: {display_project_path(data['final_tree'] if isinstance(data['final_tree'], Path) else None, data['base_dir'])}.",
    ]
    return "\n".join(lines).rstrip() + "\n"


def write_final_method_outputs(base_dir: Path = BASE_DIR, output_dir: Path | None = None) -> dict[str, Path]:
    """Write method_summary.txt plus Chinese and English method drafts."""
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


def collect_final_archive_source_entries(base_dir: Path = BASE_DIR) -> tuple[list[tuple[str, Path]], list[str]]:
    """Collect existing source files requested for the final archive."""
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
        find_mrbayes_output_file(base_dir, [], ["*_checked.nex"]),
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
        ),
    )
    add(
        "BI .mcmc",
        find_mrbayes_output_file(
            base_dir,
            ["combined_multigene_for_BI.nex.mcmc", "combined_multigene_for_BI.mcmc"],
            ["*.mcmc"],
        ),
    )
    add("BI .run1.p", find_mrbayes_output_file(base_dir, [], ["*.run1.p"]))
    add("BI .run2.p", find_mrbayes_output_file(base_dir, [], ["*.run2.p"]))
    add("BI log.txt", find_mrbayes_output_file(base_dir, ["BI log.txt", "BI_log.txt"], []))
    add("ML_BI_combined_support.treefile", project_file(base_dir, "09_final_tree", ML_BI_COMBINED_TREE_FILE.name))
    add("ML_BI_support_matching_table.tsv", project_file(base_dir, "09_final_tree", ML_BI_MATCHING_TABLE_FILE.name))
    add("method_summary.txt", project_file(base_dir, "09_final_tree", METHOD_SUMMARY_FILE.name))
    add("methods_summary.md", project_file(base_dir, "09_final_tree", METHODS_SUMMARY_MD_FILE.name))
    add("run_summary.json", project_file(base_dir, "09_final_tree", RUN_SUMMARY_JSON_FILE.name))
    add("methods_draft_cn.txt", project_file(base_dir, "09_final_tree", METHODS_DRAFT_CN_FILE.name))
    add("methods_draft_en.txt", project_file(base_dir, "09_final_tree", METHODS_DRAFT_EN_FILE.name))
    return sources, missing


def archive_final_project_outputs(
    base_dir: Path = BASE_DIR,
    keep_dir: Path | None = None,
) -> FinalArchiveResult:
    """Copy final analysis files into 09_final_tree/final_keep without deleting originals."""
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
    base_dir: Path = BASE_DIR,
    expected_suffix: str | Iterable[str] | None = None,
    default_path: Path | str | None = None,
    search_dirs: Iterable[Path] | None = None,
) -> Path:
    """Ask for any existing file path."""
    return prompt_existing_path(
        prompt,
        default_path=default_path,
        expected_suffix=expected_suffix,
        base_dir=base_dir,
        search_dirs=search_dirs,
    )


def collect_support_merge_inputs() -> tuple[Path, Path, str]:
    """Collect ML tree, BI consensus tree, and optional outgroup settings."""
    print("\nML/BI support merge inputs")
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
    outgroup_taxon = input("Outgroup taxon for rooted output, optional: ").strip()
    return ml_tree_path, bi_tree_path, outgroup_taxon


def collect_itol_helper_inputs(default_outgroup_taxon: str = "") -> tuple[list[str], list[str]]:
    """Collect focus and outgroup taxa for iTOL helper files."""
    focus_taxa = parse_taxon_list(input("Focus taxon/taxa for iTOL labels/colors: ").strip())
    outgroup_prompt = "Outgroup taxon/taxa for iTOL helper"
    suffix = f" [{default_outgroup_taxon}]" if default_outgroup_taxon else ""
    outgroup_text = input(f"{outgroup_prompt}{suffix}: ").strip()
    outgroup_taxa = parse_taxon_list(outgroup_text or default_outgroup_taxon)
    return focus_taxa, outgroup_taxa


def collect_saturation_records(state: dict[str, object] | None = None, base_dir: Path = BASE_DIR) -> list[SaturationRecord]:
    """Collect manually entered DAMBE saturation-test records."""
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


def collect_mrbayes_settings() -> MrBayesSettings:
    """Collect interactive MrBayes run settings."""
    print("\nMrBayes 参数设置")
    print("外群需要你自己根据生物学依据决定；脚本不会自动替你选择。")
    outgroup_text = input("Outgroup taxon name(s), optional; separate multiple names with spaces: ").strip()
    outgroups = outgroup_text.split() if outgroup_text else []
    ngen = ask_positive_int_with_default("ngen", 3000000)
    samplefreq = ask_positive_int_with_default("samplefreq", 1000)
    nchains = ask_positive_int_with_default("nchains", 4)
    nruns = ask_positive_int_with_default("nruns", 2)
    burnin, burnin_mode = ask_burnin(ngen, samplefreq)
    log_filename = input("Log filename [BI log.txt]: ").strip() or "BI log.txt"
    partition_models: list[str] = []
    partitions = parse_partitions_if_available(CONCAT_PARTITIONS_TXT_FILE)
    if partitions and ask_yes_no("是否手动设置每个分区的 MrBayes lset 模型参数?", default=False):
        print("示例：nst=6 rates=invgamma。留空则该分区使用默认 nst=6 rates=invgamma。")
        for index, partition in enumerate(partitions, start=1):
            value = input(f"分区 {index} ({partition.gene_name}, {partition.start}-{partition.end}) lset 参数: ").strip()
            partition_models.append(value or "nst=6 rates=invgamma")

    return MrBayesSettings(
        outgroups=outgroups,
        ngen=ngen,
        samplefreq=samplefreq,
        nchains=nchains,
        nruns=nruns,
        burnin=burnin,
        burnin_mode=burnin_mode,
        log_filename=log_filename,
        partition_models=tuple(partition_models),
    )


def ask_iqtree_alignment_path(base_dir: Path = BASE_DIR) -> Path:
    """Return the default IQ-TREE alignment or prompt for one."""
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


def ask_iqtree_partition_path(base_dir: Path = BASE_DIR) -> Path:
    """Return the default partition file or prompt for one."""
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
        return f"沿用已有模型/分区文件: {partition_path}"
    return "未设置模型参数"


def ask_iqtree_model_settings(base_dir: Path = BASE_DIR) -> tuple[Path | None, list[str]]:
    """Ask for IQ-TREE model and partition settings."""
    print("\nIQ-TREE 模型/分区设置")
    print("A. 多基因常用：使用分区文件并运行 -m MFP+MERGE")
    print("B. 单基因/不分区：-m MFP")
    print("C. 沿用已有模型或分区模型文件")
    print("D. 手动输入 -m 后面的模型")
    while True:
        answer = input("请选择模型设置 (A/B/C/D): ").strip().lower()
        if answer in {"", "a", "mfp", "mfp+merge"}:
            return ask_iqtree_partition_path(base_dir), ["-m", "MFP+MERGE"]
        if answer in {"b", "single", "single gene", "mfp-only", "mfp only"}:
            return None, ["-m", "MFP"]
        if answer in {"c", "existing", "partition", "model partition"}:
            return prompt_existing_path(
                "已有模型/分区文件路径",
                expected_suffix=(".txt", ".nex"),
                base_dir=base_dir,
                search_dirs=[Path(base_dir) / "06_concat", IQTREE_DIR, IQTREE_KEEP_DIR],
            ), []
        if answer in {"d", "custom", "manual"}:
            model = ask_nonempty("手动模型值（只输入 -m 后面的内容，例如 GTR+F+I+G4 或 MFP）: ")
            default_partition = Path(base_dir) / "06_concat" / CONCAT_PARTITIONS_TXT_FILE.name
            partition_path = default_partition if default_partition.is_file() else None
            if partition_path is None and ask_yes_no("是否使用分区文件?", default=True):
                partition_path = prompt_existing_path(
                    "IQ-TREE 分区文件路径",
                    default_path=default_partition,
                    expected_suffix=(".txt", ".nex"),
                    base_dir=base_dir,
                    search_dirs=[Path(base_dir) / "06_concat", IQTREE_DIR, IQTREE_KEEP_DIR],
                )
            return partition_path, ["-m", model]
        print("请输入 A、B、C 或 D。")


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
    print("\nIQ-TREE bootstrap 设置")
    print("A. ultrafast bootstrap: -B")
    print("B. standard bootstrap: -b")
    print("C. 不运行 bootstrap")
    while True:
        answer_raw = input("请选择 bootstrap 类型 (A/B/C): ").strip()
        answer = answer_raw.lower()
        if answer in {"", "a", "ufboot", "ultrafast"} or answer_raw == "-B":
            flag = "-B"
            count = ask_positive_int_with_default("ultrafast bootstrap 次数", default_count if default_flag == "-B" else 1000)
            bootstrap_args = [flag, str(count)]
            break
        if answer in {"b", "standard", "standard bootstrap", "-b"}:
            flag = "-b"
            count = ask_positive_int_with_default("standard bootstrap 次数", default_count if default_flag == "-b" else 1000)
            bootstrap_args = [flag, str(count)]
            break
        if answer in {"c", "none", "no"}:
            bootstrap_args = []
            break
        print("请输入 A、B 或 C。")
    bootstrap_type, bootstrap_count = parse_iqtree_bootstrap_metadata(bootstrap_args)
    use_bnni = ask_yes_no("是否添加 -bnni?（UFBoot 正式分析常用，可减少过高支持率风险）", default=default_bnni)
    return bootstrap_args, bootstrap_type, bootstrap_count, use_bnni


def ask_iqtree_preset_settings() -> tuple[str, list[str], str, str, bool]:
    """Ask for one of four IQ-TREE presets or custom bootstrap settings."""
    presets = {
        "1": ("快速测试档", "-B", 100, False, "用于检查流程能不能跑通"),
        "2": ("草稿分析档", "-B", 1000, False, "用于初步查看拓扑"),
        "3": ("正式常用档", "-B", 1000, True, "论文前常规正式分析"),
        "4": ("高强度正式档", "-B", 5000, True, "更严谨或数据集较复杂时使用，可改 10000"),
    }
    print("\nIQ-TREE 运行档位")
    print("1. 快速测试档：默认 -B 100，不默认 -bnni")
    print("2. 草稿分析档：默认 -B 1000，不默认 -bnni")
    print("3. 正式常用档：默认 -B 1000 -bnni")
    print("4. 高强度正式档：默认 -B 5000 -bnni，可改 10000")
    print("5. 自定义模式：自己选择 -B/-b、次数、-bnni 等")
    while True:
        answer = input("请选择 IQ-TREE 档位 (1/2/3/4/5): ").strip().lower()
        if answer in presets:
            preset_name, flag, default_count, default_bnni, note = presets[answer]
            print(f"\n已选择：{preset_name}。{note}")
            count = default_count
            if answer == "4":
                count = ask_positive_int_with_default("bootstrap 次数（可输入 10000）", 5000)
            bootstrap_args = [flag, str(count)]
            use_bnni = default_bnni
            if ask_yes_no("是否微调该档位的 bootstrap 类型/次数/-bnni?", default=False):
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
            return "自定义模式", bootstrap_args, bootstrap_type, bootstrap_count, use_bnni
        print("请输入 1、2、3、4 或 5。")


def ask_iqtree_extra_args() -> list[str]:
    """Ask for optional IQ-TREE arguments appended to the command."""
    raw_args = input("额外 IQ-TREE 参数（可留空；不要重复输入 -s/-p/-m/-B/-b/-T/--prefix）: ").strip()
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


def collect_iqtree_run_settings(executable: str, base_dir: Path = BASE_DIR) -> IqtreeRunSettings:
    """Collect all IQ-TREE runner settings."""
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
    print("\nTreeWeaver")
    print("Multi-gene phylogenetic analysis workflow")
    print(f"Working directory: {BASE_DIR}")
    print(f"Log file: {LOG_FILE}")


def ask_yes_no(prompt: str, default: bool = False) -> bool:
    """Ask a yes/no question and return True for yes."""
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

    for gene_input, output_path in zip(gene_inputs, clean_fasta_outputs):
        records = parse_fasta(gene_input.input_path)
        clean_headers = clean_headers_with_suffixes(record.header for record in records)
        write_fasta(records, clean_headers, output_path)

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
            "record_has_gap",
            "duplicate_header",
            "empty_header",
            "header_has_space",
            "header_has_non_ascii",
            "header_has_dangerous_char",
            "sequence_has_illegal_char",
            "illegal_sequence_chars",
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
    update_last_action(
        "FASTA QC and header cleaning",
        "success",
        "Ran FASTA QC, cleaned headers, and wrote cleaned FASTA files.",
        input_files=[gene_input.input_path for gene_input in gene_inputs],
        output_files=[*clean_fasta_outputs, HEADER_MAP_FILE, QC_REPORT_FILE],
        notes=[
            f"Headers automatically renamed: {renamed_count}",
            f"Duplicate header records flagged: {duplicate_count}",
            f"Records with illegal sequence characters: {illegal_count}",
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
    for output_path in [TAXON_OVERLAP_FILE, TAXON_OVERLAP_SUMMARY_FILE]:
        if not confirm_overwrite(output_path):
            print("Stopped before writing outputs.")
            log_event(f"Taxon overlap stopped because overwrite was declined for: {output_path}")
            update_last_action(
                "Taxon overlap check",
                "skipped",
                "Stopped before writing taxon overlap outputs because overwrite was declined.",
                input_files=[gene_input.input_path for gene_input in gene_inputs],
                output_files=[TAXON_OVERLAP_FILE, TAXON_OVERLAP_SUMMARY_FILE],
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
    update_project_state_last_completed_step("taxon_overlap")
    gene_names = [gene_input.gene_name for gene_input in gene_inputs]
    complete_taxa = sum(1 for row in read_taxon_sets(gene_inputs)[0] if all(row.get(gene_name) == "yes" for gene_name in gene_names))
    total_taxa = len(read_taxon_sets(gene_inputs)[0])
    update_last_action(
        "Taxon overlap check",
        "success",
        "Checked taxon presence and absence across configured gene FASTA files.",
        input_files=[gene_input.input_path for gene_input in gene_inputs],
        output_files=[overlap_path, summary_path],
        notes=[
            f"Taxa present in all genes: {complete_taxa}",
            f"Taxa with at least one missing gene: {total_taxa - complete_taxa}",
        ],
        next_suggestion="Run MAFFT or concatenate once matrices are aligned and trimmed.",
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
        outputs = concatenate_gene_matrices_to_files(gene_inputs, mode)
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

    state = load_project_state()
    print_step_banner(
        "Generate MrBayes NEXUS file",
        [
            ("combined matrix", CONCAT_FASTA_FILE),
            ("partition file", CONCAT_PARTITIONS_TXT_FILE),
            ("concat info", CONCAT_INFO_FILE),
        ],
        MRBAYES_DIR,
        state,
    )
    settings = collect_mrbayes_settings()
    if settings.outgroups:
        update_project_state_outgroup(" ".join(settings.outgroups))
    planned_outputs = [MRBAYES_BLOCK_FILE, MRBAYES_FULL_NEXUS_FILE, MRBAYES_SUMMARY_FILE]
    for output_path in planned_outputs:
        if not confirm_overwrite(output_path):
            print("Stopped before writing outputs.")
            log_event(f"MrBayes NEXUS generation stopped because overwrite was declined for: {output_path}")
            update_last_action(
                "Generate MrBayes NEXUS file",
                "skipped",
                "Stopped before writing MrBayes NEXUS outputs because overwrite was declined.",
                input_files=[CONCAT_FASTA_FILE, CONCAT_PARTITIONS_TXT_FILE, CONCAT_INFO_FILE],
                output_files=planned_outputs,
                notes=f"Overwrite declined for: {output_path}",
                next_suggestion="Rerun NEXUS generation and allow overwrite if appropriate.",
            )
            return

    outputs = generate_mrbayes_nexus_files(settings)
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
        input_files=[CONCAT_FASTA_FILE, CONCAT_PARTITIONS_TXT_FILE, CONCAT_INFO_FILE],
        output_files=[outputs["nexus"], outputs["block"], outputs["summary"]],
        notes=[
            f"ngen: {settings.ngen}",
            f"samplefreq: {settings.samplefreq}",
            f"nchains: {settings.nchains}",
            f"nruns: {settings.nruns}",
            f"burnin: {settings.burnin}",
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
    gene_inputs = collect_gene_fasta_inputs_from_state(
        state,
        ["cleaned_fasta", "original_fasta"],
        "MAFFT alignment",
    )
    print_step_banner("MAFFT alignment", banner_inputs_from_gene_fasta_inputs(gene_inputs), MAFFT_DIR, state)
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
        completed = subprocess.run(command, text=True, capture_output=True, check=False)
        log_path = MAFFT_DIR / f"{output_path.stem}.log"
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
                ]
            ),
        )
        if completed.returncode != 0:
            print(f"MAFFT exited with return code {completed.returncode}. Log: {log_path}")
            log_event(f"MAFFT failed for gene={gene_input.gene_name}; return code={completed.returncode}")
            mafft_notes.append(f"{gene_input.gene_name}: MAFFT failed with return code {completed.returncode}; log={log_path}")
            continue

        write_text(output_path, completed.stdout)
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
    update_project_state_last_completed_step("mafft")
    update_last_action(
        "MAFFT alignment",
        "success" if mafft_outputs else "warning",
        "Ran or attempted MAFFT alignment for configured genes.",
        input_files=[gene_input.input_path for gene_input in gene_inputs],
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
    gene_inputs = collect_gene_fasta_inputs_from_state(
        state,
        ["mafft_fasta", "cleaned_fasta", "original_fasta"],
        "ClipKIT trimming",
    )
    print_step_banner("ClipKIT trimming", banner_inputs_from_gene_fasta_inputs(gene_inputs), CLIPKIT_DIR, state)
    CLIPKIT_DIR.mkdir(parents=True, exist_ok=True)
    output_paths = make_gene_output_paths(gene_inputs, CLIPKIT_DIR, "_trimmed.fasta")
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
        if not confirm_overwrite(output_path):
            print("Skipped this gene before overwriting output.")
            log_event(f"ClipKIT skipped because overwrite was declined for: {output_path}")
            clipkit_notes.append(f"{gene_input.gene_name}: skipped because overwrite was declined for {output_path}")
            continue

        command = build_clipkit_command(gene_input.input_path, output_path, mode, custom_args, clipkit_command)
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
        completed = subprocess.run(command, text=True, capture_output=True, check=False)
        log_path = CLIPKIT_DIR / f"{output_path.stem}.log"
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
                ]
            ),
        )
        if completed.returncode != 0:
            print(f"ClipKIT exited with return code {completed.returncode}. Log: {log_path}")
            log_event(f"ClipKIT failed for gene={gene_input.gene_name}; return code={completed.returncode}")
            clipkit_notes.append(f"{gene_input.gene_name}: ClipKIT failed with return code {completed.returncode}; log={log_path}")
            continue
        if not output_path.is_file():
            print(f"ClipKIT finished but output was not found: {output_path}")
            log_event(f"ClipKIT output missing for gene={gene_input.gene_name}: {output_path}")
            clipkit_notes.append(f"{gene_input.gene_name}: ClipKIT output missing: {output_path}")
            continue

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
        update_project_gene_path_after_output(gene_input.gene_name, "trimmed_fasta", output_path, "trimmed")
        log_event(
            f"ClipKIT finished for gene={gene_input.gene_name}; output={output_path}; "
            f"taxa={stats.taxon_count}; equal_length={stats.equal_length}; "
            f"length={format_alignment_length(stats)}"
        )

    if summary_rows:
        if confirm_overwrite(CLIPKIT_SUMMARY_FILE):
            write_tsv(
                CLIPKIT_SUMMARY_FILE,
                summary_rows,
                ["gene", "input_path", "output_path", "mode", "taxon_count", "alignment_length", "equal_length"],
            )
            print(f"\nClipKIT summary: {CLIPKIT_SUMMARY_FILE}")
            log_event(f"ClipKIT summary written: {CLIPKIT_SUMMARY_FILE}")
            clipkit_outputs.append(CLIPKIT_SUMMARY_FILE)
        else:
            print("\nClipKIT summary was not overwritten.")
            clipkit_notes.append("ClipKIT summary was not overwritten.")
    update_project_state_last_completed_step("clipkit")
    update_last_action(
        "ClipKIT trimming",
        "success" if summary_rows else "warning",
        "Ran or attempted ClipKIT trimming for configured alignments.",
        input_files=[gene_input.input_path for gene_input in gene_inputs],
        output_files=clipkit_outputs,
        notes=clipkit_notes or "No ClipKIT outputs were generated.",
        next_suggestion="Record DAMBE saturation notes or process COI third codon positions if needed.",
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
    """Interactively generate COI12 files by removing third codon positions."""
    operation = (
        "Generate COI12 files from aligned/trimmed COI or COX1 FASTA files. "
        "Third codon positions are removed only after explicit per-gene confirmation."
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
    gene_inputs = collect_gene_fasta_inputs_from_state(
        state,
        ["trimmed_fasta", "mafft_fasta", "cleaned_fasta", "original_fasta"],
        "COI/COX1 third-codon-position processing",
        gene_filter=lambda gene: gene_name_is_full_coi(gene.gene_name),
    )
    print_step_banner(
        "COI third codon position removal",
        banner_inputs_from_gene_fasta_inputs(gene_inputs),
        CODON_PROCESSING_DIR,
        state,
    )
    CODON_PROCESSING_DIR.mkdir(parents=True, exist_ok=True)
    report_rows: list[dict[str, object]] = []
    codon_notes: list[str] = []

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

        records = parse_fasta(gene_input.input_path)
        stats = get_fasta_alignment_stats(records)
        if not stats.equal_length or stats.alignment_length is None:
            print("This FASTA is not equal length. Confirm the alignment before COI12 processing.")
            log_event(f"COI12 processing skipped because input is not equal length: {gene_input.input_path}")
            codon_notes.append(f"{gene_input.gene_name}: skipped because input is not equal length")
            continue

        if stats.alignment_length % 3 != 0:
            print(f"Sequence length {stats.alignment_length} is not divisible by 3.")
            if not ask_yes_no("Continue with the current reading frame anyway?", default=False):
                print("Stopped COI codon processing.")
                log_event(
                    f"COI12 processing stopped because length was not divisible by 3 for gene={gene_input.gene_name}"
                )
                update_last_action(
                    "COI third codon position removal",
                    "warning",
                    "Stopped COI12 generation because sequence length was not divisible by 3.",
                    input_files=[gene_input.input_path],
                    notes=f"{gene_input.gene_name}: length={stats.alignment_length}",
                    next_suggestion="Check reading frame/alignment, then rerun COI12 processing.",
                )
                return

        output_path = CODON_PROCESSING_DIR / f"{safe_filename_component(gene_input.gene_name)}_COI12.fasta"
        if not confirm_overwrite(output_path):
            print("Skipped this gene before overwriting output.")
            log_event(f"COI12 processing skipped because overwrite was declined for: {output_path}")
            codon_notes.append(f"{gene_input.gene_name}: skipped because overwrite was declined for {output_path}")
            continue

        processed_records = make_coi12_records(records)
        write_fasta(processed_records, [record.header for record in processed_records], output_path)
        new_stats = get_fasta_alignment_stats(processed_records)
        report_rows.append(
            {
                "gene": gene_input.gene_name,
                "input_path": str(gene_input.input_path),
                "output_path": str(output_path),
                "original_length": stats.alignment_length,
                "new_length": new_stats.alignment_length,
                "taxon_count": new_stats.taxon_count,
                "removed_codon_position": 3,
            }
        )
        print("COI12 output written.")
        print(f"- Output: {output_path}")
        print(f"- Original length: {stats.alignment_length}")
        print(f"- New length: {new_stats.alignment_length}")
        print(f"- Taxa: {new_stats.taxon_count}")
        update_project_gene_path_after_output(gene_input.gene_name, "coi12_fasta", output_path, "codon_processed")
        log_event(
            f"COI12 processing finished for gene={gene_input.gene_name}; "
            f"output={output_path}; original_length={stats.alignment_length}; "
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
        output_files=[row["output_path"] for row in processed_rows] + ([CODON_PROCESSING_REPORT_FILE] if report_rows else []),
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
    returncode = run_command_streaming(command, IQTREE_DIR, runner_log_path)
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
        print("\nMrBayes NEXUS 安全检查未通过，已停止运行。")
        print(str(error))
        print("\n常见原因提示：")
        print("- taxon 名含空格、中文、括号、逗号、冒号、分号或连字符")
        print("- NEXUS data/matrix、CHARSET 或 MrBayes block 不完整")
        print("- CHARSET 超过 nchar、分区重叠，或 mcmcp/mcmc/sump/sumt 顺序不正确")
        print("- burnin 没有按 ngen/samplefreq 的样本数合理设置")
        update_last_action(
            "Run MrBayes",
            "failed",
            "Stopped before running MrBayes because NEXUS safety checks failed.",
            input_files=[input_nexus],
            notes=str(error),
            next_suggestion="检查 taxon 名、NEXUS block、charset、burnin、mcmcp/mcmc 顺序后重新运行。",
        )
        return

    checked_nexus = checked_result["checked_nexus"]
    mapping_path = checked_result["mapping"]
    run_dir = checked_nexus.parent
    mb_command = get_configured_tool_command("mrbayes_command", "mb")
    command = [*split_command_text(mb_command), checked_nexus.name]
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

    mb_executable = find_mrbayes_executable()
    if mb_executable is None:
        print(f"\nMrBayes executable was not found or not runnable: {mb_command}")
        print("Install with:")
        print("conda install -c conda-forge -c bioconda mrbayes -y")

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
    log_path = run_dir / "log.txt"
    returncode = run_command_streaming(command, run_dir, log_path)
    elapsed_seconds = time.monotonic() - started_at

    assessment = assess_mrbayes_outputs(run_dir, elapsed_seconds, returncode)
    keep_dir = MRBAYES_KEEP_DIR
    archived_paths = archive_mrbayes_results(run_dir, keep_dir, checked_nexus)
    parse_paths = [
        run_dir / "BI log.txt",
        run_dir / "BI_log.txt",
        log_path,
        *sorted(run_dir.glob("*.mcmc"), key=lambda path: path.name.lower()),
    ]
    stats = parse_mrbayes_stats_files(parse_paths)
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
        print("\n可能出错位置与检查建议：")
        print(f"- 出错文件: {checked_nexus}")
        print("- 检查 taxon 名映射表、NEXUS data/matrix、CHARSET 范围与重叠")
        print("- 检查 begin mrbayes; block 是否包含 mcmcp、mcmc、sump、sumt")
        print("- 检查 burnin 是否按 samples = ngen / samplefreq 的 25% 设置")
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
    if outgroup_taxon:
        update_project_state_outgroup(outgroup_taxon)
    planned_outputs = [ML_BI_COMBINED_TREE_FILE, ML_BI_MATCHING_TABLE_FILE]
    if outgroup_taxon:
        planned_outputs.append(ML_BI_COMBINED_ROOTED_TREE_FILE)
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
    except ValueError as error:
        print(f"\nML/BI support merge failed: {error}")
        log_event(f"ML/BI support merge failed: {error}")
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
    print(f"- Combined tree: {outputs['combined_tree']}")
    print(f"- Matching table: {outputs['matching_table']}")
    if "rooted_tree" in outputs:
        print(f"- Rooted tree: {outputs['rooted_tree']}")
    print("No taxonomic conclusions were inferred.")
    log_event(
        f"ML/BI support merge complete: ml={ml_tree_path}; bi={bi_tree_path}; "
        f"outgroup={outgroup_taxon or 'none'}"
    )
    update_project_state_last_completed_step("support_merge")
    matching_rows = read_tsv_rows(outputs["matching_table"])
    unmatched_count = sum(1 for row in matching_rows if row.get("matched") == "no")
    update_last_action(
        "Merge ML/BI support values",
        "success",
        "Merged ML bootstrap and BI posterior support values by taxon split.",
        input_files=[ml_tree_path, bi_tree_path],
        output_files=list(outputs.values()),
        notes=[
            f"Outgroup: {outgroup_taxon or 'none'}",
            f"Unmatched BI nodes: {unmatched_count}",
            f"Check matching table: {outputs['matching_table']}",
        ],
        next_suggestion="Generate final method summary and archive.",
    )

    if not ask_yes_no("Generate iTOL helper files?", default=False):
        return

    focus_taxa, outgroup_taxa = collect_itol_helper_inputs(outgroup_taxon)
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


def check_environment_and_external_software() -> None:
    """Check required software and optionally install missing tools."""
    state = load_project_state()
    print_step_banner("环境与外部软件检查", [], LOG_DIR, state)
    data = collect_environment_check_data(BASE_DIR)
    report_text = format_environment_check_report(data)
    print("\n" + report_text)
    ENVIRONMENT_CHECK_FILE.parent.mkdir(parents=True, exist_ok=True)
    write_text(ENVIRONMENT_CHECK_FILE, report_text)
    print(f"环境检查报告已写入: {ENVIRONMENT_CHECK_FILE}")

    missing_tools = missing_required_tools(data)
    install_outputs = prompt_and_maybe_install_missing_tools(missing_tools)

    if install_outputs and ask_yes_no("是否安装后重新检查一次?", default=True):
        data = collect_environment_check_data(BASE_DIR)
        report_text = format_environment_check_report(data)
        write_text(ENVIRONMENT_CHECK_FILE, report_text)
        print("\n重新检查结果:")
        print(report_text)
        missing_tools = missing_required_tools(data)

    status = "success" if not missing_tools else "warning"
    notes = [
        "Missing tools: " + (", ".join(check.label for check in missing_tools) if missing_tools else "none"),
        "服务器长任务建议使用计算节点/作业系统，不要在 login node 直接跑。",
    ]
    update_last_action(
        "Environment and software check",
        status,
        "Checked Python, configured external tools, server helper commands, and optional installation choices.",
        output_files=[ENVIRONMENT_CHECK_FILE, *install_outputs],
        notes=notes,
        next_suggestion=(
            "缺失软件安装或 module load 后，再运行菜单 0 复查。"
            if missing_tools
            else "环境看起来可用；可以继续运行分析步骤。"
        ),
    )


def show_menu() -> None:
    """Display the interactive main menu."""
    print_last_action()
    print("\nMain menu")
    print("0. 检查运行环境和外部软件")
    print("1. Initialize project folders")
    print("2. FASTA QC and header cleaning")
    print("3. Taxon overlap check")
    print("4. Run MAFFT")
    print("5. Run ClipKIT")
    print("6. Record DAMBE saturation-test notes")
    print("7. Generate COI12 by removing third codon positions")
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
        "0": check_environment_and_external_software,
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
        "0": "Environment and software check",
        "1": "Initialize project folders",
        "2": "FASTA QC and header cleaning",
        "3": "Taxon overlap check",
        "4": "MAFFT alignment",
        "5": "ClipKIT trimming",
        "6": "DAMBE saturation notes",
        "7": "COI third codon position removal",
        "8": "Concatenate gene matrices",
        "9": "Generate MrBayes NEXUS file",
        "10": "Run IQ-TREE",
        "11": "Run MrBayes",
        "12": "Merge ML/BI support values",
        "13": "Generate method summary",
    }


def main() -> None:
    """Run the interactive pipeline menu."""
    setup_logging()
    print_header()
    log_event(f"Session timestamp: {datetime.now().isoformat(timespec='seconds')}")
    confirm_or_update_phylo_config(BASE_DIR)

    actions = get_menu_actions()
    action_names = get_menu_action_names()

    while True:
        show_menu()
        choice = input("Select an option: ").strip()

        if choice == "14":
            print("Exiting TreeWeaver.")
            log_event("User exited pipeline")
            break

        action = actions.get(choice)
        if action is None:
            print("Invalid option. Please select 0-14.")
            log_event(f"Invalid menu option entered: {choice}")
            continue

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
            print(f"Error: {exc}")
            log_event(f"Error while running option {choice}: {exc}")
            update_last_action(
                action_names.get(choice, "Unknown step"),
                "failed",
                "Step failed with an unhandled error.",
                notes=str(exc),
                next_suggestion=f"Check {LOG_FILE}, fix the issue, then rerun this step.",
            )


if __name__ == "__main__":
    main()
