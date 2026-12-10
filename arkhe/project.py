"""Persistent project configuration and immutable run snapshots.

This module intentionally contains no interactive input/output and does not
import ``arkhe.application``. It is safe to use from tests,
future command-line adapters, and non-interactive tools.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import tempfile
import uuid
import sys
from copy import deepcopy
from dataclasses import dataclass, field, replace
from datetime import datetime
from pathlib import Path
from typing import TYPE_CHECKING, Any, Callable, Iterable, Mapping

from .configuration import (
    ConfigurationError,
    unsafe_user_write_reason,
    validate_user_write_root,
)

if TYPE_CHECKING:
    from .analysis import (
        AnalysisInstanceConfig,
        DatasetSnapshot,
        LegacyAnalysisConfigAdapter,
    )


PROJECT_SCHEMA_VERSION = 1
RUN_CONFIG_SCHEMA_VERSION = 1
REGISTRY_SCHEMA_VERSION = 1
PROJECT_FILE_NAME = "project.json"
PROJECT_YAML_FILE_NAME = "project.yaml"
PROJECT_MARKER_FILE_NAME = ".arkhe_project"
LEGACY_PROJECT_MARKER_FILE_NAME = ".treeweaver_project"
RUN_CONFIG_FILE_NAME = "run_config.json"
REGISTRY_FILE_NAME = "recent_projects.json"
RUN_ID_RE = re.compile(r"^[^\W_][\w.-]*$", re.UNICODE)
DEFAULT_GENE_NAMES = ("COI", "16S", "18S", "28S")
LEGACY_RUN_DIRECTORY_NAMES = ("00_raw", "06_concat", "07_iqtree", "08_mrbayes")


class ProjectError(RuntimeError):
    """Base exception for project and run persistence failures."""


class ProjectSchemaError(ProjectError):
    """Raised when a persisted schema cannot be read safely."""


class ProjectExistsError(ProjectError):
    """Raised when project creation would overwrite an existing project."""


class ProjectNotFoundError(ProjectError):
    """Raised when an existing project cannot be found."""


class RunExistsError(ProjectError):
    """Raised when run creation would overwrite an existing run."""


class RunNotFoundError(ProjectError):
    """Raised when a requested run cannot be found."""


def unsafe_project_root_reason(project_root: str | Path) -> str | None:
    """Explain why a path can never be used as an ARKHE project root."""
    root = Path(project_root).expanduser().resolve()
    return unsafe_user_write_reason(root)


def validate_project_root(project_root: str | Path) -> Path:
    root = Path(project_root).expanduser().resolve()
    reason = unsafe_project_root_reason(root)
    if reason:
        raise ProjectError(f"Unsafe project root: {root}. {reason}.")
    return root


def validate_project_write_access(project_root: str | Path) -> Path:
    """Fail early when a project root cannot be created or modified."""
    root = validate_project_root(project_root)
    if root.exists():
        if not root.is_dir():
            raise ProjectError(f"Project root is not a directory: {root}")
        writable_parent = root
    else:
        writable_parent = root.parent
        while not writable_parent.exists() and writable_parent != writable_parent.parent:
            writable_parent = writable_parent.parent
        if not writable_parent.is_dir():
            raise ProjectError(f"Project parent is not a directory: {writable_parent}")
    if not os.access(writable_parent, os.W_OK | os.X_OK):
        raise ProjectError(f"Project directory is not writable: {writable_parent}")
    return root


def now_iso() -> str:
    return datetime.now().astimezone().isoformat(timespec="milliseconds")


def _run_label_component(project_name: str | None) -> str:
    """Return a readable, filesystem-safe prefix for a generated run ID."""
    if not project_name:
        return ""
    value = "_".join(str(project_name).split())
    value = re.sub(r'[<>:"/\\|?*\x00-\x1f]+', "_", value)
    value = re.sub(r"[^\w.-]+", "_", value, flags=re.UNICODE).strip(" ._")
    return value[:80].rstrip(" ._")


def make_run_id(project_name: str | None = None) -> str:
    timestamp = datetime.now().strftime("%Y%m%dT%H%M%S")
    unique_id = f"{timestamp}_{uuid.uuid4().hex[:8]}"
    label = _run_label_component(project_name)
    return f"{label}_{unique_id}" if label else unique_id


def validate_run_id(run_id: str) -> str:
    value = str(run_id).strip()
    if not RUN_ID_RE.fullmatch(value):
        raise ValueError(
            "run_id must start with a letter or number and contain only "
            "Unicode letters, numbers, underscore, dot, or hyphen"
        )
    return value


def canonical_json_bytes(value: Mapping[str, Any]) -> bytes:
    return json.dumps(
        value,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")


def sha256_json(value: Mapping[str, Any]) -> str:
    return hashlib.sha256(canonical_json_bytes(value)).hexdigest()


def make_project_id() -> str:
    """Return an opaque identity that remains stable when a project is moved."""
    return "arkheproj_" + uuid.uuid4().hex


def legacy_project_id(project_name: str, created_at: str) -> str:
    """Derive a stable identity for schema-1 projects created before project IDs."""
    value = f"{created_at}\0{project_name}".encode("utf-8")
    return "twproj_legacy_" + hashlib.sha256(value).hexdigest()[:24]


def write_json_atomic(path: Path, value: Mapping[str, Any]) -> Path:
    """Atomically replace one JSON document in its destination directory."""
    path = Path(path).expanduser().resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{path.name}.",
        suffix=".tmp",
        dir=path.parent,
    )
    temporary_path = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="\n") as handle:
            json.dump(value, handle, indent=2, ensure_ascii=False, sort_keys=True)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary_path, path)
    except Exception:
        try:
            temporary_path.unlink(missing_ok=True)
        finally:
            raise
    return path


def read_json_object(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(Path(path).read_text(encoding="utf-8"))
    except FileNotFoundError:
        raise
    except (OSError, json.JSONDecodeError) as error:
        raise ProjectSchemaError(f"Could not read JSON document: {path}") from error
    if not isinstance(value, dict):
        raise ProjectSchemaError(f"Expected a JSON object: {path}")
    return value


def path_to_project_value(path: str | Path, project_root: Path) -> str:
    """Store project-local paths relatively and preserve external paths."""
    raw = str(path).strip()
    if not raw:
        return ""
    candidate = Path(raw).expanduser()
    if not candidate.is_absolute():
        candidate = project_root / candidate
    resolved = candidate.resolve()
    try:
        return resolved.relative_to(project_root.resolve()).as_posix()
    except ValueError:
        return str(resolved)


def project_value_to_path(value: str | Path, project_root: Path) -> Path:
    candidate = Path(value).expanduser()
    if candidate.is_absolute():
        return candidate.resolve()
    return (project_root / candidate).resolve()


def project_local_path(
    value: str | Path,
    project_root: Path,
    *,
    field_name: str,
) -> Path:
    """Resolve a path that must remain inside one validated project root."""
    root = validate_project_root(project_root)
    resolved = project_value_to_path(value, root)
    try:
        resolved.relative_to(root)
    except ValueError as error:
        raise ProjectSchemaError(
            f"project.json field {field_name!r} must stay inside the project: {resolved}"
        ) from error
    return resolved


def default_analysis_defaults() -> dict[str, Any]:
    """Capture current defaults without activating them in the legacy runner."""
    return {
        "mafft": {
            "preset": "auto",
            "adjustdirection": False,
            "extra_args": [],
        },
        "clipkit": {
            "mode": None,
            "extra_args": [],
            "note": "legacy interactive selection preserved",
        },
        "concatenation": {"mode": "allow-missing"},
        "iqtree": {
            "sequence_type": "DNA",
            "partitioned": True,
            "model": "MFP+MERGE",
            "bootstrap_flag": "-B",
            "bootstrap_replicates": 1000,
            "sh_alrt_replicates": None,
            "bnni": True,
            "redo": False,
        },
        "mrbayes": {
            "ngen": 3000000,
            "samplefreq": 1000,
            "nchains": 4,
            "nruns": 2,
            "burnin_fraction": 0.25,
            "partition_models": {},
        },
        "execution": {
            "safe_mode": True,
            "threads": "AUTO",
            "random_seed_strategy": "record_if_provided",
        },
    }


@dataclass(frozen=True)
class ProjectGeneConfig:
    gene_name: str
    input_file: str
    marker_type: str

    def __post_init__(self) -> None:
        if not self.gene_name.strip():
            raise ValueError("gene_name cannot be empty")
        if not self.input_file.strip():
            raise ValueError("input_file cannot be empty")

    def to_dict(self) -> dict[str, str]:
        return {
            "gene_name": self.gene_name,
            "input_file": self.input_file,
            "marker_type": self.marker_type,
        }

    @classmethod
    def from_dict(cls, value: Mapping[str, Any]) -> "ProjectGeneConfig":
        return cls(
            gene_name=str(value.get("gene_name") or "").strip(),
            input_file=str(value.get("input_file") or "").strip(),
            marker_type=str(value.get("marker_type") or "other").strip(),
        )


def default_gene_configs(input_dir: str | Path = "input") -> tuple[ProjectGeneConfig, ...]:
    directory = Path(input_dir)
    marker_types = {
        "COI": "protein-coding",
        "16S": "rDNA",
        "18S": "rDNA",
        "28S": "rDNA",
    }
    return tuple(
        ProjectGeneConfig(
            gene_name=gene_name,
            input_file=(directory / f"{gene_name}.fasta").as_posix(),
            marker_type=marker_types[gene_name],
        )
        for gene_name in DEFAULT_GENE_NAMES
    )


@dataclass(frozen=True)
class ProjectConfig:
    schema_version: int
    project_id: str
    project_name: str
    project_root: str
    genes: tuple[ProjectGeneConfig, ...]
    taxon_metadata_file: str
    focal_taxa: tuple[str, ...]
    biological_outgroups: tuple[str, ...]
    rooting_reference: str | tuple[str, ...] | None
    analysis_defaults: dict[str, Any]
    last_run_id: str | None
    created_at: str
    updated_at: str
    input_sources: tuple[str, ...] = ()
    accession_table: str | None = None
    target_clade: str = ""
    application_name: str = "ARKHE"
    project_format_version: int = 2
    created_with: str = "ARKHE"
    legacy_compatible: bool = True
    schema_migration: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.schema_version != PROJECT_SCHEMA_VERSION:
            raise ProjectSchemaError(
                f"Unsupported project schema_version: {self.schema_version}"
            )
        if not re.fullmatch(r"(?:arkheproj|twproj)_[A-Za-z0-9_-]+", self.project_id):
            raise ValueError("project_id is missing or invalid")
        if not self.project_name.strip():
            raise ValueError("project_name cannot be empty")
        if self.project_root != ".":
            raise ProjectSchemaError("project_root must be the portable value '.'")
        names = [gene.gene_name for gene in self.genes]
        if len(names) != len(set(names)):
            raise ValueError("Project gene names must be unique")
        if self.last_run_id is not None:
            validate_run_id(self.last_run_id)
        if isinstance(self.rooting_reference, str) and not self.rooting_reference.strip():
            raise ValueError("rooting_reference taxon ID cannot be empty")
        if isinstance(self.rooting_reference, tuple):
            if not self.rooting_reference or any(
                not str(taxon_id).strip() for taxon_id in self.rooting_reference
            ):
                raise ValueError("rooting_reference clade cannot contain empty taxon IDs")
            if len(self.rooting_reference) != len(set(self.rooting_reference)):
                raise ValueError("rooting_reference clade taxon IDs must be unique")

    @property
    def rooting_reference_taxa(self) -> tuple[str, ...]:
        if self.rooting_reference is None:
            return ()
        if isinstance(self.rooting_reference, str):
            return (self.rooting_reference,)
        return self.rooting_reference

    @property
    def rooting_reference_kind(self) -> str | None:
        if not self.rooting_reference_taxa:
            return None
        return "taxon" if len(self.rooting_reference_taxa) == 1 else "outgroup_clade"

    def to_dict(self) -> dict[str, Any]:
        document = {
            "schema_version": self.schema_version,
            "project_schema_version": self.schema_version,
            "project_id": self.project_id,
            "project_name": self.project_name,
            "project_root": self.project_root,
            "genes": [gene.to_dict() for gene in self.genes],
            "taxon_metadata_file": self.taxon_metadata_file,
            "focal_taxa": list(self.focal_taxa),
            "biological_outgroups": list(self.biological_outgroups),
            "rooting_reference": (
                list(self.rooting_reference)
                if isinstance(self.rooting_reference, tuple)
                else self.rooting_reference
            ),
            "analysis_defaults": deepcopy(self.analysis_defaults),
            "last_run_id": self.last_run_id,
            "created_at": self.created_at,
            "updated_at": self.updated_at,
            "input_sources": list(self.input_sources),
            "accession_table": self.accession_table,
            "target_clade": self.target_clade,
            "application_name": self.application_name,
            "project_format_version": self.project_format_version,
            "created_with": self.created_with,
            "legacy_compatible": self.legacy_compatible,
        }
        if self.schema_migration:
            document["schema_migration"] = deepcopy(self.schema_migration)
        return document

    @classmethod
    def create(
        cls,
        project_name: str,
        genes: Iterable[ProjectGeneConfig] | None = None,
    ) -> "ProjectConfig":
        timestamp = now_iso()
        return cls(
            schema_version=PROJECT_SCHEMA_VERSION,
            project_id=make_project_id(),
            project_name=project_name.strip(),
            project_root=".",
            # ``None`` retains the v0.6 four-marker project template.  An
            # explicit empty iterable is a valid analysis-first research
            # container whose sequence repository will be populated later.
            genes=(
                tuple(default_gene_configs())
                if genes is None
                else tuple(genes)
            ),
            taxon_metadata_file="taxa.tsv",
            focal_taxa=(),
            biological_outgroups=(),
            rooting_reference=None,
            analysis_defaults=default_analysis_defaults(),
            last_run_id=None,
            created_at=timestamp,
            updated_at=timestamp,
            input_sources=(),
            accession_table=None,
            target_clade="",
            application_name="ARKHE",
            project_format_version=2,
            created_with="ARKHE",
            legacy_compatible=True,
        )

    @classmethod
    def from_dict(cls, value: Mapping[str, Any]) -> "ProjectConfig":
        try:
            schema_version = int(value.get("schema_version"))
        except (TypeError, ValueError) as error:
            raise ProjectSchemaError("project.json is missing a valid schema_version") from error
        declared_project_version = value.get("project_schema_version", schema_version)
        try:
            declared_project_version = int(declared_project_version)
        except (TypeError, ValueError) as error:
            raise ProjectSchemaError(
                "project.json has an invalid project_schema_version"
            ) from error
        if declared_project_version != schema_version:
            raise ProjectSchemaError(
                "project.json schema_version and project_schema_version disagree"
            )
        genes_value = value.get("genes", [])
        if not isinstance(genes_value, list):
            raise ProjectSchemaError("project.json genes must be a list")
        defaults = value.get("analysis_defaults", {})
        if not isinstance(defaults, dict):
            raise ProjectSchemaError("project.json analysis_defaults must be an object")
        raw_rooting_reference = value.get("rooting_reference")
        if raw_rooting_reference is None or raw_rooting_reference == "":
            rooting_reference: str | tuple[str, ...] | None = None
        elif isinstance(raw_rooting_reference, str):
            rooting_reference = raw_rooting_reference.strip()
        elif isinstance(raw_rooting_reference, list):
            rooting_reference = tuple(
                str(taxon_id).strip() for taxon_id in raw_rooting_reference
            )
        else:
            raise ProjectSchemaError(
                "project.json rooting_reference must be a taxon ID, a list of clade taxon IDs, or null"
            )
        project_name = str(value.get("project_name") or "").strip()
        created_at = str(value.get("created_at") or now_iso())
        project_id = str(value.get("project_id") or "").strip()
        if not project_id:
            project_id = legacy_project_id(project_name, created_at)
        return cls(
            schema_version=schema_version,
            project_id=project_id,
            project_name=project_name,
            project_root=str(value.get("project_root") or "."),
            genes=tuple(ProjectGeneConfig.from_dict(gene) for gene in genes_value),
            taxon_metadata_file=str(value.get("taxon_metadata_file") or "taxa.tsv"),
            focal_taxa=tuple(str(item) for item in value.get("focal_taxa", [])),
            biological_outgroups=tuple(
                str(item) for item in value.get("biological_outgroups", [])
            ),
            rooting_reference=rooting_reference,
            analysis_defaults=deepcopy(defaults),
            last_run_id=(
                str(value["last_run_id"])
                if value.get("last_run_id") not in {None, ""}
                else None
            ),
            created_at=created_at,
            updated_at=str(value.get("updated_at") or now_iso()),
            input_sources=tuple(str(item) for item in value.get("input_sources", [])),
            accession_table=(
                str(value["accession_table"])
                if value.get("accession_table") not in {None, ""}
                else None
            ),
            target_clade=str(value.get("target_clade") or "").strip(),
            application_name=str(value.get("application_name") or "TreeWeaver"),
            project_format_version=int(value.get("project_format_version", 1)),
            created_with=str(value.get("created_with") or "TreeWeaver"),
            legacy_compatible=bool(value.get("legacy_compatible", True)),
            schema_migration=deepcopy(
                value.get("schema_migration")
                if isinstance(value.get("schema_migration"), dict)
                else {}
            ),
        )

    def updated(self, **changes: Any) -> "ProjectConfig":
        forbidden = {
            "schema_version",
            "project_id",
            "created_at",
            "project_root",
        } & changes.keys()
        if forbidden:
            raise ValueError(f"Cannot update protected project fields: {sorted(forbidden)}")
        return replace(self, updated_at=now_iso(), **changes)


@dataclass(frozen=True)
class RunConfig:
    schema_version: int
    run_id: str
    project_schema_version: int
    project_name: str
    project_snapshot: dict[str, Any]
    project_fingerprint: str
    input_dir: str
    overrides: dict[str, Any]
    created_at: str
    source: str = "project"

    @property
    def analysis_id(self) -> str:
        """Compatibility alias used by the analysis-first domain layer."""
        return self.run_id

    def __post_init__(self) -> None:
        if self.schema_version != RUN_CONFIG_SCHEMA_VERSION:
            raise ProjectSchemaError(
                f"Unsupported run_config schema_version: {self.schema_version}"
            )
        validate_run_id(self.run_id)
        if self.project_schema_version != PROJECT_SCHEMA_VERSION:
            raise ProjectSchemaError(
                f"Unsupported project snapshot schema: {self.project_schema_version}"
            )
        expected_fingerprint = sha256_json(self.project_snapshot)
        if self.project_fingerprint != expected_fingerprint:
            raise ProjectSchemaError(
                f"run_config project snapshot fingerprint mismatch for run {self.run_id}"
            )

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "run_id": self.run_id,
            "project_schema_version": self.project_schema_version,
            "project_name": self.project_name,
            "project_snapshot": deepcopy(self.project_snapshot),
            "project_fingerprint": self.project_fingerprint,
            "input_dir": self.input_dir,
            "overrides": deepcopy(self.overrides),
            "created_at": self.created_at,
            "source": self.source,
        }

    @classmethod
    def from_dict(cls, value: Mapping[str, Any]) -> "RunConfig":
        snapshot = value.get("project_snapshot", {})
        overrides = value.get("overrides", {})
        if not isinstance(snapshot, dict) or not isinstance(overrides, dict):
            raise ProjectSchemaError("run_config snapshot and overrides must be objects")
        try:
            schema_version = int(value.get("schema_version"))
            project_schema_version = int(value.get("project_schema_version"))
        except (TypeError, ValueError) as error:
            raise ProjectSchemaError("run_config has invalid schema versions") from error
        return cls(
            schema_version=schema_version,
            run_id=str(value.get("run_id") or ""),
            project_schema_version=project_schema_version,
            project_name=str(value.get("project_name") or ""),
            project_snapshot=deepcopy(snapshot),
            project_fingerprint=str(value.get("project_fingerprint") or ""),
            input_dir=str(value.get("input_dir") or "input"),
            overrides=deepcopy(overrides),
            created_at=str(value.get("created_at") or ""),
            source=str(value.get("source") or "project"),
        )


@dataclass(frozen=True)
class ProjectRun:
    project_root: Path
    run_id: str
    run_dir: Path
    config: RunConfig | "AnalysisInstanceConfig" | None
    legacy: bool = False
    dataset_snapshot: "DatasetSnapshot | None" = None

    @property
    def analysis_id(self) -> str:
        return self.run_id

    @property
    def analysis_dir(self) -> Path:
        return self.run_dir

    @property
    def analysis_config(
        self,
    ) -> "AnalysisInstanceConfig | LegacyAnalysisConfigAdapter | None":
        """Return a unified read-only view without rewriting schema-1 files."""
        if self.config is None:
            return None
        from .analysis import AnalysisInstanceConfig, LegacyAnalysisConfigAdapter

        if isinstance(self.config, AnalysisInstanceConfig):
            return self.config
        return LegacyAnalysisConfigAdapter.from_run_config(self.config)

    @property
    def analysis_type(self) -> str:
        config = self.analysis_config
        return config.analysis_type if config is not None else "legacy_unknown"

    @property
    def analysis_goal(self) -> str:
        config = self.analysis_config
        return config.analysis_goal if config is not None else "unknown"

    @property
    def dataset_id(self) -> str:
        config = self.analysis_config
        return config.dataset_id if config is not None else ""

    @property
    def workflow_id(self) -> str:
        config = self.analysis_config
        return config.workflow_id if config is not None else ""

    @property
    def parameters(self) -> dict[str, Any]:
        config = self.analysis_config
        return deepcopy(config.parameters) if config is not None else {}

    @property
    def status(self) -> str:
        """Resolve mutable execution state without writing it into run_config."""
        workflow_status_path = self.run_dir / "workflow_execution_status.json"
        if workflow_status_path.is_file():
            try:
                workflow_status = read_json_object(workflow_status_path)
            except ProjectError:
                workflow_status = {}
            state = str(workflow_status.get("overall_state") or "").strip()
            if state:
                return state.upper()
        status_path = self.run_dir / "status.json"
        if status_path.is_file():
            try:
                status = read_json_object(status_path)
            except ProjectError:
                status = {}
            execution = status.get("execution", {})
            if isinstance(execution, Mapping):
                state = str(execution.get("state") or "").strip()
                if state:
                    return state.upper()
        config = self.analysis_config
        return config.status if config is not None else "UNKNOWN"

    @property
    def artifacts(self) -> dict[str, Path]:
        return {
            "registry": self.run_dir / "artifact_registry.json",
            "directory": self.run_dir,
        }

    @property
    def logs(self) -> dict[str, Path]:
        return {"directory": self.run_dir / "logs"}

    @property
    def provenance(self) -> dict[str, Path]:
        return {
            "manifest": self.run_dir / "manifest.json",
            "workflow_status": self.run_dir / "workflow_execution_status.json",
            "run_config": self.run_dir / RUN_CONFIG_FILE_NAME,
            "dataset_snapshot": self.run_dir / "dataset_snapshot.json",
        }


@dataclass(frozen=True)
class RunSummary:
    run_id: str
    run_dir: Path
    created_at: str
    updated_at: str
    execution_state: str
    has_run_config: bool
    has_status: bool
    has_manifest: bool
    legacy: bool
    analysis_type: str = "legacy_unknown"
    analysis_goal: str = "unknown"
    dataset_id: str = ""

    @property
    def analysis_id(self) -> str:
        return self.run_id


class ProjectStore:
    """Read and write one project without depending on process cwd."""

    def __init__(self, project_root: str | Path):
        self.project_root = validate_project_root(project_root)
        self.project_file = self.project_root / PROJECT_FILE_NAME
        self.project_yaml_file = self.project_root / PROJECT_YAML_FILE_NAME
        self.project_marker_file = self.project_root / PROJECT_MARKER_FILE_NAME
        self.legacy_project_marker_file = self.project_root / LEGACY_PROJECT_MARKER_FILE_NAME
        self.runs_dir = self.project_root / "runs"

    def create(
        self,
        project_name: str | None = None,
        genes: Iterable[ProjectGeneConfig] | None = None,
    ) -> ProjectConfig:
        validate_project_write_access(self.project_root)
        if self.project_file.exists():
            raise ProjectExistsError(f"Project already exists: {self.project_file}")
        self.ensure_directories()
        config = ProjectConfig.create(project_name or self.project_root.name, genes)
        self.save(config)
        self.ensure_taxa_file(config)
        return config

    def load(self) -> ProjectConfig:
        project_file = project_local_path(
            self.project_file,
            self.project_root,
            field_name="project_file",
        )
        if not project_file.is_file():
            raise ProjectNotFoundError(f"Project file not found: {project_file}")
        config = ProjectConfig.from_dict(read_json_object(project_file))
        self.taxon_metadata_path(config)
        return config

    def save(self, config: ProjectConfig) -> Path:
        self.taxon_metadata_path(config)
        project_file = project_local_path(
            self.project_file,
            self.project_root,
            field_name="project_file",
        )
        project_yaml_file = project_local_path(
            self.project_yaml_file,
            self.project_root,
            field_name="project_yaml_file",
        )
        marker_path = (
            self.project_marker_file
            if config.application_name == "ARKHE"
            else self.legacy_project_marker_file
        )
        marker_path = project_local_path(
            marker_path,
            self.project_root,
            field_name="project_marker_file",
        )
        # Validate every destination before the first write.  A malicious or
        # stale symlink must not leave a half-created project.json behind.
        document = config.to_dict()
        result = write_json_atomic(project_file, document)
        # Existing legacy projects may already expose project.yaml. Keep that
        # compatibility file synchronized, but do not create a duplicate config
        # for a new ARKHE project: project.json is the one source of truth.
        if project_yaml_file.exists() or config.application_name != "ARKHE":
            write_json_atomic(project_yaml_file, document)
        write_json_atomic(
            marker_path,
            {
                "schema_version": PROJECT_SCHEMA_VERSION,
                "project_id": config.project_id,
                "project_file": PROJECT_FILE_NAME,
                "application_name": config.application_name,
                "project_format_version": config.project_format_version,
                "legacy_compatible": config.legacy_compatible,
            },
        )
        return result

    @property
    def project_format_label(self) -> str:
        project = self.load()
        return (
            "ARKHE project"
            if project.application_name == "ARKHE" or self.project_marker_file.is_file()
            else "ARKHE legacy-compatible project"
        )

    def backup_project_metadata(self, reason: str) -> Path:
        """Create a versioned, checksummed metadata backup before migration."""
        backup_dir = project_local_path(
            Path("backups")
            / "migrations"
            / (
                datetime.now().strftime("%Y%m%dT%H%M%S")
                + "_"
                + uuid.uuid4().hex[:8]
            ),
            self.project_root,
            field_name="migration_backup",
        )
        candidates = (
            self.project_file,
            self.project_yaml_file,
            self.project_marker_file,
            self.legacy_project_marker_file,
        )
        sources = [
            project_local_path(
                path,
                self.project_root,
                field_name="migration_backup_source",
            )
            for path in candidates
            if path.is_file()
        ]
        backup_dir.mkdir(parents=True)
        files: list[dict[str, object]] = []
        for source in sources:
            destination = backup_dir / source.name
            shutil.copy2(source, destination)
            files.append(
                {
                    "source": source.relative_to(self.project_root).as_posix(),
                    "backup": destination.name,
                    "size": destination.stat().st_size,
                    "sha256": hashlib.sha256(destination.read_bytes()).hexdigest(),
                }
            )
        write_json_atomic(
            backup_dir / "backup_manifest.json",
            {
                "schema_version": 1,
                "reason": reason,
                "created_at": now_iso(),
                "project_root": ".",
                "files": files,
            },
        )
        return backup_dir

    def migrate_legacy_marker(self) -> ProjectConfig:
        """Add ARKHE compatibility metadata without changing project identity or runs."""
        project = self.load()
        backup_dir = self.backup_project_metadata("legacy marker migration")
        migrated = replace(
            project,
            application_name="ARKHE",
            project_format_version=2,
            created_with=project.created_with or "TreeWeaver",
            legacy_compatible=True,
            schema_migration={
                "from": "treeweaver",
                "to": "arkhe",
                "project_format_from": project.project_format_version,
                "project_format_to": 2,
            },
            updated_at=now_iso(),
        )
        self.save(migrated)
        migration_log = project_local_path(
            "logs/arkhe_migration.json",
            self.project_root,
            field_name="migration_log",
        )
        write_json_atomic(
            migration_log,
            {
                "schema_version": 1,
                "project_id": project.project_id,
                "migrated_at": now_iso(),
                "legacy_marker_preserved": self.legacy_project_marker_file.is_file(),
                "results_rewritten": False,
                "metadata_backup": backup_dir.relative_to(
                    self.project_root
                ).as_posix(),
                "schema_migration": migrated.schema_migration,
            },
        )
        return migrated

    def update(self, **changes: Any) -> ProjectConfig:
        config = self.load().updated(**changes)
        self.save(config)
        return config

    def ensure(
        self,
        project_name: str | None = None,
        input_dir: str | Path | None = None,
    ) -> ProjectConfig:
        if self.project_file.is_file():
            config = self.load()
            self.ensure_directories()
            self.ensure_taxa_file(config)
            return config
        if self.has_recognizable_legacy_project():
            return self.adopt_legacy(project_name=project_name, input_dir=input_dir)
        genes = self._genes_for_input_dir(input_dir) if input_dir is not None else None
        return self.create(project_name, genes)

    def has_recognizable_legacy_project(self) -> bool:
        """Recognize an orphaned old project without writing or guessing from ``runs/``.

        A generic directory named ``runs`` is not enough evidence: many tools
        use that name.  ARKHE requires a valid managed run snapshot, or a
        readable legacy ``project_state.json`` accompanied by the old gene
        schema or one of the known numbered output directories.
        """
        try:
            runs_dir = project_local_path(
                self.runs_dir,
                self.project_root,
                field_name="runs_dir",
            )
        except ProjectSchemaError:
            return False
        if not runs_dir.is_dir():
            return False
        for candidate in runs_dir.iterdir():
            if not RUN_ID_RE.fullmatch(candidate.name):
                continue
            try:
                run_dir = project_local_path(
                    candidate,
                    self.project_root,
                    field_name="legacy_run_dir",
                )
            except ProjectSchemaError:
                continue
            if not run_dir.is_dir():
                continue
            try:
                run_config_path = project_local_path(
                    run_dir / RUN_CONFIG_FILE_NAME,
                    self.project_root,
                    field_name="legacy_run_config",
                )
                state_path = project_local_path(
                    run_dir / "project_state.json",
                    self.project_root,
                    field_name="legacy_project_state",
                )
            except ProjectSchemaError:
                continue
            if run_config_path.is_file():
                try:
                    run_config = RunConfig.from_dict(read_json_object(run_config_path))
                except (ProjectError, TypeError, ValueError):
                    pass
                else:
                    if run_config.run_id == run_dir.name:
                        return True
            if not state_path.is_file():
                continue
            try:
                state = read_json_object(state_path)
            except ProjectError:
                continue
            if isinstance(state.get("genes"), list):
                return True
            for directory_name in LEGACY_RUN_DIRECTORY_NAMES:
                try:
                    legacy_directory = project_local_path(
                        run_dir / directory_name,
                        self.project_root,
                        field_name=f"legacy directory {directory_name}",
                    )
                except ProjectSchemaError:
                    continue
                if legacy_directory.is_dir():
                    return True
        return False

    def ensure_directories(self) -> None:
        """Create the complete stable project container without a run."""
        self.project_root.mkdir(parents=True, exist_ok=True)
        relatives = (
            "input/accessions",
            "input/raw",
            "input/cleaned",
            "runs",
            "results",
            "logs",
        )
        # Resolve the full set before the first mkdir so a pre-existing symlink
        # cannot leave a partially initialized project or escape its boundary.
        targets = tuple(
            project_local_path(
                relative,
                self.project_root,
                field_name=f"project directory {relative}",
            )
            for relative in relatives
        )
        for target in targets:
            target.mkdir(parents=True, exist_ok=True)

    def taxon_metadata_path(self, config: ProjectConfig | None = None) -> Path:
        project = config or self.load()
        return project_local_path(
            project.taxon_metadata_file,
            self.project_root,
            field_name="taxon_metadata_file",
        )

    def ensure_taxa_file(self, config: ProjectConfig | None = None) -> Path:
        """Create a project-level taxa.tsv template without overwriting metadata."""
        from .taxa import create_taxa_template

        project = config or self.load()
        return create_taxa_template(self.taxon_metadata_path(project))

    def _genes_for_input_dir(self, input_dir: str | Path | None) -> tuple[ProjectGeneConfig, ...]:
        if input_dir is None:
            return default_gene_configs()
        directory = Path(input_dir).expanduser()
        if not directory.is_absolute():
            directory = (self.project_root / directory).resolve()
        stored_directory = path_to_project_value(directory, self.project_root)
        return default_gene_configs(stored_directory)

    def adopt_legacy(
        self,
        project_name: str | None = None,
        input_dir: str | Path | None = None,
    ) -> ProjectConfig:
        """Create project.json from legacy run metadata without modifying runs."""
        if self.project_file.exists():
            return self.load()
        if not self.has_recognizable_legacy_project():
            raise ProjectNotFoundError(
                f"No recognizable ARKHE legacy project found: {self.project_root}"
            )
        summaries = self.list_runs()
        latest = summaries[0] if summaries else None
        genes: list[ProjectGeneConfig] = []
        outgroups: tuple[str, ...] = ()
        if latest is not None:
            legacy_state_path = project_local_path(
                latest.run_dir / "project_state.json",
                self.project_root,
                field_name="legacy_project_state",
            )
            if legacy_state_path.is_file():
                try:
                    legacy_state = read_json_object(legacy_state_path)
                except ProjectSchemaError:
                    legacy_state = {}
                raw_genes = legacy_state.get("genes", [])
                if isinstance(raw_genes, list):
                    for raw_gene in raw_genes:
                        if not isinstance(raw_gene, dict):
                            continue
                        gene_name = str(raw_gene.get("gene_name") or "").strip()
                        original = str(raw_gene.get("original_fasta") or "").strip()
                        if not gene_name or not original:
                            continue
                        resolved = project_value_to_path(original, latest.run_dir)
                        genes.append(
                            ProjectGeneConfig(
                                gene_name=gene_name,
                                input_file=path_to_project_value(resolved, self.project_root),
                                marker_type=str(raw_gene.get("marker_type") or "other"),
                            )
                        )
                outgroup_text = str(legacy_state.get("outgroup") or "").strip()
                if outgroup_text:
                    outgroups = tuple(outgroup_text.split())
        if not genes:
            genes = list(self._genes_for_input_dir(input_dir))
        backup_dir = self.backup_project_metadata("legacy project adoption")
        self.ensure_directories()
        config = ProjectConfig.create(project_name or self.project_root.name, genes)
        config = replace(
            config,
            biological_outgroups=outgroups,
            last_run_id=latest.run_id if latest is not None else None,
            updated_at=now_iso(),
        )
        self.save(config)
        self.ensure_taxa_file(config)
        write_json_atomic(
            project_local_path(
                "logs/arkhe_migration.json",
                self.project_root,
                field_name="migration_log",
            ),
            {
                "schema_version": 1,
                "project_id": config.project_id,
                "migrated_at": now_iso(),
                "results_rewritten": False,
                "metadata_backup": backup_dir.relative_to(
                    self.project_root
                ).as_posix(),
                "source": "recognizable legacy project",
            },
        )
        return config

    def create_run(
        self,
        run_id: str | None = None,
        input_dir: str | Path | None = None,
        overrides: Mapping[str, Any] | None = None,
    ) -> ProjectRun:
        project = self.load()
        selected_run_id = validate_run_id(run_id or make_run_id(project.project_name))
        runs_dir = project_local_path(
            self.runs_dir,
            self.project_root,
            field_name="runs_dir",
        )
        run_dir = project_local_path(
            runs_dir / selected_run_id,
            self.project_root,
            field_name="run_dir",
        )
        tmp_dir = project_local_path(
            run_dir / "tmp",
            self.project_root,
            field_name="run_tmp_dir",
        )
        log_dir = project_local_path(
            run_dir / "logs",
            self.project_root,
            field_name="run_log_dir",
        )
        if run_dir.exists():
            raise RunExistsError(f"Run already exists: {run_dir}")
        run_dir.mkdir(parents=True)
        tmp_dir.mkdir()
        log_dir.mkdir()
        stored_input = path_to_project_value(input_dir or "input", self.project_root)
        snapshot = project.to_dict()
        run_config = RunConfig(
            schema_version=RUN_CONFIG_SCHEMA_VERSION,
            run_id=selected_run_id,
            project_schema_version=project.schema_version,
            project_name=project.project_name,
            project_snapshot=snapshot,
            project_fingerprint=sha256_json(snapshot),
            input_dir=stored_input,
            overrides=deepcopy(dict(overrides or {})),
            created_at=now_iso(),
            source="project",
        )
        write_json_atomic(
            project_local_path(
                run_dir / RUN_CONFIG_FILE_NAME,
                self.project_root,
                field_name="run_config_file",
            ),
            run_config.to_dict(),
        )
        self.save(project.updated(last_run_id=selected_run_id))
        return ProjectRun(
            project_root=self.project_root,
            run_id=selected_run_id,
            run_dir=run_dir,
            config=run_config,
            legacy=False,
        )

    def create_analysis(
        self,
        dataset_snapshot: "DatasetSnapshot",
        *,
        analysis_type: str,
        analysis_goal: str,
        workflow_id: str,
        parameters: Mapping[str, Any],
        analysis_id: str | None = None,
        input_dir: str | Path | None = None,
        overrides: Mapping[str, Any] | None = None,
        input_materializer: Callable[[Path], object] | None = None,
    ) -> ProjectRun:
        """Atomically create one schema-2 AnalysisInstance in ``runs/``.

        This is intentionally separate from :meth:`create_run`; the latter
        remains the byte-compatible schema-1 writer used by the 0.6 workflow.
        """
        from .analysis import (
            AnalysisInstanceConfig,
            DatasetSnapshot,
            write_dataset_snapshot,
        )

        if not isinstance(dataset_snapshot, DatasetSnapshot):
            raise TypeError("dataset_snapshot must be a DatasetSnapshot")
        project = self.load()
        selected_analysis_id = validate_run_id(
            analysis_id or dataset_snapshot.analysis_id
        )
        if dataset_snapshot.analysis_id != selected_analysis_id:
            raise ProjectSchemaError(
                "DatasetSnapshot analysis_id does not match the requested analysis_id"
            )
        if dataset_snapshot.project_id != project.project_id:
            raise ProjectSchemaError(
                "DatasetSnapshot belongs to a different project"
            )
        runs_dir = project_local_path(
            self.runs_dir,
            self.project_root,
            field_name="runs_dir",
        )
        run_dir = project_local_path(
            runs_dir / selected_analysis_id,
            self.project_root,
            field_name="analysis_dir",
        )
        if run_dir.exists():
            raise RunExistsError(f"Analysis already exists: {run_dir}")
        runs_dir.mkdir(parents=True, exist_ok=True)
        stored_input = path_to_project_value(
            input_dir or Path("runs") / selected_analysis_id / "inputs",
            self.project_root,
        )
        project_snapshot = project.to_dict()
        config = AnalysisInstanceConfig.create(
            analysis_id=selected_analysis_id,
            project_id=project.project_id,
            project_schema_version=project.schema_version,
            project_name=project.project_name,
            project_snapshot=project_snapshot,
            analysis_type=analysis_type,
            analysis_goal=analysis_goal,
            dataset=dataset_snapshot,
            workflow_id=workflow_id,
            parameters=parameters,
            input_dir=stored_input,
            overrides=overrides,
        )

        staging_dir = Path(
            tempfile.mkdtemp(
                prefix=f".{selected_analysis_id}.",
                suffix=".tmp",
                dir=runs_dir,
            )
        ).resolve()
        try:
            project_local_path(
                staging_dir,
                self.project_root,
                field_name="analysis_staging_dir",
            )
            (staging_dir / "tmp").mkdir()
            (staging_dir / "logs").mkdir()
            (staging_dir / "inputs").mkdir()
            if input_materializer is not None:
                input_materializer(staging_dir / "inputs")
            write_json_atomic(
                staging_dir / RUN_CONFIG_FILE_NAME,
                config.to_dict(),
            )
            write_dataset_snapshot(
                staging_dir / "dataset_snapshot.json",
                dataset_snapshot,
            )
            os.replace(staging_dir, run_dir)
        except Exception:
            shutil.rmtree(staging_dir, ignore_errors=True)
            raise

        self.save(project.updated(last_run_id=selected_analysis_id))
        return ProjectRun(
            project_root=self.project_root,
            run_id=selected_analysis_id,
            run_dir=run_dir,
            config=config,
            legacy=False,
            dataset_snapshot=dataset_snapshot,
        )

    def create_analysis_instance(
        self,
        dataset_snapshot: "DatasetSnapshot",
        **values: Any,
    ) -> ProjectRun:
        """Explicit long-form alias for :meth:`create_analysis`."""
        return self.create_analysis(dataset_snapshot, **values)

    def open_run(self, run_id: str) -> ProjectRun:
        selected_run_id = validate_run_id(run_id)
        run_dir = project_local_path(
            self.runs_dir / selected_run_id,
            self.project_root,
            field_name="run_dir",
        )
        if not run_dir.is_dir():
            raise RunNotFoundError(f"Run not found: {run_dir}")
        run_config_path = run_dir / RUN_CONFIG_FILE_NAME
        if run_config_path.is_file():
            document = read_json_object(run_config_path)
            try:
                schema_version = int(document.get("schema_version"))
            except (TypeError, ValueError) as error:
                raise ProjectSchemaError(
                    f"run_config has no valid schema_version: {run_config_path}"
                ) from error
            dataset_snapshot = None
            if schema_version == RUN_CONFIG_SCHEMA_VERSION:
                config: RunConfig | AnalysisInstanceConfig = RunConfig.from_dict(
                    document
                )
            elif schema_version == 2:
                from .analysis import AnalysisInstanceConfig, DatasetSnapshot

                config = AnalysisInstanceConfig.from_dict(document)
                dataset_path = run_dir / "dataset_snapshot.json"
                if not dataset_path.is_file():
                    raise ProjectSchemaError(
                        f"AnalysisInstance is missing dataset_snapshot.json: {run_dir}"
                    )
                dataset_snapshot = DatasetSnapshot.from_dict(
                    read_json_object(dataset_path)
                )
                if dataset_snapshot.analysis_id != config.analysis_id:
                    raise ProjectSchemaError(
                        "DatasetSnapshot analysis_id does not match run_config"
                    )
                if dataset_snapshot.dataset_id != config.dataset_id:
                    raise ProjectSchemaError(
                        "DatasetSnapshot dataset_id does not match run_config"
                    )
                if dataset_snapshot.dataset_hash != config.dataset_hash:
                    raise ProjectSchemaError(
                        "DatasetSnapshot dataset_hash does not match run_config"
                    )
                if dataset_snapshot.project_id != config.project_id:
                    raise ProjectSchemaError(
                        "DatasetSnapshot project_id does not match run_config"
                    )
            else:
                raise ProjectSchemaError(
                    f"Unsupported run_config schema_version: {schema_version}"
                )
            if config.run_id != selected_run_id:
                raise ProjectSchemaError(
                    f"run_config run_id does not match directory: {run_dir}"
                )
            return ProjectRun(
                self.project_root,
                selected_run_id,
                run_dir,
                config,
                False,
                dataset_snapshot,
            )
        return ProjectRun(self.project_root, selected_run_id, run_dir, None, True)

    def open_analysis(self, analysis_id: str) -> ProjectRun:
        """Open v1 or v2 as an AnalysisInstance view without writing files."""
        return self.open_run(analysis_id)

    def latest_run(self) -> ProjectRun:
        project = self.load()
        if project.last_run_id:
            try:
                return self.open_run(project.last_run_id)
            except RunNotFoundError:
                pass
        summaries = self.list_runs()
        if not summaries:
            raise RunNotFoundError(f"Project has no runs: {self.project_root}")
        return self.open_run(summaries[0].run_id)

    def latest_analysis(self) -> ProjectRun:
        return self.latest_run()

    def list_runs(self) -> list[RunSummary]:
        runs_dir = project_local_path(
            self.runs_dir,
            self.project_root,
            field_name="runs_dir",
        )
        if not runs_dir.is_dir():
            return []
        summaries: list[RunSummary] = []
        for path in runs_dir.iterdir():
            if not RUN_ID_RE.fullmatch(path.name):
                continue
            run_dir = project_local_path(
                path,
                self.project_root,
                field_name="run_dir",
            )
            if run_dir.is_dir():
                summaries.append(self._summarize_run(run_dir))
        return sorted(
            summaries,
            key=lambda item: (item.created_at, item.run_id),
            reverse=True,
        )

    def list_analyses(self) -> list[RunSummary]:
        """List v1 and v2 instances without materializing migrations."""
        return self.list_runs()

    def _summarize_run(self, run_dir: Path) -> RunSummary:
        run_config_path = project_local_path(
            run_dir / RUN_CONFIG_FILE_NAME,
            self.project_root,
            field_name="run_config_file",
        )
        status_path = project_local_path(
            run_dir / "status.json",
            self.project_root,
            field_name="run_status_file",
        )
        manifest_path = project_local_path(
            run_dir / "manifest.json",
            self.project_root,
            field_name="run_manifest_file",
        )
        created_at = datetime.fromtimestamp(run_dir.stat().st_mtime).astimezone().isoformat(
            timespec="seconds"
        )
        analysis_type = "legacy_unknown"
        analysis_goal = "unknown"
        dataset_id = ""
        if run_config_path.is_file():
            try:
                document = read_json_object(run_config_path)
                schema_version = int(document.get("schema_version"))
                if schema_version == RUN_CONFIG_SCHEMA_VERSION:
                    config = RunConfig.from_dict(document)
                    from .analysis import LegacyAnalysisConfigAdapter

                    analysis_view = LegacyAnalysisConfigAdapter.from_run_config(config)
                    created_at = config.created_at
                    analysis_type = analysis_view.analysis_type
                    analysis_goal = analysis_view.analysis_goal
                    dataset_id = analysis_view.dataset_id
                elif schema_version == 2:
                    from .analysis import AnalysisInstanceConfig

                    config = AnalysisInstanceConfig.from_dict(document)
                    created_at = config.created_at
                    analysis_type = config.analysis_type
                    analysis_goal = config.analysis_goal
                    dataset_id = config.dataset_id
            except (ProjectError, TypeError, ValueError):
                pass
        execution_state = "unknown"
        updated_at = created_at
        if status_path.is_file():
            try:
                status = read_json_object(status_path)
            except ProjectError:
                status = {}
            execution = status.get("execution", {})
            if isinstance(execution, dict):
                execution_state = str(execution.get("state") or "unknown")
            updated_at = str(status.get("updated_at") or updated_at)
        workflow_status_path = run_dir / "workflow_execution_status.json"
        if workflow_status_path.is_file():
            try:
                workflow_status = read_json_object(workflow_status_path)
            except ProjectError:
                workflow_status = {}
            phase5_state = str(workflow_status.get("overall_state") or "")
            if phase5_state:
                execution_state = phase5_state.lower()
                updated_at = str(workflow_status.get("updated_at") or updated_at)
        return RunSummary(
            run_id=run_dir.name,
            run_dir=run_dir.resolve(),
            created_at=created_at,
            updated_at=updated_at,
            execution_state=execution_state,
            has_run_config=run_config_path.is_file(),
            has_status=status_path.is_file(),
            has_manifest=manifest_path.is_file(),
            legacy=not run_config_path.is_file(),
            analysis_type=analysis_type,
            analysis_goal=analysis_goal,
            dataset_id=dataset_id,
        )


def _platform_config_base() -> Path:
    if os.name == "nt":
        return Path(os.environ.get("APPDATA", Path.home())).expanduser().resolve()
    if sys.platform == "darwin":
        return (Path.home() / "Library" / "Application Support").resolve()
    return Path(os.environ.get("XDG_CONFIG_HOME", Path.home() / ".config")).expanduser().resolve()


def legacy_registry_path() -> Path:
    explicit = os.environ.get("TREEWEAVER_CONFIG_HOME")
    if explicit:
        return Path(explicit).expanduser().resolve() / REGISTRY_FILE_NAME
    return _platform_config_base() / "treeweaver" / REGISTRY_FILE_NAME


def legacy_registry_paths() -> tuple[Path, ...]:
    """Return previous registry locations in read-only migration order."""
    explicit = os.environ.get("TREEWEAVER_CONFIG_HOME")
    if explicit:
        return (legacy_registry_path(),)
    if sys.platform == "darwin":
        # ARKHE 0.5.5 moved macOS configuration to Application Support.
        # Keep both pre-move ARKHE and TreeWeaver recent-project lists readable.
        candidates = [
            (Path.home() / ".config" / "arkhe" / REGISTRY_FILE_NAME).resolve(),
            legacy_registry_path(),
            (Path.home() / ".config" / "treeweaver" / REGISTRY_FILE_NAME).resolve(),
        ]
    else:
        candidates = [legacy_registry_path()]
    return tuple(dict.fromkeys(candidates))


def default_registry_path() -> Path:
    explicit = os.environ.get("ARKHE_CONFIG_HOME")
    if explicit:
        return Path(explicit).expanduser().resolve() / REGISTRY_FILE_NAME
    # An explicitly supplied legacy location remains both the read and write
    # target so existing automation is not silently disconnected.
    if os.environ.get("TREEWEAVER_CONFIG_HOME"):
        return legacy_registry_path()
    folder = "ARKHE" if sys.platform == "darwin" else "arkhe"
    return _platform_config_base() / folder / REGISTRY_FILE_NAME


class ProjectRegistry:
    """Machine-local project history; never part of scientific provenance."""

    def __init__(self, path: str | Path | None = None):
        self.path = Path(path).expanduser().resolve() if path else default_registry_path()
        self.legacy_paths = () if path else legacy_registry_paths()
        self.legacy_path = self.legacy_paths[0] if self.legacy_paths else None

    def load(self) -> dict[str, Any]:
        read_path = self.path
        if not read_path.is_file():
            read_path = next(
                (
                    candidate
                    for candidate in self.legacy_paths
                    if candidate != self.path and candidate.is_file()
                ),
                read_path,
            )
        if not read_path.is_file():
            return {
                "schema_version": REGISTRY_SCHEMA_VERSION,
                "last_project": None,
                "projects": [],
            }
        try:
            value = read_json_object(read_path)
        except ProjectError:
            return {
                "schema_version": REGISTRY_SCHEMA_VERSION,
                "last_project": None,
                "projects": [],
            }
        if value.get("schema_version") != REGISTRY_SCHEMA_VERSION:
            return {
                "schema_version": REGISTRY_SCHEMA_VERSION,
                "last_project": None,
                "projects": [],
            }
        projects = value.get("projects")
        if not isinstance(projects, list):
            projects = []
        return {
            "schema_version": REGISTRY_SCHEMA_VERSION,
            "last_project": value.get("last_project"),
            "projects": projects,
        }

    def _validated_write_path(self) -> Path:
        try:
            validate_user_write_root(
                self.path.parent,
                purpose="ARKHE recent-project registry directory",
            )
        except ConfigurationError as error:
            raise ProjectError(str(error)) from error
        return self.path

    def remember(self, project_root: str | Path) -> Path:
        resolved = str(validate_project_root(project_root))
        document = self.load()
        projects = [
            entry
            for entry in document["projects"]
            if isinstance(entry, dict) and entry.get("path") != resolved
        ]
        projects.insert(0, {"path": resolved, "last_opened": now_iso()})
        document["projects"] = projects[:20]
        document["last_project"] = resolved
        write_json_atomic(self._validated_write_path(), document)
        return Path(resolved)

    def replace_moved_path(self, old_path: str | Path, new_path: str | Path) -> Path:
        """Replace one local history path after explicit move classification."""
        old = str(Path(old_path).expanduser().resolve())
        new = str(validate_project_root(new_path))
        document = self.load()
        projects = [
            entry for entry in document["projects"]
            if isinstance(entry, dict) and entry.get("path") not in {old, new}
        ]
        projects.insert(0, {"path": new, "last_opened": now_iso()})
        document["projects"] = projects[:20]
        document["last_project"] = new
        write_json_atomic(self._validated_write_path(), document)
        return Path(new)

    def last_project(self, require_exists: bool = True) -> Path | None:
        value = self.load().get("last_project")
        if not value:
            return None
        try:
            path = Path(str(value)).expanduser().resolve()
        except (OSError, ValueError):
            return None
        if unsafe_project_root_reason(path) is not None:
            return None
        if require_exists and not (path / PROJECT_FILE_NAME).is_file():
            return None
        return path

    def recent_projects(self, require_exists: bool = True) -> list[Path]:
        paths = []
        for entry in self.load().get("projects", []):
            if not isinstance(entry, dict) or not entry.get("path"):
                continue
            try:
                path = Path(str(entry["path"])).expanduser().resolve()
            except (OSError, ValueError):
                continue
            if unsafe_project_root_reason(path) is not None:
                continue
            if not require_exists or (path / PROJECT_FILE_NAME).is_file():
                paths.append(path)
        return paths
