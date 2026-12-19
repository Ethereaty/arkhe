"""Console presentation and input adapter for the project launcher.

This module is intentionally limited to menu presentation, user input, and
read-only dashboard assembly. Scientific actions remain in the stable
application runner, and persistent mutations remain in the implementation
package.
"""

from __future__ import annotations

import os
import re
import shlex
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable, Literal

from . import project as project_storage
from . import taxa as taxa_metadata
from .artifact_registry import ArtifactRegistry, ArtifactRegistryError, project_identifier
from .artifacts import ArtifactCounts, ArtifactSelection
from .dependency_graph import STEP_LABELS
from .workflow import StepState, WorkflowPlan
from .presets import IQTREE_PRESETS, MAFFT_PRESETS, MRBAYES_PRESETS
from .workflow_schema import AnalysisTarget, ResolvedWorkflow
from .saturation import (
    DatasetDecision,
    SaturationMeasurement,
    SaturationRecord,
    make_saturation_record,
)
from .mrbayes_continue import ContinueCandidate, discover_continue_candidate
from .brand import APPLICATION_NAME, APPLICATION_NAME_ZH, APPLICATION_TAGLINE
from .resource_settings import RESOURCE_LABELS, make_iqtree_resource_setting
from .i18n import ENGLISH, SIMPLIFIED_CHINESE, display_settings, normalize_language, translate


WorkflowDisplayState = Literal["complete", "active", "attention", "pending"]
RunMode = Literal["semi_auto", "full_auto"]
EXIT_COMMANDS = frozenset({"q", "quit", "exit"})


class ApplicationExitRequested(BaseException):
    """Control-flow signal raised when the user enters a global exit command.

    Like ``KeyboardInterrupt`` and ``SystemExit``, this deliberately bypasses
    broad ``except Exception`` step handlers so quitting can never be recorded
    as a failed scientific operation.
    """


class WorkflowSetupCancelled(Exception):
    """Return from a multi-screen task setup without exiting ARKHE."""


def is_exit_command(value: str) -> bool:
    return str(value).strip().casefold() in EXIT_COMMANDS


@dataclass(frozen=True)
class MenuEntry:
    """One selectable console-menu entry with a stable internal key."""

    key: str
    label: str


@dataclass(frozen=True)
class ProjectChoice:
    """One recent project that can be selected without retyping its path."""

    path: Path
    project_name: str
    last_run_id: str | None


@dataclass(frozen=True)
class NewProjectRequest:
    """Validated text collected for creation by the project core."""

    project_root: Path
    project_name: str


@dataclass(frozen=True)
class WorkflowDisplayRow:
    """Read-only display state derived from an existing run status."""

    label: str
    state: WorkflowDisplayState


@dataclass(frozen=True)
class ProjectMenuSummary:
    """Structured project dashboard shown after a project is opened."""

    project_name: str
    project_root: Path
    gene_names: tuple[str, ...]
    taxa_count: int | None
    ingroup_count: int | None
    outgroup_count: int | None
    focal_count: int | None
    current_run_id: str | None
    current_run_state: str
    current_run_dir: Path | None
    workflow: tuple[WorkflowDisplayRow, ...]
    recommendation: str
    metadata_notice: str = ""
    warning_count: int = 0
    blocked_count: int = 0
    artifact_counts: ArtifactCounts | None = None
    primary_artifacts: tuple[str, ...] = ()
    recommended_inputs: tuple[str, ...] = ()
    stale_reasons: tuple[str, ...] = ()
    input_data_state: str = "not configured"
    valid_prepared_count: int = 0
    reusable_matrix_count: int = 0
    formal_result_count: int = 0
    test_result_count: int = 0
    unfinished_run_ids: tuple[str, ...] = ()
    recent_run_ids: tuple[str, ...] = ()
    mrbayes_continue_run_ids: tuple[str, ...] = ()

    @property
    def has_unfinished_work(self) -> bool:
        return bool(self.unfinished_run_ids)


@dataclass(frozen=True)
class WorkflowPlanChoice:
    """The one overall decision collected before a recommended run."""

    action: Literal["start", "modify", "sources", "cancel"]


@dataclass(frozen=True)
class ArtifactCandidateChoice:
    """A CLI decision; registration and validation remain core operations."""

    action: Literal["recommended", "existing", "import", "sources", "cancel"]
    artifact_id: str = ""
    external_path: Path | None = None


def _run_status_steps(run_dir: Path | None) -> dict[str, object]:
    if run_dir is None:
        return {}
    status_path = run_dir / "status.json"
    if not status_path.is_file():
        return {}
    try:
        status = project_storage.read_json_object(status_path)
    except project_storage.ProjectError:
        return {}
    execution = status.get("execution")
    if not isinstance(execution, dict):
        return {}
    steps = execution.get("steps")
    return steps if isinstance(steps, dict) else {}


def _workflow_status(run_dir: Path | None) -> dict[str, object]:
    if run_dir is None:
        return {}
    for name in ("workflow_execution_status.json", "workflow_status.json"):
        path = run_dir / name
        if not path.is_file():
            continue
        try:
            return project_storage.read_json_object(path)
        except project_storage.ProjectError:
            continue
    return {}


def _workflow_display_state(states: Iterable[str]) -> WorkflowDisplayState:
    values = tuple(states)
    if values and all(
        value in {StepState.COMPLETED.value, StepState.COMPLETED_WITH_WARNINGS.value}
        for value in values
    ):
        return "complete"
    if any(
        value in {
            StepState.FAILED.value,
            StepState.INTERRUPTED.value,
            StepState.STALE.value,
            StepState.BLOCKED.value,
            StepState.COMPLETED_WITH_WARNINGS.value,
        }
        for value in values
    ):
        return "attention"
    if any(value in {StepState.READY.value, StepState.RUNNING.value} for value in values):
        return "active"
    return "pending"


def _display_state_for_steps(
    steps: dict[str, object],
    step_names: Iterable[str],
) -> WorkflowDisplayState:
    expected = tuple(step_names)
    states: list[str] = []
    for name in expected:
        value = steps.get(name)
        if isinstance(value, dict):
            states.append(str(value.get("state") or ""))
        else:
            states.append("")
    if states and all(state == "succeeded" for state in states):
        return "complete"
    if any(state in {"failed", "warning"} for state in states):
        return "attention"
    if any(state in {"succeeded", "dry_run", "skipped", "interrupted"} for state in states):
        return "active"
    return "pending"


def _current_run_summary(
    store: project_storage.ProjectStore,
    current_run_id: str | None,
) -> project_storage.RunSummary | None:
    summaries = store.list_runs()
    selected_run_id = current_run_id
    if selected_run_id is None:
        selected_run_id = store.load().last_run_id
    if selected_run_id is None and summaries:
        selected_run_id = summaries[0].run_id
    return next(
        (summary for summary in summaries if summary.run_id == selected_run_id),
        None,
    )


def build_project_menu_summary(
    store: project_storage.ProjectStore,
    current_run_id: str | None = None,
    *, language: str | None = None,
) -> ProjectMenuSummary:
    """Build a read-only dashboard from already-persisted planner/run records."""
    project = store.load()
    run_summary = _current_run_summary(store, current_run_id)
    run_dir = run_summary.run_dir if run_summary is not None else None

    taxa_count: int | None = None
    ingroup_count: int | None = None
    outgroup_count: int | None = None
    focal_count: int | None = None
    metadata_notice = ""
    try:
        metadata = taxa_metadata.read_taxa_tsv(store.taxon_metadata_path(project))
    except taxa_metadata.TaxaError as error:
        metadata_notice = translate("Cannot read taxa.tsv: {}", language).format(error)
    else:
        taxa_count = len(metadata.records)
        ingroup_count = len(metadata.taxa_for_role("ingroup"))
        outgroup_count = len(metadata.taxa_for_role("outgroup"))
        focal_count = len(metadata.focal_taxa)
        if metadata.definition_issues:
            metadata_notice = (
                translate("taxa.tsv has {} duplicate or conflicting definitions. Run the metadata audit.", language).format(len(metadata.definition_issues))
            )

    configured_gene_names = {gene.gene_name for gene in project.genes}
    has_four_gene_config = set(project_storage.DEFAULT_GENE_NAMES).issubset(
        configured_gene_names
    )
    configured_files_exist = bool(project.genes) and all(
        project_storage.project_value_to_path(gene.input_file, store.project_root).is_file()
        for gene in project.genes
    )
    existing_input_count = sum(
        project_storage.project_value_to_path(gene.input_file, store.project_root).is_file()
        for gene in project.genes
    )
    input_state: WorkflowDisplayState = (
        "complete" if has_four_gene_config and configured_files_exist else "pending"
    )

    planner_status = _workflow_status(run_dir)
    raw_planner_steps = planner_status.get("steps", {})
    planner_steps = raw_planner_steps if isinstance(raw_planner_steps, dict) else {}
    if planner_steps:
        def planned_state(*names: str) -> WorkflowDisplayState:
            return _workflow_display_state(
                str(planner_steps.get(name, {}).get("state") or "")
                for name in names
                if isinstance(planner_steps.get(name), dict)
            )

        workflow = (
            WorkflowDisplayRow("Input configured", planned_state("input_validation")),
            WorkflowDisplayRow("FASTA QC", planned_state("fasta_qc")),
            WorkflowDisplayRow(
                "Taxon overlap",
                planned_state("taxon_audit", "taxon_overlap"),
            ),
            WorkflowDisplayRow("Alignment", planned_state("mafft", "clipkit")),
            WorkflowDisplayRow("Concatenation", planned_state("concatenation")),
            WorkflowDisplayRow("IQ-TREE", planned_state("iqtree")),
            WorkflowDisplayRow("MrBayes", planned_state("mrbayes")),
            WorkflowDisplayRow(
                "Rooting and final trees",
                planned_state("ml_rooting", "bi_rooting", "rooting_comparison"),
            ),
            WorkflowDisplayRow("Final report", planned_state("final_report")),
        )
    else:
        steps = _run_status_steps(run_dir)
        workflow = (
            WorkflowDisplayRow("Input configured", input_state),
            WorkflowDisplayRow("FASTA QC", _display_state_for_steps(steps, ("FASTA QC and header cleaning",))),
            WorkflowDisplayRow("Taxon overlap", _display_state_for_steps(steps, ("Taxon overlap check",))),
            WorkflowDisplayRow("Alignment", _display_state_for_steps(steps, ("MAFFT alignment", "ClipKIT trimming"))),
            WorkflowDisplayRow("Concatenation", _display_state_for_steps(steps, ("Concatenate gene matrices",))),
            WorkflowDisplayRow("IQ-TREE", _display_state_for_steps(steps, ("Run IQ-TREE",))),
            WorkflowDisplayRow("MrBayes", _display_state_for_steps(steps, ("Run MrBayes",))),
            WorkflowDisplayRow("Rooting and final trees", _display_state_for_steps(steps, ("Merge ML/BI support values",))),
            WorkflowDisplayRow("Final report", _display_state_for_steps(steps, ("Generate method summary",))),
        )

    counts: ArtifactCounts | None = None
    primary_artifacts: tuple[str, ...] = ()
    stale_reasons: tuple[str, ...] = ()
    artifact_paths: dict[str, str] = {}
    if run_summary is not None:
        registry_path = run_summary.run_dir / "artifact_registry.json"
        if registry_path.is_file():
            try:
                registry = ArtifactRegistry.load(
                    store.project_root,
                    run_summary.run_id,
                    registry_path,
                    project_identifier(project),
                )
            except (ArtifactRegistryError, project_storage.ProjectError, ValueError):
                registry = None
            if registry is not None:
                counts = registry.counts
                artifact_paths = {
                    item.artifact_id: item.path for item in registry.artifacts
                }
                primary_artifacts = tuple(
                    item.path
                    for item in registry.artifacts
                    if item.artifact_class.value == "primary"
                    and item.status.value == "valid"
                    and item.run_id in {run_summary.run_id, "project"}
                )
                stale_reasons = tuple(
                    f"{item.path}: {item.stale_reason}"
                    for item in registry.artifacts
                    if item.status.value == "stale"
                )

    recommended_step = planner_status.get("recommended_next_step")
    selected = planner_status.get("selected_artifacts", {})
    recommended_inputs: tuple[str, ...] = ()
    if isinstance(recommended_step, str) and isinstance(selected, dict):
        values = selected.get(recommended_step, [])
        if isinstance(values, list):
            recommended_inputs = tuple(
                artifact_paths.get(str(item), str(item)) for item in values
            )
    blocked = planner_status.get("blocked_steps", [])
    warnings = planner_status.get("warnings", [])
    run_summaries = store.list_runs()
    unfinished_states = {
        "unknown",
        "created",
        "pending",
        "not_run",
        "running",
        "failed",
        "interrupted",
        "blocked",
        "waiting",
        "waiting_for_approval",
        "waiting_for_saturation_result",
    }
    unfinished = tuple(
        item.run_id
        for item in run_summaries
        if item.execution_state.lower() in unfinished_states
    )
    mrbayes_continue_runs = tuple(
        item.run_id
        for item in run_summaries
        if discover_continue_candidate(item.run_dir) is not None
    )
    prepared_count = counts.primary if counts is not None else 0
    reusable_matrices = 0
    if run_summary is not None and registry_path.is_file() and registry is not None:
        reusable_matrices = sum(
            1
            for item in registry.artifacts
            if item.artifact_type == "concatenated_matrix"
            and item.status.value == "valid"
            and item.project_id == project_identifier(project)
        )
    formal_count = 0
    test_count = 0
    for item in run_summaries:
        run_config_path = item.run_dir / project_storage.RUN_CONFIG_FILE_NAME
        if not run_config_path.is_file():
            continue
        try:
            run_config = project_storage.RunConfig.from_dict(
                project_storage.read_json_object(run_config_path)
            )
        except project_storage.ProjectError:
            continue
        label = str(
            run_config.overrides.get("result_label")
            or run_config.overrides.get("preset")
            or ""
        ).upper()
        if label in {"FORMAL", "FORMAL_CANDIDATE", "FORMAL_COMPLETE"}:
            formal_count += 1
        if label in {"TEST", "VALIDATION"}:
            test_count += 1

    return ProjectMenuSummary(
        project_name=project.project_name,
        project_root=store.project_root,
        gene_names=tuple(gene.gene_name for gene in project.genes),
        taxa_count=taxa_count,
        ingroup_count=ingroup_count,
        outgroup_count=outgroup_count,
        focal_count=focal_count,
        current_run_id=run_summary.run_id if run_summary is not None else None,
        current_run_state=(
            run_summary.execution_state if run_summary is not None else "not created"
        ),
        current_run_dir=run_dir,
        workflow=workflow,
        recommendation=(
            STEP_LABELS.get(str(recommended_step), str(recommended_step))
            if recommended_step
            else translate("Create a guided workflow or add sequences first.", language)
        ),
        metadata_notice=metadata_notice,
        warning_count=len(warnings) if isinstance(warnings, list) else 0,
        blocked_count=len(blocked) if isinstance(blocked, list) else 0,
        artifact_counts=counts,
        primary_artifacts=primary_artifacts,
        recommended_inputs=recommended_inputs,
        stale_reasons=stale_reasons,
        input_data_state=(
            "four-gene files available"
            if input_state == "complete"
            else "no sequence files"
            if existing_input_count == 0
            else f"partial input ({existing_input_count}/{len(project.genes)})"
        ),
        valid_prepared_count=prepared_count,
        reusable_matrix_count=reusable_matrices,
        formal_result_count=formal_count,
        test_result_count=test_count,
        unfinished_run_ids=unfinished,
        recent_run_ids=tuple(item.run_id for item in run_summaries[:5]),
        mrbayes_continue_run_ids=mrbayes_continue_runs,
    )


def recent_project_choices(
    registry: project_storage.ProjectRegistry,
) -> tuple[ProjectChoice, ...]:
    """Return readable recent projects while ignoring stale registry entries."""
    choices: list[ProjectChoice] = []
    for path in registry.recent_projects():
        try:
            project = project_storage.ProjectStore(path).load()
        except (project_storage.ProjectError, OSError, ValueError):
            continue
        choices.append(ProjectChoice(path, project.project_name, project.last_run_id))
    return tuple(choices)


class ConsoleAdapter:
    """All new launcher ``input`` and ``print`` calls live in this adapter."""

    def __init__(
        self,
        input_fn: Callable[[str], str] | None = None,
        output_fn: Callable[[str], None] | None = None,
        language: str = ENGLISH,
    ) -> None:
        self._input = input_fn or input
        self._output = output_fn or print
        self.language = normalize_language(language)

    def text(self, key: str) -> str:
        return translate(key, self.language)

    def local(self, english: str, chinese: str) -> str:
        return chinese if self.language == SIMPLIFIED_CHINESE else english

    def write(self, message: str = "") -> None:
        self._output(message)

    def prompt(self, message: str) -> str:
        try:
            value = self._input(message).strip()
        except EOFError as error:
            raise ApplicationExitRequested("end of input") from error
        except KeyboardInterrupt as error:
            raise ApplicationExitRequested("keyboard interrupt") from error
        if is_exit_command(value):
            raise ApplicationExitRequested(value)
        return value

    def _choice(self, prompt: str, allowed: set[str]) -> str:
        while True:
            value = self.prompt(prompt).lower()
            if value in allowed:
                return value
            self.write(self.text("invalid_choice"))

    def run_mode_menu(self) -> str:
        self.write(f"\n{APPLICATION_NAME}")
        self.write(APPLICATION_TAGLINE)
        if self.language == SIMPLIFIED_CHINESE:
            self.write(APPLICATION_NAME_ZH)
        self.write(self.text("run_mode"))
        self.write(f"1. {self.text('semi_auto')}")
        self.write(f"2. {self.text('full_auto')}")
        self.write(f"0. {self.text('exit')}")
        self.write(self.text("exit_hint"))
        return self._choice(self.text("choose"), set("012"))

    def startup_menu(self) -> str:
        """Backward-compatible name for the required first menu."""
        return self.run_mode_menu()

    def project_entry_menu(self) -> str:
        self.write("\n" + self.text("choose_project"))
        self.write(f"1. {self.text('new_project')}")
        self.write(f"2. {self.text('open_project')}")
        self.write(f"3. {self.text('recent_projects')}")
        self.write(f"0. {self.text('back')}")
        return self._choice(self.text("choose"), set("0123"))

    def home_menu(self, current_directory: Path, project_detected: bool) -> str:
        """Show the user-facing first screen without exposing run internals."""
        self.write("\nARKHE phylogenetic workflow")
        self.write("\n" + self.text("current_directory"))
        self.write(str(current_directory))
        self.write(
            "\n" + self.text("project_detected")
            if project_detected
            else "\n" + self.text("project_not_detected")
        )
        self.write("\n" + self.text("choose") + "\n")
        self.write(f"1. {self.text('new_analysis')}")
        if project_detected:
            self.write(f"p. {self.text('open_current')}")
            self.write(f"2. {self.text('add_sequences')}")
            self.write(f"3. {self.text('continue_current')}")
            self.write(f"4. {self.text('environment_check')}")
            self.write(f"5. {self.text('open_other')}")
            self.write(f"6. {self.text('exit')}")
            choice = self._choice(
                self.text("choose"), {"0", "1", "2", "3", "4", "5", "6", "p"}
            )
            return "6" if choice == "0" else choice
        self.write(f"p. {self.text('create_project_short')}")
        self.write(f"2. {self.text('open_existing_short')}")
        self.write(f"3. {self.text('continue_recent')}")
        self.write(f"4. {self.text('environment_check')}")
        self.write(f"5. {self.text('exit')}")
        choice = self._choice(
            self.text("choose"), {"0", "1", "2", "3", "4", "5", "p"}
        )
        return "5" if choice == "0" else choice

    def failed_workflow_menu(self, step: str, message: str) -> Literal["retry", "dashboard"]:
        """Keep a failed run in context and let the user retry that exact step."""
        self.write("\n" + self.text("failed_run"))
        self.write(f"- {self.text('step')}: {step}")
        if message:
            self.write(f"- {self.text('reason')}: {message}")
        self.write(self.text("preserved"))
        self.write(f"1. {self.text('retry')}")
        self.write(f"0. {self.text('return_home')}")
        return {
            "1": "retry",
            "0": "dashboard",
        }[self._choice(self.text("choose"), {"0", "1"})]

    def project_identity_conflict(
        self,
        project_id: str,
        known_path: Path,
        current_path: Path,
    ) -> Literal["moved", "clone", "cancel"]:
        self.write(self.text("\nThe same project_id was found at different paths:"))
        self.write(f"- project_id: {project_id}")
        self.write(self.text("- Registered path: {}").format(known_path))
        self.write(self.text("- Current path: {}").format(current_path))
        self.write(self.text("1. Use this as the original project's new location"))
        self.write(self.text("2. Register this copy as a separate project"))
        self.write(self.text("0. Cancel"))
        return {
            "1": "moved",
            "2": "clone",
            "0": "cancel",
        }[self._choice(self.text("Select: "), {"0", "1", "2"})]

    def new_project_request(
        self,
        default_parent: Path | None = None,
    ) -> NewProjectRequest | None:
        self.write(self.local("\nCreate a new project", "\n新建项目"))
        while True:
            project_name = self.prompt(
                self.local(
                    "Project name (also used as the folder name; 0 back): ",
                    "项目名称（同时作为文件夹名；0 返回；q/exit 退出）: ",
                )
            )
            if project_name == "0":
                return None
            if not project_name:
                self.write(self.local("Project name cannot be blank.", "项目名称不能为空，请重新输入。"))
                continue
            safe_directory = re.sub(
                r'[<>:"/\\|?*\x00-\x1f]+',
                "_",
                "_".join(project_name.split()),
            ).strip(" .")
            if not safe_directory or safe_directory in {".", ".."}:
                self.write(self.local(
                    "The project name cannot produce a safe folder name.",
                    "项目名称不能生成安全的文件夹名称，请重新输入。",
                ))
                continue
            parent = Path(default_parent or Path.cwd()).expanduser().resolve()
            project_root = parent / safe_directory
            self.write(self.local("Project location: ", "项目位置: ") + str(project_root))
            return NewProjectRequest(project_root, project_name)

    def input_source_menu(self, *, include_local_focal: bool = False) -> str:
        self.write(self.local("\nChoose an input source:", "\n请输入数据来源:"))
        self.write(self.local("1. Accession IDs", "1. accession编号"))
        self.write(self.local("2. Accession text file", "2. accession文本文件"))
        self.write(self.local("3. Excel/CSV table", "3. Excel/CSV表格"))
        self.write(self.local("4. Existing FASTA files", "4. 已有FASTA文件"))
        if include_local_focal:
            self.write(self.local(
                "5. Add local focal-taxon FASTA files or a folder",
                "5. 添加本地目标物种 FASTA（支持文件夹/多文件）",
            ))
        self.write(self.local("0. Cancel and return", "0. 取消并返回"))
        allowed = {"0", "1", "2", "3", "4"}
        if include_local_focal:
            allowed.add("5")
        return self._choice(self.local("Select: ", "请选择: "), allowed)

    def accession_input_method_menu(self) -> str:
        self.write(self.local("\nAccession input method:", "\naccession 输入方式:"))
        self.write(self.local("1. Paste NCBI accession IDs", "1. 直接粘贴 NCBI 序列号"))
        self.write(self.local(
            "2. Import an accession file (txt/tsv/csv/xlsx)",
            "2. 导入序列号文件（txt/tsv/csv/xlsx；每行一个即可）",
        ))
        self.write(self.local("0. Back", "0. 返回"))
        return self._choice(self.local("Select: ", "请选择: "), {"0", "1", "2"})

    def pasted_accessions(self) -> str:
        self.write(self.local(
            "Paste accession IDs separated by spaces, commas, or new lines.",
            "直接粘贴序列号；空格、逗号或换行都可以。",
        ))
        self.write(self.local(
            "No header is needed; press Enter on a blank line to finish, or 0 to cancel.",
            "不需要表头；粘贴完后再按一次 Enter 结束，0 取消。",
        ))
        lines: list[str] = []
        while True:
            value = self.prompt("accession: ")
            if value == "0":
                return ""
            if not value:
                return "\n".join(lines)
            lines.append(value)

    def local_fasta_mapping(self) -> dict[str, Path] | None:
        self.write(self.local("\nImport local FASTA", "\n导入本地 FASTA"))
        self.write(self.local(
            "Enter a folder to detect COI/16S/18S/28S from file names.",
            "可先输入一个文件夹，ARKHE 会按 COI/16S/18S/28S 文件名自动识别。",
        ))
        self.write(self.local(
            "You may also enter a COI FASTA directly and leave later genes blank.",
            "也可直接输入 COI FASTA；后续基因可留空。",
        ))
        result: dict[str, Path] = {}
        first = self._clean_path(self.prompt(self.local(
            "FASTA folder or COI file (0 back): ",
            "FASTA 文件夹或 COI 文件路径（0 返回）: ",
        )))
        if first == "0":
            return None
        first_path = Path(first).expanduser() if first else None
        if first_path is not None and first_path.is_dir():
            aliases = {
                "COI": ("COI", "CO1", "COX1"),
                "16S": ("16S",),
                "18S": ("18S",),
                "28S": ("28S",),
            }
            candidates = tuple(
                path for path in sorted(first_path.iterdir())
                if path.is_file() and path.suffix.casefold() in {".fa", ".fas", ".fasta", ".fna"}
            )
            for gene, names in aliases.items():
                matches = [
                    path for path in candidates
                    if any(
                        re.search(rf"(^|[^A-Z0-9]){re.escape(name)}([^A-Z0-9]|$)", path.stem.upper())
                        for name in names
                    )
                ]
                if len(matches) == 1:
                    result[gene] = matches[0]
                elif len(matches) > 1:
                    self.write(self.local(
                        f"Multiple candidates found for {gene}; choose one manually.",
                        f"{gene} 找到多个候选，请手动选择。",
                    ))
            if result:
                self.write(self.local("Detected automatically:", "已自动识别:"))
                for gene, path in result.items():
                    self.write(f"- {gene}: {path}")
            else:
                self.write(self.local(
                    "No gene could be identified from file names; choose manually.",
                    "未能从文件名识别基因，请手动选择。",
                ))
        elif first_path is not None:
            result["COI"] = first_path

        for gene in project_storage.DEFAULT_GENE_NAMES:
            if gene in result:
                continue
            value = self._clean_path(self.prompt(self.local(
                f"{gene} FASTA path (Enter to skip): ",
                f"{gene} FASTA 路径（回车跳过）: ",
            )))
            if value == "0":
                return None
            if value:
                result[gene] = Path(value).expanduser()
        if not result:
            self.write(self.local("No FASTA file was selected.", "未选择任何 FASTA。"))
            return None
        return result

    def show_accession_candidates(self, candidates: Iterable[object]) -> None:
        self.write(self.local(
            "\nAccession download and identification summary",
            "\naccession 下载与识别摘要",
        ))
        self.write(self.local(
            "accession | gene | organism | length | taxon_id | status",
            "accession | 基因 | 物种 | 长度 | taxon_id | 状态",
        ))
        for candidate in candidates:
            request = getattr(candidate, "request")
            organism = str(getattr(candidate, "organism"))
            accession = str(getattr(candidate, "accession_version"))
            automatic_taxon = "_".join(
                value
                for value in (
                    re.sub(r"[^A-Za-z0-9]+", "_", organism).strip("_"),
                    re.sub(r"[^A-Za-z0-9]+", "_", accession).strip("_"),
                )
                if value
            )
            taxon_id = request.taxon_id or self.local(
                f"automatic:{automatic_taxon or accession}",
                f"自动:{automatic_taxon or accession}",
            )
            self.write(
                f"{request.accession} | {getattr(candidate, 'gene') or '-'} | "
                f"{organism} | {len(getattr(candidate, 'sequence'))} | {taxon_id} | "
                f"{getattr(candidate, 'status').value}"
            )
            warnings = tuple(getattr(candidate, "warnings"))
            review_reason = str(getattr(candidate, "review_reason", "")).strip()
            if warnings or review_reason:
                details = "; ".join((*warnings, *([review_reason] if review_reason else [])))
                self.write(self.local("  Attention: ", "  需注意: ") + details)

    def cross_gene_taxon_decision(
        self,
        organism: str,
        genes: Iterable[str],
        accessions: Iterable[str],
        suggested_taxon_id: str,
    ) -> str | None:
        """Ask whether multi-gene records belong to one concatenation unit."""
        self.write(self.local(
            "\nMultiple genes with different accessions were found for one organism:",
            "\n检测到同一物种有多个基因，但 accession 不同:",
        ))
        self.write(self.local("Organism: ", "物种: ") + organism)
        self.write(self.local("Genes: ", "基因: ") + ", ".join(sorted(set(genes))))
        self.write(f"accession: {', '.join(sorted(set(accessions)))}")
        self.write(self.local(
            "1. Same individual/concatenation unit; use one taxon_id",
            "1. 属于同一个体/同一拼接单位，使用共同 taxon_id",
        ))
        self.write(self.local(
            "2. Different individuals; keep separate terminal taxa",
            "2. 来自不同个体，保持为不同末端",
        ))
        self.write(self.local("0. Cancel import", "0. 取消本次导入"))
        selected = self._choice(self.local("Select: ", "请选择: "), {"0", "1", "2"})
        if selected == "0":
            return None
        return suggested_taxon_id if selected == "1" else ""

    def taxa_role_assignment(
        self,
        records: Iterable[taxa_metadata.TaxonRecord],
    ) -> tuple[set[str], set[str]] | None:
        """Collect ingroup/outgroup/focal design without editing TSV by hand."""
        available = tuple(records)
        if not available:
            return None
        self.write(self.local("\nTaxon role assignment", "\n样本角色设置"))
        self.write(self.local(
            "A formal analysis requires at least one ingroup plus explicit outgroup and focal roles.",
            "正式分析前必须至少保留一个 ingroup，并补全 outgroup 与 focal。",
        ))
        self.write(self.local(
            "You may postpone this and return from project settings.",
            "现在不确定可暂时跳过，之后可从“修改项目设置”继续。",
        ))
        self.write(self.local("1. Assign now (recommended)", "1. 现在设置（推荐）"))
        self.write(self.local("2. Assign later in project settings", "2. 稍后在“修改项目设置”中处理"))
        self.write(self.local("0. Assign later", "0. 稍后处理"))
        selected = self._choice(self.local("Select [1]: ", "请选择 [1]: "), {"", "0", "1", "2"}) or "1"
        if selected != "1":
            return None
        for index, record in enumerate(available, start=1):
            flags = []
            if record.role == "outgroup":
                flags.append("outgroup")
            if record.focal == "yes":
                flags.append("focal")
            suffix = f" [{' / '.join(flags)}]" if flags else ""
            self.write(f"{index}. {record.display_name} ({record.taxon_id}){suffix}")

        def select_indices(label: str, defaults: set[int]) -> set[int] | None:
            default_text = ",".join(str(value) for value in sorted(defaults)) or self.local("none", "无")
            while True:
                raw = self.prompt(
                    self.local(
                        f"{label} numbers, comma/space separated [{default_text}] (0 cancel): ",
                        f"{label}编号，可用逗号或空格分隔 [{default_text}]（0 取消）: ",
                    )
                )
                if raw == "0":
                    return None
                if not raw:
                    return set(defaults)
                tokens = [token for token in re.split(r"[\s,，;；]+", raw) if token]
                try:
                    values = {int(token) for token in tokens}
                except ValueError:
                    self.write(self.local("Enter numeric items from the list.", "请输入列表中的数字编号。"))
                    continue
                if all(1 <= value <= len(available) for value in values):
                    return values
                self.write(self.local("A number is out of range.", "编号超出范围，请重新输入。"))

        current_outgroups = {
            index for index, record in enumerate(available, start=1)
            if record.role == "outgroup"
        }
        current_focals = {
            index for index, record in enumerate(available, start=1)
            if record.focal == "yes"
        }
        while True:
            outgroup_indices = select_indices("outgroup", current_outgroups)
            if outgroup_indices is None:
                return None
            if len(outgroup_indices) < len(available):
                break
            self.write(self.local(
                "Not every taxon can be an outgroup; retain at least one ingroup.",
                "不能将所有样本都设为 outgroup；请至少保留一个 ingroup。",
            ))
        focal_indices = select_indices("focal", current_focals)
        if focal_indices is None:
            return None
        overlap = outgroup_indices & focal_indices
        if overlap:
            focal_indices -= overlap
            self.write(self.local(
                "An outgroup cannot also be focal; it was removed from focal.",
                "outgroup 不能同时标为 focal；已从 focal 中移除。",
            ))
        return (
            {available[index - 1].taxon_id for index in outgroup_indices},
            {available[index - 1].taxon_id for index in focal_indices},
        )

    def yes_no(self, prompt: str, *, default: bool = False) -> bool:
        suffix = " [Y/n]: " if default else " [y/N]: "
        while True:
            value = self.prompt(prompt + suffix).lower()
            if not value:
                return default
            if value in {"y", "yes", "是", "1"}:
                return True
            if value in {"n", "no", "否", "0"}:
                return False
            self.write(self.local("Enter y or n.", "请输入 y 或 n。"))

    def local_focal_input(
        self,
        *,
        ask_confirmation: bool = True,
    ) -> dict[str, str] | None:
        if ask_confirmation and not self.yes_no(self.local(
            "Add local focal-taxon sequences?",
            "是否添加本地目标物种序列？",
        )):
            return None
        self.write(self.local("1. Paste FASTA text", "1. 粘贴 FASTA 文本"))
        self.write(self.local("2. Choose FASTA files or a folder", "2. 选择本地 FASTA 文件或文件夹"))
        self.write(self.local("0. Cancel", "0. 取消"))
        mode = self._choice(self.local("Select: ", "请选择: "), {"0", "1", "2"})
        if mode == "0":
            return None
        if mode == "2":
            return self._local_focal_files_input()
        values: dict[str, str] = {}
        for gene in project_storage.DEFAULT_GENE_NAMES:
            self.write(self.local(
                f"Paste {gene} FASTA; END finishes/skips, 0 cancels.",
                f"粘贴 {gene} FASTA；END 结束，直接 END 跳过，0 取消。",
            ))
            lines: list[str] = []
            while True:
                line = self.prompt("")
                if line == "0":
                    return None
                if line == "END":
                    break
                lines.append(line)
            text = "\n".join(lines).strip()
            if text:
                values[gene] = text
        return values

    @staticmethod
    def _local_focal_gene_matches(path: Path) -> tuple[str, ...]:
        """Infer supported genes from a FASTA filename without guessing."""
        aliases = {
            "COI": ("COI", "CO1", "COX1"),
            "16S": ("16S",),
            "18S": ("18S",),
            "28S": ("28S",),
        }
        stem = path.stem.upper()
        matches: list[str] = []
        for gene, names in aliases.items():
            if any(
                re.search(
                    rf"(^|[^A-Z0-9]){re.escape(name)}([^A-Z0-9]|$)",
                    stem,
                )
                for name in names
            ):
                matches.append(gene)
        return tuple(matches)

    def _local_focal_gene_choice(
        self,
        path: Path,
        matches: tuple[str, ...],
    ) -> str | None:
        if matches:
            self.write(
                self.text("Filename matches multiple genes ({}): {}").format(', '.join(matches), path.name)
            )
        else:
            self.write(self.text("Cannot identify the gene from the filename: {}").format(path.name))
        self.write(self.text("Select the gene for this file:"))
        for index, gene in enumerate(project_storage.DEFAULT_GENE_NAMES, start=1):
            self.write(f"{index}. {gene}")
        self.write(self.text("0. Skip this file"))
        selected = self._choice(
            self.text("Select: "),
            {"0"}
            | {
                str(index)
                for index in range(1, len(project_storage.DEFAULT_GENE_NAMES) + 1)
            },
        )
        if selected == "0":
            self.write(self.text("Skipped: {}").format(path))
            return None
        return project_storage.DEFAULT_GENE_NAMES[int(selected) - 1]

    def _paths_from_focal_entry(self, value: str) -> tuple[Path, ...] | None:
        """Parse one path or a shell-dragged group of quoted/escaped paths."""
        cleaned = self._clean_path(value)
        whole_path = Path(cleaned).expanduser()
        try:
            if whole_path.exists():
                return (whole_path,)
        except (OSError, ValueError):
            pass
        try:
            parts = shlex.split(value)
        except ValueError as error:
            self.write(self.text("Cannot read path {}. Paste it again.").format(error))
            return None
        if not parts:
            return ()
        return tuple(Path(part).expanduser() for part in parts)

    def _fasta_files_from_directory(self, directory: Path) -> tuple[Path, ...] | None:
        """Find FASTA files in a directory and its immediate child folders."""
        suffixes = {".fa", ".fas", ".fasta", ".fna"}
        candidates: list[Path] = []
        try:
            children = tuple(sorted(directory.iterdir()))
        except OSError as error:
            self.write(self.text("Cannot read directory {}: {}").format(directory, error))
            return None
        for child in children:
            try:
                if child.is_file() and child.suffix.casefold() in suffixes:
                    candidates.append(child)
                    continue
                if not child.is_dir():
                    continue
                candidates.extend(
                    nested
                    for nested in sorted(child.iterdir())
                    if nested.is_file() and nested.suffix.casefold() in suffixes
                )
            except OSError as error:
                self.write(self.text("Skipping unreadable path {}: {}").format(child, error))
        if not candidates:
            self.write(
                self.text("No FASTA files in this directory or its immediate subdirectories: {}").format(directory)
            )
        return tuple(candidates)

    def _local_focal_files_input(self) -> dict[str, str] | None:
        """Collect and merge local focal FASTA files without leaving this screen."""
        self.write(self.text("\nAdd local focal FASTA files"))
        self.write(self.text("Paste a directory or one or more FASTA file paths."))
        self.write(self.text("Each search includes immediate subdirectories. You can add more paths."))
        self.write(self.text("Filenames containing COI/CO1/COX1, 16S, 18S or 28S are recognized automatically."))
        self.write(self.text("Press Enter when done or type 0 to cancel."))
        grouped: dict[str, list[tuple[Path, str]]] = {
            gene: [] for gene in project_storage.DEFAULT_GENE_NAMES
        }
        seen: set[Path] = set()
        suffixes = {".fa", ".fas", ".fasta", ".fna"}
        while True:
            raw_value = self.prompt(self.text("FASTA file or directory: "))
            if raw_value == "0":
                return None
            if not raw_value:
                if any(grouped.values()):
                    break
                self.write(self.text("No FASTA added. Paste a path or enter 0 to cancel."))
                continue
            submitted = self._paths_from_focal_entry(raw_value)
            if submitted is None:
                continue
            candidates: list[Path] = []
            for path in submitted:
                try:
                    exists = path.exists()
                except (OSError, ValueError) as error:
                    self.write(self.text("Cannot inspect path {}: {}").format(path, error))
                    continue
                if not exists:
                    self.write(self.text("Path does not exist. Paste it again: {}").format(path))
                    continue
                if path.is_dir():
                    discovered = self._fasta_files_from_directory(path)
                    if discovered:
                        candidates.extend(discovered)
                    continue
                if not path.is_file():
                    self.write(self.text("Not a readable file or directory: {}").format(path))
                    continue
                if path.suffix.casefold() not in suffixes:
                    self.write(self.text("Skipping unsupported FASTA file: {}").format(path))
                    continue
                candidates.append(path)
            for path in candidates:
                try:
                    identity = path.resolve()
                except OSError:
                    identity = path.absolute()
                if identity in seen:
                    self.write(self.text("Skipping duplicate file: {}").format(path))
                    continue
                try:
                    text = path.read_text(encoding="utf-8-sig")
                except (OSError, UnicodeError) as error:
                    self.write(self.text("Cannot read FASTA {}: {}").format(path, error))
                    continue
                if not text.strip():
                    self.write(self.text("Skipping empty FASTA file: {}").format(path))
                    continue
                matches = self._local_focal_gene_matches(path)
                gene = matches[0] if len(matches) == 1 else self._local_focal_gene_choice(
                    path,
                    matches,
                )
                if gene is None:
                    continue
                grouped[gene].append((path, text))
                seen.add(identity)
                self.write(self.text("Added {}: {}").format(gene, path))

        self.write(self.text("\nLocal focal FASTA summary"))
        values: dict[str, str] = {}
        for gene in project_storage.DEFAULT_GENE_NAMES:
            entries = grouped[gene]
            if not entries:
                continue
            self.write(self.text("- {}: {} file(s)").format(gene, len(entries)))
            for path, _text in entries:
                self.write(f"  - {path}")
            values[gene] = "\n".join(
                text.rstrip("\r\n") for _path, text in entries
            ) + "\n"
        return values

    def choose_recent_project(
        self,
        choices: Iterable[ProjectChoice],
    ) -> Path | None:
        available = tuple(choices)
        self.write(self.text("\nRecent projects"))
        if not available:
            self.write(self.text("No recent projects available."))
            return None
        for index, choice in enumerate(available, start=1):
            self.write(f"{index}. {choice.project_name} | {choice.path}")
        self.write(self.text("0. Back"))
        selected = self._choice(
            self.text("Select: "),
            {str(index) for index in range(1, len(available) + 1)} | {"0"},
        )
        if selected == "0":
            return None
        return available[int(selected) - 1].path

    def choose_project(
        self,
        choices: Iterable[ProjectChoice],
        title: str,
    ) -> Path | None:
        available = tuple(choices)
        self.write(f"\n{title}")
        if available:
            for index, choice in enumerate(available, start=1):
                run_text = choice.last_run_id or self.text("no run")
                self.write(
                    self.text("{}. {} @ {} - Latest: {}").format(index, choice.project_name, choice.path, run_text)
                )
            self.write(self.text("P. Enter another project path"))
            self.write(self.text("0. Back"))
            allowed = {str(index) for index in range(1, len(available) + 1)} | {
                "p",
                "0",
            }
            selected = self._choice(self.text("Select: "), allowed)
            if selected == "0":
                return None
            if selected != "p":
                return available[int(selected) - 1].path
        else:
            self.write(self.text("No recent projects available."))
        raw_path = self.prompt(self.text("Project directory (0 to return): "))
        if raw_path == "0":
            return None
        cleaned_path = self._clean_path(raw_path)
        return Path(cleaned_path).expanduser() if cleaned_path else None

    def show_project_summary(self, summary: ProjectMenuSummary) -> None:
        def count_text(value: int | None) -> str:
            return str(value) if value is not None else self.local("unknown", "未知")

        symbols = {
            "complete": "✓",
            "active": "→",
            "attention": "!",
            "pending": "○",
        }
        status_labels = (
            {
                "not created": "尚未开始", "unknown": "尚未开始", "created": "已创建",
                "pending": "待开始", "not_run": "待开始", "running": "运行中",
                "completed": "已完成", "completed_with_warnings": "已完成（有警告）",
                "failed": "失败", "blocked": "已阻塞", "interrupted": "已中断",
                "waiting": "等待继续", "waiting_for_approval": "等待确认",
                "waiting_for_saturation_result": "等待饱和度结果",
            }
            if self.language == SIMPLIFIED_CHINESE
            else {
                "not created": "not started", "unknown": "not started", "created": "created",
                "pending": "pending", "not_run": "pending", "running": "running",
                "completed": "completed",
                "completed_with_warnings": "completed with warnings",
                "failed": "failed", "blocked": "blocked", "interrupted": "interrupted",
                "waiting": "waiting", "waiting_for_approval": "waiting for approval",
                "waiting_for_saturation_result": "waiting for saturation result",
            }
        )
        workflow_labels = (
            {
                "Input configured": "输入数据", "FASTA QC": "FASTA 检查",
                "Taxon overlap": "taxon 一致性", "Alignment": "序列比对与修剪",
                "Concatenation": "多基因拼接", "IQ-TREE": "IQ-TREE",
                "MrBayes": "MrBayes", "Rooting and final trees": "定根与最终树",
                "Final report": "最终报告",
            }
            if self.language == SIMPLIFIED_CHINESE
            else {}
        )
        self.write("")
        self.write(self.local("Project: ", "项目: ") + summary.project_name)
        self.write(self.local("Location: ", "位置: ") + str(summary.project_root))
        self.write(
            self.local("Configured genes: ", "计划基因: ")
            + (", ".join(summary.gene_names) or self.local("not configured", "未配置"))
        )
        input_state_labels = (
            {
                "four-gene files available": "四基因文件已就绪",
                "no sequence files": "尚未添加序列",
            }
            if self.language == SIMPLIFIED_CHINESE
            else {
                "four-gene files available": "four-gene files available",
                "no sequence files": "no sequence files",
            }
        )
        readable_input_state = input_state_labels.get(
            summary.input_data_state,
            summary.input_data_state.replace(
                "partial input",
                self.local("partial input", "已添加部分基因"),
            ),
        )
        self.write(self.local("Sequence input: ", "序列输入: ") + readable_input_state)
        self.write(
            self.local("Taxa: ", "Taxa 数量: ")
            + count_text(summary.taxa_count)
            + self.local(
                f" (ingroup {count_text(summary.ingroup_count)} / "
                f"outgroup {count_text(summary.outgroup_count)} / "
                f"focal {count_text(summary.focal_count)})",
                f" （内群 {count_text(summary.ingroup_count)} / "
                f"外群 {count_text(summary.outgroup_count)} / "
                f"目标 {count_text(summary.focal_count)}）",
            )
        )
        self.write(
            self.local("Current run: ", "当前分析: ")
            + (summary.current_run_id or self.local("not started", "尚未开始"))
        )
        self.write(
            self.local("Run state: ", "分析状态: ")
            + status_labels.get(summary.current_run_state.casefold(), summary.current_run_state)
        )
        if summary.unfinished_run_ids:
            self.write(
                self.local("Resumable runs: ", "可继续的任务: ")
                + ", ".join(summary.unfinished_run_ids)
            )
        if summary.metadata_notice:
            self.write(self.local("Needs attention: ", "需要处理: ") + summary.metadata_notice)
        self.write("")
        self.write(self.local("Workflow progress:", "分析进度:"))
        for row in summary.workflow:
            self.write(f"{symbols[row.state]} {workflow_labels.get(row.label, row.label)}")
        self.write("")
        self.write(self.local("Recommended next step: ", "建议下一步: ") + summary.recommendation)
        if summary.warning_count or summary.blocked_count:
            self.write(
                self.local(
                    f"Attention: {summary.warning_count} warning(s), "
                    f"{summary.blocked_count} blocked item(s)",
                    f"需要注意: {summary.warning_count} 个警告，"
                    f"{summary.blocked_count} 个阻塞项",
                )
            )
        if summary.artifact_counts is not None:
            counts = summary.artifact_counts
            if counts.stale or counts.missing:
                self.write(
                    self.local(
                        f"Artifact problems: stale {counts.stale} / missing {counts.missing}",
                        f"结果文件异常: 过期 {counts.stale} / 缺失 {counts.missing}",
                    )
                )
        if summary.recommended_inputs:
            self.write(self.local("Selected inputs:", "本次将使用的输入:"))
            for path in summary.recommended_inputs:
                self.write(f"- {path}")
        if summary.primary_artifacts:
            self.write(self.local("Primary result files:", "主要结果文件:"))
            for path in summary.primary_artifacts:
                self.write(f"- {path}")
        if summary.stale_reasons:
            self.write(self.local("Stale results to regenerate:", "需要重新生成的旧结果:"))
            for reason in summary.stale_reasons:
                self.write(f"- {reason}")

    def show_workflow_plan(self, plan: WorkflowPlan) -> None:
        self.write(self.text("\nWorkflow plan:"))
        for step_id in plan.reusable_steps:
            self.write(self.text("✓ Completed and reused: {}").format(STEP_LABELS[step_id]))
        for step_id in plan.planned_steps:
            self.write(self.text("→ Will run: {}").format(STEP_LABELS[step_id]))
        self.write(self.text("\nAutomatically selected inputs:"))
        if plan.recommended_next_step:
            artifact_ids = plan.selected_artifacts.get(plan.recommended_next_step, ())
            if artifact_ids:
                for artifact_id in artifact_ids:
                    detail = plan.artifact_details.get(artifact_id, {})
                    gene = detail.get("gene") or detail.get("artifact_type") or "artifact"
                    path = detail.get("path") or artifact_id
                    self.write(f"- {gene}: {path}")
            else:
                self.write(self.text("- No valid artifact available for this step"))
        self.write(f"\nWarnings: {len(plan.warnings)}")
        for warning in plan.warnings:
            self.write(f"- {warning}")
        self.write(f"Blocked: {len(plan.blocked_steps)}")
        for reason in plan.blocking_reasons:
            self.write(f"- {STEP_LABELS.get(reason.step_id, reason.step_id)}: {reason.reason}")
            if reason.resolution:
                self.write(self.text("  Resolution: {}").format(reason.resolution))
        self.write(self.text("Output directory: {}").format(plan.output_dir))

    def confirm_workflow_plan(self, plan: WorkflowPlan) -> WorkflowPlanChoice:
        """Show the overall plan and collect exactly one plan-level decision."""
        self.show_workflow_plan(plan)
        self.write(self.text("\n1. Start execution"))
        self.write(self.text("2. Edit this plan"))
        self.write(self.text("3. View file sources"))
        self.write(self.text("0. Cancel"))
        selected = self._choice(self.text("Select: "), {"0", "1", "2", "3", "4"})
        return WorkflowPlanChoice(
            {"0": "cancel", "1": "start", "2": "modify", "3": "sources", "4": "cancel"}[selected]
        )

    def show_artifact_sources(self, plan: WorkflowPlan) -> None:
        self.write(self.text("\nArtifact lineage:"))
        selected_ids = {
            artifact_id
            for values in plan.selected_artifacts.values()
            for artifact_id in values
        }
        if not selected_ids:
            self.write(self.text("No artifact selected in this plan."))
            return
        for artifact_id in sorted(selected_ids):
            lineage = plan.artifact_lineage.get(artifact_id, ())
            self.write(f"- {artifact_id}: {' -> '.join(lineage) or artifact_id}")

    def choose_artifact_candidate(
        self,
        selection: ArtifactSelection,
    ) -> ArtifactCandidateChoice:
        """Choose among ambiguous files without changing the registry itself."""
        if selection.recommended is not None and len(selection.candidates) == 1:
            return ArtifactCandidateChoice(
                "recommended", selection.recommended.artifact_id
            )
        self.write(self.text("\nMultiple candidate artifacts found:"))
        for index, artifact in enumerate(selection.candidates, start=1):
            marker = " [recommended]" if artifact == selection.recommended else ""
            self.write(
                f"{index}. {artifact.gene or '-'} | {artifact.artifact_type} | "
                f"{artifact.path} | run={artifact.run_id}{marker}"
            )
        self.write(self.text("\n1. Use the recommended latest valid file"))
        self.write(self.text("2. Choose an existing artifact"))
        self.write(self.text("3. Import an external file"))
        self.write(self.text("4. View candidate sources"))
        self.write(self.text("0. Cancel"))
        action = self._choice(self.text("Select: "), {"0", "1", "2", "3", "4", "5"})
        if action == "1":
            return ArtifactCandidateChoice(
                "recommended",
                selection.recommended.artifact_id if selection.recommended else "",
            )
        if action == "2":
            allowed = {
                "0",
                *(str(index) for index in range(1, len(selection.candidates) + 1)),
            }
            selected = self._choice(self.text("Candidate number (0 to cancel): "), allowed)
            if selected == "0":
                return ArtifactCandidateChoice("cancel")
            artifact = selection.candidates[int(selected) - 1]
            return ArtifactCandidateChoice("existing", artifact.artifact_id)
        if action == "3":
            value = self._clean_path(self.prompt(self.text("External file path: ")))
            return ArtifactCandidateChoice(
                "import",
                external_path=Path(value).expanduser() if value else None,
            )
        if action == "4":
            return ArtifactCandidateChoice("sources")
        return ArtifactCandidateChoice("cancel")

    def project_menu(self, summary: ProjectMenuSummary) -> str:
        self.show_project_summary(summary)
        self.write(self.local("\nProject menu", "\n项目主菜单"))
        if os.environ.get("ARKHE_LEGACY_UI", "").strip() == "1":
            allowed = {"0", "2", "5", "6", "7", "8", "a"}
            if summary.has_unfinished_work:
                self.write(self.local("1. Resume unfinished run", "1. 继续未完成任务"))
                allowed.add("1")
            self.write(self.local("A. Create guided automatic run (recommended)", "A. 新建自动执行任务（推荐，按向导设置）"))
            self.write(self.local("2. Select analysis steps manually", "2. 手动选择分析步骤"))
            self.write(self.local("5. View status, results, and file locations", "5. 查看状态、结果和文件位置"))
            self.write(self.local("6. View run history", "6. 查看历史分析"))
            self.write(self.local("7. Add or import sequences", "7. 添加或导入序列"))
            self.write(self.local("8. Edit project settings", "8. 修改项目设置"))
            if summary.mrbayes_continue_run_ids:
                self.write(self.local("9. Continue an existing MrBayes run", "9. 继续已有 MrBayes 运行"))
                allowed.add("9")
            self.write(self.local("0. Back", "0. 返回"))
            return self._choice(self.local("Select: ", "请选择: "), allowed)
        entries: list[tuple[str, str]] = []
        if summary.has_unfinished_work:
            entries.append(("1", self.local("Resume unfinished run", "继续未完成任务")))
        entries.extend(
            (
                ("a", self.local("Create guided run (recommended)", "新建向导任务（推荐）")),
                ("2", self.local("Select analysis steps manually", "手动选择分析步骤")),
                ("5", self.local("View status, results, and file locations", "查看状态、结果和文件位置")),
                ("6", self.local("View run history", "查看历史分析")),
                ("7", self.local("Add or import sequences", "添加或导入序列")),
                ("8", self.local("Edit project settings", "修改项目设置")),
            )
        )
        if summary.mrbayes_continue_run_ids:
            entries.append(("9", self.local("Continue an existing MrBayes run", "继续已有 MrBayes 运行")))
        for index, (_key, label) in enumerate(entries, start=1):
            self.write(f"{index}. {label}")
        self.write(self.local("0. Back", "0. 返回"))
        selected = self._choice(
            self.local("Select: ", "请选择: "),
            {"0", *(str(index) for index in range(1, len(entries) + 1))},
        )
        return "0" if selected == "0" else entries[int(selected) - 1][0]

    def show_mrbayes_continue_candidate(self, candidate: ContinueCandidate) -> None:
        self.write(self.text("\nResumable task found:"))
        self.write(f"- run_id: {candidate.run_id}")
        self.write(self.text("- Generations run: {}").format(candidate.current_generation))
        self.write(self.text("- Last saved generation: {}").format(candidate.last_saved_generation))
        self.write(f"- ASDSF: {candidate.asdsf}")
        self.write(f"- average PSRF: {candidate.average_psrf}")
        self.write(f"- minimum ESS: {candidate.minimum_ess}")
        self.write(self.text("- Inputs, partitions, model, nruns, nchains and checkpoint verified"))

    def mrbayes_additional_generations(self) -> int | None:
        self.write(self.text("\nSelect additional generations:"))
        self.write(self.text("1. Add 1,000,000 generations"))
        self.write(self.text("2. Add 5,000,000 generations"))
        self.write(self.text("3. Add 10,000,000 generations"))
        self.write(self.text("4. Custom generation count"))
        self.write(self.text("0. Cancel"))
        selected = self._choice(self.text("Select: "), {"0", "1", "2", "3", "4"})
        if selected == "0":
            return None
        if selected in {"1", "2", "3"}:
            return {"1": 1_000_000, "2": 5_000_000, "3": 10_000_000}[selected]
        raw = self.prompt(self.text("Additional generations: "))
        try:
            value = int(raw)
        except ValueError:
            self.write(self.text("Enter a positive integer."))
            return None
        return value if value > 0 else None

    def semi_auto_step_menu(self) -> str:
        entries = (
            (
                "输入或下载序列", "FASTA 检查", "taxon 检查", "MAFFT",
                "ClipKIT", "COI 饱和度记录", "拼接", "IQ-TREE",
                "MrBayes", "定根与 ML/BI 比较", "报告和归档",
            )
            if self.language == SIMPLIFIED_CHINESE
            else (
                "Import or download sequences", "FASTA QC", "Taxon audit",
                "MAFFT", "ClipKIT", "COI saturation record", "Concatenation",
                "IQ-TREE", "MrBayes", "Rooting and ML/BI comparison",
                "Reports and archive",
            )
        )
        self.write(self.local("\nGuided step menu", "\n半自动步骤菜单"))
        for index, label in enumerate(entries, start=1):
            self.write(f"{index}. {label}")
        self.write(self.local("0. Return to project home", "0. 返回项目主页"))
        return self._choice(self.local("Select: ", "请选择: "), {str(index) for index in range(12)})

    def analysis_target_menu(self) -> AnalysisTarget:
        self.write(self.local(
            "\nChoose the analysis target for this run:",
            "\n请选择本次要完成的分析:",
        ))
        labels = (
            (
                "Prepare data through QC, alignment, trimming, and concatenation",
                "Stop at the COI saturation decision",
                "Run IQ-TREE only",
                "Run MrBayes only",
                "Run IQ-TREE and MrBayes in parallel",
                "Run IQ-TREE and MrBayes sequentially",
                "Choose custom steps",
                "Explore COI barcodes (Marker QC, K2P, ASAP)",
            )
            if self.language == ENGLISH
            else (
                "只完成序列检查、比对、修剪和拼接",
                "完成到 COI 饱和度检验",
                "仅运行 IQ-TREE",
                "仅运行 MrBayes",
                "IQ-TREE 与 MrBayes 同时运行",
                "IQ-TREE 与 MrBayes 依次运行",
                "自定义选择步骤",
                "COI barcode 探索（Marker QC、K2P、ASAP）",
            )
        )
        for index, label in enumerate(labels, start=1):
            self.write(f"{index}. {label}")
        self.write(self.local("0. Cancel and return to project home", "0. 取消并返回项目主页"))
        value = self._choice(self.local("Select: ", "请选择: "), set("012345678"))
        if value == "0":
            raise WorkflowSetupCancelled()
        return {
            "1": AnalysisTarget.PREPARED_DATA,
            "2": AnalysisTarget.SATURATION,
            "3": AnalysisTarget.IQTREE_ONLY,
            "4": AnalysisTarget.MRBAYES_ONLY,
            "5": AnalysisTarget.BOTH_PARALLEL,
            "6": AnalysisTarget.BOTH_SEQUENTIAL,
            "7": AnalysisTarget.CUSTOM,
            "8": AnalysisTarget.COI_EXPLORATION,
        }[value]

    def sequential_analysis_order(self) -> tuple[str, str]:
        self.write(self.local("\nSequential execution order:", "\n依次运行顺序:"))
        self.write("1. IQ-TREE → MrBayes")
        self.write("2. MrBayes → IQ-TREE")
        self.write(self.local("0. Cancel", "0. 取消"))
        selected = self._choice(self.local("Select: ", "请选择: "), {"0", "1", "2"})
        if selected == "0":
            raise WorkflowSetupCancelled()
        return (("iqtree", "mrbayes") if selected == "1" else ("mrbayes", "iqtree"))

    def custom_analysis_steps(self) -> tuple[str, ...]:
        choices = (
            "fasta_qc", "marker_qc", "taxon_audit", "mafft", "clipkit", "coi_partitions",
            "saturation", "concatenation", "iqtree", "mrbayes",
            "ml_rooting", "bi_rooting", "rooting_comparison", "final_report",
            "k2p_distance", "asap", "barcode_report",
        )
        self.write(self.local(
            "\nCustom steps (comma-separated numbers):",
            "\n自定义步骤（逗号分隔编号）:",
        ))
        for index, value in enumerate(choices, start=1):
            self.write(f"{index}. {value}")
        while True:
            raw = self.prompt(self.local("Step numbers: ", "步骤编号: "))
            if raw == "0":
                raise WorkflowSetupCancelled()
            try:
                indexes = tuple(dict.fromkeys(int(item.strip()) for item in raw.split(",")))
            except ValueError:
                indexes = ()
            if indexes and all(1 <= index <= len(choices) for index in indexes):
                return tuple(choices[index - 1] for index in indexes)
            self.write(self.local("Select at least one valid step.", "至少选择一个合法步骤。"))

    def saturation_enabled(self) -> bool:
        self.write(self.local(
            "\nInclude a manual COI substitution-saturation decision?",
            "\n是否进行 COI 替换饱和度检验？",
        ))
        self.write(self.local("1. No (default)", "1. 不进行（默认）"))
        self.write(self.local("2. Yes", "2. 进行"))
        self.write(self.local("0. Cancel", "0. 取消"))
        selected = self._choice(self.local("Select [1]: ", "请选择 [1]: "), {"", "0", "1", "2"})
        if selected == "0":
            raise WorkflowSetupCancelled()
        return selected == "2"

    def mafft_preset(self) -> str:
        self.write(self.local("\nMAFFT parameter preset", "\nMAFFT 参数预设"))
        values = tuple(MAFFT_PRESETS.values())
        for index, preset in enumerate(values, start=1):
            command = " ".join(preset.arguments)
            marker = self.local(
                "recommended" if preset.ordinary else "advanced",
                "普通推荐" if preset.ordinary else "高级",
            )
            label = preset.preset_id if self.language == ENGLISH else self.text(preset.label)
            suitable = (
                "See documented intended use"
                if self.language == ENGLISH
                else self.text(preset.suitable_for)
            )
            self.write(
                f"{index}. {label}: {command} | {suitable} | "
                f"{marker} | "
                + self.local("source: ", "来源: ")
                + preset.source_category
            )
        self.write(self.local("0. Cancel", "0. 取消"))
        selected = self._choice(
            self.local("Select [1]: ", "请选择 [1]: "),
            {str(index) for index in range(1, len(values) + 1)} | {"", "0"},
        )
        if selected == "0":
            raise WorkflowSetupCancelled()
        if not selected:
            selected = "1"
        return values[int(selected) - 1].preset_id

    def iqtree_preset(self) -> str:
        self.write(self.local(
            "\nIQ-TREE preset (MFP+MERGE/BIC model strategy)",
            "\nIQ-TREE 运行档位（模型方案固定 MFP+MERGE/BIC）",
        ))
        values = tuple(IQTREE_PRESETS.values())
        for index, preset in enumerate(values, start=1):
            label = preset.preset_id if self.language == ENGLISH else self.text(preset.label)
            self.write(
                f"{index}. {label}: {' '.join(preset.arguments())} | "
                + self.local("result label ", "标签 ")
                + f"{preset.result_label} | "
                + self.local(
                    "see documentation for publication policy | source: ",
                    f"{self.text(preset.publication_use)} | 运行后: {self.text(preset.still_check)} | 来源: ",
                )
                + "IQ-TREE official + ARKHE policy"
            )
        self.write(f"{len(values) + 1}. " + self.local("Advanced custom", "高级自定义"))
        self.write(self.local("0. Cancel", "0. 取消"))
        selected = self._choice(
            self.local("Select: ", "请选择: "),
            {str(index) for index in range(1, len(values) + 2)} | {"0"},
        )
        if selected == "0":
            raise WorkflowSetupCancelled()
        return "CUSTOM" if int(selected) == len(values) + 1 else values[int(selected) - 1].preset_id

    def iqtree_custom_parameters(self) -> dict[str, object]:
        model = self.prompt(self.text("Model scheme [MFP+MERGE]: ")) or "MFP+MERGE"
        if model == "0":
            raise WorkflowSetupCancelled()
        sh_text = self.prompt(self.text("SH-aLRT replicates [disabled]: "))
        if sh_text == "0":
            raise WorkflowSetupCancelled()
        ufboot_text = self.prompt(self.text("UFBoot replicates [1000]: ")) or "1000"
        if ufboot_text == "0":
            raise WorkflowSetupCancelled()
        bnni = self.yes_no(self.text("Enable BNNI?"), default=False)
        try:
            return {
                "model": model,
                "sh_alrt": int(sh_text) if sh_text else None,
                "ufboot": int(ufboot_text),
                "bnni": bnni,
            }
        except ValueError as error:
            raise ValueError(self.text("IQ-TREE replicate counts must be integers")) from error

    def mrbayes_preset(self) -> str:
        self.write(self.local("\nMrBayes preset", "\nMrBayes 运行档位"))
        values = tuple(MRBAYES_PRESETS.values())
        for index, preset in enumerate(values, start=1):
            params = " ".join(f"{key}={value}" for key, value in preset.parameters().items())
            label = preset.preset_id if self.language == ENGLISH else self.text(preset.label)
            self.write(
                f"{index}. {label}: {params} | "
                + self.local("result label ", "标签 ")
                + f"{preset.result_label} | "
                + self.local(
                    "see documentation for convergence checks | source: ",
                    f"{self.text(preset.publication_use)} | 运行后: {self.text(preset.still_check)} | 来源: ",
                )
                + self.local("MrBayes documentation and ARKHE presets", "MrBayes 文档与 ARKHE 预设")
            )
        self.write(f"{len(values) + 1}. " + self.local("Advanced custom", "高级自定义"))
        self.write(self.local("0. Cancel", "0. 取消"))
        selected = self._choice(
            self.local("Select: ", "请选择: "),
            {str(index) for index in range(1, len(values) + 2)} | {"0"},
        )
        if selected == "0":
            raise WorkflowSetupCancelled()
        return "CUSTOM" if int(selected) == len(values) + 1 else values[int(selected) - 1].preset_id

    def mrbayes_custom_parameters(self) -> dict[str, object]:
        defaults = {
            "ngen": "10000000",
            "nruns": "2",
            "nchains": "4",
            "samplefreq": "1000",
            "diagnfreq": "10000",
            "burninfrac": "0.25",
        }
        values: dict[str, object] = {}
        try:
            for name, default in defaults.items():
                raw = self.prompt(f"{name} [{default}]: ") or default
                if raw == "0":
                    raise WorkflowSetupCancelled()
                values[name] = float(raw) if name == "burninfrac" else int(raw)
        except ValueError as error:
            raise ValueError(self.text("Invalid custom MrBayes parameters")) from error
        return values

    def resource_preset(self) -> str:
        self.write(self.text("\nSelect IQ-TREE resources (model unchanged):"))
        ordered = ("AUTO", "MAX_8", "MAX_12", "MAX_16")
        descriptions = {
            "AUTO": self.text("Let IQ-TREE test thread counts without an ARKHE cap"),
            "MAX_8": self.text("Automatic, up to 8 cores"),
            "MAX_12": self.text("Automatic, up to 12 cores (recommended)"),
            "MAX_16": self.text("Automatic, up to 16 cores"),
        }
        for index, preset_id in enumerate(ordered, start=1):
            self.write(f"{index}. {self.text(RESOURCE_LABELS[preset_id][0])}: {descriptions[preset_id]}")
        self.write(self.text("5. Custom positive integer limit"))
        self.write(self.text("0. Cancel"))
        selected = self._choice(self.text("Select [3]: "), {"", "0", "1", "2", "3", "4", "5"})
        if selected == "0":
            raise WorkflowSetupCancelled()
        if not selected:
            selected = "3"
        if selected != "5":
            return ordered[int(selected) - 1]
        while True:
            raw = self.prompt(self.text("Maximum IQ-TREE threads: "))
            if raw == "0":
                raise WorkflowSetupCancelled()
            try:
                value = int(raw)
                setting = make_iqtree_resource_setting(f"CUSTOM_{value}")
            except ValueError as error:
                self.write(str(error))
                continue
            if setting.warning:
                self.write(self.text("Warning: ") + setting.warning)
            return setting.preset_id

    def mrbayes_serial_fallback(self) -> str:
        self.write(self.text("\nMPI MrBayes failed validation. Serial execution is usually much slower."))
        self.write(self.text("1. Repair or install MPI support (stop setup and see arkhe tools)"))
        self.write(self.text("2. Continue with serial execution"))
        self.write(self.text("0. Cancel"))
        return {"0": "cancel", "1": "repair", "2": "serial", "3": "cancel"}[
            self._choice(self.text("Select: "), {"0", "1", "2", "3"})
        ]

    def show_resolved_workflow(self, workflow: ResolvedWorkflow) -> None:
        self.write(self.text("\nComplete workflow"))
        self.write(self.text("Analysis goal: {}").format(workflow.source.analysis_target.value))
        for index, step in enumerate(workflow.steps, start=1):
            marker = self.text(" [automatic prerequisite]") if step in workflow.auto_added_steps else ""
            self.write(f"{index}. {step}{marker}")
        if workflow.reusable_artifact_ids:
            self.write(self.text("Reuse validated artifacts: ") + ", ".join(workflow.reusable_artifact_ids))
        iqtree_resource = workflow.resolved_parameters.get("resource")
        if isinstance(iqtree_resource, dict) and "iqtree" in workflow.steps:
            self.write(
                self.text("IQ-TREE resources: ") + str(display_settings(iqtree_resource, self.language).get("label"))
                + self.text(". IQ-TREE selects the actual thread count automatically")
            )
        mrbayes_resource = workflow.resolved_parameters.get("mrbayes_resource")
        if isinstance(mrbayes_resource, dict) and "mrbayes" in workflow.steps:
            self.write(
                self.text("MrBayes resources: build=") + str(mrbayes_resource.get("build"))
                + ", nruns=" + str(mrbayes_resource.get("nruns"))
                + ", nchains=" + str(mrbayes_resource.get("nchains"))
                + ", total_chains=" + str(mrbayes_resource.get("total_chains"))
                + ", processes=" + str(mrbayes_resource.get("effective_processes"))
            )
            maximum = iqtree_resource.get("max_threads") if isinstance(iqtree_resource, dict) else None
            processes = int(mrbayes_resource.get("effective_processes", 1))
            if maximum is not None and "iqtree" in workflow.steps:
                self.write(self.text("Maximum concurrent CPU units: {}").format(int(maximum) + processes))
        self.write(self.text("Full machine-readable parameters will be saved in the run's resolved_workflow.json."))
        for warning in workflow.warnings:
            self.write(self.text("Warning: {}").format(warning))

    def select_pause_points(self, options: tuple[str, ...]) -> tuple[str, ...]:
        """Choose zero or more pauses from the options valid for this task."""
        if not options:
            return ()
        labels = {
            "before_iqtree": self.text("Before IQ-TREE"),
            "after_iqtree": self.text("Show results and stop after IQ-TREE"),
            "before_mrbayes": self.text("Before MrBayes"),
            "after_mrbayes": self.text("Show convergence summary and stop after MrBayes"),
            "before_ml_bi": self.text("Before starting ML/BI in parallel"),
            "after_ml_bi": self.text("After both ML/BI analyses"),
            "before_first_analysis": self.text("Before the first analysis"),
            "between_analyses": self.text("Between analyses"),
            "after_second_analysis": self.text("After the second analysis"),
            "before_tree_processing": self.text("Before final rooting and comparison"),
        }
        self.write(self.text("\nOptional pauses (the manual COI saturation step is separate):"))
        self.write(self.text("Press Enter for no optional pauses"))
        self.write(self.text("0. Cancel all setup"))
        for index, pause_id in enumerate(options, start=1):
            self.write(f"{index}. {labels.get(pause_id, pause_id)}")
        while True:
            raw = self.prompt(self.text("Enter comma-separated numbers (Enter to skip, 0 to cancel): "))
            if not raw:
                return ()
            if raw == "0":
                raise WorkflowSetupCancelled()
            try:
                indexes = tuple(dict.fromkeys(int(item.strip()) for item in raw.split(",")))
            except ValueError:
                indexes = ()
            if indexes and all(1 <= index <= len(options) for index in indexes):
                return tuple(options[index - 1] for index in indexes)
            self.write(self.text("Invalid pause number. Try again."))

    def collect_saturation_record(self) -> SaturationRecord | None:
        """Collect the three Xia result rows and an explicit researcher decision."""
        self.write(self.text("\nEnter DAMBE / Xia test results (0 to stay paused)"))
        measurements: list[SaturationMeasurement] = []
        for dataset in ("COI123", "COI12", "COI3"):
            self.write(f"\n{dataset}")
            raw_count = self.prompt("sequence count: ")
            if raw_count == "0":
                return None
            try:
                measurements.append(
                    SaturationMeasurement(
                        dataset=dataset,
                        sequence_count=int(raw_count),
                        iss=float(self.prompt("Iss: ")),
                        iss_c_sym=float(self.prompt("Iss.cSym: ")),
                        p_sym=float(self.prompt("pSym: ")),
                        iss_c_asym=float(self.prompt("Iss.cAsym: ")),
                        p_asym=float(self.prompt("pAsym: ")),
                    )
                )
            except ValueError as error:
                self.write(self.text("Invalid value. Still paused: {}").format(error))
                return None
        provisional = make_saturation_record(tuple(measurements), DatasetDecision.STOP)
        self.write(self.text("\nARKHE recommendation: ") + provisional.interpretation.recommendation.value)
        for reason in provisional.interpretation.reasons:
            self.write(f"- {reason}")
        self.write(self.text("1. Retain third positions and use COI123"))
        self.write(self.text("2. Drop third positions and use COI12"))
        self.write(self.text("3. Generate both datasets separately"))
        self.write(self.text("0. Stay paused"))
        decision = {
            "0": DatasetDecision.STOP,
            "1": DatasetDecision.COI123,
            "2": DatasetDecision.COI12,
            "3": DatasetDecision.BOTH,
            "4": DatasetDecision.STOP,
        }[self._choice(self.text("Select: "), {"0", "1", "2", "3", "4"})]
        dambe_version = self.prompt(self.text("DAMBE version (optional): "))
        source_report = self._clean_path(self.prompt(self.text("Original DAMBE report path (optional): ")))
        return make_saturation_record(
            tuple(measurements),
            decision,
            dambe_version=dambe_version,
            source_report=source_report,
        )

    def menu_from_entries(self, title: str, entries: Iterable[MenuEntry]) -> str | None:
        available = tuple(entries)
        self.write(f"\n{title}")
        for index, entry in enumerate(available, start=1):
            self.write(f"{index}. {self.text(entry.label)}")
        self.write(self.text("0. Back"))
        allowed = {str(index) for index in range(1, len(available) + 1)} | {"0"}
        selected = self._choice(self.text("Select: "), allowed)
        if selected == "0":
            return None
        return available[int(selected) - 1].key

    def project_management_menu(self) -> str:
        self.write(self.text("\nProject management"))
        self.write(self.text("1. View project details"))
        self.write(self.text("2. Analysis history"))
        self.write(self.text("3. Edit project settings"))
        self.write(self.text("4. Audit taxa.tsv"))
        self.write(self.text("0. Back"))
        return self._choice(self.text("Select: "), set("01234"))

    def project_settings_menu(self) -> str:
        self.write(self.text("\nEdit project settings"))
        self.write(self.text("1. Edit project name"))
        self.write(self.text("2. Change sequence input location (advanced)"))
        self.write(self.text("3. Edit rooting_reference"))
        self.write(self.text("4. View analysis defaults"))
        self.write(self.text("5. Show taxa.tsv location"))
        self.write(self.text("6. Assign ingroup, outgroup and focal roles"))
        self.write(self.text("0. Back"))
        return self._choice(self.text("Select: "), set("0123456"))

    def advanced_tools_menu(self) -> str:
        self.write(self.text("\nAdvanced tools"))
        self.write(self.text("1. Audit project taxa.tsv"))
        self.write(self.text("2. View project and run settings"))
        self.write(self.text("3. Edit external tool paths or commands"))
        self.write(self.text("0. Back"))
        return self._choice(self.text("Select: "), set("0123"))

    def choose_run(
        self,
        summaries: Iterable[project_storage.RunSummary],
    ) -> str | None:
        available = tuple(summaries)
        self.write(self.text("\nAnalysis history"))
        if not available:
            self.write(self.text("This project has no analysis history."))
            return None
        for index, summary in enumerate(available, start=1):
            self.write(
                f"{index}. {summary.run_id} | {summary.execution_state} | "
                f"{summary.updated_at}"
            )
        self.write(self.text("0. Back"))
        allowed = {str(index) for index in range(1, len(available) + 1)} | {"0"}
        selected = self._choice(self.text("Select an analysis: "), allowed)
        if selected == "0":
            return None
        return available[int(selected) - 1].run_id

    @staticmethod
    def _clean_path(value: str) -> str:
        cleaned = value.strip()
        while (
            len(cleaned) >= 2
            and cleaned[0] == cleaned[-1]
            and cleaned[0] in {"'", '"'}
        ):
            cleaned = cleaned[1:-1].strip()
        return cleaned
