"""Public ARKHE command router."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import NoReturn

from .i18n import translate
from . import application_main
from .accession_input import AccessionInputError
from .brand import APPLICATION_NAME, ARKHE_VERSION
from .configuration import ConfigurationError
from .input_standardization import InputStandardizationError
from .analysis_service import AnalysisCreationError
from .project import ProjectError
from .project_scope import ProjectLockError, ProjectScopeError
from .repository import RepositoryError
from .taxa import TaxaError
from .workflow_builder import WorkflowBuildError
from .workflow_schema import WorkflowSchemaError
from .mpi_tools import MpiToolError


MODERN_PROJECT_USER_ERRORS = (
    ProjectError,
    ProjectScopeError,
    ProjectLockError,
    ConfigurationError,
    AccessionInputError,
    AnalysisCreationError,
    InputStandardizationError,
    RepositoryError,
    TaxaError,
    WorkflowBuildError,
    WorkflowSchemaError,
    MpiToolError,
    OSError,
    ValueError,
)


PUBLIC_HELP = """ARKHE — project-oriented reproducible integrative taxonomy analysis

Usage:
  arkhe                         Open the interactive analysis home
  arkhe analysis new            Create an analysis and freeze its settings
  arkhe analysis list           List analyses in a project
  arkhe analysis show ID        Inspect inputs and settings
  arkhe analysis resume [ID]    Execute the frozen workflow
  arkhe preflight               Check installed tools
  arkhe config                  Manage user configuration
  arkhe tools install           Manage external tools
  arkhe --lang en|zh-CN         Select the interface language
  arkhe --version               Show version information
  arkhe help legacy             Show compatibility commands
"""

LEGACY_HELP = """ARKHE compatibility commands

Usage:
  arkhe                         Open the interactive project home
  arkhe analysis new            Choose an analysis goal, project, then Dataset
  arkhe analysis list           List legacy and analysis-first work units
  arkhe analysis show ID        Inspect one AnalysisInstance and its Dataset
  arkhe analysis resume [ID]    Continue an existing AnalysisInstance
  arkhe init                    Create a project in the current directory
  arkhe open PATH               Open an existing project
  arkhe add-accessions          Add and download NCBI accessions
  arkhe add-accessions --non-interactive
                                Import a reviewed accession table without prompts
  arkhe download                Download and review NCBI accessions
  arkhe run                     Start an analysis in the current project
  arkhe run --non-interactive   Run an immutable workflow without prompts
  arkhe resume [RUN_ID]         Continue an analysis
  arkhe status                  Show project status
  arkhe preflight               Check the environment without writing files
  arkhe config                  Show or manage user configuration
  arkhe --lang en|zh-CN         Select language for this invocation
  arkhe tools install           Manage tools; can install MPI MrBayes
  arkhe --version               Show version information

Advanced compatibility options:
  --project-root PATH  --input-dir PATH  --resume [RUN_ID]
  --project-info       --list-runs       --run-info RUN_ID
  --audit-taxa         --preflight

Projects use the current directory by default. In interactive prompts,
q, quit, or exit exits safely; 0 returns to the previous menu.
"""


COMMAND_HELP = {
    "analysis": (
        "Usage: arkhe analysis new|list|show|resume\n"
        "Create and inspect analysis-first work units. Run "
        "'arkhe analysis SUBCOMMAND --help' for details."
    ),
    "init": "Usage: arkhe init [--project-root PATH] [--name NAME]\nCreate a project without starting an analysis.",
    "open": "Usage: arkhe open PATH\nOpen an existing project dashboard.",
    "add-accessions": "Usage: arkhe add-accessions [--project-root PATH]\n       arkhe add-accessions --non-interactive --file FILE [--project-root PATH] --accept-confirmed [--email EMAIL] [--allow-partial] [--focal-taxon TAXON_ID]\nAdd and download NCBI accessions without replacing existing sequences.",
    "download": "Usage: arkhe download [--project-root PATH]\n       arkhe download --non-interactive --file FILE [--project-root PATH] --accept-confirmed [--email EMAIL] [--allow-partial] [--focal-taxon TAXON_ID]\nDownload and review NCBI accession input.",
    "run": "Usage: arkhe run [--project-root PATH]\n       arkhe run --non-interactive [--project-root PATH] [--workflow FILE|--run-id RUN_ID] [--retry-failed]\nOpen the dashboard or execute an immutable workflow without prompts.",
    "resume": "Usage: arkhe resume [RUN_ID] [--project-root PATH] [--non-interactive] [--retry-failed]\nContinue the newest unfinished analysis, or the selected RUN_ID.",
    "status": "Usage: arkhe status [--project-root PATH]\nShow project state without starting an analysis.",
    "preflight": "Usage: arkhe preflight\nCheck Python and external tools without writing files.",
    "config": "Usage: arkhe config [show|set TOOL PATH|unset TOOL|set-email EMAIL|unset-email|set-language en|zh-CN]",
    "tools": "Usage: arkhe tools [status|install|configure-mrbayes ...]",
}


def _application_main(arguments: list[str]) -> None:
    application_main(arguments)


def _extract_language(arguments: list[str]) -> tuple[list[str], str]:
    """Remove one global --lang option without changing subcommand parsing."""
    remaining: list[str] = []
    selected = ""
    index = 0
    while index < len(arguments):
        value = arguments[index]
        if value == "--lang":
            if index + 1 >= len(arguments):
                raise SystemExit("ARKHE: --lang requires en or zh-CN")
            selected = arguments[index + 1]
            index += 2
            continue
        if value.startswith("--lang="):
            selected = value.split("=", 1)[1]
            index += 1
            continue
        remaining.append(value)
        index += 1
    return remaining, selected


def _exit_with_user_error(
    error: BaseException,
    *,
    category: str = "project",
    hint: str = "",
) -> NoReturn:
    """Render an expected user-facing failure without hiding programming bugs."""
    print(f"ARKHE {category} error: {error}", file=sys.stderr)
    if hint:
        print(hint, file=sys.stderr)
    raise SystemExit(2) from None


def main(argv: list[str] | None = None) -> None:
    from .cli_adapter import ApplicationExitRequested

    try:
        _dispatch(argv)
    except ModuleNotFoundError as error:
        if error.name != "Bio":
            raise
        _exit_with_user_error(error, category="dependency", hint="Use the Python environment containing Biopython, then retry the command.")
    except ApplicationExitRequested as error:
        print(f"ARKHE: {error or 'exited'}", file=sys.stderr)
        raise SystemExit(1) from None


def _dispatch(argv: list[str] | None = None) -> None:
    """Route module and console-script invocations to the ARKHE workflow."""
    arguments = list(sys.argv[1:] if argv is None else argv)
    arguments, selected_language = _extract_language(arguments)
    if selected_language:
        from .i18n import set_process_language

        try:
            set_process_language(selected_language)
        except ConfigurationError as error:
            _exit_with_user_error(error, category="configuration")
    if arguments and arguments[0] in {"--version", "version"}:
        print(f"{APPLICATION_NAME} {ARKHE_VERSION}")
        return
    if arguments and arguments[0] in {"-h", "--help", "help"}:
        print((LEGACY_HELP if arguments == ["help", "legacy"] else PUBLIC_HELP).rstrip())
        return
    if (
        len(arguments) >= 2
        and arguments[0] in COMMAND_HELP
        and arguments[1] in {"-h", "--help"}
    ):
        print(COMMAND_HELP[arguments[0]])
        return
    if not arguments:
        from .i18n import ensure_interactive_language

        ensure_interactive_language()
        _application_main([])
        return
    command = arguments.pop(0)
    if command in {"preflight", "doctor"}:
        from .environment import preflight_cli

        if arguments:
            print("Usage: arkhe preflight", file=sys.stderr)
            raise SystemExit(2)
        raise SystemExit(preflight_cli())
    if command == "analysis":
        from .analysis_cli import analysis_cli

        try:
            result = analysis_cli(arguments)
        except MODERN_PROJECT_USER_ERRORS as error:
            _exit_with_user_error(error, category="analysis")
        if result:
            raise SystemExit(result)
        return
    if command == "init":
        from .application import launcher_cli, run_init_command

        try:
            run_init_command(arguments)
        except launcher_cli.ApplicationExitRequested:
            print(translate("exited"))
        except MODERN_PROJECT_USER_ERRORS as error:
            _exit_with_user_error(error)
        return
    if command == "open":
        from .application import launcher_cli, run_open_command

        try:
            run_open_command(arguments)
        except launcher_cli.ApplicationExitRequested:
            print(translate("exited"))
        except MODERN_PROJECT_USER_ERRORS as error:
            _exit_with_user_error(error)
        return
    if command in {"add-accessions", "download"}:
        from .application import launcher_cli, run_accession_command

        try:
            result = run_accession_command(arguments)
            if result is not None:
                raise SystemExit(result)
        except launcher_cli.ApplicationExitRequested:
            print(translate("exited"))
        except MODERN_PROJECT_USER_ERRORS as error:
            _exit_with_user_error(error)
        return
    if command == "run":
        from .application import (
            launcher_cli,
            run_current_project_command,
            run_noninteractive_command,
        )

        try:
            if any(
                value in {"--non-interactive", "--batch"}
                for value in arguments
            ):
                raise SystemExit(run_noninteractive_command(arguments))
            run_current_project_command(arguments)
        except launcher_cli.ApplicationExitRequested:
            print(translate("exited"))
        except MODERN_PROJECT_USER_ERRORS as error:
            hint = ""
            if not (Path.cwd() / "project.json").is_file():
                hint = "Run 'arkhe init' here, or use 'arkhe open PATH'."
            _exit_with_user_error(error, hint=hint)
        return
    if command == "resume":
        from .application import (
            launcher_cli,
            run_noninteractive_command,
            run_resume_command,
        )

        try:
            if any(
                value in {"--non-interactive", "--batch"}
                for value in arguments
            ):
                raise SystemExit(
                    run_noninteractive_command(arguments, resume_only=True)
                )
            run_resume_command(arguments)
        except launcher_cli.ApplicationExitRequested:
            print(translate("exited"))
        except MODERN_PROJECT_USER_ERRORS as error:
            _exit_with_user_error(error)
        return
    if command == "status":
        from .application import run_status_command

        try:
            run_status_command(arguments)
        except MODERN_PROJECT_USER_ERRORS as error:
            _exit_with_user_error(error)
        return
    if command == "config":
        from .configuration import config_cli

        try:
            code = config_cli(arguments)
        except ConfigurationError as error:
            _exit_with_user_error(error, category="configuration")
        raise SystemExit(code)
    if command == "--preflight":
        from .environment import preflight_cli

        if arguments:
            print("Usage: arkhe --preflight", file=sys.stderr)
            raise SystemExit(2)
        raise SystemExit(preflight_cli())
    if command == "--version":
        print(f"{APPLICATION_NAME} {ARKHE_VERSION}")
        return
    if command == "tools":
        from .mpi_tools import tools_cli

        raise SystemExit(tools_cli(arguments))
    if command.startswith("-"):
        try:
            _application_main([command, *arguments])
        except KeyboardInterrupt:
            print(translate("\nInterrupted. Exited ARKHE."))
        return
    print(f"{APPLICATION_NAME}: unknown command {command!r}", file=sys.stderr)
    print("Run 'arkhe --help' to see available commands.", file=sys.stderr)
    raise SystemExit(2)


if __name__ == "__main__":
    main()
