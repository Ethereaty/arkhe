"""Side-effect-free environment inspection for ``arkhe preflight``."""

from __future__ import annotations

import os
import platform
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Mapping

from .brand import ARKHE_VERSION
from .configuration import (
    ConfigurationError,
    TOOL_NAMES,
    config_path,
    configured_ncbi_email,
    configured_tool,
    load_config,
    resolve_tool,
    tools_root,
)


VERSION_FLAGS: Mapping[str, tuple[str, ...]] = {
    "mafft": ("--version",),
    "clipkit": ("--version",),
    "iqtree": ("--version",),
    "mrbayes": ("-v",),
}
MINIMUM_MAJOR_VERSION: Mapping[str, int] = {
    "mafft": 7,
    "clipkit": 2,
    "iqtree": 2,
    "mrbayes": 3,
}


def _first_version(text: str) -> tuple[int, ...]:
    match = re.search(r"(?<!\d)(\d+)(?:\.(\d+))?(?:\.(\d+))?", text)
    if not match:
        return ()
    return tuple(
        int(value)
        for value in match.groups(default="0")
    )


def _probe_tool(path: Path, tool: str) -> dict[str, object]:
    try:
        result = subprocess.run(
            (str(path), *VERSION_FLAGS[tool]),
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            timeout=10,
            check=False,
        )
    except PermissionError as error:
        return {
            "available": False,
            "status": "permission_error",
            "path": str(path),
            "version": "",
            "detail": str(error),
        }
    except (OSError, subprocess.SubprocessError) as error:
        return {
            "available": False,
            "status": "executable_failed",
            "path": str(path),
            "version": "",
            "detail": str(error),
        }
    text = " ".join(
        part for part in (result.stdout.strip(), result.stderr.strip()) if part
    )[:500]
    if result.returncode != 0:
        return {
            "available": False,
            "status": "executable_failed",
            "path": str(path),
            "version": text,
            "detail": f"version command exited with {result.returncode}",
        }
    version = _first_version(text)
    if version and version[0] < MINIMUM_MAJOR_VERSION[tool]:
        return {
            "available": False,
            "status": "version_incompatible",
            "path": str(path),
            "version": text,
            "detail": (
                f"ARKHE requires {tool} major version "
                f"{MINIMUM_MAJOR_VERSION[tool]} or newer"
            ),
        }
    return {
        "available": True,
        "status": "available",
        "path": str(path),
        "version": text or "version not reported",
        "detail": "",
    }


def _nearest_existing_parent(path: Path) -> Path:
    candidate = path
    while not candidate.exists() and candidate != candidate.parent:
        candidate = candidate.parent
    return candidate


def inspect_environment() -> tuple[dict[str, object], int]:
    """Return a detailed report and exit code without writing any file."""
    try:
        config = load_config()
    except ConfigurationError as error:
        return {"configuration_error": str(error)}, 2
    try:
        import Bio  # type: ignore
        from Bio import Entrez  # type: ignore  # noqa: F401
    except ImportError:
        biopython = None
        entrez_available = False
    else:
        biopython = str(getattr(Bio, "__version__", "available"))
        entrez_available = True

    tools: dict[str, dict[str, object]] = {}
    mrbayes_discovery: Mapping[str, object] = {}
    for tool in TOOL_NAMES:
        path = resolve_tool(tool, config)
        configured = configured_tool(tool, config)
        if configured and path is None:
            return {
                "configuration_error": (
                    f"Configured {tool} executable is unavailable: {configured}"
                )
            }, 2
        if tool == "mrbayes":
            from .mpi_tools import discover_mrbayes_status

            mrbayes_discovery = discover_mrbayes_status()
            if path is None:
                build = mrbayes_discovery.get("mrbayes")
                if isinstance(build, Mapping) and build.get("path"):
                    candidate = Path(str(build["path"])).expanduser()
                    if candidate.is_file():
                        path = candidate.resolve()
        if path is None:
            tools[tool] = {
                "available": False,
                "status": "missing",
                "path": "",
                "version": "",
                "detail": "executable was not found",
            }
            continue
        tools[tool] = _probe_tool(path, tool)

    if (
        tools["iqtree"]["available"]
        and "single-core" in str(tools["iqtree"].get("version", "")).casefold()
    ):
        tools["iqtree"]["detail"] = (
            "Sequential build detected; ARKHE will use -T 1 and omit "
            "multicore-only resource arguments"
        )

    if tools["mrbayes"]["available"]:
        verification = str(
            mrbayes_discovery.get("mpi_verification") or "not tested"
        )
        build_status = str(
            mrbayes_discovery.get("mrbayes_status") or ""
        )
        tools["mrbayes"]["mpi_status"] = build_status
        tools["mrbayes"]["mpi_verification"] = verification
        tools["mrbayes"]["mpi_environment"] = dict(
            mrbayes_discovery.get("mpi_environment", {})
        )
        if (
            build_status.startswith("MPI")
            and verification not in {"passed", "verified"}
        ):
            tools["mrbayes"]["status"] = "available_unverified"
            tools["mrbayes"]["available"] = False
            tools["mrbayes"]["detail"] = (
                "MPI build was detected but has not passed ARKHE's live smoke test; "
                "run 'arkhe tools validate-mrbayes'"
            )

    python_ok = sys.version_info >= (3, 9)
    optional = {
        "blastn": {
            "available": shutil.which("blastn") is not None,
            "status": (
                "available"
                if shutil.which("blastn") is not None
                else "optional_missing"
            ),
            "path": shutil.which("blastn") or "",
            "detail": "not required by the current core workflow",
        },
        "entrez": {
            "available": entrez_available,
            "status": "available" if entrez_available else "optional_missing",
            "email_configured": bool(configured_ncbi_email(config)),
            "detail": (
                "network access is checked only when downloading accessions"
                if entrez_available
                else "Biopython Entrez is unavailable"
            ),
        },
    }
    paths = {
        "configuration": {
            "path": str(config_path()),
            "writable": os.access(
                _nearest_existing_parent(config_path().parent),
                os.W_OK | os.X_OK,
            ),
        },
        "managed_tools": {
            "path": str(tools_root()),
            "writable": os.access(
                _nearest_existing_parent(tools_root()),
                os.W_OK | os.X_OK,
            ),
        },
    }
    report: dict[str, object] = {
        "arkhe": {"available": True, "status": "available", "version": ARKHE_VERSION},
        "python": {
            "available": python_ok,
            "status": "available" if python_ok else "version_incompatible",
            "version": platform.python_version(),
        },
        "biopython": {
            "available": biopython is not None,
            "status": "available" if biopython is not None else "missing",
            "version": biopython or "",
        },
        "tools": tools,
        "optional_dependencies": optional,
        "paths": paths,
    }
    required_ok = (
        python_ok
        and biopython is not None
        and all(bool(value["available"]) for value in tools.values())
        and all(bool(value["writable"]) for value in paths.values())
    )
    return report, 0 if required_ok else 1


def print_environment_report(
    report: Mapping[str, object],
    exit_code: int,
) -> None:
    print("ARKHE environment check\n")
    if exit_code == 2:
        print("Configuration:\nCONFIGURATION_ERROR")
        print(report.get("configuration_error", "unknown configuration error"))
        print(f"\nExit code: {exit_code}")
        return
    for key, label in (
        ("arkhe", "ARKHE"),
        ("python", "Python"),
        ("biopython", "Biopython"),
    ):
        value = report[key]
        assert isinstance(value, Mapping)
        print(f"{label}: {str(value.get('status', 'unknown')).upper()}")
        if value.get("version"):
            print(f"  Version: {value['version']}")
    tools = report["tools"]
    assert isinstance(tools, Mapping)
    labels = {
        "mafft": "MAFFT",
        "clipkit": "ClipKIT",
        "iqtree": "IQ-TREE",
        "mrbayes": "MrBayes",
    }
    for name in TOOL_NAMES:
        value = tools[name]
        assert isinstance(value, Mapping)
        print(f"{labels[name]}: {str(value.get('status', 'unknown')).upper()}")
        if value.get("path"):
            print(f"  Path: {value['path']}")
        if value.get("version"):
            print(f"  Version: {value['version']}")
        if value.get("detail"):
            print(f"  Detail: {value['detail']}")
        if name == "mrbayes" and value.get("mpi_verification"):
            print(f"  MPI verification: {value['mpi_verification']}")
    optional = report["optional_dependencies"]
    assert isinstance(optional, Mapping)
    print("Optional dependencies:")
    for name, value in optional.items():
        assert isinstance(value, Mapping)
        print(f"  {name}: {str(value.get('status', 'unknown')).upper()}")
    paths = report["paths"]
    assert isinstance(paths, Mapping)
    print("Paths:")
    for name, value in paths.items():
        assert isinstance(value, Mapping)
        state = "WRITABLE" if value.get("writable") else "PERMISSION_ERROR"
        print(f"  {name}: {state} ({value.get('path')})")
    print(f"\nExit code: {exit_code}")
    print("0 = ready\n1 = missing, incompatible, unverified, or permission issue")
    print("2 = configuration error")


def preflight_cli() -> int:
    report, exit_code = inspect_environment()
    print_environment_report(report, exit_code)
    return exit_code
