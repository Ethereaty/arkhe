"""User-level ARKHE configuration and external-tool discovery.

This module never writes beside the installed Python package.  Configuration
is stored in the operating system's user configuration directory and tool
discovery follows one deterministic, inspectable order.
"""

from __future__ import annotations

import json
import os
import shutil
import sys
import sysconfig
import re
from pathlib import Path
from typing import Mapping, Sequence


TOOL_NAMES = ("mafft", "clipkit", "iqtree", "mrbayes")
TOOL_EXECUTABLES: Mapping[str, tuple[str, ...]] = {
    "mafft": ("mafft",),
    "clipkit": ("clipkit",),
    "iqtree": ("iqtree3", "iqtree2", "iqtree"),
    "mrbayes": ("mb", "mrbayes"),
}


class ConfigurationError(RuntimeError):
    """Raised when the user configuration is malformed or unsafe."""


def unsafe_user_write_reason(path: str | Path) -> str | None:
    """Reject package, interpreter, application, and system write targets."""
    candidate = Path(path).expanduser().resolve()
    lowered_parts = {part.casefold() for part in candidate.parts}
    if lowered_parts & {"site-packages", "dist-packages"}:
        return "Python package installation directories are read-only to ARKHE"
    text = str(candidate).casefold()
    if "/python.framework/" in text or text.endswith("/python.framework"):
        return "Python framework directories are read-only to ARKHE"
    install_root = Path(__file__).resolve().parents[1]
    try:
        candidate.relative_to(install_root)
    except ValueError:
        pass
    else:
        return "The ARKHE installation directory is read-only to ARKHE"
    package_roots = {
        Path(value).expanduser().resolve()
        for key in ("purelib", "platlib")
        if (value := sysconfig.get_path(key))
    }
    for package_root in package_roots:
        try:
            candidate.relative_to(package_root)
        except ValueError:
            continue
        return "Python package installation directories are read-only to ARKHE"
    if candidate == Path("/"):
        return "System directories are read-only to ARKHE"
    for system_root in map(
        Path,
        ("/System", "/Library", "/usr", "/bin", "/sbin", "/etc", "/private/etc", "/Applications", "/opt"),
    ):
        try:
            candidate.relative_to(system_root)
        except ValueError:
            continue
        return "System directories are read-only to ARKHE"
    return None


def validate_user_write_root(path: str | Path, *, purpose: str) -> Path:
    candidate = Path(path).expanduser().resolve()
    reason = unsafe_user_write_reason(candidate)
    if reason:
        raise ConfigurationError(f"Unsafe {purpose}: {candidate}. {reason}")
    return candidate


def valid_email(value: str) -> bool:
    return bool(re.fullmatch(r"[^\s@]+@[^\s@]+\.[^\s@]+", value.strip()))


def configured_ncbi_email(config: Mapping[str, object] | None = None) -> str:
    value = str((config or load_config()).get("ncbi_email", "")).strip()
    return value if valid_email(value) else ""


def save_ncbi_email(email: str) -> Path:
    value = email.strip()
    if not valid_email(value):
        raise ConfigurationError("NCBI contact email is not valid")
    config = load_config()
    config["ncbi_email"] = value
    return save_config(config)


def config_path() -> Path:
    override = os.environ.get("ARKHE_CONFIG_HOME", "").strip()
    if override:
        return Path(override).expanduser().resolve() / "config.json"
    if sys.platform == "darwin":
        return (Path.home() / "Library" / "Application Support" / "ARKHE" / "config.json").resolve()
    xdg = os.environ.get("XDG_CONFIG_HOME", "").strip()
    base = Path(xdg).expanduser() if xdg else Path.home() / ".config"
    return (base / "arkhe" / "config.json").resolve()


def legacy_config_paths() -> tuple[Path, ...]:
    """Return older config locations that remain readable after migration."""
    if os.environ.get("ARKHE_CONFIG_HOME", "").strip() or sys.platform != "darwin":
        return ()
    return ((Path.home() / ".config" / "arkhe" / "config.json").resolve(),)


def tools_root() -> Path:
    override = os.environ.get("ARKHE_TOOL_HOME", "").strip()
    if override:
        return Path(override).expanduser().resolve()
    return (Path.home() / ".local" / "share" / "arkhe" / "tools").resolve()


def load_config() -> dict[str, object]:
    path = config_path()
    if not path.exists():
        path = next(
            (candidate for candidate in legacy_config_paths() if candidate.is_file()),
            path,
        )
    if not path.exists():
        return {"schema_version": 1, "tools": {}}
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise ConfigurationError(f"Could not read ARKHE configuration: {path}") from error
    if not isinstance(value, dict):
        raise ConfigurationError(f"ARKHE configuration must be a JSON object: {path}")
    tools = value.get("tools", {})
    if not isinstance(tools, dict):
        raise ConfigurationError("ARKHE config field 'tools' must be a JSON object")
    email = str(value.get("ncbi_email", "")).strip()
    if email and not valid_email(email):
        raise ConfigurationError("ARKHE config field 'ncbi_email' is not a valid email")
    language = str(value.get("language", "")).strip()
    if language:
        from .i18n import normalize_language

        normalize_language(language)
    return value


def save_config(value: Mapping[str, object]) -> Path:
    path = config_path()
    validate_user_write_root(path.parent, purpose="ARKHE configuration directory")
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(".json.tmp")
    temporary.write_text(
        json.dumps(dict(value), indent=2, ensure_ascii=False, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    os.replace(temporary, path)
    return path


def configured_tool(tool: str, config: Mapping[str, object] | None = None) -> str:
    value = config or load_config()
    tools = value.get("tools", {})
    if isinstance(tools, Mapping):
        selected = str(tools.get(tool, "")).strip()
        if selected:
            return selected
    legacy_keys = {
        "mafft": "mafft_command",
        "clipkit": "trim_command",
        "iqtree": "iqtree_command",
        "mrbayes": "mrbayes_command",
    }
    return str(value.get(legacy_keys[tool], "")).strip()


def _executable(path: Path) -> Path | None:
    return path.resolve() if path.is_file() and os.access(path, os.X_OK) else None


def resolve_tool(tool: str, config: Mapping[str, object] | None = None) -> Path | None:
    """Resolve a tool via config, ARKHE tools, PATH, then Homebrew."""
    if tool not in TOOL_EXECUTABLES:
        raise ConfigurationError(f"Unknown ARKHE tool: {tool}")
    value = config or load_config()
    configured = configured_tool(tool, value)
    if configured:
        candidate = Path(configured).expanduser()
        if candidate.is_absolute() or len(candidate.parts) > 1:
            return _executable(candidate)
        found = shutil.which(configured)
        if found:
            return Path(found).resolve()
        return None

    names = TOOL_EXECUTABLES[tool]
    root = tools_root()
    for name in names:
        for candidate in (root / name, root / "bin" / name):
            resolved = _executable(candidate)
            if resolved:
                return resolved
    for name in names:
        found = shutil.which(name)
        if found:
            return Path(found).resolve()
    for directory in (Path("/opt/homebrew/bin"), Path("/usr/local/bin")):
        for name in names:
            resolved = _executable(directory / name)
            if resolved:
                return resolved
    return None


def config_cli(arguments: Sequence[str]) -> int:
    config = load_config()
    if not arguments or (len(arguments) == 1 and arguments[0] in {"show", "list"}):
        print(f"ARKHE configuration\nPath: {config_path()}")
        from .i18n import configured_language

        print(f"language: {configured_language(config) or 'en (default)'}")
        print(f"ncbi_email: {configured_ncbi_email(config) or 'not configured'}")
        for tool in TOOL_NAMES:
            configured = configured_tool(tool, config) or "automatic"
            resolved = resolve_tool(tool, config)
            print(f"{tool}: {configured} -> {resolved or 'MISSING'}")
        return 0
    if arguments[0] == "set" and len(arguments) == 3:
        tool, raw_path = arguments[1], arguments[2]
        if tool not in TOOL_NAMES:
            raise ConfigurationError(f"Unknown tool {tool!r}; choose: {', '.join(TOOL_NAMES)}")
        candidate = Path(raw_path).expanduser().resolve()
        if _executable(candidate) is None:
            raise ConfigurationError(f"Tool path is not an executable file: {candidate}")
        tools = dict(config.get("tools", {}))
        tools[tool] = str(candidate)
        config["tools"] = tools
        path = save_config(config)
        print(f"Saved {tool}: {candidate}\nConfiguration: {path}")
        return 0
    if arguments[0] == "unset" and len(arguments) == 2:
        tool = arguments[1]
        if tool not in TOOL_NAMES:
            raise ConfigurationError(f"Unknown tool {tool!r}")
        tools = dict(config.get("tools", {}))
        tools.pop(tool, None)
        config["tools"] = tools
        path = save_config(config)
        print(f"Removed configured path for {tool}\nConfiguration: {path}")
        return 0
    if arguments[0] == "set-email" and len(arguments) == 2:
        path = save_ncbi_email(arguments[1])
        print(f"Saved NCBI contact email\nConfiguration: {path}")
        return 0
    if arguments[0] == "unset-email" and len(arguments) == 1:
        config.pop("ncbi_email", None)
        path = save_config(config)
        print(f"Removed NCBI contact email\nConfiguration: {path}")
        return 0
    if arguments[0] == "set-language" and len(arguments) == 2:
        from .i18n import save_language

        selected = save_language(arguments[1])
        print(f"Saved interface language: {selected}\nConfiguration: {config_path()}")
        return 0
    raise ConfigurationError(
        "Use: arkhe config [show|set TOOL PATH|unset TOOL|set-email EMAIL|"
        "unset-email|set-language en|zh-CN]"
    )
